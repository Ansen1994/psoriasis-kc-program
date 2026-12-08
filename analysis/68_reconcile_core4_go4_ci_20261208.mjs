import fs from 'node:fs';
import path from 'node:path';
import crypto from 'node:crypto';
import { fileURLToPath } from 'node:url';

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const A1_FILE = 'data/a1_task_by_cohort_benchmark_2026-11-23/A1_patient_predictions_long.csv';
const OLD_FILE = 'data/integrated_validation/increment_stage_2026-11-19/increment_patient_predictions_long.csv';
const OUT = path.join(ROOT, 'data', 'integrated_validation', 'core4_go4_consistency_20261208');
const REPLICATES = 2000;
const THRESHOLD = 0.03;
const COHORTS = {
  GSE14905: { patients: 28, seed: 2026112311, expectedGo4Point: '0.317602', expectedGo4Low: '0.165816', expectedGo4High: '0.488552' },
  GSE41664: { patients: 53, seed: 2026112411, expectedGo4Point: '0.206479', expectedGo4Low: '0.134559', expectedGo4High: '0.283749' },
  GSE6710: { patients: 13, seed: 2026112511, expectedGo4Point: '0.000000', expectedGo4Low: '0.000000', expectedGo4High: '0.000000' },
  GSE154200: { patients: 88, seed: 2026112611, expectedGo4Point: '0.019370', expectedGo4Low: '0.007361', expectedGo4High: '0.033707' },
};

function parseCsv(text) {
  const rows = [];
  let row = [];
  let field = '';
  let quoted = false;
  for (let i = 0; i < text.length; i += 1) {
    const ch = text[i];
    if (quoted) {
      if (ch === '"' && text[i + 1] === '"') { field += '"'; i += 1; }
      else if (ch === '"') quoted = false;
      else field += ch;
    } else if (ch === '"') quoted = true;
    else if (ch === ',') { row.push(field); field = ''; }
    else if (ch === '\n') {
      row.push(field.replace(/\r$/, ''));
      if (row.some((value) => value.length > 0)) rows.push(row);
      row = []; field = '';
    } else field += ch;
  }
  if (field.length || row.length) {
    row.push(field.replace(/\r$/, ''));
    if (row.some((value) => value.length > 0)) rows.push(row);
  }
  const headers = rows.shift() || [];
  return rows.map((values) => Object.fromEntries(headers.map((header, i) => [header, values[i] ?? ''])));
}

function readCsv(rel) { return parseCsv(fs.readFileSync(path.join(ROOT, rel), 'utf8').replace(/^\uFEFF/, '')); }
function sha256(rel) { return crypto.createHash('sha256').update(fs.readFileSync(path.join(ROOT, rel))).digest('hex').toUpperCase(); }
function fmt(value, digits = 6) { return Number.isFinite(value) ? value.toFixed(digits) : ''; }
function csvEscape(value) {
  const text = value == null ? '' : String(value);
  return /[",\r\n]/.test(text) ? '"' + text.replaceAll('"', '""') + '"' : text;
}
function writeCsv(abs, rows, headers) {
  const lines = [headers.join(',')];
  for (const row of rows) lines.push(headers.map((header) => csvEscape(row[header])).join(','));
  fs.writeFileSync(abs, lines.join('\n') + '\n', 'utf8');
}

function auc(rows, key) {
  const usable = rows.filter((row) => row.label != null && Number.isFinite(Number(row[key])));
  const positives = usable.filter((row) => row.label === 1);
  const negatives = usable.filter((row) => row.label === 0);
  if (!positives.length || !negatives.length) return null;
  const ordered = usable.map((row) => ({ score: Number(row[key]), label: row.label })).sort((a, b) => a.score - b.score);
  let i = 0;
  while (i < ordered.length) {
    let end = i + 1;
    while (end < ordered.length && ordered[end].score === ordered[i].score) end += 1;
    const rank = ((i + 1) + end) / 2;
    for (let j = i; j < end; j += 1) ordered[j].rank = rank;
    i = end;
  }
  const rankSum = ordered.filter((row) => row.label === 1).reduce((sum, row) => sum + row.rank, 0);
  return (rankSum - positives.length * (positives.length + 1) / 2) / (positives.length * negatives.length);
}

function createSeededRandom(seed) {
  let state = seed >>> 0;
  return () => {
    state ^= state << 13;
    state ^= state >>> 17;
    state ^= state << 5;
    return (state >>> 0) / 4294967296;
  };
}

function percentile(values, probability) {
  const sorted = values.filter(Number.isFinite).sort((a, b) => a - b);
  if (!sorted.length) return null;
  const position = (sorted.length - 1) * probability;
  const lower = Math.floor(position);
  const upper = Math.ceil(position);
  if (lower === upper) return sorted[lower];
  return sorted[lower] + (sorted[upper] - sorted[lower]) * (position - lower);
}

function bootstrap(rows, seed) {
  const byPatient = new Map();
  for (const row of rows) {
    if (!byPatient.has(row.patient_id)) byPatient.set(row.patient_id, []);
    byPatient.get(row.patient_id).push(row);
  }
  const patientIds = [...byPatient.keys()].sort();
  const random = createSeededRandom(seed);
  const draws = { core4: [], go4: [] };
  for (let replicate = 0; replicate < REPLICATES; replicate += 1) {
    const sampled = [];
    for (let i = 0; i < patientIds.length; i += 1) {
      sampled.push(...byPatient.get(patientIds[Math.floor(random() * patientIds.length)]));
    }
    for (const family of ['core4', 'go4']) {
      const baseline = auc(sampled, `baseline_${family}`);
      const combined = auc(sampled, `signature_plus_${family}`);
      if (Number.isFinite(baseline) && Number.isFinite(combined)) draws[family].push(combined - baseline);
    }
  }
  return draws;
}

function status(low, high) {
  if (Number.isFinite(low) && low >= THRESHOLD) return 'supported';
  if (Number.isFinite(high) && high < THRESHOLD) return 'not_supported';
  return 'uncertain';
}

fs.mkdirSync(OUT, { recursive: true });
const a1Rows = readCsv(A1_FILE).filter((row) => row.signature_id === 'KC_program');
const oldRows = readCsv(OLD_FILE);
if (a1Rows.length !== 364) throw new Error(`Expected 364 A1 KC_program rows, found ${a1Rows.length}`);
if (oldRows.length !== 1820) throw new Error(`Expected 1820 old increment rows, found ${oldRows.length}`);

const oldByKey = new Map();
for (const row of oldRows) {
  const key = `${row.cohort}|${row.gsm}`;
  if (!oldByKey.has(key)) oldByKey.set(key, {});
  const values = oldByKey.get(key);
  if (values[row.model_id] != null) throw new Error(`Duplicate old prediction: ${key} ${row.model_id}`);
  values[row.model_id] = Number(row.prediction);
  values.patient_id = row.patient_id;
  values.label = Number(row.label);
}
const merged = a1Rows.map((row) => {
  const key = `${row.cohort}|${row.gsm}`;
  const old = oldByKey.get(key);
  if (!old) throw new Error(`No old Core4 prediction for ${key}`);
  if (row.patient_id !== old.patient_id || Number(row.label) !== old.label) throw new Error(`Identity mismatch for ${key}`);
  return {
    cohort: row.cohort,
    patient_id: row.patient_id,
    gsm: row.gsm,
    label: Number(row.label),
    baseline_core4: old.baseline_core4,
    signature_plus_core4: old.signature_plus_core4,
    baseline_go4: Number(row.baseline_combined),
    signature_plus_go4: Number(row.signature_plus_go4),
  };
});
if (merged.length !== 364) throw new Error(`Expected 364 merged rows, found ${merged.length}`);

const results = [];
const assertions = [];
for (const [cohort, expected] of Object.entries(COHORTS)) {
  const rows = merged.filter((row) => row.cohort === cohort);
  if (rows.length !== expected.patients * 2) throw new Error(`${cohort}: expected ${expected.patients * 2} rows, found ${rows.length}`);
  const patients = new Set(rows.map((row) => row.patient_id));
  if (patients.size !== expected.patients) throw new Error(`${cohort}: expected ${expected.patients} patients, found ${patients.size}`);
  const draws = bootstrap(rows, expected.seed);
  for (const family of ['core4', 'go4']) {
    const point = auc(rows, `signature_plus_${family}`) - auc(rows, `baseline_${family}`);
    const low = percentile(draws[family], 0.025);
    const high = percentile(draws[family], 0.975);
    results.push({ cohort, family, seed: expected.seed, patients: expected.patients, replicates: draws[family].length, point_auc: fmt(point), ci_low: fmt(low), ci_high: fmt(high), status: status(low, high) });
    if (family === 'go4') {
      const reproduced = fmt(point) === expected.expectedGo4Point && fmt(low) === expected.expectedGo4Low && fmt(high) === expected.expectedGo4High;
      assertions.push({ cohort, expected_point: expected.expectedGo4Point, observed_point: fmt(point), expected_ci_low: expected.expectedGo4Low, observed_ci_low: fmt(low), expected_ci_high: expected.expectedGo4High, observed_ci_high: fmt(high), reproduced });
      if (!reproduced) throw new Error(`${cohort}: A1 GO4 reproduction failed. Expected ${expected.expectedGo4Point} (${expected.expectedGo4Low}-${expected.expectedGo4High}); observed ${fmt(point)} (${fmt(low)}-${fmt(high)}). No Core4 result is accepted.`);
    }
  }
}

writeCsv(path.join(OUT, 'core4_go4_bootstrap_results.csv'), results, ['cohort','family','seed','patients','replicates','point_auc','ci_low','ci_high','status']);
writeCsv(path.join(OUT, 'go4_reproduction_assertions.csv'), assertions, ['cohort','expected_point','observed_point','expected_ci_low','observed_ci_low','expected_ci_high','observed_ci_high','reproduced']);
writeCsv(path.join(OUT, 'core4_go4_patient_predictions.csv'), merged, ['cohort','patient_id','gsm','label','baseline_core4','signature_plus_core4','baseline_go4','signature_plus_go4']);

const summary = {
  generated_at: new Date().toISOString(),
  status: 'GO4_EXACT_REPRODUCTION_PASSED_CORE4_GO4_CONSISTENCY_COMPLETED',
  purpose: 'Recompute Core4 and GO4 delta-AUC percentile intervals under the same frozen out-of-fold predictions, patient-level resampling, and A1 seeds; GO4 must reproduce the published A1 interval before Core4 is accepted.',
  method: {
    model_refitting: 'None. Frozen out-of-fold predictions only.',
    go4_predictions: A1_FILE,
    core4_predictions: OLD_FILE,
    patient_resampling: true,
    replicates: REPLICATES,
    percentile: 'linear interpolation at 0.025 and 0.975',
    meaningful_delta_threshold: THRESHOLD,
    cohorts: Object.fromEntries(Object.entries(COHORTS).map(([id, value]) => [id, { seed: value.seed, patients: value.patients }])),
  },
  inputs: { [A1_FILE]: sha256(A1_FILE), [OLD_FILE]: sha256(OLD_FILE) },
  assertions,
  results,
  outputs: {
    results: 'data/integrated_validation/core4_go4_consistency_20261208/core4_go4_bootstrap_results.csv',
    assertions: 'data/integrated_validation/core4_go4_consistency_20261208/go4_reproduction_assertions.csv',
    predictions: 'data/integrated_validation/core4_go4_consistency_20261208/core4_go4_patient_predictions.csv',
  },
};
fs.writeFileSync(path.join(OUT, 'run_summary.json'), JSON.stringify(summary, null, 2) + '\n', 'utf8');
fs.writeFileSync(path.join(OUT, 'README.md'), `# Core4/GO4 consistency repair (2026-12-08)\n\nThis analysis does not refit any model. It joins the frozen Core4 out-of-fold predictions to the A1 frozen GO4 predictions, then applies one patient-level bootstrap stream per cohort using the exact A1 seed. Before accepting Core4, the script requires the GO4 point estimate and 95% interval to reproduce A1 to six decimal places for all four cohorts.\n\nOutputs:\n\n- \`core4_go4_bootstrap_results.csv\`: harmonized Core4 and GO4 point estimates, intervals, and support calls.\n- \`go4_reproduction_assertions.csv\`: exact A1 reproduction gate.\n- \`core4_go4_patient_predictions.csv\`: frozen predictions used in the bootstrap.\n- \`run_summary.json\`: method, input SHA-256, seeds, and results.\n\nThis repairs interval provenance only; it does not replace the primary A1 GO4 analysis or create new clinical claims.\n`, 'utf8');

console.log(JSON.stringify({ status: summary.status, assertions, results }, null, 2));
