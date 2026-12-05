import fs from 'node:fs';
import path from 'node:path';
import crypto from 'node:crypto';
import { fileURLToPath } from 'node:url';

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const OUT = path.join(ROOT, 'data', 'route_a_composition_adjusted_benchmark_2026-11-24');
const UNIFIED_SCORES = 'data/integrated_validation/increment_stage_2026-11-19/sample_level_scores.csv';
const GSE121212_SCORES = 'data/route_a_gse121212_external_2026-11-23/GSE121212_sample_scores.csv';
const GSE201827_SCORES = 'data/route_a_gse201827_external_2026-11-24/GSE201827_sample_scores.csv';
const COMPOSITION_LONG = 'data/route_a_composition_adjustment_2026-11-24/cell_composition_proportions_long.csv';
const COMPOSITION_AUDIT = 'data/route_a_composition_adjustment_2026-11-24/composition_input_audit.csv';

const LAMBDA = 1.0;
const BOOTSTRAP_REPLICATES = 2000;
const MIN_MEANINGFUL_DELTA_AUC = 0.03;
const AUC_CEILING = 0.999999;
const SEED_BASE = 2026112400;
const ALR_EPSILON = 1e-4;
const ALR_REFERENCE = 'Fibroblast';
const BASELINE_FEATURES = ['KC_pathway', 'Inflammatory', 'IFN_gamma', 'Proliferation'];

const COHORTS = [
  { id: 'GSE14905', expectedPairs: 28, expectedSamples: 56 },
  { id: 'GSE41664', expectedPairs: 53, expectedSamples: 106 },
  { id: 'GSE6710', expectedPairs: 13, expectedSamples: 26 },
  { id: 'GSE154200', expectedPairs: 88, expectedSamples: 176 },
  { id: 'GSE121212', expectedPairs: 27, expectedSamples: 54 },
  { id: 'GSE201827', expectedPairs: 65, expectedSamples: 130 },
];
const METHODS = ['MuSiC', 'NNLS'];
const PANELS = [
  { id: 'strict_state', levels: ['KC_proliferating', 'Keratinocyte_other', 'Fibroblast', 'Endothelial', 'Pericyte_SMC', 'Myeloid', 'DC', 'T_NK', 'Melanocyte', 'Sweat_gland'] },
  { id: 'broad_compartment', levels: ['Keratinocyte_all', 'Fibroblast', 'Endothelial', 'Pericyte_SMC', 'Myeloid', 'DC', 'T_NK', 'Melanocyte', 'Sweat_gland'] },
];

function parseCsv(text) {
  const rows = [];
  let row = [];
  let field = '';
  let quoted = false;
  for (let index = 0; index < text.length; index += 1) {
    const char = text[index];
    if (quoted) {
      if (char === '"' && text[index + 1] === '"') { field += '"'; index += 1; }
      else if (char === '"') quoted = false;
      else field += char;
    } else if (char === '"') quoted = true;
    else if (char === ',') { row.push(field); field = ''; }
    else if (char === '\n') { row.push(field.replace(/\r$/, '')); rows.push(row); row = []; field = ''; }
    else field += char;
  }
  if (field.length > 0 || row.length > 0) { row.push(field.replace(/\r$/, '')); rows.push(row); }
  const headers = rows.shift() || [];
  return rows.filter((values) => values.some((value) => value.length > 0))
    .map((values) => Object.fromEntries(headers.map((header, index) => [header, values[index] ?? ''])));
}
function readCsv(relativePath) { return parseCsv(fs.readFileSync(path.join(ROOT, relativePath), 'utf8')); }
function csvEscape(value) {
  const text = value == null || Number.isNaN(value) ? '' : String(value);
  return /[",\r\n]/.test(text) ? `"${text.replaceAll('"', '""')}"` : text;
}
function writeCsv(file, rows, columns) {
  fs.mkdirSync(path.dirname(file), { recursive: true });
  const lines = [columns.join(','), ...rows.map((row) => columns.map((column) => csvEscape(row[column])).join(','))];
  fs.writeFileSync(file, `${lines.join('\n')}\n`, 'utf8');
}
function sha256(relativePath) {
  return crypto.createHash('sha256').update(fs.readFileSync(path.join(ROOT, relativePath))).digest('hex').toUpperCase();
}
function finiteNumber(value) {
  if (value == null || value === '') return null;
  const number = Number(value);
  return Number.isFinite(number) ? number : null;
}
function finiteMean(values) {
  const finite = values.filter(Number.isFinite);
  return finite.length ? finite.reduce((sum, value) => sum + value, 0) / finite.length : null;
}
function finiteSd(values) {
  const finite = values.filter(Number.isFinite);
  if (finite.length < 2) return null;
  const average = finiteMean(finite);
  const variance = finite.reduce((sum, value) => sum + (value - average) ** 2, 0) / (finite.length - 1);
  return variance > 0 ? Math.sqrt(variance) : 0;
}
function percentile(values, probability) {
  const sorted = values.filter(Number.isFinite).sort((a, b) => a - b);
  if (!sorted.length) return null;
  if (sorted.length === 1) return sorted[0];
  const position = (sorted.length - 1) * probability;
  const lower = Math.floor(position);
  const upper = Math.ceil(position);
  if (lower === upper) return sorted[lower];
  return sorted[lower] + (sorted[upper] - sorted[lower]) * (position - lower);
}
function interval(values) {
  return { low: percentile(values, 0.025), high: percentile(values, 0.975), replicates: values.filter(Number.isFinite).length };
}
function formatNumber(value, digits = 8) {
  if (Number.isNaN(value)) return '';
  if (value === Infinity) return 'Infinity';
  if (value === -Infinity) return '-Infinity';
  if (Math.abs(value) < 5e-12) return '0';
  return Number(value.toFixed(digits)).toString();
}
function mean(values) {
  const finite = values.filter(Number.isFinite);
  return finite.length ? finite.reduce((sum, value) => sum + value, 0) / finite.length : null;
}
function rankValues(values) {
  const ordered = values.map((value, index) => ({ value, index })).sort((a, b) => a.value - b.value);
  const ranks = Array(values.length).fill(0);
  let index = 0;
  while (index < ordered.length) {
    let end = index + 1;
    while (end < ordered.length && ordered[end].value === ordered[index].value) end += 1;
    const rank = ((index + 1) + end) / 2;
    for (let rankIndex = index; rankIndex < end; rankIndex += 1) ranks[ordered[rankIndex].index] = rank;
    index = end;
  }
  return ranks;
}
function pearson(x, y) {
  if (x.length !== y.length || x.length < 2) return null;
  const xMean = mean(x); const yMean = mean(y);
  let covariance = 0; let xSum = 0; let ySum = 0;
  for (let index = 0; index < x.length; index += 1) {
    const dx = x[index] - xMean; const dy = y[index] - yMean;
    covariance += dx * dy; xSum += dx * dx; ySum += dy * dy;
  }
  return xSum > 0 && ySum > 0 ? covariance / Math.sqrt(xSum * ySum) : null;
}
function spearman(x, y) { return pearson(rankValues(x), rankValues(y)); }
function aucFromRows(rows, predictionKey) {
  const usable = rows.filter((row) => Number.isFinite(Number(row[predictionKey])) && (row.label === 0 || row.label === 1));
  const positives = usable.filter((row) => row.label === 1).length;
  const negatives = usable.length - positives;
  if (!positives || !negatives) return null;
  const ordered = usable.map((row) => ({ score: Number(row[predictionKey]), label: row.label }))
    .sort((a, b) => a.score - b.score || a.label - b.label);
  let index = 0; let positiveRankSum = 0;
  while (index < ordered.length) {
    let end = index + 1;
    while (end < ordered.length && ordered[end].score === ordered[index].score) end += 1;
    const rank = ((index + 1) + end) / 2;
    for (let rankIndex = index; rankIndex < end; rankIndex += 1) if (ordered[rankIndex].label === 1) positiveRankSum += rank;
    index = end;
  }
  return (positiveRankSum - positives * (positives + 1) / 2) / (positives * negatives);
}
function stableSigmoid(value) {
  if (value >= 0) return 1 / (1 + Math.exp(-value));
  const exp = Math.exp(value); return exp / (1 + exp);
}
function fitNonnegativeRidgeLogistic(xRows, labels, lambda) {
  const featureCount = xRows[0].length;
  const positiveFraction = (labels.reduce((sum, label) => sum + label, 0) + 0.5) / (labels.length + 1);
  const coefficients = [Math.log(positiveFraction / (1 - positiveFraction)), ...Array(featureCount).fill(0)];
  let converged = false; let iterations = 0;
  for (iterations = 1; iterations <= 5000; iterations += 1) {
    let maxChange = 0;
    for (let coefficientIndex = 0; coefficientIndex <= featureCount; coefficientIndex += 1) {
      let gradient = 0; let curvature = 0;
      for (let rowIndex = 0; rowIndex < xRows.length; rowIndex += 1) {
        const xRow = xRows[rowIndex]; const x = coefficientIndex === 0 ? 1 : xRow[coefficientIndex - 1];
        const linear = coefficients[0] + xRow.reduce((sum, value, index) => sum + coefficients[index + 1] * value, 0);
        const probability = stableSigmoid(linear);
        gradient += x * (labels[rowIndex] - probability); curvature += x * x * probability * (1 - probability);
      }
      gradient -= coefficientIndex === 0 ? 0 : lambda * coefficients[coefficientIndex];
      curvature += coefficientIndex === 0 ? 0 : lambda;
      if (!(curvature > 1e-12)) continue;
      const step = Math.max(-10, Math.min(10, gradient / curvature));
      const previous = coefficients[coefficientIndex];
      coefficients[coefficientIndex] = coefficientIndex === 0 ? previous + step : Math.max(0, previous + step);
      maxChange = Math.max(maxChange, Math.abs(coefficients[coefficientIndex] - previous));
    }
    if (maxChange < 1e-8) { converged = true; break; }
  }
  return { coefficients, converged, iterations };
}
function fitStandardization(rows, features) {
  return features.map((feature) => {
    const values = rows.map((row) => Number(row[feature])).filter(Number.isFinite);
    const featureMean = finiteMean(values); const featureSd = finiteSd(values);
    return { feature, mean: featureMean, sd: featureSd != null && featureSd > 0 ? featureSd : 1, constant: !(featureSd > 0) };
  });
}
function standardizedVector(row, stats) {
  return stats.map((stat) => stat.constant ? 0 : (Number(row[stat.feature]) - stat.mean) / stat.sd);
}
function crossValidateByPatient(rows, features) {
  const patientIds = [...new Set(rows.map((row) => row.patient_id))].sort();
  const predictions = []; const folds = [];
  for (const patientId of patientIds) {
    const trainRows = rows.filter((row) => row.patient_id !== patientId);
    const testRows = rows.filter((row) => row.patient_id === patientId);
    const stats = fitStandardization(trainRows, features);
    const xTrain = trainRows.map((row) => standardizedVector(row, stats));
    const labels = trainRows.map((row) => row.label);
    const fit = fitNonnegativeRidgeLogistic(xTrain, labels, LAMBDA);
    folds.push({ held_out_patient: patientId, intercept: fit.coefficients[0], coefficients: Object.fromEntries(features.map((feature, index) => [feature, fit.coefficients[index + 1]])), converged: fit.converged, iterations: fit.iterations });
    for (const row of testRows) {
      const x = standardizedVector(row, stats);
      const linear = fit.coefficients[0] + x.reduce((sum, value, index) => sum + value * fit.coefficients[index + 1], 0);
      predictions.push({ ...row, prediction: stableSigmoid(linear) });
    }
  }
  return { predictions, folds };
}

function createSeededRandom(seed) {
  let state = seed >>> 0;
  return () => {
    state ^= state << 13; state ^= state >>> 17; state ^= state << 5;
    return (state >>> 0) / 4294967296;
  };
}
function bootstrapIncrements(rows, seed) {
  const byPatient = new Map();
  for (const row of rows) {
    if (!byPatient.has(row.patient_id)) byPatient.set(row.patient_id, []);
    byPatient.get(row.patient_id).push(row);
  }
  const patientIds = [...byPatient.keys()].sort();
  const random = createSeededRandom(seed);
  const draws = { auc_go4: [], auc_go4_program: [], auc_go4_composition: [], auc_full: [], delta_uncorrected: [], delta_composition: [], delta_adjusted: [] };
  for (let replicate = 0; replicate < BOOTSTRAP_REPLICATES; replicate += 1) {
    const sampled = [];
    for (let index = 0; index < patientIds.length; index += 1) sampled.push(...byPatient.get(patientIds[Math.floor(random() * patientIds.length)]));
    const aucGo4 = aucFromRows(sampled, 'pred_go4');
    const aucProgram = aucFromRows(sampled, 'pred_go4_program');
    const aucComposition = aucFromRows(sampled, 'pred_go4_composition');
    const aucFull = aucFromRows(sampled, 'pred_full');
    if (Number.isFinite(aucGo4)) draws.auc_go4.push(aucGo4);
    if (Number.isFinite(aucProgram)) draws.auc_go4_program.push(aucProgram);
    if (Number.isFinite(aucComposition)) draws.auc_go4_composition.push(aucComposition);
    if (Number.isFinite(aucFull)) draws.auc_full.push(aucFull);
    if (Number.isFinite(aucGo4) && Number.isFinite(aucProgram)) draws.delta_uncorrected.push(aucProgram - aucGo4);
    if (Number.isFinite(aucGo4) && Number.isFinite(aucComposition)) draws.delta_composition.push(aucComposition - aucGo4);
    if (Number.isFinite(aucComposition) && Number.isFinite(aucFull)) draws.delta_adjusted.push(aucFull - aucComposition);
  }
  return draws;
}
function pairedPredictionDirection(rows, predictionKey) {
  const byPatient = new Map();
  for (const row of rows) {
    if (!byPatient.has(row.patient_id)) byPatient.set(row.patient_id, []);
    byPatient.get(row.patient_id).push(row);
  }
  const deltas = [];
  for (const patientRows of byPatient.values()) {
    const lesion = patientRows.find((row) => row.label === 1);
    const nonlesion = patientRows.find((row) => row.label === 0);
    if (lesion && nonlesion) deltas.push(Number(lesion[predictionKey]) - Number(nonlesion[predictionKey]));
  }
  return { pairs: deltas.length, positive: deltas.filter((value) => value > 0).length, negative: deltas.filter((value) => value < 0).length, zero: deltas.filter((value) => value === 0).length, median: percentile(deltas, 0.5) };
}
function coefficientRetention(folds, feature) {
  const coefficients = folds.map((fold) => fold.coefficients[feature]).filter(Number.isFinite);
  return { folds: coefficients.length, positive: coefficients.filter((value) => value > 1e-8).length, zero: coefficients.filter((value) => Math.abs(value) <= 1e-8).length, median: percentile(coefficients, 0.5) };
}
function loadAnalysisRows() {
  const fromCommon = (row, cohort) => ({
    cohort, patient_id: row.patient_id, gsm: row.gsm, label: Number(row.label), KC_program: finiteNumber(row.KC_program),
    KC_pathway: finiteNumber(row.KC_pathway), Inflammatory: finiteNumber(row.Inflammatory), IFN_gamma: finiteNumber(row.IFN_gamma), Proliferation: finiteNumber(row.Proliferation),
  });
  const unified = readCsv(UNIFIED_SCORES).map((row) => ({ ...fromCommon({ ...row, KC_program: row.program_signature }, row.cohort), cohort: row.cohort }));
  const gse121212 = readCsv(GSE121212_SCORES).map((row) => fromCommon(row, 'GSE121212'));
  const gse201827 = readCsv(GSE201827_SCORES).map((row) => fromCommon(row, 'GSE201827'));
  const rows = [...unified, ...gse121212, ...gse201827];
  for (const row of rows) {
    for (const feature of ['KC_program', ...BASELINE_FEATURES]) if (!Number.isFinite(row[feature])) throw new Error(`Non-finite ${feature}: ${row.cohort}/${row.gsm}`);
  }
  if (rows.length !== 548) throw new Error(`Expected 548 samples, found ${rows.length}.`);
  if (new Set(rows.map((row) => row.gsm)).size !== rows.length) throw new Error('Duplicate GSM across analysis rows.');
  for (const cohort of COHORTS) {
    const cohortRows = rows.filter((row) => row.cohort === cohort.id);
    if (cohortRows.length !== cohort.expectedSamples) throw new Error(`${cohort.id}: expected ${cohort.expectedSamples} samples, found ${cohortRows.length}.`);
    const patients = new Map();
    for (const row of cohortRows) {
      if (!patients.has(row.patient_id)) patients.set(row.patient_id, []);
      patients.get(row.patient_id).push(row);
    }
    if (patients.size !== cohort.expectedPairs) throw new Error(`${cohort.id}: patient count mismatch.`);
    for (const [patientId, patientRows] of patients) {
      const labels = patientRows.map((row) => row.label).sort();
      if (patientRows.length !== 2 || labels[0] !== 0 || labels[1] !== 1) throw new Error(`${cohort.id}/${patientId}: invalid paired labels.`);
    }
  }
  return rows;
}
function loadComposition() {
  const rows = readCsv(COMPOSITION_LONG);
  const map = new Map();
  for (const row of rows) {
    const key = `${row.cohort}|${row.method}|${row.panel}|${row.gsm}`;
    if (!map.has(key)) map.set(key, new Map());
    map.get(key).set(row.composition_class, Number(row.proportion));
  }
  return map;
}
function addAlrFeatures(analysisRows, compositionMap) {
  const enriched = [];
  for (const method of METHODS) {
    for (const panel of PANELS) {
      const features = panel.levels.filter((level) => level !== ALR_REFERENCE).map((level) => `ALR_${level}`);
      for (const row of analysisRows) {
        const key = `${row.cohort}|${method}|${panel.id}|${row.gsm}`;
        const proportions = compositionMap.get(key);
        if (!proportions) throw new Error(`Missing composition: ${key}`);
        if (proportions.size !== panel.levels.length) throw new Error(`Class count mismatch: ${key}`);
        const reference = proportions.get(ALR_REFERENCE);
        if (!Number.isFinite(reference)) throw new Error(`Missing reference class: ${key}`);
        const result = { ...row, method, panel: panel.id, alr_features: features };
        for (const level of panel.levels) {
          const proportion = proportions.get(level);
          if (!Number.isFinite(proportion)) throw new Error(`Missing ${level}: ${key}`);
          if (level !== ALR_REFERENCE) result[`ALR_${level}`] = Math.log((proportion + ALR_EPSILON) / (reference + ALR_EPSILON));
        }
        enriched.push(result);
      }
      const observed = enriched.filter((row) => row.method === method && row.panel === panel.id).length;
      if (observed !== 548) throw new Error(`${method}/${panel.id}: expected 548 composition rows, found ${observed}.`);
    }
  }
  return enriched;
}
function fitModelsForCell(rows, compositionFeatures, cache) {
  const definitions = {
    go4: BASELINE_FEATURES,
    go4_program: [...BASELINE_FEATURES, 'KC_program'],
    go4_composition: [...BASELINE_FEATURES, ...compositionFeatures],
    full: [...BASELINE_FEATURES, ...compositionFeatures, 'KC_program'],
  };
  const cohortId = rows[0].cohort; const method = rows[0].method; const panel = rows[0].panel; const fitted = {};
  for (const [name, features] of Object.entries(definitions)) {
    const cacheKey = `${cohortId}|${method}|${panel}|${features.join('|')}`;
    if (!cache.has(cacheKey)) cache.set(cacheKey, crossValidateByPatient(rows, features));
    fitted[name] = { features, result: cache.get(cacheKey) };
  }
  return fitted;
}
function predictionMap(fittedModel) { return new Map(fittedModel.result.predictions.map((row) => [row.gsm, row.prediction])); }
function buildPredictionRows(rows, fitted) {
  const maps = Object.fromEntries(Object.entries(fitted).map(([name, model]) => [name, predictionMap(model)]));
  return rows.map((row) => ({
    cohort: row.cohort, method: row.method, panel: row.panel, patient_id: row.patient_id, gsm: row.gsm, label: row.label,
    pred_go4: maps.go4.get(row.gsm), pred_go4_program: maps.go4_program.get(row.gsm), pred_go4_composition: maps.go4_composition.get(row.gsm), pred_full: maps.full.get(row.gsm),
  }));
}
function statusFor(deltaInterval, compositionAuc) {
  if (Number.isFinite(compositionAuc) && compositionAuc >= AUC_CEILING) return { status: 'not_evaluable_auc_ceiling', detail: 'GO4 + composition is at the pre-specified AUC ceiling.' };
  if (Number.isFinite(deltaInterval.low) && deltaInterval.low >= MIN_MEANINGFUL_DELTA_AUC) return { status: 'supported', detail: 'Bootstrap 95% lower bound for adjusted Delta AUC is at least 0.03.' };
  if (Number.isFinite(deltaInterval.high) && deltaInterval.high < MIN_MEANINGFUL_DELTA_AUC) return { status: 'not_supported', detail: 'Bootstrap 95% upper bound for adjusted Delta AUC is below 0.03.' };
  return { status: 'uncertain', detail: 'Bootstrap 95% CI does not meet the pre-specified support or rejection rule.' };
}

function solveLinearSystem(matrix, vector) {
  const n = vector.length;
  const augmented = matrix.map((row, index) => [...row, vector[index]]);
  for (let column = 0; column < n; column += 1) {
    let pivot = column;
    for (let row = column + 1; row < n; row += 1) if (Math.abs(augmented[row][column]) > Math.abs(augmented[pivot][column])) pivot = row;
    if (Math.abs(augmented[pivot][column]) < 1e-12) return null;
    [augmented[column], augmented[pivot]] = [augmented[pivot], augmented[column]];
    const divisor = augmented[column][column];
    for (let index = column; index <= n; index += 1) augmented[column][index] /= divisor;
    for (let row = 0; row < n; row += 1) {
      if (row === column) continue;
      const factor = augmented[row][column];
      if (factor === 0) continue;
      for (let index = column; index <= n; index += 1) augmented[row][index] -= factor * augmented[column][index];
    }
  }
  return augmented.map((row) => row[n]);
}
function vifForFeature(matrix, featureIndex) {
  const predictors = matrix[0].map((_, index) => index).filter((index) => index !== featureIndex);
  const y = matrix.map((row) => row[featureIndex]); const yMean = mean(y);
  const total = y.reduce((sum, value) => sum + (value - yMean) ** 2, 0);
  if (!(total > 0)) return null;
  const augmented = Array.from({ length: predictors.length + 1 }, () => Array(predictors.length + 1).fill(0));
  const rhs = Array(predictors.length + 1).fill(0);
  for (const row of matrix) {
    const x = [1, ...predictors.map((index) => row[index])]; const response = row[featureIndex];
    for (let i = 0; i < x.length; i += 1) { rhs[i] += x[i] * response; for (let j = 0; j < x.length; j += 1) augmented[i][j] += x[i] * x[j]; }
  }
  const coefficients = solveLinearSystem(augmented, rhs);
  if (!coefficients) return Infinity;
  let residual = 0;
  for (const row of matrix) {
    const fitted = coefficients[0] + predictors.reduce((sum, index, offset) => sum + coefficients[offset + 1] * row[index], 0);
    residual += (row[featureIndex] - fitted) ** 2;
  }
  const r2 = 1 - residual / total;
  return r2 < 1 ? 1 / Math.max(1 - r2, 1e-15) : Infinity;
}
function jacobiEigenvalues(matrix, maxIterations = 1000) {
  const n = matrix.length; const a = matrix.map((row) => [...row]);
  for (let iteration = 0; iteration < maxIterations; iteration += 1) {
    let p = 0; let q = 1; let maximum = 0;
    for (let i = 0; i < n; i += 1) for (let j = i + 1; j < n; j += 1) if (Math.abs(a[i][j]) > maximum) { maximum = Math.abs(a[i][j]); p = i; q = j; }
    if (maximum < 1e-12) break;
    const angle = 0.5 * Math.atan2(2 * a[p][q], a[q][q] - a[p][p]); const c = Math.cos(angle); const s = Math.sin(angle);
    for (let k = 0; k < n; k += 1) { const apk = a[p][k]; const aqk = a[q][k]; a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk; }
    for (let k = 0; k < n; k += 1) { const akp = a[k][p]; const akq = a[k][q]; a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq; }
  }
  return Array.from({ length: n }, (_, index) => a[index][index]).sort((x, y) => x - y);
}
function conditionNumber(matrix) {
  const n = matrix.length; const p = matrix[0].length;
  const gram = Array.from({ length: p }, () => Array(p).fill(0));
  for (let i = 0; i < p; i += 1) for (let j = i; j < p; j += 1) {
    let value = 0; for (let row = 0; row < n; row += 1) value += matrix[row][i] * matrix[row][j]; gram[i][j] = value; gram[j][i] = value;
  }
  const eigenvalues = jacobiEigenvalues(gram); const maximum = Math.max(...eigenvalues);
  const tolerance = Math.max(maximum, 1) * 1e-12; const positive = eigenvalues.filter((value) => value > tolerance);
  if (!positive.length) return Infinity;
  return Math.sqrt(maximum / Math.min(...positive));
}
function collinearityOutputs(rows, features, cohortId, method, panel) {
  const stats = fitStandardization(rows, features); const active = stats.filter((stat) => !stat.constant);
  const matrix = rows.map((row) => active.map((stat) => (Number(row[stat.feature]) - stat.mean) / stat.sd));
  const vifRows = [];
  for (let index = 0; index < active.length; index += 1) {
    const vif = vifForFeature(matrix, index);
    vifRows.push({ cohort: cohortId, method, panel, feature: active[index].feature, vif: formatNumber(vif), vif_gt_10: vif > 10 ? 'true' : 'false' });
  }
  const pairwiseRows = []; const pearsonValues = []; const spearmanValues = [];
  for (let i = 0; i < active.length; i += 1) for (let j = i + 1; j < active.length; j += 1) {
    const x = matrix.map((row) => row[i]); const y = matrix.map((row) => row[j]);
    const pearsonValue = pearson(x, y); const spearmanValue = spearman(x, y);
    if (Number.isFinite(pearsonValue)) pearsonValues.push(Math.abs(pearsonValue));
    if (Number.isFinite(spearmanValue)) spearmanValues.push(Math.abs(spearmanValue));
    pairwiseRows.push({ cohort: cohortId, method, panel, feature_a: active[i].feature, feature_b: active[j].feature, pearson_r: formatNumber(pearsonValue), spearman_rho: formatNumber(spearmanValue) });
  }
  const cn = conditionNumber(matrix);
  const finiteVifs = vifRows.map((row) => Number(row.vif)).filter((value) => !Number.isNaN(value));
  return {
    pairwiseRows, vifRows,
    summary: {
      cohort: cohortId, method, panel, samples: rows.length, features_declared: features.length, features_active: active.length,
      constant_features: stats.filter((stat) => stat.constant).map((stat) => stat.feature).join(';'),
      maximum_abs_pearson: formatNumber(Math.max(...pearsonValues)), maximum_abs_spearman: formatNumber(Math.max(...spearmanValues)),
      maximum_vif: formatNumber(Math.max(...finiteVifs)), condition_number: formatNumber(cn),
      vif_gt_10: vifRows.some((row) => row.vif_gt_10 === 'true') ? 'true' : 'false', condition_number_gt_30: cn > 30 ? 'true' : 'false',
    },
  };
}
function methodDirectionConcordance(analysisRows) {
  const output = [];
  for (const cohort of COHORTS) for (const panel of PANELS) for (const level of panel.levels) {
    const rows = analysisRows.filter((row) => row.cohort === cohort.id && row.panel === panel.id);
    const patientIds = [...new Set(rows.map((row) => row.patient_id))].sort();
    let concordant = 0; let discordant = 0; let zeroEither = 0; let pairs = 0;
    const musicDeltas = []; const nnlsDeltas = [];
    for (const patientId of patientIds) {
      const patientRows = rows.filter((row) => row.patient_id === patientId);
      const musicLesion = patientRows.find((row) => row.method === 'MuSiC' && row.label === 1);
      const musicNonlesion = patientRows.find((row) => row.method === 'MuSiC' && row.label === 0);
      const nnlsLesion = patientRows.find((row) => row.method === 'NNLS' && row.label === 1);
      const nnlsNonlesion = patientRows.find((row) => row.method === 'NNLS' && row.label === 0);
      if (!musicLesion || !musicNonlesion || !nnlsLesion || !nnlsNonlesion) continue;
      const musicDelta = Number(musicLesion[`ALR_${level}`]) - Number(musicNonlesion[`ALR_${level}`]);
      const nnlsDelta = Number(nnlsLesion[`ALR_${level}`]) - Number(nnlsNonlesion[`ALR_${level}`]);
      pairs += 1; musicDeltas.push(musicDelta); nnlsDeltas.push(nnlsDelta);
      const musicSign = Math.sign(musicDelta); const nnlsSign = Math.sign(nnlsDelta);
      if (musicSign === 0 || nnlsSign === 0) zeroEither += 1; else if (musicSign === nnlsSign) concordant += 1; else discordant += 1;
    }
    output.push({ cohort: cohort.id, panel: panel.id, composition_class: level, pairs, concordant_direction: concordant, discordant_direction: discordant, zero_either_method: zeroEither, direction_concordance: formatNumber(concordant / Math.max(concordant + discordant, 1)), delta_spearman: formatNumber(spearman(musicDeltas, nnlsDeltas)) });
  }
  return output;
}

async function main() {
  const startedAt = Date.now();
  fs.mkdirSync(OUT, { recursive: true });
  const auditRows = readCsv(COMPOSITION_AUDIT);
  const compositionAudit = new Map(auditRows.map((row) => [row.cohort, row]));
  const analysisRows = loadAnalysisRows();
  const compositionMap = loadComposition();
  const enrichedRows = addAlrFeatures(analysisRows, compositionMap);
  const modelCache = new Map();
  const metricsRows = []; const predictionRows = []; const coefficientRows = [];
  const collinearityPairwise = []; const collinearityVif = []; const collinearitySummary = [];

  for (const [cohortIndex, cohort] of COHORTS.entries()) {
    for (const [panelIndex, panel] of PANELS.entries()) {
      for (const [methodIndex, method] of METHODS.entries()) {
        const rows = enrichedRows.filter((row) => row.cohort === cohort.id && row.panel === panel.id && row.method === method);
        if (rows.length !== cohort.expectedSamples) throw new Error(`${cohort.id}/${method}/${panel.id}: sample mismatch.`);
        const compositionFeatures = panel.levels.filter((level) => level !== ALR_REFERENCE).map((level) => `ALR_${level}`);
        const fitted = fitModelsForCell(rows, compositionFeatures, modelCache);
        const cellPredictions = buildPredictionRows(rows, fitted);
        if (cellPredictions.some((row) => Object.keys(row).some((key) => key.startsWith('pred_') && !Number.isFinite(row[key])))) throw new Error(`${cohort.id}/${method}/${panel.id}: non-finite prediction.`);
        predictionRows.push(...cellPredictions);
        const auc = Object.fromEntries(Object.entries(fitted).map(([name, model]) => [name, aucFromRows(cellPredictions, `pred_${name}`)]));
        const seed = SEED_BASE + cohortIndex * 100 + panelIndex * 20 + methodIndex * 10;
        const draws = bootstrapIncrements(cellPredictions, seed);
        const intervals = Object.fromEntries(Object.entries(draws).map(([name, values]) => [name, interval(values)]));
        const deltaUncorrected = auc.go4_program - auc.go4;
        const deltaComposition = auc.go4_composition - auc.go4;
        const deltaAdjusted = auc.full - auc.go4_composition;
        const adjustedStatus = statusFor(intervals.delta_adjusted, auc.go4_composition);
        const directions = Object.fromEntries(['go4', 'go4_program', 'go4_composition', 'full'].map((name) => [name, pairedPredictionDirection(cellPredictions, `pred_${name}`)]));
        const programRetention = coefficientRetention(fitted.go4_program.result.folds, 'KC_program');
        const correctedProgramRetention = coefficientRetention(fitted.full.result.folds, 'KC_program');
        const convergence = Object.fromEntries(Object.entries(fitted).map(([name, model]) => [name, model.result.folds.filter((fold) => !fold.converged).length]));
        const audit = compositionAudit.get(cohort.id);
        if (!audit) throw new Error(`Missing composition audit for ${cohort.id}.`);

        metricsRows.push({
          cohort: cohort.id, method, panel: panel.id, patients: cohort.expectedPairs, samples: cohort.expectedSamples, common_genes: audit.common_genes,
          auc_go4: formatNumber(auc.go4), auc_go4_ci_low: formatNumber(intervals.auc_go4.low), auc_go4_ci_high: formatNumber(intervals.auc_go4.high),
          auc_go4_program: formatNumber(auc.go4_program), auc_go4_program_ci_low: formatNumber(intervals.auc_go4_program.low), auc_go4_program_ci_high: formatNumber(intervals.auc_go4_program.high),
          auc_go4_composition: formatNumber(auc.go4_composition), auc_go4_composition_ci_low: formatNumber(intervals.auc_go4_composition.low), auc_go4_composition_ci_high: formatNumber(intervals.auc_go4_composition.high),
          auc_full: formatNumber(auc.full), auc_full_ci_low: formatNumber(intervals.auc_full.low), auc_full_ci_high: formatNumber(intervals.auc_full.high),
          delta_uncorrected: formatNumber(deltaUncorrected), delta_uncorrected_ci_low: formatNumber(intervals.delta_uncorrected.low), delta_uncorrected_ci_high: formatNumber(intervals.delta_uncorrected.high),
          delta_composition: formatNumber(deltaComposition), delta_composition_ci_low: formatNumber(intervals.delta_composition.low), delta_composition_ci_high: formatNumber(intervals.delta_composition.high),
          delta_adjusted: formatNumber(deltaAdjusted), delta_adjusted_ci_low: formatNumber(intervals.delta_adjusted.low), delta_adjusted_ci_high: formatNumber(intervals.delta_adjusted.high),
          adjusted_status: adjustedStatus.status, adjusted_status_detail: adjustedStatus.detail, bootstrap_replicates: BOOTSTRAP_REPLICATES,
          bootstrap_valid_adjusted: intervals.delta_adjusted.replicates, bootstrap_seed: seed,
          go4_paired_positive: directions.go4.positive, go4_paired_negative: directions.go4.negative,
          go4_program_paired_positive: directions.go4_program.positive, go4_program_paired_negative: directions.go4_program.negative,
          composition_paired_positive: directions.go4_composition.positive, composition_paired_negative: directions.go4_composition.negative,
          full_paired_positive: directions.full.positive, full_paired_negative: directions.full.negative,
          program_positive_coefficient_folds: programRetention.positive, program_zero_coefficient_folds: programRetention.zero,
          corrected_program_positive_coefficient_folds: correctedProgramRetention.positive, corrected_program_zero_coefficient_folds: correctedProgramRetention.zero,
          go4_convergence_failures: convergence.go4, go4_program_convergence_failures: convergence.go4_program,
          composition_convergence_failures: convergence.go4_composition, full_convergence_failures: convergence.full,
        });

        for (const [modelName, model] of Object.entries(fitted)) for (const fold of model.result.folds) {
          coefficientRows.push({ cohort: cohort.id, method, panel: panel.id, model: modelName, held_out_patient: fold.held_out_patient, converged: fold.converged ? 'true' : 'false', iterations: fold.iterations, intercept: formatNumber(fold.intercept), coefficients_json: JSON.stringify(fold.coefficients) });
        }
        const collinearity = collinearityOutputs(rows, fitted.full.features, cohort.id, method, panel.id);
        collinearityPairwise.push(...collinearity.pairwiseRows); collinearityVif.push(...collinearity.vifRows); collinearitySummary.push(collinearity.summary);
      }
    }
  }

  if (metricsRows.length !== 24) throw new Error(`Expected 24 metric rows, found ${metricsRows.length}.`);
  if (predictionRows.length !== 2192) throw new Error(`Expected 2,192 prediction rows, found ${predictionRows.length}.`);
  const methodComparison = [];
  for (const cohort of COHORTS) for (const panel of PANELS) {
    const music = metricsRows.find((row) => row.cohort === cohort.id && row.panel === panel.id && row.method === 'MuSiC');
    const nnls = metricsRows.find((row) => row.cohort === cohort.id && row.panel === panel.id && row.method === 'NNLS');
    const musicDelta = Number(music.delta_adjusted); const nnlsDelta = Number(nnls.delta_adjusted);
    methodComparison.push({
      cohort: cohort.id, panel: panel.id, music_delta_adjusted: music.delta_adjusted, music_ci_low: music.delta_adjusted_ci_low, music_ci_high: music.delta_adjusted_ci_high, music_status: music.adjusted_status,
      nnls_delta_adjusted: nnls.delta_adjusted, nnls_ci_low: nnls.delta_adjusted_ci_low, nnls_ci_high: nnls.delta_adjusted_ci_high, nnls_status: nnls.adjusted_status,
      sign_concordant: Math.sign(musicDelta) === Math.sign(nnlsDelta) ? 'true' : 'false', status_concordant: music.adjusted_status === nnls.adjusted_status ? 'true' : 'false',
      method_dependent: music.adjusted_status !== nnls.adjusted_status || Math.sign(musicDelta) !== Math.sign(nnlsDelta) ? 'true' : 'false',
    });
  }
  const directionConcordance = methodDirectionConcordance(enrichedRows);
  const statusCounts = metricsRows.reduce((counts, row) => { counts[row.adjusted_status] = (counts[row.adjusted_status] ?? 0) + 1; return counts; }, {});
  const runSummary = {
    generated_at_utc: new Date().toISOString(), frozen_amendment: 'docs/route-a-cell-composition-adjustment-amendment-2026-11-24.md',
    input_sha256: { composition_long: sha256(COMPOSITION_LONG), composition_audit: sha256(COMPOSITION_AUDIT), unified_scores: sha256(UNIFIED_SCORES), gse121212_scores: sha256(GSE121212_SCORES), gse201827_scores: sha256(GSE201827_SCORES) },
    design: { cohorts: COHORTS.length, samples: 548, patients: 274, methods: METHODS, panels: PANELS.map((panel) => panel.id), cells: metricsRows.length, lambda: LAMBDA, cross_validation: 'leave-one-patient-out', bootstrap_replicates: BOOTSTRAP_REPLICATES, bootstrap_unit: 'patient pair; fixed out-of-fold predictions; no refitting', seed_rule: '2026112400 + cohort_index*100 + panel_index*20 + method_index*10' },
    status_counts: statusCounts,
    method_comparison_counts: { concordant: methodComparison.filter((row) => row.method_dependent === 'false').length, method_dependent: methodComparison.filter((row) => row.method_dependent === 'true').length },
    merged_ready: true,
  };
  writeCsv(path.join(OUT, 'route_a_composition_adjusted_metrics.csv'), metricsRows, Object.keys(metricsRows[0]));
  writeCsv(path.join(OUT, 'route_a_composition_adjusted_patient_predictions.csv'), predictionRows, Object.keys(predictionRows[0]));
  writeCsv(path.join(OUT, 'route_a_composition_adjusted_model_coefficients.csv'), coefficientRows, Object.keys(coefficientRows[0]));
  writeCsv(path.join(OUT, 'route_a_composition_method_comparison.csv'), methodComparison, Object.keys(methodComparison[0]));
  writeCsv(path.join(OUT, 'route_a_composition_direction_concordance.csv'), directionConcordance, Object.keys(directionConcordance[0]));
  writeCsv(path.join(OUT, 'route_a_collinearity_pairwise.csv'), collinearityPairwise, Object.keys(collinearityPairwise[0]));
  writeCsv(path.join(OUT, 'route_a_collinearity_vif.csv'), collinearityVif, Object.keys(collinearityVif[0]));
  writeCsv(path.join(OUT, 'route_a_collinearity_summary.csv'), collinearitySummary, Object.keys(collinearitySummary[0]));
  fs.writeFileSync(path.join(OUT, 'route_a_composition_adjusted_run_summary.json'), `${JSON.stringify(runSummary, null, 2)}\n`, 'utf8');
  console.log(JSON.stringify({ outputDirectory: path.relative(ROOT, OUT), metricsRows: metricsRows.length, predictionRows: predictionRows.length, coefficientRows: coefficientRows.length, statusCounts, methodComparison: runSummary.method_comparison_counts, durationSeconds: Math.round((Date.now() - startedAt) / 1000) }, null, 2));
}

main().catch((error) => { console.error(error.stack || error.message || String(error)); process.exitCode = 1; });
