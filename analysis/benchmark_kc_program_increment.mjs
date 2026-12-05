import fs from 'node:fs';
import path from 'node:path';
import zlib from 'node:zlib';
import readline from 'node:readline';
import crypto from 'node:crypto';
import { fileURLToPath } from 'node:url';

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const OUT = path.join(ROOT, 'data', 'integrated_validation', 'increment_stage_2026-11-19');
const LAMBDA = 1.0;
const BOOTSTRAP_REPLICATES = 2000;
const MIN_MEANINGFUL_DELTA_AUC = 0.03;

const INPUTS = {
  signature: 'data/signature/KC_proliferating_signature.csv',
  pairedScores: 'data/integrated_validation/paired_patient_scores.csv',
  geneProbeCoverage: 'data/integrated_validation/gene_probe_coverage.csv',
  gse14905Holdout: 'data/signature/GSE14905_holdout_score.csv',
  gse154200Expression: 'data/benchmark/score_stage_independent/GSE154200/target_gene_logcpm.csv',
  gse154200Metadata: 'data/benchmark/score_stage_independent/GSE154200/D2_sample_metadata.csv',
  gse154200FrozenScores: 'data/benchmark/score_stage_independent/GSE154200/increment_stage/D2_sample_scores.csv',
  gpl570: 'sources/raw/GPL570/GPL570.annot.gz',
  gpl96: 'sources/raw/GPL96/GPL96_full.txt',
  go: 'sources/raw/msigdb/c5.go.v2025.1.Hs.symbols.gmt',
  hallmark: 'sources/raw/msigdb/h.all.v2025.1.Hs.symbols.gmt',
};

const COHORTS = [
  {
    id: 'GSE14905',
    expectedPairs: 28,
    matrix: 'sources/raw/GSE14905/GSE14905_series_matrix.txt.gz',
    annotation: INPUTS.gpl570,
    transform: 'none',
    scoreMode: 'holdout_file',
  },
  {
    id: 'GSE41664',
    expectedPairs: 53,
    matrix: 'sources/raw/GSE41664/GSE41664_series_matrix.txt.gz',
    annotation: INPUTS.gpl570,
    transform: 'log2_floor_1',
    scoreMode: 'paired_file',
    metadata: 'data/benchmark/score_stage/GSE41664/sample_metadata_and_scores.csv',
    scoreMethod: 'frozen_reference_primary',
  },
  {
    id: 'GSE6710',
    expectedPairs: 13,
    matrix: 'sources/raw/GSE6710/GSE6710_series_matrix.txt.gz',
    annotation: INPUTS.gpl96,
    transform: 'log2_floor_1',
    scoreMode: 'paired_file',
    metadata: 'data/benchmark/score_stage/GSE6710/sample_metadata_and_scores.csv',
    scoreMethod: 'cohort_z_primary',
  },
  {
    id: 'GSE154200',
    expectedPairs: 88,
    transform: 'precomputed_logcpm_prior_2',
    scoreMode: 'paired_file',
    metadata: INPUTS.gse154200Metadata,
    scoreMethod: 'cohort_z_primary',
  },
];

const GENE_SETS = {
  KC_pathway: { term: 'GOBP_KERATINOCYTE_DIFFERENTIATION', file: INPUTS.go },
  Inflammatory: { term: 'HALLMARK_INFLAMMATORY_RESPONSE', file: INPUTS.hallmark },
  IFN_gamma: { term: 'HALLMARK_INTERFERON_GAMMA_RESPONSE', file: INPUTS.hallmark },
  Proliferation: { term: 'HALLMARK_E2F_TARGETS', file: INPUTS.hallmark },
};

const CORE4 = ['KRT16', 'Inflammatory', 'IFN_gamma', 'Proliferation'];
const GO4 = ['KC_pathway', 'Inflammatory', 'IFN_gamma', 'Proliferation'];

function parseCsv(text) {
  const rows = [];
  let row = [];
  let field = '';
  let quoted = false;
  for (let index = 0; index < text.length; index += 1) {
    const char = text[index];
    if (quoted) {
      if (char === '"' && text[index + 1] === '"') {
        field += '"';
        index += 1;
      } else if (char === '"') {
        quoted = false;
      } else {
        field += char;
      }
    } else if (char === '"') {
      quoted = true;
    } else if (char === ',') {
      row.push(field);
      field = '';
    } else if (char === '\n') {
      row.push(field.replace(/\r$/, ''));
      rows.push(row);
      row = [];
      field = '';
    } else {
      field += char;
    }
  }
  if (field.length > 0 || row.length > 0) {
    row.push(field.replace(/\r$/, ''));
    rows.push(row);
  }
  const headers = rows.shift() || [];
  return rows.filter((values) => values.some((value) => value.length > 0)).map((values) => {
    const record = {};
    headers.forEach((header, index) => { record[header] = values[index] ?? ''; });
    return record;
  });
}

function readCsv(relativePath) {
  return parseCsv(fs.readFileSync(path.join(ROOT, relativePath), 'utf8'));
}

function writeCsv(file, rows, columns) {
  const escape = (value) => {
    const text = value == null ? '' : String(value);
    return /[",\r\n]/.test(text) ? `"${text.replaceAll('"', '""')}"` : text;
  };
  fs.mkdirSync(path.dirname(file), { recursive: true });
  fs.writeFileSync(file, `${[columns.join(','), ...rows.map((row) => columns.map((column) => escape(row[column])).join(','))].join('\n')}\n`, 'utf8');
}

function sha256(relativePath) {
  return crypto.createHash('sha256').update(fs.readFileSync(path.join(ROOT, relativePath))).digest('hex').toUpperCase();
}

function openLines(relativePath) {
  const source = fs.createReadStream(path.join(ROOT, relativePath));
  const input = relativePath.endsWith('.gz') ? source.pipe(zlib.createGunzip()) : source;
  return { input, reader: readline.createInterface({ input, crlfDelay: Infinity }) };
}

function tabFields(line) {
  return line.split('\t').map((value) => {
    let clean = value.trim();
    if (clean.startsWith('"') && clean.endsWith('"')) clean = clean.slice(1, -1);
    return clean.replaceAll('""', '"');
  });
}

function finiteNumber(value) {
  if (value == null || value === '') return null;
  const number = Number(value);
  return Number.isFinite(number) ? number : null;
}

function finiteMean(values) {
  let sum = 0;
  let count = 0;
  for (const value of values) {
    if (!Number.isFinite(value)) continue;
    sum += value;
    count += 1;
  }
  return count > 0 ? sum / count : null;
}

function finiteSd(values) {
  const mean = finiteMean(values);
  if (mean == null) return null;
  let sum = 0;
  let count = 0;
  for (const value of values) {
    if (!Number.isFinite(value)) continue;
    sum += (value - mean) ** 2;
    count += 1;
  }
  return count > 1 ? Math.sqrt(sum / (count - 1)) : null;
}

function percentile(values, probability) {
  const sorted = values.filter(Number.isFinite).sort((a, b) => a - b);
  if (!sorted.length) return null;
  const position = (sorted.length - 1) * probability;
  const lower = Math.floor(position);
  const upper = Math.ceil(position);
  return lower === upper ? sorted[lower] : sorted[lower] + (sorted[upper] - sorted[lower]) * (position - lower);
}

function median(values) {
  return percentile(values, 0.5);
}

function formatNumber(value, digits = 6) {
  return Number.isFinite(value) ? Number(value).toFixed(digits) : '';
}

function readGmtTerm(relativePath, term) {
  const line = fs.readFileSync(path.join(ROOT, relativePath), 'utf8')
    .split(/\r?\n/)
    .find((candidate) => candidate.startsWith(`${term}\t`));
  if (!line) throw new Error(`GMT term not found: ${term}`);
  const fields = line.split('\t');
  return { term, url: fields[1], genes: [...new Set(fields.slice(2).map((gene) => gene.trim()).filter(Boolean))] };
}

async function parseAnnotation(relativePath, targetGenes) {
  const { reader, input } = openLines(relativePath);
  const bySymbol = new Map();
  let inTable = false;
  let headerSeen = false;
  let symbolIndex = -1;
  try {
    for await (const rawLine of reader) {
      const line = rawLine.replace(/^\uFEFF/, '');
      if (!inTable) {
        if (line === '!platform_table_begin') inTable = true;
        continue;
      }
      if (!headerSeen) {
        const headers = line.split('\t');
        symbolIndex = headers.findIndex((header) => /^gene[ _]symbol$/i.test(header.trim()));
        if (symbolIndex < 0) throw new Error(`No Gene symbol column in ${relativePath}`);
        headerSeen = true;
        continue;
      }
      if (line === '!platform_table_end') break;
      const fields = tabFields(line);
      const probe = fields[0];
      if (!probe) continue;
      const symbols = fields[symbolIndex].split('///').map((symbol) => symbol.trim()).filter((symbol) => targetGenes.has(symbol));
      for (const symbol of new Set(symbols)) {
        if (!bySymbol.has(symbol)) bySymbol.set(symbol, new Set());
        bySymbol.get(symbol).add(probe);
      }
    }
  } finally {
    input.destroy();
  }
  return bySymbol;
}

async function parseExpression(relativePath, wantedProbes, transform) {
  const { reader, input } = openLines(relativePath);
  const rows = new Map();
  let header = null;
  let inTable = false;
  try {
    for await (const rawLine of reader) {
      const line = rawLine.replace(/^\uFEFF/, '');
      if (!inTable) {
        if (line === '!series_matrix_table_begin') inTable = true;
        continue;
      }
      if (line === '!series_matrix_table_end') break;
      if (header == null) {
        header = tabFields(line).slice(1);
        continue;
      }
      const fields = tabFields(line);
      if (!wantedProbes.has(fields[0])) continue;
      const values = fields.slice(1).map(finiteNumber);
      rows.set(fields[0], transform === 'log2_floor_1'
        ? values.map((value) => Number.isFinite(value) ? Math.log2(Math.max(value, 1)) : null)
        : values);
    }
  } finally {
    input.destroy();
  }
  if (!header) throw new Error(`No expression header in ${relativePath}`);
  return { header, rows };
}

function collapseProbes(annotation, expression, genes, referenceIndices) {
  const values = new Map();
  for (const gene of genes) {
    const candidates = [...(annotation.get(gene) || [])].map((probe) => {
      const expressionValues = expression.rows.get(probe);
      if (!expressionValues) return null;
      const reference = referenceIndices.map((index) => expressionValues[index]);
      const finite = reference.filter(Number.isFinite).length;
      return { probe, expressionValues, finite, coverage: finite / referenceIndices.length, mean: finiteMean(reference) };
    }).filter(Boolean);
    const eligible = candidates.filter((candidate) => candidate.coverage >= 0.95 && Number.isFinite(candidate.mean));
    const pool = eligible.length ? eligible : candidates;
    pool.sort((a, b) => b.mean - a.mean || b.coverage - a.coverage || a.probe.localeCompare(b.probe));
    if (pool[0]) values.set(gene, pool[0].expressionValues);
  }
  return values;
}

function fitGeneStats(genes, geneValues, sampleIndices) {
  const stats = new Map();
  for (const gene of genes) {
    const values = geneValues.get(gene);
    if (!values) continue;
    const reference = sampleIndices.map((index) => values[index]).filter(Number.isFinite);
    const mean = finiteMean(reference);
    const sd = finiteSd(reference);
    if (mean != null && sd != null && sd > 0) stats.set(gene, { mean, sd });
  }
  return stats;
}

function scoreGeneSet(genes, geneValues, stats, sampleIndices) {
  return sampleIndices.map((sampleIndex) => {
    const z = genes.map((gene) => {
      const value = geneValues.get(gene)?.[sampleIndex];
      const stat = stats.get(gene);
      return stat && Number.isFinite(value) ? (value - stat.mean) / stat.sd : null;
    }).filter(Number.isFinite);
    return z.length ? z.reduce((sum, value) => sum + value, 0) / z.length : null;
  });
}

function aucFromRows(rows, predictionKey) {
  const usable = rows.filter((row) => row.label != null && Number.isFinite(Number(row[predictionKey])));
  const positives = usable.filter((row) => row.label === 1);
  const negatives = usable.filter((row) => row.label === 0);
  if (!positives.length || !negatives.length) return null;
  const ordered = usable.map((row) => ({ score: Number(row[predictionKey]), label: row.label })).sort((a, b) => a.score - b.score);
  let index = 0;
  while (index < ordered.length) {
    let end = index + 1;
    while (end < ordered.length && ordered[end].score === ordered[index].score) end += 1;
    const rank = ((index + 1) + end) / 2;
    for (let rankIndex = index; rankIndex < end; rankIndex += 1) ordered[rankIndex].rank = rank;
    index = end;
  }
  const rankSum = ordered.filter((row) => row.label === 1).reduce((sum, row) => sum + row.rank, 0);
  return (rankSum - positives.length * (positives.length + 1) / 2) / (positives.length * negatives.length);
}

function stableSigmoid(value) {
  if (value >= 0) return 1 / (1 + Math.exp(-value));
  const exp = Math.exp(value);
  return exp / (1 + exp);
}

function fitNonnegativeRidgeLogistic(xRows, labels, lambda) {
  if (xRows.length !== labels.length || xRows.length === 0) throw new Error('Inconsistent logistic training data.');
  const featureCount = xRows[0].length;
  const positiveFraction = (labels.reduce((sum, label) => sum + label, 0) + 0.5) / (labels.length + 1);
  const coefficients = [Math.log(positiveFraction / (1 - positiveFraction)), ...Array(featureCount).fill(0)];
  let converged = false;
  let iterations = 0;
  for (iterations = 1; iterations <= 5000; iterations += 1) {
    let maxChange = 0;
    for (let coefficientIndex = 0; coefficientIndex <= featureCount; coefficientIndex += 1) {
      let gradient = 0;
      let curvature = 0;
      for (let rowIndex = 0; rowIndex < xRows.length; rowIndex += 1) {
        const xRow = xRows[rowIndex];
        const x = coefficientIndex === 0 ? 1 : xRow[coefficientIndex - 1];
        const linear = coefficients[0] + xRow.reduce((sum, value, index) => sum + coefficients[index + 1] * value, 0);
        const probability = stableSigmoid(linear);
        gradient += x * (labels[rowIndex] - probability);
        curvature += x * x * probability * (1 - probability);
      }
      const penalty = coefficientIndex === 0 ? 0 : lambda;
      gradient -= penalty * coefficients[coefficientIndex];
      curvature += penalty;
      if (!(curvature > 1e-12)) continue;
      const newtonStep = Math.max(-10, Math.min(10, gradient / curvature));
      const previous = coefficients[coefficientIndex];
      const proposed = coefficientIndex === 0 ? previous + newtonStep : Math.max(0, previous + newtonStep);
      coefficients[coefficientIndex] = proposed;
      maxChange = Math.max(maxChange, Math.abs(proposed - previous));
    }
    if (maxChange < 1e-8) {
      converged = true;
      break;
    }
  }
  return { coefficients, converged, iterations };
}

function fitStandardization(rows, features) {
  return features.map((feature) => {
    const values = rows.map((row) => Number(row[feature])).filter(Number.isFinite);
    const mean = finiteMean(values);
    const sd = finiteSd(values);
    return { feature, mean, sd: sd != null && sd > 0 ? sd : 1, constant: !(sd > 0) };
  });
}

function standardizedVector(row, stats) {
  return stats.map((stat) => stat.constant ? 0 : (Number(row[stat.feature]) - stat.mean) / stat.sd);
}

function crossValidateByPatient(rows, features, cohortId, modelId) {
  const patientIds = [...new Set(rows.map((row) => row.patient_id))].sort();
  const predictions = [];
  const foldCoefficients = [];
  for (const patientId of patientIds) {
    const trainRows = rows.filter((row) => row.patient_id !== patientId);
    const testRows = rows.filter((row) => row.patient_id === patientId);
    const stats = fitStandardization(trainRows, features);
    const xTrain = trainRows.map((row) => standardizedVector(row, stats));
    const labels = trainRows.map((row) => row.label);
    const fit = fitNonnegativeRidgeLogistic(xTrain, labels, LAMBDA);
    foldCoefficients.push({
      cohort: cohortId,
      model_id: modelId,
      held_out_patient: patientId,
      intercept: fit.coefficients[0],
      coefficients: Object.fromEntries(features.map((feature, index) => [feature, fit.coefficients[index + 1]])),
      converged: fit.converged,
      iterations: fit.iterations,
    });
    for (const row of testRows) {
      const x = standardizedVector(row, stats);
      const linear = fit.coefficients[0] + x.reduce((sum, value, index) => sum + value * fit.coefficients[index + 1], 0);
      predictions.push({ ...row, model_id: modelId, prediction: stableSigmoid(linear) });
    }
  }
  return { predictions, foldCoefficients };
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

function patientBootstrap(predictionRows, modelIds, replicates, seed) {
  const byPatient = new Map();
  for (const row of predictionRows) {
    if (!byPatient.has(row.patient_id)) byPatient.set(row.patient_id, []);
    byPatient.get(row.patient_id).push(row);
  }
  const patientIds = [...byPatient.keys()].sort();
  const random = createSeededRandom(seed);
  const aucDraws = Object.fromEntries(modelIds.map((modelId) => [modelId, []]));
  const deltaDraws = Object.fromEntries(['core4', 'go4'].map((family) => [family, []]));
  for (let replicate = 0; replicate < replicates; replicate += 1) {
    const sampledRows = [];
    for (let index = 0; index < patientIds.length; index += 1) {
      const patientId = patientIds[Math.floor(random() * patientIds.length)];
      sampledRows.push(...byPatient.get(patientId));
    }
    const aucs = Object.fromEntries(modelIds.map((modelId) => [modelId, aucFromRows(sampledRows, modelId)]));
    for (const modelId of modelIds) if (Number.isFinite(aucs[modelId])) aucDraws[modelId].push(aucs[modelId]);
    for (const [family, baseline, combined] of [
      ['core4', 'baseline_core4', 'signature_plus_core4'],
      ['go4', 'baseline_go4', 'signature_plus_go4'],
    ]) {
      if (Number.isFinite(aucs[baseline]) && Number.isFinite(aucs[combined])) {
        deltaDraws[family].push(aucs[combined] - aucs[baseline]);
      }
    }
  }
  return { aucDraws, deltaDraws };
}

function bootstrapInterval(values) {
  return { low: percentile(values, 0.025), high: percentile(values, 0.975), replicates: values.length };
}

function coefficientSummary(foldCoefficients, features, cohortId, modelId) {
  return features.map((feature) => {
    const values = foldCoefficients.map((fold) => fold.coefficients[feature]).filter(Number.isFinite);
    return {
      cohort: cohortId,
      model_id: modelId,
      feature,
      folds: values.length,
      positive_folds: values.filter((value) => value > 1e-8).length,
      zero_folds: values.filter((value) => Math.abs(value) <= 1e-8).length,
      median_coefficient: formatNumber(median(values)),
      minimum_coefficient: formatNumber(values.length ? Math.min(...values) : null),
      maximum_coefficient: formatNumber(values.length ? Math.max(...values) : null),
    };
  });
}

function validateD2Rows(rows, expectedPairs, cohort) {
  const byPatient = new Map();
  const gsms = new Set();
  for (const row of rows) {
    if (!byPatient.has(row.patient_id)) byPatient.set(row.patient_id, []);
    byPatient.get(row.patient_id).push(row);
    if (gsms.has(row.gsm)) throw new Error(`${cohort}: duplicate GSM ${row.gsm}.`);
    gsms.add(row.gsm);
  }
  if (byPatient.size !== expectedPairs) throw new Error(`${cohort}: expected ${expectedPairs} patients, found ${byPatient.size}.`);
  for (const [patientId, patientRows] of byPatient) {
    const labels = patientRows.map((row) => Number(row.label)).sort();
    if (patientRows.length !== 2 || labels[0] !== 0 || labels[1] !== 1) {
      throw new Error(`${cohort}: patient ${patientId} lacks exactly one lesional and one nonlesional sample.`);
    }
  }
}

function hashSeed(text) {
  let hash = 2166136261;
  for (const char of text) {
    hash ^= char.charCodeAt(0);
    hash = Math.imul(hash, 16777619);
  }
  return hash >>> 0;
}

function loadGse14905Rows(holdoutRows) {
  const bySubject = new Map();
  for (const row of holdoutRows) {
    if (!['lesion', 'nonlesion'].includes(row.condition)) continue;
    if (!/^\d+$/.test(row.subject)) throw new Error(`Unexpected GSE14905 subject: ${row.subject}`);
    if (!bySubject.has(row.subject)) bySubject.set(row.subject, []);
    bySubject.get(row.subject).push(row);
  }
  const rows = [];
  for (const [subject, subjectRows] of [...bySubject.entries()].sort((a, b) => Number(a[0]) - Number(b[0]))) {
    const lesion = subjectRows.find((row) => row.condition === 'lesion');
    const nonlesion = subjectRows.find((row) => row.condition === 'nonlesion');
    if (!lesion || !nonlesion || subjectRows.length !== 2) continue;
    const pairId = `GSE14905_D2_${String(subject).padStart(3, '0')}`;
    for (const [row, tissue, label] of [[lesion, 'lesional', 1], [nonlesion, 'nonlesional', 0]]) {
      rows.push({
        cohort: 'GSE14905',
        patient_id: `GSE14905_${subject}`,
        pair_id: pairId,
        gsm: row.sample,
        title: row.title,
        tissue,
        label,
        program_signature: Number(row.score),
        score_method: 'GSE13355_frozen_holdout',
      });
    }
  }
  return rows;
}

function loadAffyMetadataRows(cohort) {
  return readCsv(cohort.metadata)
    .filter((row) => row.analysis_role === 'D2_lesional' || row.analysis_role === 'D2_nonlesional')
    .map((row) => ({
      cohort: cohort.id,
      patient_id: row.patient_id,
      pair_id: row.pair_id,
      gsm: row.gsm,
      title: row.title,
      tissue: row.tissue === 'lesional' ? 'lesional' : 'nonlesional',
      label: row.tissue === 'lesional' ? 1 : 0,
    }));
}

function loadGse154200MetadataRows(cohort) {
  return readCsv(cohort.metadata).map((row) => ({
    cohort: cohort.id,
    patient_id: row.patient_id,
    pair_id: row.pair_id,
    gsm: row.gsm,
    title: row.title,
    tissue: row.tissue === 'lesional' ? 'lesional' : 'nonlesional',
    label: Number(row.label),
  }));
}

function attachPairedProgramScores(rows, cohort, pairedRows) {
  const lookup = new Map(pairedRows
    .filter((row) => row.cohort === cohort.id && row.score_method === cohort.scoreMethod)
    .map((row) => [row.pair_id, row]));
  return rows.map((row) => {
    const paired = lookup.get(row.pair_id);
    if (!paired) throw new Error(`${cohort.id}: no ${cohort.scoreMethod} score for ${row.pair_id}.`);
    const programSignature = row.tissue === 'lesional' ? Number(paired.score_lesion) : Number(paired.score_nonlesion);
    if (!Number.isFinite(programSignature)) throw new Error(`${cohort.id}: invalid program score for ${row.gsm}.`);
    return { ...row, program_signature: programSignature, score_method: cohort.scoreMethod };
  });
}

async function loadAffyGeneValues(cohort, rows, targetGenes, annotation) {
  const wantedProbes = new Set([...annotation.values()].flatMap((probes) => [...probes]));
  const expression = await parseExpression(cohort.matrix, wantedProbes, cohort.transform);
  const indexByGsm = new Map(expression.header.map((gsm, index) => [gsm, index]));
  const referenceIndices = rows.map((row) => {
    const index = indexByGsm.get(row.gsm);
    if (index == null) throw new Error(`${cohort.id}: ${row.gsm} is absent from ${cohort.matrix}.`);
    return index;
  });
  const genesOnPlatform = [...targetGenes].filter((gene) => annotation.has(gene));
  const geneValues = collapseProbes(annotation, expression, genesOnPlatform, referenceIndices);
  return { geneValues, genesOnPlatform: new Set(genesOnPlatform), source: cohort.matrix };
}

function loadRnaSeqGeneValues(cohort, rows, targetGenes) {
  const table = parseCsv(fs.readFileSync(path.join(ROOT, INPUTS.gse154200Expression), 'utf8'));
  const columns = Object.keys(table[0] || {}).filter((column) => column !== 'gene');
  const columnIndex = new Map(columns.map((column, index) => [column, index + 1]));
  const missingTitles = rows.filter((row) => !columnIndex.has(row.title));
  if (missingTitles.length) throw new Error(`${cohort.id}: missing expression titles such as ${missingTitles[0].title}.`);
  const geneValues = new Map();
  for (const row of table) {
    const gene = String(row.gene || '').trim().toUpperCase();
    if (!targetGenes.has(gene)) continue;
    const valueList = Object.values(row).slice(1).map(finiteNumber);
    geneValues.set(gene, rows.map((metadataRow) => valueList[columnIndex.get(metadataRow.title) - 1]));
  }
  return { geneValues, genesOnPlatform: new Set(geneValues.keys()), source: INPUTS.gse154200Expression };
}

function coverageRow(cohort, id, term, sourceFile, sourceUrl, genes, geneValues, genesOnPlatform, sampleIndices) {
  const used = genes.filter((gene) => geneValues.has(gene));
  const stable = used.filter((gene) => {
    const stats = fitGeneStats([gene], geneValues, sampleIndices);
    return stats.has(gene);
  });
  return {
    cohort,
    gene_set_id: id,
    term,
    source_file: sourceFile,
    source_url: sourceUrl,
    genes_in_set: genes.length,
    genes_on_platform: genes.filter((gene) => genesOnPlatform.has(gene)).length,
    genes_used: stable.length,
    coverage_percent: genes.length ? (stable.length / genes.length) * 100 : 0,
    finite_scores: sampleIndices.length,
    missing_genes: genes.filter((gene) => !stable.includes(gene)).join(';'),
  };
}

function frozenProgramCoverageRow(cohort, signatureGenes, sampleIndices, platformGeneCount) {
  if (cohort === 'GSE14905') {
    return {
      cohort,
      gene_set_id: 'KC_program',
      term: '30-gene KC-proliferating program',
      source_file: INPUTS.gse14905Holdout,
      source_url: '',
      genes_in_set: signatureGenes.length,
      genes_on_platform: signatureGenes.length,
      genes_used: signatureGenes.length,
      coverage_percent: 100,
      finite_scores: sampleIndices.length,
      missing_genes: '',
    };
  }

  const auditRows = readCsv(INPUTS.geneProbeCoverage).filter((row) => row.cohort === cohort);
  if (auditRows.length !== signatureGenes.length) {
    throw new Error(`${cohort}: frozen program coverage audit contains ${auditRows.length}/${signatureGenes.length} genes.`);
  }
  const usedRows = auditRows.filter((row) => String(row.present).toUpperCase() === 'TRUE');
  const missingRows = auditRows.filter((row) => String(row.present).toUpperCase() !== 'TRUE');
  const genesOnPlatform = cohort === 'GSE6710' ? platformGeneCount : signatureGenes.length;
  return {
    cohort,
    gene_set_id: 'KC_program',
    term: '30-gene KC-proliferating program',
    source_file: INPUTS.geneProbeCoverage,
    source_url: '',
    genes_in_set: signatureGenes.length,
    genes_on_platform: genesOnPlatform,
    genes_used: usedRows.length,
    coverage_percent: (usedRows.length / signatureGenes.length) * 100,
    finite_scores: sampleIndices.length,
    missing_genes: missingRows.map((row) => row.gene).join(';'),
  };
}

function enrichBaselineScores(rows, geneData, geneSetDefinitions, signatureGenes) {
  const geneValues = geneData.geneValues;
  const sampleIndices = rows.map((_, index) => index);
  const signatureGenesOnPlatform = signatureGenes.filter((gene) => geneData.genesOnPlatform.has(gene)).length;
  const coverageRows = [
    frozenProgramCoverageRow(rows[0].cohort, signatureGenes, sampleIndices, signatureGenesOnPlatform),
    coverageRow(rows[0].cohort, 'KRT16', 'KRT16 single-gene baseline', 'single gene', '', ['KRT16'], geneValues, new Set(geneValues.keys()), sampleIndices),
  ];
  for (const [id, definition] of Object.entries(geneSetDefinitions)) {
    const availableGenes = definition.genes.filter((gene) => geneValues.has(gene));
    const stats = fitGeneStats(availableGenes, geneValues, sampleIndices);
    const scored = scoreGeneSet(availableGenes, geneValues, stats, sampleIndices);
    rows.forEach((row, index) => { row[id] = scored[index]; });
    coverageRows.push(coverageRow(rows[0].cohort, id, definition.term, definition.file, definition.url, definition.genes, geneValues, new Set(geneValues.keys()), sampleIndices));
  }
  const krtStats = fitGeneStats(['KRT16'], geneValues, sampleIndices);
  const krtScores = scoreGeneSet(['KRT16'], geneValues, krtStats, sampleIndices);
  rows.forEach((row, index) => { row.KRT16 = krtScores[index]; });
  const required = ['program_signature', ...CORE4, ...GO4];
  for (const row of rows) {
    for (const feature of required) {
      if (!Number.isFinite(Number(row[feature]))) throw new Error(`${row.cohort}: missing ${feature} in ${row.gsm}.`);
    }
  }
  return coverageRows;
}

async function loadCohort(cohort, context) {
  let rows;
  if (cohort.scoreMode === 'holdout_file') {
    rows = loadGse14905Rows(context.holdoutRows);
  } else {
    rows = cohort.id === 'GSE154200' ? loadGse154200MetadataRows(cohort) : loadAffyMetadataRows(cohort);
    rows = attachPairedProgramScores(rows, cohort, context.pairedRows);
  }
  validateD2Rows(rows, cohort.expectedPairs, cohort.id);
  const geneData = cohort.id === 'GSE154200'
    ? loadRnaSeqGeneValues(cohort, rows, context.targetGenes)
    : await loadAffyGeneValues(cohort, rows, context.targetGenes, context.annotationByPath.get(cohort.annotation));
  const coverageRows = enrichBaselineScores(rows, geneData, context.geneSetDefinitions, context.signatureGenes);
  return { rows, coverageRows, geneData };
}

function incrementStatus(interval) {
  if (Number.isFinite(interval.low) && interval.low >= MIN_MEANINGFUL_DELTA_AUC) return 'supported';
  if (Number.isFinite(interval.high) && interval.high < MIN_MEANINGFUL_DELTA_AUC) return 'not_supported';
  return 'uncertain';
}

function evaluateCohort(cohort, rows) {
  const expectedSignatureAuc = {
    GSE14905: 1.000000,
    GSE41664: 0.997864,
    GSE6710: 1.000000,
    GSE154200: 0.990702,
  }[cohort.id];
  const originalSignatureAuc = aucFromRows(rows, 'program_signature');
  if (Math.abs(originalSignatureAuc - expectedSignatureAuc) >= 1e-6) {
    throw new Error(`${cohort.id}: original signature AUC ${originalSignatureAuc} does not match frozen ${expectedSignatureAuc}.`);
  }

  const models = {
    signature_only: { features: ['program_signature'], fit: null },
    baseline_core4: { features: CORE4, fit: crossValidateByPatient(rows, CORE4, cohort.id, 'baseline_core4') },
    signature_plus_core4: { features: ['program_signature', ...CORE4], fit: crossValidateByPatient(rows, ['program_signature', ...CORE4], cohort.id, 'signature_plus_core4') },
    baseline_go4: { features: GO4, fit: crossValidateByPatient(rows, GO4, cohort.id, 'baseline_go4') },
    signature_plus_go4: { features: ['program_signature', ...GO4], fit: crossValidateByPatient(rows, ['program_signature', ...GO4], cohort.id, 'signature_plus_go4') },
  };

  const predictionByModel = { signature_only: new Map(rows.map((row) => [row.gsm, Number(row.program_signature)])) };
  for (const [modelId, definition] of Object.entries(models)) {
    if (!definition.fit) continue;
    predictionByModel[modelId] = new Map(definition.fit.predictions.map((row) => [row.gsm, row.prediction]));
  }
  const predictionRows = rows.map((row) => {
    const output = {
      cohort: cohort.id,
      patient_id: row.patient_id,
      pair_id: row.pair_id,
      gsm: row.gsm,
      tissue: row.tissue,
      label: row.label,
      score_method: row.score_method,
    };
    for (const modelId of Object.keys(models)) output[modelId] = predictionByModel[modelId].get(row.gsm);
    return output;
  });
  const modelIds = Object.keys(models);
  for (const row of predictionRows) {
    for (const modelId of modelIds) {
      if (!Number.isFinite(row[modelId])) throw new Error(`${cohort.id}: missing ${modelId} prediction for ${row.gsm}.`);
    }
  }

  const seed = hashSeed(`20261119|KC_program_increment|${cohort.id}`);
  const bootstrap = patientBootstrap(predictionRows, modelIds, BOOTSTRAP_REPLICATES, seed);
  const pointAucs = Object.fromEntries(modelIds.map((modelId) => [modelId, aucFromRows(predictionRows, modelId)]));
  const intervals = Object.fromEntries(modelIds.map((modelId) => [modelId, bootstrapInterval(bootstrap.aucDraws[modelId])]));
  const deltaIntervals = {
    core4: bootstrapInterval(bootstrap.deltaDraws.core4),
    go4: bootstrapInterval(bootstrap.deltaDraws.go4),
  };
  for (const modelId of modelIds) {
    if (intervals[modelId].replicates !== BOOTSTRAP_REPLICATES) throw new Error(`${cohort.id}: ${modelId} has ${intervals[modelId].replicates} bootstrap AUC replicates.`);
  }
  for (const family of ['core4', 'go4']) {
    if (deltaIntervals[family].replicates !== BOOTSTRAP_REPLICATES) throw new Error(`${cohort.id}: ${family} has ${deltaIntervals[family].replicates} bootstrap delta replicates.`);
  }

  const modelRows = modelIds.map((modelId) => {
    const family = modelId.endsWith('core4') ? 'core4' : modelId.endsWith('go4') ? 'go4' : '';
    const isIncrement = modelId === 'signature_plus_core4' || modelId === 'signature_plus_go4';
    const baselineId = modelId === 'signature_plus_core4' ? 'baseline_core4' : modelId === 'signature_plus_go4' ? 'baseline_go4' : '';
    const delta = isIncrement ? pointAucs[modelId] - pointAucs[baselineId] : null;
    return {
      cohort: cohort.id,
      comparison_family: family,
      model_id: modelId,
      baseline_model_id: baselineId,
      features: models[modelId].features.join(';'),
      patients: cohort.expectedPairs,
      samples: rows.length,
      feature_count: models[modelId].features.length,
      oof_auc: formatNumber(pointAucs[modelId]),
      auc_ci_low: formatNumber(intervals[modelId].low),
      auc_ci_high: formatNumber(intervals[modelId].high),
      delta_auc: isIncrement ? formatNumber(delta) : '',
      delta_ci_low: isIncrement ? formatNumber(deltaIntervals[family].low) : '',
      delta_ci_high: isIncrement ? formatNumber(deltaIntervals[family].high) : '',
      min_meaningful_delta: isIncrement ? MIN_MEANINGFUL_DELTA_AUC : '',
      incremental_status: isIncrement ? incrementStatus(deltaIntervals[family]) : '',
    };
  });

  const featureRows = [
    ['program_signature', '30-gene KC-proliferating program'],
    ['KRT16', 'KRT16 single gene'],
    ['KC_pathway', 'GOBP_KERATINOCYTE_DIFFERENTIATION'],
    ['Inflammatory', 'HALLMARK_INFLAMMATORY_RESPONSE'],
    ['IFN_gamma', 'HALLMARK_INTERFERON_GAMMA_RESPONSE'],
    ['Proliferation', 'HALLMARK_E2F_TARGETS'],
  ].map(([feature, label]) => ({
    cohort: cohort.id,
    feature,
    feature_label: label,
    patients: cohort.expectedPairs,
    samples: rows.length,
    auc: formatNumber(aucFromRows(rows, feature)),
  }));

  const sampleRows = rows.map((row) => ({
    cohort: cohort.id,
    patient_id: row.patient_id,
    pair_id: row.pair_id,
    gsm: row.gsm,
    title: row.title,
    tissue: row.tissue,
    label: row.label,
    score_method: row.score_method,
    program_signature: formatNumber(row.program_signature),
    KRT16: formatNumber(row.KRT16),
    KC_pathway: formatNumber(row.KC_pathway),
    Inflammatory: formatNumber(row.Inflammatory),
    IFN_gamma: formatNumber(row.IFN_gamma),
    Proliferation: formatNumber(row.Proliferation),
  }));

  const coefficientRows = [];
  const convergenceRows = [];
  for (const modelId of ['baseline_core4', 'signature_plus_core4', 'baseline_go4', 'signature_plus_go4']) {
    const fit = models[modelId].fit;
    coefficientRows.push(...coefficientSummary(fit.foldCoefficients, models[modelId].features, cohort.id, modelId));
    for (const fold of fit.foldCoefficients.filter((candidate) => !candidate.converged)) {
      convergenceRows.push({ cohort: cohort.id, model_id: modelId, held_out_patient: fold.held_out_patient, iterations: fold.iterations });
    }
  }

  const longRows = [];
  for (const row of predictionRows) {
    for (const modelId of modelIds) {
      longRows.push({
        cohort: cohort.id,
        patient_id: row.patient_id,
        pair_id: row.pair_id,
        gsm: row.gsm,
        tissue: row.tissue,
        label: row.label,
        model_id: modelId,
        prediction: formatNumber(row[modelId]),
      });
    }
  }

  const coreDelta = pointAucs.signature_plus_core4 - pointAucs.baseline_core4;
  const goDelta = pointAucs.signature_plus_go4 - pointAucs.baseline_go4;
  return {
    modelRows,
    featureRows,
    sampleRows,
    coefficientRows,
    convergenceRows,
    longRows,
    summary: {
      pairs: cohort.expectedPairs,
      samples: rows.length,
      original_program_auc: formatNumber(originalSignatureAuc),
      core4: {
        baseline_auc: formatNumber(pointAucs.baseline_core4),
        combined_auc: formatNumber(pointAucs.signature_plus_core4),
        delta_auc: formatNumber(coreDelta),
        delta_ci: [formatNumber(deltaIntervals.core4.low), formatNumber(deltaIntervals.core4.high)],
        status: incrementStatus(deltaIntervals.core4),
      },
      go4: {
        baseline_auc: formatNumber(pointAucs.baseline_go4),
        combined_auc: formatNumber(pointAucs.signature_plus_go4),
        delta_auc: formatNumber(goDelta),
        delta_ci: [formatNumber(deltaIntervals.go4.low), formatNumber(deltaIntervals.go4.high)],
        status: incrementStatus(deltaIntervals.go4),
      },
    },
  };
}

async function main() {
  const startedAt = Date.now();
  const signatureRows = readCsv(INPUTS.signature);
  if (signatureRows.length !== 30) throw new Error(`Expected 30 signature genes, found ${signatureRows.length}.`);
  const signatureGenes = signatureRows.map((row) => row.gene);
  const geneSetDefinitions = Object.fromEntries(Object.entries(GENE_SETS).map(([id, definition]) => [id, { ...definition, ...readGmtTerm(definition.file, definition.term) }]));
  const targetGenes = new Set([...signatureGenes, 'KRT16', ...Object.values(geneSetDefinitions).flatMap((definition) => definition.genes)]);

  const annotationByPath = new Map();
  for (const annotationPath of new Set(COHORTS.map((cohort) => cohort.annotation).filter(Boolean))) {
    annotationByPath.set(annotationPath, await parseAnnotation(annotationPath, targetGenes));
  }
  const context = {
    signatureGenes,
    geneSetDefinitions,
    targetGenes,
    annotationByPath,
    holdoutRows: readCsv(INPUTS.gse14905Holdout),
    pairedRows: readCsv(INPUTS.pairedScores),
  };

  const cohortResults = [];
  for (const cohort of COHORTS) {
    console.error(`Loading ${cohort.id}...`);
    const loaded = await loadCohort(cohort, context);
    console.error(`Evaluating ${cohort.id} (${cohort.expectedPairs} pairs)...`);
    const evaluation = evaluateCohort(cohort, loaded.rows);
    cohortResults.push({ cohort, loaded, evaluation });
  }

  const totalPairs = cohortResults.reduce((sum, entry) => sum + entry.evaluation.summary.pairs, 0);
  const totalSamples = cohortResults.reduce((sum, entry) => sum + entry.evaluation.summary.samples, 0);
  if (totalPairs !== 182 || totalSamples !== 364) throw new Error(`Expected 182 pairs / 364 samples, found ${totalPairs} / ${totalSamples}.`);
  const convergenceRows = cohortResults.flatMap((entry) => entry.evaluation.convergenceRows);
  if (convergenceRows.length) throw new Error(`Found ${convergenceRows.length} non-converged model folds.`);

  fs.mkdirSync(OUT, { recursive: true });
  const coverageRows = cohortResults.flatMap((entry) => entry.loaded.coverageRows);
  const sampleRows = cohortResults.flatMap((entry) => entry.evaluation.sampleRows);
  const featureRows = cohortResults.flatMap((entry) => entry.evaluation.featureRows);
  const modelRows = cohortResults.flatMap((entry) => entry.evaluation.modelRows);
  const coefficientRows = cohortResults.flatMap((entry) => entry.evaluation.coefficientRows);
  const longRows = cohortResults.flatMap((entry) => entry.evaluation.longRows);

  writeCsv(path.join(OUT, 'baseline_gene_coverage.csv'), coverageRows, [
    'cohort', 'gene_set_id', 'term', 'source_file', 'source_url', 'genes_in_set', 'genes_on_platform', 'genes_used',
    'coverage_percent', 'finite_scores', 'missing_genes',
  ]);
  writeCsv(path.join(OUT, 'sample_level_scores.csv'), sampleRows, [
    'cohort', 'patient_id', 'pair_id', 'gsm', 'title', 'tissue', 'label', 'score_method', 'program_signature',
    'KRT16', 'KC_pathway', 'Inflammatory', 'IFN_gamma', 'Proliferation',
  ]);
  writeCsv(path.join(OUT, 'feature_auc.csv'), featureRows, ['cohort', 'feature', 'feature_label', 'patients', 'samples', 'auc']);
  writeCsv(path.join(OUT, 'increment_model_metrics.csv'), modelRows, [
    'cohort', 'comparison_family', 'model_id', 'baseline_model_id', 'features', 'patients', 'samples', 'feature_count',
    'oof_auc', 'auc_ci_low', 'auc_ci_high', 'delta_auc', 'delta_ci_low', 'delta_ci_high', 'min_meaningful_delta', 'incremental_status',
  ]);
  writeCsv(path.join(OUT, 'increment_coefficient_summary.csv'), coefficientRows, [
    'cohort', 'model_id', 'feature', 'folds', 'positive_folds', 'zero_folds', 'median_coefficient', 'minimum_coefficient', 'maximum_coefficient',
  ]);
  writeCsv(path.join(OUT, 'increment_patient_predictions_long.csv'), longRows, [
    'cohort', 'patient_id', 'pair_id', 'gsm', 'tissue', 'label', 'model_id', 'prediction',
  ]);
  writeCsv(path.join(OUT, 'model_convergence_failures.csv'), convergenceRows, ['cohort', 'model_id', 'held_out_patient', 'iterations']);

  const inputPaths = [
    INPUTS.signature, INPUTS.pairedScores, INPUTS.geneProbeCoverage, INPUTS.gse14905Holdout, INPUTS.gse154200Expression, INPUTS.gse154200Metadata,
    INPUTS.gse154200FrozenScores, INPUTS.gpl570, INPUTS.gpl96, INPUTS.go, INPUTS.hallmark,
    'sources/raw/GSE14905/GSE14905_series_matrix.txt.gz', 'sources/raw/GSE41664/GSE41664_series_matrix.txt.gz', 'sources/raw/GSE6710/GSE6710_series_matrix.txt.gz',
  ];
  const summary = {
    generatedAt: new Date().toISOString(),
    status: 'KC_PROGRAM_INCREMENT_COMPLETED',
    scope: 'Four-cohort D2 benchmark of a fixed positive-direction 30-gene KC-proliferating program against simple KRT16/GO/Hallmark biology baselines. No manuscript, cover letter, submission package, payment, or upload was changed.',
    endpoint: 'D2: lesional skin = 1 and paired nonlesional skin from the same patient = 0.',
    rules: {
      signature: '30-gene program fixed before this analysis; positive direction preserved; no gene reselection or sign reversal.',
      programCoverage: 'Program coverage is taken from the frozen scoring audit for each cohort. Baseline feature coverage is calculated independently from the expression matrix used in this benchmark.',
      coreBaseline: 'KRT16 + HALLMARK_INFLAMMATORY_RESPONSE + HALLMARK_INTERFERON_GAMMA_RESPONSE + HALLMARK_E2F_TARGETS.',
      sensitivityBaseline: 'GOBP_KERATINOCYTE_DIFFERENTIATION replaces KRT16; the other three features are unchanged.',
      model: `Nonnegative ridge logistic regression, unpenalized intercept, lambda=${LAMBDA}.`,
      crossValidation: 'Leave-one-patient-out; both paired samples from the held-out patient are excluded from training.',
      uncertainty: `Patient-level bootstrap, ${BOOTSTRAP_REPLICATES} replicates, percentile 95% CI.`,
      decisionRule: `Increment supported only if the Delta AUC 95% CI lower bound is >= ${MIN_MEANINGFUL_DELTA_AUC}; not_supported if the upper bound is < ${MIN_MEANINGFUL_DELTA_AUC}; otherwise uncertain.`,
      interpretationLimit: 'This is a task-matched benchmark, not proof of a unique diagnostic biomarker, clinical utility, treatment response, or biological redundancy.',
    },
    totals: { pairs: totalPairs, samples: totalSamples },
    cohorts: Object.fromEntries(cohortResults.map((entry) => [entry.cohort.id, {
      ...entry.evaluation.summary,
      coverage: Object.fromEntries(entry.loaded.coverageRows.map((row) => [row.gene_set_id, `${row.genes_used}/${row.genes_in_set}`])),
    }])),
    convergenceFailures: convergenceRows.length,
    bootstrapReplicates: BOOTSTRAP_REPLICATES,
    inputs: Object.fromEntries(inputPaths.map((file) => [file, sha256(file)])),
    outputs: {
      coverage: 'data/integrated_validation/increment_stage_2026-11-19/baseline_gene_coverage.csv',
      sampleScores: 'data/integrated_validation/increment_stage_2026-11-19/sample_level_scores.csv',
      featureAuc: 'data/integrated_validation/increment_stage_2026-11-19/feature_auc.csv',
      modelMetrics: 'data/integrated_validation/increment_stage_2026-11-19/increment_model_metrics.csv',
      coefficientSummary: 'data/integrated_validation/increment_stage_2026-11-19/increment_coefficient_summary.csv',
      predictions: 'data/integrated_validation/increment_stage_2026-11-19/increment_patient_predictions_long.csv',
      convergenceFailures: 'data/integrated_validation/increment_stage_2026-11-19/model_convergence_failures.csv',
    },
    runtimeSeconds: (Date.now() - startedAt) / 1000,
  };
  fs.writeFileSync(path.join(OUT, 'run_summary.json'), `${JSON.stringify(summary, null, 2)}\n`, 'utf8');
  console.log(JSON.stringify({
    status: summary.status,
    totals: summary.totals,
    cohorts: Object.fromEntries(Object.entries(summary.cohorts).map(([cohort, values]) => [cohort, {
      original_program_auc: values.original_program_auc,
      core4: values.core4,
      go4: values.go4,
      coverage: values.coverage,
    }])),
    convergenceFailures: summary.convergenceFailures,
    runtimeSeconds: summary.runtimeSeconds,
  }, null, 2));
}

main().catch((error) => {
  console.error(error.stack || error.message);
  process.exitCode = 1;
});
