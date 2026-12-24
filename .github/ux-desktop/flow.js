'use strict';
// The proteomics DIA (limpa) route driven on screen; the selectors are those of tests/testthat/helper-e2e-browser.R.
const fs = require('fs');
const path = require('path');
const L = require('./lib');
const log = L.log;

const P = 'proteomics_workflow-';
const id = {
  imp: (x) => `${P}setup_import-${x}`,
  des: (x) => `${P}design_matrix-builder-${x}`,
  qc: (x) => `${P}quality_control-${x}`,
  norm: (x) => `${P}normalization-${x}`,
  da: (x) => `${P}differential_expression-${x}`,
  sum: (x) => `${P}session_summary-${x}`,
};
const SMALL = path.resolve(L.HERE, '..', '..', 'tests', 'testdata', 'e2e', 'prot_dia_limpa');
const small = { report: path.join(SMALL, 'report.tsv'), fasta: path.join(SMALL, 'proteins.fasta') };
const SAMPLES = { WT: ['WT_1', 'WT_2', 'WT_3', 'WT_4'], KO: ['KO_1', 'KO_2', 'KO_3', 'KO_4'] };

// A larger synthetic DIA-NN report, so that a step runs long enough to be interrupted. Random numbers, made-up accessions.
function bigData(nProtein = 8000, nPrecursor = 6) {
  const dir = path.join(L.WORK, 'bigdata');
  const report = path.join(dir, 'report.tsv'); const fasta = path.join(dir, 'proteins.fasta');
  if (fs.existsSync(report) && fs.existsSync(fasta)) return { report, fasta };
  fs.mkdirSync(dir, { recursive: true });
  let seed = 12345;
  const rnd = () => { seed = (seed * 48271) % 2147483647; return seed / 2147483647; };
  const AA = 'ACDEFGHILMNPQSTVWY';
  const header = fs.readFileSync(small.report, 'utf8').split('\n')[0].split('\t');
  const out = fs.openSync(report, 'w'); const fa = fs.openSync(fasta, 'w');
  fs.writeSync(out, `${header.join('\t')}\n`);
  for (let i = 1; i <= nProtein; i++) {
    const acc = `P${String(i).padStart(5, '0')}`;
    let seq = 'M'; let rows = '';
    const base = 9 + 6 * rnd();
    for (let k = 0; k < nPrecursor; k++) {
      let pep = '';
      const len = 8 + Math.floor(rnd() * 8);
      for (let j = 0; j < len; j++) pep += AA[Math.floor(rnd() * AA.length)];
      pep += 'K'; seq += pep;
      const level = base + (rnd() - 0.5) * 3;
      for (const [group, samples] of Object.entries(SAMPLES)) {
        for (const run of samples) {
          const y = level + (rnd() - 0.5) * 0.8 + (group === 'KO' && i % 10 === 0 ? 1.2 : 0);
          if (rnd() < 1 / (1 + Math.exp(2 * (y - 9)))) continue;
          const q = 2 ** (y + 4);
          const v = { Run: run, 'Protein.Group': acc, 'Protein.Ids': acc, 'Protein.Names': `SYN${i}_HUMAN`, Genes: `GENE${i}`, 'Modified.Sequence': pep,
            'Stripped.Sequence': pep, 'Precursor.Id': `${pep}2`, 'Precursor.Charge': 2, 'Q.Value': 0.002, 'Global.Q.Value': 0.001, 'PG.Q.Value': 0.002,
            'Global.PG.Q.Value': 0.001, Proteotypic: 1, 'Precursor.Quantity': q.toFixed(1), 'Precursor.Normalised': q.toFixed(1) };
          rows += `${header.map((h) => (h.trim() in v ? v[h.trim()] : '')).join('\t')}\n`;
        }
      }
    }
    fs.writeSync(out, rows);
    fs.writeSync(fa, `>sp|${acc}|SYN${i}_HUMAN Synthetic protein ${i} OS=Homo sapiens OX=9606 GN=GENE${i} PE=1 SV=1\n${seq}\n`);
  }
  fs.closeSync(out); fs.closeSync(fa);
  L.log('synthetic report', { proteins: nProtein, bytes: fs.statSync(report).size });
  return { report, fasta };
}

async function timed(what, fn) {
  const t = Date.now();
  await fn();
  L.log('took', what, `${((Date.now() - t) / 1000).toFixed(1)} s`);
}
const tab = async (page, value) => { await page.click(`[id="${P}workflow_tabs"] a[data-value="${value}"]`, 120000); };

async function home(page) {
  await page.testid('tile-proteomics');
  await page.testid('btn-start-analysis');
  await page.waitFor("document.getElementById('project_dir')", 30000, 'the setup window');
  await L.sleep(1000);
}
// existing: 'reuse' presses Use Existing Project when the window asks.
async function setup(page, label, dir, { pictures } = {}) {
  fs.mkdirSync(dir, { recursive: true });
  await page.set('experiment_label', label);
  await page.set('project_dir', dir.replace(/\\/g, '/'));
  await page.testid('btn-confirm-setup');
  await L.sleep(2500);
  if (await page.eval("!!document.querySelector('[data-testid=\"btn-reuse-project\"]')")) {
    if (pictures) L.shot(`${pictures}-project-exists`);
    await page.notes('project exists');
    await page.testid('btn-reuse-project');
  }
  await page.waitFor("document.querySelector('[data-testid=\"prot-tab-setup\"]')", 90000, 'the proteomics page');
  await page.idle(1500);
}
// The committed UniProt table of the test suite, so that the made-up accessions are not looked up on the web.
function uniprotCache(dir, label) {
  const target = path.join(dir, label, 'results', 'proteomics', 'cache', 'uniprot_annotations');
  fs.mkdirSync(target, { recursive: true });
  const rscript = L.WIN ? path.join(L.APPDIR, 'resources', 'runtime', 'R', 'bin', 'Rscript.exe') : path.join(L.APPDIR, 'app', 'resources', 'runtime', 'bin', 'Rscript');
  const src = path.resolve(L.HERE, '..', '..', 'tests', 'testdata', 'gui-entry', 'uniprot', 'uniprot_annotations.RDS');
  L.sh(rscript, ['--vanilla', '-e', 'a<-commandArgs(TRUE);x<-readRDS(a[1]);attr(x,"organism_term")<-"taxonomy_id";saveRDS(x,a[2])', src, path.join(target, 'uniprot_annotations.RDS')]);
}
async function importFields(page, data) {
  await page.set(id.imp('search_results_typed'), data.report.replace(/\\/g, '/'));
  await L.sleep(1500);
  await page.set(id.imp('fasta_file_typed'), data.fasta.replace(/\\/g, '/'));
  await L.sleep(1000);
  await page.set(id.imp('format_override'), 'diann');
  await page.set(id.imp('dia_route'), 'DIA_LIMPA');
  await L.sleep(1000);
}
async function importData(page, data) {
  await importFields(page, data);
  await timed('import', async () => { await page.testid('prot-import-process'); await L.sleep(3000); await page.idle(4000, 600000); });
  await page.notes('after import');
}
async function design(page) {
  await tab(page, 'design');
  await page.waitFor("document.querySelector('[data-testid=\"prot-tab-design\"]')", 60000, 'the design page');
  await page.set(id.des('main_tabs'), 'Factors');
  for (const g of Object.keys(SAMPLES)) { await page.set(id.des('new_factor'), g); await page.clickId(id.des('add_factor')); }
  await page.set(id.des('main_tabs'), 'Assign Metadata');
  const runs = await page.options(id.des('selected_runs'));
  for (const [g, samples] of Object.entries(SAMPLES)) {
    const chosen = samples.map((s) => runs.find((r) => r.toLowerCase() === s.toLowerCase() || r.toLowerCase().endsWith(`_${s.toLowerCase()}`)) || s);
    await page.select(id.des('selected_runs'), chosen);
    await page.select(id.des('factor1_select'), [g], false);
    await page.clickId(id.des('assign_metadata'));
  }
  await page.set(id.des('main_tabs'), 'Contrasts');
  await page.select(id.des('contrast_group1'), ['KO'], false);
  await page.select(id.des('contrast_group2'), ['WT'], false);
  await page.clickId(id.des('add_contrast'));
  await page.clickId(id.des('save_results'));
  await page.idle(3000, 180000);
}
const QC = [
  ['Peptide QC', 'peptide_qc-peptide_filter_tabs', [['Q-Value Filter', 'peptide_qc-qvalue_filter-apply_qvalue_filter'], ['Precursor Rollup', 'peptide_qc-rollup-apply_rollup'],
    ['Log2 Matrix', 'peptide_qc-log2_matrix-apply_log2_matrix'], ['Peptide Accession Cleanup', 'peptide_qc-accession_cleanup-apply_peptide_accession']]],
  ['Protein QC', 'protein_qc-protein_filter_tabs', [['DPC Quantification', 'protein_qc-dpc_quant-apply_dpc_quant'], ['Between-Sample Normalisation', 'protein_qc-normalisation-apply_protein_normalisation'],
    ['Peptide Count Filter', 'protein_qc-peptide_count-apply_peptide_count']]],
];
// stopBefore: an apply id; the route stops on its sub-tab without pressing it and returns its id.
async function qc(page, stopBefore) {
  await tab(page, 'qc');
  await page.waitFor("document.querySelector('[data-testid=\"prot-tab-qc\"]')", 60000, 'the QC page');
  for (const [title, tabs, steps] of QC) {
    await page.set(id.qc('qc_tabs_lfq'), title);
    for (const [sub, action] of steps) {
      await page.set(id.qc(tabs), sub);
      await L.sleep(500);
      if (stopBefore === action) return id.qc(action);
      await timed(sub, async () => { await page.clickId(id.qc(action)); await L.sleep(3000); await page.idle(3000, 600000); await clear(page); });
      await page.notes(sub);
    }
  }
  return null;
}
// a step's "Applying ..." notice stays until it has finished; a button pressed before that is refused
// The application's R log stops growing when R has done everything it was asked; a press made before that waits in line.
async function settle(page) {
  const size = () => fs.existsSync(L.logsDir()) ? fs.readdirSync(L.logsDir()).filter((f) => f.startsWith('r-')).reduce((n, f) => n + fs.statSync(path.join(L.logsDir(), f)).size, 0) : 0;
  let last = -1; let quiet = 0; const end = Date.now() + 600000;
  while (quiet < 9 && Date.now() < end) {
    await L.sleep(5000);
    const now = size();
    quiet = now === last ? quiet + 1 : 0;
    last = now;
  }
  log('settled', `${((Date.now() - end + 600000) / 1000).toFixed(0)} s`);
}
async function clear(page) {
  await settle(page);
  await L.sleep(1500);
  await page.waitFor("!Array.from(document.querySelectorAll('.shiny-notification')).some(n=>/^\\W*Applying /.test(n.innerText.trim()))", 300000, 'the running step');
}
async function norm(page) {
  await tab(page, 'normalization');
  await page.waitFor("document.querySelector('[data-testid=\"prot-tab-normalization\"]')", 90000, 'the normalisation page');
  await L.sleep(25000); await page.idle(4000, 600000); // the tab first draws its own figures
  await clear(page);
  await timed('normalisation', async () => { await page.testid('prot-norm-run'); await L.sleep(30000); await page.idle(4000, 600000); await clear(page); });
  await page.notes('after normalisation');
  await page.set(id.norm('norm_qc_tabs'), 'Correlation Filtering');
  await page.set(id.norm('min_pearson_correlation_threshold'), 0.5);
  await page.clickId(id.norm('apply_correlation_filter')); await L.sleep(20000); await page.idle(4000, 300000); await clear(page);
  await page.notes('after correlation filter');
  if (await page.has(id.norm('apply_ruv_covariates'))) { await page.clickId(id.norm('apply_ruv_covariates')); await L.sleep(30000); await page.idle(4000, 300000); await clear(page); await page.notes('after RUV'); }
  await page.testid('prot-norm-export-session'); await L.sleep(10000); await page.idle(4000, 300000);
  await page.notes('after export');
}
async function da(page) {
  await tab(page, 'da');
  await page.waitFor("document.querySelector('[data-testid=\"prot-tab-da\"]')", 90000, 'the DA page');
  await page.testid('prot-da-load-session'); await page.idle(3000, 180000);
  await timed('differential analysis', async () => { await page.testid('prot-da-run'); await L.sleep(3000); await page.idle(5000, 600000); });
  await clear(page);
  if (await page.has(id.da('acknowledge_qvalue_warning'))) { await page.clickId(id.da('acknowledge_qvalue_warning')); await page.idle(5000, 600000); await clear(page); }
  await page.notes('after DA');
}
async function report(page, label) {
  await tab(page, 'session_summary');
  await page.waitFor("document.querySelector('[data-testid=\"prot-tab-session-summary\"]')", 60000, 'the summary page');
  await page.set(id.sum('experiment_label'), label);
  await page.set(id.sum('description'), 'synthetic evidence run');
  for (const action of ['save-args', 'copy-publication']) { await page.testid(`prot-summary-${action}`); await page.idle(3000, 180000); await page.notes(action); }
  await timed('report', async () => { await page.testid('prot-summary-generate-report'); await L.sleep(3000); await page.idle(8000, 600000); });
  await page.notes('after report');
}

module.exports = { P, id, small, bigData, tab, home, setup, uniprotCache, importFields, importData, design, qc, norm, da, report };
