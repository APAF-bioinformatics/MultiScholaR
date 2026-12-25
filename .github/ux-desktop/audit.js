'use strict';
// UX audit: every export and summary button of one route, pressed in the INSTALLED application (test tooling only).
// node routes.js <dia|limpa|lfq|tmt|metab|lipid|trx|dia-stuck|lfq-stuck|dia-path>
const fs = require('fs');
const os = require('os');
const path = require('path');
const { spawn } = require('child_process');
const L = require('./lib');
const F = require('./flow');
const { sleep, log, shot, key, WIN } = L;

const ROUTE = process.argv[2];
const E2E = path.resolve(L.HERE, '..', '..', 'tests', 'testdata', 'e2e');
const LANES = JSON.parse(fs.readFileSync(path.join(E2E, 'manifest.json'), 'utf8')).lanes;
const LANE_ID = { dia: 'prot_dia', limpa: 'prot_dia_limpa', lfq: 'prot_lfq', tmt: 'prot_tmt', metab: 'metab_lc', lipid: 'lipid_canonical', trx: 'trx_screen',
  'dia-stuck': 'prot_dia', 'lfq-stuck': 'prot_lfq', 'dia-path': 'prot_dia',
  'path-space': 'prot_dia', 'path-accent': 'prot_dia', integration: 'prot_dia' };
let lane; let omic; let short; let W; let STEP; let TABSET; let TAB;
// The lane the steps below drive; a second omic or project switches it inside one running application.
function use(laneId) {
  lane = LANES.find((l) => l.lane_id === laneId);
  omic = lane.omic_type;
  short = { proteomics: 'prot', metabolomics: 'metab', lipidomics: 'lipid', transcriptomics: 'trx' }[omic];
  W = `${omic}_workflow-`;
  STEP = omic === 'proteomics' ? { import: 'setup_import', design: 'design_matrix', qc: 'quality_control', norm: 'normalization', da: 'differential_expression', summary: 'session_summary' }
    : { import: 'import', design: 'design', qc: 'qc', norm: 'norm', da: 'de', summary: 'summary' };
  TABSET = omic === 'proteomics' ? `${W}workflow_tabs` : `${W}${omic}_tabs`;
  TAB = omic === 'proteomics' ? { design: 'design', qc: 'qc', norm: 'normalization', da: 'da', summary: 'session_summary' }
    : { design: 'design', qc: 'qc', norm: 'norm', da: 'de', summary: 'summary' };
}
use(LANE_ID[ROUTE]);
const id = (step, input) => `${W}${STEP[step]}-${input}`;
const T = (x) => `[data-testid="${x}"]`;
const I = (x) => `[id="${x}"]`;

const HOME = os.homedir();
const DOWN = path.join(HOME, 'Downloads');
// path-space and path-accent split dia-path's two characters: a space only, a non-ASCII letter only.
const FOLDER = { 'dia-path': 'Analyse données é', 'path-space': 'Analyse data', 'path-accent': 'Analyse-données' };
const PROJECTS = process.env.UX_PROJ ? path.join(process.env.UX_PROJ, ROUTE) : path.join(L.WORK, 'projects', FOLDER[ROUTE] || ROUTE);
const LABEL = 'evidence';
const BASE = path.join(PROJECTS, LABEL);
let page = null;
let seq = 0;
let label = LABEL;

// ------------------------------------------------------------------ observing
function files(dir, out = new Map(), deep = true) {
  if (!fs.existsSync(dir)) return out;
  for (const e of fs.readdirSync(dir, { withFileTypes: true })) {
    const p = path.join(dir, e.name);
    if (e.isDirectory()) { if (deep) files(p, out); } else { try { const s = fs.statSync(p); out.set(p, `${s.size}:${s.mtimeMs}`); } catch (er) { /* gone */ } }
  }
  return out;
}
const snapshot = () => { const m = files(PROJECTS); files(DOWN, m); files(HOME, m, false); return m; };
const rel = (p) => (p.startsWith(PROJECTS) ? p.slice(PROJECTS.length + 1) : p.startsWith(HOME) ? `~${p.slice(HOME.length)}` : p).replace(/\\/g, '/');
function changed(before) {
  const out = [];
  for (const [p, v] of snapshot()) if (before.get(p) !== v && !/\.config|\.cache|\.local|\.pki|\.bash|\.Xauth/.test(p)) out.push(p);
  return out;
}
function rlogLines() {
  const dir = L.logsDir();
  if (!fs.existsSync(dir)) return [];
  const f = fs.readdirSync(dir).filter((x) => x.startsWith('r-')).sort().pop();
  return f ? fs.readFileSync(path.join(dir, f), 'utf8').split(/\r?\n/) : [];
}
const PY = `
import sys,zipfile,re,json
z=zipfile.ZipFile(sys.argv[1]); n=z.namelist(); r={'members':len(n),'bad':z.testzip()}
if 'word/document.xml' in n:
    t=re.sub(r'<[^>]+>','',re.sub(r'</w:p>','\\n',z.read('word/document.xml').decode('utf8','replace')))
    r['docx']=True; r['chars']=len(t); r['images']=len([x for x in n if x.startswith('word/media/')])
    r['errors']=[l.strip()[:200] for l in t.split('\\n') if re.search(r'(?i)\\berror\\b|cannot open|not found|could not|not available',l)][:8]
    r['start']=' | '.join([l.strip() for l in t.split('\\n') if l.strip()][:5])[:300]
print(json.dumps(r))
`;
function inspect(p) {
  const o = { file: rel(p), bytes: fs.statSync(p).size };
  if (/\.(docx|xlsx|zip)$/i.test(p)) { const r = L.sh(WIN ? 'python' : 'python3', ['-I', '-c', PY, p], { quiet: true }); try { o.zip = JSON.parse(r); } catch (e) { o.zip = 'not a readable archive'; } }
  else if (o.bytes && /\.(csv|tsv|txt|tab|yaml|json|ini)$/i.test(p)) { const t = fs.readFileSync(p, 'utf8'); o.lines = t.split('\n').length; o.first = t.split('\n')[0].slice(0, 120); }
  else if (o.bytes) o.head = fs.readFileSync(p).subarray(0, 4).toString('latin1').replace(/[^\x20-\x7e]/g, '.');
  return o;
}
const SCREEN = `(()=>{const t=(e)=>e.innerText.trim().replace(/\\s+/g,' ');
  const all=(s)=>Array.from(document.querySelectorAll(s)).filter(e=>e.offsetParent||e.closest('#shiny-notification-panel, .modal.in')).map(t).filter(Boolean);
  return {notices:all('.shiny-notification').map(x=>x.slice(0,700)),modal:all('.modal.in .modal-content').map(x=>x.slice(0,500)),
    errors:all('.shiny-output-error').map(x=>x.slice(0,300)),status:all('pre.shiny-text-output').map(x=>x.slice(0,500))};})()`;
const clearNotices = () => page.eval("document.querySelectorAll('.shiny-notification-close').forEach(b=>b.click())").catch(() => {});
// quiet: Shiny idle and no notice that says something is still running
async function settle(max = 600000, quiet = 3000) {
  const end = Date.now() + max;
  await sleep(1500);
  for (;;) {
    await page.idle(quiet, Math.max(10000, end - Date.now()));
    let running = true;
    try {
      running = await page.eval("Array.from(document.querySelectorAll('.shiny-notification, .modal.in')).some(n=>/^\\W*(Applying|Running|Generating|Processing|Retrieving|Copying|Saving|Exporting|Loading|Computing|Normali[sz]ing)\\b/i.test(n.innerText.trim()))");
    } catch (e) { /* busy */ }
    if (!running || Date.now() > end) return !running;
    await sleep(1000);
  }
}
const state = (sel) => page.eval(`(()=>{const e=Array.from(document.querySelectorAll(${JSON.stringify(sel)})).find(x=>x.offsetParent)||document.querySelector(${JSON.stringify(sel)});
  if(!e)return {there:false};const s=getComputedStyle(e);
  return {there:true,visible:!!e.offsetParent&&s.visibility!=='hidden',disabled:!!e.disabled||e.classList.contains('disabled')||e.getAttribute('aria-disabled')==='true'||s.pointerEvents==='none',
    label:e.innerText.trim(),emptyLink:e.classList.contains('shiny-download-link')&&!e.getAttribute('href')};})()`);
function record(r) {
  fs.appendFileSync(path.join(L.OUT, 'presses.jsonl'), `${JSON.stringify(r)}\n`);
  log('PRESS', r);
}
const newLog = (from) => rlogLines().slice(from).filter((l) => /ERROR|WARN|fail|Error|cop(y|ied)|export|Report|REPORT|cannot|not found|saved/i.test(l)).map((l) => l.slice(0, 400)).slice(0, 30);

// A button that runs in the application.
async function press(tag, button, sel, max = 600000) {
  const r = { n: ++seq, phase: tag, button };
  try {
    let s = await state(sel);
    const end = Date.now() + 8000;
    while ((!s.there || !s.visible) && Date.now() < end) { await sleep(500); s = await state(sel); }
    r.control = s;
    if (!s.there || !s.visible) { r.result = 'no visible button'; shot(`p${String(seq).padStart(2, '0')}-${tag}-${button}`); return record(r); }
    await clearNotices(); await sleep(500);
    const before = snapshot(); const from = rlogLines().length; const t = Date.now();
    await page.eval(`(()=>{const e=Array.from(document.querySelectorAll(${JSON.stringify(sel)})).find(x=>x.offsetParent);e.scrollIntoView({block:'center'});e.click();})()`);
    r.settled = await settle(max);
    await sleep(1500);
    r.seconds = Math.round((Date.now() - t) / 1000);
    r.screen = await page.eval(SCREEN).catch(() => 'page does not answer');
    const c = changed(before);
    r.files = c.length;
    r.changed = c.slice(0, 40).map(inspect);
    r.log = newLog(from);
    shot(`p${String(seq).padStart(2, '0')}-${tag}-${button}`);
  } catch (e) { r.result = `driver: ${e.message}`; shot(`p${String(seq).padStart(2, '0')}-${tag}-${button}`); }
  record(r);
}

// A button that hands the user a file: real click, the system's Save window, then what arrived.
const stash = path.join(L.WORK, 'stash');
async function download(tag, button, sel) {
  const r = { n: ++seq, phase: tag, button };
  const nn = String(seq).padStart(2, '0');
  try {
    let s = await state(sel);
    const end = Date.now() + 8000;
    while ((!s.there || !s.visible || s.emptyLink) && Date.now() < end) { await sleep(500); s = await state(sel); }
    r.control = s;
    if (!s.there || !s.visible) { r.result = 'no visible button'; shot(`p${nn}-${tag}-${button}`); return record(r); }
    await clearNotices(); await sleep(500);
    const known = new Set(L.windows().map((w) => w.id));
    const before = snapshot(); const from = rlogLines().length; const t = Date.now();
    await page.eval(`(()=>{document.querySelectorAll('[data-ux]').forEach(x=>x.removeAttribute('data-ux'));Array.from(document.querySelectorAll(${JSON.stringify(sel)})).find(x=>x.offsetParent).setAttribute('data-ux','1');})()`);
    await page.realClick('[data-ux="1"]');
    let dialog = null;
    const wait = Date.now() + 90000;
    while (Date.now() < wait && !dialog) {
      await sleep(1500);
      dialog = L.windows().find((w) => !known.has(w.id) && w.w > 300 && w.h > 200);
      if (!dialog && changed(before).some((p) => /\.(csv|docx|xlsx|zip|rds)$/i.test(p))) break;
    }
    r.saveWindow = dialog ? (dialog.title || '(no title)').slice(0, 160) : 'none seen in 90 s';
    if (dialog) {
      await sleep(1500); shot(`p${nn}-${tag}-${button}-window`);
      if (WIN) key('enter'); else { const d = L.windows().find((w) => w.id === dialog.id) || dialog; L.xdo('mousemove', String(d.x + d.w - 42), String(d.y + d.h - 44)); L.xdo('click', '1'); }
    }
    let size = -1;
    const done = Date.now() + 180000;
    for (;;) {
      await sleep(3000);
      const now = changed(before).filter((p) => p.startsWith(DOWN) || path.dirname(p) === HOME);
      const total = now.reduce((a, p) => { try { return a + fs.statSync(p).size; } catch (e) { return a; } }, 0);
      const partial = now.some((p) => /\.(tmp|crdownload|part)$/i.test(p) || /org\.chromium/.test(p));
      if (!partial && total === size) break;
      size = total;
      if (Date.now() > done || (!dialog && !now.length)) break;
    }
    r.seconds = Math.round((Date.now() - t) / 1000);
    r.screen = await page.eval(SCREEN).catch(() => 'page does not answer');
    const c = changed(before);
    r.files = c.length;
    r.changed = c.slice(0, 20).map(inspect);
    r.log = newLog(from);
    shot(`p${nn}-${tag}-${button}`);
    if (dialog && L.windows().some((w) => w.id === dialog.id)) { r.windowStayed = true; key('esc'); await sleep(1500); }
    fs.mkdirSync(stash, { recursive: true });
    for (const p of c.filter((x) => x.startsWith(DOWN) || path.dirname(x) === HOME)) { try { fs.renameSync(p, path.join(stash, `${nn}-${path.basename(p)}`)); } catch (e) { /* */ } }
  } catch (e) { r.result = `driver: ${e.message}`; shot(`p${nn}-${tag}-${button}`); }
  record(r);
}

// ------------------------------------------------------------------ the route's steps
async function goTab(name, phase) {
  const sel = `[id="${TABSET}"] a[data-value="${TAB[name]}"]`;
  const s = await page.eval(`(()=>{const a=document.querySelector(${JSON.stringify(sel)});if(!a)return {there:false};const li=a.closest('li');const st=getComputedStyle(a);
    return {there:true,disabled:a.classList.contains('disabled')||(li&&li.classList.contains('disabled')),pointerEvents:st.pointerEvents,opacity:st.opacity,cursor:st.cursor};})()`);
  if (phase) log('tab', phase, name, s);
  await page.eval(`document.querySelector(${JSON.stringify(sel)}).click()`);
  await settle(120000, 2000);
  return s;
}
const step = async (name, fn) => {
  log('step', name);
  try { await fn(); await settle(); } catch (e) { log('STEP FAILED', name, e.message.slice(0, 400)); shot(`step-${name}-failed`); await page.dump(name); }
  await page.notes(`after ${name}`);
};
const tile = async () => {
  await page.testid(`tile-${omic}`);
  await page.testid('btn-start-analysis');
  await page.waitFor("document.getElementById('project_dir')", 30000, 'the setup window');
  await sleep(1000);
};
async function setup() {
  fs.mkdirSync(PROJECTS, { recursive: true });
  await tile();
  await page.set('experiment_label', LABEL);
  await page.set('project_dir', PROJECTS.replace(/\\/g, '/'));
  await page.testid('btn-confirm-setup');
  await sleep(2500);
  if (await page.eval("!!document.querySelector('[data-testid=\"btn-reuse-project\"]')")) { log('Use Existing Project'); await page.testid('btn-reuse-project'); }
  await page.waitFor(`document.querySelector('[data-testid="${short}-tab-${omic === 'proteomics' ? 'setup' : 'import'}"]')`, 120000, 'the omic page');
  await settle(120000);
  shot('s01-setup');
}
const SCALE = Number(process.env.UX_SCALE || 1);
function scaled(f) {
  const src = path.join(E2E, lane.fixture_dir, f);
  if (SCALE <= 1) return src;
  const lines = fs.readFileSync(src, 'utf8').trim().split(/\r?\n/);
  const first = omic === 'transcriptomics' ? 2 : omic === 'lipidomics' ? 7 : 4;
  const out = [lines[0]]; let s = 7;
  const rnd = () => { s = (s * 48271) % 2147483647; return s / 2147483647; };
  for (let k = 0; k < SCALE; k++) for (const l of lines.slice(1)) {
    const c = l.split('\t');
    if (k) { c[0] = `${c[0]}_${k}`; if (omic === 'transcriptomics') c[1] = `${c[1]}_${k}`; }
    for (let j = first; j < c.length; j++) { const v = Number(c[j]) * (0.8 + 0.4 * rnd()); c[j] = omic === 'transcriptomics' ? String(Math.round(v)) : v.toFixed(1); }
    out.push(c.join('\t'));
  }
  const dir = path.join(L.WORK, 'scaled', ROUTE); fs.mkdirSync(dir, { recursive: true });
  const file = path.join(dir, path.basename(f)); fs.writeFileSync(file, `${out.join('\n')}\n`);
  log('scaled input', f, { rows: out.length - 1, bytes: fs.statSync(file).size });
  return file;
}
const seed = (f) => (/fasta/.test(f) ? path.join(E2E, lane.fixture_dir, f) : scaled(f)).replace(/\\/g, '/');
async function importData() {
  if (omic === 'proteomics') {
    await page.set(id('import', 'search_results_typed'), ''); await page.set(id('import', 'fasta_file_typed'), '');
    await page.set(id('import', 'search_results_typed'), seed(lane.seed_file)); await sleep(1500);
    await page.set(id('import', 'fasta_file_typed'), seed(lane.fasta_file)); await sleep(1000);
    await page.set(id('import', 'format_override'), lane.import_tool);
    if (lane.import_tool === 'diann') await page.set(id('import', 'dia_route'), lane.use_limpa ? 'DIA_LIMPA' : 'DIA');
  } else {
    const assays = lane.assays.filter(Boolean);
    const set = (k, v) => page.set(id('import', k), v);
    if (omic !== 'transcriptomics') { await set('assay1_name', assays[0]); await set('vendor_format', lane.import_tool); }
    await set('assay1_typed', seed(lane.seed_file)); await settle(120000);
    if (lane.assay2_file && assays.length > 1) { await set('assay2_name', assays[1]); await set('assay2_typed', seed(lane.assay2_file)); await settle(120000); }
    if (lane.import_tool === 'custom') for (const [k, v] of [['metabolite_id_col_custom', 'Feature.Name'], ['annotation_col_custom', ''], ['sample_cols_pattern', '^(WT|KO)_'], ['is_pattern', '^ITSD|_d[0-9]+$'], ['sanitize_names', false]]) await set(k, v);
    if (omic === 'lipidomics') await set('sanitize_names', false);
  }
  await settle(120000);
  await page.testid(`${short}-import-process`);
  await sleep(3000);
  await settle(600000, 4000);
  shot('s02-import');
}
async function design() {
  await goTab('design');
  const b = (x) => `${W}${STEP.design}-builder-${x}`;
  const rows = fs.readFileSync(path.join(E2E, lane.fixture_dir, 'design.tsv'), 'utf8').trim().split(/\r?\n/).map((l) => l.split('\t'));
  const [si, gi] = [rows[0].indexOf('sample'), rows[0].indexOf('group')];
  const samples = rows.slice(1).map((r) => ({ s: r[si], g: r[gi] }));
  const groups = [...new Set(samples.map((x) => x.g))];
  const match = (v, have) => have.find((h) => h === v) || have.find((h) => h.toLowerCase() === v.toLowerCase()) || have.find((h) => h.toLowerCase().endsWith(`_${v.toLowerCase()}`)) || v;
  await page.set(b('main_tabs'), 'Factors');
  for (const g of groups) { await page.set(b('new_factor'), g); await page.clickId(b('add_factor')); }
  await page.set(b('main_tabs'), 'Assign Metadata');
  await sleep(1500);
  const runs = await page.options(b('selected_runs'));
  for (const g of groups) {
    await page.select(b('selected_runs'), samples.filter((x) => x.g === g).map((x) => match(x.s, runs)));
    await sleep(800);
    await page.select(b('factor1_select'), [g], false);
    await page.clickId(b('assign_metadata'));
  }
  await page.set(b('main_tabs'), 'Contrasts');
  await sleep(1000);
  const choices = await page.options(b('contrast_group1'));
  const [a, c] = lane.expected_contrasts[0].split('_vs_');
  await page.select(b('contrast_group1'), [match(a, choices)], false);
  await page.select(b('contrast_group2'), [match(c, choices)], false);
  await page.clickId(b('add_contrast'));
  await page.clickId(b('save_results'));
  await settle(300000, 4000);
  shot('s03-design');
}
const qcId = (x) => id('qc', x);
async function apply(action, config) {
  if (config) for (const [k, v] of config) await page.set(qcId(k), v);
  await page.clickId(qcId(action));
  await sleep(1500);
  await settle(600000, 3000);
  await page.notes(action);
}
const PROTEIN_STEPS = [['Accession Cleanup', 'protein_qc-cleanup-apply_accession_cleanup'],
  ['Protein Intensity Filter', 'protein_qc-intensity_filter-apply_protein_intensity_filter', [['protein_qc-intensity_filter-use_strict_mode', false], ['protein_qc-intensity_filter-min_reps_per_group', 1], ['protein_qc-intensity_filter-min_groups', 1], ['protein_qc-intensity_filter-proteins_intensity_cutoff_percentile', 0.1]]],
  ['Duplicate Removal', 'protein_qc-duplicate_removal-apply_duplicate_removal'],
  ['Protein Replicate Filter', 'protein_qc-replicate_filter-apply_protein_replicate_filter', [['protein_qc-replicate_filter-parallel_cores', 1]]]];
const DIA_PEPTIDE = [['Q-Value Filter', 'peptide_qc-qvalue_filter-apply_qvalue_filter'], ['Precursor Rollup', 'peptide_qc-rollup-apply_rollup'],
  ['Intensity Filter', 'peptide_qc-intensity_filter-apply_intensity_filter', [['peptide_qc-intensity_filter-use_strict_mode', false], ['peptide_qc-intensity_filter-min_reps_per_group', 1], ['peptide_qc-intensity_filter-min_groups', 1], ['peptide_qc-intensity_filter-intensity_cutoff_percentile', 0.1]]],
  ['Protein Peptides', 'peptide_qc-protein_peptide_filter-apply_protein_peptide_filter', [['peptide_qc-protein_peptide_filter-min_peptides_per_protein', 1], ['peptide_qc-protein_peptide_filter-min_peptidoforms_per_protein', 1]]],
  ['Sample Quality', 'peptide_qc-sample_filter-apply_sample_filter', [['peptide_qc-sample_filter-min_peptides_per_sample', 1]]],
  ['Replicate Filter', 'peptide_qc-replicate_filter-apply_replicate_filter'],
  ['Imputation', 'peptide_qc-imputation-apply_imputation', [['peptide_qc-imputation-proportion_missing_values', 1.0]]]];
async function proteinSteps(steps) {
  for (const [t, a, c] of steps) { await page.set(qcId('protein_qc-protein_filter_tabs'), t); await sleep(700); await apply(a, c); }
}
async function qc() {
  if (omic === 'proteomics' && lane.use_limpa) { await F.qc(page); return; }
  await goTab('qc');
  if (omic === 'proteomics' && lane.workflow_type === 'DIA') {
    await page.set(qcId('qc_tabs_lfq'), 'Peptide QC');
    for (const [t, a, c] of DIA_PEPTIDE) { await page.set(qcId('peptide_qc-peptide_filter_tabs'), t); await sleep(700); await apply(a, c); }
    await page.set(qcId('qc_tabs_lfq'), 'Protein QC');
    await proteinSteps([['IQ Protein Rollup', 'protein_qc-rollup-apply_iq_rollup'], ...PROTEIN_STEPS]);
  } else if (omic === 'proteomics') {
    await page.set(qcId('qc_tabs_tmt'), 'Protein QC');
    await proteinSteps(PROTEIN_STEPS);
  } else {
    if (omic === 'transcriptomics') { await page.testid('trx-qc-apply-filter'); await settle(); await page.set(qcId('trx_qc_tabs'), 'Finalize QC'); } else await page.set(qcId(`${short}_qc_tabs`), 'Finalize QC');
    await apply('s4_finalize-finalize_qc');
  }
  shot('s04-qc');
}
const nid = (x) => id('norm', x);
async function normalise() {
  await goTab('norm');
  await sleep(lane.use_limpa ? 25000 : 5000);
  await settle(600000, 4000);
  if (omic === 'proteomics' && !lane.use_limpa) await page.set(nid('ruv_mode'), 'skip');
  if (omic === 'metabolomics' || omic === 'lipidomics') { await page.set(nid('apply_itsd'), false); await page.set(nid('norm_method'), 'none'); await page.set(nid('ruv_mode'), 'skip'); }
  await page.testid(`${short}-norm-run`);
  await sleep(lane.use_limpa ? 30000 : 8000);
  await settle(600000, 4000);
  if (omic === 'transcriptomics') { shot('s05-norm'); return; }
  await page.set(nid('norm_qc_tabs'), 'Correlation Filtering');
  if (lane.use_limpa) {
    await page.set(nid('min_pearson_correlation_threshold'), 0.5);
    await page.clickId(nid('apply_correlation_filter')); await sleep(20000); await settle();
    await page.clickId(nid('apply_ruv_covariates')); await sleep(30000); await settle();
  } else await page.clickId(nid('skip_correlation_filter'));
  await settle(600000, 4000);
  shot('s05-norm');
}
async function normButtons(phase) {
  await step(`tab-norm-${phase}`, async () => { await goTab('norm', phase); });
  if (omic === 'transcriptomics') { record({ n: ++seq, phase, button: 'norm-export', result: 'no such button for this omic' }); return; }
  await step(`norm-export-tab-${phase}`, async () => { if (await page.has(nid('norm_qc_tabs'))) await page.set(nid('norm_qc_tabs'), 'Correlation Filtering'); });
  await press(phase, 'norm-export', T(`${short}-norm-export-session`));
  if (omic === 'proteomics') await download(phase, 's4-rds', I(nid('export_s4_compatibility')));
}
async function analyse(load = true) {
  await goTab('da');
  if (omic !== 'transcriptomics' && load) { await page.testid(`${short}-da-load-session`); await settle(); }
  if (omic === 'metabolomics') await page.eval(`(()=>{const b=document.getElementById('${id('da', 'run_da_analysis')}');if(b){b.click();}else{Shiny.setInputValue('${id('da', 'run_da_analysis')}',1,{priority:'event'});}})()`);
  else await page.testid(`${short}-da-run`);
  await sleep(3000); await settle(600000, 5000);
  if (await page.has(id('da', 'acknowledge_qvalue_warning'))) { await page.clickId(id('da', 'acknowledge_qvalue_warning')); await settle(); }
  shot('s06-da');
}
async function daButtons(phase) {
  await step(`tab-da-${phase}`, async () => { await goTab('da', phase); });
  await download(phase, 'download-all', '[id$="-download_da_results"]');
  let found = null;
  await step(`table-tab-${phase}`, async () => {
    found = await page.eval(`(()=>{const links=Array.from(document.querySelectorAll('[id^="${W}"] a[data-toggle="tab"], [id^="${W}"] a[data-bs-toggle="tab"]')).filter(a=>a.offsetParent&&/table/i.test(a.innerText));
      if(!links.length)return null;links[0].click();return links[0].innerText.trim();})()`);
    log('results table tab', String(found));
    await sleep(4000);
  });
  const csv = await page.eval(`(()=>{const b=Array.from(document.querySelectorAll('.dt-buttons button, .dt-buttons a')).filter(e=>e.offsetParent);
    const c=b.find(e=>/csv/i.test(e.innerText))||Array.from(document.querySelectorAll('a.shiny-download-link, a.btn, button')).find(e=>e.offsetParent&&!/download_da_results/.test(e.id)&&/table|csv|excel/i.test(e.innerText));
    if(!c)return {labels:b.map(e=>e.innerText.trim())};c.setAttribute('data-ux-table','1');return {label:c.innerText.trim(),all:b.map(e=>e.innerText.trim())};})()`).catch((e) => ({ error: e.message }));
  log('table buttons', csv);
  shot(`s07-table-${phase}`);
  if (csv.label) await download(phase, 'table-csv', '[data-ux-table="1"]'); else record({ n: ++seq, phase, button: 'table-csv', result: 'no table download button seen', tableTab: found, seen: csv });
}
const BUTTONS = { save: 'summary-save-args', copy: 'summary-copy-publication', generate: 'summary-generate-report', download: 'summary-download-report', state: 'summary-export-state' };
async function summary(phase, order = ['save', 'copy', 'generate', 'download', 'state']) {
  await step(`tab-summary-${phase}`, async () => { await goTab('summary', phase); shot(`s08-summary-${phase}`); });
  await step(`summary-fields-${phase}`, async () => {
    if (await page.has(id('summary', 'experiment_label'))) { await page.set(id('summary', 'experiment_label'), label); await page.set(id('summary', 'description'), 'synthetic evidence run'); }
  });
  if (omic === 'transcriptomics' && order.includes('save')) await press(phase, 'ruviii-export', T('trx-summary-ruviii-export'));
  for (const b of order) {
    const sel = T(`${short}-${BUTTONS[b]}`);
    if (b === 'download') await download(phase, 'download-report', sel); else await press(phase, b, sel, b === 'generate' ? 900000 : 300000);
  }
  log('publication and summary files', phase, L.tree(BASE, 4000).filter((f) => /publication|results_summary|report|study_param|workflow_args|\.docx|session/i.test(f)).slice(0, 300));
}
// Windows: the files the buttons write, held open as an office program holds them.
async function locked(phase) {
  const list = [...files(PROJECTS).keys()].filter((p) => /publication|results_summary|study_param|\.docx$/i.test(p));
  const listFile = path.join(L.WORK, 'lock.txt'); const ready = path.join(L.WORK, 'lock.ready');
  fs.writeFileSync(listFile, list.join('\n'));
  log('holding open', String(list.length), list.map(rel).slice(0, 60));
  const child = spawn('pwsh', ['-NoProfile', '-File', path.join(L.HERE, 'lock.ps1'), listFile, ready], { stdio: 'ignore' });
  const end = Date.now() + 30000;
  while (!fs.existsSync(ready) && Date.now() < end) await sleep(500);
  log('held', fs.existsSync(ready) ? fs.readFileSync(ready, 'utf8').trim() : 'the holder did not start');
  try { await summary(phase, ['save', 'copy', 'generate', 'state']); } finally { child.kill(); fs.rmSync(ready, { force: true }); await sleep(1000); }
}
const start = async () => { const s = await L.start(); page = s.page; };
const cacheFor = () => { if (omic === 'proteomics') F.uniprotCache(PROJECTS, LABEL); };

// Back to Home and through the setup window again, in the same running application.
async function openFromHome(newOmic, newLabel) {
  await page.eval("(()=>{const a=document.querySelector('.sidebar-menu a[data-value=\"home\"], a[data-value=\"home\"]');if(a)a.click()})()");
  await settle(60000);
  shot(`h-${newOmic}-${newLabel}-home`);
  const picked = () => page.eval(`(()=>{const t=document.querySelector('[data-testid="tile-${newOmic}"]');return t?t.outerHTML.slice(0,200):null})()`);
  log('tile before', String(await picked()));
  if (newOmic !== 'proteomics') await page.testid(`tile-${newOmic}`);
  await page.testid('btn-start-analysis');
  await sleep(2000);
  if (!(await page.eval("!!(document.getElementById('project_dir')&&document.getElementById('project_dir').offsetParent)"))) { await page.testid(`tile-${newOmic}`); await page.testid('btn-start-analysis'); }
  await page.waitFor("document.getElementById('project_dir')", 30000, 'the setup window');
  await sleep(1000);
  await page.set('experiment_label', newLabel);
  await page.set('project_dir', PROJECTS.replace(/\\/g, '/'));
  shot(`h-${newOmic}-${newLabel}-setup`);
  await page.testid('btn-confirm-setup');
  await sleep(2500);
  if (await page.eval("!!document.querySelector('[data-testid=\"btn-reuse-project\"]')")) { log('Use Existing Project'); await page.testid('btn-reuse-project'); }
  await settle(120000);
  log('sidebar and title', await page.eval("Array.from(document.querySelectorAll('.sidebar-menu li, .modal.in .modal-content')).map(e=>e.innerText.trim()).filter(Boolean)"));
}
// proteomics: DA and the summary first WITHOUT the Normalization tab's export, then the export, then the same again.
async function analysisAndSummary(phase) {
  if (omic === 'proteomics') {
    await step(`analyse-${phase}`, () => analyse(false));
    await daButtons(`${phase}no-export`);
    await summary(`${phase}no-export`);
    await normButtons(`${phase}export`);
    await summary(`${phase}after-export`);
  } else {
    await normButtons(`${phase}route`);
    await step(`analyse-${phase}`, analyse);
    await daButtons(`${phase}route`);
    await summary(`${phase}route`);
  }
}
const pipeline = async () => { await step('import', importData); await step('design', design); await step('qc', qc); await step('normalise', normalise); };
// A later attempt of the DIA route: its presses are already recorded, so only what the added omic needs is done again.
async function addedOmicOnly() {
  cacheFor();
  await start();
  await step('setup', setup); await pipeline();
  await step('analyse', () => analyse(false));
  await normButtons('export');
  await summary('first-omic', ['save', 'copy']);
  await step('add-lipidomics', async () => { use('lipid_canonical'); await openFromHome('lipidomics', LABEL); await page.waitFor("document.querySelector('[data-testid=\"lipid-tab-import\"]')", 60000, 'the lipidomics page'); });
  await pipeline();
  await analysisAndSummary('added-omic-');
  log('project tree', L.tree(BASE, 4000).filter((f) => /publication|results_summary|report|study_param|\.docx/i.test(f)).slice(0, 700));
}

async function fullRoute() {
  if (ROUTE === 'dia' && /a[23]$/.test(L.OUT)) return addedOmicOnly();
  cacheFor();
  await start();
  await step('setup', setup); await pipeline();
  await analysisAndSummary('');
  // Copy names a heatmap folder: does pressing Save Heatmap on the Heatmap tab change what Copy brings?
  await step('heatmap-tab', async () => {
    await goTab('da');
    log('heatmap tab', String(await page.eval(`(()=>{const a=Array.from(document.querySelectorAll('[id^="${W}"] a[data-toggle="tab"], [id^="${W}"] a[data-bs-toggle="tab"]')).filter(x=>x.offsetParent&&/heatmap/i.test(x.innerText))[0];if(!a)return null;a.click();return a.innerText.trim()})()`)));
    await sleep(3000); await settle(180000);
  });
  await press('heatmap', 'save-heatmap', '[id$="-save_heatmap"]');
  await step('tab-summary-heatmap', async () => { await goTab('summary'); });
  await press('heatmap', 'copy', T(`${short}-summary-copy-publication`));
  log('project tree', L.tree(PROJECTS, 4000).slice(0, 900));
  if (WIN && (ROUTE === 'dia' || ROUTE === 'lfq')) await locked('files-open');
  if (ROUTE === 'dia') {
    // dia-32: an omic added after Copy was first pressed
    await step('add-lipidomics', async () => { use('lipid_canonical'); await openFromHome('lipidomics', LABEL); await page.waitFor("document.querySelector('[data-testid=\"lipid-tab-import\"]')", 60000, 'the lipidomics page'); });
    await pipeline();
    await analysisAndSummary('added-omic-');
  }
  if (ROUTE === 'limpa') {
    // a second project in the same running application: whose folder is read and written?
    await step('second-project', async () => { label = 'second'; F.uniprotCache(PROJECTS, label); await openFromHome('proteomics', label); });
    await pipeline();
    await analysisAndSummary('second-project-');
    log('project tree after second project', L.tree(PROJECTS, 4000).filter((f) => /publication|results_summary|report|study_param|\.docx/i.test(f)).slice(0, 600));
  }
}
async function stuckRoute() {
  cacheFor();
  await start();
  await step('setup', setup); await step('import', importData); await step('design', design);
  // DIA presses Save last in this phase; LFQ never presses it until the analysis is done.
  const early = ROUTE === 'dia-stuck' ? ['copy', 'generate', 'download', 'state', 'save'] : ['copy', 'generate', 'download', 'state'];
  await summary('before-norm', early);
  await download('before-norm', 'download-all', '[id$="-download_da_results"]');
  await step('qc', qc); await step('normalise', normalise);
  await normButtons('normalised');
  await summary('before-da', early);
  await step('analyse', analyse);
  if (ROUTE === 'lfq-stuck') await summary('analysed-before-save', ['copy', 'generate', 'download', 'state']);
  await summary('analysed');
  log('restart');
  await L.stop();
  await start();
  await step('reopen', setup);
  await normButtons('reopened');
  await daButtons('reopened');
  await summary('reopened', ['state', 'copy', 'generate', 'download', 'save', 'copy', 'generate', 'download']);
  log('project tree', L.tree(BASE, 4000).slice(0, 700));
}

// The application's own worker logs (they say why a step's process stopped); copied beside the screenshots.
function workerLogs() {
  const found = [];
  const walk = (dir, depth) => {
    let list = [];
    try { list = fs.readdirSync(dir, { withFileTypes: true }); } catch (e) { return; }
    for (const e of list) {
      const p = path.join(dir, e.name);
      if (e.isDirectory()) { if (depth < 9 && !/^(node_modules|R|python|library)$/.test(e.name)) walk(p, depth + 1); }
      else if (/^worker-.*\.log$/.test(e.name)) found.push(p);
    }
  };
  for (const d of [HOME, L.WORK, os.tmpdir()]) walk(d, 0);
  log('worker logs found', String(found.length), found.slice(0, 3).map(rel));
  for (const f of found) { const t = fs.readFileSync(f, 'utf8').split(/\r?\n/); const k = t.map((x, i) => (/DAVolcanoPlotGlimma|Glimma widget|No coefficient|No fit object|No data found|coefficients:/i.test(x) ? i : -1)).filter((i) => i >= 0); if (k.length) log('VOLCANO WORKER', path.basename(f), t.slice(Math.max(0, k[0] - 3), k[k.length - 1] + 8).map((x) => x.slice(0, 400)).slice(0, 60)); }
  found.slice(0, 4).forEach((p, i) => { try { fs.writeFileSync(path.join(L.OUT, `worker-${i + 1}.log`), fs.readFileSync(p, 'utf8').slice(-20000)); } catch (e) { log('worker log unreadable', e.message.slice(0, 200)); } });
}

async function pathRoute() {
  await start();
  await step('setup', setup); await step('import', importData); await step('design', design); await step('qc', qc);
  workerLogs();
}


const crypto = require('crypto');
const MODE = process.env.UX_MODE || 'route';
const TAG = process.env.UX_TAG || MODE;
const question = () => L.shellEvents().filter((e) => e.event === 'close-question');
const desk = async (tag) => log('msrDesktop', tag, await page.eval('window.msrDesktop').catch((e) => e.message));
// 'not asked' is reported when the application ended by itself (base: always)
async function closeAsk(tag, keep = true) {
  const before = question().length;
  L.closeWindow(); await sleep(4500); shot(`${TAG}-${ROUTE}-${tag}-box`);
  const asked = question().length > before;
  log('CLOSE', tag, { asked, processes: L.procs().length }, L.shellEvents().filter((e) => e.event === 'box').slice(-1).map((e) => [e.message, e.buttons]));
  if (asked && keep) { key('enter'); await sleep(2500); log('kept open', { processes: L.procs().length }); }
  return asked;
}
function hashes(tag) {
  const out = {}; const dest = path.join(L.OUT, `tables-${TAG}-${ROUTE}`); fs.mkdirSync(dest, { recursive: true });
  for (const p of files(BASE).keys()) {
    if (!/\.(tsv|csv|tab|txt|ini|json)$/i.test(p) || /native-|\.workflow|[\\/]cache[\\/]/.test(p)) continue;
    const r = path.relative(BASE, p).replace(/\\/g, '/'); const b = fs.readFileSync(p);
    out[r] = crypto.createHash('sha256').update(b).digest('hex');
    if (b.length < 400000) fs.writeFileSync(path.join(dest, `${r.replace(/\//g, '__')}.txt`), b);
  }
  fs.writeFileSync(path.join(L.OUT, `hashes-${TAG}-${ROUTE}.json`), JSON.stringify(out, null, 1));
  log('hashed', tag, Object.keys(out).length);
}
const errorsInLog = () => rlogLines().filter((l) => /ERROR|FATAL|os error|hard link|Failed to publish/i.test(l)).map((l) => l.slice(0, 300)).slice(-12);
const flushTimes = () => rlogLines().filter((l) => /AUDIT-FLUSH/.test(l)).map((l) => l.slice(-160)).slice(-3);
const exportNow = async (tag) => {
  await goTab('norm');
  if (await page.has(nid('norm_qc_tabs'))) await page.set(nid('norm_qc_tabs'), 'Correlation Filtering');
  const s = await state(T(`${short}-norm-export-session`));
  log('export button', tag, s);
  if (s.there && s.visible) { await page.eval(`Array.from(document.querySelectorAll(${JSON.stringify(T(`${short}-norm-export-session`))})).find(x=>x.offsetParent).click()`); await settle(300000, 4000); }
  await page.notes(`export ${tag}`); log('screen', tag, await page.eval(SCREEN).catch(() => null));
};
const M = {};
M.route = async () => {
  cacheFor(); await start();
  await step('setup', setup); await step('import', importData); await desk('imported');
  await step('design', design); await desk('design saved'); await step('qc', qc); await desk('qc'); await step('normalise', normalise); await desk('normalised');
  if (omic !== 'transcriptomics') { await exportNow('first'); await desk('exported'); }
  await step('analyse', () => analyse(false)); await desk('analysed'); shot(`${TAG}-${ROUTE}-analysed`);
  log('errors in the log', errorsInLog()); log('flush times', flushTimes());
  hashes('after DA');
  if (process.env.UX_SHORT) { await closeAsk('final', false); return; }
  if (omic !== 'transcriptomics') { await exportNow('after DA'); await desk('exported again after DA'); }
  // the setting changed and the step not run; then an undo; then a second import
  await step('undo', async () => {
    await goTab('qc');
    if (omic === 'proteomics') await page.set(qcId(await page.has(qcId('qc_tabs_tmt')) ? 'qc_tabs_tmt' : 'qc_tabs_lfq'), 'Protein QC');
    const found = await page.eval(`(()=>{const b=Array.from(document.querySelectorAll('button')).filter(e=>e.offsetParent&&/undo|revert/i.test(e.innerText));if(!b.length)return null;const x=b.find(e=>!e.disabled)||b[0];x.click();return b.map(e=>e.innerText.trim()+(e.disabled?' (off)':''))})()`);
    log('undo buttons', found); await sleep(2500); shot(`${TAG}-${ROUTE}-undo-question`);
    log('undo question', await page.eval(`(()=>{const m=document.querySelector('.modal.in');if(!m)return null;const t=m.innerText.trim().slice(0,400);const b=Array.from(m.querySelectorAll('button')).filter(e=>/undo|yes|revert|go back/i.test(e.innerText));if(b.length)b[b.length-1].click();return t})()`));
    await settle(180000);
  });
  await desk('after undo');
  await step('import again', async () => {
    await page.eval(`(()=>{const a=document.querySelector('[id="${TABSET}"] a');a.click()})()`); await settle(60000);
    await importData();
    const m = await page.eval(`(()=>{const m=document.querySelector('.modal.in');return m?m.innerText.trim().slice(0,500):null})()`); log('window after second import', m);
  });
  await desk('after second import'); shot(`${TAG}-${ROUTE}-second-import`);
  await closeAsk('final', false);
};
// an exported project opened again: load the session, test, ask at closing, and what the named button then does
M.reopen = async () => {
  cacheFor(); await start(); await step('setup', setup); await desk('reopened');
  await step('load and analyse', async () => { await goTab('da'); const b = await state(T(`${short}-da-load-session`)); log('load button', b); await page.testid(`${short}-da-load-session`, 20000); await settle(300000, 4000); });
  await desk('session loaded'); await page.notes('session loaded');
  await step('analyse', () => analyse(false)); await desk('analysed'); log('errors in the log', errorsInLog());
  const asked = await closeAsk('after-loading-and-DA');
  if (asked) { log('tabs', await page.eval(`Array.from(document.querySelectorAll('[id="${TABSET}"] li')).map(li=>li.innerText.trim()+'|'+li.className+'|'+((li.querySelector('a')||{}).className||''))`)); await exportNow('after loading'); await desk('after pressing the named button'); shot(`${TAG}-${ROUTE}-named-button`); }
  await closeAsk('final', false);
};
// the peptide checkpoint: save it, ask at closing, open it again, ask at closing
M.checkpoint = async () => {
  cacheFor(); await start();
  await step('setup', setup); await step('import', importData); await step('design', design); await desk('design saved');
  const st = () => page.eval(`(()=>{const v=(id)=>{const e=document.getElementById('${W}'+id);return e?{text:(e.innerText||'').trim(),visible:!!e.offsetParent}:null};return{save:v('save_peptide_checkpoint'),open:v('open_peptide_checkpoint'),status:v('peptide_checkpoint_status')}})()`);
  log('panel', await st());
  await page.eval(`document.getElementById('${W}save_peptide_checkpoint').click()`); await sleep(3000); await settle(180000, 4000);
  const saved = await st(); log('after save', saved); await desk('checkpoint saved'); shot('checkpoint-saved');
  await closeAsk('checkpoint-saved', false);
  L.killAll(); await sleep(2000);
  const file = ((saved.status || {}).text || '').replace(/^Checkpoint saved:\s*/, '').trim(); log('file', file, fs.existsSync(file));
  await start(); await step('setup', setup); await desk('reopened');
  await page.set(`${W}peptide_checkpoint_typed`, file); await sleep(3000);
  await page.eval(`document.getElementById('${W}open_peptide_checkpoint').click()`); await sleep(3000); await settle(180000, 4000);
  log('after open', await st()); await desk('checkpoint opened'); shot('checkpoint-opened'); log('errors in the log', errorsInLog());
  await closeAsk('checkpoint-opened', false);
};

// ---------------------------------------------------------------- re-audit of the repair
const panelState = () => page.eval(`(()=>{const e=document.getElementById('${W}peptide_checkpoint_status');return e?e.innerText.trim():null})()`);
const saveCheckpoint = async (tag) => { await page.eval(`document.getElementById('${W}save_peptide_checkpoint').click()`); await sleep(3000); await settle(180000, 4000); const t = await panelState(); log('checkpoint', tag, t); return (t || '').replace(/^Checkpoint saved:\s*/, '').trim(); };
const openCheckpoint = async (file) => { await page.set(`${W}peptide_checkpoint_typed`, file.replace(/\\/g, '/')); await sleep(3000); await page.eval(`document.getElementById('${W}open_peptide_checkpoint').click()`); await sleep(3000); await settle(180000, 4000); log('checkpoint opened', await panelState()); };
const boxText = () => L.shellEvents().filter((e) => e.event === 'close-question').slice(-1).map((e) => e.message);
const changeDesign = async () => {
  await goTab('design'); const b = (x) => `${W}${STEP.design}-builder-${x}`;
  await page.set(b('main_tabs'), 'Contrasts'); await sleep(1000);
  const c = await page.options(b('contrast_group1')); const g = c.filter(Boolean); log('contrast groups', g);
  const cur = await page.eval(`[document.getElementById('${b('contrast_group1')}').value,document.getElementById('${b('contrast_group2')}').value]`);
  await page.select(b('contrast_group1'), [cur[1] || g[1]], false); await page.select(b('contrast_group2'), [cur[0] || g[0]], false);
  await page.clickId(b('add_contrast')); await desk('contrast added, not saved'); await page.clickId(b('save_results')); await sleep(3000);
  await page.notes('saving a changed design'); shot(`${TAG}-${ROUTE}-design-changed`);
  await page.eval("(()=>{const m=document.querySelector('.modal.in');if(!m)return;const b=Array.from(m.querySelectorAll('button')).filter(e=>/save|continue|yes|confirm/i.test(e.innerText));if(b.length)b[b.length-1].click()})()");
  await settle(300000, 4000);
};
const again = async () => { await page.eval(`(()=>{const a=document.querySelector('[id="${TABSET}"] a');a.click()})()`); await settle(60000); await importData(); };
async function figureNames() {
  await goTab('da'); await sleep(4000);
  const list = `(()=>{const f=Array.from(document.querySelectorAll('iframe[srcdoc]')).find(x=>x.offsetParent);if(!f)return null;const w=f.contentWindow;return {title:f.title,links:Array.from(w.document.querySelectorAll('a[href="#"]')).map(a=>a.textContent.trim())}})()`;
  const l = await page.eval(list); log('volcano links', l); if (!l) return;
  for (const want of l.links.filter((t) => /png|svg|csv/i.test(t)).slice(0, 5)) {
    const known = new Set(L.windows().map((w) => w.id));
    await page.eval(`(()=>{const f=Array.from(document.querySelectorAll('iframe[srcdoc]')).find(x=>x.offsetParent);Array.from(f.contentWindow.document.querySelectorAll('a[href="#"]')).find(a=>a.textContent.trim()===${JSON.stringify(want)}).click()})()`);
    await sleep(6000); log('save window', want, L.windows().filter((w) => !known.has(w.id)).map((w) => w.title)); shot(`names-${ROUTE}-${want.replace(/\W+/g, '_')}`); key('esc'); await sleep(2500);
  }
  await daButtons('names');
}
const normal = async () => { await step('qc', qc); await step('normalise', normalise); await exportNow('now'); await desk('exported'); };
M.marks = async () => {
  cacheFor(); await start(); await step('setup', setup); await step('import', importData); await step('design', design); await normal();
  await step('analyse', () => analyse(false)); await desk('analysed'); await page.notes('analysed'); hashes('after DA');
  await step('names', figureNames); await desk('after the names');
  await step('design changed', changeDesign); await desk('design changed and saved');
  await normal();
  await step('import again', again); await page.notes('second import'); await desk('second import'); shot(`${TAG}-${ROUTE}-second-import`);
  log('errors in the log', errorsInLog()); await closeAsk('final', false); log('question', boxText());
};
M.repeat = async () => { // DIA: failed saves, a saved checkpoint, the same step again with another value
  cacheFor(); await start(); await step('setup', setup); await step('import', importData); await step('design', design); await desk('design');
  const dir = path.join(BASE, 'scripts', 'proteomics', 'peptide-checkpoints');
  fs.rmSync(dir, { recursive: true, force: true }); fs.writeFileSync(dir, 'a file in the way'); await saveCheckpoint('blocked by a file'); await desk('after a failed save');
  fs.rmSync(dir); fs.mkdirSync(dir); if (!WIN) fs.chmodSync(dir, 0o555); await saveCheckpoint('read-only folder'); await desk('after a second failed save'); if (!WIN) fs.chmodSync(dir, 0o755);
  await goTab('qc'); await page.set(qcId('qc_tabs_lfq'), 'Peptide QC');
  const run = async (i, extra) => { const [t, a, c] = DIA_PEPTIDE[i]; await page.set(qcId('peptide_qc-peptide_filter_tabs'), t); await sleep(700); await apply(a, (c || []).concat(extra || [])); };
  await run(0); await run(1); await run(2); await desk('three peptide steps');
  await saveCheckpoint('good'); await desk('checkpoint saved');
  await run(2, [['peptide_qc-intensity_filter-intensity_cutoff_percentile', 30]]); await desk('the intensity filter again with another value');
  await saveCheckpoint('second good'); await desk('second checkpoint saved');
  await run(3); await desk('the next step'); log('errors in the log', errorsInLog());
  await closeAsk('final', false); log('question', boxText());
};
M.setuponly = async () => {
  if (omic === 'proteomics' && !process.env.UX_RO) cacheFor(); await start(); const before = L.tree(PROJECTS, 4000);
  await step('setup', setup).catch((e) => log('setup did not go on', e.message)); log('page open', await page.has(`${W}setup_import-search_results_typed`)); await page.notes('setup'); shot(`${TAG}-${ROUTE}-setup`);
  log('left in the folder', fs.readdirSync(PROJECTS), 'files before', before.length);
};
M.refused = async () => { // a new DIA import on a disk without hard links
  cacheFor(); await start(); await step('setup', setup); await page.notes('warning at setup'); shot(`${TAG}-${ROUTE}-setup`);
  const before = L.tree(BASE, 6000); await step('import', importData); const after = L.tree(BASE, 6000);
  await page.notes('import'); await desk('import refused'); shot(`${TAG}-${ROUTE}-refused`);
  log('files changed by the refused import', after.filter((x) => !before.includes(x)), before.filter((x) => !after.includes(x)));
  log('design tab', await page.eval(`(()=>{const a=document.querySelector('[id="${TABSET}"] a[data-value="${TAB.design}"]');return a.className+'|'+a.closest('li').className})()`));
  await closeAsk('final', false);
};
M.forusb = async () => {
  cacheFor(); await start(); await step('setup', setup); await step('import', importData); await step('design', design);
  if (ROUTE === 'dia') await saveCheckpoint('for the copy'); await normal(); await step('analyse', () => analyse(false)); await closeAsk('final', false);
};
M.oncopy = async () => {
  await start(); await step('setup', setup); await page.notes('setup of the copy'); shot(`${TAG}-${ROUTE}-setup`);
  await step('load and analyse', async () => { await goTab('da'); await page.testid(`${short}-da-load-session`, 20000); await settle(300000, 4000); await page.notes('loaded'); await analyse(false); });
  await desk('session loaded and analysed'); log('errors in the log', errorsInLog()); await closeAsk('one', false); L.killAll(); await sleep(3000);
  const dir = path.join(BASE, 'scripts', 'proteomics', 'peptide-checkpoints'); if (!fs.existsSync(dir) || process.env.UX_SHORT) return;
  const file = fs.readdirSync(dir).filter((f) => /msdia\.tar$/.test(f)).map((f) => path.join(dir, f))[0];
  await start(); await step('setup', setup); await openCheckpoint(file); await desk('checkpoint opened'); await step('qc on the copy', qc); log('errors in the log', errorsInLog()); shot(`${TAG}-${ROUTE}-qc`);
};
const mainPid = () => L.shortProcs().filter((p) => p.kind === 'main').map((p) => p.pid)[0];
const signal = async (tag, dir) => {
  const before = question().length; const pid = mainPid(); const t = Date.now(); process.kill(pid, 'SIGTERM');
  while (Date.now() - t < 30000 && L.procs().length) await sleep(100);
  log('SIGTERM', tag, { ms: Date.now() - t, left: L.shortProcs(), questions: question().length - before }); await sleep(2000);
  log('odd files', tag, L.tree(dir, 5000).filter((f) => /lock|tmp|temp|partial|staging|\.wal|incomplete/i.test(f)).slice(0, 40)); L.killAll();
};
M.term = async () => {
  const data = F.bigData(8000, 6); const dir = path.join(L.WORK, 'projects', 'signalled'); F.uniprotCache(dir, LABEL);
  const open = async () => { await start(); await F.home(page); await F.setup(page, LABEL, dir); };
  for (const ms of [1500, 4500, 8000]) { await open(); await F.importFields(page, data); await page.eval("document.querySelector('[data-testid=\"prot-import-process\"]').click()"); await sleep(ms); log('busy', await page.eval("document.documentElement.classList.contains('shiny-busy')", 1500).catch(() => 'no answer')); await signal(`import after ${ms} ms`, dir); }
  for (const ms of [1500, 5000, null]) {
    await open(); await page.notes('reopened'); await F.importData(page, data); await F.design(page);
    const a = await F.qc(page, 'peptide_qc-qvalue_filter-apply_qvalue_filter'); await sleep(40000); await page.idle(4000, 600000);
    await page.eval(`document.querySelector('[id="${a}"]').click()`);
    if (ms !== null) { await sleep(ms); await desk('during the step'); await signal(`step after ${ms} ms`, dir); } else { await sleep(3000); await settle(600000, 5000); await page.notes('the step after reopening'); log('errors in the log', errorsInLog()); }
  }
};
M.termexport = async () => { // a good export exists; the next one is cut off
  cacheFor(); await start(); await step('setup', setup); await step('import', importData); await step('design', design); await normal(); await step('analyse', () => analyse(false));
  const cut = async (ms) => {
    await goTab('norm'); await page.set(nid('norm_qc_tabs'), 'Correlation Filtering'); await sleep(1500); const n = L.tree(BASE, 6000);
    await page.eval(`Array.from(document.querySelectorAll(${JSON.stringify(T(`${short}-norm-export-session`))})).find(x=>x.offsetParent).click()`); await sleep(ms); await signal(`export after ${ms} ms`, BASE);
    const m = L.tree(BASE, 6000); log('new files', m.filter((x) => !n.includes(x)).slice(0, 40)); };
  const reload = async () => { await start(); await step('setup', setup); await step('load', async () => { await goTab('da'); await page.testid(`${short}-da-load-session`, 20000); await settle(300000, 4000); await page.notes('loaded'); }); await step('analyse', () => analyse(false)); await desk('loaded and analysed'); log('errors in the log', errorsInLog()); };
  for (const ms of [700, 2500]) { await cut(ms); await reload(); }
};

const reload = async (tag) => { await start(); await step('setup', setup); await step('load', async () => { await goTab('da'); await page.testid(`${short}-da-load-session`, 20000); await settle(300000, 4000); await page.notes(`loaded ${tag}`); }); log('comparisons after loading', tag, await page.eval(`Array.from(document.querySelectorAll('[id*="-da_"],[id*="contrast"]')).filter(e=>e.offsetParent&&/groupKO|KO_vs|WT_vs/.test(e.innerText||'')).map(e=>e.id+': '+e.innerText.slice(0,120)).slice(0,6)`)); shot(`${TAG}-${ROUTE}-${tag}`); };
M.regroup = async () => {
  if (omic === 'proteomics') cacheFor(); await start(); await step('setup', setup); await step('import', importData); await step('design', design); await normal(); await step('analyse', () => analyse(false));
  await step('names', async () => { const tab = await page.eval(`(()=>{const a=Array.from(document.querySelectorAll('a')).find(x=>x.offsetParent&&/^\\s*Volcano/i.test(x.innerText));if(!a)return null;a.click();return a.innerText})()`); log('volcano tab', tab); await sleep(9000);
    const pick = `Array.from(document.querySelectorAll('select[id$="volcano_assay"]')).map(e=>({id:e.id,values:Array.from(e.options).map(o=>o.value).concat(Object.keys((e.selectize||{}).options||{}))}))`; const assays = await page.eval(pick); log('assays', assays);
    for (const v of ((assays[0] || {}).values || [null]).filter((x, i, a) => a.indexOf(x) === i)) { if (v) { await page.select(assays[0].id, [v], false); await sleep(9000); } log('assay', v); shot(`volcano-${ROUTE}-${v}`); await figureNames(); } });
  await step('comparison added', changeDesign); await desk('comparison added after the export'); await closeAsk('comparison', false); L.killAll(); await sleep(2000);
  await reload('after-new-comparison'); await desk('loaded');
};
M.group = async () => {
  if (omic === 'proteomics') cacheFor(); await start(); await step('setup', setup); await step('import', importData); await step('design', design); await normal();
  await goTab('design'); const b = (x) => `${W}${STEP.design}-builder-${x}`; await page.set(b('main_tabs'), 'Assign Metadata'); await sleep(1500);
  const runs = await page.options(b('selected_runs')); const groups = (await page.options(b('factor1_select'))).filter(Boolean); log('runs', runs, groups);
  await page.select(b('selected_runs'), [runs[0]]); await sleep(800); const now = await page.eval(`document.getElementById('${W}${STEP.design}').innerText.slice(0,1)`).catch(() => null);
  for (const g of groups) { await page.select(b('selected_runs'), [runs[0]]); await sleep(500); await page.select(b('factor1_select'), [g], false); await page.clickId(b('assign_metadata')); await sleep(1500); await page.clickId(b('save_results')); await sleep(3000); await page.notes(`group ${g} saved`); shot(`${TAG}-${ROUTE}-${g}`);
    await page.eval("(()=>{const m=document.querySelector('.modal.in');if(!m)return;const b=Array.from(m.querySelectorAll('button')).filter(e=>/save|continue|yes|confirm/i.test(e.innerText));if(b.length)b[b.length-1].click()})()"); await settle(300000, 4000); await desk(`group ${g} saved`); }
  await closeAsk('final', false);
};
M.sessions = async () => { // control: a second export that is not cut off; then a cut-off one, and the earlier session in a fresh project
  cacheFor(); await start(); await step('setup', setup); await step('import', importData); await step('design', design); await normal(); await step('analyse', () => analyse(false));
  await closeAsk('one', false); L.killAll(); await sleep(2000); await reload('first-session'); await closeAsk('two', false); L.killAll(); await sleep(2000);
  await start(); await step('setup', setup); await step('import', importData); await step('design', design); await normal(); await sleep(1500);
  const dir = path.join(BASE, 'scripts', 'proteomics'); const list = () => fs.readdirSync(dir).filter((f) => /msdia\.tar$/.test(f)).sort(); log('sessions', list());
  const before = Object.fromEntries(L.tree(dir, 5000).map((f) => [f, 1]));
  await goTab('norm'); await page.set(nid('norm_qc_tabs'), 'Correlation Filtering'); await sleep(1500);
  await page.eval(`Array.from(document.querySelectorAll(${JSON.stringify(T(`${short}-norm-export-session`))})).find(x=>x.offsetParent).click()`); await sleep(1200); await signal('export', BASE); log('changed by the cut export', L.tree(dir, 5000).filter((f) => !before[f]).slice(0, 30)); log('sessions', list());
  await reload('after-the-cut'); log('errors in the log', errorsInLog()); L.killAll(); await sleep(2000);
  const last = path.join(dir, list().slice(-1)[0]); const fresh = path.join(L.WORK, 'projects', 'fresh'); F.uniprotCache(fresh, LABEL);
  await start(); await F.home(page); await F.setup(page, LABEL, fresh); await goTab('da').catch((e) => log('tab', e.message)); const box = await page.eval(`(document.querySelector('[id$="session_archive_typed"]')||{}).id`); log('typed box', box);
  await page.set(box, last); await sleep(3000); await page.testid(`${short}-da-load-session`, 20000); await settle(300000, 4000); await page.notes('earlier session in a fresh project'); shot('fresh'); log('errors in the log', errorsInLog());
};
// integration on the committed corpus
M.integration = async () => {
  const src = path.resolve(L.HERE, '..', '..', 'tests', 'testdata', 'integration', 'corpus');
  for (const o of ['lipidomics', 'metabolomics', 'proteomics', 'transcriptomics']) fs.cpSync(path.join(src, o), path.join(BASE, 'integration', o), { recursive: true });
  await start();
  await page.testid('tile-integration'); await page.testid('btn-start-analysis');
  await page.waitFor("document.getElementById('project_dir')", 30000, 'setup'); await sleep(1000);
  await page.set('experiment_label', LABEL); await page.set('project_dir', PROJECTS.replace(/\\/g, '/'));
  await page.testid('btn-confirm-setup'); await sleep(2500);
  if (await page.eval("!!document.querySelector('[data-testid=\"btn-reuse-project\"]')")) await page.testid('btn-reuse-project');
  await settle(180000); await page.notes('integration open');
  const tab = async (t) => { await page.click(`[id="integration_workflow-integration_tabs"] a[data-value="${t}"]`, 60000); await settle(120000); shot(`int-${t}`); };
  const pressButton = async (testid, wait = true) => { const s = `(()=>{const e=document.querySelector('[data-testid="${testid}"]');const b=e&&(e.matches('button,a')?e:e.querySelector('button,a'));return b&&!b.disabled?b:null})()`; await page.waitFor(`!!${s}`, 120000, testid); await page.eval(`${s}.click()`); if (wait) await settle(900000, 5000); };
  await tab('import'); await pressButton('integration-import-commit'); await desk('integration imported');
  await tab('alignment'); await pressButton('integration-alignment-confirm'); await desk('table confirmed');
  await tab('model'); await pressButton('integration-model-run', false); await sleep(2500); await desk('training'); shot('int-training');
  if (process.env.UX_TRAINONLY) {
    for (let i = 0; i < 6; i++) { await sleep(10000); await desk(`after ${i * 10 + 12} s`); await page.notes(`training ${i}`); log('model tab', await page.eval("(()=>{const p=document.querySelector('#integration_workflow-integration_tabs')?.closest('div')?.querySelector('.tab-pane.active');return p?p.innerText.replace(/\\s+/g,' ').slice(0,1800):null})()").catch((e) => e.message)); }
    shot('intshare-model'); log('R log', rlogLines().slice(-40).map((l) => l.slice(0, 300))); log('left', L.tree(BASE, 4000).filter((f) => /lock|tmp|multischolar-check/i.test(f)).slice(0, 20)); await closeAsk('one', false); return;
  }
  await closeAsk('training');
  await settle(900000, 6000); await page.notes('trained'); await desk('trained'); shot('int-trained');
  await closeAsk('trained');
  await tab('results'); await pressButton('integration-results-save'); await sleep(3000); await desk('results saved'); shot('int-saved');
  log('flush times', flushTimes()); log('errors in the log', errorsInLog()); hashes('integration');
  await tab('import'); await pressButton('integration-import-commit'); await desk('imported again after saving');
  await closeAsk('final', false);
};
const everyR = () => (WIN ? L.sh('pwsh', ['-NoProfile', '-c', "Get-CimInstance Win32_Process | ? { $_.Name -match '^(R|Rscript|Rterm|python|cmd|conhost|supervisor)' } | % { \"$($_.ProcessId) $($_.Name) $($_.CommandLine)\" }"]) : L.sh('bash', ['-c', "ps -eo pid,ppid,etimes,args | grep -E 'Rscript|/exec/R|supervisor|mofapy' | grep -v grep || true"])).split('\n').map((l) => l.slice(0, 200));
// stop the step and close: what is left, and does the project go on afterwards
M.stop = async () => {
  const data = F.bigData(8000, 6);
  const dir = path.join(L.WORK, 'projects', 'stopped');
  const open = async () => { await start(); await F.home(page); await F.setup(page, LABEL, dir); };
  F.uniprotCache(dir, LABEL); await open();
  await F.importFields(page, data);
  await page.eval("document.querySelector('[data-testid=\"prot-import-process\"]').click()"); await sleep(3500);
  await desk('during the import'); log('busy', await page.eval("document.documentElement.classList.contains('shiny-busy')", 5000).catch((e) => e.message));
  const left = async (tag) => { await sleep(3000); const t = L.tree(dir, 4000);
    log('LEFT', tag, { processes: L.procs().length, everyR: everyR(), odd: t.filter((f) => /lock|tmp|partial|staging|\.wal/i.test(f)).slice(0, 40), files: t.length }); };
  const stopIt = async (tag) => { const asked = await closeAsk(tag, false); if (asked) { key('tab'); await sleep(400); key('enter'); } const end = Date.now() + 40000; while (Date.now() < end && L.procs().length) await sleep(500); log('ended', tag, { asked, processes: L.procs().length }); await left(tag); L.killAll(); };
  await stopIt('during-import');
  await open(); await page.notes('reopened after a stopped import');
  await F.importData(page, data); await F.design(page);
  const a = await F.qc(page, 'peptide_qc-qvalue_filter-apply_qvalue_filter'); await sleep(40000); await page.idle(4000, 600000);
  await page.eval(`document.querySelector('[id="${a}"]').click()`); await sleep(2500); await desk('during the step'); log('R processes', everyR());
  await stopIt('during-step');
  await open(); await page.notes('reopened after a stopped step');
  await F.importData(page, data); await F.design(page);
  const b = await F.qc(page, 'peptide_qc-qvalue_filter-apply_qvalue_filter'); await sleep(40000); await page.idle(4000, 600000);
  await page.eval(`document.querySelector('[id="${b}"]').click()`); await sleep(3000); await settle(600000, 5000);
  await page.notes('the step after reopening'); await desk('the step after reopening'); log('flush times', flushTimes()); log('errors in the log', errorsInLog());
  await stopIt('last');
};

M.saveall = async () => {
  cacheFor(); await start(); await step('setup', setup); await step('import', importData); await step('design', design); await step('qc', qc); await step('normalise', normalise);
  if (omic !== 'transcriptomics') { await exportNow('now'); await desk('exported'); }
  await step('analyse', () => analyse(false)); await desk('analysed');
  for (const which of (lane.assays || [null]).filter((x, i, l) => x || !i)) {
    await step(`volcano ${which}`, async () => {
      log('volcano tab', String(await page.eval(`(()=>{const a=Array.from(document.querySelectorAll('[id^="${W}"] a[data-toggle="tab"], [id^="${W}"] a[data-bs-toggle="tab"]')).filter(x=>x.offsetParent&&/volcano/i.test(x.innerText))[0];if(!a)return null;a.click();return a.innerText.trim()})()`)));
      await sleep(8000); await settle(300000);
      if (which) { await page.set(id('da', 'volcano_assay'), which); await sleep(8000); await settle(300000); }
    });
    shot(`volcano-${ROUTE}-${which}`);
    try { await saveAllHere(); } catch (e) { log('SAVE ALL FAILED', which, e.message.slice(0, 300)); workerLogs(); }
  }
  log('errors in the log', errorsInLog()); await closeAsk('final', false); log('question', boxText());
};
async function saveAllHere() {
  const doc = `Array.from(document.querySelectorAll('[id$="volcano_glimma"]')).map(e=>e.querySelector('iframe')).find(f=>f&&f.offsetParent)`;
  try {
    await page.waitFor(`(()=>{const f=${doc};return f&&f.contentDocument&&Array.from(f.contentDocument.querySelectorAll('a')).some(a=>a.innerText==='Save All')})()`, 180000, 'Save All');
  } catch (e) {
    log('no table', omic, await page.eval(`Array.from(document.querySelectorAll('[id$="volcano_glimma"]')).map(e=>({id:e.id,shown:!!e.offsetParent,html:e.innerHTML.slice(0,300),text:Array.from(e.querySelectorAll('iframe')).map(f=>f.contentDocument&&f.contentDocument.body.innerText.slice(0,200))}))`));
    log('selects', await page.eval(`Array.from(document.querySelectorAll('[id*="volcano_"]')).filter(e=>/SELECT|INPUT/.test(e.tagName)).map(e=>[e.id,e.value,e.checked])`));
    throw e;
  }
  log('frame', omic, await page.eval(`(()=>{const f=${doc};return {sandbox:f.getAttribute('sandbox'),genes:f.contentWindow.document.querySelectorAll('table tbody tr').length}})()`));
  const centre = (pick) => page.eval(`(()=>{const f=${doc};const e=${pick};const o=f.getBoundingClientRect();const r=e.getBoundingClientRect();return {x:o.left+r.left+r.width/2,y:o.top+r.top+r.height/2}})()`);
  const mouse = (type, at) => page.send('Input.dispatchMouseEvent', { type, x: at.x, y: at.y, button: type === 'mouseMoved' ? 'none' : 'left', clickCount: 1 });
  const table = () => page.eval(`(()=>{const f=${doc};const w=f.contentWindow;const d=f.contentDocument;return {info:Array.from(d.querySelectorAll('.dataTables_info')).map(e=>e.innerText),rows:d.querySelectorAll('table tbody tr').length,confirmIs:String(w.confirm).slice(0,160)}})()`);
  log('table', omic, await table());
  log('filtered', await page.eval(`(()=>{const f=${doc};const w=f.contentWindow;const q=f.contentDocument.querySelector('.dataTables_filter input');if(!q)return 'no search box';q.value='1';for(const t of ['keyup','input','search'])q.dispatchEvent(new w.Event(t,{bubbles:true}));return q.value})()`)); await sleep(2000);
  log('table after the filter', omic, await table());
  if (omic !== 'proteomics') log('another question', await page.eval(`(()=>{const w=${doc}.contentWindow;return [w.confirm('Delete everything?'),w.confirm(''),w.confirm('Please note. This will save the table'),w.confirm('This will save the table and counts data for all 5 genes.')]})()`));
  await page.eval(`(()=>{const f=${doc};f.scrollIntoView({block:'start'});f.contentDocument.querySelector('.saveSubset').scrollIntoView({block:'center'});})()`);
  await sleep(1500);
  const button = await centre("f.contentDocument.querySelector('.saveSubset')");
  // Glimma's "Save Data" opens its list on a click
  const click = async (at) => { await mouse('mouseMoved', at); await sleep(300); await mouse('mousePressed', at); await mouse('mouseReleased', at); };
  await click(button); await sleep(1500);
  const link = await centre("Array.from(f.contentDocument.querySelectorAll('a')).find(a=>a.innerText==='Save All')");
  log('pressing', { button, link, shown: await page.eval(`(()=>{const f=${doc};return Array.from(f.contentDocument.querySelectorAll('a')).find(a=>a.innerText==='Save All').offsetParent!==null})()`) });
  await mouse('mouseMoved', link); await sleep(1000); shot(`${ROUTE}-before-press`);
  const known = new Set(L.windows().map((w) => w.id));
  const before = snapshot();
  // not awaited: a confirm() box holds the answer back until it is closed
  mouse('mousePressed', link).catch(() => {}); mouse('mouseReleased', link).catch(() => {});
  const end = Date.now() + 60000;
  let n = 0; let asked = false;
  while (Date.now() < end) {
    await sleep(4000);
    const box = L.windows().find((w) => !known.has(w.id) && w.w > 100 && w.h > 60);
    // the page's confirm() box has no title and is not in the window list: Return presses its default button
    if (!box && n === 0 && !asked) { asked = true; shot(`${ROUTE}-asked`); key('enter'); log('Return pressed, no titled window yet', omic); }
    if (!box) continue;
    known.add(box.id);
    shot(`${ROUTE}-window-${++n}`); log('window', omic, { title: box.title, w: box.w, h: box.h });
    if (!WIN) L.sh('wmctrl', ['-i', '-a', box.id]);
    await sleep(800);
    if (box.h > 320) { const d = L.windows().find((w) => w.id === box.id) || box; L.xdo('mousemove', String(d.x + d.w - 42), String(d.y + d.h - 44)); L.xdo('click', '1'); } else key('enter');
  }
  shot(`${ROUTE}-after`);
  const saved = changed(before).filter((p) => /[.]csv$/i.test(p));
  log('SAVE ALL', omic, { windows: n, files: saved.map((p) => ({ name: path.basename(p), rows: fs.readFileSync(p, 'utf8').split(/\r\n/).length - 1 })) });
}


// each omic: a new project on the local disk (accepted?), its copy on the share (refused?), a new one on the share (refused?)
const copyTree = (a, b) => { fs.mkdirSync(b, { recursive: true }); for (const e of fs.readdirSync(a, { withFileTypes: true })) { const x = path.join(a, e.name); const y = path.join(b, e.name); if (e.isDirectory()) copyTree(x, y); else fs.writeFileSync(y, fs.readFileSync(x)); } };
M.lockexist = async () => {
  const share = process.env.UX_SHARE; const local = path.join(L.WORK, 'projects', 'Donn\u00e9es \u6587\u4ef6 & (1)'); fs.mkdirSync(local, { recursive: true });
  const windowText = () => page.eval("Array.from(document.querySelectorAll('.modal.in .modal-content, .shiny-notification')).map(e=>e.innerText.trim().replace(/\\s+/g,' ').slice(0,900))");
  const go = async (dir, name) => { await page.set('experiment_label', name); await page.set('project_dir', dir.replace(/\\/g, '/')); await sleep(800); const t = Date.now(); await page.testid('btn-confirm-setup');
    await sleep(9000);     await page.waitFor("(()=>{const m=document.querySelector('.modal.in');return !m||/cannot (work|open)|already exists/i.test(m.innerText)})()", 90000, 'an answer').catch((e) => log('no answer', e.message)); await sleep(1500); return Date.now() - t; };
  const list = (d) => L.tree(d, 6000).sort();
  for (const lid of ['prot_lfq', 'lipid_canonical', 'metab_lc', 'trx_screen']) {
    use(lid);
    await step(`local ${omic}`, async () => { await start(); await tile(); const ms = await go(local, omic); await page.waitFor(`document.querySelector('[data-testid="${short}-tab-${omic === 'proteomics' ? 'setup' : 'import'}"]')`, 120000, 'the omic page'); await settle(120000); log('LOCAL', omic, { ms, notes: await windowText(), files: list(path.join(local, omic)).length }); shot(`local-${omic}`); });
    L.killAll(); await sleep(3000);
    copyTree(path.join(local, omic), path.join(share, 'old', omic));
    const before = list(share);
    await step(`share ${omic}`, async () => { await start(); await tile();
      for (const [kind, dir, name] of [['EXISTING', path.join(share, 'old'), omic], ['NEW', path.join(share, 'old'), `new-${omic}`]]) {
        const ms = await go(dir, name); log(kind, omic, { ms, window: await windowText(), reuse: await page.eval("!!document.querySelector('[data-testid=\"btn-reuse-project\"]')"), page: await page.has(`${W}${STEP.import}-search_results_typed`) }); shot(`${kind}-${omic}`); }
      const ms = await go(local, `after-${omic}`); await sleep(6000); await settle(120000); log('LOCAL AFTER REFUSAL', omic, { ms, window: await windowText() }); });
    const after = list(share); log('changed on the share', omic, { added: after.filter((x) => !before.includes(x)), gone: before.filter((x) => !after.includes(x)), files: after.length });
    L.killAll(); await sleep(3000);
  }
};

// Integration alone: a local project that holds other omics opens and imports; its copy on the share and a new one there are refused
M.lockint = async () => {
  const share = process.env.UX_SHARE; const local = path.join(L.WORK, 'projects', 'int-local'); const src = path.resolve(L.HERE, '..', '..', 'tests', 'testdata', 'integration', 'corpus');
  for (const o of ['lipidomics', 'metabolomics', 'proteomics', 'transcriptomics']) copyTree(path.join(src, o), path.join(local, 'mixed', 'integration', o));
  fs.mkdirSync(path.join(local, 'mixed', 'results', 'proteomics'), { recursive: true }); fs.writeFileSync(path.join(local, 'mixed', 'results', 'proteomics', 'kept.txt'), 'x');
  copyTree(path.join(local, 'mixed'), path.join(share, 'old', 'mixed'));
  const text = () => page.eval("Array.from(document.querySelectorAll('.modal.in .modal-content, .shiny-notification')).map(e=>e.innerText.trim().replace(/\\s+/g,' ').slice(0,900))");
  const go = async (dir, name) => { await page.set('experiment_label', name); await page.set('project_dir', dir.replace(/\\/g, '/')); await sleep(800); await page.testid('btn-confirm-setup'); await sleep(12000); };
  const open = async () => { await start(); await page.testid('tile-integration'); await page.testid('btn-start-analysis'); await page.waitFor("document.getElementById('project_dir')", 30000, 'setup'); await sleep(1000); };
  const reuse = () => page.eval("!!document.querySelector('[data-testid=\"btn-reuse-project\"]')");
  const tabs = () => page.eval("!!document.querySelector('[id=\"integration_workflow-integration_tabs\"]')");
  await step('share', async () => { await open(); const before = L.tree(share, 6000).sort();
    for (const [kind, name] of [['EXISTING', 'mixed'], ['NEW', 'fresh']]) { await go(path.join(share, 'old'), name); log(kind, { window: await text(), reuse: await reuse(), page: await tabs() }); shot(`int-${kind}`); }
    const after = L.tree(share, 6000).sort(); log('changed on the share', { added: after.filter((x) => !before.includes(x)), gone: before.filter((x) => !after.includes(x)), files: after.length }); });
  await step('local', async () => {
    await go(local, 'mixed'); log('LOCAL EXISTING', { reuse: await reuse(), window: await text() }); if (await reuse()) await page.testid('btn-reuse-project'); await settle(180000); log('opened', await tabs());
    await page.click('[id="integration_workflow-integration_tabs"] a[data-value="import"]', 60000); await settle(60000);
    const b = `(()=>{const e=document.querySelector('[data-testid="integration-import-commit"]');return e&&(e.matches('button,a')?e:e.querySelector('button,a'))})()`; await page.eval(`${b}.click()`); await settle(120000);
    await page.click('[id="integration_workflow-integration_tabs"] a[data-value="alignment"]', 60000); await settle(60000); log('sample matching', await page.eval("document.querySelector('.tab-pane.active .tab-pane.active, .tab-pane.active').innerText.replace(/\\s+/g,' ').slice(0,900)")); shot('int-local'); });
  L.killAll(); await sleep(3000);
  await step('local new', async () => { await open(); await go(local, 'fresh'); await settle(180000); log('LOCAL NEW', { opened: await tabs(), window: await text() }); });
};
// the closing sentence: before an analysis, after it, and after normalising again
M.sentence = async () => {
  const ask = async (tag) => { await desk(tag); await closeAsk(tag); log('SENTENCE', tag, L.shellEvents().filter((e) => e.event === 'close-question').slice(-1)); };
  cacheFor(); await start(); await step('setup', setup); await step('import', importData); await ask('imported');
  await step('design', design); await step('qc', qc); await step('normalise', normalise); await ask('normalised');
  await step('analyse', () => analyse(false)); await ask('analysed'); await step('normalise again', normalise); await ask('normalised again');
};
L.scenario(`${TAG}-${ROUTE}`, M[MODE], Number(process.env.UX_MINUTES || 40));
