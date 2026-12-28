'use strict';
// The installed application driven from outside with synthetic data (test tooling only; see README.md).
// node inst.js <kind>-<route>[-<variant>]; the kinds are the functions of S at the end of this file.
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
const LANE_ID = { dia: 'prot_dia', limpa: 'prot_dia_limpa', lfq: 'prot_lfq', fragpipe: 'prot_lfq_fragpipe', tmt: 'prot_tmt', metab: 'metab_lc', lipid: 'lipid_canonical', trx: 'trx_screen' };
const [KIND, KEY = 'dia', VARIANT = ''] = ROUTE.split('-');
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
use(LANE_ID[KEY] || 'prot_dia');
const id = (step, input) => `${W}${STEP[step]}-${input}`;
const T = (x) => `[data-testid="${x}"]`;
const I = (x) => `[id="${x}"]`;

const HOME = os.homedir();
const DOWN = path.join(HOME, 'Downloads');
let PROJECTS = path.join(L.WORK, 'projects', KEY);
const LABEL = 'evidence';
let BASE = path.join(PROJECTS, LABEL);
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
  for (const [p, v] of snapshot()) if (before.get(p) !== v && !/ntuser|[\\/]Recent$|\.config|\.cache|\.local|\.pki|\.bash|\.Xauth/.test(p)) out.push(p);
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
const watchNotes = () => page.eval(`(()=>{if(!window.__uxObs){window.__uxNotes=[];window.__uxObs=new MutationObserver(()=>{document.querySelectorAll('.shiny-notification').forEach(n=>{const t=n.innerText.trim().replace(/\\s+/g,' ').slice(0,900);if(t&&!window.__uxNotes.includes(t))window.__uxNotes.push(t);});});window.__uxObs.observe(document.body,{childList:true,subtree:true,characterData:true});}window.__uxNotes.length=0;})()`).catch((e) => log('notice watcher not set', e.message));
const readNotes = () => page.eval('(window.__uxNotes||[]).slice(0,30)').catch(() => 'page does not answer');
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
    await clearNotices(); await sleep(500); await watchNotes();
    const before = snapshot(); const from = rlogLines().length; const t = Date.now();
    await page.eval(`(()=>{const e=Array.from(document.querySelectorAll(${JSON.stringify(sel)})).find(x=>x.offsetParent);e.scrollIntoView({block:'center'});e.click();})()`);
    r.settled = await settle(max);
    await sleep(1500);
    r.seconds = Math.round((Date.now() - t) / 1000);
    r.screen = await page.eval(SCREEN).catch(() => 'page does not answer');
    r.shown = await readNotes();
    const c = changed(before);
    r.files = c.length;
    r.changed = c.slice(0, 80).map(inspect);
    r.log = newLog(from);
    shot(`p${String(seq).padStart(2, '0')}-${tag}-${button}`);
  } catch (e) { r.result = `driver: ${e.message}`; shot(`p${String(seq).padStart(2, '0')}-${tag}-${button}`); }
  record(r);
  return r;
}

// ------------------------------------------------------------------ the shell's own boxes (its log says what they said)
const events = (name) => {
  const dir = L.logsDir();
  if (!fs.existsSync(dir)) return [];
  return fs.readdirSync(dir).filter((f) => f.startsWith('shell-')).sort().flatMap((f) => fs.readFileSync(path.join(dir, f), 'utf8').split('\n').filter(Boolean)
    .map((l) => { try { return JSON.parse(l); } catch (e) { return {}; } })).filter((e) => !name || e.event === name);
};
function boxWindow() {
  const pids = new Set(L.procs().map((p) => p.pid));
  return L.windows().filter((w) => pids.has(w.pid) && w.w > 100 && w.h > 60).sort((a, b) => a.w * a.h - b.w * b.h)[0];
}
// press the button `tabs` steps after the default one
async function answer(tag, tabs = 0) {
  await sleep(1500); shot(`${tag}-box`);
  const w = boxWindow();
  if (w && !WIN) L.sh('wmctrl', ['-i', '-a', w.id]); // Windows: the new box already has the keyboard
  await sleep(600);
  for (let i = 0; i < tabs; i++) { key('tab'); await sleep(300); }
  key('enter'); await sleep(2000);
}
async function answerSaved(known, nn, tag) {
  const end = Date.now() + 8000;
  while (Date.now() < end && events('box').length === known) await sleep(500);
  const now = events('box').slice(known).map((e) => `${e.title}: ${e.message}`);
  if (now.length) await answer(`p${nn}-${tag}-saved`);
  return now;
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
    await clearNotices(); await sleep(500); await watchNotes();
    const known = new Set(L.windows().map((w) => w.id));
    const boxes = events('box').length;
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
    r.box = await answerSaved(boxes, nn, `${tag}-${button}`);
    r.seconds = Math.round((Date.now() - t) / 1000);
    r.screen = await page.eval(SCREEN).catch(() => 'page does not answer');
    const c = changed(before);
    r.files = c.length;
    r.shown = await readNotes();
    r.changed = c.slice(0, 20).map(inspect);
    r.log = newLog(from);
    shot(`p${nn}-${tag}-${button}`);
    if (dialog && L.windows().some((w) => w.id === dialog.id)) { r.windowStayed = true; key('esc'); await sleep(1500); }
    fs.mkdirSync(stash, { recursive: true });
    r.stashed = [];
    for (const p of c.filter((x) => x.startsWith(DOWN) || path.dirname(x) === HOME)) { try { const to = path.join(stash, `${nn}-${path.basename(p)}`); fs.copyFileSync(p, to); fs.unlinkSync(p); r.stashed.push(to); } catch (e) { log('not moved', path.basename(p), e.code || e.message); } }
  } catch (e) { r.result = `driver: ${e.message}`; shot(`p${nn}-${tag}-${button}`); }
  record(r);
  return r;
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
  await page.set('experiment_label', label);
  await page.set('project_dir', PROJECTS.replace(/\\/g, '/'));
  await page.testid('btn-confirm-setup');
  await sleep(2500);
  if (await page.eval("!!document.querySelector('[data-testid=\"btn-reuse-project\"]')")) { log('Use Existing Project'); await page.testid('btn-reuse-project'); }
  await page.waitFor(`document.querySelector('[data-testid="${short}-tab-${omic === 'proteomics' ? 'setup' : 'import'}"]')`, 120000, 'the omic page');
  await settle(120000);
  shot('s01-setup');
}
// DATA: files a scenario made itself (or copied to another folder), by the name the lane gives them; else the committed ones.
let DATA = {};
const seed = (f) => (DATA[f] || path.join(E2E, lane.fixture_dir, f)).replace(/\\/g, '/');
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
    if (await page.has(qcId('s4_finalize-finalize_without_filter'))) { log('no filter applied: Finish anyway'); await page.clickId(qcId('s4_finalize-finalize_without_filter')); await settle(); }
  }
  shot('s04-qc');
}
const nid = (x) => id('norm', x);
// The Normalization tab goes on making figures in the background (a press then is refused): wait for a silent R log.
async function quietLog(ms = 75000, max = 600000) {
  const end = Date.now() + max; let n = rlogLines().length; let t = Date.now();
  while (Date.now() < end) { await sleep(5000); const m = rlogLines().length; if (m !== n) { n = m; t = Date.now(); } else if (Date.now() - t >= ms) return true; }
  log('LOG NEVER QUIET');
  return false;
}
let NORM = null;
async function normalise() {
  await goTab('norm');
  await sleep(lane.use_limpa ? 25000 : 5000);
  await settle(600000, 4000);
  if (omic === 'proteomics' && !lane.use_limpa) await page.set(nid('ruv_mode'), 'skip');
  if (omic === 'metabolomics' || omic === 'lipidomics') { await page.set(nid('apply_itsd'), false); await page.set(nid('norm_method'), 'none'); await page.set(nid('ruv_mode'), 'skip'); }
  if (NORM) { await page.set(nid('norm_method'), NORM); log('NORMALISATION METHOD chosen', NORM); }
  await page.testid(`${short}-norm-run`);
  await sleep(lane.use_limpa ? 30000 : 8000);
  await settle(600000, 4000);
  await quietLog();
  if (omic === 'transcriptomics') { shot('s05-norm'); return; }
  await page.set(nid('norm_qc_tabs'), 'Correlation Filtering');
  if (lane.use_limpa) {
    await page.set(nid('min_pearson_correlation_threshold'), 0.5);
    await page.clickId(nid('apply_correlation_filter')); await sleep(20000); await settle();
    await page.clickId(nid('apply_ruv_covariates')); await sleep(30000); await settle();
  } else await page.clickId(nid('skip_correlation_filter'));
  await settle(600000, 4000);
  await quietLog();
  shot('s05-norm');
}
async function normButtons(phase) {
  await step(`tab-norm-${phase}`, async () => { await goTab('norm', phase); });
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
const cacheFor = () => { if (omic === 'proteomics') F.uniprotCache(PROJECTS, label); };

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
const pipeline = async () => { await step('import', importData); await step('design', design); await step('qc', qc); await step('normalise', normalise); };
const RSCRIPT = WIN ? path.join(L.APPDIR, 'resources', 'runtime', 'R', 'bin', 'Rscript.exe') : path.join(L.APPDIR, 'app', 'resources', 'runtime', 'bin', 'Rscript');
const DOCX_TEXT = "import sys,zipfile,re;z=zipfile.ZipFile(sys.argv[1]);t=re.sub(r'</w:p>','\\n',z.read('word/document.xml').decode('utf8','replace'));open(sys.argv[2],'w',encoding='utf8').write(re.sub(r'<[^>]+>','',t))";
// what is on disk after a copy or a report: the publication folder, the session files, the report's own text
function onDisk(tag) {
  const all = L.tree(PROJECTS, 6000);
  log('ON DISK', tag, { publication: all.filter((f) => f.includes('results_summary/')), session: all.filter((f) => /msdia|filtered_session|analysis_record|study_parameters/.test(f)).slice(0, 80) });
  const docx = [...files(PROJECTS).keys()].filter((p) => /\.docx$/i.test(p));
  docx.forEach((p, i) => {
    const out = path.join(L.OUT, `report-${tag}-${i + 1}.txt`);
    L.sh(WIN ? 'python' : 'python3', ['-I', '-c', DOCX_TEXT, p, out], { quiet: true });
    log('REPORT', tag, rel(p), { bytes: fs.statSync(p).size, modified: fs.statSync(p).mtime.toISOString(), textChars: fs.existsSync(out) ? fs.readFileSync(out, 'utf8').length : null });
  });
  if (!docx.length) log('REPORT', tag, 'no .docx in the project folder');
}
const toSummary = async (tag) => {
  await step(`tab-summary-${tag}`, async () => { await goTab('summary', tag); });
  await step(`summary-fields-${tag}`, async () => {
    if (await page.has(id('summary', 'experiment_label'))) { await page.set(id('summary', 'experiment_label'), label); await page.set(id('summary', 'description'), 'synthetic evidence run'); }
  });
};
const sp = (tag, b, max) => press(tag, b, T(`${short}-${BUTTONS[b]}`), max);
async function copyReport(tag) {
  await toSummary(tag);
  await sp(tag, 'copy', 600000);
  onDisk(`${tag}-after-copy`);
  await sp(tag, 'generate', 900000);
  await download(tag, 'download-report', T(`${short}-${BUTTONS.download}`));
  onDisk(`${tag}-after-report`);
}
async function s4(tag) {
  await step(`tab-norm-${tag}`, async () => { await goTab('norm', tag); if (await page.has(nid('norm_qc_tabs'))) await page.set(nid('norm_qc_tabs'), 'Correlation Filtering'); });
  const r = await download(tag, 's4-rds', I(nid('export_s4_compatibility')));
  for (const p of r.stashed || []) {
    const out = L.sh(RSCRIPT, ['--vanilla', '-e', 'suppressMessages(loadNamespace("MultiScholaR"));x<-readRDS(commandArgs(TRUE)[1]);cat("class",class(x)[1],"isS4",isS4(x),"\\n");for(s in methods::slotNames(x)){v<-methods::slot(x,s);if(is.data.frame(v)||is.matrix(v))cat("slot",s,dim(v),"\\n")}', p], { timeout: 180000 });
    log('RDS READ', tag, path.basename(p), { bytes: fs.statSync(p).size, read: out });
  }
  return r;
}
// Which of the session file's own project files differ from the project's (the restore refuses a different one).
const crypto = require('crypto');
const AREAS = { source: ['scripts', 'proteomics'], protein_qc: ['results', 'proteomics', 'protein_qc'], peptide_qc: ['results', 'proteomics', 'peptide_qc'],
  da: ['results', 'proteomics', 'da_proteins'], publication_graphs: ['results', 'proteomics', 'publication_graphs'] };
const md5 = (p) => crypto.createHash('md5').update(fs.readFileSync(p)).digest('hex');
let diagCount = 0;
function diagSession(tag) {
  try {
    const archives = [...files(path.join(BASE, 'scripts')).keys()].filter((p) => /\.msdia\.tar$/.test(p)).sort();
    if (!archives.length) return log('SESSION DIFF', tag, 'no session file in the project');
    const dir = path.join(L.WORK, `diag-${++diagCount}`); fs.mkdirSync(dir, { recursive: true });
    const tar = WIN ? path.join(process.env.SystemRoot, 'System32', 'tar.exe') : 'tar';
    L.sh(tar, ['-xf', archives[archives.length - 1], '-C', dir], { timeout: 180000 });
    const manifest = JSON.parse(fs.readFileSync(path.join(dir, 'manifest.json'), 'utf8'));
    const n = { absent: 0, same: 0, different: 0, skipped: 0 }; const differing = [];
    for (const d of Object.values(manifest.dependencies || {})) {
      const [area, ...restPath] = d.destination.split('/');
      if (!AREAS[area] || !d.member) { n.skipped++; continue; }
      const target = path.join(BASE, ...AREAS[area], ...restPath);
      if (!fs.existsSync(target)) n.absent++;
      else if (md5(target) === md5(path.join(dir, d.member))) n.same++;
      else { n.different++; differing.push({ file: d.destination, inSession: fs.statSync(path.join(dir, d.member)).size, inProject: fs.statSync(target).size, written: fs.statSync(target).mtime.toISOString().slice(11, 23) }); }
    }
    log('SESSION DIFF', tag, path.basename(archives[archives.length - 1]), n, differing.slice(0, 30));
    fs.rmSync(dir, { recursive: true, force: true });
  } catch (e) { log('SESSION DIFF', tag, `driver: ${e.message.slice(0, 300)}`); }
}
// Windows: files held as an office program holds them; `pick` chooses them. The hold is proved by trying to write.
async function held(name, pick, fn) {
  const list = [...files(PROJECTS).keys()].filter((p) => pick(rel(p)));
  const listFile = path.join(L.WORK, 'lock.txt'); const ready = path.join(L.WORK, 'lock.ready');
  fs.rmSync(ready, { force: true });
  fs.writeFileSync(listFile, list.join('\n'));
  log('HOLDING', name, String(list.length), list.map(rel).slice(0, 80));
  if (!list.length) return log('HOLD NOT RUN', name, 'no file matched');
  const child = spawn('pwsh', ['-NoProfile', '-File', path.join(L.HERE, 'lock.ps1'), listFile, ready], { stdio: 'ignore' });
  const end = Date.now() + 30000;
  while (!fs.existsSync(ready) && Date.now() < end) await sleep(500);
  const writable = list.filter((p) => { try { fs.closeSync(fs.openSync(p, 'r+')); return true; } catch (e) { return false; } });
  log('HELD', name, fs.existsSync(ready) ? fs.readFileSync(ready, 'utf8').trim() : 'the holder did not start', { stillWritable: writable.length });
  const before = new Map(list.map((p) => [p, fs.statSync(p).mtimeMs]));
  try { await fn(); } finally {
    log('HELD FILES REWRITTEN', name, list.filter((p) => !fs.existsSync(p) || fs.statSync(p).mtimeMs !== before.get(p)).map(rel).slice(0, 40));
    child.kill(); fs.rmSync(ready, { force: true }); await sleep(2000);
  }
}
const tables = (tag, dir) => log('TABLES', tag, L.sh(RSCRIPT, ['--vanilla', path.join(L.HERE, 'da', 'tables.R'), dir], { timeout: 180000 }).split(/\r?\n/));
const daDir = () => path.join(BASE, 'results', omic, omic === 'proteomics' ? 'da_proteins' : '');
async function stateFlags(tag) {
  await toSummary(tag);
  const before = files(PROJECTS);
  await sp(tag, 'state', 300000);
  const made = [...files(PROJECTS)].filter(([p, v]) => before.get(p) !== v && /\.rds$/i.test(p)).map(([p]) => p);
  log('STATE FILES', tag, made.map(rel));
  for (const f of made) log('STATE FLAGS', tag, L.sh(RSCRIPT, ['--vanilla', path.join(L.HERE, 'da', 'state.R'), f], { timeout: 120000 }).split(/\r?\n/));
}
const screenNow = () => page.eval(SCREEN).catch(() => 'page does not answer');
const inputs = () => page.eval(`(()=>{const o={};document.querySelectorAll('[id^="${W}${STEP.da}-"]').forEach(e=>{if(/^(INPUT|SELECT|TEXTAREA)$/.test(e.tagName)&&e.type!=='file')o[e.id.split('-').pop()]=e.type==='checkbox'?e.checked:String(e.value).slice(0,200);});return o;})()`).catch((e) => e.message);
async function runDa(tag, load) {
  const from = rlogLines().length;
  await step(`analyse-${tag}`, () => analyse(load));
  const applied = () => rlogLines().slice(from).some((l) => /DA publication applied|DA publication finished|[Dd]ifferential.*complet/.test(l));
  for (let i = 0; i < 24 && omic === 'proteomics' && !applied(); i++) await sleep(5000);
  log('DA RAN', tag, { applied_line: applied() });
  if (omic === 'proteomics' && !applied()) { log('DA NO RESULT, pressing again', tag); shot(`no-da-${tag}`); await step(`analyse-again-${tag}`, () => analyse(false)); await sleep(60000); log('DA RAN after second press', tag, { applied_line: applied() }); }
}
// The lines of every study_parameters.txt that say how the data were normalised and tested.
function spLines(tag) {
  for (const p of files(PROJECTS).keys()) if (/study_parameters\.txt$/.test(p) && !/backup/.test(p)) log('SP', tag, rel(p), { bytes: fs.statSync(p).size, lines: fs.readFileSync(p, 'utf8').split(/\r?\n/).filter((l) => /normali[sz]|q.?value|significan|threshold|quantile|cyclic|formula|Final proteins|Filtering Summary/i.test(l)).map((l) => l.slice(0, 160)).slice(0, 40) });
}

// ================================================================== the scenarios
// checks.tsv: one line per check. `ok` is yes, no, or '-' for an observation without a verdict.
function check(name, ok, detail = '') {
  const d = (typeof detail === 'string' ? detail : JSON.stringify(detail)).replace(/\s+/g, ' ').slice(0, 1500);
  const v = ok === null ? '-' : ok ? 'yes' : 'NO';
  fs.appendFileSync(path.join(L.OUT, 'checks.tsv'), `${name}\t${v}\t${d}\n`);
  log('CHECK', v, name, d);
  return ok;
}
const SHARED = path.join(process.env.RUNNER_TEMP || L.WORK, 'inst-shared');
fs.mkdirSync(SHARED, { recursive: true });
const isProt = () => omic === 'proteomics';
const project = (name, lab = LABEL) => { PROJECTS = path.join(L.WORK, 'projects', name); label = lab; BASE = path.join(PROJECTS, lab); };
const stepDone = (name) => page.eval(`(()=>{const a=document.querySelector('[id="${TABSET}"] a[data-value="${TAB[name]}"]');return !!a&&!a.classList.contains('disabled')&&!a.closest('li').classList.contains('disabled')})()`);
const bad = (r) => [...(r.shown || []), ...((r.screen || {}).errors || []), ...((r.screen || {}).status || [])].filter((t) => /error|fail|could not|cannot|refused|\bnot (saved|copied|written)/i.test(t) && !/0 (failed|error)/i.test(t));
const okPress = (name, r, files = 1) => check(name, !r.result && r.files >= files && !bad(r).length, { files: r.files, result: r.result, said: bad(r).length ? bad(r) : r.shown, box: r.box, log: bad(r).length ? r.log : undefined });

// Every line R logged as an error, once per kind, at the end of a scenario.
function rErrors(tag) {
  const seen = new Map();
  for (const l of rlogLines()) if (/\bERROR\b|\bFATAL\b|^Error|Warning: Error|cannot open/.test(l)) { const k = l.replace(/^.*?(ERROR|FATAL)/, '$1').replace(/[0-9a-f-]{12,}|\d+/g, '#').slice(0, 200); if (!seen.has(k)) seen.set(k, l.slice(0, 500)); }
  check(`${tag}: errors in the R log`, seen.size === 0, [...seen.values()].slice(0, 12));
  const ev = events().filter((e) => /r-exited-unexpectedly|render-process-gone|window-unresponsive|uncaught/.test(e.event || ''));
  check(`${tag}: engine and page alive`, ev.length === 0, ev.slice(0, 5));
}
// Closes the window as a user does; answers the question with "close". Returns what the box said.
async function closeApp(tag, how = 'button') {
  const before = events('close-question').length;
  if (how === 'keys') { L.focusApp(); await sleep(400); key(WIN ? 'f4' : 'ctrlq'); } else L.closeWindow();
  const end = Date.now() + 30000;
  while (Date.now() < end && L.procs().length && events('close-question').length === before) await sleep(500);
  const asked = events('close-question').slice(before).map((e) => e.message);
  if (asked.length) await answer(`${tag}-close`, 1);
  const end2 = Date.now() + 40000;
  while (Date.now() < end2 && L.procs().length) await sleep(500);
  const left = L.shortProcs();
  if (left.length) { shot(`${tag}-left-open`); L.killAll(); await sleep(1500); }
  L.saveAppLogs(tag);
  return { asked, left };
}
async function startAgain(tag) {
  await start();
  await step(`reopen-${tag}`, setup);
}
// The saved session, opened on the DA tab; questions about it are answered with the button that goes on.
async function loadSession(tag) {
  await step(`tab-da-${tag}`, async () => { await goTab('da', tag); });
  const r = await press(tag, 'load-session', T(`${short}-da-load-session`), 300000);
  const asked = (r.screen && r.screen.modal) || [];
  if (asked.length) {
    log('LOAD ASKS', asked);
    await page.eval("(()=>{const b=Array.from(document.querySelectorAll('.modal.in button, .modal.show button')).filter(x=>x.offsetParent&&!/cancel|close|keep/i.test(x.innerText));if(b.length)b[b.length-1].click()})()");
    await sleep(3000); await settle(300000, 4000);
    log('AFTER THE ANSWER', await screenNow());
  }
  return { r, asked };
}
// The digests of the differential analysis' own tables (content, not file times).
function daTables(tag) {
  const roots = [daDir(), path.join(BASE, 'results', omic)].filter((d) => fs.existsSync(d));
  const out = L.sh(RSCRIPT, ['--vanilla', path.join(L.HERE, 'da', 'tables.R'), roots[0] || BASE], { timeout: 180000, quiet: true }).split(/\r?\n/).filter((l) => /^TABLE/.test(l) && !/set_aside|replaced_by/.test(l));
  fs.writeFileSync(path.join(L.OUT, `tables-${tag}.txt`), out.join('\n'));
  return out;
}
const sameTables = (a, b) => { const only = (x, y) => x.filter((l) => !y.includes(l)); return { same: a.length > 0 && !only(a, b).length && !only(b, a).length, n: a.length, only_first: only(a, b).slice(0, 8), only_second: only(b, a).slice(0, 8) }; };
const innerTab = (re) => page.eval(`(()=>{const a=Array.from(document.querySelectorAll('[id^="${W}"] a[data-toggle="tab"], [id^="${W}"] a[data-bs-toggle="tab"]')).filter(x=>x.offsetParent&&${re}.test(x.innerText))[0];if(!a)return null;a.click();return a.innerText.trim()})()`);

async function upTo(last, { exportToo = false } = {}) {
  cacheFor();
  await start();
  await step('setup', setup);
  for (const [n, f] of [['import', importData], ['design', design], ['qc', qc], ['norm', normalise], ['da', null]]) {
    if (n === 'da') { if (!isProt() || exportToo) await exportSession(n); await runDa('first', false); } else await step(n, f);
    if (n === last) break;
  }
}
async function exportSession(tag) {
  await step(`tab-norm-${tag}`, async () => { await goTab('norm', tag); if (await page.has(nid('norm_qc_tabs'))) await page.set(nid('norm_qc_tabs'), 'Correlation Filtering'); });
  return press(tag, 'norm-export', T(`${short}-norm-export-session`));
}
// Glimma's "Save All" in the interactive volcano: real mouse in the frame, the system's Save window, the file.
async function saveAll() {
  await goTab('da');
  log('volcano tab', String(await innerTab('/volcano/i')));
  await sleep(8000); await settle(300000);
  if (['metabolomics', 'lipidomics'].includes(omic)) { await page.set(id('da', 'volcano_assay'), lane.assays.filter(Boolean)[0]); await sleep(8000); await settle(300000); }
  const doc = "Array.from(document.querySelectorAll('[id$=\"volcano_glimma\"]')).map(e=>e.querySelector('iframe')).find(f=>f&&f.offsetParent)";
  try { await page.waitFor(`(()=>{const f=${doc};return f&&f.contentDocument&&Array.from(f.contentDocument.querySelectorAll('a')).some(a=>a.innerText==='Save All')})()`, 120000, 'Save All'); } catch (e) {
    shot('no-save-all');
    return check('volcano: Save All', false, await page.eval("Array.from(document.querySelectorAll('[id$=\"volcano_glimma\"]')).map(e=>({shown:!!e.offsetParent,text:e.innerText.slice(0,300)}))"));
  }
  const centre = (pick) => page.eval(`(()=>{const f=${doc};const e=${pick};const o=f.getBoundingClientRect();const r=e.getBoundingClientRect();return {x:o.left+r.left+r.width/2,y:o.top+r.top+r.height/2}})()`);
  const mouse = (type, at) => page.send('Input.dispatchMouseEvent', { type, x: at.x, y: at.y, button: type === 'mouseMoved' ? 'none' : 'left', clickCount: 1 });
  await page.eval(`(()=>{const f=${doc};f.scrollIntoView({block:'start'});f.contentDocument.querySelector('.saveSubset').scrollIntoView({block:'center'});})()`);
  await sleep(1500);
  const button = await centre("f.contentDocument.querySelector('.saveSubset')");
  await mouse('mouseMoved', button); await sleep(300); await mouse('mousePressed', button); await mouse('mouseReleased', button); await sleep(1500);
  const link = await centre("Array.from(f.contentDocument.querySelectorAll('a')).find(a=>a.innerText==='Save All')");
  await mouse('mouseMoved', link); await sleep(800);
  const known = new Set(L.windows().map((w) => w.id)); const before = snapshot(); const boxes = events('box').length;
  mouse('mousePressed', link).catch(() => {}); mouse('mouseReleased', link).catch(() => {});
  let dialog = null; const end = Date.now() + 40000;
  while (Date.now() < end && !dialog) { await sleep(1500); dialog = L.windows().find((w) => !known.has(w.id) && w.w > 300 && w.h > 200); }
  shot('save-all-window');
  if (dialog) { await sleep(1500); if (WIN) key('enter'); else { const d = L.windows().find((w) => w.id === dialog.id) || dialog; L.xdo('mousemove', String(d.x + d.w - 42), String(d.y + d.h - 44)); L.xdo('click', '1'); } }
  await sleep(6000);
  const said = await answerSaved(boxes, 'sa', 'save-all');
  const saved = changed(before).filter((p) => /\.csv$/i.test(p));
  check('volcano: Save All', saved.length === 1, { window: dialog && dialog.title, box: said, files: saved.map((p) => [path.basename(p), fs.readFileSync(p, 'utf8').split(/\r?\n/).filter(Boolean).length - 1]) });
  for (const p of saved) { try { fs.renameSync(p, path.join(L.WORK, path.basename(p))); } catch (e) { /* */ } }
}

const S = {};

// j: one full journey, import to report; then closed, reopened, the exported session loaded, analysed again and reported.
S.j = async () => {
  await upTo('norm');
  for (const t of ['qc', 'norm']) check(`tab ${t} open`, await stepDone(t));
  okPress('export session', await exportSession('route'));
  await runDa('first', false);
  await page.notes('after DA');
  const first = daTables('first');
  check('DA tables written', first.length > 0, { n: first.length });
  fs.writeFileSync(path.join(SHARED, `tables-${KEY}.json`), JSON.stringify(first));
  await step('tab-da', async () => { await goTab('da'); });
  okPress('download all results', await download('route', 'download-all', '[id$="-download_da_results"]'));
  await step('save-all', saveAll);
  await step('heatmap', async () => { log('heatmap tab', String(await innerTab('/heatmap/i'))); await sleep(4000); await settle(180000); });
  okPress('save heatmap', await press('route', 'save-heatmap', '[id$="-save_heatmap"]'));
  if (isProt()) { const r = await s4('route'); check('S4 file', (r.stashed || []).length === 1, { result: r.result, shown: r.shown, box: r.box }); }
  await toSummary('route');
  okPress('save workflow arguments', await sp('route', 'save', 300000));
  okPress('copy to publication directory', await sp('route', 'copy', 600000));
  okPress('generate report', await sp('route', 'generate', 900000));
  const d = await download('route', 'download-report', T(`${short}-${BUTTONS.download}`));
  check('download report', (d.changed || []).some((x) => x.zip && x.zip.docx && !x.zip.errors.length), (d.changed || []).map((x) => [x.file, x.bytes, x.zip]));
  okPress('export session state', await sp('route', 'state', 300000));
  onDisk('route');
  for (const [p] of files(daDir())) if (/\.(tsv|csv|tab)$/.test(p) && fs.statSync(p).size < 4e6) { try { fs.copyFileSync(p, path.join(L.OUT, `da-${path.basename(p)}`)); } catch (e) { /* */ } }
  const github = await page.eval("Array.from(document.querySelectorAll('p, label')).filter(e=>e.offsetParent&&/GitHub/i.test(e.innerText)).map(e=>e.innerText.trim())");
  check('GitHub push says it is not offered here', github.some((t) => /not available in the installed/i.test(t)), github);
  rErrors('journey');
  const c = await closeApp('first');
  check('close after everything is exported', c.left.length === 0, c);
  await startAgain('reopened');
  const l = await loadSession('reopened');
  check('exported session loads', !l.r.result && !bad(l.r).length, { asked: l.asked, said: l.r.shown, log: l.r.log });
  await runDa('reopened', false);
  const again = daTables('reopened');
  const cmp = sameTables(first, again);
  check('DA tables equal after close, reopen and load', cmp.same, cmp);
  await toSummary('reopened');
  okPress('copy after reopening', await sp('reopened', 'copy', 600000));
  okPress('report after reopening', await sp('reopened', 'generate', 900000));
  onDisk('reopened');
  rErrors('reopened');
  const c2 = await closeApp('second');
  check('second close', c2.left.length === 0, c2);
};

// n: folder and file names. The lane's files are copied into a folder of that name; the project lies in another one.
const NAMES = { odd: "Étude [1] (b) & c' = αβ", space: 'My data', accent: 'Données é', greek: 'μ-αβγ', bracket: 'Study [1]', paren: 'Study (b)', amp: 'A & B', quote: "it's", eq: 'batch=2',
  long: `${'a long folder name of an ordinary user '.repeat(2).trim()}/${'and a second one below it for the study '.repeat(1).trim()}` };
function laneInto(dir) {
  fs.mkdirSync(dir, { recursive: true });
  const src = path.join(E2E, lane.fixture_dir);
  for (const f of [lane.seed_file, lane.fasta_file, lane.assay2_file].filter(Boolean)) { DATA[f] = path.join(dir, f); fs.copyFileSync(path.join(src, f), DATA[f]); }
}
const TO_XLSX = 'a<-commandArgs(TRUE);x<-utils::read.delim(a[1],check.names=FALSE,quote="");openxlsx::write.xlsx(x,a[2]);cat(nrow(x),"rows")';
S.n = async () => {
  const [name, excel] = VARIANT.split('.');
  const folder = NAMES[name];
  laneInto(path.join(L.WORK, 'input', folder));
  if (excel) for (const f of [lane.seed_file, lane.assay2_file].filter(Boolean)) {
    const x = path.join(path.dirname(DATA[f]), `${path.basename(f, path.extname(f))} αβ [1].xlsx`);
    const tmp = path.join(L.WORK, 'plain.xlsx');
    log('Excel file', L.sh(RSCRIPT, ['--vanilla', '-e', TO_XLSX, path.join(E2E, lane.fixture_dir, f), tmp]));
    fs.renameSync(tmp, x); DATA[f] = x;
  }
  project(path.join('p', folder), name === 'long' ? 'study with a long name' : "Lab é [2] (x)".slice(0, name === 'odd' ? 20 : 0) || LABEL);
  log('project folder', BASE, String(BASE.length));
  await upTo('da', { exportToo: true });
  await page.notes('after DA');
  check(`folder "${folder}": DA tables`, daTables('names').length > 0, await screenNow());
  const refer = path.join(SHARED, `tables-${KEY}.json`);
  if (fs.existsSync(refer)) { const cmp = sameTables(JSON.parse(fs.readFileSync(refer, 'utf8')), daTables('names')); check(`folder "${folder}": same tables as in a plain folder`, cmp.same, cmp); }
  await step('heatmap', async () => { await goTab('da'); await innerTab('/heatmap/i'); await sleep(4000); await settle(180000); });
  okPress(`folder "${folder}": save heatmap`, await press('names', 'save-heatmap', '[id$="-save_heatmap"]'));
  await toSummary('names');
  for (const [b, ms] of [['save', 300000], ['copy', 600000], ['generate', 900000], ['state', 300000]]) okPress(`folder "${folder}": ${b}`, await sp('names', b, ms));
  onDisk('names');
  rErrors(`folder "${folder}"`);
  await closeApp('first');
  await startAgain('reopened');
  const l = await loadSession('reopened');
  check(`folder "${folder}": exported session loads`, !l.r.result && !bad(l.r).length, { asked: l.asked, said: l.r.shown, log: l.r.log });
  rErrors(`folder "${folder}" reopened`);
  await closeApp('second');
};

L.scenario(ROUTE, async () => {
  log('scenario', ROUTE, 'commit', process.env.MSR_PACKAGE_COMMIT || '');
  if (!S[KIND]) throw new Error(`unknown scenario ${KIND}`);
  project(KEY);
  await S[KIND]();
  if (L.procs().length) await closeApp('end');
  fs.writeFileSync(path.join(L.OUT, 'DONE.txt'), `${seq}\n`);
}, 88);
