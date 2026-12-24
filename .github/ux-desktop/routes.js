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
  'path-space': 'prot_dia', 'path-accent': 'prot_dia',
  'dia-re': 'prot_dia', 'limpa-re': 'prot_dia_limpa', 'lfq-re': 'prot_lfq', 'tmt-re': 'prot_tmt', 'metab-re': 'metab_lc', 'lipid-re': 'lipid_canonical',
  'lipid-save': 'lipid_canonical', 'metab-save': 'metab_lc', 'lfq-save': 'prot_lfq',
  's4-r1': 'prot_dia_limpa', 's4-r2': 'prot_dia_limpa', 's4-r3': 'prot_dia_limpa', 's4-r4': 'prot_dia_limpa' };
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
use(LANE_ID[ROUTE] || (/^[vrwqh]-/.test(ROUTE) ? LANE_ID[ROUTE.slice(2)] : 0) || (/^da-.*-dia-/.test(ROUTE) ? 'prot_dia' : 'prot_dia_limpa'));
const id = (step, input) => `${W}${STEP[step]}-${input}`;
const T = (x) => `[data-testid="${x}"]`;
const I = (x) => `[id="${x}"]`;

const HOME = os.homedir();
const DOWN = path.join(HOME, 'Downloads');
// path-space and path-accent split dia-path's two characters: a space only, a non-ASCII letter only.
const FOLDER = { 'dia-path': 'Analyse données é', 'path-space': 'Analyse data', 'path-accent': 'Analyse-données' };
let PROJECTS = path.join(L.WORK, 'projects', FOLDER[ROUTE] || ROUTE);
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
  await page.set('experiment_label', LABEL);
  await page.set('project_dir', PROJECTS.replace(/\\/g, '/'));
  await page.testid('btn-confirm-setup');
  await sleep(2500);
  if (await page.eval("!!document.querySelector('[data-testid=\"btn-reuse-project\"]')")) { log('Use Existing Project'); await page.testid('btn-reuse-project'); }
  await page.waitFor(`document.querySelector('[data-testid="${short}-tab-${omic === 'proteomics' ? 'setup' : 'import'}"]')`, 120000, 'the omic page');
  await settle(120000);
  shot('s01-setup');
}
const seed = (f) => path.join(E2E, lane.fixture_dir, f).replace(/\\/g, '/');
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

// ------------------------------------------------------------------ re-test of the repaired export and summary cases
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
// Which one press after the report stops the saved session from opening again: one project for each.
async function isolateRoute(laneId) {
  use(laneId);
  for (const variant of ['s4', 'save', 'state', 'savefirst']) {
    PROJECTS = path.join(L.WORK, 'projects', `${ROUTE}-${laneId}-${variant}`); BASE = path.join(PROJECTS, LABEL);
    log('VARIANT', laneId, variant);
    try {
      L.killAll(); await sleep(2000);
      cacheFor();
      await start();
      await step('setup', setup); await pipeline();
      await step('analyse', () => analyse(false));
      await toSummary(variant);
      if (variant === 'savefirst') await sp(variant, 'save', 300000);
      await sp(variant, 'copy', 600000);
      await sp(variant, 'generate', 900000);
      diagSession(`${variant}-after-report`);
      if (variant === 's4') await s4(variant);
      if (variant === 'save') { await toSummary(variant); await sp(variant, 'save', 300000); }
      if (variant === 'state') await sp(variant, 'state', 300000);
      diagSession(`${variant}-before-restart`);
      await L.stop(); L.saveAppLogs(`${laneId}-${variant}-before-restart`);
      await start();
      await step('reopen', setup);
      await step('tab-da-reopened', async () => { await goTab('da', variant); });
      await press(`${variant}-reopened`, 'load-session', T(`${short}-da-load-session`));
    } catch (e) { log('VARIANT FAILED', variant, e.message.slice(0, 400)); shot(`variant-${laneId}-${variant}-failed`); }
    try { await L.stop(); } catch (e) { L.killAll(); }
    L.saveAppLogs(`${laneId}-${variant}`);
  }
}
// Attempt 2: a saved session opened again with nothing else pressed after the report; the file made by the copy, then
// the file made by 'Export Filtered Data Session'.
async function loadRoute() {
  for (const variant of ['copyfile', 'button']) {
    PROJECTS = path.join(L.WORK, 'projects', `${ROUTE}-${variant}`); BASE = path.join(PROJECTS, LABEL);
    log('VARIANT', variant);
    try {
      L.killAll(); await sleep(2000);
      cacheFor();
      await start();
      await step('setup', setup); await pipeline();
      if (variant === 'button') await normButtons(variant);
      await step('analyse', () => analyse(false));
      await copyReport(variant);
      diagSession(`${variant}-before-restart`);
      await L.stop(); L.saveAppLogs(`${variant}-before-restart`);
      await start();
      await step('reopen', setup);
      await step('tab-da-reopened', async () => { await goTab('da', variant); });
      diagSession(`${variant}-after-reopen-before-load`);
      await press(`${variant}-reopened`, 'load-session', T(`${short}-da-load-session`));
      await step('analyse-reopened', () => analyse(false));
      await copyReport(`${variant}-loaded`);
    } catch (e) { log('VARIANT FAILED', variant, e.message.slice(0, 400)); shot(`variant-${variant}-failed`); }
    try { await L.stop(); } catch (e) { L.killAll(); }
    L.saveAppLogs(variant);
  }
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
async function lockCases() {
  await toSummary('lock');
  // one publication table open while copying
  await held('one-da-table', (f) => /results_summary\/.*(de|da)_.*long_annot\.xlsx$/i.test(f), async () => { await sp('held-one-table', 'copy', 600000); });
  await sp('released-1', 'copy', 600000);
  // the settings file open while saving
  await held('study-parameters', (f) => /(^|\/)study_parameters\.txt$/i.test(f) && !/results_summary\//.test(f), async () => { await sp('held-settings', 'save', 300000); });
  await sp('released-2', 'save', 300000);
  // as before the repair: everything under the results summary, the settings and the report
  await held('all-outputs', (f) => /publication|results_summary|study_param|\.docx$/i.test(f), async () => { await sp('held-all', 'save', 300000); await sp('held-all', 'copy', 600000); });
  await sp('released-3', 'copy', 600000);
  onDisk('after-holds');
}
async function reRoute() {
  cacheFor();
  await start();
  await step('setup', setup); await pipeline();
  const prot = omic === 'proteomics';
  // lipidomics and metabolomics (the control): their analysis reads the Normalization tab's export, as before
  if (!prot) await normButtons('control');
  if (prot) log('SESSION FILES before any copy', L.tree(PROJECTS, 6000).filter((f) => /msdia|filtered_session/.test(f)));
  await step('analyse', () => analyse(!prot));
  await copyReport(prot ? 'no-export' : 'control');
  if (prot) await s4('after-copy');
  await toSummary('rest');
  await sp('rest', 'save', 300000);
  await sp('rest', 'state', 300000);
  if (!prot) return;
  if (WIN) await lockCases();
  log('restart');
  await L.stop();
  L.saveAppLogs('before-restart');
  await start();
  await step('reopen', setup);
  log('SESSION FILES after restart', L.tree(PROJECTS, 6000).filter((f) => /msdia|filtered_session/.test(f)));
  await toSummary('reopened-not-loaded');
  await sp('reopened-not-loaded', 'copy', 600000);
  await sp('reopened-not-loaded', 'generate', 900000);
  await step('tab-da-reopened', async () => { await goTab('da', 'reopened'); });
  diagSession('before-load');
  await press('reopened', 'load-session', T(`${short}-da-load-session`));
  await step('analyse-reopened', () => analyse(false));
  await copyReport('reopened-loaded');
  await sp('reopened-loaded', 'save', 300000);
}
// Copy and Report without 'Save Workflow Arguments', then the same after it, in one project.
async function saveOrderRoute() {
  cacheFor();
  await start();
  await step('setup', setup); await pipeline();
  const prot = omic === 'proteomics';
  if (!prot) await normButtons('control');
  await step('analyse', () => analyse(!prot));
  await copyReport('unsaved');
  for (const f of files(PROJECTS).keys()) if (/study_parameters\.txt$/.test(f)) log('SETTINGS FILE unsaved', rel(f), fs.readFileSync(f, 'utf8').slice(0, 500));
  await sp('saved', 'save', 300000);
  await copyReport('saved');
}
// Windows: the S4 file read back (the other runs could not move it from Downloads), and the analysis run seen to end.
async function s4Windows(lanes) {
  for (const laneId of lanes) {
    use(laneId);
    PROJECTS = path.join(L.WORK, 'projects', `${ROUTE}-${laneId}-s4w`); BASE = path.join(PROJECTS, LABEL);
    log('VARIANT', laneId, 's4w');
    try {
      L.killAll(); await sleep(2000);
      cacheFor();
      await start();
      await step('setup', setup); await pipeline();
      await step('analyse', () => analyse(false));
      await sleep(90000); await settle();
      log('DA files', laneId, L.tree(path.join(BASE, 'results', 'proteomics', 'da_proteins'), 40));
      await s4(laneId);
      await sleep(30000);
      log('R alive after S4', laneId, L.rProcs().map((p) => p.pid), L.shellEvents().filter((e) => /r-exited|render-process-gone/.test(JSON.stringify(e))).length);
    } catch (e) { log('VARIANT FAILED', laneId, e.message.slice(0, 400)); shot(`variant-${laneId}-s4w-failed`); }
    try { await L.stop(); } catch (e) { L.killAll(); }
    L.saveAppLogs(`${laneId}-s4w`);
  }
}
// The S4 press, each in a fresh app start after the same presses as in the run where the engine ended.
async function s4Repeat() {
  const k0 = Number(ROUTE.slice(-1));
  const results = [];
  for (let k = 1; k <= 3; k++) {
    const name = `start${k}`;
    PROJECTS = path.join(L.WORK, 'projects', `${ROUTE}-${name}`); BASE = path.join(PROJECTS, LABEL);
    const r = { job: k0, start: k, pressed: false };
    try {
      L.killAll(); await sleep(2000);
      cacheFor();
      await start();
      await step('setup', setup); await pipeline();
      await step('analyse', () => analyse(false));
      await daButtons(name);
      await summary(name);
      await step(`tab-norm-${name}`, async () => { await goTab('norm', name); await page.set(nid('norm_qc_tabs'), 'Correlation Filtering'); });
      await press(name, 'norm-export', T(`${short}-norm-export-session`));
      r.rBefore = L.rProcs().map((p) => p.pid);
      const press1 = await s4(name);
      r.pressed = !!press1.control && press1.control.visible === true && !press1.result;
      r.file = (press1.stashed || []).length;
      await sleep(30000);
      r.rAfter = L.rProcs().map((p) => p.pid);
      r.connected = await page.eval('!!(window.Shiny&&Shiny.shinyapp&&Shiny.shinyapp.isConnected())', 15000).catch((e) => e.message);
    } catch (e) { r.driver = e.message.slice(0, 300); }
    r.exits = L.shellEvents().filter((e) => /r-exited|render-process-gone|r-exit/i.test(JSON.stringify(e))).map((e) => { const { facts, resources, runtime, about, ...x } = e; return x; });
    log('S4REPEAT', r);
    results.push(r);
    try { await L.stop(); } catch (e) { log('stop', e.message); L.killAll(); }
    L.saveAppLogs(name);
  }
  log('S4REPEAT SUMMARY', results);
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
  found.slice(0, 4).forEach((p, i) => { try { fs.writeFileSync(path.join(L.OUT, `worker-${i + 1}.log`), fs.readFileSync(p, 'utf8').slice(-20000)); } catch (e) { log('worker log unreadable', e.message.slice(0, 200)); } });
}

async function pathRoute() {
  await start();
  await step('setup', setup); await step('import', importData); await step('design', design); await step('qc', qc);
  workerLogs();
}

// ------------------------------------------------------------------ Run DA: how often does it give no result?
// Route da-<base|head>-<limpa|dia>-<job>: fresh application starts, one Run DA press each, the page left on the DA
// tab. A result is the application's own "DA publication applied successfully" (or "finished and is saved") line
// within 10 minutes. da-proof: one result, then a press whose worker is killed, to prove that the trace sees both.
const APPLIED = /DA publication applied successfully|DA publication finished and is saved/;
const DA_ERROR = /Error applying (DA publication|proteomics step)|Error in DA analysis/;
const WATCH_NOTES = `(()=>{window.__da=[];if(window.__daObs)return;const have=new Map();const scan=()=>{const now=new Set(document.querySelectorAll('.shiny-notification'));
  for(const n of now){const t=n.innerText.trim().replace(/\\s+/g,' ').slice(0,600);if(have.get(n)!==t){have.set(n,t);window.__da.push({at:new Date().toISOString(),shown:t});}}
  for(const [n,t] of have){if(!now.has(n)){have.delete(n);window.__da.push({at:new Date().toISOString(),gone:t.slice(0,80)});}}};
  window.__daObs=new MutationObserver(scan);window.__daObs.observe(document.body,{childList:true,subtree:true,characterData:true});})()`;
const daState = () => page.eval(`(()=>{const t=(e)=>e?e.innerText.trim().replace(/\\s+/g,' ').slice(0,600):null;const b=document.querySelector('[data-testid="prot-da-run"]');
  return {connected:!!(window.Shiny&&Shiny.shinyapp&&Shiny.shinyapp.isConnected()),busy:document.documentElement.classList.contains('shiny-busy'),
  run_button_disabled:b?!!b.disabled||b.classList.contains('disabled'):'no button',da_status:t(document.getElementById('${id('da', 'da_status')}')),
  notices:Array.from(document.querySelectorAll('.shiny-notification')).map(t),progress:Array.from(document.querySelectorAll('.shiny-progress-container, .shiny-progress-notification')).map(t),
  output_errors:Array.from(document.querySelectorAll('.shiny-output-error')).filter(e=>e.offsetParent).map(t),
  table_rows:Array.from(document.querySelectorAll('[id^="${W}${STEP.da}"] table tbody tr')).length,
  images:Array.from(document.querySelectorAll('[id^="${W}${STEP.da}"] .shiny-plot-output img, [id^="${W}${STEP.da}"] iframe')).length,
  tabs:Array.from(document.querySelectorAll('[id="${TABSET}"] a[data-value]')).map(a=>a.getAttribute('data-value')+(a.classList.contains('disabled')||a.closest('li').classList.contains('disabled')?':disabled':''))};})()`, 30000)
  .catch((e) => ({ page_does_not_answer: e.message.slice(0, 200) }));
const readFile = (p) => { try { return fs.readFileSync(p, 'utf8'); } catch (e) { return ''; } };
function evidence(tag, trace) {
  const dir = path.join(L.OUT, 'failed', tag);
  fs.mkdirSync(dir, { recursive: true });
  const roots = [...new Set((readFile(trace).match(/root=\S+/g) || []).map((x) => x.slice(5)))];
  const listing = [];
  for (const root of roots) {
    listing.push(`config root ${root}`, ...L.tree(root, 400));
    try { for (const f of fs.readdirSync(root).filter((x) => /^worker-.*\.log$/.test(x))) fs.copyFileSync(path.join(root, f), path.join(dir, f.replace(/multischolarwfx/, '').replace('.service', ''))); } catch (e) { listing.push(e.message); }
  }
  listing.push('project folder', ...L.tree(PROJECTS, 1500).filter((x) => /workflow-export|publication_pending|da_proteins|\.json /.test(x)));
  fs.writeFileSync(path.join(dir, 'listing.txt'), listing.join('\n'));
  fs.writeFileSync(path.join(dir, 'processes.json'), JSON.stringify(L.procs(), null, 1));
  if (WIN && process.env.UX_HANDLE) for (const p of L.rProcs()) fs.writeFileSync(path.join(dir, `handles-${p.pid}.txt`), L.sh(process.env.UX_HANDLE, ['-accepteula', '-nobanner', '-p', String(p.pid)], { timeout: 60000 }));
}
async function daPress(r, trace, kill) {
  const tag = `${r.route}-s${r.start}-p${r.press}`;
  const from = rlogLines().length;
  await page.eval(WATCH_NOTES);
  log('DA PRESS', tag, await daState());
  const t = Date.now();
  await page.testid('prot-da-run');
  r.outcome = 'no result, no message';
  let two = false; let killed = !kill;
  while (Date.now() - t < 600000) {
    await sleep(kill && !killed ? 500 : 5000);
    if (!killed && /operation=da_publication/.test(readFile(trace).split('DA-KILL-FROM').pop())) {
      const w = L.procs().filter((p) => /workflowWorkerMain/.test(p.cmd));
      if (w.length) { await sleep(3000); log('PROOF kill worker', w.map((p) => p.pid)); for (const p of w) L.kill(p.pid); killed = true; }
    }
    const lines = rlogLines().slice(from);
    if (lines.some((l) => APPLIED.test(l))) { r.outcome = 'result'; break; }
    const bad = lines.find((l) => DA_ERROR.test(l));
    if (bad) { r.outcome = 'no result, error shown'; r.error = bad.slice(0, 400); break; }
    if (!two && Date.now() - t >= 120000) { two = true; r.at2min = await daState(); shot(`${tag}-2min`); log('STATE 2 min', tag, r.at2min); }
  }
  r.seconds = Math.round((Date.now() - t) / 1000);
  await sleep(5000);
  r.after = await daState();
  r.notices = await page.eval('window.__da||[]').catch(() => 'page does not answer');
  r.exits = L.shellEvents().filter((e) => /r-exited|render-process-gone/.test(JSON.stringify(e))).length;
  if (r.outcome !== 'result') { shot(`${tag}-end`); evidence(tag, trace); }
  log('DA RESULT', r);
  fs.appendFileSync(path.join(L.OUT, 'da.jsonl'), `${JSON.stringify(r)}\n`);
}
async function daRate() {
  const proof = ROUTE === 'da-proof';
  const want = proof ? 1 : 4;
  const began = Date.now();
  const stopFile = path.join(L.WORK, 'watch.stop');
  const traces = path.join(L.OUT, 'trace');
  fs.mkdirSync(traces, { recursive: true });
  fs.rmSync(stopFile, { force: true });
  const watcher = spawn('pwsh', ['-NoProfile', '-File', path.join(L.HERE, 'da', 'watch.ps1'), '-AppDir', L.APPDIR, '-Out', path.join(L.OUT, 'watch'),
    '-ProcDump', process.env.UX_PROCDUMP, '-Stop', stopFile, '-Dumps', process.env.UX_DUMPS], { stdio: 'ignore' });
  await sleep(8000);
  let pressed = 0;
  for (let k = 1; pressed < want && k <= want + 2 && Date.now() - began < 75 * 60000; k++) {
    PROJECTS = path.join(L.WORK, 'projects', `${ROUTE}-s${k}`); BASE = path.join(PROJECTS, LABEL);
    const trace = path.join(traces, `s${k}.log`);
    try {
      L.killAll(); await sleep(2000);
      process.env.UX_TRACE_FILE = trace;
      process.env.UX_TRACE_R = path.join(L.HERE, 'da', 'trace.R');
      cacheFor();
      await start();
      if (!/trace ready/.test(readFile(trace))) throw new Error('the trace is not running in this start');
      await step('setup', setup); await pipeline();
      await goTab('da');
      const before = rlogLines().join('\n');
      log('start', k, 'ready to press', { correlation_or_ruv_step_seen: /ruv|correlation/i.test(before) });
      pressed++;
      const r = { route: ROUTE, start: k, press: 1 };
      await daPress(r, trace, false);
      if (proof) {
        fs.appendFileSync(trace, 'DA-KILL-FROM\n');
        await daPress({ route: ROUTE, start: k, press: 2 }, trace, true);
      } else if (r.outcome !== 'result') {
        await daPress({ route: ROUTE, start: k, press: 2 }, trace, false);
      }
    } catch (e) { log('START FAILED', k, e.message.slice(0, 400)); shot(`${ROUTE}-s${k}-failed`); }
    try { await L.stop(); } catch (e) { L.killAll(); }
    L.saveAppLogs(`s${k}`);
  }
  fs.writeFileSync(stopFile, '');
  await sleep(3000);
  watcher.kill();
  log('DA PRESSED', String(pressed));
}

// ------------------------------------------------------------------ the second repair round, in the installed app
// v-<omic>: Copy, Report (and S4) without Save and without a session export; what the app records as saved; a
// locked DA table (Windows); a changed DA; then Copy, Report, Save, restart and the saved session.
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
async function verify() {
  const prot = omic === 'proteomics';
  cacheFor();
  await start();
  await step('setup', setup); await pipeline();
  if (omic === 'metabolomics' || omic === 'lipidomics') await normButtons('control');
  if (prot) log('SESSION FILES before any copy', L.tree(PROJECTS, 6000).filter((f) => /msdia|filtered_session/.test(f)));
  await runDa('first', !prot && omic !== 'transcriptomics');
  await copyReport('nosave');
  log('SETTINGS FILES nosave', L.tree(PROJECTS, 6000).filter((f) => /study_parameters|analysis_record|msdia/.test(f)));
  await stateFlags('nosave');
  if (prot) { await s4('nosave'); await normButtons('export-check'); }
  if (WIN && prot) {
    await toSummary('lock');
    await held('da-table', (f) => /results_summary\/.*DA_results_proteomics\.xlsx$/i.test(f), async () => {
      await sp('held-da-table', 'copy', 600000);
      log('SCREEN held', await screenNow());
    });
    await sp('released', 'copy', 600000);
    onDisk('released');
    tables('released-publication', path.join(BASE, 'results_summary', omic, 'Publication_tables'));
  }
  if (prot) {
    await step('change-da', async () => { await goTab('da', 'changed'); log('DA INPUTS before change', await inputs()); await page.set(id('da', 'da_q_val_thresh'), 0.1); });
    await runDa('changed', false);
    await copyReport('changed');
  } else {
    await runDa('again', false);
    await copyReport('again');
  }
  await toSummary('save');
  await sp('saved', 'save', 300000);
  await copyReport('saved');
  await stateFlags('saved');
  if (!prot) return;
  tables('before-restart', daDir());
  await step('tab-da-before', async () => { await goTab('da', 'before'); log('DA INPUTS before restart', await inputs()); log('DA SCREEN before restart', await screenNow()); });
  await toSummary('before-restart-save');
  await sp('before-restart', 'save', 300000);
  diagSession('before-restart');
  const settingsBefore = [...files(PROJECTS).keys()].filter((p) => /study_parameters\.txt$/.test(p)).map((p) => [rel(p), fs.readFileSync(p, 'utf8')]);
  log('restart');
  await L.stop();
  L.saveAppLogs('before-restart');
  await start();
  await step('reopen', setup);
  await step('tab-da-reopened', async () => { await goTab('da', 'reopened'); });
  await press('reopened', 'load-session', T(`${short}-da-load-session`));
  await settle();
  log('DA INPUTS after load', await inputs());
  log('DA SCREEN after load', await screenNow());
  shot('loaded');
  for (const t of ['design', 'qc', 'norm', 'da', 'summary']) await step(`look-${t}`, async () => { await goTab(t, 'loaded'); shot(`loaded-${t}`); });
  await goTab('da', 'loaded');
  await runDa('reopened', false);
  tables('after-reopen', daDir());
  await copyReport('reopened');
  await toSummary('reopened-save');
  await sp('reopened', 'save', 300000);
  const settingsAfter = [...files(PROJECTS).keys()].filter((p) => /study_parameters\.txt$/.test(p)).map((p) => [rel(p), fs.readFileSync(p, 'utf8')]);
  const strip = (t) => t.split(/\r?\n/).filter((l) => !/time|date|\d{4}-\d\d-\d\d/i.test(l));
  for (const [name, text] of settingsBefore) {
    const after = (settingsAfter.find((x) => x[0] === name) || [name, ''])[1];
    const a = strip(text); const b = strip(after);
    log('SETTINGS COMPARED', name, { lines: a.length, only_before: a.filter((l) => !b.includes(l)).slice(0, 30), only_after: b.filter((l) => !a.includes(l)).slice(0, 30) });
  }
}

// r-<omic>: the saved session opened after a restart and Copy and Report pressed with nothing run again.
async function reopenOnly() {
  cacheFor();
  await start();
  await step('setup', setup); await pipeline();
  await runDa('first', false);
  await copyReport('first');
  await toSummary('save');
  await sp('saved', 'save', 300000);
  log('restart');
  await L.stop();
  L.saveAppLogs('before-restart');
  await start();
  await step('reopen', setup);
  await step('tab-da-reopened', async () => { await goTab('da', 'reopened'); });
  await press('reopened', 'load-session', T(`${short}-da-load-session`));
  await settle();
  log('DA SCREEN after load', await screenNow());
  await copyReport('reopened-no-rerun');
  for (const p of files(PROJECTS).keys()) if (/scripts.*study_parameters\.txt$/.test(p)) log('FILTERING LINES after copy', fs.readFileSync(p, 'utf8').split(/\r?\n/).filter((l) => /Filtering Summary|Final proteins/.test(l)));
  await runDa('reopened', false);
  await copyReport('reopened-after-rerun');
}


// The lines of every study_parameters.txt that say how the data were normalised and tested.
function spLines(tag) {
  for (const p of files(PROJECTS).keys()) if (/study_parameters\.txt$/.test(p) && !/backup/.test(p)) log('SP', tag, rel(p), { bytes: fs.statSync(p).size, lines: fs.readFileSync(p, 'utf8').split(/\r?\n/).filter((l) => /normali[sz]|q.?value|significan|threshold|quantile|cyclic|formula|Final proteins|Filtering Summary/i.test(l)).map((l) => l.slice(0, 160)).slice(0, 40) });
}
async function exportAll(tag) {
  await copyReport(tag);
  spLines(tag);
  if (omic === 'proteomics') { await s4(tag); await press(tag, 'norm-export', T(`${short}-norm-export-session`)); }
}
async function setQ(tag, q) {
  await step(`set-q-${tag}`, async () => { await goTab('da', tag); await page.set(id('da', 'da_q_val_thresh'), q); log('DA INPUTS', tag, await inputs()); });
}
async function restartAndLoad() {
  log('SESSION FILES before restart', L.tree(PROJECTS, 6000).filter((f) => /msdia|filtered_session|study_parameters|analysis_record/.test(f) && !/backup/.test(f)));
  log('restart');
  await L.stop();
  L.saveAppLogs('before-restart');
  await start();
  await step('reopen', setup);
  await step('tab-da-reopened', async () => { await goTab('da', 'reopened'); });
  await press('reopened', 'load-session', T(`${short}-da-load-session`));
  await settle();
  log('DA SCREEN after load', await screenNow());
  await quietLog(30000);
}
// Windows: a report with study_parameters.txt held open.
async function heldSettings(tag) {
  if (!WIN) return;
  await toSummary(`lock-${tag}`);
  for (const [name, pick] of [['source', /scripts\/.*study_parameters\.txt$/], ['publication', /results_summary\/[^/]+\/.*study_parameters\.txt$/]]) {
    spLines(`before-held-${tag}-${name}`);
    await held(`sp-${tag}-${name}`, (f) => pick.test(f) && !/backup/.test(f), async () => {
      await sp(`held-${tag}-${name}`, 'generate', 900000);
      log('SCREEN held', name, await screenNow());
      await download(`held-${tag}-${name}`, 'download-report', T(`${short}-${BUTTONS.download}`));
      onDisk(`held-${tag}-${name}`);
    });
    spLines(`after-held-${tag}-${name}`);
  }
  await sp(`released-${tag}`, 'generate', 900000);
  onDisk(`released-${tag}`);
}
// w-<omic>: no Save at first; then the saved project reopened and the analysis run again, changed, and changed back.
async function again() {
  cacheFor();
  await start();
  await step('setup', setup); await pipeline();
  await runDa('first', false);
  await copyReport('nosave');
  await stateFlags('nosave');
  await s4('nosave');
  spLines('nosave');
  await heldSettings('unsaved');
  await toSummary('save');
  await sp('saved', 'save', 300000);
  await copyReport('saved');
  spLines('saved');
  await heldSettings('saved');
  await toSummary('before-restart');
  await sp('before-restart', 'save', 300000);
  await sp('before-restart', 'copy', 600000);
  tables('before-restart', daDir());
  await restartAndLoad();
  await runDa('same', false);
  tables('same', daDir());
  await exportAll('same');
  await setQ('changed', 0.1);
  await runDa('changed', false);
  await exportAll('changed');
  await setQ('back', 0.05);
  await runDa('back', false);
  tables('back', daDir());
  await exportAll('back');
  await toSummary('reopened-save');
  await sp('reopened', 'save', 300000);
  spLines('reopened-save');
  await copyReport('reopened-saved');
  await setQ('changed-then-save', 0.1);
  await runDa('changed-then-save', false);
  await toSummary('changed-save');
  await sp('changed-then-save', 'save', 300000);
  await exportAll('changed-then-save');
}
// q-<omic>: quantile, Copy, report without Save; none, Copy; then (proteomics) the twice-run project reopened.
async function quantileNone() {
  const prot = omic === 'proteomics';
  cacheFor();
  await start();
  NORM = 'quantile';
  await step('setup', setup); await pipeline();
  if (!prot) await normButtons('quantile');
  await runDa('quantile', !prot);
  await copyReport('quantile');
  spLines('quantile');
  NORM = 'none';
  await step('normalise-again', normalise);
  if (!prot) await normButtons('none');
  await toSummary('none-before-da');
  await sp('none-before-da', 'copy', 600000);
  log('SCREEN', 'none-before-da', await screenNow());
  onDisk('none-before-da');
  spLines('none-before-da');
  await runDa('none', !prot);
  await copyReport('none');
  spLines('none');
  if (!prot) return;
  tables('before-restart', daDir());
  await restartAndLoad();
  spLines('after-load');
  await copyReport('reopened-no-rerun');
  await runDa('reopened', false);
  tables('after-reopen', daDir());
  await exportAll('reopened-rerun');
}
// h-<omic>: reports of a project with enrichment results (g:Profiler on the human taxon, clusterProfiler on another).
async function enrichment() {
  cacheFor();
  await start();
  await step('setup', setup); await pipeline();
  await runDa('first', false);
  TAB.enrich = 'enrichment';
  for (const [tag, taxon] of [['human', '9606'], ['other', '999999']]) {
    await step(`enrich-tab-${tag}`, async () => {
      await goTab('enrich', tag);
      const tid = await page.eval("(()=>{const e=Array.from(document.querySelectorAll('[id$=\"-organism_taxid\"]')).find(x=>x.offsetParent);return e?e.id:null;})()");
      if (tid) await page.set(tid, taxon); else log('no organism box');
      await sleep(3000);
    });
    await press(`enrich-${tag}`, 'run-enrichment', '[id$="-run_enrichment_analysis"]', 900000);
    await sleep(30000); await settle(900000, 10000);
    log('ENRICH SCREEN', tag, await screenNow());
    shot(`enrich-${tag}`);
    log('ENRICH FILES', tag, L.tree(PROJECTS, 6000).filter((f) => /enrich/i.test(f) && !/backup/.test(f)).slice(0, 60));
    await copyReport(`enrich-${tag}`);
    if (tag === 'human') { await toSummary('enrich-save'); await sp('enrich-save', 'save', 300000); await copyReport('enrich-saved'); }
  }
}

L.scenario(ROUTE, async () => {
  log('tested commit of the application', process.env.MSR_PACKAGE_COMMIT || 'see VERSION in the shell log');
  await (ROUTE.startsWith('w-') ? again() : ROUTE.startsWith('q-') ? quantileNone() : ROUTE.startsWith('h-') ? enrichment() : ROUTE.startsWith('r-') ? reopenOnly() : ROUTE.startsWith('v-') ? verify() : ROUTE.startsWith('da-') ? daRate() : ROUTE.startsWith('s4-') ? s4Repeat() : ROUTE.endsWith('-save') ? (/a3$/.test(L.OUT) ? s4Windows(ROUTE === 'lipid-save' ? ['prot_lfq', 'prot_dia_limpa'] : ['prot_dia', 'prot_tmt']) : /a2$/.test(L.OUT) ? isolateRoute(ROUTE === 'lipid-save' ? 'prot_lfq' : 'prot_dia_limpa') : saveOrderRoute()) : /a[23]$/.test(L.OUT) ? loadRoute() : reRoute());
  await L.stop();
  fs.writeFileSync(path.join(L.OUT, 'DONE'), `${seq}\n`);
}, ROUTE.startsWith('da-') ? 110 : /^[vrwqh]-/.test(ROUTE) ? 87 : 85);
