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
    r['errors']=[l.strip()[:200] for l in t.split('\\n') if re.search(r'(?i)(?<!standard )\\berror\\b|cannot open|not found|could not|not available',l)][:8]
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
  return r;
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
// Enter in the system's Save window, again while that window is still there (a key now and then does not arrive on the runner).
async function enterIn(dialog) {
  for (let i = 0; i < 4; i++) { key('enter'); await sleep(4000); if (!L.windows().some((w) => w.id === dialog.id)) return; log('Save window still there, brought to the front, Enter again'); L.ps('front', String(dialog.id)); await sleep(500); }
}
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
      if (WIN) await enterIn(dialog); else { const d = L.windows().find((w) => w.id === dialog.id) || dialog; L.xdo('mousemove', String(d.x + d.w - 42), String(d.y + d.h - 44)); L.xdo('click', '1'); }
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
  try { await fn(); await settle(); } catch (e) { log('STEP FAILED', name, e.message.slice(0, 400)); shot(`step-${name}-failed`); await page.dump(name); if (/^REFUSED/.test(e.message)) throw e; }
  await page.notes(`after ${name}`);
};
const tile = async () => {
  await page.testid(`tile-${omic}`);
  await page.testid('btn-start-analysis');
  await page.waitFor("document.getElementById('project_dir')", 30000, 'the setup window');
  await sleep(1000);
};
let lengthWarned = ''; // what Setup said about a long folder
async function setup() {
  fs.mkdirSync(PROJECTS, { recursive: true });
  await tile();
  await page.set('experiment_label', label);
  await page.set('project_dir', PROJECTS.replace(/\\/g, '/'));
  await page.testid('btn-confirm-setup');
  await sleep(2500);
  // Windows, long paths off: the first Continue only warns; the second goes on.
  const warned = await page.eval("(document.getElementById('shiny-notification-setup_long_path_warning')||{}).innerText||''");
  if (warned) { lengthWarned = warned; log('LONG PATH WARNING', warned); shot('s01-long-path-warning'); await page.testid('btn-confirm-setup'); await sleep(2500); }
  const refused = await page.eval("(document.body.innerText.match(/[^\\n]*project folder is too long for Windows[^\\n]*/)||[''])[0]");
  if (refused) { log('LONG PATH REFUSED', refused); shot('s01-long-path-refused'); throw new Error(`REFUSED ${refused}`); }
  if (await page.eval("!!document.querySelector('[data-testid=\"btn-reuse-project\"]')")) { log('Use Existing Project'); await page.testid('btn-reuse-project'); }
  await page.waitFor(`document.querySelector('[data-testid="${short}-tab-${omic === 'proteomics' ? 'setup' : 'import'}"]')`, 120000, 'the omic page');
  await settle(120000);
  shot('s01-setup');
}
// DATA: files a scenario made itself (or copied to another folder), by the name the lane gives them; else the committed ones.
let DATA = {};
let TAXON = '';
const seed = (f) => (DATA[f] || path.join(E2E, lane.fixture_dir, f)).replace(/\\/g, '/');
async function importData() {
  if (omic === 'proteomics') {
    await page.set(id('import', 'search_results_typed'), ''); await page.set(id('import', 'fasta_file_typed'), '');
    await page.set(id('import', 'search_results_typed'), seed(lane.seed_file)); await sleep(1500);
    await page.set(id('import', 'fasta_file_typed'), seed(lane.fasta_file)); await sleep(1000);
    await page.set(id('import', 'format_override'), lane.import_tool);
    if (TAXON) { await page.set(id('import', 'taxon_id'), Number(TAXON)); await page.set(id('import', 'organism_name'), TAXON === '9606' ? 'Homo sapiens' : 'Escherichia coli'); }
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
// Longer group names for the same samples (they become part of the file names); empty: the fixture's own.
let GROUPS = {};
async function design() {
  await goTab('design');
  const b = (x) => `${W}${STEP.design}-builder-${x}`;
  const rows = fs.readFileSync(path.join(E2E, lane.fixture_dir, 'design.tsv'), 'utf8').trim().split(/\r?\n/).map((l) => l.split('\t'));
  const [si, gi] = [rows[0].indexOf('sample'), rows[0].indexOf('group')];
  const samples = rows.slice(1).map((r) => ({ s: r[si], g: GROUPS[r[gi]] || r[gi] }));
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
  const [a, c] = lane.expected_contrasts[0].split('_vs_').map((x) => GROUPS[x] || x);
  await page.select(b('contrast_group1'), [match(a, choices)], false);
  await page.select(b('contrast_group2'), [match(c, choices)], false);
  await page.clickId(b('add_contrast'));
  await page.clickId(b('save_results'));
  await settle(300000, 4000);
  shot('s03-design');
}
const qcId = (x) => id('qc', x);
let TWICE = false; // every QC step's Apply is pressed a second time after its first result
async function apply(action, config) {
  if (config) for (const [k, v] of config) await page.set(qcId(k), v);
  for (const again of TWICE ? [false, true] : [false]) {
    if (again) await watchNotes();
    await page.clickId(qcId(action));
    await sleep(1500);
    await settle(600000, 3000);
    await page.notes(action);
    if (again) { const said = [].concat(await readNotes()).filter((t) => !/folder's path is too long for Windows by/.test(t)); /* the notice about the folder stays from before */ check(`second Apply: ${action.replace(/^.*apply_/, '')}`, !said.some((t) => /error|fail|could not|cannot|too long|not (saved|written)/i.test(t)), said); }
  }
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
// The last QC tab: 'Finalize QC', in the new layout 'Finalise QC'.
const finalTab = async () => (await page.eval("((document.querySelector('a[data-value=\"Finalise QC\"]')||{}).dataset||{}).value||''")) || 'Finalize QC';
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
    if (omic === 'transcriptomics') { await page.testid('trx-qc-apply-filter'); await settle(); await page.set(qcId('trx_qc_tabs'), await finalTab()); } else await page.set(qcId(`${short}_qc_tabs`), await finalTab());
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
let daSaid = []; // the notices of the last analysis
async function runDa(tag, load) {
  const from = rlogLines().length;
  await watchNotes();
  await step(`analyse-${tag}`, () => analyse(load));
  daSaid = [].concat(await readNotes());
  log('DA SAID', tag, daSaid);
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
const bad = (r) => [...(r.shown || []), ...((r.screen || {}).errors || []), ...((r.screen || {}).status || [])].map((t) => t.replace(/The application cannot reopen it\.|Arguments not saved \(press[^)]*\)/g, '')).filter((t) => /error|fail|could not|cannot|refused|\bnot (saved|copied|written)/i.test(t) && !/0 (failed|error)/i.test(t));
const okPress = (name, r, files = 1) => check(name, !r.result && r.files >= files && !bad(r).length, { files: r.files, result: r.result, said: bad(r).length ? bad(r) : r.shown, box: r.box, log: bad(r).length ? r.log : undefined });

// Every line R logged as an error, once per kind, at the end of a scenario.
function rErrors(tag) {
  const seen = new Map();
  for (const l of rlogLines()) if (/\bERROR\b|\bFATAL\b|^Error|Warning: Error|cannot open/.test(l)) { const k = l.replace(/^.*?(ERROR|FATAL)/, '$1').replace(/[0-9a-f-]{12,}|\d+/g, '#').slice(0, 200); if (!seen.has(k)) seen.set(k, l.slice(0, 500)); }
  check(`${tag}: errors in the R log`, seen.size === 0, [...seen.values()].slice(0, 12));
  const ev = events().filter((e) => /r-exited-unexpectedly|render-process-gone|window-unresponsive|uncaught/.test(e.event || ''));
  check(`${tag}: engine and page alive`, ev.length === 0, ev.slice(0, 5));
  if (ev.length) crashRecords('end');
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
  if (await noSession('norm-export-session')) return { r: { result: null }, skipped: true };
  return press(tag, 'norm-export', T(`${short}-norm-export-session`));
}
// The testers' version (6fec0c6c) has no saved session for RNA: said in the log, and the journey goes on without it.
async function noSession(what) {
  if (omic !== 'transcriptomics' || await page.eval(`!!document.querySelector('[data-testid="${short}-${what}"]')`)) return false;
  log('NO SESSION BUTTON', what); return true;
}
// Glimma's "Save All" in the interactive volcano: real mouse in the frame, the system's Save window, the file.
async function saveAll(leave = 0, stay = false) { // stay: the Save window is left open and returned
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
  const seen = await page.eval(`(()=>{const f=${doc};const a=Array.from(f.contentDocument.querySelectorAll('a')).find(a=>a.innerText==='Save All');const r=a.getBoundingClientRect();const g=f.contentDocument.createRange();g.selectNodeContents(a);const x=g.getBoundingClientRect();return {textRight:Math.round(x.right),itemRight:Math.round(r.right),frameWidth:f.contentDocument.documentElement.clientWidth,window:[window.innerWidth,window.innerHeight]}})()`);
  shot('save-all-menu');
  check('volcano: the save menu can be read', seen.textRight <= seen.frameWidth, seen);
  if (seen.textRight > seen.frameWidth) { await page.eval(`(()=>{const f=${doc};Array.from(f.contentDocument.querySelectorAll('a')).find(a=>a.innerText==='Save All').scrollIntoView({block:'center',inline:'end'})})()`); await sleep(1000); }
  const link = await centre("Array.from(f.contentDocument.querySelectorAll('a')).find(a=>a.innerText==='Save All')");
  await mouse('mouseMoved', link); await sleep(800);
  const known = new Set(L.windows().map((w) => w.id)); const before = snapshot(); const boxes = events('box').length;
  mouse('mousePressed', link).catch(() => {}); mouse('mouseReleased', link).catch(() => {});
  let dialog = null; const end = Date.now() + 40000;
  // Proteomics: Glimma first asks with the browser's confirm(), a box without a title that Enter answers with OK.
  let asked = false;
  while (Date.now() < end + leave && !dialog) {
    await sleep(1500); dialog = L.windows().find((w) => !known.has(w.id) && w.w > 300 && w.h > 200 && !/not answering/.test(w.title));
    if (!dialog && !asked && Date.now() > end - 35000) {
      asked = true; shot('save-all-question');
      if (leave) { // the question left open
        await sleep(leave); shot('save-all-question-left'); const late = events('box').slice(boxes).map((e) => `${e.title}: ${e.message}`);
        check(`the question left open for ${Math.round(leave / 1000)} s: no other box`, late.length === 0, late);
        if (late.length) { await answer('save-all-late', 0); shot('save-all-after-wait'); }
      }
      key('enter');
    } else if (!dialog && asked && !leave && WIN) { // the question did not get the Enter: brought to the front first
      const q = boxWindow(); if (q && !known.has(q.id)) { L.ps('front', String(q.id)); await sleep(400); key('enter'); log('Enter again for', q.title || 'the question'); }
    }
  }
  if (leave && !asked) check('Save All asked a question', null, 'no: the Save window came at once, so the question left open was NOT tested');
  shot('save-all-window');
  if (stay) return dialog;
  if (dialog) { await sleep(1500); if (WIN) await enterIn(dialog); else { const d = L.windows().find((w) => w.id === dialog.id) || dialog; L.xdo('mousemove', String(d.x + d.w - 42), String(d.y + d.h - 44)); L.xdo('click', '1'); } }
  await sleep(6000);
  const said = await answerSaved(boxes, 'sa', 'save-all');
  const saved = changed(before).filter((p) => /\.csv$/i.test(p));
  check('volcano: Save All', saved.length === 1, { window: dialog && dialog.title, box: said, files: saved.map((p) => [path.basename(p), fs.readFileSync(p, 'utf8').split(/\r?\n/).filter(Boolean).length - 1]) });
  for (const p of saved) { try { fs.renameSync(p, path.join(L.WORK, path.basename(p))); } catch (e) { /* */ } }
}

const S = {};

// j: one full journey, import to report; then closed, reopened, the exported session loaded, analysed again and reported.
S.j = async () => {
  for (const p of Object.values(DATA)) fs.copyFileSync(p, path.join(L.OUT, `input-${path.basename(p)}`));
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
  if (omic !== 'transcriptomics') { // RNA has no heat map page
  await step('heatmap', async () => { log('heatmap tab', String(await innerTab('/heatmap/i'))); await sleep(4000); await settle(180000); });
  okPress('save heatmap', await press('route', 'save-heatmap', '[id$="-save_heatmap"]'));
  }
  if (isProt()) { const r = await s4('route'); check('S4 file', (r.stashed || []).length === 1, { result: r.result, shown: r.shown, box: r.box }); }
  await toSummary('route');
  okPress('save workflow arguments', await sp('route', 'save', 300000));
  okPress('copy to publication directory', await sp('route', 'copy', 600000));
  okPress('generate report', await sp('route', 'generate', 900000));
  const d = await download('route', 'download-report', T(`${short}-${BUTTONS.download}`));
  check('download report', (d.changed || []).some((x) => x.zip && x.zip.docx && !x.zip.errors.length), (d.changed || []).map((x) => [x.file, x.bytes, x.zip]));
  okPress('export session state', await sp('route', 'state', 300000));
  onDisk('route');
  pdfLetters();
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
  mid: 'a longer folder name of an ordinary user', groups: 'groups', far: 'far', len30: 'len30', len97: 'len97', len105: 'len105', len112: 'len112', len97twice: 'len97twice',
  long: `${'a long folder name of an ordinary user '.repeat(2).trim()}/${'and a second one below it for the study '.repeat(1).trim()}` };
function laneInto(dir) {
  fs.mkdirSync(dir, { recursive: true });
  for (const f of [lane.seed_file, lane.fasta_file, lane.assay2_file].filter(Boolean)) { const from = seed(f); DATA[f] = path.join(dir, f); fs.copyFileSync(from, DATA[f]); }
}
const TO_XLSX = 'a<-commandArgs(TRUE);x<-utils::read.delim(a[1],check.names=FALSE,quote="");openxlsx::write.xlsx(x,a[2]);cat(nrow(x),"rows")';
// every file of the project, hidden folders included: length of the whole path, then the path below the project folder
function pathList(tag) {
  const out = [];
  const walk = (d) => { let e = []; try { e = fs.readdirSync(d, { withFileTypes: true }); } catch (x) { out.push(`0 not read: ${d}`); } for (const x of e) { const p = path.join(d, x.name); if (x.isDirectory()) walk(p); else out.push(`${p.length} ${path.relative(BASE, p).replace(/\\/g, '/')}`); } };
  walk(BASE);
  fs.writeFileSync(path.join(L.OUT, `paths-${tag}.txt`), `project folder ${BASE.length} characters; groups ${JSON.stringify(GROUPS)}; ${out.length} files\n${out.sort((a, b) => parseInt(b, 10) - parseInt(a, 10)).join('\n')}\n`);
}
S.n = async () => {
  const [name, excel] = VARIANT.split('.');
  if (WIN && excel === 'off') { // Windows as most users have it: long paths off (the runner has them on)
    const k = ['HKLM\\SYSTEM\\CurrentControlSet\\Control\\FileSystem', '/v', 'LongPathsEnabled'];
    log('long paths were', L.sh('reg', ['query', ...k])); L.sh('reg', ['add', ...k, '/t', 'REG_DWORD', '/d', '0', '/f']); log('long paths now', L.sh('reg', ['query', ...k]));
    process.on('exit', () => L.sh('reg', ['add', ...k, '/t', 'REG_DWORD', '/d', '1', '/f']));
  }
  const folder = NAMES[name];
  laneInto(path.join(L.WORK, 'input', folder));
  if (excel && excel !== 'off') for (const f of [lane.seed_file, lane.assay2_file].filter(Boolean)) {
    const from = DATA[f];
    const x = path.join(path.dirname(DATA[f]), `${path.basename(f, path.extname(f))} αβ [1].xlsx`);
    const tmp = path.join(L.WORK, 'plain.xlsx');
    const script = path.join(L.WORK, 'to-xlsx.R'); fs.writeFileSync(script, TO_XLSX);
    log('Excel file', L.sh(RSCRIPT, ['--vanilla', script, from, tmp]));
    fs.renameSync(tmp, x); DATA[f] = x;
  }
  project(path.join('p', folder), name === 'long' ? 'study with a long name' : "Lab é [2] (x)".slice(0, name === 'odd' ? 20 : 0) || LABEL);
  const long = { groups: 58, far: 105, len30: 30, len97: 97, len105: 105, len112: 112, len97twice: 97 }[name]; // folder and label together; groups and far: with long group names too
  if (long) {
    const two = ({ dia: 'd', lipid: 'l', metab: 'm', trx: 'r', tmt: 't', lfq: 'q', limpa: 'p' }[KEY] || 'x') + { groups: 'g', far: 'f', len30: 'a', len97: 'b', len105: 'c', len112: 'e', len97twice: 'h' }[name]; // a folder of its own for each case
    TWICE = name === 'len97twice';
    const lead = WIN ? `D:/${two}/` : path.join(L.WORK, `${two}/`); PROJECTS = lead + 'project folder of an ordinary user in their documents, with another folder below it for the study'.padEnd(200, 'x').slice(0, long - lead.length - label.length - 1).replace(/ $/, 'x'); BASE = path.join(PROJECTS, label);
    if (name === 'groups' || name === 'far') GROUPS = { KO: 'KO_treated_24_hours', WT: 'WT_untreated_control', Sera: 'KO_treated_24_hours', RPMI: 'WT_untreated_control' };
  }
  log('project folder', BASE, String(BASE.length));
  try { await upTo('da', { exportToo: true }); } catch (e) {
    if (!/^REFUSED/.test(e.message)) throw e;
    check(`folder "${folder}", ${BASE.length} characters: refused at Continue`, true, e.message); log('made before the refusal', L.tree(PROJECTS, 50)); return;
  }
  log('steps shown after DA', await page.eval(`Array.from(document.querySelectorAll('[data-testid^="${short}-tab-"]')).map(e=>e.innerText.trim())`).catch((e) => e.message));
  await page.notes('after DA');
  pathList('after-da');
  if (long) check(`folder "${name}", ${BASE.length} characters: warning at Setup`, long <= 30 ? !lengthWarned : null, lengthWarned || 'none');
  if (WIN) { const all = L.sh('pwsh', ['-NoProfile', '-Command', `Get-ChildItem -LiteralPath '\\\\?\\${BASE.replace(/\//g, '\\').replace(/'/g, "''")}' -Recurse -Force -ErrorAction SilentlyContinue | ForEach-Object { $_.FullName }`], { quiet: true, timeout: 120000 }); { const l = String(all).split(/\r?\n/).filter(Boolean).map((f) => f.replace(/^\\\\\?\\/, '')).sort((x, y) => y.length - x.length); log('LONGEST PATHS', String(l.length), l.slice(0, 15).map((f) => `${f.length} ${f.slice(BASE.length)}`)); } }
  if (long > 58 && !daTables('names').length) { // results that cannot be written: said for good, never called complete, and no advice to run it again
    const at = await page.eval(SCREEN); const now = JSON.stringify(at); const said = JSON.stringify(daSaid); shot('far-da');
    log('NOT SAVED', { made: daTables('far').length, said: daSaid, at });
    check('results not saved: the page says so and it stays', /NOT saved on disk|could not (all )?be written/.test(now), at);
    const steps = fs.readFileSync(path.join(L.OUT, `${ROUTE}.log`), 'utf8').split('\n').filter((l) => /on screen after/.test(l)).join('\n');
    check('results not saved: the files are named (no verdict when a step before the analysis stopped)', /NOT saved on disk/.test(now) ? /Not written: /.test(now) : null, now.slice(0, 900));
    check('results not saved: nothing says complete', !/analysis complete/i.test(now + said), { said: daSaid, status: at.status });
    check('results not saved: no advice to press again', !/press (the|that step's|its) button again|retry apply/i.test(now + said + steps), { said: daSaid, notices: at.notices, steps: steps.split('\n').filter((l) => /press |retry/i.test(l)).slice(0, 4) });
    await toSummary('far');
    for (const b of ['save', 'copy', 'generate']) { const f = await sp('far', b, 600000); const t = JSON.stringify([f.shown, f.screen]); check(`results not saved: ${b} gives the reason and does not advise another run`, /too long/i.test(t) && !/run the (differential )?analysis again|press (the|that step's|its) button again|retry apply|cannot stage/i.test(t), { files: f.files, shown: f.shown, status: (f.screen || {}).status }); }
    rErrors('results not saved'); pathList('after-report'); await closeApp('far'); return;
  }
  check(`folder "${folder}": DA tables`, daTables('names').length > 0, await screenNow());
  const refer = path.join(SHARED, `tables-${KEY}.json`);
  if (Object.keys(GROUPS).length) log('tables are not compared with the plain folder: the groups have other names');
  else if (fs.existsSync(refer)) { const cmp = sameTables(JSON.parse(fs.readFileSync(refer, 'utf8')), daTables('names')); check(`folder "${folder}": same tables as in a plain folder`, cmp.same, cmp); }
  if (omic !== 'transcriptomics') {
  await step('heatmap', async () => { await goTab('da'); await innerTab('/heatmap/i'); await sleep(4000); await settle(180000); });
  okPress(`folder "${folder}": save heatmap`, await press('names', 'save-heatmap', '[id$="-save_heatmap"]'));
  }
  await toSummary('names');
  for (const [b, ms] of [['save', 300000], ['copy', 600000], ['generate', 900000], ['state', 300000]]) okPress(`folder "${folder}": ${b}`, await sp('names', b, ms));
  onDisk('names'); pathList('after-report');
  if (long === 30) { const all = [fs.readFileSync(path.join(L.OUT, `${ROUTE}.log`), 'utf8'), ...rlogLines()].join('\n').split('\n').filter((l) => /too long|shorter folder/i.test(l) && !/CHECK/.test(l)); check('short folder and short names: nothing about length anywhere', all.length === 0, all.slice(0, 5)); }
  pdfLetters();
  rErrors(`folder "${folder}"`);
  await closeApp('first');
  await startAgain('reopened');
  const l = await loadSession('reopened');
  check(`folder "${folder}": exported session loads`, !l.r.result && !bad(l.r).length, { asked: l.asked, said: l.r.shown, log: l.r.log });
  rErrors(`folder "${folder}" reopened`);
  await closeApp('second');
};

// ------------------------------------------------------------------ quick double presses, a held button, Undo and Reset
// REPEAT 'double': every press made through the page is made twice, 90 ms apart, as a double click does; 'held': the
// button has the keyboard and Enter is held for 4 s (the system's key repeat, 30 presses a second).
let REPEAT = '';
function repeatPresses(mode) {
  REPEAT = mode;
  const plain = L.Page.prototype.click;
  L.Page.prototype.click = async function click(selector, ms) {
    if (!REPEAT || /btn-|tile-|data-value=|add_factor|add_contrast|assign_metadata/.test(selector)) return plain.call(this, selector, ms);
    await this.waitFor(`document.querySelector(${JSON.stringify(selector)})`, ms, selector);
    await repeated(selector);
    await this.idle();
    return undefined;
  };
}
async function repeated(selector, mode = REPEAT) {
  const s = JSON.stringify(selector);
  await page.eval(`(()=>{const e=document.querySelector(${s});e.scrollIntoView({block:'center'});e.focus();if(!window.__sent){window.__sent=[];$(document).on('shiny:inputchanged',e=>{if(/action/.test(e.inputType||'')||typeof e.value==='number'&&e.value>0&&document.getElementById(e.name)?.classList.contains('action-button'))window.__sent.push(e.name.split('-').pop());});}window.__sent.length=0;})()`);
  if (mode === 'double') await page.eval(`new Promise(r=>{const e=document.querySelector(${s});e.click();setTimeout(()=>{const f=document.querySelector(${s});if(f)f.click();r(1)},90)})`);
  else {
    const ev = (type, auto) => page.send('Input.dispatchKeyEvent', { type, key: 'Enter', code: 'Enter', windowsVirtualKeyCode: 13, text: type === 'keyDown' ? '\r' : undefined, autoRepeat: auto }, 120000).catch(() => {});
    await ev('keyDown', false);
    for (let i = 0; i < 110; i++) { await sleep(33); ev('keyDown', true); }
    await ev('keyUp', false);
  }
  await sleep(1000);
  log('REPEATED', mode, selector, 'sent to the application', await page.eval('window.__sent.slice()').catch(() => '?'));
}
const historyText = async () => { await goTab('qc'); if (isProt()) return ''; await page.set(qcId(`${short === 'trx' ? 'trx' : short}_qc_tabs`), await finalTab()); await sleep(1500); await settle(60000, 2000); return page.eval(`(document.getElementById('${qcId('s4_finalize-state_history')}')||{}).innerText||''`); };

// q: the route with every step button pressed twice (or held); the tables must be those of the single-press journey.
S.q = async () => {
  const mode = VARIANT || 'double';
  project(`q-${KEY}-${mode}`);
  repeatPresses(mode);
  await upTo('da', { exportToo: true });
  await page.notes('after DA');
  const mine = daTables(`repeat-${mode}`);
  const refer = path.join(SHARED, `tables-${KEY}.json`);
  if (fs.existsSync(refer)) { const cmp = sameTables(JSON.parse(fs.readFileSync(refer, 'utf8')), mine); check(`${mode} presses: tables as with single presses`, cmp.same, cmp); } else check(`${mode} presses: DA tables`, mine.length > 0, mine.slice(0, 5));
  if (!isProt()) check(`${mode} presses: processing history`, null, await historyText());
  await toSummary('repeat');
  for (const b of ['save-args', 'copy-publication', 'generate-report', 'export-state']) {
    const from = rlogLines().length; await watchNotes();
    await repeated(T(`${short}-summary-${b}`), mode); await settle(900000, 5000);
    const said = await readNotes();
    check(`${mode} press: ${b}`, !said.some((t) => /error|fail/i.test(t)), { said, log: rlogLines().slice(from).filter((l) => /ERROR/.test(l)).slice(0, 5) });
  }
  onDisk('repeat');
  rErrors(`${mode} presses`);
};
// u: Undo, Revert, Reset (QC, normalisation, design), pressed twice quickly.
S.u = async () => {
  project(`u-${KEY}`);
  await upTo('design');
  if (isProt()) {
    await goTab('qc');
    const dia = lane.workflow_type === 'DIA';
    if (dia) {
      await page.set(qcId('qc_tabs_lfq'), 'Peptide QC');
      for (const [t, a, c] of DIA_PEPTIDE.slice(0, lane.use_limpa ? 1 : 3)) { await page.set(qcId('peptide_qc-peptide_filter_tabs'), t); await sleep(700); await apply(a, c); }
    } else { await page.set(qcId('qc_tabs_tmt'), 'Protein QC'); await proteinSteps(PROTEIN_STEPS.slice(0, 3)); }
    const undo = await page.eval(`(()=>{const b=Array.from(document.querySelectorAll('button')).find(e=>e.offsetParent&&/^\\s*Undo last step/.test(e.innerText));return b?b.id:null})()`);
    await watchNotes(); await repeated(I(undo), 'double'); await settle(300000, 5000);
    const said = await readNotes(); shot('u-undo');
    check('Undo last step pressed twice quickly: one step undone', said.filter((t) => /undid|undone|reverted/i.test(t)).length <= 1, { button: undo, said, screen: (await screenNow()).status });
  } else {
    await goTab('qc');
    if (omic === 'transcriptomics') { await page.testid('trx-qc-apply-filter'); } else await page.clickId(qcId('intensity-apply_filter'));
    await settle();
    if (omic !== 'transcriptomics') { await innerTab('/duplicate/i'); await sleep(1500); await page.eval(`(()=>{const b=document.querySelector('[id$="resolve_duplicates"]');if(b)b.click()})()`); await settle(); }
    const before = await historyText();
    await watchNotes(); await repeated(I(qcId('s4_finalize-undo_last')), 'double'); await settle(300000, 5000);
    const after = await historyText(); shot('u-undo');
    check('Undo last step pressed twice quickly: one step undone', null, { before, after, said: await readNotes() });
  }
  await step('qc', async () => { if (isProt() && lane.workflow_type !== 'DIA') { await page.set(qcId('qc_tabs_tmt'), 'Protein QC'); } await qc(); });
  await step('norm', normalise);
  await step('reset', async () => {
    await watchNotes(); await repeated(I(nid('reset_normalization')), 'double'); await settle(300000, 5000); shot('u-reset');
    const s = await screenNow();
    check('Reset to Pre-Normalization pressed twice quickly', !(await readNotes()).some((t) => /error|fail/i.test(t)), { said: await readNotes(), modal: s.modal });
    if (s.modal.length) { await page.eval("(()=>{const b=Array.from(document.querySelectorAll('.modal.in button')).filter(x=>x.offsetParent&&!/cancel/i.test(x.innerText));if(b.length)b[b.length-1].click()})()"); await settle(); }
  });
  await step('normalise again', normalise);
  await exportSession('after-reset');
  await runDa('after-reset', false);
  const cmp = fs.existsSync(path.join(SHARED, `tables-${KEY}.json`)) ? sameTables(JSON.parse(fs.readFileSync(path.join(SHARED, `tables-${KEY}.json`), 'utf8')), daTables('after-reset')) : null;
  check('after Undo and Reset: DA tables as in the plain journey', cmp ? cmp.same : null, cmp || daTables('after-reset').length);
  await step('design-reset', async () => {
    await goTab('design');
    const b = `${W}${STEP.design}-builder-reset_changes`;
    await watchNotes(); await repeated(I(b), 'double'); await settle(120000, 3000); shot('u-design-reset');
    check('Design: Reset pressed twice quickly', !(await readNotes()).some((t) => /error/i.test(t)), { said: await readNotes(), modal: (await screenNow()).modal });
  });
  rErrors('undo and reset');
};

// ------------------------------------------------------------------ enrichment, with real public accessions and random numbers
async function fasta(query, size) {
  const r = await fetch(`https://rest.uniprot.org/uniprotkb/search?format=fasta&size=${size}&query=${encodeURIComponent(query)}`, { signal: AbortSignal.timeout(120000) });
  if (!r.ok) throw new Error(`UniProt answered ${r.status}`);
  return (await r.text()).split(/\n(?=>)/).filter(Boolean).map((e) => { const [h, ...q] = e.split('\n'); return { header: h, seq: q.join(''), acc: h.split('|')[1], name: h.split('|')[2].split(' ')[0], gene: (h.match(/GN=(\S+)/) || [])[1] || '' }; });
}
// 45 ribosomal proteins up in KO, 255 others flat: over-representation of the ribosome is the expected answer.
async function realGenes(taxon) {
  const ribo = await fasta(`reviewed:true AND organism_id:${taxon} AND go:0003735 AND length:[60 TO 900]`, 45);
  const rest = (await fasta(`reviewed:true AND organism_id:${taxon} AND NOT go:0003735 AND length:[150 TO 900]`, 255));
  const all = [...ribo.map((p) => ({ ...p, up: true })), ...rest];
  let seed = 4711; const rnd = () => { seed = (seed * 48271) % 2147483647; return seed / 2147483647; };
  const nor = () => Math.sqrt(-2 * Math.log(rnd())) * Math.cos(2 * Math.PI * rnd());
  const dir = path.join(L.WORK, `genes-${taxon}`); fs.mkdirSync(dir, { recursive: true });
  const src = fs.readFileSync(path.join(E2E, lane.fixture_dir, lane.seed_file), 'utf8').split(/\r?\n/)[0].split('\t');
  const runs = fs.readFileSync(path.join(E2E, lane.fixture_dir, 'design.tsv'), 'utf8').trim().split(/\r?\n/).slice(1).map((l) => l.split('\t')[0]);
  const lines = [src.join('\t')];
  for (const p of all) {
    const base = 20 + 2 * nor();
    const value = (run, extra = 0) => 2 ** (base + extra + 0.15 * nor() + (p.up && /KO/.test(run) ? 2 : 0));
    if (lane.import_tool === 'diann') {
      const peps = p.seq.split(/(?<=[KR])/).filter((x) => x.length >= 7 && x.length <= 30 && !/[^ACDEFGHIKLMNPQRSTVWY]/.test(x)).slice(0, 4);
      for (const pep of peps) { const off = nor(); for (const run of runs) {
        const q = value(run, off);
        const v = { Run: run, 'Protein.Group': p.acc, 'Protein.Ids': p.acc, 'Protein.Names': p.name, Genes: p.gene, 'Modified.Sequence': pep, 'Stripped.Sequence': pep, 'Precursor.Id': `${pep}2`, 'Precursor.Charge': 2,
          'Q.Value': 0.001, 'Global.Q.Value': 0.001, 'PG.Q.Value': 0.001, 'Global.PG.Q.Value': 0.001, Proteotypic: 1, 'Precursor.Quantity': q.toFixed(1), 'Precursor.Normalised': q.toFixed(1) };
        lines.push(src.map((h) => (h in v ? v[h] : '')).join('\t'));
      } }
    } else {
      const pep = p.seq.split(/(?<=[KR])/).find((x) => x.length >= 7 && x.length <= 30) || p.seq.slice(0, 12);
      lines.push(src.map((h) => (/^Abundance|LFQ/.test(h) ? value((h.match(/(WT|KO)_\d+/) || [''])[0]).toFixed(1) : /Accession|Protein\.IDs|Majority/.test(h) ? p.acc : /Sequence/.test(h) ? pep : /names/.test(h) ? (/Gene/.test(h) ? p.gene : p.name) : '')).join('\t'));
    }
  }
  DATA[lane.seed_file] = path.join(dir, lane.seed_file); fs.writeFileSync(DATA[lane.seed_file], `${lines.join('\n')}\n`);
  DATA[lane.fasta_file] = path.join(dir, lane.fasta_file); fs.writeFileSync(DATA[lane.fasta_file], all.map((p) => `${p.header}\n${p.seq}\n`).join(''));
  log('real genes', { taxon, ribosomal: ribo.length, others: rest.length, rows: lines.length - 1 });
}
const en = (x) => `${W}${isProt() ? 'enrichment_analysis' : 'enrichment'}-${x}`;
// e-<route>-<human|ecoli>: g:Profiler for human, clusterProfiler for E. coli (UniProt's GO terms). Cancel first, then a full run.
S.e = async () => {
  const human = VARIANT !== 'ecoli';
  const taxon = human ? '9606' : '83333';
  project(`e-${KEY}-${VARIANT}`);
  await realGenes(taxon);
  const cache = F.uniprotCache; F.uniprotCache = () => {}; // the application asks UniProt itself
  const watched = channelWatch(); await start(); await step('setup', setup); 
  await step('import', async () => { TAXON = taxon; await importData(); });
  await step('design', design); await page.notes('after design');
  await step('qc', qc); await step('norm', normalise);
  await exportSession('enrich'); await runDa('first', false);
  F.uniprotCache = cache;
  TAB.enrich = 'enrichment';
  await step('enrich-tab', async () => {
    await goTab('enrich');
    check('enrichment: taxon box', null, await page.eval(`(document.getElementById('${en('organism_taxid')}')||{}).value`));
    await page.set(en('organism_taxid'), taxon); await page.set(en('up_cutoff'), 0); await page.set(en('down_cutoff'), 0);
    log('method', await page.eval(`(document.getElementById('${en('analysis_method_display')}')||{}).innerText`));
  });
  const run = `document.getElementById('${en('run_enrichment_analysis')}')`;
  // Cancel
  await watchNotes();
  await page.eval(`${run}.click()`);
  try {
    await page.waitFor(`document.getElementById('${en('enrichment_cancel')}')`, 60000, 'the Cancel button');
    await sleep(2500); shot('enrich-running');
    await page.realClick(I(en('enrichment_cancel')));
    await sleep(6000); await settle(120000, 4000);
    const said = await readNotes();
    check('enrichment cancelled', said.some((t) => /was cancelled/.test(t)), { said, runButton: await state(I(en('run_enrichment_analysis'))), files: L.tree(PROJECTS, 6000).filter((f) => /enrichment_task_/.test(f)).slice(0, 5) });
  } catch (e) { check('enrichment cancelled', false, e.message); }
  const r = await press('enrich', 'run-enrichment', I(en('run_enrichment_analysis')), 900000);
  const done = Date.now() + 900000;
  while (Date.now() < done && await page.eval(`!!document.getElementById('${en('enrichment_cancel')}')`).catch(() => true)) await sleep(3000);
  await sleep(4000); await settle(300000, 8000);
  const want = human ? 'gprofiler2' : 'clusterprofiler';
  await page.set(en('enrichment_method_tabs'), want); await sleep(4000); await settle();
  shot('enriched');
  const shown = await page.eval(`(()=>{const t=(i)=>{const e=document.getElementById(i);return e?e.innerText.trim().slice(0,900):null};const p='${en('')}';const k='${human ? 'gprofiler' : 'clusterprofiler'}';
    return {status:t(p+'enrichment_status'),stats:t(p+k+'_summary_stats'),rows:document.querySelectorAll('[id="'+p+k+'_results_table"] tbody tr').length,first:t(p+k+'_results_table'),plot:!!document.querySelector('[id="'+p+k+'_plot"] .main-svg, [id="'+p+k+'_plot"] img')}})()`);
  check(`enrichment by ${want}: terms shown`, shown.rows > 1 && /ribosom|translation|protein biosynthetic/i.test(JSON.stringify(shown)), { shown, said: r.shown });
  check(`enrichment by ${want}: plot`, shown.plot, '');
  okPress(`enrichment by ${want}: download`, await download('enrich', 'download-enrichment', I(en('download_enrichment_results'))));
  const chan = await watched(); fs.writeFileSync(path.join(L.OUT, 'channels.txt'), chan.join('\n'));
  winOnly('every R program of this journey (engine, step workers, background tasks): no channel is a pipe', chan.length > 1 && !/PIPE|not read|unknown/.test(chan.join('\n')), { programs: chan.length, pipes: chan.filter((l) => /PIPE|not read|unknown/.test(l)).slice(0, 6), kinds: [...new Set(chan.map((l) => l.replace(/^\d+ /, '').replace(/[0-9a-f]{8,}/g, '#').slice(0, 170)))].slice(0, 12) });
  await toSummary('enrich');
  for (const [b, ms] of [['save', 300000], ['copy', 600000], ['generate', 900000]]) okPress(`enrichment project: ${b}`, await sp('enrich', b, ms));
  onDisk('enrich');
  const rep = fs.readdirSync(L.OUT).filter((f) => /^report-enrich/.test(f)).map((f) => fs.readFileSync(path.join(L.OUT, f), 'utf8')).join('\n');
  check('report names enriched terms', /ribosom/i.test(rep), rep.split('\n').filter((l) => /enrich/i.test(l)).slice(0, 12));
  rErrors('enrichment');
};

// ------------------------------------------------------------------ integration, import to report
// file by file: Node's cpSync is not trusted with letters outside ASCII on Windows
const copyFolder = (from, to) => { fs.mkdirSync(to, { recursive: true }); for (const e of fs.readdirSync(from, { withFileTypes: true })) { const [a, b] = [path.join(from, e.name), path.join(to, e.name)]; if (e.isDirectory()) copyFolder(a, b); else fs.copyFileSync(a, b); } };
S.i = async () => {
  const name = VARIANT === 'odd' ? NAMES.odd : 'integration';
  project(name);
  const corpus = path.resolve(L.HERE, '..', '..', 'tests', 'testdata', 'integration', 'corpus');
  await start();
  await page.testid('tile-integration'); await page.testid('btn-start-analysis');
  await page.waitFor("document.getElementById('project_dir')", 30000, 'the setup window'); await sleep(1000);
  fs.mkdirSync(PROJECTS, { recursive: true });
  await page.set('experiment_label', label); await page.set('project_dir', PROJECTS.replace(/\\/g, '/'));
  await page.testid('btn-confirm-setup'); await sleep(8000);
  for (const o of ['lipidomics', 'metabolomics', 'proteomics', 'transcriptomics']) copyFolder(path.join(corpus, o), path.join(BASE, 'integration', o));
  log('files laid out', String(files(path.join(BASE, 'integration')).size), 'of', String(files(corpus).size));
  const T1 = async (x, ms = 900000) => { const from = rlogLines().length; await watchNotes(); await page.testid(x); await sleep(4000); await settle(ms, 5000); return { said: await readNotes(), log: rlogLines().slice(from).filter((l) => /ERROR/.test(l)).slice(0, 6) }; };
  const text = (x) => page.eval(`(()=>{const e=document.querySelector('[data-testid="${x}"]');return e?e.innerText.trim().replace(/\\s+/g,' ').slice(0,700):null})()`);
  const goTo = async (re) => { log('tab', String(await page.eval(`(()=>{const a=Array.from(document.querySelectorAll('[id="integration_workflow-integration_tabs"] a[data-value]')).find(x=>${re}.test(x.innerText));if(!a)return 'none';a.click();return a.getAttribute('data-value')})()`))); await sleep(4000); await settle(300000, 4000); };
  await T1('integration-import-rescan');
  let r = await T1('integration-import-commit'); shot('i-import'); check('integration: import', !r.log.length && /ready/.test(await text('integration-import-omics') || ''), [await text('integration-import-omics'), r]);
  await goTo('/match/i'); r = await T1('integration-alignment-confirm'); shot('i-match'); check('integration: matching', /confirmed at/.test(await text('integration-alignment-confirmed') || ''), [await text('integration-alignment-confirmed'), r]);
  await goTo('/model|train/i'); r = await T1('integration-model-run');
  await page.waitFor("((window.msrDesktop||{}).unsaved||[]).length>0", 240000, 'a trained model').catch((e) => log(e.message)); await settle(300000, 5000);
  shot('i-model'); check('integration: model trained', /factor/i.test(await text('integration-model-result') || ''), [await text('integration-model-run-status'), await text('integration-model-result'), r]);
  await goTo('/result/i'); await sleep(10000); await settle(300000, 6000);
  r = await T1('integration-results-save'); shot('i-results'); check('integration: results saved', /^Saved at/i.test(await text('integration-results-saved') || ''), [await text('integration-results-saved'), r]);
  await goTo('/record/i'); r = await T1('integration-record-save'); shot('i-record');
  const report = [...files(PROJECTS).keys()].filter((p) => /\.(docx|html)$/i.test(p));
  check('integration: record and report', report.length > 0, [await text('integration-record-status'), report.map(inspect), r]);
  onDisk('integration'); rErrors('integration');
  const c = await closeApp('integration'); check('integration: close', c.left.length === 0, c);
};

// ------------------------------------------------------------------ files another program holds (Windows), older files moved aside
async function otherContrast() {
  await goTab('design');
  const b = (x) => `${W}${STEP.design}-builder-${x}`;
  await page.set(b('main_tabs'), 'Contrasts'); await sleep(1000);
  for (let i = 0; i < 4; i++) { await page.eval(`(()=>{const e=document.getElementById('${b('defined_contrasts_display')}');const x=e&&e.querySelector('button');if(x)x.click()})()`); await settle(60000, 1500); }
  const choices = await page.options(b('contrast_group1'));
  const [x, y] = lane.expected_contrasts[0].split('_vs_');
  const match = (v) => choices.find((h) => h.toLowerCase() === v.toLowerCase()) || choices.find((h) => h.toLowerCase().endsWith(`_${v.toLowerCase()}`)) || v;
  await page.select(b('contrast_group1'), [match(y)], false); await page.select(b('contrast_group2'), [match(x)], false);
  await page.clickId(b('add_contrast')); await page.clickId(b('save_results')); await sleep(3000); await settle(300000, 4000);
  if (await page.has(`${W}${STEP.design}-confirm_design_resave`)) { await page.clickId(`${W}${STEP.design}-confirm_design_resave`); await settle(300000, 4000); }
  await page.notes('design saved with the other comparison');
}
const tableFile = (f) => /(^|\/)results\/.*\.(tsv|xlsx|csv)$/i.test(f) && /da_|de_/i.test(f);
S.a = async () => {
  project(`a-${KEY}`);
  await upTo('da', { exportToo: true });
  await toSummary('aside'); await sp('aside', 'copy', 600000);
  await otherContrast();
  if (!(await stepDone('norm')) || isProt()) log('steps after the design save', await screenNow());
  // the DA page with the older results and the new comparison, before the analysis is run again
  await goTab('da'); await sleep(12000);
  const raw = await page.eval("Array.from(document.querySelectorAll('.shiny-output-error')).filter(e=>e.offsetParent&&e.innerText.trim()).map(e=>{e.scrollIntoView({block:'center'});return e.id+': '+e.innerText.trim()})");
  await sleep(800); shot('da-before-the-second-run');
  check('comparison changed, DA page before the next run: no raw error text', raw.length === 0, raw);
  await runDa('second', false);
  await toSummary('aside2');
  const r = await sp('aside2', 'copy', 600000);
  const modal = await page.eval("Array.from(document.querySelectorAll('.modal-body pre')).map(e=>e.innerText).join('\\n')");
  const listed = modal.split('\n').map((l) => l.trim()).filter(Boolean);
  check('Copy lists older files and offers to move them', listed.length > 0, { n: listed.length, first: listed.slice(0, 3), modal: (r.screen || {}).modal });
  if (!listed.length) return;
  const move = '[id$="set_aside_unmade"]';
  const there = () => listed.filter((f) => fs.existsSync(f)).length;
  if (WIN) {
    const one = listed.find((f) => /\.xlsx$/.test(f)) || listed[Math.floor(listed.length / 2)];
    const n = path.resolve(one);
    await held('aside', (f) => path.resolve(path.join(PROJECTS, f)) === n, async () => {
      const m = await press('aside-held', 'move-and-copy', move, 600000);
      const said = JSON.stringify([m.shown, m.screen]);
      check('Move aside with one file open: says so, nothing lost', /close (the|any) program|open in another|could not be moved|no file was moved/i.test(said), { held: path.basename(one), stillThere: there(), of: listed.length, shown: m.shown, modal: (m.screen || {}).modal, status: (m.screen || {}).status, log: m.log });
      const aside = [...files(path.join(BASE, 'scripts')).keys()].filter((p) => /set_aside_before_copy/.test(p));
      check('Move aside refused: each listed file is in one place', aside.filter((p) => !/moved_files/.test(p)).length + there() === listed.length, { aside: aside.map(rel).slice(0, 10), there: there(), listed: listed.length });
    });
    if (!(await page.eval(`!!document.querySelector('${move}')`))) { await page.eval("document.querySelectorAll('.modal.in [data-dismiss], .modal.in [data-bs-dismiss]').forEach(b=>b.click())"); await sleep(1500); await sp('aside3', 'copy', 600000); }
  }
  const m = await press('aside', 'move-and-copy', move, 600000);
  check('Move aside, then copied', there() === 0 && !bad(m).length, { left: there(), shown: m.shown, status: (m.screen || {}).status });
  onDisk('aside'); rErrors('move aside');
};
// t: the comparisons are changed on Design after a finished analysis, and every result view is looked at before the
// analysis is run again: one added, the tested one removed (only the reversed one left), then one of two tested removed.
async function editContrasts(tag, { add = null, removeFirst = false }) {
  await goTab('design');
  const b = (x) => `${W}${STEP.design}-builder-${x}`;
  await page.set(b('main_tabs'), 'Contrasts'); await sleep(1000);
  const lines = () => page.eval(`(()=>{const e=document.getElementById('${b('defined_contrasts_display')}');return e?Array.from(e.querySelectorAll('button')).map(x=>x.parentElement.innerText.replace(/\\s+/g,' ').trim()):[]})()`);
  const before = await lines();
  if (removeFirst) { await page.eval(`document.getElementById('${b('defined_contrasts_display')}').querySelector('button').click()`); await settle(60000, 1500); }
  if (add) {
    const choices = await page.options(b('contrast_group1'));
    const match = (v) => choices.find((h) => h.toLowerCase() === v.toLowerCase()) || choices.find((h) => h.toLowerCase().endsWith(`_${v.toLowerCase()}`)) || v;
    await page.select(b('contrast_group1'), [match(add[0])], false); await page.select(b('contrast_group2'), [match(add[1])], false);
    await page.clickId(b('add_contrast')); await settle(60000, 1500);
  }
  const after = await lines();
  await page.clickId(b('save_results')); await sleep(3000); await settle(300000, 4000);
  if (await page.has(`${W}${STEP.design}-confirm_design_resave`)) { await page.clickId(`${W}${STEP.design}-confirm_design_resave`); await settle(300000, 4000); }
  const want = before.length + (add ? 1 : 0) - (removeFirst ? 1 : 0);
  check(`${tag}: the design holds the changed comparisons (else the test itself failed)`, after.length === want, { before, after });
}
async function resultViews(tag) {
  await goTab('da'); await sleep(8000); await settle(180000);
  const seen = {};
  for (const [name, re] of [['volcano', '/volcano/i'], ['heatmap', '/heat ?map/i'], ['table', '/table/i']]) {
    const tab = await innerTab(re); await sleep(8000); await settle(180000);
    const v = await page.eval(`(()=>{const vis=e=>!!e.offsetParent;const t=e=>e.innerText.replace(/\\s+/g,' ').trim();const s=document.getElementById('${id('da', '')}${name}_contrast');
      const outs=Array.from(document.querySelectorAll('[id^="${W}${STEP.da}-"].shiny-bound-output')).filter(vis);
      const pick=(sel)=>outs.flatMap(o=>Array.from(o.querySelectorAll(sel))).filter(vis).length;
      return {offered:s?Array.from(s.options).map(o=>o.text):null,chosen:s?s.value:null,
        red:outs.filter(o=>o.classList.contains('shiny-output-error')&&t(o)&&!o.classList.contains('shiny-output-error-validation')).map(o=>o.id+': '+t(o).slice(0,200)),
        plain:outs.filter(o=>o.classList.contains('shiny-output-error-validation')).map(o=>o.id+': '+t(o).slice(0,300)),
        images:pick('img'),frames:pick('iframe'),rows:pick('tbody tr'),text:outs.map(t).filter(Boolean).join(' | ').slice(0,600)}})()`);
    shot(`${tag}-${name}`); seen[name] = v;
    check(`${tag}: ${name}: no raw error`, !!tab && v.red.length === 0, { tab, red: v.red });
    check(`${tag}: ${name}: something is drawn, or a plain sentence says why not`, name === 'table' ? v.rows > 0 || v.plain.length > 0 : v.images + v.frames > 0 || v.plain.length > 0, v);
    if (name === 'heatmap') okPress(`${tag}: save heatmap`, await press(tag, 'save-heatmap', '[id$="-save_heatmap"]'));
  }
  log('VIEWS', tag, seen); return seen;
}
S.t = async () => {
  project(`t-${KEY}`);
  await upTo('da', { exportToo: true });
  const [x, y] = lane.expected_contrasts[0].split('_vs_').map((g) => GROUPS[g] || g);
  const tables0 = daTables('t-first');
  await resultViews('0-just-run');
  await editContrasts('1-one-added', { add: [y, x] });
  await resultViews('1-one-added');
  await editContrasts('2-reversed', { removeFirst: true });
  await resultViews('2-reversed');
  const cmp = sameTables(tables0, daTables('t-edited'));
  check('comparisons changed, not run again: the tables on disk are unchanged', cmp.same, cmp);
  await editContrasts('3-both', { add: [x, y] });
  await runDa('both', false);
  await resultViews('3-both-run');
  await editContrasts('4-one-removed', { removeFirst: true });
  await resultViews('4-one-removed');
  await runDa('last', false);
  await resultViews('5-run-again');
  rErrors('changed comparisons');
};
// h: one published file open in another program during Copy, during the report, and during Run DA (Windows).
S.h = async () => {
  project(`h-${KEY}`);
  await upTo('da', { exportToo: true });
  await toSummary('held'); for (const b of ['save', 'copy', 'generate']) okPress(`before: ${b}`, await sp('before', b, 900000));
  const cases = [['published table', (f) => /results_summary\/.*\.xlsx$/i.test(f), 'copy'], ['report', (f) => /report[^/]*\.docx$/i.test(f) && !/backup/i.test(f), 'generate'], ['study_parameters.txt', (f) => /scripts\/.*study_parameters\.txt$/.test(f), 'save']];
  for (const [what, pick, b] of cases) {
    if (b === 'generate') { await toSummary('again'); okPress('report made again after the copy', await sp('again', 'generate', 900000)); } // Copy put the first one into the backup folder
    let once = false;
    await held(what.replace(/\W/g, '-'), (f) => pick(f) && !once && (once = true), async () => {
      await toSummary(`held-${b}`);
      const r = await sp(`held-${b}`, b, 900000);
      check(`${b} while its ${what} is open in another program: says so`, /open in another|close|could not|permission|not (saved|copied|written)/i.test(JSON.stringify([r.shown, r.screen])), { shown: r.shown, status: (r.screen || {}).status, log: r.log });
    });
    okPress(`${b} after the ${what} is closed`, await sp(`released-${b}`, b, 900000));
  }
  let once = false;
  await held('da-table', (f) => tableFile(f) && !once && (once = true), async () => {
    const from = rlogLines().length; await watchNotes(); await runDa('held', false);
    check('Run DA while one of its tables is open: result or a clear message', null, { said: await readNotes(), status: (await screenNow()).status, log: rlogLines().slice(from).filter((l) => /ERROR|WARN/.test(l)).slice(0, 8) });
  });
  await runDa('released', false);
  check('Run DA after the table is closed', daTables('released').length > 0, await screenNow());
  rErrors('files held');
};

// ------------------------------------------------------------------ a renamed sample
S.d = async () => {
  project(`d-${KEY}`);
  cacheFor(); await start(); await step('setup', setup); await step('import', importData); await step('design', design);
  const b = (x) => `${W}${STEP.design}-builder-${x}`;
  await page.set(b('main_tabs'), 'Rename Samples').catch(() => {});
  const old = (await page.options(b('sample_to_rename'))).filter(Boolean)[0];
  const fresh = 'Renamed α-1';
  await page.select(b('sample_to_rename'), [old], false); await page.set(b('new_sample_name'), fresh);
  await watchNotes(); await page.clickId(b('rename_sample')); await settle(60000, 2500);
  check('rename: said', null, { old, fresh, said: await readNotes() });
  await watchNotes(); await page.clickId(b('save_results')); await sleep(3000); await settle(300000, 4000);
  if (await page.has(`${W}${STEP.design}-confirm_design_resave`)) { await page.clickId(`${W}${STEP.design}-confirm_design_resave`); await settle(300000, 4000); }
  shot('d-saved');
  const said = await readNotes();
  const onFile = [...files(path.join(BASE, 'scripts')).keys()].filter((p) => /design_matrix\.tab$/.test(p)).map((p) => fs.readFileSync(p, 'utf8'));
  const name = (onFile.join('\n').match(/Renamed[^\t\n"]*/) || [])[0];
  check('Save Design with a renamed sample', !!name && !said.some((t) => /error|fail/i.test(t)), { inFile: name, said, modal: (await screenNow()).modal });
  await step('qc', qc); await step('norm', normalise); await exportSession('renamed'); await runDa('renamed', false);
  const t = daTables('renamed'); check('renamed sample: DA tables', t.length > 0, t.length);
  const head = [...files(daDir()).keys()].filter((p) => /\.(tsv|csv)$/.test(p)).map((p) => fs.readFileSync(p, 'utf8').split('\n')[0]).filter((l) => /Renamed/.test(l)).length;
  check('renamed sample: the new name is in the results', head > 0, { files: head });
  await toSummary('renamed'); for (const x of ['save', 'copy', 'generate']) okPress(`renamed sample: ${x}`, await sp('renamed', x, 900000));
  await closeApp('renamed'); await startAgain('renamed');
  const l = await loadSession('renamed'); check('renamed sample: session loads', !bad(l.r).length, { asked: l.asked, said: l.r.shown });
  await step('look at design', async () => { await goTab('design'); await sleep(3000); });
  check('renamed sample: the Design page lists the new name', (await page.eval(`(document.getElementById('${b('data_table')}')||{}).innerText||''`)).includes('Renamed'), ''); shot('d-reopened');
  rErrors('rename');
};

// ------------------------------------------------------------------ closing, stopping by force, another project
const clickOnly = (sel) => page.eval(`(()=>{const e=Array.from(document.querySelectorAll(${JSON.stringify(sel)})).find(x=>x.offsetParent)||document.querySelector(${JSON.stringify(sel)});e.click()})()`);
const leftovers = () => L.tree(PROJECTS, 8000).filter((f) => /tmp|temp|partial|pending|\.lock|\.part|staging|incoming|\.new/i.test(f)).slice(0, 40);
// k: the application ended by force n ms after the press of an export; then opened again, loaded, exported and copied.
S.k = async () => {
  project(`k-${KEY}`);
  await upTo('da', { exportToo: true });
  await toSummary('k'); await sp('k', 'save', 300000); await sp('k', 'copy', 600000);
  const good = daTables('before-stop');
  const cases = [['export session', async () => { await goTab('norm'); if (await page.has(nid('norm_qc_tabs'))) await page.set(nid('norm_qc_tabs'), 'Correlation Filtering'); }, T(`${short}-norm-export-session`), 120],
    ['export session', async () => { await goTab('norm'); if (await page.has(nid('norm_qc_tabs'))) await page.set(nid('norm_qc_tabs'), 'Correlation Filtering'); }, T(`${short}-norm-export-session`), 400],
    ['copy', async () => { await toSummary('kc'); }, T(`${short}-summary-copy-publication`), 700], ['run DA', async () => { await goTab('da'); }, T(`${short}-da-run`), 4000]];
  for (const [what, go, sel, ms] of cases) {
    const tag = `${what.replace(/\W/g, '-')}-${ms}`;
    const before = files(PROJECTS); const old = new Set(leftovers());
    await go(); await settle(300000, 3000); await clickOnly(sel); await sleep(ms);
    const busy = await page.eval("({busy:document.documentElement.classList.contains('shiny-busy'),running:Object.keys((window.msrDesktop||{}).running||{})})").catch((e) => e.message);
    L.killAll(); await sleep(4000);
    const changedFiles = [...files(PROJECTS)].filter(([p, v]) => before.get(p) !== v).map(([p]) => rel(p));
    const empty = [...files(PROJECTS)].filter(([p, v]) => /^0:/.test(v) && !before.has(p)).map(([p]) => rel(p));
    check(`stopped by force during ${tag}: what is left`, null, { busy, changed: changedFiles.length, newTemporary: leftovers().filter((f) => !old.has(f)), emptyNew: empty.slice(0, 10), rLeft: L.shortProcs() });
    L.saveAppLogs(`killed-${tag}`);
    await startAgain(tag);
    const l = await loadSession(tag);
    check(`stopped by force during ${tag}: the exported session still loads`, !l.r.result && !bad(l.r).length, { asked: l.asked, said: l.r.shown, log: l.r.log });
    shot(`k-${tag}-loaded`);
    await runDa(tag, false);
    const cmp = sameTables(good, daTables(tag)); check(`stopped by force during ${tag}: DA tables as before`, cmp.same, cmp);
    await toSummary(tag); okPress(`stopped by force during ${tag}: copy`, await sp(tag, 'copy', 600000));
    okPress(`stopped by force during ${tag}: export again`, await exportSession(tag));
    log('left after a complete round', leftovers());
  }
  rErrors('after forced stops');
};
// c: File > Quit's key and the window's button during a step: the question, "keep open", then "stop and close"; another project.
S.c = async () => {
  project(`c-${KEY}`);
  await upTo('norm');
  const running = async () => { await goTab('norm'); await clickOnly(`[data-testid="${short}-norm-run"]`); await sleep(2500); return page.eval("({busy:document.documentElement.classList.contains('shiny-busy'),running:Object.keys((window.msrDesktop||{}).running||{})})").catch((e) => e.message); };
  for (const how of ['button', 'keys']) {
    const was = await running(); const n = events('close-question').length;
    if (how === 'keys') { L.focusApp(); await sleep(300); key(WIN ? 'f4' : 'ctrlq'); } else L.closeWindow();
    await sleep(4500); const q = events('close-question').slice(n).map((e) => e.message);
    await answer(`c-${how}`, 0); // Keep MultiScholaR open
    await settle(600000, 5000); shot(`c-${how}-kept`);
    check(`closing by ${how} during a step: asked, kept open, the step finished`, q.length === 1 && L.procs().length > 0 && !(await readNotes().then((x) => JSON.stringify(x))).includes('error'), { was, asked: q, normDone: await state(`[data-testid="${short}-norm-run"]`) });
  }
  // another project
  await page.eval("(()=>{const a=document.querySelector('a[data-value=\"home\"]');if(a)a.click()})()"); await sleep(3000);
  await page.testid('btn-start-analysis'); await sleep(3000); shot('c-other-project');
  const asked = await page.eval("Array.from(document.querySelectorAll('.modal.in .modal-content')).map(e=>e.innerText)");
  check('question before another project', asked.some((x) => /Start another project\?/.test(x)), asked);
  const boxes = events('box').length;
  await clickOnly(T('btn-start-other-project')); await sleep(12000);
  const more = events('box').slice(boxes).map((e) => e.message); if (more.length) await answer('c-other', 1);
  page = await L.ready(); await sleep(3000); shot('c-fresh');
  check('another project: a fresh start page', await page.eval("!!document.querySelector('[data-testid=\"btn-start-analysis\"]')&&!document.querySelector('[data-testid$=\"-tab-import\"],[data-testid$=\"-tab-setup\"]')"), { boxes: more });
  project(`c-${KEY}-2`, 'second'); cacheFor();
  await step('second setup', setup); await step('second import', importData);
  check('another project: import works', await page.eval(`!!document.querySelector('[id="${TABSET}"]')`), await screenNow());
  // stop the step and close
  await step('design', design); await step('qc', qc);
  const was = await running();
  const c = await closeApp('c-stop'); check('closing during a step: asked, stopped, nothing left', c.asked.length === 1 && c.left.length === 0, { was, ...c });
  await startAgain('after-close'); check('the project opens after a stopped step', true, (await screenNow()).notices); rErrors('closing');
};

// Lipid and metabolite tables of 80 rows (the committed ones have three to ten): random numbers, every fourth row up in KO,
// some names with Greek letters and marks that figures and files have to keep.
const GREEK = ['α-Tocopherol', 'β-Carotene', 'γ-Aminobutyric acid', 'δ-Valerolactam', 'Δ9-THC', 'ω-3 arachidonic acid', "5'-AMP (β)", 'N,N-Dimethyl-µ-glycine'];
function wide() {
  if (!['lipidomics', 'metabolomics'].includes(omic)) return;
  let seed = 90210; const rnd = () => { seed = (seed * 48271) % 2147483647; return seed / 2147483647; };
  const nor = () => Math.sqrt(-2 * Math.log(rnd())) * Math.cos(2 * Math.PI * rnd());
  const dir = path.join(L.WORK, 'wide'); fs.mkdirSync(dir, { recursive: true });
  for (const [k, f] of [lane.seed_file, lane.assay2_file].filter(Boolean).entries()) {
    const head = fs.readFileSync(path.join(E2E, lane.fixture_dir, f), 'utf8').split(/\r?\n/)[0].split('\t');
    const out = [head.join('\t')];
    for (let i = 0; i < 80; i++) {
      const lipid = omic === 'lipidomics'; const cls = ['PC', 'PE', 'SM', 'TG'][i % 4]; const base = 14 + 3 * rnd();
      const name = i < GREEK.length ? GREEK[i] : lipid ? `${cls} ${30 + (i % 12)}:${Math.floor(i / 12)}` : `Compound ${k + 1}-${i}`;
      const v = { LipidName: name, LipidClass: cls, FattyAcid: '16:0/18:1', IonType: '[M+H]+', BaseRt: (2 + i / 10).toFixed(2), CalcMz: (600 + i * 1.01).toFixed(3), Grade: 'A', 'Feature.Name': name, 'm.z': (100 + i * 3.017).toFixed(4), 'Retention.Time': (1 + i / 12).toFixed(2), Adduct: '[M+H]+' };
      out.push(head.map((h) => (h in v ? v[h] : (2 ** (base + 0.2 * nor() + (/^KO/.test(h) && i % 4 === 0 ? 1.5 : 0))).toFixed(1))).join('\t'));
    }
    DATA[f] = path.join(dir, f); fs.writeFileSync(DATA[f], `${out.join('\n')}\n`);
  }
}
// Greek letters in every PDF of the project: the text layer read back.
function pdfLetters() {
  const tool = WIN ? 'C:\\Program Files\\Git\\mingw64\\bin\\pdftotext.exe' : 'pdftotext';
  const pdfs = [...files(PROJECTS).keys()].filter((p) => /\.pdf$/i.test(p) && !/set_aside|workflow-export/.test(p));
  const rows = pdfs.map((p) => { const copy = path.join(L.WORK, 'read.pdf'); fs.copyFileSync(p, copy); const text = L.sh(tool, ['-enc', 'UTF-8', copy, '-'], { quiet: true, timeout: 60000 }); return { file: rel(p), chars: text.length, greek: [...new Set(text.match(/[α-ωΔµ]/g) || [])].join(''), dotted: (text.match(/\.\.-(Tocopherol|Carotene)|\.-(Tocopherol|Carotene)/g) || []).length, names: (text.match(/Tocopherol|Carotene/g) || []).length }; });
  const named = rows.filter((r) => r.names);
  if (WIN) pdfs.filter((p) => !/results_summary/.test(p) && /olcano|eatmap/.test(p) && fs.statSync(p).size < 400000).slice(0, 6).forEach((p, i) => fs.copyFileSync(p, path.join(L.OUT, `fig-${i}-${path.basename(p)}`))); // small synthetic figures, read elsewhere
  check('Greek letters in PDF figures', named.length ? named.every((r) => r.greek && !r.dotted) : null, { tool: !WIN || fs.existsSync(tool), pdfs: rows.length, withText: rows.filter((r) => r.chars > 5).length, withNames: named.slice(0, 12), some: rows.filter((r) => /olcano|eatmap/.test(r.file)).slice(0, 4) });
}

// ------------------------------------------------------------------ the system's file and folder windows
async function chooseIn(tag, buttonSelector, target) {
  const n = events('choose-path').length;
  const known = new Set(L.windows().map((w) => w.id));
  await page.realClick(buttonSelector); await sleep(5000); shot(`f-${tag}-window`);
  const w = L.windows().find((x) => !known.has(x.id) && x.w > 300);
  if (WIN) { L.sh('pwsh', ['-NoProfile', '-Command', 'Set-Clipboard -Value $env:UX_CLIP'], { env: { ...process.env, UX_CLIP: target } }); await sleep(500); key('paste'); } else {
    if (w) L.sh('wmctrl', ['-i', '-a', w.id]);
    L.xdo('key', '--clearmodifiers', 'ctrl+l'); await sleep(700); L.xdo('type', '--delay', '60', target);
  }
  await sleep(1500); shot(`f-${tag}-typed`);
  // GTK's window does not take the automated Return key: its Open button is pressed with the mouse
  if (!WIN && w) { const d = L.windows().find((x) => x.id === w.id) || w; L.xdo('mousemove', String(d.x + d.w - 42), String(d.y + d.h - 44)); L.xdo('click', '1'); } else key('enter');
  await sleep(3000);
  if (L.windows().some((x) => w && x.id === w.id)) { key('enter'); await sleep(2500); }
  const still = w && L.windows().some((x) => x.id === w.id);
  if (still) { shot(`f-${tag}-still-open`); key('esc'); await sleep(1500); }
  return { title: w && w.title, outcome: events('choose-path').slice(n).map((e) => e.outcome), stillOpen: !!still };
}
S.f = async () => {
  const folder = path.join(L.WORK, 'choose', NAMES.odd.replace('É', 'é')); // xdotool types a small é for É
  fs.mkdirSync(folder, { recursive: true });
  laneInto(folder); project('chooser');
  await start();
  await tile(); await page.set('experiment_label', LABEL);
  const btn = await page.eval("(()=>{const b=Array.from(document.querySelectorAll('.modal.in button.shinyDirectories, .modal.in button.shinyFiles')).find(e=>e.offsetParent);return b?b.id:null})()");
  log('folder button', btn);
  if (btn) {
    const r = await chooseIn('folder', I(btn), folder);
    const box = await page.eval("document.getElementById('project_dir').value");
    check('folder window: the chosen folder fills the box', box.replace(/\\/g, '/').normalize('NFC') === folder.replace(/\\/g, '/').normalize('NFC'), { ...r, box });
  } else check('folder window: button', false, await page.eval("document.querySelector('.modal.in').innerText.slice(0,500)"));
  await page.set('project_dir', path.join(folder, 'projects').replace(/\\/g, '/')); fs.mkdirSync(path.join(folder, 'projects'));
  await page.testid('btn-confirm-setup'); await sleep(8000); await settle(120000);
  for (const [name, f, input] of [['search', lane.seed_file, 'search_results_typed'], ['fasta', lane.fasta_file, 'fasta_file_typed']]) {
    const bid = await page.eval(`(()=>{const b=Array.from(document.querySelectorAll('button.shinyFiles')).find(e=>e.offsetParent&&/${name}/.test(e.id));return b?b.id:null})()`);
    if (!bid) { check(`file window ${name}: button`, false, ''); continue; }
    const target = path.join(folder, f);
    const r = await chooseIn(name, I(bid), target); await settle(60000, 2500);
    const box = await page.eval(`document.getElementById('${id('import', input)}').value`);
    check(`file window ${name}: the chosen file fills the box`, box.replace(/\\/g, '/').normalize('NFC') === target.replace(/\\/g, '/').normalize('NFC'), { ...r, box });
  }
  await page.testid(`${short}-import-process`); await sleep(4000); await settle(600000, 4000); shot('f-imported');
  check('import of the files chosen in the window', !(await readNotes().then((x) => JSON.stringify(x))).match(/error/i) && await stepDone('design'), (await screenNow()).notices);
  rErrors('file windows');
};

// ------------------------------------------------------------------ what is in the bundle
S.b = async () => {
  const script = path.join(L.WORK, 'packages.R'); // a file: Windows' command line loses the quotes
  fs.writeFileSync(script, 'p<-installed.packages()[,c("Package","Version")];write.table(p,commandArgs(TRUE)[1],sep="\\t",quote=FALSE,row.names=FALSE);cat("gprofiler2",as.character(packageVersion("gprofiler2")),packageVersion("gprofiler2")>="0.2.3","|",R.version.string,"|cairo",capabilities("cairo"),"|locale",Sys.getlocale("LC_CTYPE"),"|",as.character(packageVersion("MultiScholaR")))');
  const out = L.sh(RSCRIPT, ['--vanilla', script, path.join(L.OUT, 'packages.tsv')], { timeout: 120000 });
  check('gprofiler2 at least 0.2.3 in the bundle', /gprofiler2 \S+ TRUE/.test(out), out);
  const want = ['clusterProfiler', 'gprofiler2', 'openxlsx', 'readxl', 'Glimma', 'limma', 'edgeR', 'fastduckdb', 'duckdb', 'shinyFiles', 'rmarkdown', 'officer', 'flextable', 'limpa'];
  const have = fs.existsSync(path.join(L.OUT, 'packages.tsv')) ? fs.readFileSync(path.join(L.OUT, 'packages.tsv'), 'utf8').split(/\r?\n/).map((l) => l.split('\t')[0]) : [];
  check('packages the routes need are in the bundle', want.every((p) => have.includes(p)), want.filter((p) => !have.includes(p)));
};

// g: the S4 file made again and again in one session (G6-16: the engine crashed once on Windows, limpa).
S.g = async () => {
  project(`g-${KEY}`);
  await upTo('norm');
  const times = Number(VARIANT) || 15; const sizes = []; let done = 0;
  for (let i = 1; i <= times; i++) {
    const r = await s4(`round${i}`);
    const dead = events('r-exited-unexpectedly');
    sizes.push((r.changed || []).map((x) => x.bytes)[0] || r.result || 0);
    if (dead.length) { check(`S4 export number ${i}: the engine is alive`, false, dead); break; }
    if ((r.stashed || []).length === 1) done += 1;
  }
  if (WIN) log('WINDOWS CRASH RECORDS', L.sh('pwsh', ['-NoProfile', '-Command', "Get-WinEvent -FilterHashtable @{LogName='Application';ProviderName='Application Error','Windows Error Reporting'} -MaxEvents 10 -ErrorAction SilentlyContinue | ForEach-Object { $_.TimeCreated.ToString('o') + ' ' + ($_.Message -replace '\\s+',' ') }"], { quiet: true }));
  check(`S4 export ${times} times in one session`, done === times, { done, sizes });
  rErrors('repeated S4 export');
};

// v: Save All's question left open for 45 s.
S.v = async () => { project(`v-${KEY}`); await upTo('da', { exportToo: true }); await saveAll(45000); rErrors('question left open'); };

// x: the shell itself. Window size and theme after a restart; engine stopped; page stopped; page not answering; a start while closing.
const mains = () => L.shortProcs().filter((p) => p.kind === 'main' && !/crashpad|chrome_/i.test(p.name));
const waitUntil = async (f, ms) => { const end = Date.now() + ms; for (;;) { const v = await f(); if (v) return v; if (Date.now() > end) return v; await sleep(500); } };
const again = async () => { await waitUntil(async () => !(await L.Page.targets()).length, 20000); page = await L.ready(180000); };
const boxesNow = (from) => events('box').slice(from).map((e) => `${e.title}: ${e.message}`);
S.x = async () => {
  project(`x-${KEY}`); cacheFor(); await start();
  // size and theme
  const theme = () => page.eval("({cookie:(document.cookie.match(/msrDarkMode=(\\w+)/)||[])[1]||null,body:getComputedStyle(document.body).backgroundColor,cls:document.body.className})");
  const size = () => page.eval('[window.outerWidth,window.outerHeight]');
  const t0 = await theme();
  await page.eval("(()=>{const e=document.getElementById('dark_mode_toggle');if(e)e.click();return e&&e.outerHTML.slice(0,200)})()").then((x) => log('theme control', String(x)));
  await sleep(1500);
  const w = L.appWindow();
  if (WIN) L.ps('size', w.id, '1130x710'); else L.sh('wmctrl', ['-i', '-r', w.id, '-e', '0,40,40,1130,710']);
  await sleep(2000);
  const before = { size: await size(), theme: await theme() };
  await closeApp('x-size'); await start();
  const after = { size: await size(), theme: await theme() }; shot('x-after-restart');
  check('window size kept after a restart', Math.abs(before.size[0] - after.size[0]) < 12 && Math.abs(before.size[1] - after.size[1]) < 45, { before: before.size, after: after.size });
  check('theme kept after a restart', before.theme.cookie !== null && before.theme.body !== t0.body && before.theme.body === after.theme.body, { t0, before: before.theme, after: after.theme });
  // engine stopped: box, Restart
  let n = events('box').length;
  await step('setup', setup); await step('import', importData);
  const engine = L.rProcs().filter((p) => /entry\.R/.test(p.cmd));
  for (const p of engine) L.kill(p.pid);
  await waitUntil(() => events('box').length > n, 30000);
  await sleep(1500);
  check('engine stopped: one box', boxesNow(n).length === 1 && /engine stopped/.test(boxesNow(n)[0]), { boxes: boxesNow(n), killed: engine.length });
  await answer('x-engine', 0);
  let ok = true; try { await again(); } catch (e) { ok = e.message; }
  await sleep(3000); shot('x-engine-restarted');
  check('engine stopped: Restart brings an empty application', ok === true && mains().length === 1, { ok, procs: L.shortProcs() });
  // page stopped: box, Close
  n = events('box').length;
  for (const p of L.rendererProcs()) L.kill(p.pid);
  await waitUntil(() => events('box').length > n, 30000); await sleep(1500);
  check('page stopped: one box', boxesNow(n).length === 1 && /page stopped working/.test(boxesNow(n)[0]), boxesNow(n));
  await answer('x-page', 1); await waitUntil(() => !L.procs().length, 40000);
  check('page stopped: Close ends everything', L.procs().length === 0, L.shortProcs()); L.killAll();
  // not answering: the box comes and goes by itself; then Restart
  await start(); n = events('box').length;
  const hang = (ms) => page.eval(`setTimeout(()=>{const e=Date.now()+${ms};while(Date.now()<e);},200)&&1`);
  await hang(75000);
  await waitUntil(() => events('box').length > n, 60000); await sleep(1500); shot('x-hang-box');
  check('page busy for 75 s: the "not answering" box', boxesNow(n).length === 1 && /not answering/.test(boxesNow(n)[0]), boxesNow(n));
  const shown = L.windows().length; await sleep(50000); shot('x-hang-over');
  check('page answers again: the box is gone, the page works', L.windows().length < shown && await page.eval('1+1').catch(() => 0) === 2, { shown, now: L.windows().map((x) => x.title) });
  n = events('box').length; await hang(120000);
  await waitUntil(() => events('box').length > n, 60000); await answer('x-hang', 2);
  ok = true; try { await again(); } catch (e) { ok = e.message; }
  shot('x-hang-restarted'); check('not answering: Restart works', ok === true && mains().length === 1, { ok, procs: L.shortProcs() });
  // a start while the application is closing
  for (const wait of [0, 300, 1000]) {
    L.closeWindow(); await sleep(wait); L.launch();
    await sleep(15000); ok = true; try { page = await L.ready(120000); } catch (e) { ok = e.message; }
    shot(`x-start-while-closing-${wait}`);
    check(`started ${wait} ms after closing: one application opens`, ok === true && mains().length === 1, { ok, procs: L.shortProcs() });
    if (ok !== true) { L.killAll(); await sleep(2000); await start(); }
  }
  await closeApp('x-end');
};

// o: File > "Open results folder", Help > About and How to cite (branch ux-fix2-later-desktop-1228, b0cc86e2).
const MENU_AT = WIN ? { file: 22, help: 125, y: 42 } : { file: 16, help: 137, y: 13 };
async function menuItem(tag, menu, item) { // item: 1 for the first
  L.focusApp(); await sleep(800);
  const at = await page.eval('[screenX, screenY]'); const x = at[0] + MENU_AT[menu]; const y = at[1] + MENU_AT.y;
  if (WIN) L.ps('lclick', x, y); else { L.xdo('mousemove', String(x), String(y)); L.xdo('click', '1'); }
  await sleep(900); shot(`o-${tag}-menu`);
  for (let i = 0; i < item; i++) { key('down'); await sleep(250); }
  key('enter');
}
const OPENED = path.join(L.WORK, 'opened-folders.txt');
function folderHandler() { // Linux runners have no file manager: this one writes down what it is asked to open
  if (WIN) return;
  const dir = path.join(process.env.XDG_DATA_HOME || path.join(HOME, '.local/share'), 'applications'); fs.mkdirSync(dir, { recursive: true });
  const script = path.join(L.WORK, 'note-folder.sh');
  fs.writeFileSync(script, `#!/bin/sh\nprintf '%s\\n' "$1" >> '${OPENED}'\n`, { mode: 0o755 });
  fs.writeFileSync(path.join(dir, 'ux-note-folder.desktop'), `[Desktop Entry]\nType=Application\nName=Note folder\nExec=${script} %f\nMimeType=inode/directory;\n`);
  L.sh('xdg-mime', ['default', 'ux-note-folder.desktop', 'inode/directory']);
  log('folder handler', L.sh('xdg-mime', ['query', 'default', 'inode/directory']));
}
const openedFolders = () => {
  if (!WIN) return fs.existsSync(OPENED) ? fs.readFileSync(OPENED, 'utf8').split('\n').filter(Boolean) : [];
  const out = L.sh('pwsh', ['-NoProfile', '-Command', "[Console]::OutputEncoding=[Text.Encoding]::UTF8;(New-Object -ComObject Shell.Application).Windows() | ForEach-Object { $_.Document.Folder.Self.Path }"], { quiet: true });
  return out.split(/\r?\n/).filter(Boolean);
};
const closeFolders = () => { if (WIN) L.sh('pwsh', ['-NoProfile', '-Command', '(New-Object -ComObject Shell.Application).Windows() | ForEach-Object { $_.Quit() }'], { quiet: true }); else fs.rmSync(OPENED, { force: true }); };
async function openResults(name, want, how = 'menu') {
  closeFolders(); await sleep(1000);
  const b = events('box').length; const e = events('open-results-folder').length;
  if (how === 'menu') await menuItem(name.replace(/\W+/g, '-'), 'file', 1); else await page.eval('window.msrShell.openResultsFolder().catch(()=>0)&&1');
  await sleep(7000); shot(`o-${name.replace(/\W+/g, '-')}`);
  const box = boxesNow(b); const said = events('open-results-folder').slice(e); const got = openedFolders();
  const same = (a) => path.normalize(a).replace(/[\\/]+$/, '') === path.normalize(want.dir || '').replace(/[\\/]+$/, '');
  check(`Open results folder: ${name}`, want.dir ? got.length === 1 && got.every(same) && !box.length && said.length === 1 && said[0].opened === true : box.length === 1 && want.box.test(box[0]) && !got.length, { event: said, opened: got, box, expected: want.dir || String(want.box) });
  if (box.length) await answer(`o-${name.replace(/\W+/g, '-')}`, 0);
  if (WIN) { closeFolders(); await sleep(1000); }
}
S.o = async () => {
  const [name] = VARIANT.split('.');
  folderHandler(); project(path.join('p', NAMES[name] || KEY)); cacheFor();
  await start();
  check('window.msrShell holds two functions', await page.eval("Object.keys(window.msrShell||{}).sort().join()") === 'choosePath,openResultsFolder', await page.eval('Object.keys(window.msrShell||{})'));
  const none = /No project is open yet/;
  await openResults('before a project', { box: none });
  let n = events('box').length; await menuItem('about-early', 'help', 1); await sleep(2500); shot('o-about-early');
  check('About before a project', boxesNow(n).length === 1, boxesNow(n)); await answer('o-about-early', 0);
  await step('setup', setup);
  await openResults('after Continue', { dir: BASE });
  await openResults('after Continue, asked by the page', { dir: BASE }, 'page');
  for (const [tag, item] of [['about', 1], ['cite', 2]]) {
    n = events('box').length;
    if (WIN) L.sh('pwsh', ['-NoProfile', '-Command', "Set-Clipboard -Value 'empty'"]);
    await menuItem(tag, 'help', item); await sleep(2500);
    const box = boxesNow(n); await answer(`o-${tag}`, 1); // Copy
    const copied = WIN ? L.sh('pwsh', ['-NoProfile', '-Command', '[Console]::OutputEncoding=[Text.Encoding]::UTF8;Get-Clipboard -Raw']) : null;
    check(`Help: ${tag}`, box.length === 1 && (copied === null || /MultiScholaR/.test(copied)), { box, copied });
  }
  await page.eval('location.reload()').catch(() => {}); await sleep(8000); page = await L.ready();
  log('after a reload', await screenNow()); shot('o-reloaded');
  check('Open results folder after a reload: see the picture', null, '');
  await openResults('after a reload', { box: none });
  // the folder renamed away: a new project in the same window, then its folder moved
  await step('setup again', setup);
  await openResults('after a reload and Continue', { dir: BASE });
  if (WIN) { closeFolders(); await sleep(2000); }
  let moved = true; try { fs.renameSync(BASE, `${BASE}-moved`); } catch (e) { moved = e.code; }
  log('folder renamed away', String(moved));
  if (moved === true) {
    await openResults('folder renamed away', { box: /not there any more/ });
    fs.mkdirSync(BASE, { recursive: true });
  }
  rErrors('results folder');
};

// y: install.sh (Linux): too little room before the start; the disk filling up while it copies, without and with an earlier copy.
S.y = async () => {
  if (WIN) return check('install.sh', null, 'Linux only');
  const { spawnSync } = require('child_process');
  const run = (cmd, args, env = {}) => { const r = spawnSync(cmd, args, { encoding: 'utf8', timeout: 600000, env: { ...process.env, ...env } }); log('$', path.basename(cmd), args.join(' ').slice(0, 200), String(r.status)); return { status: r.status, out: r.stdout.trim(), err: r.stderr.trim() }; };
  const from = path.join(L.WORK, 'unpacked'); fs.mkdirSync(from, { recursive: true }); run('tar', ['-C', from, '-xzf', process.env.UX_ARCHIVE]);
  const src = path.join(from, fs.readdirSync(from)[0]); const mb = Number(run('du', ['-sm', src]).out.split(/\s/)[0]);
  const mount = (dir, size) => { fs.mkdirSync(dir, { recursive: true }); return run('sudo', ['mount', '-t', 'tmpfs', '-o', `size=${size}m,uid=${process.getuid()},gid=${process.getgid()}`, 'tmpfs', dir]); };
  const what = (dir) => L.tree(dir, 100000).filter((f) => !/^fill/.test(f));
  const top = (dir) => run('find', [dir, '-maxdepth', '3', '-not', '-name', 'fill']).out.split('\n').slice(1).map((f) => f.slice(dir.length));
  let dir = path.join(L.WORK, 'small'); mount(dir, 500);
  let r = run(path.join(src, 'install.sh'), [], { XDG_DATA_HOME: dir });
  check('install.sh with too little room: refused, nothing left', r.status !== 0 && !what(dir).length, { status: r.status, err: r.err, left: top(dir) }); run('sudo', ['umount', dir]);
  // enough at the start, then another program fills the disk
  const need = Number((/needs ([\d.]+) GB/.exec(r.err) || [])[1] || 2.1) * 1024 + 130; // just enough for the check at the start
  dir = path.join(L.WORK, 'filling'); mount(dir, Math.round(need));
  const filler = () => spawn('bash', ['-c', `while [ ! -d ${dir}/multischolar/*.partial/app ]; do sleep 0.05; done; dd if=/dev/zero of=${dir}/fill bs=1M`], { stdio: 'ignore' });
  let f = filler(); r = run(path.join(src, 'install.sh'), [], { XDG_DATA_HOME: dir }); f.kill();
  check('install.sh while the disk fills up: one message, nothing half-installed', r.status !== 0 && !what(dir).length && r.err.split('\n').length <= 4, { status: r.status, err: r.err, left: top(dir) });
  fs.rmSync(path.join(dir, 'fill'), { force: true });
  r = run(path.join(src, 'install.sh'), [], { XDG_DATA_HOME: dir }); check('install.sh after room was made', r.status === 0, { status: r.status, err: r.err });
  run('sudo', ['mount', '-o', `remount,size=${mb + Math.round(need)}m`, dir]);
  const was = what(dir).join('\n'); f = filler(); r = run(path.join(src, 'install.sh'), [], { XDG_DATA_HOME: dir }); f.kill();
  check('install.sh over an earlier copy while the disk fills up: the earlier copy is as it was', r.status !== 0 && what(dir).join('\n') === was, { status: r.status, err: r.err, left: top(dir) });
  run('sudo', ['umount', dir]); fs.rmSync(from, { recursive: true, force: true });
};

// w: the saved session of another project, chosen from its folder: the question about the other project (both kinds of folder name).
S.w = async () => {
  const src = [];
  for (const n of ['space', 'odd']) {
    project(path.join('w', NAMES[n]), `first ${n}`); await upTo('norm'); await exportSession(n);
    const f = [...files(path.join(BASE, 'scripts')).keys()].filter((p) => /filtered_session.*\.(tar|rds)$/.test(p)).sort().pop();
    src.push([n, f]); log('session file', String(f)); await closeApp(`w-${n}`);
  }
  for (const [n, f] of src) {
    project(path.join('w', 'second'), `second ${n}`); cacheFor(); await start(); await step('setup', setup); await step('import', importData); await step('design', design);
    await step('tab', async () => { await goTab('da'); });
    const box = `${W}${STEP.da}-session_archive_typed`;
    if (!(await page.has(box))) { log('no box for another file'); check(`session of another project (folder "${NAMES[n]}")`, null, 'no box for a session file on this page'); await closeApp('w'); continue; }
    await page.set(box, f.replace(/\\/g, '/')); await settle(60000, 2500);
    const r = await press(`other-${n}`, 'load-session', T(`${short}-da-load-session`), 300000);
    const asked = (r.screen && r.screen.modal) || [];
    check(`session of another project, folder "${NAMES[n]}": asks or refuses, and names the project`, [...asked, ...(r.shown || [])].some((m) => m.includes(`first ${n}`)), { asked, said: r.shown, log: r.log });
    if (asked.length) rErrors(`session of another project ${n}`); // a refusal is itself logged as an error await closeApp(`w-second-${n}`);
  }
};

// z: when the "not answering" box may come (branch ux-fix2-later-desktop-1228, df0e3821).
S.z = async () => {
  project(`z-${KEY}`); await start(); await step('setup', setup);
  const late = (n) => boxesNow(n).filter((b) => /not answering/.test(b));
  const raise = { confirm: "window.__said=confirm('Test question')", alert: "alert('Test message');window.__said=true",
    'confirm in a frame': "(()=>{const f=document.createElement('iframe');f.srcdoc='<p>frame</p>';f.onload=()=>{window.__said=f.contentWindow.confirm('Test question')};document.body.appendChild(f)})()" };
  for (const [kind, code] of Object.entries(raise)) {
    const n = events('box').length; const d = events('page-dialog').length; const name = kind.replace(/ /g, '-');
    await page.eval(`(()=>{window.__said=null;setTimeout(()=>{${code}},300)})()`);
    await sleep(5000); shot(`z-${name}-open`); await sleep(88000); shot(`z-${name}-after-90-s`);
    const box = late(n); const seen = events('page-dialog').slice(d).map((e) => e.open);
    if (box.length) await answer(`z-${name}-late`, 0);
    key('enter'); await sleep(4000); shot(`z-${name}-answered`);
    const said = await page.eval('window.__said', 5000).catch((e) => e.message);
    check(`${kind} left open for 90 s: no "not answering" box`, box.length === 0, box);
    check(`${kind}: page-dialog open and closed in the shell's log`, JSON.stringify(events('page-dialog').slice(d).map((e) => e.open)) === '[true,false]', { whileOpen: seen, after: events('page-dialog').slice(d).map((e) => e.open), failed: events('page-dialog-watch-failed') });
    check(`${kind}: Enter answers it, the page goes on`, said === true, String(said));
    if (said !== true) { L.killAll(); await sleep(2000); await start(); await step('setup', setup); }
  }
  const hang = (ms) => page.eval(`setTimeout(()=>{const e=Date.now()+${ms};while(Date.now()<e);},200)&&1`);
  const folder = events('r-started').map((e) => e.runFolder).pop();
  const steps = path.join(folder, 'running-steps.json'); const kept = fs.existsSync(steps) ? fs.readFileSync(steps, 'utf8') : null;
  // a step running beside the engine (its record written by this test), then the engine itself without time to answer (held)
  fs.writeFileSync(steps, '{"running":1}');
  let n = events('box').length; await hang(60000); await sleep(66000);
  check('page busy for 60 s while a step runs (simulated record): no box', late(n).length === 0, late(n)); if (late(n).length) await answer('z-step', 0);
  if (kept === null) fs.rmSync(steps, { force: true }); else fs.writeFileSync(steps, kept);
  const engine = L.rProcs().filter((p) => /entry\.R/.test(p.cmd)).map((p) => p.pid);
  n = events('box').length; engine.forEach(L.suspend); await hang(60000); await sleep(66000);
  check('page busy for 60 s while the engine cannot answer (held): no box', late(n).length === 0, { boxes: late(n), engine }); engine.forEach(L.resume);
  if (late(n).length) await answer('z-engine', 0);
  await sleep(8000); await settle(60000);
  // a real hang; Enter presses the default button, which must be Wait
  n = events('box').length; await hang(75000); await waitUntil(() => late(n).length > 0, 60000); await sleep(1500); shot('z-hang');
  check('page busy for 75 s with nothing else going on: the box', late(n).length === 1, boxesNow(n));
  const ended = events('end').length; key('enter'); await sleep(60000); shot('z-hang-over');
  check('Enter in that box waits: the page goes on, nothing is lost', events('end').length === ended && await page.eval('1+1', 5000).catch(() => 0) === 2, { mains: mains().length });
  // the whole application held for 90 s, as in a computer's sleep (without the system's resume message)
  n = events('box').length; const all = L.procs().map((p) => p.pid); all.forEach(L.suspend); await sleep(90000); all.reverse().forEach(L.resume); await sleep(20000); shot('z-after-sleep');
  check('application held for 90 s and let go: no box', late(n).length === 0, boxesNow(n)); if (late(n).length) await answer('z-sleep', 0);
  await closeApp('z');
  // the shell's own lifecycle test with the forced faults
  const { spawnSync } = require('child_process');
  const r = spawnSync('node', [path.join(process.env.GITHUB_WORKSPACE, 'packaging', 'electron', 'lifecycle-test.js'), 'installed-app test', L.EXE, L.APPDIR, '--expect-launcher', 'process', '--expect-test-features', 'off', '--fault-cases'], { encoding: 'utf8', timeout: 1500000, cwd: process.env.GITHUB_WORKSPACE, maxBuffer: 32 * 1024 * 1024 });
  const out = `${r.stdout || ''}${r.stderr || ''}`; fs.writeFileSync(path.join(L.OUT, 'lifecycle.txt'), out);
  check('lifecycle-test.js --fault-cases', r.status === 0, { status: r.status, bad: out.split('\n').filter((l) => /FAIL|not ok|NOT VERIFIED/.test(l)).slice(0, 12), cases: out.split('\n').filter((l) => /case [46]/.test(l)).slice(0, 12) });
};

// The shell's record of the running steps, written to the log each time it changes, in every scenario.
const stepsNow = () => { const f = events('r-started').map((e) => e.runFolder).pop(); try { return f ? fs.readFileSync(path.join(f, 'running-steps.json'), 'utf8').trim() : 'no run folder'; } catch (e) { return 'no file'; } };
let stepsLast = '';
setInterval(() => { try { const now = stepsNow(); if (now !== stepsLast) { stepsLast = now; log('RUNNING STEPS', now); } } catch (e) { /* no log folder yet */ } }, 2000).unref();
const freeze = (ms) => page.eval(`setTimeout(()=>{const e=Date.now()+${ms};while(Date.now()<e);},200)&&1`);
const lateBoxes = (n) => boxesNow(n).filter((b) => /not answering/.test(b));

// p-<route>-step: the running-steps record and the hang watch with real steps. p-<route>-gone: an engine that never answers again.
S.p = async () => ({ gone: engineGone, step: realStep, both: bothStuck, after: busyAfterDa })[VARIANT]();
// p-<route>-both: the engine held and the page busy for 7 minutes: when the box comes, and its text.
async function bothStuck() {
  project(`p-${KEY}`); await start(); await step('setup', setup);
  const n = events('box').length; const engine = L.rProcs().filter((p) => /entry\.R/.test(p.cmd)).map((p) => p.pid); engine.forEach(L.suspend);
  await freeze(420000); const t0 = Date.now(); await waitUntil(() => lateBoxes(n).length > 0, 440000);
  const s = Math.round((Date.now() - t0) / 1000); await sleep(1500); shot('p-both-box');
  check('engine held and page busy for 7 minutes: the box after 5 to 6 minutes', lateBoxes(n).length === 1 && s >= 295 && s <= 370, { afterSeconds: s, boxes: boxesNow(n) });
  if (lateBoxes(n).length) await answer('p-both', 0);
  engine.forEach(L.resume); await sleep(Math.max(0, 430000 - (Date.now() - t0))); await settle(60000); shot('p-both-over');
  check('Wait, then both answer again: the page works', await page.eval('1+1', 8000).catch(() => 0) === 2, boxesNow(n));
}
// p-<route>-after: the box' text when a session was exported and a differential analysis was run.
async function busyAfterDa() {
  project(`p-${KEY}`); await upTo('da', { exportToo: true }); await sleep(5000);
  const n = events('box').length; await freeze(75000); const t0 = Date.now(); await waitUntil(() => lateBoxes(n).length > 0, 90000);
  const s = Math.round((Date.now() - t0) / 1000); await sleep(1500); shot('p-after-box');
  check('page busy for 75 s after an export and a differential analysis: the box', lateBoxes(n).length === 1, { afterSeconds: s, boxes: boxesNow(n) }); if (lateBoxes(n).length) await answer('p-after', 0);
  await sleep(50000);
}
async function realStep() {
  project(`p-${KEY}`); await upTo('norm'); await goTab('da');
  const others = () => L.rProcs().filter((p) => !/entry\.R/.test(p.cmd));
  for (const how of ['held for 100 s, then finished', 'ended by force']) {
    const known = new Set(others().map((p) => p.pid)); const t0 = Date.now(); const n = events('box').length;
    const sec = () => Math.round((Date.now() - t0) / 1000); const rec = [[0, stepsNow()]];
    log('STEP', how, 'R processes before', L.rProcs().map((p) => `${p.pid} ${p.cmd.slice(-90)}`));
    await clickOnly(T(`${short}-da-run`));
    const got = await waitUntil(() => { const v = stepsNow(); if (v !== rec[rec.length - 1][1]) rec.push([sec(), v]); return /"running":[1-9]/.test(v) && others().some((p) => !known.has(p.pid)); }, 60000);
    await sleep(1000); const work = others().filter((p) => !known.has(p.pid));
    log('STEP', how, 'worker', work.map((p) => `${p.pid} ${p.cmd.slice(-140)}`), 'record', stepsNow());
    check(`a real step, ${how}: the record says a step runs while it does`, !!got, { record: rec, workers: work.length });
    if (/held/.test(how)) {
      // the small data finish in seconds: the worker is held so that the step lasts longer than the watch waits
      work.forEach((p) => L.suspend(p.pid)); await freeze(60000);
      for (let i = 0; i < 20; i++) { await sleep(5000); rec.push([sec(), stepsNow()]); }
      shot('p-step-after-the-freeze');
      check('page frozen for 60 s during a real step: no box', lateBoxes(n).length === 0, lateBoxes(n)); if (lateBoxes(n).length) await answer('p-step', 0);
      work.forEach((p) => L.resume(p.pid)); await settle(600000, 5000); rec.push([sec(), stepsNow()]);
      await sleep(60000); rec.push([sec(), stepsNow()]); shot('p-step-done');
      check('a real step, held for 100 s, then finished: 60 s after its end the record says 0', /"running":0/.test(stepsNow()), rec);
    } else {
      work.forEach((p) => L.kill(p.pid)); for (let i = 0; i < 12; i++) { await sleep(5000); rec.push([sec(), stepsNow()]); }
      shot('p-step-ended'); log('on screen after the worker was ended', await screenNow());
      check('a real step, ended by force: 60 s later the record says 0', /"running":0/.test(stepsNow()), rec);
      const m = events('box').length; await freeze(75000); await waitUntil(() => lateBoxes(m).length > 0, 90000); await sleep(1500); shot('p-hang');
      check('then the page frozen for 75 s with nothing running: the box comes', lateBoxes(m).length === 1, boxesNow(m)); if (lateBoxes(m).length) await answer('p-hang', 0);
      await sleep(15000);
    }
  }
  rErrors('real steps');
}
async function engineGone() {
  project(`p-${KEY}`); await start(); await step('setup', setup);
  const n = events('box').length; const t0 = Date.now(); const sec = () => Math.round((Date.now() - t0) / 1000);
  const engine = L.rProcs().filter((p) => /entry\.R/.test(p.cmd)).map((p) => p.pid); log('engine held, not let go', engine); engine.forEach(L.suspend);
  const seen = [];
  for (const min of [1, 3, 6, 7]) { while (sec() < min * 60) { await sleep(5000); const b = boxesNow(n); if (b.length > seen.length) { seen.push([sec(), b[b.length - 1]]); log('BOX', String(sec()), b[b.length - 1]); } } shot(`p-gone-${min}-min`); }
  check('engine held for 7 minutes, page left alone: boxes (observation; none expected, the page answers)', null, { boxes: seen, screen: await page.eval('document.body.innerText.slice(0,300)', 8000).catch((e) => e.message) });
  if (lateBoxes(n).length) await answer('p-gone-wait', 0);
  await page.eval(`(()=>{const b=Array.from(document.querySelectorAll('a.btn,button')).filter(x=>x.offsetParent&&x.innerText.trim()&&!x.disabled&&!/select|browse|choose|copy path|results folder/i.test(x.innerText))[0];const t=b&&b.innerText.trim();if(b)b.click();return t})()`, 8000).then((t) => log('pressed', String(t))).catch((e) => log('pressed', e.message));
  await sleep(4000); shot('p-gone-pressed'); await sleep(56000); shot('p-gone-pressed-60-s'); log('boxes after the press', boxesNow(n));
  const q = events('close-question').length; const t1 = Date.now(); const gone = () => Math.round((Date.now() - t1) / 1000);
  L.closeWindow(); await waitUntil(() => events('close-question').length > q || !L.procs().length, 60000);
  const asked = events('close-question').slice(q).map((e) => `${e.message} ${JSON.stringify(e.buttons || '')}`); const when = gone(); await sleep(1500); shot('p-gone-close');
  if (L.procs().length && (asked.length || boxWindow())) await answer('p-gone-close', asked.length ? 1 : 0);
  await waitUntil(() => !L.procs().length, 180000);
  const left = L.shortProcs(); shot('p-gone-end');
  check('the window closed while the engine is held: the application ends, no process is left', left.length === 0, { asked, askedAfterSeconds: when, endedAfterSeconds: left.length ? null : gone(), left });
  L.saveAppLogs('gone'); if (left.length) { engine.forEach(L.resume); L.killAll(); await sleep(2000); }
}

// m: a FORCED END of the engine (not a crash) shortly after "Use Existing Project". m-<route>-child: R itself, the child of the
// Rscript.exe the application started, as in a real crash, 5 tries per moment. m-<route>-starter: only Rscript.exe (the id in r-started),
// 2 tries per moment, and how long R lives on, also beside the engine of the restarted application. Then the box, Restart, the project opened again, and the result files on disk.
// R itself: the one process below the started Rscript.exe that has R.dll loaded; with the line of parents up to the started one.
function engineLine(starter) {
  if (!WIN) return null;
  const all = JSON.parse(L.sh('pwsh', ['-NoProfile', '-Command', "ConvertTo-Json -Compress @(Get-CimInstance Win32_Process | ForEach-Object { [pscustomobject]@{ pid = $_.ProcessId; ppid = $_.ParentProcessId; name = $_.Name } })"], { quiet: true, timeout: 60000 }));
  const up = (p) => { const l = [p]; while (l.length < 6 && l[l.length - 1].pid !== starter) { const q = all.find((x) => x.pid === l[l.length - 1].ppid); if (!q) return null; l.push(q); } return l[l.length - 1].pid === starter ? l : null; };
  const lines = all.map(up).filter((l) => l && l.length > 1);
  const hasR = lines.filter((l) => /True/.test(L.sh('pwsh', ['-NoProfile', '-Command', `[bool]((Get-Process -Id ${l[0].pid} -ErrorAction SilentlyContinue).Modules.ModuleName -contains 'R.dll')`], { quiet: true, timeout: 60000 })));
  if (hasR.length !== 1) log('R itself not certain', JSON.stringify({ lines, hasR }));
  return hasR.length === 1 ? hasR[0] : null;
}
S.m = async () => {
  const child = VARIANT !== 'starter'; const tries = child ? 5 : 2;
  project(`m-${KEY}`); await upTo('da', { exportToo: true });
  await toSummary('m'); await sp('m', 'copy', 600000); await sleep(3000);
  const sums = () => { const o = {}; for (const f of files(PROJECTS).keys()) { const n = rel(f); if (/\/(results|results_summary|integration)\//.test(`/${n}`)) o[n] = md5(f); } return o; };
  const diff = (a, b) => ({ files: Object.keys(a).length, changed: Object.keys(a).filter((f) => b[f] && b[f] !== a[f]), missing: Object.keys(a).filter((f) => !b[f]), added: Object.keys(b).filter((f) => !a[f]) });
  const same = (d) => d.files > 0 && !d.changed.length && !d.missing.length;
  await closeApp('m-first'); const good = sums(); log('result files', String(Object.keys(good).length));
  const keep = path.join(L.WORK, 'kept'); copyFolder(PROJECTS, keep); const rows = [];
  for (const ms of [500, 1000, 2000, 4000]) for (let k = 1; k <= tries; k++) {
    const t = `${ms}-ms-${k}`; const row = { ms, k };
    try {
      fs.rmSync(PROJECTS, { recursive: true, force: true, maxRetries: 5, retryDelay: 1000 }); copyFolder(keep, PROJECTS);
      const n = events('box').length; await start(); await tile();
      await page.set('experiment_label', label); await page.set('project_dir', PROJECTS.replace(/\\/g, '/')); await page.testid('btn-confirm-setup'); await sleep(2500);
      const starter = events('r-started').pop().pid; const line = engineLine(starter); if (!rows.length) log('from the application\'s process to R itself', JSON.stringify(line)); const engine = line && line.length > 1 ? line[0].pid : null;
      if (engine === null) throw new Error(`R itself below ${starter} was not found; nothing was ended`);
      const pid = child ? engine : starter; const lives = () => L.rProcs().some((p) => p.pid === engine);
      await page.eval("document.querySelector('[data-testid=\"btn-reuse-project\"]').click()"); const t0 = Date.now();
      await sleep(Math.max(0, ms - 60)); L.kill(pid); row.endedAfterMs = Date.now() - t0;
      await waitUntil(() => events('box').length > n, 60000); await sleep(1500);
      row.box = boxesNow(n); row.saysStopped = row.box.length === 1 && /engine stopped/.test(row.box[0]);
      row.rLivesAtTheBox = lives(); if (k === 1) shot(`m-${ms}-box`);
      row.disk = diff(good, sums()); row.sameAfterTheEnd = same(row.disk);
      if (row.box.length) {
        const ends = () => events('end').length; const e0 = ends(); await answer(`m-${t}`, 0); row.answeredBy = 'Enter';
        if (WIN && !await waitUntil(() => ends() > e0, 4000)) { // the box did not have the keyboard: brought to the front, then the mouse
          const w = boxWindow(); shot(`m-${t}-enter-lost`); log('Enter did not reach the box', JSON.stringify(L.windows().map((x) => [x.title, x.x, x.y, x.w, x.h])));
          if (w) { L.ps('front', String(w.id)); await sleep(500); key('enter'); row.answeredBy = 'Enter after bringing the box to the front';
            if (!await waitUntil(() => ends() > e0, 4000)) { L.ps('lclick', String(Math.round(w.x + 0.31 * w.w)), String(w.y + w.h - 21)); row.answeredBy = 'mouse'; } }
        }
        if (!await waitUntil(() => ends() > e0, 5000)) row.answeredBy = 'nothing worked';
        row.oldRAliveAtTheEnd = lives(); row.restarted = await again().then(() => true, (e) => e.message);
      }
      row.rLivesAfterRestart = lives(); row.enginesAfterRestart = L.rProcs().filter((p) => /entry\.R/.test(p.cmd)).map((p) => `${p.pid}<${p.ppid}`);
      if (row.restarted === true) {
        await setup(); row.opens = await page.eval(`!!document.querySelector('[data-testid="${short}-tab-import"]')`); row.after = diff(good, sums()); row.sameAfterReopening = same(row.after);
        row.rLivesWithTheProjectOpenAgain = lives();
        if (!child) { while (lives() && Date.now() - t0 < 300000) await sleep(2000); row.oldREndedWithinSeconds = lives() ? 'not in 300 s' : Math.round((Date.now() - t0) / 1000); row.sameThen = same(diff(good, sums())); }
        if (k === 1) { const l = await loadSession(t); row.sessionLoads = !l.r.result && !bad(l.r).length; row.sameAfterTheSession = same(diff(good, sums())); shot(`m-${ms}-session`); }
      }
    } catch (e) { row.failed = e.message; shot(`m-${t}-failed`); }
    log('FORCED END', JSON.stringify(row)); rows.push(row);
    await closeApp(`m-${t}`).catch(() => {}); if (L.procs().length) { L.killAll(); await sleep(2000); }
  }
  for (const ms of [500, 1000, 2000, 4000]) {
    const x = rows.filter((v) => v.ms === ms); const c = (f) => x.filter((v) => v[f] === true).length;
    check(`forced end of ${child ? 'R itself' : 'Rscript.exe only'} ${ms} ms after Use Existing Project`, ['saysStopped', 'restarted', 'opens', 'sameAfterTheEnd', 'sameAfterReopening'].every((f) => c(f) === tries),
      { tries: x.length, saysStopped: c('saysStopped'), restarted: c('restarted'), opens: c('opens'), sameAfterTheEnd: c('sameAfterTheEnd'), sameAfterReopening: c('sameAfterReopening'), firstTrySession: x[0].sessionLoads, rLivesAtTheBox: c('rLivesAtTheBox'), rLivesAfterRestart: c('rLivesAfterRestart'), answeredBy: x.map((v) => v.answeredBy), rLivesWithTheProjectOpenAgain: c('rLivesWithTheProjectOpenAgain'), oldREndedWithinSeconds: x.map((v) => v.oldREndedWithinSeconds), endedAfterMs: x.map((v) => v.endedAfterMs), failed: x.map((v) => v.failed).filter(Boolean) });
  }
};

// l: the three passes of the release workflow's lifecycle step (distributable.yml, "P3 lifecycle"), without cutting the network.
S.l = async () => {
  const { spawnSync } = require('child_process');
  const commit = process.env.MSR_PACKAGE_COMMIT || '';
  for (const t of [...new Set(['choose-path', 'messages', 'results-folder', 'hang-watch', ...fs.readdirSync(path.join(process.env.GITHUB_WORKSPACE, 'packaging', 'electron')).filter((f) => /\.test\.js$/.test(f)).map((f) => f.replace(/\.test\.js$/, ''))])]) {
    const f = path.join('packaging', 'electron', `${t}.test.js`); if (!fs.existsSync(path.join(process.env.GITHUB_WORKSPACE, f))) { check(`unit test ${t}`, null, 'not in this version'); continue; }
    const r = spawnSync(process.execPath, ['--test', f], { encoding: 'utf8', timeout: 300000, cwd: process.env.GITHUB_WORKSPACE, maxBuffer: 3e7 });
    const out = `${r.stdout || ''}${r.stderr || ''}\nexit ${r.status}\n`; fs.writeFileSync(path.join(L.OUT, `unit-${t}.txt`), out);
    check(`unit test ${t}`, r.status === 0, { status: r.status, counts: out.split('\n').filter((x) => /(tests|pass|fail|skipped) \d+/.test(x)) });
  }
  const passes = [['test setting off', {}, ['--expect-test-features', 'off', '--expect-package-commit', commit, '--fault-cases', '--dialog-cases']],
    ['test setting on', { MULTISCHOLAR_TEST_FEATURES: '1' }, ['--expect-test-features', 'on']],
    ['ELECTRON_RUN_AS_NODE=1', { ELECTRON_RUN_AS_NODE: '1' }, ['--expect-test-features', 'off', '--expect-run-as-node-variable', '1']]];
  passes.forEach(([name, env, args], i) => {
    const e = { ...process.env, ...env }; for (const k of ['MULTISCHOLAR_TEST_FEATURES', 'ELECTRON_RUN_AS_NODE']) if (!(k in env)) delete e[k];
    const r = spawnSync(process.execPath, [path.join(process.env.GITHUB_WORKSPACE, 'packaging', 'electron', 'lifecycle-test.js'), `installed-app test, ${name}`, L.EXE, L.APPDIR, '--expect-launcher', 'process', ...args],
      { encoding: 'utf8', timeout: 1500000, cwd: process.env.GITHUB_WORKSPACE, maxBuffer: 3e8, env: e });
    const out = `${r.stdout || ''}${r.stderr || ''}\nexit ${r.status}${r.error ? ` ${r.error.message}` : ''}\n`; fs.writeFileSync(path.join(L.OUT, `lifecycle-${i + 1}.txt`), out);
    check(`lifecycle pass ${i + 1}, ${name} (network not cut)`, r.status === 0, { status: r.status, bad: out.split('\n').filter((x) => /FAIL|^not ok|NOT VERIFIED/.test(x)).slice(0, 15), last: out.trim().split('\n').slice(-3) });
    L.killAll();
  });
};

// Windows: a dump of every program that crashes, kept on the runner; only the text the debugger makes of it is saved with the logs.
const DUMPS = path.join(process.env.RUNNER_TEMP || L.WORK, 'crash-dumps');
function dumpsOn() {
  if (!WIN) return;
  fs.mkdirSync(DUMPS, { recursive: true });
  log('debugger for dumps', String(['C:\\Program Files (x86)\\Windows Kits\\10\\Debuggers\\x64\\cdb.exe', 'C:\\Program Files\\Windows Kits\\10\\Debuggers\\x64\\cdb.exe'].find((p) => fs.existsSync(p))));
  const k = 'HKLM\\SOFTWARE\\Microsoft\\Windows\\Windows Error Reporting\\LocalDumps';
  L.sh('reg', ['add', k, '/v', 'DumpFolder', '/t', 'REG_EXPAND_SZ', '/d', DUMPS, '/f']);
  L.sh('reg', ['add', k, '/v', 'DumpType', '/t', 'REG_DWORD', '/d', '1', '/f']);
  L.sh('reg', ['add', k, '/v', 'DumpCount', '/t', 'REG_DWORD', '/d', '30', '/f']);
  L.sh('reg', ['add', 'HKLM\\SOFTWARE\\Microsoft\\Windows\\Windows Error Reporting', '/v', 'DontShowUI', '/t', 'REG_DWORD', '/d', '1', '/f']);
}
// hm-<route>-<n>: the engine crash of 28 December (DIA with limpa: Save All's window open, then the heat map). n times: the
// application is started, the saved session loaded, the analysis run, and twice the volcano's Save window is left open
// while the heat map is drawn. The first crash with a dump that could be read ends it.
S.hm = async () => {
  const trial = VARIANT === 'test'; const times = trial ? 3 : Number(VARIANT); // hm-<route>-test: two whole sessions, then one whose engine is made to crash by the driver
  if (trial) await S.b();
  project(`hm-${KEY}`);
  await upTo('da', { exportToo: true });
  const good = daTables('before'); check('hm: tables before', good.length > 0, good.length);
  await closeApp('made');
  const keep = path.join(L.WORK, 'kept'); copyFolder(PROJECTS, keep);
  const t0 = Date.now(); let sessions = 0; let opened = 0; let passes = 0; let read = 0; const crashed = [];
  for (let k = 1; k <= times && Date.now() - t0 < 66 * 60000; k++) {
    fs.rmSync(PROJECTS, { recursive: true, force: true, maxRetries: 5, retryDelay: 1000 }); copyFolder(keep, PROJECTS);
    const dead = () => events('r-exited-unexpectedly'); let where = 'start'; let dialog = null; const t1 = Date.now();
    const work = (async () => {
      await start(); letDump(); where = 'setup'; await setup(); opened += 1;
      where = 'load'; await loadSession(`t${k}`);
      where = 'analysis'; await runDa(`t${k}`, false); sessions += 1;
      for (let j = 1; j <= 2; j++) {
        where = `volcano ${j}`; dialog = await saveAll(0, true);
        where = `heat map ${j}`; let drawn = true; if (trial) await innerTab('/heat ?map/i'); else drawn = await heatMapBeside(dialog, j, 240000);
        if (trial && k === 3) { log('FORCED CRASH by the driver in', String(engineSeen.pid), L.ps('crash', String(engineSeen.pid)).trim()); }
        await sleep(12000); if (dead().length) return;
        if (dialog) { L.ps('front', String(dialog.id)); await sleep(500); key('esc'); await sleep(1500); }
        await settle(60000, 2000); if (drawn) passes += 1;
      }
    })().catch((e) => log('session', String(k), where, e.message));
    await Promise.race([work, waitUntil(() => dead().length > 0, 15 * 60000)]);
    log('TRY', String(k), dead().length ? `CRASH at ${where} ${JSON.stringify(dead()[0])}` : `alive, last at ${where}`, `${Math.round((Date.now() - t1) / 1000)} s`);
    if (dead().length) {
      crashed.push({ try: k, where, code: dead()[0].code, msSinceStart: dead()[0].msSinceStart, serverCalled: served() }); shot(`hm-crash-${k}`); await sleep(8000); read = crashRecords(`hm-${k}`);
      L.killAll(); await sleep(2000); L.saveAppLogs(`crash-${k}`); await work;
      if (read) break;
    } else { await closeApp(`try-${k}`); L.killAll(); await sleep(1000); }
    fs.rmSync(L.logsDir(), { recursive: true, force: true });
  }
  if (trial) { check('hm trial: two sessions to the end, then the forced crash, and its dump was read', sessions >= 2 && crashed.length === 1 && crashed[0].try === 3 && read > 0, { sessions, opened, passes, dumpRead: read, crashed }); return; }
  check('hm: every session drew the heat map twice with the Save window open', crashed.length ? null : passes === 2 * sessions && sessions > 0, { passes, sessions });
  check('hm: crashes out of sessions', crashed.length === 0, { crashes: crashed.length, sessions, opened, passes, dumpRead: read > 0, crashed });
};
// ks-<route>-<s|p><n>: the crash after a forced stop (twice in four on 28 December, RNA): the whole application is ended 4 s after Run
// Analysis, started again 4 s later, and the project opened. s: the next try goes on from the saved session; p: all steps again.
// Written down before the first run (28 December, 21:45 AEDT): expected are crashes in 20 to 50 % of the starts 4 s after the
// stop. If the overlap with the stopped session is the cause: none in the starts 60 s after it. If those crash as well, it is
// what the stop leaves behind, not the overlap. Stopped at rest: none if a running worker is needed for it.
// If neither crashes, the pattern was chance.
const LEFT = "$o=Get-CimInstance Win32_Process; $o | Where-Object { $_.Name -match '^(R|Rscript|Rterm|Rgui|MultiScholaR|python|pandoc|tar|cmd)(\\.exe)?$' } | ForEach-Object { $p=$_.ParentProcessId; '{0}<{1}{2} {3} {4} {5}' -f $_.ProcessId, $p, $(if ($o.ProcessId -contains $p) {''} else {'(gone)'}), $_.Name, $_.CreationDate.ToString('HH:mm:ss.f'), ([string]$_.CommandLine).Substring(0, [Math]::Min(160, ([string]$_.CommandLine).Length)) }";
const leftProcs = () => (WIN ? L.sh('pwsh', ['-NoProfile', '-Command', LEFT], { quiet: true }).split(/\r?\n/).filter(Boolean) : L.shortProcs());
const leftLater = (k, tk) => { if (WIN) require('child_process').execFile('pwsh', ['-NoProfile', '-Command', LEFT], { timeout: 60000 }, (e, out) => log('PROCESSES at the opening', String(k), `${Math.round((Date.now() - tk) / 1000)} s after the stop`, JSON.stringify(String(out).split(/\r?\n/).filter(Boolean)))); };
S.ks = async () => {
  const [, how, n] = /^([sp])(\d+)$/.exec(VARIANT); const times = Number(n); const t0 = Date.now();
  project(`ks-${KEY}-1`); await upTo('da', { exportToo: how === 's' });
  let tries = 0; let opened = 0; let read = 0; const crashed = []; const soon = { tries: 0, crashes: 0 }; const late = { tries: 0, crashes: 0 }; const rest = { tries: 0, crashes: 0 };
  for (let k = 1; k <= times && Date.now() - t0 < 70 * 60000; k++) {
    const dead = () => events('r-exited-unexpectedly');
    const atRest = how === 's' && k % 5 === 4; // the fourth of five: stopped while nothing runs
    await goTab('da'); if (!atRest) await clickOnly(T(`${short}-da-run`)); await sleep(4000);
    const running = await page.eval("Object.keys((window.msrDesktop||{}).running||{})").catch((e) => e.message);
    const at0 = files(PROJECTS); L.killAll(); const tk = Date.now(); const waited = how === 's' && k % 5 === 0; // every fifth quick try: 60 s until the new start
    await sleep(500); const left1 = leftProcs(); const at1 = files(PROJECTS);
    if (waited) await sleep(56000);
    const left2 = waited ? leftProcs() : null; await sleep(Math.max(0, (waited ? 60000 : 4000) - (Date.now() - tk))); L.saveAppLogs(`stopped-${k}`); fs.rmSync(L.logsDir(), { recursive: true, force: true });
    const at2 = files(PROJECTS); let ok = false; const pause = Math.round((Date.now() - tk) / 100) / 10; await start(); letDump(); leftLater(k, tk);
    const moved = (a, b) => { const o = []; for (const [f, v] of b) if (a.get(f) !== v) o.push(`${rel(f)} ${a.get(f) || 'new'} -> ${v}`); for (const f of a.keys()) if (!b.has(f)) o.push(`${rel(f)} gone`); return { n: o.length, first: o.slice(0, 12) }; };
    const at3 = files(PROJECTS); // the application is ready, the project is not open yet
    log('AFTER THE STOP', JSON.stringify({ try: k, waited, secondsToTheNewStart: pause, processesLeft: left1, processesLeftBeforeTheStart: left2, filesDuringTheStop: moved(at0, at1), filesUntilTheNewStart: moved(at1, at2), filesUntilTheProjectIsOpened: moved(at2, at3), emptyFiles: [...at3].filter(([, v]) => /^0:/.test(v)).map(([f]) => rel(f)).slice(0, 12) }));
    const go = setup().then(() => { ok = true; }).catch((e) => log('setup', String(k), e.message));
    await Promise.race([go, waitUntil(() => dead().length > 0, 130000)]);
    if (ok) { opened += 1; await sleep(6000); }
    tries += 1;
    log('TRY', String(k), dead().length ? `CRASH ${JSON.stringify(dead()[0])}` : 'alive', JSON.stringify({ running, atRest, waited, served: served() }), 'files changed since the start', JSON.stringify(moved(at3, files(PROJECTS))));
    { const g = atRest ? rest : waited ? late : soon; g.tries += 1; if (dead().length) g.crashes += 1; }
    if (dead().length) {
      crashed.push({ try: k, code: dead()[0].code, msSinceStart: dead()[0].msSinceStart, serverCalled: served() }); shot(`ks-crash-${k}`); await sleep(8000); read = crashRecords(`ks-${k}`);
      L.killAll(); await sleep(2000); L.saveAppLogs(`crash-${k}`); if (read) break;
      await start(); await setup();
    }
    if (k === times) break;
    if (how === 's') await loadSession(`t${k}`);
    else { await closeApp(`t${k}`); L.killAll(); await sleep(1000); project(`ks-${KEY}-${k + 1}`); await upTo('da'); }
  }
  check('ks: crashes at the first start after a forced stop of the analysis', crashed.length === 0, { crashes: crashed.length, tries, startedAfter5s: soon, startedAfter60s: late, stoppedAtRest: rest, opened, dumpRead: read > 0, crashed });
};
const linuxChannels = (p) => { try {
  if (!/exec\/R$/.test(fs.readlinkSync(`/proc/${p}/exe`))) return null;
  const of = (n) => { const t = fs.readlinkSync(`/proc/${p}/fd/${n}`); return /^pipe:/.test(t) ? 'PIPE' : /^socket:/.test(t) ? 'PIPE (socket pair)' : /^\/dev\//.test(t) ? 'character device' : 'file'; };
  return `${p} stdin=${of(0)} stdout=${of(1)} stderr=${of(2)} ${fs.readFileSync(`/proc/${p}/cmdline`, 'utf8').replace(/\0/g, ' ').replace(/^.*(--file=|--args)/, '$1')}`; } catch (e) { return null; } };
const channelsNow = () => (WIN ? L.ps('channels').split(/\r?\n/).filter(Boolean) : fs.readdirSync('/proc').filter((p) => /^\d+$/.test(p)).map(linuxChannels).filter(Boolean));
// from now until the returned function is called: a line for every R program that ran, also a short one
function channelWatch() {
  const f = path.join(L.WORK, `channels-${Date.now()}.txt`); fs.writeFileSync(f, '');
  if (WIN) {
    const c = require('child_process').spawn('pwsh', ['-NoProfile', '-File', path.join(L.HERE, 'win.ps1'), 'channelwatch', f], { stdio: 'ignore' });
    return async () => { await sleep(500); const t = fs.readFileSync(f, 'utf8'); fs.rmSync(f, { force: true }); await sleep(1500); if (c.exitCode === null) c.kill(); return t.split(/\r?\n/).filter(Boolean); };
  }
  const got = new Map(); const t = setInterval(() => { for (const l of channelsNow()) got.set(l.split(' ')[0], l); }, 150);
  return async () => { clearInterval(t); fs.rmSync(f, { force: true }); return [...got.values()]; };
}
// fd-<route>: what the input, output and error channels of the engine and of the step workers are. A pipe is the condition of the
// crash of 28 December (R 4.6.1 on Windows reads past the end of a pipe's name).
// The engine's output is a file on Windows only; on Linux it is a pipe by design (a socket pair of Node), so there the channels are only written down.
const winOnly = (name, ok, d) => check(name, WIN ? ok : null, d);
S.fd = async () => {
  project(`fd-${KEY}`); await upTo('da', { exportToo: true });
  const seen = new Map();
  const note = () => { const now = channelsNow(); for (const l of now) seen.set(l.split(' ')[0], l); return now.map((l) => l.split(' ')[0]); };
  const engine = note(); log('CHANNELS at rest', JSON.stringify([...seen.values()]));
  const w0 = channelWatch(); await sleep(4000); await goTab('da'); await clickOnly(T(`${short}-da-run`)); await sleep(20000); await settle(300000, 3000);
  for (const l of await w0()) seen.set(l.split(' ')[0], l);
  const e = engine.map((p) => seen.get(p)); const w = [...seen].filter(([p]) => !engine.includes(p)).map(([, l]) => l);
  winOnly('engine: no channel is a pipe', e.length === 1 && !/PIPE|not read|unknown/.test(e[0]), e);
  check('step workers: seen, and no channel is a pipe', w.length > 0 && !/PIPE|not read|unknown/.test(w.join('\n')), w);
  rErrors('channels');
  // the engine's log: complete, both streams, the last lines there when R itself ends without warning; then Restart, closing, a second start
  const lines = rlogLines(); const has = (re) => lines.some((l) => re.test(l));
  check('engine log: MSR-LAUNCHER and MSR-ABOUT lines', has(/^MSR-LAUNCHER \{/) && has(/MSR-ABOUT/), lines.filter((l) => /MSR-(LAUNCHER|ABOUT)/.test(l)).slice(0, 4));
  check('shell log: launcher read, no log failure', events('launcher').length === 1 && events('application-answered').length === 1 && !events('r-log-failed').length, events().map((v) => v.event).filter((v, i, a) => a.indexOf(v) === i));
  const names = () => fs.readdirSync(L.logsDir()).filter((f) => /^r-/.test(f)); const first = names(); const n0 = events('box').length;
  const line = engineLine(events('r-started').pop().pid); const inner = WIN ? line && line[0].pid : L.rProcs().filter((p) => /entry\.R/.test(p.cmd)).map((p) => p.pid).pop();
  const lastBefore = lines.filter(Boolean).slice(-3);
  if (inner) L.kill(inner); await waitUntil(() => events('box').length > n0, 60000); await sleep(1500); shot('fd-box');
  const after = rlogLines(); const box = events('box').slice(n0);
  check('R itself ended: one box, it names the two logs, and the last lines are in the log', box.length === 1 && /engine stopped/.test(box[0].message || '') && lastBefore.every((l) => after.includes(l)), { box: box.map((b) => [b.title, b.message, b.detail]), lastBefore, linesBefore: lines.length, linesAfter: after.length });
  await answer('fd', 0); let ok = await again().then(() => true, (x) => x.message);
  check('Restart: the application answers, a new engine log is written', ok === true && names().length === first.length + 1 && rlogLines().some((l) => /^MSR-LAUNCHER \{/.test(l)), { ok, logs: names() });
  if (ok === true) { seen.clear(); const e2 = note(); winOnly('after Restart: no channel of the engine is a pipe', e2.length === 1 && !/PIPE|not read|unknown/.test(seen.get(e2[0])), [...seen.values()]); await setup(); }
  await closeApp('fd-close'); check('closed: no R left', L.rProcs().length === 0, L.shortProcs());
  await startAgain('fd-second'); check('second start: the project opens', await page.eval(`!!document.querySelector('[id^="${W}"]')`), await screenNow());
  await closeApp('fd-second-close');
};
// The heat map drawn while the volcano's Save window w is open, read from the page itself: a picture is there, it is not the one from
// before (the second time an option is changed, so that it must be drawn again), and w is still among the windows at that moment.
const heatState = () => page.eval(`(()=>{const o=document.getElementById(${JSON.stringify(id('da', 'heatmap_plot'))});const i=o&&o.querySelector('img');if(!i)return {there:!!o,drawn:false};let h=0;const u=i.src;for(let k=0;k<u.length;k+=7)h=(h*31+u.charCodeAt(k))|0;
  return {there:true,shown:!!i.offsetParent,drawn:i.complete&&i.naturalWidth>100,busy:o.classList.contains('recalculating'),size:[i.naturalWidth,i.naturalHeight],picture:u.length+':'+h,error:o.classList.contains('shiny-output-error')?o.innerText.slice(0,200):null}})()`);
async function heatMapBeside(w, j, ms) {
  const open = () => !!(w && L.windows().some((x) => x.id === w.id)); const before = await heatState(); const openBefore = open(); const t0 = Date.now(); let now = null; let still = false;
  const tab = await innerTab('/heat ?map/i'); await sleep(2000);
  if (j > 1) await page.eval(`(()=>{const e=document.getElementById(${JSON.stringify(id('da', 'heatmap_show_labels'))});e.click();return e.checked})()`);
  while (Date.now() - t0 < ms && !events('r-exited-unexpectedly').length) {
    await sleep(3000); now = await heatState();
    if (now.drawn && now.shown && !now.busy && !now.error && now.picture !== before.picture) { still = open(); break; }
  }
  await page.eval(`(()=>{const e=document.getElementById(${JSON.stringify(id('da', 'heatmap_plot'))});if(e)e.scrollIntoView({block:'center'})})()`); await sleep(800); shot(`heat-map-${j}-save-window-open`);
  const ok = openBefore && still && !!now && now.picture !== before.picture;
  check(`heat map ${j}: drawn while the Save window was open`, ok, { tab, window: w && w.title, openBefore, openWhenDrawn: still, seconds: Math.round((Date.now() - t0) / 1000), before: before.picture || null, now });
  return ok;
}
// ph-<route>: Windows' page heap on for every Rscript.exe: a read or write past the end of a memory block ends the program at once
// instead of now and then. A build whose engine writes to a pipe must crash (R 4.6.1, isatty); a repaired one must finish.
S.ph = async () => {
  if (!WIN) return;
  const k = 'HKLM\\SOFTWARE\\Microsoft\\Windows NT\\CurrentVersion\\Image File Execution Options\\Rscript.exe';
  const off = () => { L.sh('reg', ['delete', k, '/v', 'GlobalFlag', '/f'], { quiet: true }); L.sh('reg', ['delete', k, '/v', 'PageHeapFlags', '/f'], { quiet: true }); };
  L.sh('reg', ['add', k, '/v', 'GlobalFlag', '/t', 'REG_DWORD', '/d', '0x02000000', '/f']); L.sh('reg', ['add', k, '/v', 'PageHeapFlags', '/t', 'REG_DWORD', '/d', '3', '/f']);
  process.on('exit', off); log('page heap', L.sh('reg', ['query', k]).replace(/\s+/g, ' '));
  const dead = () => events('r-exited-unexpectedly'); let where = 'start'; let on = null; let heat = 0; let onAtEnd = null; const t0 = Date.now(); const watched = channelWatch();
  project(`ph-${KEY}`); if (isProt()) F.uniprotCache = () => {}; else cacheFor(); // proteins: the application looks them up itself, a background task without a key
  const work = (async () => {
    await start(); letDump();
    for (const [n, f] of [['setup', setup], ['import', importData], ['design', design], ['qc', qc], ['norm', normalise]]) { where = n; await step(n, f); if (n === 'setup') on = L.ps('verifier', String(engineSeen.pid)); }
    where = 'export'; await exportSession('ph'); where = 'analysis'; await runDa('first', false);
    for (let j = 1; j <= 2; j++) { where = `volcano ${j}`; const w = await saveAll(0, true); where = `heat map ${j}`; if (omic !== 'transcriptomics') heat += (await heatMapBeside(w, j, 600000)) ? 1 : 0; else await sleep(12000); if (w && w.id) { L.ps('front', String(w.id)); await sleep(500); key('esc'); await sleep(1500); } await settle(120000, 3000); }
    where = 'summary'; await toSummary('ph'); for (const [b, ms] of [['save', 600000], ['copy', 900000], ['generate', 1200000]]) { where = b; okPress(`page heap: ${b}`, await sp('ph', b, ms)); }
    onAtEnd = L.ps('verifier', String(engineSeen.pid)); where = 'finished';
  })().catch((e) => log('page heap journey', where, e.message));
  await Promise.race([work, waitUntil(() => dead().length > 0, 80 * 60000)]);
  await sleep(6000); const read = crashRecords('ph'); const chan = await watched(); fs.writeFileSync(path.join(L.OUT, 'channels.txt'), chan.join('\n'));
  check('page heap was active in the engine (verifier.dll loaded)', /True/.test(String(on)) || (dead().length ? null : false), on);
  const starts = events('r-started'); const alive = starts.length ? Math.round((Date.now() - Date.parse(starts[0].time)) / 1000) : 0;
  check('page heap: one and the same engine from start to end, page heap still active there', starts.length === 1 && !dead().length && /True/.test(String(onAtEnd)), { starts: starts.length, engine: engineSeen, secondsAlive: alive, atStart: String(on).trim(), atEnd: String(onAtEnd).trim() });
  if (omic !== 'transcriptomics') check('page heap: heat map drawn twice, each time with the Save window open', heat === 2, heat);
  if (where !== 'finished') check('page heap: how it stopped', null, { where, kind: !dead().length ? 'no end of the engine: time or a step' : dead()[0].code === 3221225477 ? 'access violation' : `other end, code ${dead()[0].code}`, memory: rlogLines().filter((l) => /cannot allocate|out of memory|bad_alloc/i.test(l)).slice(-5) });
  check('page heap: the journey ends without a crash of the engine', !dead().length && where === 'finished', { where, minutes: Math.round((Date.now() - t0) / 60000), crashed: dead().map((e) => ({ code: e.code, msSinceStart: e.msSinceStart })), dumpsRead: read, tables: daTables('ph').length });
  check('page heap: no other R program crashed (dumps read)', read === dead().length, { dumpsRead: read, engineCrashes: dead().length });
  check('page heap: R programs and their channels', null, { programs: chan.length, kinds: [...new Set(chan.map((l) => l.replace(/^\d+ /, '').replace(/[0-9a-f]{8,}/g, '#').slice(0, 170)))].slice(0, 12) });
  rErrors('page heap'); off();
};
// s-<any>: the application is not started; what Windows itself wrote down about programs that crashed on this computer
const CRASH_LOG = `
$ErrorActionPreference = 'SilentlyContinue'
foreach ($n in 'Application Error','Windows Error Reporting') { Get-WinEvent -FilterHashtable @{LogName='Application';ProviderName=$n} -MaxEvents 40 | ForEach-Object { 'EVENT ' + $_.TimeCreated.ToString('o') + ' ' + $_.Id + ' ' + ($_.Message -replace '\\s+',' ') } }
Get-ChildItem 'C:\\ProgramData\\Microsoft\\Windows\\WER',"$env:LOCALAPPDATA\\Microsoft\\Windows\\WER" -Recurse -Filter Report.wer | ForEach-Object { 'REPORT ' + $_.FullName; Get-Content -LiteralPath $_.FullName }
$cdb = 'C:\\Program Files (x86)\\Windows Kits\\10\\Debuggers\\x64\\cdb.exe'
Get-WinEvent -FilterHashtable @{LogName='Application';ProviderName='Application Error'} -MaxEvents 10 | ForEach-Object {
  $m = $_.Message
  if ($m -match 'Faulting application path: (.*)' ) { $app = $Matches[1].Trim() }
  if ($m -match 'Faulting module path: (.*)') { $dll = $Matches[1].Trim() }
  if ($m -match 'Fault offset: 0x([0-9a-fA-F]+)') { $off = $Matches[1] }
  'NEAREST ' + $app + ' | ' + $dll + ' + 0x' + $off
  if ((Test-Path $cdb) -and (Test-Path -LiteralPath $dll)) { $b = [IO.Path]::GetFileNameWithoutExtension($dll) -replace '[^A-Za-z0-9_]','_'; & $cdb -z $dll -c ('.symopt+ 0x40; lm; ln ' + $b + '+0x' + $off + '; u ' + $b + '+0x' + $off + ' L8; q') }
}`;
S.s = async () => {
  if (!WIN) return;
  const script = path.join(L.WORK, 'crash-log.ps1'); fs.writeFileSync(script, CRASH_LOG);
  const text = String(L.sh('pwsh', ['-NoProfile', '-File', script], { timeout: 300000, quiet: true }));
  fs.writeFileSync(path.join(L.OUT, 'windows-crash-log.txt'), text.slice(0, 2000000));
  log('crash log', String(text.length), text.split(/\r?\n/).filter((l) => /^(EVENT|NEAREST)/.test(l)).slice(0, 20));
  crashRecords('s');
};
// Programs started by Electron inherit an error mode in which Windows writes neither an event nor a dump when they crash;
// it is taken away from the engine after its start (nothing else about it changes).
let engineSeen = { starter: 0, pid: 0 };
function letDump() { // beside the journey, so that its pace stays the same
  const last = WIN && events('r-started').pop(); if (!last || last.pid === engineSeen.starter) return;
  const mine = engineSeen = { starter: last.pid, pid: 0 };
  require('child_process').execFile('pwsh', ['-NoProfile', '-File', path.join(L.HERE, 'win.ps1'), 'dumpable', String(last.pid)], { timeout: 60000 }, (e, out, err) => {
    const m = /engine (\d+)/.exec(out || ''); if (m) mine.pid = Number(m[1]);
    log('error mode of the engine', String(out || '').trim(), e ? String(err || e.message).slice(0, 300) : '');
  });
}
const served = () => rlogLines().filter((l) => /Calling server function/.test(l)).length; // 0: the crash came before the omic page's server was called
function crashRecords(tag) {
  if (!WIN) return 0;
  log('WINDOWS CRASH RECORDS', tag, L.sh('pwsh', ['-NoProfile', '-Command', "Get-WinEvent -FilterHashtable @{LogName='Application';ProviderName='Application Error'} -MaxEvents 10 -ErrorAction SilentlyContinue | ForEach-Object { $_.TimeCreated.ToString('o') + ' ' + ($_.Message -replace '\\s+',' ') }"], { quiet: true }));
  const cdb = ['C:\\Program Files (x86)\\Windows Kits\\10\\Debuggers\\x64\\cdb.exe', 'C:\\Program Files\\Windows Kits\\10\\Debuggers\\x64\\cdb.exe'].find((p) => fs.existsSync(p));
  const dumps = fs.existsSync(DUMPS) ? fs.readdirSync(DUMPS).filter((f) => /\.dmp$/.test(f)) : [];
  log('dumps', dumps, 'debugger', String(cdb));
  for (const d of dumps) {
    const text = cdb ? L.sh(cdb, ['-z', path.join(DUMPS, d), '-c', '.ecxr; kn 60; lmf; ~*kn 40; q'], { timeout: 180000, quiet: true }) : '';
    fs.writeFileSync(path.join(L.OUT, `crash-${tag}-${d}.txt`), text.slice(0, 900000)); fs.rmSync(path.join(DUMPS, d), { force: true });
  }
  return cdb ? dumps.length : 0; // without the debugger only the event log names the library: go on trying
}
// r: one project folder, put back to the same content before every try and opened again. r-<route>-stop<n>: as a differential
// analysis left it that was stopped by force after 4 s; r-<route>-done<n>: as ordinary closing after a finished one left it.
S.r = async () => {
  const [, arm, n] = /^(stop|done)(\d+)$/.exec(VARIANT); const times = Number(n);
  project(`r-${KEY}`);
  await upTo('da', { exportToo: true });
  const good = daTables('before'); check(`${arm}: tables before`, good.length > 0, good.length);
  if (arm === 'stop') { await goTab('da'); await clickOnly(T(`${short}-da-run`)); await sleep(4000); log('state at the stop', await page.eval("Object.keys((window.msrDesktop||{}).running||{})").catch((e) => e.message)); L.killAll(); await sleep(4000); L.saveAppLogs('stopped'); } else await closeApp('done');
  const onDiskNow = sameTables(good, daTables('at-the-start')); check(`${arm}: the tables on disk before the first try are those from before`, null, onDiskNow);
  const keep = path.join(L.WORK, 'kept'); copyFolder(PROJECTS, keep);
  log('kept folder', String(files(keep).size), 'files of', String(files(PROJECTS).size));
  const crashed = []; let opened = 0; let ran = times;
  for (let k = 1; k <= times; k++) {
    fs.rmSync(PROJECTS, { recursive: true, force: true, maxRetries: 5, retryDelay: 1000 }); copyFolder(keep, PROJECTS);
    const dead = () => events('r-exited-unexpectedly');
    try {
      await start(); letDump(); let ok = false;
      const go = setup().then(() => { ok = true; }).catch((e) => log('setup', String(k), e.message));
      await Promise.race([go, waitUntil(() => dead().length > 0, 130000)]);
      if (ok) { opened += 1; await sleep(6000); }
    } catch (e) { log('try', String(k), e.message); }
    log('TRY', arm, String(k), dead().length ? `CRASH ${JSON.stringify(dead()[0])}` : 'alive');
    if (dead().length) {
      crashed.push({ try: k, code: dead()[0].code, msSinceStart: dead()[0].msSinceStart }); shot(`r-crash-${k}`); await sleep(5000); const dumped = crashRecords(`${arm}-${k}`);
      check(`${arm}, crash at try ${k}: tables on disk are those from before`, null, sameTables(good, daTables(`after-crash-${k}`)));
      // the user's way on: Restart in the box, the same project, its saved session, the analysis
      const how = events('box').some((b) => /engine stopped/.test(b.message || '')); if (how) await answer(`r-restart-${k}`, 0); else { L.killAll(); await sleep(2000); }
      try {
        if (how) await again(); else await start();
        await setup(); let l = { r: { result: null, shown: 'no saved session in this version: the steps were done again' } };
        await goTab('da');
        if (await noSession('da-load-session')) for (const [n2, f2] of [['import', importData], ['design', design], ['qc', qc], ['norm', normalise]]) await step(`${n2}-after-crash-${k}`, f2);
        else l = await loadSession(`after-crash-${k}`);
        await runDa(`after-crash-${k}`, false);
        const cmp = sameTables(good, daTables(`rerun-${k}`));
        check(`${arm}, crash at try ${k}: after Restart the project opens, its session loads, the analysis gives the same tables`, cmp.same && !l.r.result && !bad(l.r).length, { restartFromTheBox: how, cmp, said: l.r.shown });
      } catch (e) { check(`${arm}, crash at try ${k}: the project can be used again`, false, e.message); shot(`r-after-crash-${k}`); }
      L.killAll(); await sleep(2000); L.saveAppLogs(`crash-${k}`);
      if (dumped) { log('a dump was read: the remaining tries are not run'); ran = k; break; }
    } else await closeApp(`try-${k}`);
  }
  check(`${arm}: crashes out of tries`, crashed.length === 0, { crashes: crashed.length, tries: ran, opened, crashed });
};

L.scenario(ROUTE, async () => {
  log('scenario', ROUTE, 'commit', process.env.MSR_PACKAGE_COMMIT || '');
  if (!S[KIND]) throw new Error(`unknown scenario ${KIND}`);
  if (WIN) log('screen', L.ps('resolution', ...(/small$/.test(VARIANT) ? [1024, 768] : [1920, 1080])));
  dumpsOn();
  project(KEY);
  wide();
  // an engine that crashes by itself: Windows' own record and the dump are read at once, whatever the journey does next
  let read = false;
  const look = WIN && !['r', 'm', 'x', 's', 'hm', 'ks', 'ph'].includes(KIND) && setInterval(() => { if (!read && events('r-exited-unexpectedly').some((e) => e.code > 255)) { read = true; setTimeout(() => crashRecords('engine'), 8000); } }, 5000);
  const dumpLook = WIN && ['j', 'n', 'u', 'e', 'i', 'a', 't'].includes(KIND) && setInterval(letDump, 5000);
  await S[KIND]();
  if (look) clearInterval(look);
  if (dumpLook) clearInterval(dumpLook);
  if (L.procs().length) await closeApp('end');
  fs.writeFileSync(path.join(L.OUT, 'DONE.txt'), `${seq}\n`);
}, 88);
