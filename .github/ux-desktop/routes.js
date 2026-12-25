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
const LANE_ID = { 'aud-lipid': 'lipid_canonical', 'aud-metab': 'metab_lc', 'aud-tmt': 'prot_tmt', 'aud-trx': 'trx_screen', 'nr-tmt': 'prot_tmt', 'nr-limpa': 'prot_dia_limpa', 'nr-trx': 'trx_screen', 'nr-metab': 'metab_lc', 'nr-lipid': 'lipid_canonical', dia: 'prot_dia', limpa: 'prot_dia_limpa', lfq: 'prot_lfq', tmt: 'prot_tmt', metab: 'metab_lc', lipid: 'lipid_canonical', trx: 'trx_screen',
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
use(LANE_ID[ROUTE]);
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
    for (const p of c.filter((x) => x.startsWith(DOWN) || path.dirname(x) === HOME)) { try { const to = path.join(stash, `${nn}-${path.basename(p)}`); fs.renameSync(p, to); r.stashed.push(to); } catch (e) { /* */ } }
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
const SESSION_DIFF = `a <- commandArgs(TRUE)
ns <- loadNamespace("MultiScholaR"); tmp <- tempfile("diag"); dir.create(tmp)
im <- ns$openDIANativeSession(a[1], tmp); base <- a[2]; r <- file.path(base, "results", "proteomics")
roots <- c(source = file.path(base, "scripts", "proteomics"), protein_qc = file.path(r, "protein_qc"), peptide_qc = file.path(r, "peptide_qc"),
  da = file.path(r, "da_proteins"), publication_graphs = file.path(r, "publication_graphs"))
n <- c(absent = 0L, same = 0L, DIFFERENT = 0L)
for (d in im$dependencies) {
  part <- strsplit(d$destination, "/", fixed = TRUE)[[1L]]
  if (!part[[1L]] %in% names(roots)) next
  t <- file.path(roots[[part[[1L]]]], paste(part[-1L], collapse = "/"))
  state <- if (!file.exists(t)) "absent" else if (tools::md5sum(t) == tools::md5sum(d$path)) "same" else "DIFFERENT"
  n[[state]] <- n[[state]] + 1L
  if (state == "DIFFERENT") cat("DIFFERENT", d$destination, "in session", file.size(d$path), "bytes, in project", file.size(t), "bytes, project file written", format(file.mtime(t), "%H:%M:%OS1"), "\\n")
}
cat("counts", paste(names(n), n), "\\n")`;
function diagSession(tag) {
  const archives = [...files(path.join(BASE, 'scripts')).keys()].filter((p) => /\.msdia\.tar$/.test(p)).sort();
  if (!archives.length) return log('SESSION DIFF', tag, 'no session file in the project');
  const script = path.join(L.WORK, 'session-diff.R');
  fs.writeFileSync(script, SESSION_DIFF);
  const out = L.sh(RSCRIPT, ['--vanilla', script, archives[archives.length - 1], BASE], { timeout: 180000 });
  log('SESSION DIFF', tag, path.basename(archives[archives.length - 1]), out.slice(0, 3000));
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

// ---------------------------------------------------------------- how often is "the table or the project changed" shown?
// NR_ARM F: Skip pressed once as soon as the Correlation Filtering sub-tab opens (the export script's order).
//        S: 30 s after the run; sub-tab; the PCA picture awaited, 10 s more; Skip once.
//        D: Run; while the run's progress is shown, sub-tab; Skip once 2, 4, ... 20 s after the press of Run.
// NR_MODE app: the installed application. browser: run_app() of the bundle's R in Chrome.
async function browserStart(dir) {
  const rscript = L.sh('find', [process.env.UX_APPDIR, '-path', '*bin/Rscript']).split('\n')[0];
  const out = fs.openSync(path.join(dir, 'r-output.log'), 'a');
  const server = spawn(rscript, ['--vanilla', '-e', "shiny::runApp(MultiScholaR::run_app(), host='127.0.0.1', port=7788, launch.browser=FALSE)"], { cwd: dir, stdio: ['ignore', out, out], detached: true });
  const end = Date.now() + 120000;
  for (;;) { try { await fetch('http://127.0.0.1:7788', { signal: AbortSignal.timeout(2000) }); break; } catch (e) { if (Date.now() > end) throw new Error('R server did not answer'); await sleep(1000); } }
  const chrome = spawn('google-chrome', ['--remote-debugging-port=9222', '--no-first-run', '--no-default-browser-check', `--user-data-dir=${path.join(dir, 'chrome')}`, '--window-size=1920,1080', 'http://127.0.0.1:7788'], { stdio: 'ignore', detached: true });
  page = (await new L.Page().connect(60000));
  await page.waitFor("window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected() && document.getElementById('proteomics_box')", 120000, 'the Home page');
  await sleep(2000);
  return () => { for (const c of [chrome, server]) { try { process.kill(-c.pid, 'SIGKILL'); } catch (e) { /* gone */ } } };
}
const SKIP = () => `[id="${nid('skip_correlation_filter')}"]`;
const plotState = () => page.eval(`(()=>{const e=document.getElementById(${JSON.stringify(nid('final_qc_plot'))});if(!e)return 'no plot output';const i=e.querySelector('img');return i?'picture '+String(i.src.length):'no picture: '+e.innerText.slice(0,200)})()`);
const progressShown = () => page.eval("!!document.querySelector('.shiny-progress-notification, .shiny-progress-container')");
// A click on a greyed-out button does nothing: what a user does then is wait for it and press it.
async function pressWhenOpen(sel, r) {
  r.control = await state(sel);
  if (r.control.disabled) {
    const t = Date.now();
    await page.waitFor(`(()=>{const e=document.querySelector(${JSON.stringify(sel)});return !!e&&!e.disabled&&!e.classList.contains('disabled')})()`, 180000, 'the button to open again');
    r.greyedFor = (Date.now() - t) / 1000;
  }
  await page.eval(`document.querySelector(${JSON.stringify(sel)}).click()`);
}
// Transcriptomics. D: Apply Filter, sub-tab Finalize QC, "Finalize QC" i seconds after the Apply. S: 30 s after the filter's figures.
async function trxPresses(arm, i, r) {
  await goTab('qc'); await watchNotes();
  const t0 = Date.now();
  await page.eval(`document.querySelector('[data-testid="trx-qc-apply-filter"]').click()`);
  if (arm === 'S') { await sleep(8000); await settle(600000, 4000); await sleep(30000); }
  await page.eval(`document.querySelector('[id="${qcId('trx_qc_tabs')}"] a[data-value="Finalize QC"]').click()`);
  if (arm === 'D') await sleep(Math.max(0, 1000 * i - (Date.now() - t0)));
  r.pressedAt = (Date.now() - t0) / 1000;
  await pressWhenOpen(`[id="${qcId('s4_finalize-finalize_qc')}"]`, r);
  await sleep(3000); await settle(600000, 5000); await sleep(20000); await settle(600000, 5000);
}
// Proteomics. TMT: Run, then Skip as soon as its button can be pressed (odd i) or 5 s into the run (even i).
// DIA with limpa: Run, Apply filter, RUV-III, then the DA tab at once. Both: the DA tab, one press of Run DA Analysis.
const DA = () => `[id="${id('da', 'run_da_analysis')}"]`;
const daStatus = () => page.eval(`(()=>{const e=document.getElementById(${JSON.stringify(id('da', 'da_status'))});return e?e.innerText.replace(/\\s+/g,' ').trim():'no status'})()`);
async function protPresses(arm, i, r) {
  await qc();
  await goTab('norm'); await sleep(5000); await settle(600000, 4000);
  if (!lane.use_limpa) await page.set(nid('ruv_mode'), 'skip');
  await watchNotes();
  const t0 = Date.now();
  const at = () => Math.round((Date.now() - t0) / 100) / 10;
  const click = (sel) => page.eval(`document.querySelector(${JSON.stringify(sel)}).click()`);
  await click(`[data-testid="${short}-norm-run"]`);
  if (lane.use_limpa) {
    await sleep(30000); await settle(600000, 4000);
    await page.set(nid('norm_qc_tabs'), 'Correlation Filtering');
    await page.set(nid('min_pearson_correlation_threshold'), 0.5);
    await click(`[id="${nid('apply_correlation_filter')}"]`); await sleep(20000); await settle();
    r.ruv = await state(`[id="${nid('apply_ruv_covariates')}"]`);
    await click(`[id="${nid('apply_ruv_covariates')}"]`);
    const shown = () => page.eval("Array.from(document.querySelectorAll('.shiny-notification')).map(e=>e.innerText).join(' ')").catch(() => '');
    const end = Date.now() + 600000;
    while (!/RUV/i.test((await readNotes()).toString()) && Date.now() < end) await sleep(500);
    await sleep(5000);
    while (/Applying|Running|Computing/i.test(await shown()) && Date.now() < end) await sleep(500);
  } else {
    await page.set(nid('norm_qc_tabs'), 'Correlation Filtering').catch(() => {});
    if (i % 2 === 0) await sleep(5000);
    else {
      const busy = () => page.eval("Array.from(document.querySelectorAll('.shiny-notification, .progress-message')).some(e=>/Running normali/i.test(e.innerText))");
      await sleep(2000);
      const end = Date.now() + 600000;
      while (await busy().catch(() => true) && Date.now() < end) await sleep(200);
    }
    r.skipAt = at();
    await pressWhenOpen(SKIP(), r);
    r.skipPressedAt = at();
    await sleep(500);
  }
  await click(`[id="${TABSET}"] a[data-value="${TAB.da}"]`);
  await sleep(1500);
  r.onDaTab = { at: at(), status: await daStatus(), button: await state(DA()) };
  if (r.onDaTab.button.disabled) {
    const t = Date.now();
    await page.waitFor(`(()=>{const e=document.querySelector(${JSON.stringify(DA())});return !!e&&!e.disabled&&!e.classList.contains('disabled')})()`, 600000, 'Run DA Analysis to open');
    r.daGreyedFor = (Date.now() - t) / 1000;
    r.statusWhenOpen = await daStatus();
  }
  r.daPressedAt = at();
  await click(DA());
  const from = Date.now() + 240000;
  r.result = 'no result';
  while (Date.now() < from) {
    if (/\[OK\]|Analysis Complete/i.test(await daStatus().catch(() => ''))) { r.result = 'result'; break; }
    await sleep(2000);
  }
  r.statusAfter = await daStatus();
}
async function oneRun(mode, arm, i) {
  const r = { mode, omic, arm, i };
  const dir = path.join(L.WORK, 'nr', `${mode}-${arm}-${i}`);
  fs.mkdirSync(dir, { recursive: true });
  PROJECTS = path.join(dir, 'projects');
  let close = null;
  try {
    if (mode === 'app') { L.killAll(); fs.rmSync(L.logsDir(), { recursive: true, force: true }); await start(); close = async () => { await L.stop(); }; }
    else close = await browserStart(dir);
    await setup(); await importData(); await design();
    if (omic === 'proteomics') {
      await protPresses(arm, i, r);
      r.notes = await readNotes();
      r.screen = await page.eval(SCREEN).catch(() => 'page does not answer');
      shot(`nr-${mode}-${arm}-${i}`);
    } else if (omic === 'transcriptomics') {
      await trxPresses(arm, i, r);
      r.notes = await readNotes();
      r.screen = await page.eval(SCREEN).catch(() => 'page does not answer');
      shot(`nr-${mode}-${arm}-${i}`);
    } else {
    await qc();
    await goTab('norm'); await sleep(5000); await settle(600000, 4000);
    await page.set(nid('apply_itsd'), false); await page.set(nid('norm_method'), 'none'); await page.set(nid('ruv_mode'), 'skip');
    await watchNotes();
    const t0 = Date.now();
    if (arm === 'D') {
      // No wait after either press: `testid` waits for the page to be idle, which is after the run.
      const press = (sel) => page.eval(`document.querySelector(${JSON.stringify(sel)}).click()`);
      await press(`[data-testid="${short}-norm-run"]`);
      const detail = () => page.eval("Array.from(document.querySelectorAll('.shiny-notification, .shiny-progress-notification, .progress-detail, .progress-message')).map(e=>e.innerText).join(' ')");
      const end = Date.now() + 120000;
      while (!/between-sample/i.test(await detail().catch(() => '')) && Date.now() < end) await sleep(100);
      await page.eval(`document.querySelector('[id="${nid('norm_qc_tabs')}"] a[data-value="Correlation Filtering"], #${nid('norm_qc_tabs')} a[data-value="Correlation Filtering"]')?.click()`);
      await sleep(1000 * i);
      r.skipAt = (Date.now() - t0) / 1000;
      r.shownAtPress = String(await detail()).replace(/\s+/g, ' ').slice(0, 300);
      r.runStillShown = /Running normalization pipeline/i.test(r.shownAtPress);
    } else {
      await page.testid(`${short}-norm-run`);
      await sleep(8000); await settle(600000, 4000);
      r.runDoneAfter = (Date.now() - t0) / 1000;
      if (arm === 'S') await sleep(30000);
      await page.set(nid('norm_qc_tabs'), 'Correlation Filtering');
      if (arm === 'S') { await page.waitFor(`document.getElementById(${JSON.stringify(nid('final_qc_plot'))})?.querySelector('img')`, 180000, 'the final PCA picture'); await sleep(10000); }
    }
    r.plotAtPress = await plotState();
    await pressWhenOpen(SKIP(), r);
    await sleep(3000); await settle(600000, 5000); await sleep(30000); await settle(600000, 5000);
    r.plotAfter = await plotState();
    r.notes = await readNotes();
    r.screen = await page.eval(SCREEN).catch(() => 'page does not answer');
    shot(`nr-${mode}-${arm}-${i}`);
    }
  } catch (e) { r.driver = e.message.slice(0, 400); shot(`nr-${mode}-${arm}-${i}-failed`); }
  const lines = mode === 'app' ? rlogLines() : (fs.existsSync(path.join(dir, 'r-output.log')) ? fs.readFileSync(path.join(dir, 'r-output.log'), 'utf8').split(/\r?\n/) : []);
  r.log = lines.filter((l) => /managed action|Error applying|changed while|skip|superseded|_norm_complete|refused|already running|heavy action|DA publication/i.test(l)).map((l) => l.slice(0, 300)).slice(-30);
  r.refused = JSON.stringify([r.notes, r.log]).includes('changed while the step ran');
  try { if (close) await close(); } catch (e) { log('close', e.message); }
  fs.appendFileSync(path.join(L.OUT, 'nr.txt'), `${JSON.stringify(r)}\n`);
  log('NR', mode, omic, arm, String(i), 'da', r.result || '', JSON.stringify(r.onDaTab || null), String(r.daGreyedFor || ''), 'refused', String(r.refused), r.driver || '', JSON.stringify(r.control || null), String(r.greyedFor || ''), r.plotAtPress || '', JSON.stringify(r.notes || []).slice(0, 900));
  fs.rmSync(dir, { recursive: true, force: true });
}
async function countRoute() {
  for (const mode of (process.env.NR_MODES || 'app').split(' ')) for (let i = 1; i <= Number(process.env.NR_RUNS || 10); i += 1) await oneRun(mode, process.env.NR_ARM, i);
}

// ---- audit of the differential analysis repairs, second round
async function auditRoute() {
  const RUN = `[id="${id('da', 'run_da_analysis')}"]`; const t0 = Date.now();
  const all = () => page.eval(`(()=>{const e=document.getElementById(${JSON.stringify(id('da', 'da_status'))});return {status:e?e.innerText.replace(/\\s+/g,' ').trim():'none',visible:!!(e&&e.offsetParent),
    results:Array.from(document.querySelectorAll('[id$="da_summary_stats"]')).map(x=>x.innerText.replace(/\\s+/g,' ').slice(0,400)),gone:!!document.getElementById('shiny-disconnected-overlay')};})()`).catch((e) => ({ err: e.message.slice(0, 200) }));
  let n = 0;
  const say = async (what, extra = {}) => { const r = { what, at: Math.round((Date.now() - t0) / 100) / 10, ...(await all()), button: await state(RUN).catch(() => null), notes: await readNotes(), ...extra };
    fs.appendFileSync(path.join(L.OUT, 'aud.txt'), `${JSON.stringify(r)}\n`); log('AUD', r); n += 1; shot(`aud-${String(n).padStart(2, '0')}-${what}`); await page.eval('window.__uxNotes=[]').catch(() => {}); return r; };
  // A press as a user's click (a greyed-out button does nothing), and a press that reaches the server whatever the button shows.
  const press = () => page.eval(`document.querySelector(${JSON.stringify(RUN)}).click()`);
  let k = 1000; const force = () => { k += 1; return page.eval(`Shiny.setInputValue('${id('da', 'run_da_analysis')}', ${k}, {priority:'event'})`); };
  const tab = (name) => page.eval(`document.querySelector('[id="${TABSET}"] a[data-value="${TAB[name]}"]').click()`);
  const click = (sel) => page.eval(`document.querySelector(${JSON.stringify(sel)}).click()`);
  const calm = async (ms = 5000) => { await sleep(2000); await settle(600000, ms); };
  const tryIt = async (what, fn) => { try { await fn(); } catch (e) { await say(`${what}-driver-failed`, { driver: e.message.slice(0, 300) }); } };
  const setNorm = async () => { if (omic === 'proteomics') await page.set(nid('ruv_mode'), 'skip'); if (/lipid|metab/.test(omic)) { await page.set(nid('apply_itsd'), false); await page.set(nid('norm_method'), 'none'); await page.set(nid('ruv_mode'), 'skip'); } };
  await start(); await setup(); await importData(); await design(); await qc();
  await goTab('da'); await watchNotes(); await say('before-normalisation');
  await tryIt('before', async () => { await force(); await calm(); await say('before-normalisation-pressed'); });
  await goTab('norm'); await sleep(5000); await settle(600000, 4000); await setNorm(); await watchNotes();
  await tryIt('running', async () => {
    await click(`[data-testid="${short}-norm-run"]`); await sleep(1500); await tab('da'); await sleep(2500); await say('norm-running');
    await force(); await sleep(2500); await say('norm-running-forced');
    await sleep(6000); await force(); await sleep(1500); await say('norm-running-forced-2'); await calm(6000); await say('norm-finished'); });
  await tryIt('pending', async () => { await force(); await calm(); await say('after-norm-forced'); });
  if (omic !== 'transcriptomics') {
    await tryIt('empty', async () => { await goTab('norm'); await page.set(nid('norm_qc_tabs'), 'Correlation Filtering'); await page.set(nid('min_pearson_correlation_threshold'), 1); await click(`[id="${nid('apply_correlation_filter')}"]`); await calm(6000); await say('threshold-1-applied');
      await tab('da'); await calm(); await say('threshold-1-da'); await force(); await calm(6000); await say('threshold-1-forced'); });
    await tryIt('skip', async () => { await goTab('norm'); await click(`[id="${nid('skip_correlation_filter')}"]`); await sleep(400); await tab('da'); await sleep(300); await force(); await sleep(1200); await say('skip-then-forced'); await calm(8000); await say('skip-then-forced-later'); });
    await tryIt('skip-press', async () => { const s = await state(RUN); await press(); await sleep(300); await press(); await force(); await sleep(1500); await say('two-presses', { before: s }); await calm(10000); await say('two-presses-later'); });
  } else await tryIt('two', async () => { await press(); await sleep(300); await press(); await force(); await sleep(1500); await say('two-presses'); await calm(10000); await say('two-presses-later'); });
  await tryIt('quiet', async () => { // leave the DA running, start the Normalization tab's picture again, press Run while it is drawn
    await goTab('norm'); if (omic !== 'transcriptomics') { await page.set(nid('norm_qc_tabs'), 'Correlation Filtering'); await click(`[id="${nid('skip_correlation_filter')}"]`); } for (let i = 0; i < 6; i += 1) { await sleep(700); await force(); } await sleep(1000); await tab('da'); await say('six-presses-over-the-picture'); await calm(12000); await say('six-presses-later'); });
  await tryIt('ack', async () => { if (await page.has(id('da', 'acknowledge_qvalue_warning'))) { await page.clickId(id('da', 'acknowledge_qvalue_warning')); await calm(); await say('acknowledged'); } });
  await tryIt('last', async () => { await tab('da'); await press(); await calm(10000); await say('last-press'); });
  await tryIt('volcano', async () => { await page.eval(`Array.from(document.querySelectorAll('a')).filter(a=>a.offsetParent&&/volcano/i.test(a.innerText)).forEach(a=>a.click())`); await page.set(id('da', 'volcano_interactive'), true); await calm(8000);
    const f = await page.eval(`Array.from(document.querySelectorAll('iframe')).map(i=>{try{const d=i.contentDocument;return {text:d.body.innerText.replace(/\\s+/g,' ').slice(0,300),svg:d.querySelectorAll('svg').length,canvas:d.querySelectorAll('canvas').length,marks:d.querySelectorAll('svg path').length,h:i.offsetHeight}}catch(e){return 'blocked '+e.message}})`); await say('interactive-volcano', { frames: f }); });
  if (omic !== 'proteomics') await tryIt('undo', async () => { const b = await page.eval(`Array.from(document.querySelectorAll('button')).filter(e=>/revert_(filter|samples|duplicates)$/.test(e.id)).map(e=>e.id)`); await goTab('qc'); await click(`[id="${b[0]}"]`); await calm(); await tab('da'); await calm(); await say('undone', { with: b[0] }); await force(); await calm(8000); await say('undone-forced'); });
  else await tryIt('undo', async () => { await goTab('qc'); const b = id('qc', 'protein_qc-replicate_filter-revert_protein_replicate_filter'); await page.set(qcId('protein_qc-protein_filter_tabs'), 'Protein Replicate Filter'); await sleep(2000); await click(`[id="${b}"]`); await sleep(2500); await say('undo-asked', { modal: await page.eval(SCREEN) }); await click(`[id="${b}_confirm"]`); await calm(); await tab('da'); await calm(); await say('undone'); await force(); await calm(8000); await say('undone-forced'); });
  fs.writeFileSync(path.join(L.OUT, 'rlog.txt'), rlogLines().filter((l) => !/DEBUG/.test(l)).slice(-1500).join('\n'));
}

L.scenario(ROUTE, async () => {
  log('tested commit of the application', process.env.MSR_PACKAGE_COMMIT || 'see VERSION in the shell log');
  await (ROUTE.startsWith('aud-') ? auditRoute() : ROUTE.startsWith('nr-') ? countRoute() : ROUTE.startsWith('s4-') ? s4Repeat() : ROUTE.endsWith('-save') ? saveOrderRoute() : /a[23]$/.test(L.OUT) ? loadRoute() : reRoute());
  await L.stop();
  fs.writeFileSync(path.join(L.OUT, 'DONE'), `${seq}\n`);
}, ROUTE.startsWith('nr-') ? 160 : 85);
