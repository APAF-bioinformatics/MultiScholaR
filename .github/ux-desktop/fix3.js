'use strict';
// Repair lane "desktop", follow-up: merged tree (desktop, shell and export fixes) in the INSTALLED application. node fix3.js <scenario>
// Boxes are the real ones (no test log): read from the pictures, answered with the keyboard.
const fs = require('fs');
const os = require('os');
const path = require('path');
const { spawn } = require('child_process');
const L = require('./lib');
const F = require('./flow');
const { sleep, log, shot, key, WIN } = L;
const HOME = os.homedir();
const projects = (name) => path.join(L.WORK, 'projects', name);
const userData = WIN ? path.join(process.env.APPDATA, 'MultiScholaR') : path.join(process.env.XDG_CONFIG_HOME || path.join(HOME, '.config'), 'MultiScholaR');

// every shell log of this scenario (a restart writes a new one)
function events(name) {
  const dir = L.logsDir();
  if (!fs.existsSync(dir)) return [];
  return fs.readdirSync(dir).filter((f) => f.startsWith('shell-')).sort().flatMap((f) => fs.readFileSync(path.join(dir, f), 'utf8').split('\n').filter(Boolean)
    .map((l) => { try { return JSON.parse(l); } catch (e) { return {}; } })).filter((e) => !name || e.event === name);
}
const boxLog = (tag) => log('boxes so far', tag, events('box').map((e) => [e.title, e.message, e.buttons]));
const running = () => L.procs().length;
// the box in front: the smallest window of the application's own processes
function boxWindow() {
  const pids = new Set(L.procs().map((p) => p.pid));
  return L.windows().filter((w) => pids.has(w.pid) && w.w > 100 && w.h > 60).sort((a, b) => a.w * a.h - b.w * b.h)[0];
}
// press the button `tabs` steps after the first one (0: the default button)
async function answer(tag, tabs = 0) {
  await sleep(1500); shot(`${tag}-box`); L.logWindows(`${tag} box`); boxLog(tag);
  const w = boxWindow();
  // Windows: the new box already has the keyboard; activating it by script moves the focus to its title bar
  if (w && !WIN) L.sh('wmctrl', ['-i', '-a', w.id]);
  await sleep(600);
  for (let i = 0; i < tabs; i++) { key('tab'); await sleep(300); }
  key('enter'); await sleep(2500);
  log('after answering', tag, { processes: running() });
}
const desktop = async (page, tag) => log('window.msrDesktop', tag, await page.eval('window.msrDesktop').catch((e) => e.message));
const connect = async () => L.ready();
async function waitGone(ms = 30000) { const end = Date.now() + ms; while (Date.now() < end && running()) await sleep(500); return running() === 0; }
async function closeExpectingNoBox(tag) {
  const before = events('box').length;
  L.closeWindow(); await sleep(2500); shot(`${tag}-after-close`);
  const gone = await waitGone();
  log('CLOSE without a question', tag, { gone, newBoxes: events('box').length - before });
  if (!gone) L.killAll();
}
async function askOnClose(tag, how = 'button') {
  const before = events('close-question').length;
  if (how === 'keys') { L.focusApp(); await sleep(300); key(WIN ? 'f4' : 'ctrlq'); } else L.closeWindow();
  await sleep(4000);
  log('CLOSE asked', tag, events('close-question').slice(before).map((e) => e.message), { processes: running() });
}
async function startWithPictures(prefix) {
  const state = L.launch();
  let n = 0; const end = Date.now() + 240000;
  while (Date.now() < end && state.exit === undefined) {
    const t = (await L.Page.targets()).find((x) => x.type === 'page');
    if (t && t.url.startsWith('http')) break;
    if (L.appWindow() && n < 3) shot(`${prefix}-starting-${++n}`);
    await sleep(n ? 700 : 150);
  }
  return { state, page: await L.ready() };
}

const S = {};

const downloads = () => path.join(HOME, 'Downloads');
const listing = () => new Set(fs.existsSync(downloads()) ? fs.readdirSync(downloads()) : []);
async function save(page, tag, press) {
  const before = listing();
  await press(); await sleep(6000);
  const saveWindow = (w) => /^save|^https?:/i.test(w.title);
  const dialog = L.windows().find(saveWindow);
  shot(`d-${tag}-save-window`); log(tag, 'save window', dialog ? dialog.title : 'none seen');
  if (dialog) { if (WIN) key('enter'); else { L.xdo('mousemove', String(dialog.x + dialog.w - 42), String(dialog.y + dialog.h - 44)); L.xdo('click', '1'); } await sleep(6000); }
  const added = [...listing()].filter((f) => !before.has(f));
  log(tag, 'new files', added.map((f) => [f, fs.statSync(path.join(downloads(), f)).size]));
  if (added.length) await answer(`d-${tag}-saved`, 0);
  await page.notes(`${tag} after download`);
  log('page address after download', tag, await page.eval('location.href').catch((e) => e.message));
}


const unsaved = async (page, tag) => { await sleep(5000); log('UNSAVED', tag, await page.eval('(window.msrDesktop||{}).unsaved || []').catch((e) => e.message)); };
const busyWait = async (page, ms = 600000) => { await sleep(3000); await page.idle(4000, ms); };
const clear = async (page) => page.waitFor("!Array.from(document.querySelectorAll('.shiny-notification')).some(n=>/^\\W*Applying /.test(n.innerText.trim()))", 600000, 'the running step');
const centre = (page, script) => page.eval(`(()=>{const e=${script};if(!e)return null;e.scrollIntoView({block:'center'});const r=e.getBoundingClientRect();return {x:r.left+r.width/2,y:r.top+r.height/2,label:(e.innerText||e.id||'').trim()}})()`);
const pressAt = async (page, p) => { for (const type of ['mouseMoved', 'mousePressed', 'mouseReleased']) await page.send('Input.dispatchMouseEvent', { type, x: p.x, y: p.y, button: type === 'mouseMoved' ? 'none' : 'left', clickCount: 1 }); };

// G6-08, G6-09, the export clearing the question, the S4 file, and shell's "Start another project"
S.flow = async () => {
  fs.mkdirSync(downloads(), { recursive: true });
  const dir = projects('flow');
  const { page } = await L.start();
  await F.home(page);
  await F.setup(page, 'evidence', dir);
  F.uniprotCache(dir, 'evidence');
  await page.notes('setup done');
  for (const name of ['fasta', 'search']) {
    const at = await centre(page, `Array.from(document.querySelectorAll('button.shinyFiles')).find(e=>e.offsetParent&&/${name}/.test(e.id))`);
    log('browse button', name, at);
    if (!at) continue;
    await pressAt(page, at); await sleep(6000); shot(`g-file-window-${name}`); L.logWindows(`file window ${name}`);
    key('esc'); await sleep(2500);
  }
  await F.importData(page, F.small);
  await F.design(page);
  await F.qc(page);
  await F.tab(page, 'normalization');
  await sleep(25000); await page.idle(4000, 600000); await clear(page);
  await page.testid('prot-norm-run'); await sleep(30000); await page.idle(4000, 600000); await clear(page);
  await page.set(F.id.norm('norm_qc_tabs'), 'Correlation Filtering');
  await page.set(F.id.norm('min_pearson_correlation_threshold'), 0.5);
  await page.clickId(F.id.norm('apply_correlation_filter')); await sleep(20000); await busyWait(page); await clear(page);
  await page.clickId(F.id.norm('apply_ruv_covariates')); await sleep(30000); await busyWait(page); await clear(page);
  await unsaved(page, 'normalised');
  await page.testid('prot-norm-export-session'); await sleep(10000); await busyWait(page);
  await page.notes('after export'); await unsaved(page, 'exported');
  await F.da(page); await unsaved(page, 'after DA');
  await askOnClose('f-after-da'); await answer('f-after-da', 0);
  await F.tab(page, 'normalization'); await sleep(5000); await page.idle(4000, 300000);
  await page.testid('prot-norm-export-session'); await sleep(10000); await busyWait(page);
  await unsaved(page, 'second export');
  await save(page, 's4', () => page.realClick(`[id="${F.id.norm('export_s4_compatibility')}"]`));
  await F.tab(page, 'da'); await sleep(4000); await page.idle(4000, 300000);
  await page.set(F.id.da('da_results_tabs'), 'DA Results Table'); await sleep(6000);
  const csv = await centre(page, "Array.from(document.querySelectorAll('.buttons-csv')).find(e=>e.offsetParent)");
  log('table CSV button', csv);
  if (csv) await save(page, 'table-csv', () => pressAt(page, csv));
  log('window title after the table', await page.eval('document.title'));
  await page.set(F.id.da('da_results_tabs'), 'Volcano Plot'); await sleep(8000);
  const frame = `document.querySelector('[id="${F.id.da('volcano_glimma')}"] iframe')`;
  const inFrame = (find) => page.eval(`(()=>{const f=${frame};if(!f)return null;const b=${find};if(!b)return null;b.scrollIntoView({block:'center'});const r=b.getBoundingClientRect(),o=f.getBoundingClientRect();return {x:o.left+r.left+r.width/2,y:o.top+r.top+r.height/2,label:b.innerText.trim()}})()`);
  await page.eval(`(()=>{const f=${frame};if(f)f.scrollIntoView({block:'start'})})()`); await sleep(1500);
  const open = await inFrame("Array.from(f.contentDocument.querySelectorAll('button')).find(e=>/save plot/i.test(e.innerText))");
  if (open) {
    await pressAt(page, open); await sleep(1500);
    const png = await inFrame("Array.from(f.contentDocument.querySelectorAll('a')).find(e=>/png/i.test(e.innerText||''))");
    log('png item', png);
    if (png) await save(page, 'volcano-png', () => pressAt(page, png));
  }
  // Shell lane's "Start another project", with work that was not exported
  await F.tab(page, 'da'); await sleep(3000);
  await page.testid('prot-da-run'); await sleep(3000); await busyWait(page);
  await unsaved(page, 'DA run again');
  const before = events('box').length;
  await page.eval(`(()=>{const a=document.querySelector('a[data-value="home"]');if(a)a.click()})()`); await sleep(3000);
  await page.testid('btn-start-analysis'); await sleep(3000); shot('f-start-another-box');
  await page.testid('btn-start-other-project'); await sleep(20000);
  const fresh = await L.ready(); await sleep(8000);
  shot('f-fresh-session');
  log('fresh session', { newBoxes: events('box').length - before, desktop: await fresh.eval('window.msrDesktop'),
    banner: await fresh.eval("!!document.getElementById('msr-disconnect-box')"), gone: events('render-process-gone').length, processes: running() });
  await closeExpectingNoBox('f-fresh-session');
};

// G1-36 for the integration, in the app
S.integ = async () => {
  const dir = projects('integ');
  const corpus = path.resolve(L.HERE, '..', '..', 'tests', 'testdata', 'integration', 'corpus');
  const { page } = await L.start();
  await page.testid('tile-integration');
  await page.testid('btn-start-analysis');
  await page.waitFor("document.getElementById('project_dir')", 30000, 'the setup window');
  await sleep(1000);
  fs.mkdirSync(dir, { recursive: true });
  await page.set('experiment_label', 'evidence'); await page.set('project_dir', dir.replace(/\\/g, '/'));
  await page.testid('btn-confirm-setup'); await sleep(8000);
  for (const omic of ['lipidomics', 'metabolomics', 'proteomics', 'transcriptomics']) {
    fs.cpSync(path.join(corpus, omic), path.join(dir, 'evidence', 'integration', omic), { recursive: true });
  }
  await page.testid('integration-import-rescan'); await busyWait(page);
  await page.testid('integration-import-commit'); await sleep(5000); await busyWait(page);
  await page.notes('after import'); shot('i-imported');
  const goTo = async (re) => { log('tab', String(await page.eval(`(()=>{const a=Array.from(document.querySelectorAll('[id="integration_workflow-integration_tabs"] a[data-value]')).find(x=>${re}.test(x.innerText));if(!a)return 'none';a.click();return a.getAttribute('data-value')})()`))); await sleep(5000); await busyWait(page); };
  await goTo('/match/i');
  await page.testid('integration-alignment-confirm'); await busyWait(page); await page.notes('after matching'); shot('i-matched');
  await goTo('/model|train/i');
  await unsaved(page, 'before training');
  await page.testid('integration-model-run');
  await page.waitFor("((window.msrDesktop||{}).unsaved||[]).length>0", 900000, 'a trained model that is not saved');
  await busyWait(page); shot('i-trained'); await page.notes('after training');
  await unsaved(page, 'trained');
  await askOnClose('i-trained'); await answer('i-trained', 0);
  await goTo('/result/i');
  await sleep(10000); await busyWait(page);
  await page.testid('integration-results-save'); await sleep(10000); await busyWait(page);
  await page.notes('after saving'); shot('i-saved');
  await unsaved(page, 'results saved');
  await closeExpectingNoBox('i-saved');
};

// A second export after a DIA analysis: the window then closes without a question (a real close, not only the state).
S.second = async () => {
  const dir = projects('second');
  const { page } = await L.start();
  await F.home(page);
  await F.setup(page, 'evidence', dir);
  F.uniprotCache(dir, 'evidence');
  await F.importData(page, F.small);
  await F.design(page);
  await F.qc(page);
  await F.tab(page, 'normalization');
  await sleep(25000); await page.idle(4000, 600000); await clear(page);
  await page.testid('prot-norm-run'); await sleep(30000); await page.idle(4000, 600000); await clear(page);
  await page.set(F.id.norm('norm_qc_tabs'), 'Correlation Filtering');
  await page.set(F.id.norm('min_pearson_correlation_threshold'), 0.5);
  await page.clickId(F.id.norm('apply_correlation_filter')); await sleep(20000); await busyWait(page); await clear(page);
  await page.clickId(F.id.norm('apply_ruv_covariates')); await sleep(30000); await busyWait(page); await clear(page);
  await page.testid('prot-norm-export-session'); await sleep(10000); await busyWait(page);
  await unsaved(page, 'exported');
  await F.da(page); await unsaved(page, 'after DA');
  await askOnClose('s-after-da'); await answer('s-after-da', 0);
  await F.tab(page, 'normalization'); await sleep(5000); await page.idle(4000, 300000);
  await page.testid('prot-norm-export-session'); await sleep(10000); await busyWait(page);
  await unsaved(page, 'second export'); shot('s-second-export');
  await closeExpectingNoBox('s-second-export');
};

// Audit minor 4 and M2: one SIGTERM to the main process, with unsaved work and with a step running; the project reopens.
const sigterm = async (tag) => {
  const pid = events('start').slice(-1)[0].pid;
  const t = Date.now(); process.kill(pid, 'SIGTERM');
  const gone = await waitGone(30000);
  log('SIGTERM', tag, { pid, gone, ms: Date.now() - t, left: L.shortProcs(), boxes: events('box').map((e) => e.message), signal: events('terminate-signal').length });
  if (!gone) { shot(`${tag}-still-running`); L.killAll(); await sleep(2000); }
};
S.term = async () => {
  const dir = projects('term');
  let { page } = await L.start();
  await F.home(page);
  await F.setup(page, 'evidence', dir);
  F.uniprotCache(dir, 'evidence');
  // peptide checkpoints exist on the DIA route, not on DIA with limpa
  await F.importFields(page, F.small); await page.set(F.id.imp('dia_route'), 'DIA'); await sleep(1000);
  await page.testid('prot-import-process'); await sleep(3000); await busyWait(page); await page.notes('after import');
  await F.design(page);
  await F.qc(page, 'peptide_qc-rollup-apply_rollup');
  await unsaved(page, 'before the checkpoint');
  const save = `#${F.P}save_peptide_checkpoint`;
  log('checkpoint button shown', await page.eval(`(()=>{const b=document.querySelector('${save}');return !!b&&b.offsetParent!==null})()`));
  await page.clickId(`${F.P}save_peptide_checkpoint`); await sleep(5000); await busyWait(page); await page.notes('checkpoint saved');
  await unsaved(page, 'checkpoint saved'); shot('t-checkpoint');
  await F.tab(page, 'qc'); await page.clickId(F.id.qc('peptide_qc-rollup-apply_rollup')); await sleep(3000); await busyWait(page); await clear(page);
  await unsaved(page, 'a step after the checkpoint');
  await sigterm('unsaved');
  ({ page } = await L.start());
  await F.home(page); await F.setup(page, 'evidence', dir, { pictures: 't' });
  log('REOPENED after SIGTERM with unsaved work', await page.eval('!!document.querySelector(\'[data-testid="prot-tab-setup"]\')'));
  await F.importFields(page, F.bigData());
  await page.testid('prot-import-process');
  for (let i = 0; i < 100; i++) { if (await page.eval("document.documentElement.classList.contains('shiny-busy')||Object.keys((window.msrDesktop||{}).running||{}).length>0").catch(() => false)) break; await sleep(100); }
  log('at the signal', await page.eval("({busy: document.documentElement.classList.contains('shiny-busy'), running: (window.msrDesktop||{}).running})").catch((e) => e.message));
  shot('t-running');
  await sigterm('step-running');
  ({ page } = await L.start());
  await F.home(page); await F.setup(page, 'evidence', dir);
  log('REOPENED after SIGTERM with a step running', await page.eval('!!document.querySelector(\'[data-testid="prot-tab-setup"]\')'));
  await F.importData(page, F.small);
  await unsaved(page, 'imported again'); shot('t-reopened');
  L.killAll();
};

// M1: a disk without hard links (exFAT, mounted by the workflow): a warning at setup, DIA refused before any work.
S.disk = async () => {
  const { page } = await L.start();
  await F.home(page);
  await page.set('experiment_label', 'evidence'); await page.set('project_dir', '/mnt/usb');
  await page.testid('btn-confirm-setup'); await sleep(6000);
  await page.notes('setup on exFAT'); shot('d-setup');
  await F.importFields(page, F.small);
  await page.testid('prot-import-process'); await sleep(15000); await busyWait(page);
  await page.notes('import on exFAT'); shot('d-import');
  log('tree', require('child_process').execSync('find /mnt/usb -type f | head -40').toString());
  L.killAll();
};

const name = process.argv[2];
if (!S[name]) { console.error(`unknown scenario ${name}`); process.exit(2); }
if (!WIN) L.sh('bash', ['-c', `source "${path.join(L.HERE, 'display.sh')}" 1920 1080`]);
else L.ps('resolution', 1920, 1080);
L.scenario(name, S[name], Number(process.env.UX_MINUTES || 45));
