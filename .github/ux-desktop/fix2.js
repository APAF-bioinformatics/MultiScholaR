'use strict';
// Repair lane "desktop": the changed behaviour in the INSTALLED application. node fix2.js <scenario>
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

// G6-04, G6-06, G6-09, G6-12 (second start while closing)
S.window = async () => {
  let { page } = await startWithPictures('w-first');
  await sleep(1500); shot('w-first-page');
  await page.click('#dark_mode_toggle'); await sleep(1500);
  log('theme chosen', await page.eval("document.body.classList.contains('dark-mode')?'dark':'light'"));
  const w = L.appWindow();
  if (!WIN) L.sh('wmctrl', ['-i', '-r', w.id, '-e', '0,100,100,1200,720']);
  await sleep(1000); L.logWindows('before close');
  await closeExpectingNoBox('w-nothing-open');
  log('window.json', fs.existsSync(path.join(userData, 'window.json')) ? fs.readFileSync(path.join(userData, 'window.json'), 'utf8') : 'absent');
  ({ page } = await startWithPictures('w-second'));
  await sleep(1500); shot('w-second-page'); L.logWindows('second start');
  log('theme after restart', await page.eval("document.body.classList.contains('dark-mode')?'dark':'light'"));
  await F.home(page);
  log('default project folder', await page.eval("document.getElementById('project_dir').value").then((v) => v.replace(HOME.replace(/\\/g, '/'), '<home>')));
  shot('w-setup-window');
  const box = await page.eval(`(()=>{const e=document.getElementById('experiment_label');e.value='some text';const r=e.getBoundingClientRect();return {x:r.left+60,y:r.top+r.height/2,ih:innerHeight}})()`);
  const win = L.appWindow();
  const border = WIN ? 8 : 0;
  const top = WIN ? win.y + win.h - border - box.ih : win.y + (win.h - box.ih);
  L.focusApp(); await sleep(500);
  L.rightClickAt(Math.round(win.x + border + box.x), Math.round(top + box.y)); await sleep(1500);
  shot('w-right-click'); key('esc'); await sleep(500);
  // a second start while the first is closing
  L.closeWindow(); await sleep(150);
  L.launch(); await sleep(25000); shot('w-start-while-closing'); L.logWindows('start while closing');
  log('start while closing', { processes: running(), starts: events('start').length, second: events('second-instance').length });
  if (running()) await L.stop();
};

// G6-01: the page's process dies
S.crash = async () => {
  let { page } = await L.start();
  await F.home(page);
  for (const p of L.rendererProcs()) L.kill(p.pid);
  await sleep(3000);
  await answer('c-crashed', 0); // Restart is the first button
  await sleep(12000); shot('c-restarted'); L.logWindows('restarted');
  page = await connect();
  log('restarted', { starts: events('start').length, gone: events('render-process-gone').length });
  await closeExpectingNoBox('c-after-restart');
};

// G6-01 and G1-36: a page that does not answer can be closed
S.hang = async () => {
  const freeze = (page, s) => page.eval(`(()=>{const end=Date.now()+${s * 1000};while(Date.now()<end){}return 1})()`, 2000).catch(() => {});
  let { page } = await L.start();
  await F.home(page);
  freeze(page, 120); await sleep(2000);
  await askOnClose('h-close-while-frozen');
  await answer('h-close-while-frozen', 1);
  log('frozen page closed', await waitGone(20000));
  L.killAll();
  ({ page } = await L.start());
  await F.home(page);
  freeze(page, 60); await sleep(45000);
  shot('h-not-answering'); L.logWindows('not answering'); boxLog('not answering');
  await sleep(30000);
  shot('h-answering-again'); L.logWindows('answering again'); log('the box after the page answers again', { window: (boxWindow() || {}).title });
  await closeExpectingNoBox('h-answering-again');
};

// G6-03, G6-07 (engine stops after and during the start)
S.engine = async () => {
  await L.start();
  for (const p of L.rProcs()) L.kill(p.pid);
  await sleep(3000);
  await answer('e-engine-stopped', 0);
  await sleep(12000); shot('e-restarted');
  await connect();
  log('after restart', { boxes: events('box').length, starts: events('start').length });
  await closeExpectingNoBox('e-after-restart');
  const before = events('box').length;
  L.launch();
  const end = Date.now() + 60000;
  while (Date.now() < end && !L.rProcs().length) await sleep(200);
  await sleep(700);
  for (const p of L.rProcs()) L.kill(p.pid);
  await sleep(4000);
  log('engine killed during start: boxes', events('box').length - before);
  await answer('e-start-failed', 0);
  log('exited', await waitGone());
};

// G6-05
S.lowmem = async () => {
  const target = 3.0 * 1024 ** 3;
  const hog = spawn(process.execPath, ['-e', `const fs=require('fs'),os=require('os');const keep=[];const avail=()=>process.platform==='linux'?1024*Number(/MemAvailable:\\s+(\\d+)/.exec(fs.readFileSync('/proc/meminfo','utf8'))[1]):os.freemem();
    while(avail()>${target}){const b=Buffer.allocUnsafe(256*1024*1024);b.fill(7);keep.push(b);}console.log('holding',keep.length*256,'MiB');setInterval(()=>{for(const b of keep)for(let i=0;i<b.length;i+=1048576)b[i]^=1;},5000);`], { stdio: ['ignore', 'pipe', 'pipe'] });
  try {
    await new Promise((res, rej) => { hog.stdout.once('data', (d) => { log('memory', String(d).trim()); res(); }); setTimeout(() => rej(new Error('memory hog timed out')), 180000); });
    await L.start();
    await sleep(3000);
    await answer('m-low-memory', 0);
    shot('m-title'); L.logWindows('low memory title');
    await closeExpectingNoBox('m-low-memory');
  } finally { hog.kill('SIGKILL'); }
};

const barFile = async () => {
  const page = await new L.Page().connect(5000);
  const at = await page.eval('[screenX, screenY]');
  L.focusApp(); await sleep(500);
  if (WIN) { L.ps('lclick', at[0] + 22, at[1] + 42); await sleep(900); shot('p-file-menu'); key('down'); await sleep(300); key('enter'); }
  else { L.xdo('mousemove', String(at[0] + 16), String(at[1] + 13)); L.xdo('click', '1'); await sleep(900); shot('p-file-menu'); L.xdo('mousemove', String(at[0] + 90), String(at[1] + 44)); L.xdo('click', '1'); }
  await sleep(2500);
};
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

// G1-36 during a managed step: close while its worker runs
S.worker = async () => {
  const data = F.bigData(6000, 6);
  const dir = projects('worker');
  const { page } = await L.start();
  await F.home(page);
  await F.setup(page, 'evidence', dir);
  F.uniprotCache(dir, 'evidence');
  await F.importData(page, data);
  await F.design(page);
  const action = await F.qc(page, 'peptide_qc-qvalue_filter-apply_qvalue_filter');
  await sleep(90000); await page.idle(5000, 600000); // the QC tab draws its own figures first
  const read = () => page.eval(`({busy:document.documentElement.classList.contains('shiny-busy'),running:Object.keys((window.msrDesktop||{}).running||{}),
    notices:Array.from(document.querySelectorAll('.shiny-notification')).map(n=>n.innerText.trim().replace(/\\s+/g,' ').slice(0,120))})`, 5000).catch((e) => ({ error: e.message }));
  log('before the step', await read());
  await page.eval(`document.querySelector('[id="${action}"]').click()`);
  const t = Date.now();
  let seen = 0;
  while (Date.now() - t < 180000) {
    const now = await read();
    log('step', `${((Date.now() - t) / 1000).toFixed(0)} s`, now);
    seen = (now.notices || []).some((n) => /Applying|Running/.test(n)) ? seen + 1 : 0;
    if (seen >= 2) break;
    await sleep(1000);
  }
  await askOnClose('k-step-running');
  log('state at the question', await read());
  await answer('k-step-running', 0);
  await sleep(5000);
  log('after keeping it open', await read(), 'processes', running());
  await page.waitFor("!Array.from(document.querySelectorAll('.shiny-notification')).some(n=>/^\\W*Applying /.test(n.innerText.trim()))", 600000, 'the step');
  await page.idle(5000, 600000);
  log('step finished', await read()); await page.notes('after the step'); shot('k-finished');
  // and stopping it
  const next = await F.qc(page, 'peptide_qc-rollup-apply_rollup');
  await sleep(30000); await page.idle(5000, 600000);
  await page.eval(`document.querySelector('[id="${next}"]').click()`); await sleep(3000);
  log('second step', await read());
  await askOnClose('k-stop', 'keys');
  await answer('k-stop', 1);
  log('stop the step and close', { gone: await waitGone(60000), processes: running() });
};

// Where the time goes between pressing a QC button and the step starting: the frames of the page's socket and R's CPU time.
S.qcdelay = async () => {
  const dir = projects('qcdelay');
  const { page } = await L.start();
  await F.home(page);
  await F.setup(page, 'evidence', dir);
  F.uniprotCache(dir, 'evidence');
  await F.importData(page, F.small);
  await F.design(page);
  let frames = 0;
  page.onevent = (d) => {
    const way = d.method === 'Network.webSocketFrameSent' ? 'sent' : d.method === 'Network.webSocketFrameReceived' ? 'got' : null;
    if (!way) return;
    const text = String((d.params.response || {}).payloadData || '');
    if (frames++ < 4000) log('frame', way, String(text.length), text.slice(0, 160).replace(/\s+/g, ' '));
  };
  await page.send('Network.enable');
  const cpu = () => L.sh('bash', ['-c', "ps -eo pid,ppid,stat,pcpu,cputime,rss,comm --sort=-cputime | grep -E ' R$|Rscript| R ' | head -6"], { quiet: true });
  const read = () => page.eval(`({busy:document.documentElement.classList.contains('shiny-busy'),hidden:document.visibilityState,
    notices:Array.from(document.querySelectorAll('.shiny-notification')).map(n=>n.innerText.trim().replace(/\\s+/g,' ').slice(0,100))})`, 4000).catch((e) => ({ error: e.message }));
  const action = await F.qc(page, 'peptide_qc-qvalue_filter-apply_qvalue_filter');
  await page.idle(3000, 600000);
  log('at the click', await read(), cpu());
  await page.eval(`document.querySelector('[id="${action}"]').click()`);
  const t = Date.now();
  while (Date.now() - t < 240000) {
    await sleep(5000);
    const now = await read();
    log('after', `${((Date.now() - t) / 1000).toFixed(0)} s`, now, cpu());
    if ((now.notices || []).some((n) => /finished|saved|Error/i.test(n))) break;
  }
  shot('q-end');
};

// G1-36 (finished, exported), G6-08, G6-09 (project folder), G6-15, G6-16
S.prot = async () => {
  fs.mkdirSync(downloads(), { recursive: true });
  const dir = projects('prot');
  const { page } = await L.start();
  const idle = async (ms = 600000) => { await sleep(3000); await page.idle(4000, ms); };
  const clear = async () => page.waitFor("!Array.from(document.querySelectorAll('.shiny-notification')).some(n=>/^\\W*Applying /.test(n.innerText.trim()))", 600000, 'the running step');
  await F.home(page);
  await F.setup(page, 'evidence', dir);
  F.uniprotCache(dir, 'evidence');
  await F.importData(page, F.small);
  await F.design(page);
  await F.qc(page);
  await desktop(page, 'after QC');
  await F.tab(page, 'normalization');
  await sleep(25000); await page.idle(4000, 600000); await clear();
  await page.testid('prot-norm-run'); await sleep(30000); await page.idle(4000, 600000); await clear();
  await page.set(F.id.norm('norm_qc_tabs'), 'Correlation Filtering');
  await page.set(F.id.norm('min_pearson_correlation_threshold'), 0.5);
  await page.clickId(F.id.norm('apply_correlation_filter')); await sleep(20000); await idle(); await clear();
  await page.clickId(F.id.norm('apply_ruv_covariates')); await sleep(30000); await idle(); await clear();
  await page.notes('after normalisation'); await desktop(page, 'after normalisation');
  await askOnClose('p-normalised'); await answer('p-normalised', 0);
  await barFile(); shot('p-project-folder'); L.logWindows('project folder'); log('open project folder', events('open-project-folder').map((e) => e.found));
  if (WIN && L.windows().some((w) => /evidence/i.test(w.title))) { key('f4'); await sleep(1000); }
  L.focusApp(); await sleep(500);
  await page.testid('prot-norm-export-session'); await sleep(10000); await idle();
  await page.notes('after export'); await desktop(page, 'after export');
  await F.da(page); await desktop(page, 'after DA');
  await page.set(F.id.da('da_results_tabs'), 'DA Results Table'); await sleep(4000);
  await save(page, 'table', () => page.realClick(`[id="${F.id.da('download_da_results')}"]`));
  await page.set(F.id.da('da_results_tabs'), 'Volcano Plot'); await sleep(8000); shot('p-volcano');
  const frame = `document.querySelector('[id="${F.id.da('volcano_glimma')}"] iframe')`;
  const press = async (p) => { for (const type of ['mouseMoved', 'mousePressed', 'mouseReleased']) await page.send('Input.dispatchMouseEvent', { type, x: p.x, y: p.y, button: type === 'mouseMoved' ? 'none' : 'left', clickCount: 1 }); };
  const at = await page.eval(`(()=>{const f=${frame};if(!f)return null;f.scrollIntoView({block:'start'});const b=Array.from(f.contentDocument.querySelectorAll('button')).find(e=>/save plot/i.test(e.innerText));if(!b)return null;b.scrollIntoView({block:'center'});const r=b.getBoundingClientRect(),o=f.getBoundingClientRect();return {x:o.left+r.left+r.width/2,y:o.top+r.top+r.height/2,label:b.innerText.trim()}})()`);
  log('save-plot button', at);
  if (at) {
    await press(at); await sleep(1500);
    const png = await page.eval(`(()=>{const f=${frame};const b=Array.from(f.contentDocument.querySelectorAll('a,button,li')).find(e=>/png/i.test(e.innerText||''));if(!b)return null;const r=b.getBoundingClientRect(),o=f.getBoundingClientRect();return {x:o.left+r.left+r.width/2,y:o.top+r.top+r.height/2,label:b.innerText.trim()}})()`);
    log('png item', png);
    if (png) {
      await save(page, 'volcano-png', () => press(png));
      log('volcano frame after the PNG item', await page.eval(`(()=>{const f=${frame};return f?{href:f.contentWindow.location.href,plot:!!f.contentDocument.querySelector('canvas,svg')}:null})()`).catch((e) => e.message));
      shot('p-volcano-after-png');
    }
  }
  await F.tab(page, 'normalization'); await sleep(5000); await page.idle(4000, 300000);
  await page.set(F.id.norm('norm_qc_tabs'), 'Correlation Filtering');
  const s4 = F.id.norm('export_s4_compatibility');
  for (let i = 1; i <= 10; i++) {
    const t = Date.now();
    await save(page, `s4-${i}`, () => page.realClick(`[id="${s4}"]`));
    log('S4 press', i, `${((Date.now() - t) / 1000).toFixed(0)} s`, 'application alive', running() > 0);
  }
  const r = fs.readdirSync(L.logsDir()).find((f) => f.startsWith('r-'));
  if (r) log('R log error lines', fs.readFileSync(path.join(L.logsDir(), r), 'utf8').split('\n').filter((l) => /error|cannot|could not/i.test(l)).slice(0, 30));
  await desktop(page, 'before the last close');
  await closeExpectingNoBox('p-all-exported');
};

// G6-11 (Windows: an exFAT disk, a network folder; both: the computer's own disk)
S.disk = async () => {
  const root = process.env.UX_PROJECT_ROOT;
  const name = process.env.UX_DISK;
  fs.mkdirSync(root, { recursive: true });
  const { page } = await L.start();
  await F.home(page);
  await page.set('experiment_label', 'disk'); await page.set('project_dir', root.replace(/\\/g, '/'));
  await page.testid('btn-confirm-setup'); await sleep(8000);
  shot(`k-${name}-setup`); await page.notes(name);
  log('setup accepted', name, await page.eval("!!document.querySelector('[data-testid=\"prot-tab-setup\"]')"));
  log('left in the folder', fs.readdirSync(root));
  await L.stop();
};

const name = process.argv[2];
if (!S[name]) { console.error(`unknown scenario ${name}`); process.exit(2); }
if (!WIN) L.sh('bash', ['-c', `source "${path.join(L.HERE, 'display.sh')}" 1920 1080`]);
else L.ps('resolution', 1920, 1080);
L.scenario(name, S[name], Number(process.env.UX_MINUTES || (name === 'prot' || name === 'worker' ? 45 : 15)));
