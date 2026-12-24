'use strict';
// UX audit desktop evidence: one scenario per process. node scenarios.js <name>
const fs = require('fs');
const os = require('os');
const path = require('path');
const { spawn } = require('child_process');
const L = require('./lib');
const F = require('./flow');
const { sleep, log, shot, key, WIN } = L;
const HOME = os.homedir();
const projects = (name) => path.join(L.WORK, 'projects', name);

function screenSize(w, h) {
  if (WIN) return log('resolution asked', `${w}x${h}`, 'set', L.ps('resolution', w, h), 'work area', L.ps('workarea'));
  L.sh('bash', ['-c', `source "${path.join(L.HERE, 'display.sh')}" ${w} ${h}`]);
  log('virtual screen', `${w}x${h}`);
}
async function windowFacts(page, tag) {
  const f = await page.eval(`(()=>{const b=document.querySelector('[data-testid="btn-start-analysis"]');const r=b&&b.getBoundingClientRect();
    return {inner:[innerWidth,innerHeight],outer:[outerWidth,outerHeight],at:[screenX,screenY],screen:[screen.width,screen.height,screen.availWidth,screen.availHeight],dpr:devicePixelRatio,
    startButton:r?{top:Math.round(r.top),bottom:Math.round(r.bottom),left:Math.round(r.left),right:Math.round(r.right),text:b.innerText.trim()}:null,scroll:[document.documentElement.scrollWidth,document.documentElement.scrollHeight]}})()`);
  log('window facts', tag, f);
  L.logWindows(tag);
}
const MENU_X = WIN ? { file: 22, edit: 55, view: 90, help: 125 } : { file: 16, edit: 53, view: 93, help: 137 };
const MENU_Y = WIN ? 42 : 13;
async function barClick(name) {
  const page = await new L.Page().connect(5000);
  const at = await page.eval('[screenX, screenY]').catch(() => (WIN ? [260, 66] : [260, 90]));
  if (WIN) L.ps('lclick', at[0] + MENU_X[name], at[1] + MENU_Y); else { L.xdo('mousemove', String(at[0] + MENU_X[name]), String(at[1] + MENU_Y)); L.xdo('click', '1'); }
  await sleep(900);
}
async function menuShots() {
  L.focusApp(); await sleep(800);
  for (const name of Object.keys(MENU_X)) { await barClick(name); shot(`r01-menu-${name}`); key('esc'); await sleep(500); key('esc'); await sleep(300); }
}
async function helpItem(index) {
  L.focusApp(); await sleep(800);
  await barClick('help'); key('down'); await sleep(300);
  for (let i = 0; i < index; i++) { key('down'); await sleep(300); }
  key('enter'); await sleep(2500);
}
// Screenshots of the start as it happens: the waiting page, then the first page.
async function startWithPictures(prefix, args = [], env = {}) {
  const state = L.launch(args, env);
  let n = 0; const end = Date.now() + 240000; let page = null;
  while (Date.now() < end && state.exit === undefined) {
    const t = (await L.Page.targets()).find((x) => x.type === 'page');
    if (t && t.url.startsWith('http')) break;
    if (L.appWindow() && n < 3) { shot(`${prefix}-starting-${++n}`); log('starting', `${((Date.now() - state.at) / 1000).toFixed(1)} s`, L.appWindow().title); }
    await sleep(n ? 700 : 150);
  }
  page = await L.ready();
  log('ready', `${((Date.now() - state.at) / 1000).toFixed(1)} s`);
  return { state, page };
}

const S = {};

// Runs 1, 8, 15 (keys and zoom), and the right-click and logs items.
S.first = async () => {
  screenSize(1920, 1080);
  let { page } = await startWithPictures('r01');
  await sleep(2000);
  shot('r01-first-page'); await windowFacts(page, 'first start'); await page.notes('first page');
  await menuShots();
  await helpItem(0); shot('r01-about'); L.logWindows('about'); key('esc'); await sleep(800); L.focusApp();
  await helpItem(1); await sleep(2500); shot('r01-open-logs-folder'); L.logWindows('logs folder'); if (WIN && L.windows().some((w) => /logs/i.test(w.title))) { key('f4'); await sleep(1000); }
  await helpItem(2); await sleep(3500); shot('r01-third-party-notices'); L.logWindows('notices'); if (WIN && L.windows().some((w) => /NOTICES|Notepad/i.test(w.title))) { key('f4'); await sleep(1000); }
  L.focusApp(); await sleep(800);
  // zoom (View menu keys); innerWidth tells the factor reached
  const width = () => page.eval('[innerWidth, devicePixelRatio]');
  log('zoom 100', await width());
  let presses = 0;
  for (const [n, name] of [[2, 'a'], [4, 'b'], [6, 'c'], [8, 'd']]) {
    while (presses < n) { key('zoomin'); presses++; await sleep(350); }
    await sleep(1200); log('zoom in presses', String(n), await width()); shot(`r15-zoom-in-${n}-${name}`);
  }
  key('zoom0'); await sleep(500);
  for (let i = 0; i < 2; i++) { key('zoomout'); await sleep(350); }
  await sleep(1000); log('zoom out 2', await width()); shot('r15-zoom-out-2');
  key('zoom0'); await sleep(800); log('zoom reset', await width());
  // keys only, on the Home page
  await page.eval('document.activeElement && document.activeElement.blur()');
  const order = [];
  for (let i = 1; i <= 16; i++) {
    key('tab'); await sleep(300);
    order.push(await page.eval(`(()=>{const e=document.activeElement;const s=getComputedStyle(e);return e.tagName+' '+(e.id||'')+' "'+(e.innerText||e.getAttribute('aria-label')||'').trim().slice(0,30)+'" outline='+s.outlineStyle+' '+s.outlineWidth})()`));
    if (i % 4 === 0) shot(`r15-tab-${i}`);
  }
  log('tab order', order);
  const tile = await page.eval(`(()=>{const e=document.getElementById('proteomics_box');return {tag:e&&e.tagName,tabindex:e&&e.getAttribute('tabindex'),role:e&&e.getAttribute('role')}})()`);
  log('proteomics tile for keys', tile);
  // setup window: default folder; right click in a text box
  await F.home(page);
  shot('r01-setup-window'); log('default project folder', await page.eval("document.getElementById('project_dir').value").then((v) => v.replace(HOME.replace(/\\/g, '/'), '<home>')));
  const box = await page.eval(`(()=>{const r=document.getElementById('experiment_label').getBoundingClientRect();return {x:r.left+60,y:r.top+r.height/2,sx:screenX,sy:screenY,ih:innerHeight}})()`);
  const w = L.appWindow();
  const border = WIN ? 8 : 0;
  const top = WIN ? w.y + w.h - border - box.ih : w.y + (w.h - box.ih);
  log('right click', { box, window: w, contentTop: top });
  L.focusApp(); await sleep(500);
  L.rightClickAt(Math.round(w.x + border + box.x), Math.round(top + box.y)); await sleep(1500);
  shot('r01-right-click-textbox'); key('esc');
  await L.stop();

  // Run 8: choose light, close, start again.
  ({ page } = await L.start());
  const theme = () => page.eval("({dark:document.body.classList.contains('dark-mode'),stored:localStorage.getItem('darkMode'),port:location.port})");
  log('theme at start', await theme()); shot('r08-1-as-started');
  await page.click('#dark_mode_toggle'); await sleep(1500);
  log('theme after choosing', await theme()); shot('r08-2-light-chosen');
  await L.stop();
  ({ page } = await L.start());
  await sleep(1500);
  log('theme after restart', await theme()); shot('r08-3-after-restart');
  await L.stop();
};

// Run 2: screens. One start per size; window rectangle and whether Start Analysis is on screen.
S.screens = async () => {
  for (const [w, h, args, tag] of [[1366, 768, [], '1366x768'], [1536, 864, [], '1536x864'], [1280, 720, [], '1280x720'], [1024, 768, [], '1024x768'],
    [1920, 1080, ['--force-device-scale-factor=1.25'], '1920x1080-scale125'], [1920, 1080, ['--force-device-scale-factor=1.5'], '1920x1080-scale150']]) {
    await sleep(3000); screenSize(w, h); await sleep(3000);
    const { page } = await L.start(args);
    await sleep(2000);
    shot(`r02-${tag}`); await windowFacts(page, tag);
    await L.stop();
  }
  screenSize(1920, 1080);
};

// Run 1: little free memory at start.
S.lowmem = async () => {
  screenSize(1920, 1080);
  const target = 3.0 * 1024 ** 3;
  const hog = spawn(process.execPath, ['-e', `const fs=require('fs'),os=require('os');const keep=[];const avail=()=>process.platform==='linux'?1024*Number(/MemAvailable:\\s+(\\d+)/.exec(fs.readFileSync('/proc/meminfo','utf8'))[1]):os.freemem();
    while(avail()>${target}){const b=Buffer.allocUnsafe(256*1024*1024);b.fill(7);keep.push(b);}console.log('holding',keep.length*256,'MiB; available',Math.round(avail()/1048576),'MiB');setInterval(()=>{for(const b of keep)for(let i=0;i<b.length;i+=1048576)b[i]^=1;},5000);`], { stdio: ['ignore', 'pipe', 'pipe'] });
  try {
    await new Promise((res, rej) => { hog.stdout.once('data', (d) => { log('memory', String(d).trim()); res(); }); hog.once('exit', () => rej(new Error('memory hog ended'))); setTimeout(() => rej(new Error('memory hog timed out')), 180000); });
    const { page } = await L.start();
    await sleep(3000);
    shot('r01-low-memory-notice'); await page.notes('low memory'); await windowFacts(page, 'low memory');
    await helpItem(0); shot('r01-low-memory-about'); key('esc');
    L.logEvents('low memory');
    await L.stop();
  } finally { hog.kill('SIGKILL'); }
};

// Run 4: the engine dies during start (real boxes: no test log).
async function killDuringStart(prefix) {
  const state = L.launch();
  const end = Date.now() + 60000;
  while (Date.now() < end && !L.rProcs().length) await sleep(200);
  await sleep(700);
  log('R processes at the kill', L.rProcs().map((p) => p.name));
  for (const p of L.rProcs()) L.kill(p.pid);
  await sleep(4000); shot(`${prefix}-box1`); L.logWindows('after kill');
  return state;
}
async function boxSequence(prefix, state) {
  for (let i = 2; i <= 4 && state.exit === undefined; i++) {
    const boxes = L.windows().filter((w) => /MultiScholaR|Error/i.test(w.title));
    const box = boxes.find((w) => /stopped|could not|Error/i.test(w.title)) || boxes.sort((a, b) => a.w * a.h - b.w * b.h)[0];
    if (box && !WIN) L.sh('wmctrl', ['-i', '-a', box.id]); else if (box) L.ps('focus', box.id);
    await sleep(600);
    key('enter'); await sleep(3500);
    if (state.exit === undefined) { shot(`${prefix}-box${i}`); L.logWindows(`box ${i}`); }
  }
  await sleep(2000);
  log('exit state', String(state.exit), 'processes left', L.shortProcs());
  L.logEvents(prefix);
}
S.startkill = async () => { screenSize(1920, 1080); await boxSequence('r04-killed', await killDuringStart('r04-killed')); };
S.nowhich = async () => {
  if (WIN) return log('not applicable on Windows');
  screenSize(1920, 1080);
  L.sh('sudo', ['mv', '/usr/bin/which', '/usr/bin/which.hidden']);
  try {
    const state = L.launch();
    await sleep(6000); shot('r04-nowhich-box1'); L.logWindows('no which');
    await boxSequence('r04-nowhich', state);
  } finally { L.sh('sudo', ['mv', '/usr/bin/which.hidden', '/usr/bin/which']); }
};

// Run 5: the engine stops while the application is open; the page crashes; the page does not answer; the first page is held up.
S.enginedies = async () => {
  screenSize(1920, 1080);
  const { state, page } = await L.start();
  log('processes', L.shortProcs());
  for (const p of L.rProcs()) L.kill(p.pid);
  const t = Date.now();
  await sleep(1200); shot('r05-engine-killed-1s'); L.logWindows('engine killed'); await page.notes('page behind the box');
  await sleep(20000); shot('r05-engine-killed-20s'); log('still open after', `${((Date.now() - t) / 1000).toFixed(0)} s`, String(state.exit === undefined));
  await boxSequence('r05-engine-killed', state);
};
S.pagecrash = async () => {
  screenSize(1920, 1080);
  const { state, page } = await L.start();
  await F.home(page);
  const renderers = L.rendererProcs();
  log('renderer processes', renderers.map((p) => p.pid));
  for (const p of renderers) L.kill(p.pid);
  await sleep(2000); shot('r05-page-crashed-2s'); L.logWindows('crashed');
  await sleep(30000); shot('r05-page-crashed-30s');
  log('after 30 s: application still running', String(state.exit === undefined), 'R', L.rProcs().map((p) => p.name));
  await menuShotsOnce('r05-page-crashed-view-menu');
  L.closeWindow(); await sleep(8000);
  log('after close button: exit', String(state.exit), 'left', L.shortProcs()); shot('r05-page-crashed-closed');
};
async function menuShotsOnce(name) {
  L.focusApp(); await sleep(500); key('alt'); await sleep(400); key('down'); await sleep(300); key('right'); await sleep(300); key('right'); await sleep(700); shot(name); key('esc'); key('esc'); await sleep(400);
}
S.hang = async () => {
  screenSize(1920, 1080);
  const { state, page } = await L.start();
  await F.home(page);
  page.eval('(()=>{const end=Date.now()+100000;while(Date.now()<end){}return 1})()', 2000).catch(() => {});
  await sleep(1500);
  const w = L.appWindow();
  if (WIN) L.ps('lclick', w.x + Math.round(w.w / 2), w.y + Math.round(w.h / 2)); else { L.xdo('mousemove', String(w.x + w.w / 2), String(w.y + w.h / 2)); L.xdo('click', '1'); }
  key('tab');
  await sleep(8000); shot('r05-not-answering-10s'); L.logWindows('hang 10 s');
  await sleep(35000); shot('r05-not-answering-45s'); L.logWindows('hang 45 s');
  L.closeWindow(); await sleep(3000); shot('r05-not-answering-close-pressed'); L.logWindows('close pressed while hung');
  await sleep(10000); shot('r05-not-answering-close-13s'); log('exit', String(state.exit), L.shortProcs());
  L.logEvents('hang');
};
S.holdstart = async () => {
  screenSize(1920, 1080);
  const state = L.launch();
  const end = Date.now() + 60000;
  while (Date.now() < end && !L.rProcs().length) await sleep(200);
  await sleep(1000);
  const held = L.rProcs();
  for (const p of held) L.suspend(p.pid);
  const t = Date.now();
  for (const s of [10, 65, 150, 290, 320]) {
    await sleep(Math.max(0, s * 1000 - (Date.now() - t)));
    shot(`r05-first-page-held-${s}s`); L.logWindows(`held ${s} s`);
    if (state.exit !== undefined) break;
  }
  for (const p of held) L.resume(p.pid);
  await boxSequence('r05-first-page-held-box', state);
};

// Run 6: the system's own file and folder windows, opened by a real press on Browse.
async function typeIntoDialog(file) {
  if (WIN) { L.ps('keys', file.replace(/[+^%~(){}[\]]/g, '{$&}')); await sleep(800); key('enter'); } else { L.xdo('type', '--delay', '30', file); await sleep(1500); shot('r06-path-typed-in-window'); const d = L.windows().find((w) => /^Select File/.test(w.title)); if (d) { L.xdo('mousemove', String(d.x + d.w - 42), String(d.y + d.h - 44)); L.xdo('click', '1'); } else key('enter'); }
  await sleep(3000);
}
S.dialogs = async () => {
  screenSize(1920, 1080);
  const { page } = await L.start();
  await F.home(page);
  await page.realClick('[data-testid="btn-browse-dir"] button'); await sleep(5000);
  shot('r06-folder-window'); L.logWindows('folder window'); key('esc'); await sleep(1500);
  const dir = projects('dialogs');
  await F.setup(page, 'dialogs', dir);
  F.uniprotCache(dir, 'dialogs');
  await page.realClick(`[id="${F.id.imp('search_results')}"]`); await sleep(5000);
  shot('r06-search-results-window'); L.logWindows('file window');
  await typeIntoDialog(F.small.report);
  shot('r06-after-choosing-file'); log('box after choosing', path.basename(await page.eval(`document.getElementById('${F.id.imp('search_results_typed')}').value`)));
  await page.realClick(`[id="${F.id.imp('fasta_file')}"]`); await sleep(5000);
  shot('r06-fasta-window'); L.logWindows('fasta window'); key('esc'); await sleep(1000);
  L.logEvents('dialogs');
  await L.stop();
};

// Runs 7 and 13: the whole route on the small synthetic set, then every download. UX_OFFLINE=1: the network is closed.
const downloadDirs = () => [path.join(HOME, 'Downloads'), HOME];
const listing = () => new Set(downloadDirs().flatMap((d) => (fs.existsSync(d) ? fs.readdirSync(d, { withFileTypes: true }).filter((e) => e.isFile()).map((e) => path.join(d, e.name)) : [])));
function inspect(file) {
  const b = fs.readFileSync(file);
  const info = { name: path.basename(file), folder: path.basename(path.dirname(file)), bytes: b.length, head: b.subarray(0, 8).toString('latin1').replace(/[^\x20-\x7e]/g, '.') };
  if (b.subarray(0, 2).toString() === 'PK') {
    const py = 'import sys,zipfile;z=zipfile.ZipFile(sys.argv[1]);print(z.testzip(),len(z.namelist()),z.namelist()[:8])';
    info.zip = L.sh(WIN ? 'python' : 'python3', ['-I', '-c', py, file]);
  } else info.firstLine = b.subarray(0, 300).toString('utf8').split('\n')[0];
  if (/\.(csv|tsv|txt)$/.test(file)) info.lines = b.toString().split('\n').length;
  return info;
}
async function download(page, tag, press) {
  const before = listing();
  await press();
  await sleep(6000);
  shot(`r07-${tag}-1-after-press`); L.logWindows(`${tag} after press`);
  const saveWindow = (w) => /save|^https?:/i.test(w.title); // Linux titles the window with the download address
  const dialog = L.windows().find(saveWindow);
  log(tag, 'save window', dialog ? dialog.title : 'none seen');
  if (dialog) {
    // Linux: Return does not press Save from the automated keyboard, so the Save button is pressed with the mouse
    if (WIN) key('enter'); else { const d = L.windows().find(saveWindow); L.xdo('mousemove', String(d.x + d.w - 42), String(d.y + d.h - 44)); L.xdo('click', '1'); }
    await sleep(7000); shot(`r07-${tag}-2-after-save`); }
  await sleep(2000);
  const added = [...listing()].filter((f) => !before.has(f));
  log(tag, 'new files', added.map(inspect));
  await page.notes(`${tag} after download`);
  if (L.windows().some(saveWindow)) { key('esc'); await sleep(1000); }
}
S.full = async () => {
  const offline = process.env.UX_OFFLINE === '1';
  const px = offline ? 'r13' : 'r07';
  screenSize(1920, 1080);
  fs.mkdirSync(path.join(HOME, 'Downloads'), { recursive: true });
  const { page } = await L.start();
  await F.home(page);
  const dir = projects(px);
  await F.setup(page, 'evidence', dir);
  if (!offline) F.uniprotCache(dir, 'evidence');
  await F.importData(page, F.small); shot(`${px}-import`);
  const stage = async (name, fn) => { try { await fn(); shot(`${px}-${name}`); } catch (e) { log('stage failed', name, e.message); shot(`${px}-${name}-failed`); await page.notes(name); await page.dump(name); throw e; } };
  await stage('design', () => F.design(page));
  await stage('qc', () => F.qc(page));
  await stage('norm', () => F.norm(page));
  await stage('da', () => F.da(page));
  if (!offline) {
    try {
      await page.set(F.id.da('da_results_tabs'), 'DA Results Table'); await sleep(4000); shot('r07-da-table');
      await download(page, 'table', () => page.realClick(`[id="${F.id.da('download_da_results')}"]`));
    } catch (e) { log('table download failed', e.message); await page.dump('table'); }
    try {
      await page.set(F.id.da('da_results_tabs'), 'Volcano Plot'); await sleep(2000);
      for (const v of await page.eval(`Array.from(document.querySelectorAll('[id="${F.id.da('da_results_tabs')}"] a')).map(a=>a.getAttribute('data-value'))`)) log('DA view', v);
      await sleep(5000); shot('r07-volcano');
      const frame = `document.querySelector('[id="${F.id.da('volcano_glimma')}"] iframe')`;
      const found = await page.eval(`(()=>{const f=${frame};if(!f||!f.contentDocument)return null;return Array.from(f.contentDocument.querySelectorAll('button,a,div.vega-actions a,select,option')).map(e=>(e.innerText||'').trim()).filter(Boolean).slice(0,40)})()`);
      log('volcano controls', found);
      const at = await page.eval(`(()=>{const f=${frame};if(!f)return null;f.scrollIntoView({block:'start'});const b=Array.from(f.contentDocument.querySelectorAll('button')).find(e=>/save plot/i.test(e.innerText));if(!b)return null;b.scrollIntoView({block:'center'});const r=b.getBoundingClientRect(),o=f.getBoundingClientRect();return {x:o.left+r.left+r.width/2,y:o.top+r.top+r.height/2,label:b.innerText.trim()}})()`);
      log('save-plot button', at);
      if (at) {
        const press = async (p) => { for (const type of ['mouseMoved', 'mousePressed', 'mouseReleased']) await page.send('Input.dispatchMouseEvent', { type, x: p.x, y: p.y, button: type === 'mouseMoved' ? 'none' : 'left', clickCount: 1 }); };
        await press(at); await sleep(1500); shot('r07-volcano-save-menu');
        const png = await page.eval(`(()=>{const f=${frame};const b=Array.from(f.contentDocument.querySelectorAll('a,button,li')).find(e=>/png/i.test(e.innerText||''));if(!b)return null;const r=b.getBoundingClientRect(),o=f.getBoundingClientRect();return {x:o.left+r.left+r.width/2,y:o.top+r.top+r.height/2,label:b.innerText.trim()}})()`);
        log('png item', png);
        if (png) await download(page, 'figure-png', () => press(png));
      }
    } catch (e) { log('figure download failed', e.message); await page.dump('figure'); }
  }
  try {
    await F.report(page, 'evidence'); shot(`${px}-summary`);
    if (await page.eval(`(()=>{const a=document.getElementById('${F.id.sum('download_report')}');return !!(a&&a.offsetParent)})()`)) {
      if (!offline) await download(page, 'report', () => page.realClick(`[id="${F.id.sum('download_report')}"]`));
    } else log('no report download button shown');
    log('plotly download buttons on the page', await page.eval("document.querySelectorAll('.modebar-btn[data-title*=png]').length"));
  } catch (e) { log('report failed', e.message); shot(`${px}-report-failed`); await page.notes('report'); }
  log('project files', L.tree(dir, 400).filter((f) => /report|session|docx|html|xlsx|png /i.test(f)).slice(0, 60));
  if (offline) {
    try {
      await F.tab(page, 'enrichment'); await sleep(3000); shot('r13-enrichment-before'); await page.notes('enrichment before'); await page.dump('enrichment');
      const run = `[id="${F.P}enrichment_analysis-run_enrichment_analysis"]`;
      if (await page.eval(`!!document.querySelector('${run}')`)) {
        const t = Date.now(); await page.click(run); await sleep(3000); await page.idle(8000, 240000);
        log('enrichment offline took', `${((Date.now() - t) / 1000).toFixed(0)} s`); shot('r13-enrichment-offline'); await page.notes('enrichment offline');
        log('enrichment text', (await page.text()).split('\n').filter((l) => /internet|could not|connect|fail|error|unreachable|reach/i.test(l)).slice(0, 20));
      }
    } catch (e) { log('enrichment offline failed', e.message); shot('r13-enrichment-failed'); }
  }
  const r = fs.existsSync(L.logsDir()) && fs.readdirSync(L.logsDir()).find((f) => f.startsWith('r-'));
  if (r) log('R log lines about the network', fs.readFileSync(path.join(L.logsDir(), r), 'utf8').split('\n').filter((l) => /internet|uniprot|timeout|timed out|could not|resolve|connect/i.test(l)).slice(0, 30));
  await L.stop();
};

// Runs 3 and 5 (engine stops during a step): close while a step runs.
async function observeClose(prefix, state, dir) {
  const times = [[1500, '1s'], [4500, '6s'], [24000, '30s']];
  for (const [ms, tag] of times) {
    await sleep(ms);
    shot(`${prefix}-after-${tag}`); L.logWindows(`${prefix} after ${tag}`);
    log('after', tag, 'exit', String(state.exit), 'processes', L.shortProcs());
  }
  L.logEvents(prefix);
  log('project files after close', L.tree(dir, 400));
}
async function beforeClose(prefix, page, dir, wait = 6000) {
  await sleep(wait);
  const busy = await page.eval("({busy:document.documentElement.classList.contains('shiny-busy'),progress:Array.from(document.querySelectorAll('.shiny-progress-container, .shiny-notification, .modal.in')).map(e=>e.innerText.trim().replace(/\\s+/g,' ').slice(0,300))})", 5000)
    .catch(() => 'page does not answer (busy)');
  log('state when closing', busy, 'processes', L.shortProcs());
  shot(`${prefix}-step-running`);
  log('project files while running', L.tree(dir, 400));
}
S.closewindow = async () => {
  screenSize(1920, 1080);
  const data = F.bigData();
  const dir = projects('r03a');
  let { state, page } = await L.start();
  await toRunningStepNoWait(page, dir, 'closing', data);
  await beforeClose('r03-x', page, dir);
  L.closeWindow();
  await observeClose('r03-x', state, dir);
  // start again and open the same project
  ({ state, page } = await L.start());
  await F.home(page);
  shot('r03-reopen-setup');
  await page.set('experiment_label', 'closing'); await page.set('project_dir', dir.replace(/\\/g, '/'));
  await page.testid('btn-confirm-setup'); await sleep(3000);
  shot('r03-reopen-project-exists'); await page.notes('reopen');
  if (await page.eval("!!document.querySelector('[data-testid=\"btn-reuse-project\"]')")) await page.testid('btn-reuse-project');
  await sleep(6000); await page.idle(3000, 90000);
  shot('r03-reopened'); await page.notes('reopened');
  for (const t of ['design', 'qc', 'normalization', 'da', 'session_summary']) {
    try { await page.click(`[id="${F.P}workflow_tabs"] a[data-value="${t}"]`, 15000); await sleep(3000); shot(`r03-reopened-tab-${t}`); await page.notes(`reopened ${t}`); } catch (e) { log('tab not available', t, e.message); }
  }
  log('steps reported done', await page.eval(`Array.from(document.querySelectorAll('[id="${F.P}workflow_tabs"] li')).map(li=>li.innerText.trim()+' | '+li.className+' | '+(li.querySelector('a')||{}).className+' '+Array.from(li.querySelectorAll('i,span')).map(i=>i.className).join(' '))`));
  log('project files after reopening', L.tree(dir, 400).length);
  await L.stop();
};
// Press the slow step and return at once (no wait for quiet).
async function toRunningStepNoWait(page, dir, label, data) {
  await F.home(page);
  await F.setup(page, label, dir);
  F.uniprotCache(dir, label);
  await F.importData(page, data);
  await F.design(page);
  const action = await F.qc(page, 'protein_qc-dpc_quant-apply_dpc_quant');
  await page.eval(`document.querySelector('[id="${action}"]').click()`);
}
// File > Quit (Windows labels the item Exit) through the menu, during the same step.
// Runs 3 again, during the import: its "Processing Data" window shows that a step is running (the Quality
// Control buttons of closewindow/quitmenu do not show that). kind: 'x' the window's close button, 'quit' File > Quit.
async function closeDuringImport(prefix, folder, kind) {
  screenSize(1920, 1080);
  const data = F.bigData();
  const dir = projects(folder);
  const { state, page } = await L.start();
  await F.home(page);
  await F.setup(page, 'importing', dir);
  F.uniprotCache(dir, 'importing');
  await F.importFields(page, data);
  await page.eval("document.querySelector('[data-testid=\"prot-import-process\"]').click()");
  await beforeClose(prefix, page, dir, kind === 'x' ? 6000 : 1500);
  if (kind === 'x') L.closeWindow();
  else { L.focusApp(); await sleep(200); key('alt'); await sleep(300); key('down'); await sleep(300); shot(`${prefix}-menu-open`); key('enter'); }
  await observeClose(prefix, state, dir);
}
S.closeimport = () => closeDuringImport('r03-ix', 'r03d', 'x');
S.quitimport = () => closeDuringImport('r03-iq', 'r03e', 'quit');
S.quitmenu = async () => {
  screenSize(1920, 1080);
  const data = F.bigData();
  const dir = projects('r03b');
  const { state, page } = await L.start();
  await toRunningStepNoWait(page, dir, 'quitting', data);
  await beforeClose('r03-quit', page, dir);
  L.focusApp(); await sleep(500); key('alt'); await sleep(500); key('down'); await sleep(900);
  shot('r03-quit-menu-open');
  key('enter');
  await observeClose('r03-quit', state, dir);
};
// The keyboard way (Linux Ctrl+Q, Windows Alt+F4), while the import of a large file runs.
S.quitkeys = async () => {
  screenSize(1920, 1080);
  const data = F.bigData();
  const dir = projects('r03c');
  const { state, page } = await L.start();
  await F.home(page);
  await F.setup(page, 'quitkeys', dir);
  F.uniprotCache(dir, 'quitkeys');
  await F.importFields(page, data);
  await page.eval("document.querySelector('[data-testid=\"prot-import-process\"]').click()");
  await sleep(1000);
  shot('r03-keys-step-running'); log('processes', L.shortProcs());
  L.focusApp(); await sleep(300);
  key(WIN ? 'f4' : 'ctrlq');
  await observeClose('r03-keys', state, dir);
};
S.enginedies_step = async () => {
  screenSize(1920, 1080);
  const data = F.bigData();
  const dir = projects('r05s');
  const { state, page } = await L.start();
  await toRunningStepNoWait(page, dir, 'engine', data);
  await beforeClose('r05-step', page, dir);
  // the application's own R only; a step's separate R is left to what the application does
  const all = L.rProcs();
  const app = L.shortProcs().filter((p) => p.kind === 'app-R').map((p) => p.pid);
  log('R processes', L.shortProcs().filter((p) => p.kind.endsWith('-R')), 'killing', app.length ? app : all.map((p) => p.pid));
  for (const pid of app.length ? app : all.map((p) => p.pid)) L.kill(pid);
  await sleep(2500); shot('r05-engine-killed-during-step'); L.logWindows('killed during step'); await page.notes('page behind the box');
  await sleep(10000); log('processes 12 s later', L.shortProcs());
  await boxSequence('r05-engine-killed-during-step', state);
  log('project files', L.tree(dir, 400));
};

// Run 14 (Windows): a project on a given folder (UX_PROJECT_ROOT, UX_DISK = name).
S.disk = async () => {
  screenSize(1920, 1080);
  const disk = process.env.UX_DISK; const root = process.env.UX_PROJECT_ROOT;
  fs.mkdirSync(root, { recursive: true }); // the application asks for a folder that exists
  const { page } = await L.start();
  await F.home(page);
  let stage = 'setup';
  try {
    await page.set('experiment_label', 'disk'); await page.set('project_dir', root.replace(/\\/g, '/'));
    await page.testid('btn-confirm-setup'); await sleep(5000);
    shot(`r14-${disk}-setup`); await page.notes('setup');
    await page.waitFor("document.querySelector('[data-testid=\"prot-tab-setup\"]')", 60000, 'the proteomics page');
    F.uniprotCache(root, 'disk');
    stage = 'import'; await F.importData(page, F.small); shot(`r14-${disk}-import`);
    stage = 'design'; await F.design(page); shot(`r14-${disk}-design`); await page.notes('design');
    stage = 'qc'; await F.qc(page); shot(`r14-${disk}-qc`);
    stage = 'normalisation'; await F.norm(page); shot(`r14-${disk}-norm`);
    stage = 'da'; await F.da(page); shot(`r14-${disk}-da`);
    log('disk route finished', disk);
  } catch (e) {
    log('disk route stopped at', stage, e.message); shot(`r14-${disk}-failed-at-${stage}`); await page.notes(stage); await page.dump(stage);
  }
  const r = fs.readdirSync(L.logsDir()).find((f) => f.startsWith('r-'));
  if (r) log('R log error lines', fs.readFileSync(path.join(L.logsDir(), r), 'utf8').split('\n').filter((l) => /error|fail|cannot|could not|not permitted/i.test(l)).slice(0, 40));
  log('project files', L.tree(root, 100).length);
  await L.stop();
};

const name = process.argv[2];
if (!S[name]) { console.error(`unknown scenario ${name}; have ${Object.keys(S).join(' ')}`); process.exit(2); }
L.scenario(name, S[name], Number(process.env.UX_MINUTES || 15));
module.exports = { S };
