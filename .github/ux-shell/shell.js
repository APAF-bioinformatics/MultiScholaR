'use strict';
// Shell-only probes: the desktop window's own code (packaging/electron) with a stub in place of R. node shell.js <folder> <tag> <scenario>
const { spawn, spawnSync } = require('child_process');
const fs = require('fs'); const os = require('os'); const path = require('path');
const WIN = process.platform === 'win32';
const [, , SRC, TAG, NAME] = process.argv;
const OUT = process.env.UX_OUT; fs.mkdirSync(OUT, { recursive: true });
process.env.UX_APPDIR = path.join(SRC, 'none'); process.env.UX_APP = 'none';
const L = require('./lib');
const { sleep, key } = L;
const file = path.join(OUT, `shell-${TAG}-${NAME}.log`);
const log = (...p) => { const l = `${new Date().toISOString().slice(11, 23)} ${p.map((x) => (typeof x === 'string' ? x : JSON.stringify(x))).join(' ')}`; console.log(l); fs.appendFileSync(file, `${l}\n`); };
const shot = (n) => L.shot(`shell-${TAG}-${NAME}-${n}`);
let child; let events = []; let exited = null;
const UNSAVED = { running: {}, unsaved: ['Proteomics: press "Export Filtered Data Session" on the Normalization tab.'], projectDir: null };
const SAVED = { running: {}, unsaved: [], projectDir: null };
async function start(state) {
  const f = path.join(os.tmpdir(), `state-${process.pid}.json`); fs.writeFileSync(f, JSON.stringify(state));
  const electron = require(path.join(SRC, 'node_modules', 'electron'));
  events = []; exited = null; let text = '';
  child = spawn(electron, ['--no-sandbox', '--remote-debugging-port=9222', SRC], { env: { ...process.env, STUB_STATE: f }, detached: !WIN });
  child.stdout.on('data', (d) => { text += d; const ls = text.split(/\r?\n/); text = ls.pop(); for (const l of ls) { try { const e = JSON.parse(l); events.push(e); } catch (x) { /* */ } } });
  child.stderr.on('data', () => {});
  child.once('exit', (c, s) => { exited = { code: c, signal: s, at: Date.now() }; });
  const end = Date.now() + 60000;
  while (Date.now() < end && !events.some((e) => e.event === 'first-tab' || (e.event === 'did-finish-load' && /^http/.test(e.url)))) await sleep(200);
  await sleep(2500); log('started', { pid: child.pid, loaded: events.some((e) => e.event === 'application-answered') });
}
const boxes = () => events.filter((e) => e.event === 'box').map((e) => e.message);
const win = () => L.windows().find((w) => /^MultiScholaR \d/.test(w.title));
const pressClose = () => { const w = win(); if (!w) return log('no window'); if (WIN) L.ps('close', w.id); else spawnSync('wmctrl', ['-i', '-c', w.id]); };
const waitExit = async (ms) => { const end = Date.now() + ms; while (Date.now() < end && !exited) await sleep(200); return exited ? 'ended' : 'STILL RUNNING'; };
const kidsOf = () => (WIN ? '' : spawnSync('bash', ['-c', `pgrep -af 'stub-r.js' || true`], { encoding: 'utf8' }).stdout.trim());
const end = async () => { if (!exited) { if (WIN) spawnSync('taskkill', ['/PID', String(child.pid), '/T', '/F']); else { try { process.kill(-child.pid, 'SIGKILL'); } catch (e) { /* */ } } } spawnSync(WIN ? 'taskkill' : 'pkill', WIN ? ['/F', '/IM', 'Rscript.exe', '/T'] : ['-9', '-f', 'stub-r.js']); await sleep(1500); };
const S = {};
S.sigterm = async () => {
  for (const [n, st] of [['nothing-to-lose', SAVED], ['unsaved', UNSAVED]]) {
    await start(st); const t = Date.now(); process.kill(child.pid, 'SIGTERM');
    const r = await waitExit(20000); log('SIGTERM to the application', n, r, exited ? `${exited.at - t} ms` : '', { boxes: boxes() }); shot(n);
    if (!exited) { process.kill(child.pid, 'SIGTERM'); log('second SIGTERM', await waitExit(15000)); }
    log('R left', kidsOf()); await end();
  }
  await start(UNSAVED); // a log-out: every process of the session gets the signal
  spawnSync('bash', ['-c', `pkill -TERM -g ${child.pid}; pkill -TERM -f stub-r.js`]);
  log('SIGTERM to every process', await waitExit(20000), { boxes: boxes() }); shot('all'); await end();
};
S.closing = async () => {
  await start(UNSAVED); pressClose(); pressClose(); await sleep(300); pressClose(); await sleep(4000); shot('double');
  log('three close presses', { questions: events.filter((e) => e.event === 'close-question').length, windows: L.windows().map((w) => w.title) });
  // the engine dies while the question is open
  if (WIN) spawnSync('taskkill', ['/F', '/IM', 'Rscript.exe', '/T']); else spawnSync('pkill', ['-9', '-f', 'stub-r.js']);
  await sleep(3000); shot('engine-dies-behind-question'); log('engine killed behind the question', { boxes: boxes(), windows: L.windows().map((w) => w.title) });
  key('enter'); await sleep(3000); shot('after-enter-1'); log('enter once', { running: !exited, windows: L.windows().map((w) => w.title), starts: events.filter((e) => e.event === 'end') });
  key('enter'); await sleep(6000); log('enter twice', { running: !exited, ends: events.filter((e) => e.event === 'end') }); await end();
  spawnSync(WIN ? 'taskkill' : 'pkill', WIN ? ['/F', '/IM', 'electron.exe', '/T'] : ['-9', '-f', 'node_modules/electron/dist/electron']); await sleep(1500);
  await start(UNSAVED); pressClose(); await sleep(3000);
  const p = await new L.Page().connect(5000); p.send('Page.crash', {}, 2000).catch(() => {}); await sleep(3000); shot('page-dies-behind-question');
  log('page died behind the question', { boxes: boxes(), windows: L.windows().map((w) => w.title) }); await end();
  spawnSync(WIN ? 'taskkill' : 'pkill', WIN ? ['/F', '/IM', 'electron.exe', '/T'] : ['-9', '-f', 'node_modules/electron/dist/electron']); await sleep(1500);
  await start(SAVED); const t = Date.now(); pressClose(); log('nothing to lose', await waitExit(15000), `${Date.now() - t} ms`, { boxes: boxes() }); await end();
};
S.frozen = async () => {
  await start(UNSAVED); const p = await new L.Page().connect(5000);
  p.eval('(()=>{const e=Date.now()+75000;while(Date.now()<e){}})()', 1000).catch(() => {});
  await sleep(40000); shot('hang-box'); log('40 s frozen', { boxes: boxes() });
  pressClose(); await sleep(6000); shot('hang-box-and-close'); log('close pressed while the box is open', { boxes: boxes(), windows: L.windows().map((w) => w.title) });
  await sleep(35000); shot('answers-again'); log('page answers again', { boxes: boxes(), windows: L.windows().map((w) => w.title) }); await end();
};
S.names = async () => {
  await start(SAVED); const p = await new L.Page().connect(5000);
  for (const id of ['a1', 'a2']) { await p.realClick(`#${id}`); await sleep(5000); shot(id); log('save window for', id, L.windows().map((w) => w.title)); key('esc'); await sleep(2000); }
  // what a hostile script in the page can reach
  log('reachable', await p.eval("(async()=>{const o={keys:Object.keys(window).filter(k=>/msr/i.test(k)),shell:Object.keys(window.msrShell||{}),require:typeof require};window.open('file:///etc/passwd');window.open('smb://x/y');try{location.href='file:///etc/passwd'}catch(e){o.nav=String(e)};await new Promise(r=>setTimeout(r,1500));o.at=location.href;return o})()").catch((e) => e.message));
  await p.eval("window.msrDesktop={running:{},unsaved:['<b>x</b>','A'.repeat(5000)],projectDir:'/etc'}"); pressClose(); await sleep(4000); shot('long-text'); log('hostile text', boxes(), L.windows().map((w) => ({ t: w.title, w: w.w, h: w.h }))); await end();
};
S.endsession = async () => { // Windows
  for (const [n, st] of [['nothing-to-lose', SAVED], ['unsaved', UNSAVED]]) {
    await start(st); const w = win();
    log('WM_QUERYENDSESSION answer', n, L.ps('endsession', w.id, 'query')); await sleep(1500);
    log('after the query', { boxes: boxes(), running: !exited }); shot(`${n}-query`);
    log('WM_ENDSESSION', n, L.ps('endsession', w.id, 'end')); log('then', await waitExit(8000), { boxes: boxes() }); await end();
  }
  await start(UNSAVED); spawnSync('taskkill', ['/IM', 'electron.exe']); log('taskkill without /F', await waitExit(8000), { boxes: boxes() }); shot('taskkill'); await end();
};
const titles = () => L.windows().map((w) => w.title).filter((t) => t && !/openbox|^Desktop/i.test(t));
const killApp = async () => { await end(); spawnSync(WIN ? 'taskkill' : 'pkill', WIN ? ['/F', '/IM', 'electron.exe', '/T'] : ['-9', '-f', 'node_modules/electron/dist/electron']); await sleep(1500); };
const project = () => ({ ...UNSAVED, projectDir: os.tmpdir() });
S.term = async () => { // one SIGTERM to the main process
  const RUNNING = { running: { x: 'step' }, unsaved: [], projectDir: null };
  for (const [n, st, asked] of [['nothing-to-lose', SAVED], ['unsaved', UNSAVED], ['step-running', RUNNING], ['question-open', UNSAVED, true]]) {
    await start(st); if (asked) { pressClose(); await sleep(3000); }
    const t = Date.now(); process.kill(child.pid, 'SIGTERM');
    const r = await waitExit(20000); log('SIGTERM', n, r, exited ? `${exited.at - t} ms` : '', { boxes: boxes() }); shot(n);
    await sleep(1000); log('R left', n, JSON.stringify(kidsOf())); await killApp();
  }
};
S.boxes = async () => { // how many boxes are on the screen
  await start(UNSAVED); let p = await new L.Page().connect(5000);
  p.eval('(()=>{const e=Date.now()+90000;while(Date.now()<e){}})()', 1000).catch(() => {});
  await sleep(40000); log('hang box', { windows: titles() });
  pressClose(); await sleep(6000); shot('hang-then-close'); log('close pressed with the hang box open', { windows: titles(), boxes: boxes() }); await killApp();
  await start(UNSAVED); pressClose(); await sleep(3000);
  if (WIN) spawnSync('taskkill', ['/F', '/IM', 'Rscript.exe', '/T']); else spawnSync('pkill', ['-9', '-f', 'stub-r.js']);
  await sleep(4000); shot('engine-behind-question'); log('engine dies with the question open', { windows: titles(), boxes: boxes() }); await killApp();
  await start(UNSAVED); p = await new L.Page().connect(5000);
  p.eval('(()=>{const e=Date.now()+90000;while(Date.now()<e){}})()', 1000).catch(() => {});
  await sleep(40000);
  if (WIN) spawnSync('taskkill', ['/F', '/IM', 'Rscript.exe', '/T']); else spawnSync('pkill', ['-9', '-f', 'stub-r.js']);
  await sleep(4000); shot('engine-behind-hang'); log('engine dies with the hang box open', { windows: titles(), boxes: boxes() }); await killApp();
};
S.stale = async () => {
  await start(UNSAVED); const p = await new L.Page().connect(5000);
  p.eval('(()=>{const e=Date.now()+45000;while(Date.now()<e){}})()', 1000).catch(() => {});
  await sleep(40000); log('hang box', { windows: titles() }); await sleep(15000); shot('after-answer'); log('page answers again', { windows: titles() });
  const box = L.windows().find((w) => /is not answering/.test(w.title));
  if (box) { if (WIN) L.ps('focus', box.id); else spawnSync('wmctrl', ['-i', '-a', box.id]); await sleep(500); key('right'); await sleep(300); key('enter'); log('Close pressed on the box', await waitExit(10000)); }
  await killApp();
};
S.folder = async () => { // File > Open the project folder while the page is frozen
  await start(project()); await sleep(8000); const p = await new L.Page().connect(5000);
  p.eval('(()=>{const e=Date.now()+30000;while(Date.now()<e){}})()', 1000).catch(() => {});
  await sleep(3000); const w = win(); log('window at', w); L.xdo('mousemove', String(w.x + 16), String(w.y + (w.y < 100 ? 32 : 10))); L.xdo('mousemove', '276', '103'); L.xdo('click', '1'); await sleep(1500); shot('menu-open'); L.xdo('mousemove', '340', '127'); await sleep(300); L.xdo('click', '1'); await sleep(6000); shot('frozen-folder');
  log('open the project folder, frozen page', { asked: events.filter((e) => e.event === 'open-project-folder').map((e) => e.found), boxes: boxes(), windows: titles() }); await killApp();
};
(async () => { const g = setTimeout(() => { log('TIME LIMIT'); process.exit(3); }, 300000); try { await S[NAME](); log('DONE'); } catch (e) { log('FAILED', e.stack); shot('failed'); await end(); } clearTimeout(g); process.exit(0); })();
