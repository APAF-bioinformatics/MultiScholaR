'use strict';
// UX audit evidence driver (test tooling only; the application is not changed). Drives the INSTALLED desktop
// application from outside: the page over Chromium's remote-debugging port, menus and system windows by the
// operating system's own input. Screenshots are of the whole screen.
const { spawn, spawnSync, execFileSync } = require('child_process');
const fs = require('fs');
const os = require('os');
const path = require('path');

const WIN = process.platform === 'win32';
const OUT = process.env.UX_OUT;
const HERE = __dirname;
const EXE = process.env.UX_APP;          // the launcher (Linux) or MultiScholaR.exe (Windows)
const APPDIR = process.env.UX_APPDIR;    // the installed folder
const WORK = process.env.UX_WORK || path.join(os.tmpdir(), 'uxwork');
fs.mkdirSync(OUT, { recursive: true });
fs.mkdirSync(WORK, { recursive: true });
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
let scenarioName = 'run';

function log(...parts) {
  const line = `${new Date().toISOString()} [${scenarioName}] ${parts.map((p) => (typeof p === 'string' ? p : JSON.stringify(p))).join(' ')}`;
  console.log(line);
  fs.appendFileSync(path.join(OUT, `${scenarioName}.log`), `${line}\n`);
}

// ---------------------------------------------------------------- operating system
function sh(cmd, args, opts = {}) {
  const r = spawnSync(cmd, args, { encoding: 'utf8', timeout: opts.timeout || 60000, maxBuffer: 32 * 1024 * 1024, ...opts });
  if (r.status !== 0 && !opts.quiet) log('command failed', cmd, args.join(' ').slice(0, 200), String(r.status), (r.stderr || String(r.error || '')).slice(0, 600));
  return (r.stdout || '').trim();
}
const ps = (action, ...args) => sh('pwsh', ['-NoProfile', '-File', path.join(HERE, 'win.ps1'), action, ...args.map(String)]);
const xdo = (...args) => sh('xdotool', args);

function shot(name) {
  const file = path.join(OUT, `${name}.png`);
  if (WIN) ps('shot', file); else sh('import', ['-window', 'root', file]);
  log('screenshot', name);
  return file;
}

const KEYS = { alt: ['alt', '%'], enter: ['Return', '{ENTER}'], esc: ['Escape', '{ESC}'], down: ['Down', '{DOWN}'], up: ['Up', '{UP}'], right: ['Right', '{RIGHT}'],
  left: ['Left', '{LEFT}'], tab: ['Tab', '{TAB}'], f4: ['alt+F4', '%{F4}'], ctrlq: ['ctrl+q', '^q'], zoomin: ['ctrl+plus', '^{ADD}'], zoomout: ['ctrl+minus', '^{SUBTRACT}'],
  zoom0: ['ctrl+0', '^0'], f11: ['F11', '{F11}'], paste: ['ctrl+v', '^v'] };
function key(name) {
  if (WIN) { if (name === 'alt') ps('alt'); else ps('keys', KEYS[name][1]); } else xdo('key', '--clearmodifiers', KEYS[name][0]);
}
function type(text) { if (WIN) ps('keys', text); else xdo('type', '--delay', '20', text); }

// Top-level windows: [{id, pid, title, x, y, w, h}]
function windows() {
  if (WIN) { try { return JSON.parse(ps('windows') || '[]'); } catch (e) { return []; } }
  return sh('wmctrl', ['-lpG'], { quiet: true }).split('\n').filter(Boolean).map((l) => {
    const m = l.match(/^(\S+)\s+\S+\s+(\d+)\s+(-?\d+)\s+(-?\d+)\s+(\d+)\s+(\d+)\s+\S+\s+(.*)$/);
    return m ? { id: m[1], pid: +m[2], x: +m[3], y: +m[4], w: +m[5], h: +m[6], title: m[7] } : null;
  }).filter(Boolean);
}
const appWindow = () => windows().find((w) => /^(MultiScholaR( \d|$)|MultiScholaR \d)/.test(w.title)) || windows().find((w) => /MultiScholaR/.test(w.title));
function logWindows(tag) { log('windows', tag, windows().map((w) => ({ t: w.title, g: [w.x, w.y, w.w, w.h] }))); }
function focusApp() {
  const w = appWindow();
  if (!w) return log('no application window to focus');
  if (WIN) ps('focus', w.id); else sh('wmctrl', ['-i', '-a', w.id]);
}
// The same message as the title bar's close button.
function closeWindow() {
  const w = appWindow();
  if (!w) return log('no application window to close');
  log('close button of', w.title);
  if (WIN) ps('close', w.id); else sh('wmctrl', ['-i', '-c', w.id]);
}
function rightClickAt(x, y) { if (WIN) ps('rclick', x, y); else { xdo('mousemove', String(x), String(y)); xdo('click', '3'); } }

// Every process whose command or executable is under the installed folder (or is the app's R).
function procs() {
  if (WIN) { try { return JSON.parse(ps('procs', APPDIR) || '[]'); } catch (e) { return []; } }
  const list = [];
  for (const d of fs.readdirSync('/proc')) {
    if (!/^\d+$/.test(d)) continue;
    try {
      const exe = fs.readlinkSync(`/proc/${d}/exe`);
      if (!exe.startsWith(APPDIR)) continue;
      const cmd = fs.readFileSync(`/proc/${d}/cmdline`, 'utf8').replace(/\0/g, ' ').trim();
      const stat = fs.readFileSync(`/proc/${d}/stat`, 'utf8').split(') ')[1].split(' ');
      list.push({ pid: +d, ppid: +stat[1], state: stat[0], name: path.basename(exe), cmd });
    } catch (e) { /* gone */ }
  }
  return list;
}
const isR = (p) => /^(R|Rscript|Rterm)(\.exe)?$/i.test(p.name);
const rProcs = () => procs().filter(isR);
const rendererProcs = () => procs().filter((p) => /--type=renderer/.test(p.cmd));
const shortProcs = () => procs().map((p) => ({ pid: p.pid, ppid: p.ppid, state: p.state, name: p.name, kind: (p.cmd.match(/--type=(\S+)/) || [])[1] || (isR(p) ? (/entry\.R/.test(p.cmd) ? 'app-R' : 'other-R') : 'main') }));
function kill(pid) { log('kill', pid); if (WIN) sh('taskkill', ['/PID', String(pid), '/F'], { quiet: true }); else try { process.kill(pid, 'SIGKILL'); } catch (e) { /* gone */ } }
function suspend(pid) { log('suspend', pid); if (WIN) ps('suspend', pid); else process.kill(pid, 'SIGSTOP'); }
function resume(pid) { log('resume', pid); if (WIN) ps('resume', pid); else try { process.kill(pid, 'SIGCONT'); } catch (e) { /* gone */ } }
function killAll() {
  for (const p of procs()) kill(p.pid);
}

const logsDir = () => (WIN ? path.join(process.env.APPDATA, 'MultiScholaR', 'logs') : path.join(process.env.XDG_CONFIG_HOME || path.join(os.homedir(), '.config'), 'MultiScholaR', 'logs'));
function shellEvents() {
  const dir = logsDir();
  if (!fs.existsSync(dir)) return [];
  const latest = fs.readdirSync(dir).filter((f) => f.startsWith('shell-')).sort().pop();
  if (!latest) return [];
  return fs.readFileSync(path.join(dir, latest), 'utf8').split('\n').filter(Boolean).map((l) => { try { return JSON.parse(l); } catch (e) { return { raw: l }; } });
}
function logEvents(tag) {
  log('shell events', tag, shellEvents().map((e) => { const { time, about, facts, resources, runtime, ...rest } = e; return { t: (time || '').slice(11, 23), ...rest }; }));
}
function saveAppLogs(tag) {
  const dir = logsDir();
  if (!fs.existsSync(dir)) return;
  const dest = path.join(OUT, 'applogs', `${scenarioName}-${tag}`);
  fs.mkdirSync(dest, { recursive: true });
  for (const f of fs.readdirSync(dir)) fs.copyFileSync(path.join(dir, f), path.join(dest, f));
  fs.rmSync(dir, { recursive: true, force: true });
}

// ---------------------------------------------------------------- the page
class Page {
  constructor() { this.ws = null; this.id = 0; this.waiting = new Map(); }
  static async targets() {
    try { return await (await fetch('http://127.0.0.1:9222/json/list', { signal: AbortSignal.timeout(3000) })).json(); } catch (e) { return []; }
  }
  async connect(ms = 60000) {
    const end = Date.now() + ms;
    while (Date.now() < end) {
      const t = (await Page.targets()).find((x) => x.type === 'page');
      if (t) {
        this.ws = new WebSocket(t.webSocketDebuggerUrl);
        await new Promise((res, rej) => { this.ws.onopen = res; this.ws.onerror = rej; setTimeout(rej, 10000); });
        this.ws.onmessage = (m) => { const d = JSON.parse(m.data); if (d.method && this.onevent) this.onevent(d); const w = this.waiting.get(d.id); if (w) { this.waiting.delete(d.id); w(d); } };
        return this;
      }
      await sleep(500);
    }
    throw new Error('no page target on the debugging port');
  }
  send(method, params = {}, ms = 30000) {
    const id = ++this.id;
    return new Promise((resolve, reject) => {
      const timer = setTimeout(() => { this.waiting.delete(id); reject(new Error(`${method}: no answer in ${ms} ms`)); }, ms);
      this.waiting.set(id, (d) => { clearTimeout(timer); if (d.error) reject(new Error(`${method}: ${d.error.message}`)); else resolve(d.result); });
      this.ws.send(JSON.stringify({ id, method, params }));
    });
  }
  async eval(expression, ms) {
    const r = await this.send('Runtime.evaluate', { expression, awaitPromise: true, returnByValue: true }, ms);
    if (r.exceptionDetails) throw new Error(`page script: ${r.exceptionDetails.exception?.description || r.exceptionDetails.text}`.slice(0, 500));
    return r.result.value;
  }
  async waitFor(expression, ms = 60000, what = expression) {
    const end = Date.now() + ms;
    for (;;) {
      let v = false;
      try { v = await this.eval(`Boolean(${expression})`, 15000); } catch (e) { /* busy or reloading */ }
      if (v) return true;
      if (Date.now() > end) throw new Error(`timed out (${ms} ms) waiting for ${what}`.slice(0, 300));
      await sleep(300);
    }
  }
  // Shiny quiet for `quiet` ms, at most `max` ms; returns false when it stayed busy.
  async idle(quiet = 1500, max = 90000) {
    const end = Date.now() + max;
    let since = Date.now();
    while (Date.now() < end) {
      let busy = true;
      try { busy = await this.eval("document.documentElement.classList.contains('shiny-busy') || !!document.querySelector('.shiny-progress-container, .shiny-progress-notification')", 15000); } catch (e) { /* busy */ }
      if (busy) since = Date.now(); else if (Date.now() - since > quiet) return true;
      await sleep(250);
    }
    log('still busy after', String(max));
    return false;
  }
  has(id) { return this.eval(`!!document.getElementById(${JSON.stringify(id)})`); }
  async click(selector, ms = 60000) {
    const s = JSON.stringify(selector);
    await this.waitFor(`document.querySelector(${s})`, ms, selector);
    await this.eval(`document.querySelector(${s}).click()`);
    await this.idle();
  }
  clickId(id, ms) { return this.click(`[id="${id}"]`, ms); }
  testid(id, ms) { return this.click(`[data-testid="${id}"]`, ms); }
  // A real mouse press at the element (a user gesture: downloads, the system's file window).
  async realClick(selector, button = 'left') {
    const s = JSON.stringify(selector);
    await this.waitFor(`document.querySelector(${s})`, 30000, selector);
    const at = await this.eval(`(()=>{const e=document.querySelector(${s});e.scrollIntoView({block:'center'});const r=e.getBoundingClientRect();return {x:r.left+r.width/2,y:r.top+r.height/2,w:r.width,h:r.height};})()`);
    log('real click', selector, at);
    await this.send('Input.dispatchMouseEvent', { type: 'mouseMoved', x: at.x, y: at.y });
    await this.send('Input.dispatchMouseEvent', { type: 'mousePressed', x: at.x, y: at.y, button, clickCount: 1 });
    await this.send('Input.dispatchMouseEvent', { type: 'mouseReleased', x: at.x, y: at.y, button, clickCount: 1 });
  }
  async set(id, value) {
    const i = JSON.stringify(id); const v = JSON.stringify(value);
    await this.waitFor(`document.getElementById(${i})`, 60000, id);
    await this.eval(`(()=>{const el=document.getElementById(${i});const v=${v};const b=window.jQuery&&jQuery(el).data('shiny-input-binding');
      if(el.matches('.tabbable, ul.nav, .shiny-tab-input')){const a=el.querySelector('a[data-value="'+v+'"]');if(a){a.click();return;}}
      if(b){try{b.setValue(el,v);jQuery(el).trigger('change');}catch(e){}}
      Shiny.setInputValue(${i}, v, {priority:'event'});})()`);
    await this.idle(800);
  }
  async select(id, values, multiple = true) {
    const i = JSON.stringify(id);
    await this.waitFor(`document.getElementById(${i})`, 60000, id);
    await this.eval(`(()=>{const el=document.getElementById(${i});const values=${JSON.stringify(values)};const payload=${multiple}?values:values[0];
      if(el.selectize){values.forEach(x=>{if(!el.selectize.options[x])el.selectize.addOption({value:x,label:x,text:x});});el.selectize.setValue(payload,false);}
      else{Array.from(el.options).forEach(o=>o.selected=values.includes(o.value));el.dispatchEvent(new Event('change',{bubbles:true}));}
      Shiny.setInputValue(${i},payload,{priority:'event'});})()`);
    await this.idle(800);
  }
  options(id) {
    return this.eval(`(()=>{const el=document.getElementById(${JSON.stringify(id)});if(!el)return [];return el.selectize?Object.keys(el.selectize.options):Array.from(el.options).map(o=>o.value);})()`);
  }
  text() { return this.eval("document.body.innerText"); }
  async notes(tag) {
    try {
      const n = await this.eval("Array.from(document.querySelectorAll('.shiny-notification, .modal.in .modal-content, #msr-launcher-notice, #msr-chooser-notice, .shiny-output-error')).map(e=>e.innerText.trim().replace(/\\s+/g,' ').slice(0,500)).filter(Boolean)");
      log('on screen', tag, n);
      return n;
    } catch (e) { log('on screen', tag, 'page does not answer'); return []; }
  }
  // For diagnosis when a selector is missing.
  async dump(tag) {
    try {
      const d = await this.eval("Array.from(document.querySelectorAll('button, a.btn, [data-testid], input, select')).filter(e=>e.offsetParent).map(e=>(e.id||'')+'|'+(e.getAttribute('data-testid')||'')+'|'+(e.innerText||e.value||'').trim().slice(0,40)).filter(s=>s!=='||').slice(0,150)");
      log('visible controls', tag, d);
    } catch (e) { log('no dump', tag, e.message); }
  }
}

// ---------------------------------------------------------------- the application
let child = null;
function launch(args = [], env = {}) {
  const out = fs.openSync(path.join(OUT, `${scenarioName}-app-output.log`), 'a');
  const state = { exit: undefined, at: Date.now() };
  child = spawn(EXE, ['--remote-debugging-port=9222', ...args], { env: { ...process.env, ...env }, stdio: ['ignore', out, out], detached: !WIN });
  child.once('exit', (code, signal) => { state.exit = code === null ? `signal ${signal}` : code; state.exitAt = Date.now(); log('application exited', String(state.exit), `${((Date.now() - state.at) / 1000).toFixed(1)} s after start`); });
  state.pid = child.pid;
  log('launched', { args, pid: child.pid });
  return state;
}
const APP_READY = "location.protocol==='http:' && window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected() && document.getElementById('proteomics_box') && document.getElementById('log_terminal_ui') && document.getElementById('log_terminal_ui').children.length>0";
async function ready(ms = 240000) {
  const page = await new Page().connect(ms);
  await page.waitFor(APP_READY, ms, 'the Home page');
  await sleep(1500);
  return page;
}
async function start(args = [], env = {}) {
  const state = launch(args, env);
  const page = await ready();
  log('ready', `${((Date.now() - state.at) / 1000).toFixed(1)} s`);
  return { state, page };
}
async function stop() {
  closeWindow();
  const end = Date.now() + 30000;
  while (Date.now() < end && procs().length) await sleep(500);
  if (procs().length) { log('left after close', shortProcs()); killAll(); await sleep(1000); }
}
function tree(dir, max = 200) {
  const out = [];
  const walk = (d) => {
    if (out.length >= max || !fs.existsSync(d)) return;
    for (const e of fs.readdirSync(d, { withFileTypes: true })) {
      const p = path.join(d, e.name);
      if (e.isDirectory()) walk(p); else { try { out.push(`${path.relative(dir, p).replace(/\\/g, '/')} ${fs.statSync(p).size}`); } catch (er) { /* gone */ } }
    }
  };
  walk(dir);
  return out.sort();
}

async function scenario(name, fn, minutes = 15) {
  scenarioName = name;
  const guard = setTimeout(() => { log('SCENARIO TIME LIMIT'); try { shot(`${name}-timeout`); saveAppLogs('timeout'); killAll(); } catch (e) { /* */ } process.exit(3); }, minutes * 60000);
  log('start', { platform: process.platform, release: os.release() });
  let status = 0;
  try {
    killAll();
    fs.rmSync(logsDir(), { recursive: true, force: true });
    if (WIN) ps('clear');
    await fn();
    log('SCENARIO DONE');
  } catch (e) {
    log('SCENARIO FAILED', e.stack || e.message);
    try { shot(`${name}-failure`); await (await new Page().connect(5000)).dump('at failure'); await (await new Page().connect(5000)).notes('at failure'); } catch (er) { log('no page at failure', er.message); }
    status = 1;
  } finally {
    try { logEvents('end'); saveAppLogs('end'); killAll(); } catch (e) { log('clean-up', e.message); }
    clearTimeout(guard);
  }
  process.exit(status);
}

module.exports = { WIN, OUT, EXE, APPDIR, WORK, HERE, sleep, log, sh, ps, xdo, shot, key, type, windows, appWindow, logWindows, focusApp, closeWindow,
  rightClickAt, procs, rProcs, rendererProcs, shortProcs, kill, suspend, resume, killAll, logsDir, shellEvents, logEvents, saveAppLogs, Page, launch, ready, start, stop, tree, scenario };
