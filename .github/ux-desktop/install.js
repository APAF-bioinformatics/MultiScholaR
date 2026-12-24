'use strict';
// Installer scenarios. Linux: l10 (over an older copy, over an open copy, uninstall), l11 (1 GB disk), l12 (menu start, bare systems).
// Windows: w9 (installer clicked, not silent), w10 (install again, closed and open), w11 (uninstall, what is left).
const fs = require('fs');
const os = require('os');
const path = require('path');
const { spawn } = require('child_process');
const name = process.argv[2];
const WIN = process.platform === 'win32';
const WORK = process.env.UX_WORK;
if (!WIN) {
  process.env.UX_APPDIR = path.join(WORK, `data-${name}`, 'multischolar');
} else if (!process.env.UX_APPDIR) {
  process.env.UX_APPDIR = path.join(process.env.LOCALAPPDATA, 'Programs', 'multischolar');
  process.env.UX_APP = path.join(process.env.UX_APPDIR, 'MultiScholaR.exe');
}
const L = require('./lib');
const { sleep, log, shot } = L;
const S = {};

const run = (cmd, args, env = {}, ms = 600000) => {
  const r = require('child_process').spawnSync(cmd, args, { encoding: 'utf8', timeout: ms, env: { ...process.env, ...env }, maxBuffer: 16 * 1024 * 1024 });
  log('$', [path.basename(cmd), ...args].join(' '), 'exit', String(r.status));
  log('output', `${r.stdout || ''}${r.stderr || ''}`.split('\n').filter(Boolean).slice(-40));
  return r.status;
};
const list = (dir) => (fs.existsSync(dir) ? fs.readdirSync(dir) : ['<absent>']);

// ------------------------------------------------------------------- Linux
function unpack() {
  const dir = path.join(WORK, `unpack-${name}`);
  fs.rmSync(dir, { recursive: true, force: true }); fs.mkdirSync(dir, { recursive: true });
  run('tar', ['-C', dir, '-xzf', process.env.UX_ARCHIVE]);
  return path.join(dir, fs.readdirSync(dir)[0]);
}
function desktopEntry(data) {
  const file = path.join(data, 'applications', 'multischolar.desktop');
  if (!fs.existsSync(file)) return log('menu entry', 'absent');
  const exec = /^Exec="?([^"\n]+)/m.exec(fs.readFileSync(file, 'utf8'))[1];
  log('menu entry', { exec: exec.replace(data, '<data>'), targetExists: fs.existsSync(exec) });
}
const screen = (w = 1920, h = 1080) => L.sh('bash', ['-c', `source "${path.join(L.HERE, 'display.sh')}" ${w} ${h}`]);

S.l10 = async () => {
  screen();
  const data = path.join(WORK, `data-${name}`); const env = { XDG_DATA_HOME: data };
  const src = unpack();
  const older = `${src}-older`;
  run('cp', ['-a', src, older]);
  const vf = path.join(older, 'VERSION.json');
  fs.writeFileSync(vf, fs.readFileSync(vf, 'utf8').replace(/("release": *")[^"]*"/, '$10.9.1"'));
  log('simulated older copy: the same build with release 0.9.1 written in VERSION.json');
  run(path.join(older, 'install.sh'), [], env);
  run(path.join(src, 'install.sh'), [], env);
  log('installed versions', list(path.join(data, 'multischolar'))); desktopEntry(data);
  const version = fs.readdirSync(path.join(data, 'multischolar')).sort().pop();
  const app = path.join(data, 'multischolar', version, 'multischolar');
  const startApp = (exe) => { const c = spawn(exe, ['--remote-debugging-port=9222'], { env: { ...process.env, ...env }, stdio: 'ignore', detached: true }); return c; };
  startApp(app); let page = await L.ready(); shot('r10-linux-app-open');
  log('install.sh again while the same version is open');
  run(path.join(src, 'install.sh'), [], env);
  await sleep(3000); shot('r10-linux-after-reinstall-open');
  log('open application after reinstall', { processes: L.shortProcs().length });
  try { await page.testid('tile-proteomics', 15000); await page.testid('btn-start-analysis', 15000); await sleep(3000); shot('r10-linux-open-app-used-after-reinstall'); await page.notes('after reinstall'); } catch (e) { log('open app no longer usable', e.message); shot('r10-linux-open-app-unusable'); }
  log('uninstall.sh of the newest version while it is open');
  run(path.join(data, 'multischolar', version, 'uninstall.sh'), [], env);
  await sleep(5000); shot('r10-linux-after-uninstall-open');
  log('open application after uninstall', { processes: L.shortProcs().length, versions: list(path.join(data, 'multischolar')) });
  desktopEntry(data);
  L.killAll(); await sleep(2000);
  log('kept', { config: list(path.join(os.homedir(), '.config', 'MultiScholaR')), state: list(path.join(os.homedir(), '.local', 'state', 'multischolar')) });
  log('the menu entry started again (gtk-launch)');
  run('gtk-launch', ['multischolar'], env, 30000);
  await sleep(8000); shot('r10-linux-menu-entry-after-uninstall'); L.logWindows('menu start after uninstall');
};

S.l11 = async () => {
  const data = path.join(WORK, `data-${name}`); fs.mkdirSync(data, { recursive: true });
  const src = unpack();
  run('sudo', ['mount', '-t', 'tmpfs', '-o', `size=1024m,uid=${process.getuid()},gid=${process.getgid()}`, 'tmpfs', data]);
  try {
    run('df', ['-h', data]);
    run(path.join(src, 'install.sh'), [], { XDG_DATA_HOME: data });
    run('df', ['-h', data]);
    log('left behind', list(path.join(data, 'multischolar'))); desktopEntry(data);
  } finally { run('sudo', ['umount', data]); }
};

S.l12 = async () => {
  screen();
  const data = path.join(WORK, `data-${name}`); const env = { XDG_DATA_HOME: data };
  const src = unpack();
  run(path.join(src, 'install.sh'), [], env);
  run('gtk-launch', ['multischolar'], env, 30000);
  await sleep(20000); shot('r12-menu-start'); L.logWindows('menu start');
  run('wmctrl', ['-lx']);
  const w = L.appWindow();
  if (w) { run('xprop', ['-id', w.id, 'WM_CLASS', '_NET_WM_NAME']); log('window icon set', /_NET_WM_ICON\(/.test(L.sh('xprop', ['-id', w.id, '_NET_WM_ICON'], { quiet: true }).slice(0, 200))); }
  L.killAll(); await sleep(2000);
  const script = `set -u
. /etc/os-release; echo "SYSTEM $PRETTY_NAME"
if command -v apt-get >/dev/null; then apt-get update -qq >/dev/null 2>&1; DEBIAN_FRONTEND=noninteractive apt-get install -y -qq --no-install-recommends xvfb xauth >/dev/null 2>&1; else dnf -y -q install xorg-x11-server-Xvfb xorg-x11-xauth which tar gzip >/dev/null 2>&1; fi
useradd -m u; mkdir -p /tmp/a; tar -C /tmp/a -xzf /srv/archive.tar.gz; chown -R u /tmp/a
su u -c '/tmp/a/*/install.sh' 2>&1 | tail -n 8
d=$(echo /home/u/.local/share/multischolar/*)
echo "MISSING LIBRARIES:"; ldd "$d/app/multischolar" | grep 'not found' || echo none
echo "START:"; su u -c "cd; xvfb-run -a timeout 40 $d/multischolar --no-sandbox" > /tmp/start.log 2>&1; echo "exit $?"; head -n 15 /tmp/start.log`;
  for (const image of ['ubuntu:22.04', 'ubuntu:24.04', 'debian:stable', 'fedora:latest']) {
    log('container', image);
    run('docker', ['run', '--rm', '-v', `${process.env.UX_ARCHIVE}:/srv/archive.tar.gz:ro`, image, 'bash', '-c', script], {}, 420000);
  }
};

// ------------------------------------------------------------------- Windows
async function installerRun(exe, prefix, { seconds = 420, everyFirst = 1000, onWindow } = {}) {
  const t = Date.now();
  const child = spawn(exe, [], { stdio: 'ignore' });
  let exit; child.once('exit', (c) => { exit = c; });
  let n = 0; let seen = new Set();
  const base = new Set(L.windows().map((w) => w.title));
  while (exit === undefined && Date.now() - t < seconds * 1000) {
    await sleep(n < 8 ? everyFirst : 8000);
    n += 1;
    const titles = L.windows().filter((w) => !base.has(w.title)).map((w) => w.title);
    const fresh = titles.filter((x) => !seen.has(x));
    fresh.forEach((x) => seen.add(x));
    if (n <= 4 || fresh.length || n % 4 === 0) { shot(`${prefix}-${String(n).padStart(2, '0')}`); log('at', `${((Date.now() - t) / 1000).toFixed(0)} s`, 'new windows', titles); }
    if (onWindow && await onWindow(titles, n, (Date.now() - t) / 1000) === false) break;
  }
  log(prefix, 'installer exit', String(exit), 'after', `${((Date.now() - t) / 1000).toFixed(1)} s`);
  return { exit };
}
const installed = () => {
  const dir = L.APPDIR;
  const link = path.join(process.env.APPDATA, 'Microsoft', 'Windows', 'Start Menu', 'Programs', 'MultiScholaR.lnk');
  const desk = path.join(os.homedir(), 'Desktop', 'MultiScholaR.lnk');
  log('installed state', { programFolder: fs.existsSync(dir), exe: fs.existsSync(L.EXE), startMenu: fs.existsSync(link), desktopShortcut: fs.existsSync(desk) });
};
S.w9 = async () => {
  L.ps('resolution', 1920, 1080);
  shot('r09-before');
  await installerRun(process.env.UX_SETUP, 'r09-installer');
  await sleep(3000); shot('r09-after-3s'); L.logWindows('after install');
  await sleep(20000); shot('r09-after-23s'); log('application started by the installer', L.shortProcs().length > 0);
  installed();
  // the Start menu as the user would look for it
  L.ps('keys', '^{ESC}'); await sleep(2500); L.ps('keys', 'MultiScholaR'); await sleep(3500); shot('r09-start-menu-search'); L.ps('keys', '{ESC}{ESC}');
};
S.w10 = async () => {
  L.ps('resolution', 1920, 1080);
  log('the same installer again, application closed');
  await installerRun(process.env.UX_SETUP, 'r10-windows-again-closed');
  installed();
  log('the same installer again, application open with a project setup window');
  const { state, page } = await L.start();
  await page.testid('tile-proteomics'); await page.testid('btn-start-analysis'); await sleep(2000); shot('r10-windows-app-open');
  await installerRun(process.env.UX_SETUP, 'r10-windows-again-open', { seconds: 240, onWindow: async (titles, n, s) => {
    if (n % 3 === 0) log('application', { exit: String(state.exit), processes: L.shortProcs().length });
    return true;
  } });
  await sleep(5000); shot('r10-windows-again-open-after'); L.logWindows('after');
  log('application after the installer', { exit: String(state.exit), processes: L.shortProcs().length });
  L.logEvents('installer over open application');
  installed();
};
// the installer, then the uninstaller, over an open application with work that was not exported
S.w13 = async () => {
  L.ps('resolution', 1920, 1080);
  const F = require('./flow');
  const work = async (dir) => {
    const s = await L.start(); const page = s.page;
    await F.home(page); F.uniprotCache(dir, 'evidence'); await F.setup(page, 'evidence', dir); await F.importData(page, F.small);
    log('unsaved', await page.eval('window.msrDesktop')); return s;
  };
  const dir = path.join(WORK, 'projects', 'installover');
  let { state } = await work(dir);
  let pressed = 0;
  await installerRun(process.env.UX_SETUP, 'w13-install-open', { seconds: 240, onWindow: async (titles, n) => {
    const box = L.windows().find((w) => /MultiScholaR Setup|MultiScholaR Installer/i.test(w.title) && w.h < 320);
    log('at', String(n), { exit: String(state.exit), processes: L.shortProcs().map((p) => p.kind), titles });
    if (box && pressed < 2) { shot(`w13-question-${pressed}`); pressed += 1; L.ps('front', box.id); await sleep(500); L.ps('keys', '{ENTER}'); await sleep(1500); shot(`w13-after-ok-${pressed}`); }
    return true;
  } });
  await sleep(8000); shot('w13-after-install'); L.logWindows('after the installer'); log('after', { exit: String(state.exit), processes: L.shortProcs() }); L.logEvents('install over open application'); installed();
  L.killAll(); await sleep(3000);
  if (!fs.existsSync(L.EXE)) { log('the program is gone'); return; }
  ({ state } = await work(path.join(WORK, 'projects', 'uninstallover')));
  await uninstall('w13-uninstall-open', state);
  log('projects still there', L.tree(path.join(WORK, 'projects'), 5000).length, 'roaming', fs.existsSync(path.join(process.env.APPDATA, 'MultiScholaR')), 'local', list(path.join(process.env.LOCALAPPDATA, 'MultiScholaR')));
};
async function uninstall(prefix, state) {
  const exe = path.join(L.APPDIR, 'Uninstall MultiScholaR.exe');
  log('uninstaller present', fs.existsSync(exe));
  await installerRun(exe, prefix, { seconds: 90 });
  // the uninstaller copies itself and goes on after the first process ends
  let answered = false;
  for (let i = 1; i <= 8; i++) { await sleep(i < 4 ? 2000 : 15000);
    // the uninstaller's "Are you sure" box: press OK once
    const box = L.windows().find((w) => w.title === 'MultiScholaR Uninstall');
    if (box && !answered && i >= 2) { shot(`${prefix}-question`); L.ps('lclick', box.x + 163, box.y + 105); answered = true; log('pressed OK on the question'); await sleep(8000); shot(`${prefix}-after-ok`); L.logWindows(`${prefix} after OK`); }
    else if (box && answered) { const t = `${prefix}-removed-box`; shot(t); log('second box', [box.w, box.h], 'files still there', fs.existsSync(L.EXE)); L.ps('lclick', box.x + 358, box.y + 156); await sleep(10000); shot(`${t}-after-ok`); log('after OK on the second box: files still there', fs.existsSync(L.EXE)); }
    if (i <= 5 || i === 8) { shot(`${prefix}-later-${i}`); L.logWindows(`${prefix} later ${i}`); } if (i >= 4 && !fs.existsSync(L.EXE)) break; }
  if (state) log('open application', { exit: String(state.exit), processes: L.shortProcs().length });
  installed();
}
S.w11 = async () => {
  L.ps('resolution', 1920, 1080);
  if (process.env.UX_CLOSED_ONLY) { log('uninstall with the application closed'); await uninstall('r10-windows-uninstall-closed'); log('left', { program: fs.existsSync(L.APPDIR), roaming: fs.existsSync(path.join(process.env.APPDATA, 'MultiScholaR')) }); return; }
  const { state, page } = await L.start();
  await page.testid('tile-proteomics'); await sleep(1000);
  log('uninstall while the application is open');
  await uninstall('r10-windows-uninstall-open', state);
  L.killAll(); for (const im of ['Un_A.exe', 'Au_.exe']) L.sh('taskkill', ['/F', '/IM', im]); await sleep(3000);
  if (!fs.existsSync(L.EXE)) await installerRun(process.env.UX_SETUP, 'r10-windows-reinstall');
  log('uninstall with the application closed');
  await uninstall('r10-windows-uninstall-closed');
  const left = (d) => (fs.existsSync(d) ? { exists: true, entries: list(d), files: L.tree(d, 2000).length } : { exists: false });
  log('left behind', { program: left(L.APPDIR), roaming: left(path.join(process.env.APPDATA, 'MultiScholaR')), local: left(path.join(process.env.LOCALAPPDATA, 'MultiScholaR')),
    updater: left(path.join(process.env.LOCALAPPDATA, 'multischolar-updater')), projects: fs.existsSync(path.join(WORK, 'projects')) });
};

// re-audit: Cancel, OK, silent, and with no application open; installer and uninstaller
async function boxes(exe, args, prefix, plan, seconds) {
  const base = new Set(L.windows().map((w) => w.id)); const child = spawn(exe, args, { stdio: 'ignore' }); let exit; child.once('exit', (c) => { exit = c; });
  const t = Date.now(); let n = 0; let last = null; let quiet = 0;
  while (Date.now() - t < seconds * 1000 && quiet < 6) {
    await sleep(2500); const all = L.windows().filter((w) => !base.has(w.id) && /Setup|Uninstall/.test(w.title)); if (all.length) log('windows', all.map((w) => [w.title, w.w, w.h])); const box = all.filter((w) => !(/Setup/.test(w.title) && w.h < 170)).sort((a, b) => a.h - b.h)[0];
    const size = box && box.h < 260 ? `${box.id}` : null;
    if (size && size !== last) { n += 1; last = size; L.ps('front', box.id); await sleep(700); shot(`${prefix}-box-${n}`); const k = plan[n - 1] || 'none';
      log('BOX', prefix, n, box.title, [box.x, box.y, box.w, box.h], 'answer', k);
      if (k !== 'none') { L.ps('lclick', box.x + box.w - (k === 'ok' ? 141 : 60), box.y + box.h - 26); await sleep(2500); log('box gone', !L.windows().some((w) => w.id === box.id)); } }
    quiet = exit !== undefined && !box ? quiet + 1 : 0;
  }
  shot(`${prefix}-end`); if (exit === undefined) { log('stopped by the test', prefix); child.kill(); await sleep(2000); }
  log('RESULT', prefix, { exit: String(exit), boxes: n, seconds: Math.round((Date.now() - t) / 1000), program: fs.existsSync(L.EXE), processes: L.shortProcs().map((p) => p.kind) });
}
S.ra = async () => {
  L.ps('resolution', 1920, 1080); const un = path.join(L.APPDIR, 'Uninstall MultiScholaR.exe');
  const open = async () => { const s = await L.start(); await s.page.testid('tile-proteomics'); await sleep(1000); return s.state; };
  let st = await open(); await boxes(process.env.UX_SETUP, [], 'install-cancel', ['cancel'], 90); log('app after Cancel', String(st.exit));
  await boxes(process.env.UX_SETUP, [], 'install-ok', ['ok'], 260); log('app after OK', String(st.exit)); L.killAll(); await sleep(3000);
  await boxes(process.env.UX_SETUP, [], 'install-closed', [], 260); L.killAll(); await sleep(3000);
  st = await open(); await boxes(process.env.UX_SETUP, ['/S'], 'install-silent', [], 200); log('app after the silent install', String(st.exit)); L.killAll(); await sleep(3000);
  st = await open(); await boxes(un, [], 'uninstall-cancel', ['ok', 'cancel'], 90); log('app after Cancel in the uninstaller', String(st.exit)); if (st.exit !== undefined) { L.killAll(); await sleep(2000); st = await open(); }
  await boxes(un, [], 'uninstall-ok', ['ok', 'ok', 'only'], 200); log('app after the uninstaller', String(st.exit)); await sleep(8000); installed(); L.killAll();
  if (!fs.existsSync(L.EXE)) await boxes(process.env.UX_SETUP, ['/S'], 'install-again', [], 200); await sleep(3000); L.killAll(); await sleep(3000);
  if (fs.existsSync(L.EXE)) await boxes(un, [], 'uninstall-closed', ['ok', 'only'], 200); installed();
};
if (!S[name]) { console.error(`unknown ${name}`); process.exit(2); }
L.scenario(name, S[name], Number(process.env.UX_MINUTES || 20));
