'use strict';
// KIT-176: ELECTRON_RUN_AS_NODE from the caller's environment (a shell an editor extension or a coding agent
// opened). The binary ignores it (the runAsNode fuse is off, package.json electronFuses); it is kept here for
// the start event and removed, so nothing the shell starts (R, the probe, the system's opener) inherits it.
const RUN_AS_NODE_VARIABLE = process.env.ELECTRON_RUN_AS_NODE;
delete process.env.ELECTRON_RUN_AS_NODE;
// MultiScholaR desktop shell (KIT-134 P3, revision 2.0, 2.0.5). From the KIT-130 spike's main.js.
//
// One window that shows only the application served on 127.0.0.1 by the bundled R. The shell:
// takes a single-instance lock (a second start focuses the first window and starts no R); probes
// the host once for the launcher the package can use; starts the bundled Rscript (--vanilla, with
// R's home, library and Python inside the bundle and nothing from the user's R, packages, profile
// or Python) on a free port; waits for HTTP 200; refuses navigation and new windows to any other
// origin (https links open in the system browser); and, when the window closes, stops the whole R
// process tree. Logs go to Electron's logs folder, one shell log and one R log per start; the run
// folder (the application's working files) to %LOCALAPPDATA%\MultiScholaR\run\<stamp> or
// $XDG_STATE_HOME/multischolar/run/<stamp>, the last five kept.

const { app, BrowserWindow, Menu, clipboard, dialog, ipcMain, nativeImage, nativeTheme, powerMonitor, screen, session, shell } = require('electron');
const { spawn, spawnSync } = require('child_process');
const fs = require('fs');
const http = require('http');
const net = require('net');
const os = require('os');
const path = require('path');
const { checkChoosePathCall, checkPageSender, dialogOptions } = require('./choose-path');
const { spaceFreeTemp, removeFolder, noteFolder, removeNoted } = require('./temp-folder');
const { readProjectFolder } = require('./results-folder');
const { watchHang } = require('./hang-watch');
const { followLines, openForAppend } = require('./output-tail');
const texts = require('./messages');

const isWindows = process.platform === 'win32';
const resources = app.isPackaged ? process.resourcesPath : __dirname;
const runtime = path.join(resources, 'runtime');
const entryScript = path.join(resources, 'entry.R');
// P-7: the one place for the addresses to report a problem to (packed beside the shell; in the repository under inst/).
const report = readJson(app.isPackaged ? path.join(resources, 'report-problem.json')
  : path.join(__dirname, '..', '..', 'inst', 'report-problem.json')) || {};
const stamp = readJson(path.join(resources, 'VERSION.json')) || { release: app.getVersion() };
const startedAt = new Date().toISOString().replace(/[:.]/g, '-');
const KEEP_RUN_FOLDERS = 5;
const KEEP_LOG_STARTS = 20; // G6-12

// Lifecycle-test hooks, set only by packaging/electron/lifecycle-test.js: an event log to append
// to, and a file whose appearance closes the window (the same path as the user closing it).
const testLog = process.env.MSR_LIFECYCLE_LOG;
const testCloseFile = process.env.MSR_LIFECYCLE_CLOSE;
// KIT-376: a file holding one fault word (renderer, throw, reject or hang). It acts only when the lifecycle log is
// set as well, so it stays idle in a normal start; its content is compared with the four words and never evaluated.
const testFaultFile = testLog ? process.env.MSR_LIFECYCLE_FAULT : undefined;
// KIT-382: a JSON list of canned dialog answers (a path or null, used in order) and a JSON file of probe steps that the
// shell runs in each page it loads. Both act only when the lifecycle log is set; with it set the real dialog is never opened.
const testDialogFile = testLog ? process.env.MSR_LIFECYCLE_DIALOG : undefined;
const testProbeFile = testLog ? process.env.MSR_LIFECYCLE_PROBE : undefined;
if (testLog) app.disableHardwareAcceleration(); // the runners have no GPU

let shellLog = null;
let rProcess = null;
let rExited = false;
let madeTempFolder = null; // a temporary folder made for R (temp-folder.js), removed on quit
let rLogFile = null; // the engine's log, once startR has named it
let rOutput = null; // Windows: the watch on that log (output-tail.js)
// The Linux launcher (packaging/linux/Rscript) exits 69 when the host has no /usr/bin/which (decision M25).
let rExitCode = null;
const MISSING_WHICH = 'MultiScholaR needs the program "which" (/usr/bin/which), which this computer does not have. '
  + 'Install it (Fedora, RHEL: sudo dnf install which; Arch Linux: sudo pacman -S which; Debian, Ubuntu: '
  + 'sudo apt install debianutils; openSUSE: sudo zypper install which), then start MultiScholaR again.';
let mainWindow = null;
let origin = null;
let runFolder = null;
let about = {}; // the citation, the licence and the default project folder, as R reports them (entry.R)
let launcher = { launcher: 'unknown', reason: 'R has not reported its launcher' };
// KIT-156: set when R reports the test setting (MULTISCHOLAR_TEST_FEATURES=1, packaging/electron/entry.R).
let testFeatures = null;
let quitting = false;
let answered = false; // the application has answered once
let closeConfirmed = false; // G1-36: the window may close without a (further) question
let closeAsking = false;
let pageGone = false; // G6-01: the page's process died
let relaunching = false;
let engineStoppedShown = false;

function readJson(file) {
  try { return JSON.parse(fs.readFileSync(file, 'utf8')); } catch (error) { return null; }
}

function record(event, data = {}) {
  const line = JSON.stringify({ time: new Date().toISOString(), event, ...data });
  if (shellLog) shellLog.write(`${line}\n`);
  if (testLog) fs.appendFileSync(testLog, `${line}\n`);
  if (!app.isPackaged) console.log(line);
}

// ------------------------------------------------- KIT-376: dying processes and shell exceptions
// Lines for these events are written with fs.appendFileSync (to the shell log and the test log), because the async
// stream is not flushed when the process ends or while a synchronous dialog is open. Before the shell log exists
// (before ready) nothing is written and the dialog still appears.
let shellLogFile = null;
let startedMs = null;
let inFatalHandler = false; // one-shot guard against re-entry if a handler itself throws

function recordSync(event, data = {}) {
  const line = JSON.stringify({ time: new Date().toISOString(), event, startedAt, ...data });
  try {
    if (shellLogFile) fs.appendFileSync(shellLogFile, `${line}\n`);
    if (testLog) fs.appendFileSync(testLog, `${line}\n`);
    if (!app.isPackaged) console.log(line);
  } catch (error) { /* a failed write must not end the process */ }
}

const WITHHOLD_PATTERN = /authorization|bearer|key=|api_key|apikey|token|secret|password/i;
// A path is quoted (it may then hold spaces) or runs to the next space, quote, bracket or colon.
const PATH_PATTERN = /(?<![\w.:/\\])(?:(['"`])((?:[A-Za-z]:[\\/]|\\\\|\/)[^\r\n]*?)\1|((?:[A-Za-z]:[\\/]|\\\\|\/)[^\s'"`()<>|*?:]*))/g;

function allowedFolders() {
  const folders = [resources, stateRoot()];
  try { folders.push(app.getPath('logs')); } catch (error) { /* before the path is known */ }
  return folders.map((folder) => (isWindows ? folder.toLowerCase() : folder).replace(/\\/g, '/').replace(/\/+$/, ''));
}

// Any absolute path outside the install, logs and run folders is cut to its last two segments.
function shortenPaths(text) {
  const allowed = allowedFolders();
  const cut = (found) => {
    const normal = (isWindows ? found.toLowerCase() : found).replace(/\\/g, '/').replace(/\/+$/, '');
    if (allowed.some((folder) => normal === folder || normal.startsWith(`${folder}/`))) return found;
    return `.../${found.split(/[\\/]+/).filter(Boolean).slice(-2).join('/')}`;
  };
  return text.replace(PATH_PATTERN, (all, quote, quoted, bare) => (quote ? `${quote}${cut(quoted)}${quote}` : cut(bare)));
}

// name, message and stack of a thrown value; message and stack are both withheld when either holds a key-like word.
function describeError(reason) {
  const isError = reason instanceof Error;
  let message;
  try { message = isError ? String(reason.message) : String(reason); } catch (error) { message = 'unreadable'; }
  const stack = isError ? String(reason.stack || '').split('\n').slice(0, 20).join('\n') : '';
  const name = isError ? String(reason.name) : 'NotAnError';
  if (WITHHOLD_PATTERN.test(message) || WITHHOLD_PATTERN.test(stack)) return { name, message: 'withheld', stack: 'withheld' };
  return { name, message: shortenPaths(message), stack: shortenPaths(stack) };
}

// Logged, never an exit beyond today's behaviour. Outside test mode an uncaught exception keeps Electron's own box
// (a handler removes it); a rejection shows none (the base runs show Electron 45 shows none either; see the ledger row).
function onShellError(event, reason, showBox) {
  if (inFatalHandler) return;
  inFatalHandler = true;
  try {
    recordSync(event, describeError(reason));
    if (showBox && !testLog) {
      dialog.showErrorBox('A JavaScript error occurred in the main process', String((reason && reason.stack) || reason));
    }
  } catch (error) { /* the process goes on as it did before the handler */ }
  inFatalHandler = false;
}
process.on('uncaughtException', (error) => onShellError('uncaught-exception', error, true));
process.on('unhandledRejection', (reason) => onShellError('unhandled-rejection', reason, false));

// ------------------------------------------------------------------- folders
function stateRoot() {
  if (isWindows) return path.join(process.env.LOCALAPPDATA || app.getPath('appData'), 'MultiScholaR');
  return path.join(process.env.XDG_STATE_HOME || path.join(os.homedir(), '.local', 'state'), 'multischolar');
}

// The note of the temporary folders made under ProgramData (temp-folder.js), in this user's own data folder.
const tempNote = () => path.join(app.getPath('userData'), 'temp-folders.txt');
const QUICK = [200]; // one retry, where a removal stands between the user and the application's start

// Removes what an earlier start noted and could not remove, or was killed before it could.
function removeLeftTempFolders(pauses) {
  try {
    for (const folder of removeNoted(tempNote(), pauses)) recordSync('temp-folder-left', { folder });
  } catch (error) { recordSync('temp-folder-note-failed', { message: String(error.message) }); }
}

function newRunFolder() {
  const parent = path.join(stateRoot(), 'run');
  fs.mkdirSync(parent, { recursive: true });
  const folder = path.join(parent, startedAt);
  fs.mkdirSync(folder, { recursive: true });
  const old = fs.readdirSync(parent).sort();
  for (const name of old.slice(0, Math.max(0, old.length - KEEP_RUN_FOLDERS))) {
    removeFolder(path.join(parent, name), QUICK);
  }
  return folder;
}

// G6-12: the logs of the last starts are kept.
function pruneLogs() {
  const folder = app.getPath('logs');
  const starts = [...new Set(fs.readdirSync(folder).map((name) => /^(?:shell|r)-(.+)\.log$/.exec(name))
    .filter(Boolean).map((found) => found[1]))].sort();
  for (const old of starts.slice(0, Math.max(0, starts.length - KEEP_LOG_STARTS))) {
    for (const name of [`shell-${old}.log`, `r-${old}.log`]) {
      try { fs.rmSync(path.join(folder, name), { force: true }); } catch (error) { /* in use */ }
    }
  }
}

// ----------------------------------------------------------- the start-up probe
// The host facts that decide whether the package's systemd worker can run here (revision 2.0,
// 2.0.5, step 1): Linux; systemctl, systemd-run and busctl; a user manager that answers; the
// unified cgroup v2 hierarchy; the memory controller delegated to the user manager; kernel 6.12 or
// later (R/utils_workflow_execution.R, openWorkflowPeakWindow); and a user D-Bus on which systemd
// answers. Otherwise the plain launcher. The package's entry takes the result (MSR_LAUNCHER_PROBE)
// and owns the rest of the order: the trial unit, and the in-process fallback.
function probeLauncher() {
  const started = Date.now();
  const facts = { platform: process.platform, kernel: os.release() };
  const verdict = (choice, reason) => ({ launcher: choice, reason, facts, ms: Date.now() - started });
  if (process.platform !== 'linux') return verdict('process', `${process.platform}: no systemd`);
  const onPath = (name) => ['/usr/bin', '/bin'].some((dir) => fs.existsSync(path.join(dir, name)));
  facts.tools = Object.fromEntries(['systemctl', 'systemd-run', 'busctl'].map((name) => [name, onPath(name)]));
  if (!Object.values(facts.tools).every(Boolean)) return verdict('process', 'systemctl, systemd-run or busctl is missing');
  const manager = spawnSync('/usr/bin/systemctl', ['--user', 'show-environment'], { timeout: 1500, stdio: 'ignore' });
  facts.userManager = manager.status === 0;
  if (!facts.userManager) return verdict('process', 'the user service manager does not answer');
  let cgroup = '';
  try { cgroup = fs.readFileSync('/proc/self/cgroup', 'utf8').trim(); } catch (error) { /* none */ }
  facts.cgroup = cgroup;
  if (!/^0::[^\n]*$/.test(cgroup)) return verdict('process', 'not the unified cgroup v2 hierarchy');
  const uid = process.getuid();
  const managerCgroup = `/sys/fs/cgroup/user.slice/user-${uid}.slice/user@${uid}.service`;
  let controllers = '';
  try { controllers = fs.readFileSync(path.join(managerCgroup, 'cgroup.controllers'), 'utf8'); } catch (error) { /* none */ }
  facts.controllers = controllers.trim();
  if (!controllers.split(/\s+/).includes('memory')) return verdict('process', 'the memory controller is not delegated to the user manager');
  const [major, minor] = os.release().split(/[.-]/).map((part) => Number.parseInt(part, 10));
  if (!(major > 6 || (major === 6 && minor >= 12))) return verdict('process', `kernel ${major}.${minor} is older than 6.12`);
  // Last, the user D-Bus itself, not only busctl: the package creates the application's slice with
  // busctl --user (createWorkflowApplicationSlice). systemctl reaches the user manager over its
  // private socket, so it answers on a host without a user bus (GitHub's ubuntu-24.04 runner, runs
  // 44055833237 and 44059705566), where the slice call then fails with "Failed to connect to bus".
  const bus = spawnSync('/usr/bin/busctl', ['--user', 'call', 'org.freedesktop.systemd1', '/org/freedesktop/systemd1',
    'org.freedesktop.DBus.Peer', 'Ping'], { timeout: 1500, stdio: 'ignore' });
  facts.userBus = bus.status === 0;
  if (!facts.userBus) return verdict('process', 'the user D-Bus does not answer');
  return verdict('systemd', 'systemd worker: every host requirement holds');
}

// ------------------------------------------------------------------------- R
// The user's environment minus everything that could steer R or Python to another installation.
// On Linux the launcher inside the bundle (packaging/linux/Rscript) sets R's environment; on
// Windows it is set here (KIT-130, "What the launcher must set").
function rEnvironment(probe, runFolder) {
  const steering = /^(PATH|RHOME|R_.*|RTOOLS.*|RETICULATE_.*|PYTHON.*|CONDA_.*|VIRTUAL_ENV|BASILISK_.*|LD_LIBRARY_PATH|MSR_LIFECYCLE_.*)$/i;
  const env = {};
  for (const [key, value] of Object.entries(process.env)) {
    if (!steering.test(key)) env[key] = value;
  }
  env.MSR_LAUNCHER_PROBE = JSON.stringify(probe);
  env.MSR_RUN_FOLDER = runFolder;
  if (isWindows) {
    const systemRoot = process.env.SystemRoot || 'C:\\Windows';
    // Windows PowerShell's folder too: shinyFiles lists the drives with powershell where WMIC is
    // gone (Windows Server 2025, Windows 11 24H2), and the session fails without it (run 43945108934).
    env.PATH = `${systemRoot}\\System32;${systemRoot};${systemRoot}\\System32\\WindowsPowerShell\\v1.0`;
    // Neither folder exists: R keeps only its own library on the search path.
    env.R_LIBS_USER = path.join(runtime, 'R', 'no-user-library');
    env.R_LIBS_SITE = path.join(runtime, 'R', 'no-site-library');
    // R for Windows puts Rtools' folders at the front of its own PATH; this one does not exist.
    env.RTOOLS45_HOME = path.join(runtime, 'no-rtools');
    env.RETICULATE_PYTHON = path.join(runtime, 'python', 'python.exe');
    env.PYTHONNOUSERSITE = '1';
    env.RSTUDIO_PANDOC = path.join(runtime, 'pandoc');
    // KIT-167: the sequence search program of the reference mapping; the package checks its SHA-256.
    env.MSR_DIAMOND = path.join(runtime, 'diamond', 'diamond.exe');
    // The saved-entity store must not take WSL's bash or other GNU tools found on the host (F6).
    env.MULTISCHOLAR_DISABLE_TOOLS = 'bash,dd,sha256sum,sync,tar,cp';
    env.MSR_BUNDLE = runtime;
  }
  return env;
}

function freePort() {
  return new Promise((resolve, reject) => {
    const server = net.createServer();
    server.once('error', reject);
    server.listen(0, '127.0.0.1', () => {
      const { port } = server.address();
      server.close(() => resolve(port));
    });
  });
}

// A line of the engine's output: the ones the shell reads.
function engineLine(line) {
  if (line.startsWith('MSR-LAUNCHER ')) {
    try { launcher = JSON.parse(line.slice('MSR-LAUNCHER '.length)); } catch (error) { launcher = { launcher: 'unreadable', reason: line }; }
    record('launcher', launcher);
    applyLauncher();
  } else if (line.startsWith('MSR-ABOUT ')) {
    try { about = JSON.parse(line.slice('MSR-ABOUT '.length)); } catch (error) { record('about-unreadable'); }
  } else if (line.startsWith('MSR-TEST-FEATURES ')) {
    try { testFeatures = JSON.parse(line.slice('MSR-TEST-FEATURES '.length)); } catch (error) { testFeatures = { unreadable: line }; }
    record('test-features', testFeatures);
    if (mainWindow) mainWindow.setTitle(title());
  }
}

// Linux and macOS: the engine's output comes through two pipes, which the shell copies into the log.
function followPipes(child) {
  const rLog = fs.createWriteStream(rLogFile, { flags: 'a' });
  let pending = '';
  child.stdout.on('data', (chunk) => {
    rLog.write(chunk);
    pending += chunk.toString();
    const lines = pending.split(/\r?\n/);
    pending = lines.pop();
    lines.forEach(engineLine);
  });
  child.stderr.on('data', (chunk) => rLog.write(chunk));
}

function startR(port, runFolder, probe) {
  const env = rEnvironment(probe, runFolder);
  // Before the log is opened: where no usable temporary folder can be had, the start stops with the reason.
  removeLeftTempFolders(QUICK);
  madeTempFolder = spaceFreeTemp(env, isWindows);
  if (madeTempFolder) {
    record('temp-folder', { folder: madeTempFolder });
    try { noteFolder(tempNote(), madeTempFolder); } catch (error) { record('temp-folder-note-failed', { message: String(error.message) }); }
  }
  const rscript = isWindows ? path.join(runtime, 'R', 'bin', 'Rscript.exe') : path.join(runtime, 'bin', 'Rscript');
  rLogFile = path.join(app.getPath('logs'), `r-${startedAt}.log`);
  // Windows: stdout and stderr go straight to the log file, never to a pipe (output-tail.js says why). Where the logs
  // folder cannot be written, the run folder takes the log.
  let logHandle = null;
  if (isWindows) {
    const opened = openForAppend([rLogFile, path.join(runFolder, `r-${startedAt}.log`)],
      (file, error) => record('r-log-failed', { file, message: String(error.message) }));
    if (!opened) throw new Error('the log file of the analysis engine cannot be written');
    rLogFile = opened.file;
    logHandle = opened.fd;
    rOutput = followLines(rLogFile, engineLine);
  }
  rProcess = spawn(rscript, ['--vanilla', entryScript, String(port), runFolder, String(process.pid)], {
    env,
    cwd: runFolder,
    stdio: isWindows ? ['ignore', logHandle, logHandle] : ['ignore', 'pipe', 'pipe'],
    windowsHide: true,
    detached: !isWindows, // its own process group, so the whole group can be signalled
  });
  if (logHandle !== null) fs.closeSync(logHandle); // the engine holds its own
  rProcess.once('error', (error) => {
    rExited = true;
    record('r-spawn-error', { message: String(error) });
  });
  rProcess.once('exit', (code, signal) => {
    rExited = true;
    rExitCode = code;
    if (rOutput) rOutput.stop(); // its last lines, before anything is said about the exit
    record('r-exited', { code, signal });
    // KIT-376: an exit while the shell is not quitting is written synchronously, before the synchronous box.
    if (!quitting) {
      recordSync('r-exited-unexpectedly', { code, signal, windowOpen: Boolean(mainWindow), msSinceStart: startedMs === null ? null : Date.now() - startedMs });
    }
    // G6-03: before the first answer the start-up code gives the one message.
    if (!quitting && mainWindow && answered) engineStoppedBox();
  });
  if (!isWindows) followPipes(rProcess);
  record('r-started', { pid: rProcess.pid, rscript, port, runFolder });
}

// Called once the windows are closed (and after a failed start): its pauses hold up no window.
function removeTempFolder() {
  if (!madeTempFolder) return;
  const folder = madeTempFolder;
  madeTempFolder = null;
  if (!removeFolder(folder)) recordSync('temp-folder-left', { folder });
  removeLeftTempFolders([]); // takes it, once gone, out of the note
}

// Stops the R process tree: Linux, the process group, then SIGKILL after 5 s; Windows,
// taskkill /T /F (bin\Rscript.exe runs bin\x64\Rscript.exe as a child; ending the parent alone leaves R running).
// Under the systemd worker the application runs in units of the user manager, outside R's process
// group: their slice (named on the MSR-LAUNCHER line) is stopped first.
function stopR() {
  if (launcher.launcher === 'systemd' && /^multischolarwfx[a-f0-9]{16}\.slice$/.test(launcher.slice || '')) {
    const stopped = spawnSync('/usr/bin/systemctl', ['--user', 'stop', launcher.slice], { timeout: 15000, stdio: 'ignore' });
    record('slice-stopped', { slice: launcher.slice, status: stopped.status });
  }
  return new Promise((resolve) => {
    if (!rProcess || rExited) {
      resolve();
      return;
    }
    const hardStop = setTimeout(() => {
      if (!isWindows) {
        try { process.kill(-rProcess.pid, 'SIGKILL'); } catch (error) { /* already gone */ }
      }
      resolve();
    }, 5000);
    rProcess.once('exit', () => {
      clearTimeout(hardStop);
      resolve();
    });
    if (isWindows) {
      const taskkill = path.join(process.env.SystemRoot || 'C:\\Windows', 'System32', 'taskkill.exe');
      spawnSync(taskkill, ['/pid', String(rProcess.pid), '/T', '/F'], { windowsHide: true });
    } else {
      try { process.kill(-rProcess.pid, 'SIGTERM'); } catch (error) { /* already gone */ }
    }
  });
}

function waitForApplication(port, timeoutMs = 300000) {
  const started = Date.now();
  return new Promise((resolve, reject) => {
    const attempt = () => {
      if (rExited) {
        reject(new Error(!isWindows && rExitCode === 69 ? MISSING_WHICH : 'R exited before the application answered'));
        return;
      }
      const retry = () => {
        if (Date.now() - started > timeoutMs) reject(new Error('the application did not answer in time'));
        else setTimeout(attempt, 500);
      };
      http.get({ host: '127.0.0.1', port, path: '/', timeout: 2000 }, (response) => {
        response.resume();
        if (response.statusCode === 200) resolve(Date.now() - started);
        else retry();
      }).on('error', retry).on('timeout', function onTimeout() { this.destroy(); });
    };
    attempt();
  });
}

// KIT-376 test faults (lifecycle test only). The messages carry paths outside the installation (throw) and a
// token-like text (reject) so the test can see what is cut or withheld from the log lines.
const FAULT_PATHS = isWindows
  ? "'C:\\KIT376 projects\\private data\\input.csv' and '\\\\kit376-server\\share\\project\\input.csv'"
  : "'/home/kit376 user/private data/input.csv'";
const HANG_SCRIPT = '(() => { const end = Date.now() + 45000; while (Date.now() < end) { /* busy */ } return true; })()';

function runTestFault(word, contents) {
  if (!['renderer', 'throw', 'reject', 'hang', 'confirm'].includes(word)) return;
  record('test-fault', { fault: word });
  if (word === 'renderer') {
    contents.forcefullyCrashRenderer();
  } else if (word === 'throw') {
    setTimeout(() => { throw new Error(`KIT-376 fault: cannot read ${FAULT_PATHS}`); }, 0);
  } else if (word === 'reject') {
    setTimeout(() => { Promise.reject(new Error('KIT-376 fault: the request carried token=KIT376SENTINEL')); }, 0);
  } else if (word === 'confirm') {
    contents.executeJavaScript("setTimeout(() => window.confirm('KIT-376 fault'), 0)").catch(() => {});
  } else {
    // Not awaited; one input event during the loop, which Chromium must acknowledge for 'unresponsive' to be raised.
    contents.executeJavaScript(HANG_SCRIPT).catch(() => {});
    setTimeout(() => contents.sendInputEvent({ type: 'mouseMove', x: 5, y: 5 }), 1000);
  }
}

// ------------------------------------------------------------------- KIT-382: the dialog stub and probe (lifecycle test only)
// The stub answers choose-path calls from the canned list, in order (then null), and logs the options it received (never a
// path). Without a readable list the call is refused. The probe runs fixed page code with the steps of the probe file as
// data (JSON.parse of a string literal; the file is never evaluated), and logs what came back without any path.
let stubIndex = 0;

function stubbedChoice(options) {
  const answers = readJson(testDialogFile || '');
  if (!Array.isArray(answers)) return undefined;
  record('dialog-stub', { options });
  const next = stubIndex < answers.length ? answers[stubIndex] : null;
  stubIndex += 1;
  return typeof next === 'string' ? next : null;
}

const DIALOG_PROBE = `async (steps) => {
  const exposed = window.msrShell;
  const exposure = { present: Boolean(exposed), keys: exposed ? Object.keys(exposed) : null, require: typeof window.require,
    process: typeof window.process, ipcRenderer: typeof window.ipcRenderer };
  const results = [];
  for (const step of steps) {
    if (step.type === 'call') {
      try { results.push({ name: step.name, status: 'resolved', value: await window.msrShell.choosePath(step.request) }); }
      catch (error) { results.push({ name: step.name, status: 'rejected', message: String(error && error.message).slice(0, 160) }); }
    } else if (step.type === 'pair') {
      const box = document.createElement('input');
      box.id = 'kit382probe_typed';
      document.body.appendChild(box);
      const button = document.createElement('button');
      button.id = 'kit382probe';
      button.className = 'shinyFiles btn';
      button.setAttribute('data-title', 'KIT-382 probe');
      document.body.appendChild(button);
      button.click();
      const started = Date.now();
      while (!box.value && Date.now() - started < 4000) await new Promise((resolve) => setTimeout(resolve, 100));
      results.push({ name: step.name, status: 'clicked', boxValue: box.value, modals: document.querySelectorAll('.sF-modal').length });
    }
  }
  return { exposure, results };
}`;

async function runDialogProbe(contents, page) {
  const spec = readJson(testProbeFile || '');
  const steps = spec && spec[page];
  if (!Array.isArray(steps)) return;
  const answers = readJson(testDialogFile || '') || [];
  const tidy = (value) => (typeof value === 'string' ? { string: true, matchesStub: answers.includes(value) } : value);
  try {
    const out = await contents.executeJavaScript(`(${DIALOG_PROBE})(JSON.parse(${JSON.stringify(JSON.stringify(steps))}))`);
    record('test-probe', { page, exposure: out.exposure, results: out.results.map((r) => ({ ...r, value: tidy(r.value), boxValue: tidy(r.boxValue) })) });
  } catch (error) {
    record('test-probe', { page, error: String(error).slice(0, 200) });
  }
}

// ------------------------------------------------------------------- KIT-382: the system's file and folder dialog
// The one channel from the page to the shell (preload.js exposes window.msrShell.choosePath). The call is refused unless it
// comes from the top frame of the application's own window at exactly the application's origin (choose-path.js; checked
// before any await). It returns one chosen path or null, and nothing else. One line per call goes to the shell log with
// the kind and the outcome, never a path. With the lifecycle log set the real dialog is never opened (the stub answers).
let choosePathOpen = false;

function recordChoosePath(kind, outcome, reason) {
  record('choose-path', { kind, outcome, ...(reason ? { reason } : {}) });
}

ipcMain.handle('msr-choose-path', async (event, request) => {
  const frame = event.senderFrame;
  const verdict = checkChoosePathCall({
    senderUrl: frame ? frame.url : null,
    isMainFrame: Boolean(frame) && frame === event.sender.mainFrame,
    isOurWindow: Boolean(mainWindow) && event.sender === mainWindow.webContents,
    origin,
    request,
  });
  if (!verdict.ok) {
    recordChoosePath(undefined, 'refused', verdict.reason);
    throw new Error('The system dialog is not available to this page.');
  }
  if (choosePathOpen) {
    recordChoosePath(request.kind, 'refused', 'busy');
    return null;
  }
  choosePathOpen = true;
  try {
    const options = dialogOptions(request);
    let chosen = null;
    if (testLog) {
      const answer = stubbedChoice(options);
      if (answer === undefined) {
        recordChoosePath(request.kind, 'refused', 'no-stub');
        throw new Error('The system dialog is not available to this page.');
      }
      chosen = answer;
    } else {
      const start = lastFolder ? { defaultPath: lastFolder } : {};
      const result = await dialog.showOpenDialog(BrowserWindow.fromWebContents(event.sender), { ...options, ...start });
      chosen = !result.canceled && result.filePaths.length === 1 ? result.filePaths[0] : null;
      if (chosen) lastFolder = request.kind === 'file' ? path.dirname(chosen) : chosen;
    }
    chosen = typeof chosen === 'string' && chosen !== '' ? chosen : null;
    recordChoosePath(request.kind, chosen === null ? 'canceled' : 'chosen');
    return chosen;
  } finally {
    choosePathOpen = false;
  }
});


// ------------------------------------------------------------------- boxes
const OPEN_LOGS = 'Open the logs folder';
// P-7: the issue page opens only when this button is pressed; without the address there is no button.
const OPEN_ISSUES = 'Open the issue page';
const ISSUE_BUTTONS = report.issues ? [OPEN_ISSUES] : [];

function logFiles() {
  const logs = app.getPath('logs');
  return [path.join(logs, `shell-${startedAt}.log`), rLogFile || path.join(logs, `r-${startedAt}.log`)];
}

// One box; resolves with the pressed button's label. "Open the logs folder" and "Open the issue page" open and ask
// again. With the
// lifecycle log set no box is opened (the answer is null). One box at a time (audit minor 5): a box waits until the open
// one is answered. The open one is not taken away for a newer one: on Linux it stayed on screen under the newer one. Not
// shown, and resolving with DROPPED: a second "stopped" box, and the closing question while the "not answering" box,
// which offers closing itself, is open.
const DROPPED = Symbol('dropped');
let openBox = null; // { kind, done }
let ending = false; // no further box once the application is ending

async function askBox(box, buttons, options = {}) {
  record('box', { title: box.title, message: box.message, buttons });
  if (testLog) return null;
  const { kind = 'other', ...rest } = options;
  while (openBox) {
    if (kind === 'stopped' && openBox.kind === 'stopped') return DROPPED;
    if (kind === 'close' && openBox.kind === 'hang') return DROPPED;
    await openBox.done;
  }
  if (ending) return DROPPED;
  if (rest.signal && rest.signal.aborted) return null; // the page answered while this box waited
  let finish;
  openBox = { kind, done: new Promise((resolve) => { finish = resolve; }) };
  try {
    for (;;) {
      const config = { type: 'warning', noLink: true, ...box, buttons, defaultId: 0, ...rest };
      const result = mainWindow ? await dialog.showMessageBox(mainWindow, config) : await dialog.showMessageBox(config);
      const pressed = buttons[result.response];
      if (pressed === OPEN_LOGS) await shell.openPath(app.getPath('logs'));
      else if (pressed === OPEN_ISSUES) await shell.openExternal(report.issues).catch((error) => record('open-issues-failed', { message: error.message }));
      else return pressed;
      if (config.signal && config.signal.aborted) return null;
    }
  } finally {
    openBox = null;
    finish();
  }
}

// Audit minor 4: a termination signal (log-out, shutdown, kill) is not a person at the window, so there is no
// question; R and its workers are stopped as on an ordinary close.
function onTerminate() {
  record('terminate-signal');
  closeConfirmed = true;
  quitting = true;
  ending = true;
  if (!mainWindow) {
    app.quit();
    return;
  }
  saveWindow();
  mainWindow.destroy(); // window-all-closed stops R
}

// G6-01: restart or close. window-all-closed stops R before the application ends; the new start follows.
function endApplication(restart) {
  closeConfirmed = true;
  ending = true;
  if (restart && !relaunching) {
    relaunching = true;
    app.relaunch();
  }
  record('end', { restart });
  if (mainWindow) mainWindow.destroy();
  else app.quit();
}

const RESTART = 'Restart MultiScholaR';
const CLOSE = 'Close MultiScholaR';

async function engineStoppedBox() {
  if (engineStoppedShown) return;
  engineStoppedShown = true;
  const choice = await askBox(texts.engineStopped(logFiles(), report), [RESTART, CLOSE, ...ISSUE_BUTTONS, OPEN_LOGS],
    { cancelId: 1, kind: 'stopped' });
  if (choice !== DROPPED) endApplication(choice === RESTART);
}

async function pageStoppedBox() {
  const choice = await askBox(texts.PAGE_STOPPED, [RESTART, CLOSE, OPEN_LOGS], { cancelId: 1, kind: 'stopped' });
  if (choice !== null && choice !== DROPPED) endApplication(choice === RESTART);
}

// G6-01: the watch for a page that does not answer (hang-watch.js), and what tells it that silence is expected.
let pageDialog = false; // the page's alert or confirm is open
let printing = false; // the page's print window is open
let hangWatch = null;

// Chromium reports the page's own alert and confirm windows, those of its frames included, to a debugger only.
function watchPageDialogs(contents) {
  const set = (open) => {
    pageDialog = open;
    record('page-dialog', { open });
    if (!open && hangWatch) hangWatch.rested();
  };
  try {
    contents.debugger.attach();
    contents.debugger.on('message', (event, method) => {
      if (method === 'Page.javascriptDialogOpening') set(true);
      if (method === 'Page.javascriptDialogClosed') set(false);
    });
    contents.debugger.sendCommand('Page.enable').catch((error) => record('page-dialog-watch-failed', { message: String(error) }));
  } catch (error) { record('page-dialog-watch-failed', { message: String(error) }); }
}

ipcMain.on('msr-printing', (event, open) => {
  if (!mainWindow || event.sender !== mainWindow.webContents) return;
  printing = open === true;
  if (!printing && hangWatch) hangWatch.rested();
});

// Steps that run beside the engine, as R records them in the run folder (sendDesktopStep, R/utils_desktop_shell.R).
function stepsRunning() {
  const record = readJson(path.join(runFolder, 'running-steps.json'));
  return Boolean(record) && record.running > 0;
}

// A step inside the engine leaves it no time to answer.
function engineAnswers() {
  return new Promise((resolve) => {
    http.get(`${origin}/`, { timeout: 3000 }, (response) => {
      response.resume();
      resolve(true);
    }).on('error', () => resolve(false)).on('timeout', function onTimeout() { this.destroy(); });
  });
}

async function silenceExpected() {
  if (pageDialog || printing || choosePathOpen || openBox || closeAsking) return 'window';
  if (stepsRunning()) return 'step';
  return (await engineAnswers()) ? null : 'engine';
}

function watchPage(contents) {
  hangWatch = watchHang({
    ask: () => contents.executeJavaScript('(function(s) { return { unsaved: s.unsaved || [], analysed: !!s.analysed }; })(window.msrDesktop || {})'),
    held: silenceExpected,
    show: async (state, signal) => {
      const choice = await askBox(texts.notAnswering(state), ['Wait', CLOSE, RESTART], { cancelId: 0, signal, kind: 'hang' });
      if (signal.aborted || (choice !== CLOSE && choice !== RESTART)) return false;
      endApplication(choice === RESTART);
      return true;
    },
  });
  const stop = () => hangWatch.stop();
  contents.once('destroyed', stop);
  contents.once('render-process-gone', stop);
}

// ------------------------------------------------------------------- closing (G1-36, owner decision P-2)
// What the page knows: window.msrDesktop is filled by the package (R/utils_desktop_shell.R): `running`, the steps in the
// background; `unsaved`, one sentence per analysis with finished steps that were not exported. A step in
// the application's own R process shows as Shiny's busy class, read twice so that a passing update does not count.
const PAGE_STATE = `new Promise((resolve) => {
  const busy = () => document.documentElement.classList.contains('shiny-busy');
  const read = (stillBusy) => {
    const state = window.msrDesktop || {};
    resolve({ running: stillBusy || Object.keys(state.running || {}).length > 0, unsaved: state.unsaved || [],
      analysed: !!state.analysed });
  };
  if (!busy()) read(false);
  else setTimeout(() => read(busy()), 700);
})`;

// The page's state, or null when it does not answer within 3 s.
function pageState() {
  if (!mainWindow || pageGone) return Promise.resolve(null);
  return Promise.race([
    mainWindow.webContents.executeJavaScript(PAGE_STATE).catch(() => null),
    new Promise((resolve) => setTimeout(() => resolve(null), 3000)),
  ]);
}

async function confirmClose() {
  const { dropped, state } = await texts.stateWhenFree(() => openBox, pageState);
  if (dropped) return;
  const question = texts.closeQuestion(state);
  if (question !== null) {
    const { buttons, ...box } = question;
    record('close-question', { message: box.message });
    const choice = await askBox(box, buttons, { type: 'question', cancelId: 0, kind: 'close' });
    if (choice !== null && choice !== buttons[1]) return;
  }
  closeConfirmed = true;
  if (!mainWindow) return;
  if (state !== null) {
    mainWindow.close();
  } else {
    saveWindow();
    mainWindow.destroy(); // a page that does not answer cannot take part in an ordinary close
  }
}

// The close button, Alt+F4, File > Exit or Quit and Ctrl+Q all pass here (a quit closes the windows).
function onClose(event) {
  if (closeConfirmed || rExited || pageGone || !origin || !mainWindow.webContents.getURL().startsWith(origin)) return;
  event.preventDefault();
  quitting = false;
  if (closeAsking) return;
  closeAsking = true;
  confirmClose().finally(() => { closeAsking = false; });
}

// ------------------------------------------------------------------- KIT G6-06: the window's size is kept
const windowFile = () => path.join(app.getPath('userData'), 'window.json');

function windowOptions() {
  const area = screen.getPrimaryDisplay().workAreaSize;
  const saved = readJson(windowFile()) || {};
  const minWidth = Math.min(1024, area.width);
  const minHeight = Math.min(640, area.height);
  const size = (value, least, most, otherwise) => (Number.isInteger(value) ? Math.max(least, Math.min(value, most)) : otherwise);
  return {
    width: size(saved.width, minWidth, area.width, 1400),
    height: size(saved.height, minHeight, area.height, 900),
    minWidth,
    minHeight,
    maximized: saved.maximized === true,
    lastFolder: typeof saved.lastFolder === 'string' ? saved.lastFolder : undefined,
  };
}

let lastFolder; // G6-09: where the system's file window starts

function saveWindow() {
  if (!mainWindow) return;
  const { width, height } = mainWindow.getNormalBounds();
  try {
    fs.writeFileSync(windowFile(), JSON.stringify({ width, height, maximized: mainWindow.isMaximized(), lastFolder }));
  } catch (error) { /* the size is not kept */ }
}

// ------------------------------------------------------------------- G6-09: the menu on a right click
function contextMenu(contents, params) {
  const items = [];
  if (params.isEditable) items.push({ role: 'cut' }, { role: 'copy' }, { role: 'paste' }, { role: 'selectAll' });
  else if (params.selectionText) items.push({ role: 'copy' });
  if (params.mediaType === 'image') {
    items.push({ label: 'Copy image', click: () => contents.copyImageAt(params.x, params.y) },
      { label: 'Save image', click: () => contents.downloadURL(params.srcURL) });
  }
  if (items.length > 0) Menu.buildFromTemplate(items).popup({ window: mainWindow });
}

// ------------------------------------------------------------------- G6-08: downloads
function watchDownload(item) {
  item.setSaveDialogOptions({ title: `Save ${item.getFilename()}`, defaultPath: path.join(app.getPath('downloads'), item.getFilename()) });
  item.once('done', async (event, state) => {
    record('download-done', { state });
    if (state === 'completed') {
      const saved = item.getSavePath();
      const box = { title: 'File saved', message: `Saved: ${path.basename(saved)}` };
      const choice = await askBox(box, ['OK', 'Show in folder'], { type: 'info', cancelId: 0 });
      if (choice === 'Show in folder') shell.showItemInFolder(saved);
    } else if (state === 'interrupted') {
      await askBox({ title: 'File not saved', message: 'The file could not be saved. Check that the folder exists and the disk is not full.' }, ['OK']);
    }
  });
}

// G6-08: File > "Open results folder" and the page's button. The path comes from the file R wrote into this start's
// run folder (results-folder.js), never from the page.
async function openResultsFolder() {
  const found = readProjectFolder(runFolder);
  let problem = found.folder ? null : texts.noResultsFolder(found);
  if (found.folder) {
    const failed = await shell.openPath(found.folder);
    if (failed) problem = texts.resultsFolderNotOpened(found.folder, failed);
  }
  record('open-results-folder', { opened: !problem });
  if (problem) await askBox(problem, ['OK'], { type: 'info' });
}

ipcMain.handle('msr-open-results', async (event) => {
  const frame = event.senderFrame;
  const verdict = checkPageSender({
    senderUrl: frame ? frame.url : null,
    isMainFrame: Boolean(frame) && frame === event.sender.mainFrame,
    isOurWindow: Boolean(mainWindow) && event.sender === mainWindow.webContents,
    origin,
  });
  if (!verdict.ok) {
    record('open-results-refused', { reason: verdict.reason });
    throw new Error('The results folder cannot be opened from this page.');
  }
  await openResultsFolder();
});

// ------------------------------------------------------------------- window
function title() {
  const release = `MultiScholaR ${stamp.release}`;
  const base = testFeatures ? `${release} (test features on)` : release;
  if (launcher.launcher !== 'in-process') return base;
  return texts.lowMemory(launcher.reason) ? `${base} (low memory)` : `${base} (steps run inside the application)`;
}

let lowMemoryShown = false;

// The in-process notice: once per start, in the page, dismissible, never blocking.
function applyLauncher() {
  if (!mainWindow) return;
  mainWindow.setTitle(title());
  if (launcher.launcher !== 'in-process' || !origin || !mainWindow.webContents.getURL().startsWith(origin)) return;
  const memory = texts.lowMemory(launcher.reason);
  if (memory) {
    if (lowMemoryShown) return;
    lowMemoryShown = true;
    record('notice-shown');
    askBox(memory, ['OK', OPEN_LOGS], { cancelId: 0 });
    return;
  }
  const script = `(() => {
    if (document.getElementById('msr-launcher-notice')) return true;
    const bar = document.createElement('div');
    bar.id = 'msr-launcher-notice';
    bar.setAttribute('role', 'status');
    bar.style.cssText = 'position:fixed;bottom:12px;right:12px;max-width:420px;z-index:100000;background:#fff8e1;color:#4e3b00;border:1px solid #e0c060;border-radius:6px;padding:10px 32px 10px 12px;font:13px/1.4 sans-serif;box-shadow:0 2px 8px rgba(0,0,0,.2)';
    bar.textContent = ${JSON.stringify(texts.IN_PROCESS_NOTICE)};
    const close = document.createElement('button');
    close.textContent = '\\u00d7';
    close.setAttribute('aria-label', 'Dismiss');
    close.style.cssText = 'position:absolute;top:4px;right:6px;border:0;background:none;font-size:18px;cursor:pointer;color:inherit';
    close.onclick = () => bar.remove();
    bar.appendChild(close);
    document.body.appendChild(bar);
    return true;
  })()`;
  mainWindow.webContents.executeJavaScript(script).then(() => record('notice-shown')).catch(() => {});
}

// The release, commit, lockfile, snapshot and build lines of About (KIT-176, D5): the commit lines are chosen by
// package_on_release_line first; a stamp without it (an unpackaged start) keeps the build commit's line.
function stampLines() {
  let commitLines;
  if (stamp.package_on_release_line === false) {
    commitLines = [`Analysis code: commit ${stamp.commit} (test build, not on the release line)`];
  } else if (stamp.package_on_release_line === true && stamp.package_commit === stamp.commit) {
    commitLines = [`Commit: ${stamp.package_commit}`];
  } else if (stamp.package_on_release_line === true) {
    commitLines = [`Analysis code: commit ${stamp.package_commit}`, `Test build from: commit ${stamp.commit}`];
  } else {
    commitLines = [`Commit: ${stamp.commit || 'unknown'}`];
  }
  return [
    `MultiScholaR ${stamp.release}`,
    ...commitLines,
    `Lockfile sha256: ${stamp.lockfile_sha256 || 'unknown'}`,
    `Package snapshot: ${stamp.snapshot || 'unknown'}`,
    `Built: ${stamp.build_date || 'unknown'} on ${stamp.runner_image || 'unknown'}`,
  ];
}

// systemd always enforces the limit; the plain launcher does where R found a Windows Job Object (launcher.ceiling).
function launcherEnforcesMemory() {
  return launcher.launcher === 'systemd' || (launcher.launcher === 'process' && launcher.ceiling === 'windows_job');
}

// G6-10: a box whose text can be copied; About also opens the log folder.
async function showText(box, extra = []) {
  const choice = await askBox(box, ['OK', 'Copy', ...extra], { type: 'info', cancelId: 0 });
  if (choice === 'Copy') clipboard.writeText(`${box.message}\n\n${box.detail}`);
}

function reportProblem() {
  return showText(texts.reportBox(report, logFiles()), [...ISSUE_BUTTONS, OPEN_LOGS]);
}

function showAbout() {
  return showText(texts.aboutBox({
    release: stamp.release, built: stamp.build_date, project: readProjectFolder(runFolder), newProjects: about.newProjects,
    logs: app.getPath('logs'), launcher: launcher.launcher, memoryEnforced: launcherEnforcesMemory(), citation: about.citation,
    technical: [...stampLines(), `How steps run: ${launcher.launcher}`, `Why: ${launcher.reason}`,
      `Licences: ${path.join(resources, 'THIRD-PARTY-NOTICES.txt')}`],
  }), [OPEN_LOGS]);
}

function buildMenu() {
  const template = [
    { label: 'File', submenu: [{ label: 'Open results folder', click: openResultsFolder }, { type: 'separator' }, { role: 'quit' }] },
    { label: 'Edit', submenu: [{ role: 'undo' }, { role: 'redo' }, { type: 'separator' }, { role: 'cut' }, { role: 'copy' }, { role: 'paste' }, { role: 'selectAll' }] },
    { label: 'View', submenu: [{ role: 'resetZoom' }, { role: 'zoomIn' }, { role: 'zoomOut' }, { type: 'separator' }, { role: 'togglefullscreen' }] },
    {
      label: 'Help',
      submenu: [
        { label: 'About MultiScholaR', click: showAbout },
        { label: 'How to cite', click: () => showText(texts.citeBox(about.citation)) },
        { label: 'Report a problem', click: reportProblem },
        { label: 'Open the logs folder', click: () => shell.openPath(app.getPath('logs')) },
        { label: 'Third-party notices', click: () => shell.openPath(path.join(resources, 'THIRD-PARTY-NOTICES.txt')) },
      ],
    },
  ];
  Menu.setApplicationMenu(Menu.buildFromTemplate(template));
}

// Resolves with what the page shows once a live Shiny session has rendered the first tab: the
// session connected, the home tab's tiles present, and output rendered by the server.
const FIRST_TAB = `new Promise((resolve) => {
  const started = Date.now();
  const tick = () => {
    const connected = Boolean(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected());
    const home = Boolean(document.getElementById('proteomics_box'));
    const output = document.getElementById('log_terminal_ui');
    const rendered = Boolean(output && output.children.length > 0);
    if ((connected && home && rendered) || Date.now() - started > 120000) {
      resolve({ connected, home, rendered, title: document.title });
    } else setTimeout(tick, 250);
  };
  tick();
})`;

function createWindow() {
  const { maximized, lastFolder: folder, ...bounds } = windowOptions();
  lastFolder = folder;
  mainWindow = new BrowserWindow({
    ...bounds,
    backgroundColor: nativeTheme.shouldUseDarkColors ? DARK : LIGHT,
    title: title(),
    show: true,
    webPreferences: { contextIsolation: true, nodeIntegration: false, sandbox: true, preload: path.join(__dirname, 'preload.js') },
  });
  if (maximized) mainWindow.maximize();
  mainWindow.on('page-title-updated', (event) => event.preventDefault());
  mainWindow.on('close', onClose);
  mainWindow.on('close', (event) => { if (!event.defaultPrevented) saveWindow(); });
  const contents = mainWindow.webContents;
  contents.on('context-menu', (event, params) => contextMenu(contents, params));
  watchPageDialogs(contents);
  contents.session.on('will-download', (event, item) => watchDownload(item));
  let watched = false;
  const external = (url) => {
    if (/^https:\/\//i.test(url)) shell.openExternal(url);
  };
  contents.on('will-navigate', (event, url) => {
    if (origin && url.startsWith(`${origin}/`)) return;
    event.preventDefault();
    external(url);
  });
  contents.setWindowOpenHandler(({ url }) => {
    if (origin && url.startsWith(`${origin}/`)) contents.downloadURL(url); // Shiny's download links
    else external(url);
    return { action: 'deny' };
  });
  contents.on('did-fail-load', (event, code, description, url) => record('did-fail-load', { code, description, url }));
  // KIT-376: a renderer that dies, and a window that stops answering and answers again.
  contents.on('render-process-gone', (event, details) => {
    record('render-process-gone', { startedAt, reason: details.reason, exitCode: details.exitCode });
    if (details.reason === 'clean-exit' || quitting) return;
    pageGone = true;
    pageStoppedBox();
  });
  let lastResponseChange = Date.now();
  const responseChanged = (name) => {
    const now = Date.now();
    record(name, { startedAt, msSincePrevious: now - lastResponseChange });
    lastResponseChange = now;
  };
  mainWindow.on('unresponsive', () => responseChanged('window-unresponsive'));
  mainWindow.on('responsive', () => responseChanged('window-responsive'));
  contents.on('did-finish-load', async () => {
    const url = contents.getURL();
    record('did-finish-load', { url });
    if (testProbeFile && url.startsWith('data:')) runDialogProbe(contents, 'waiting');
    if (!origin || !url.startsWith(origin)) return;
    applyLauncher();
    if (!watched) {
      watched = true;
      watchPage(contents);
    }
    const firstTab = await contents.executeJavaScript(FIRST_TAB).catch((error) => ({ error: String(error) }));
    record('first-tab', firstTab);
    if (testProbeFile) runDialogProbe(contents, 'app');
    if (testCloseFile) {
      const watcher = setInterval(() => {
        if (fs.existsSync(testCloseFile)) {
          clearInterval(watcher);
          if (mainWindow) mainWindow.close();
        }
      }, 300);
    }
    if (testFaultFile) {
      const faultWatcher = setInterval(() => {
        if (!fs.existsSync(testFaultFile)) return;
        clearInterval(faultWatcher);
        runTestFault(String(fs.readFileSync(testFaultFile, 'utf8')).trim(), contents);
      }, 300);
    }
  });
  mainWindow.on('closed', () => { mainWindow = null; });
  showWaitingPage();
}

// G6-04: what is shown until the application answers, in the theme last chosen, else the computer's (D5).
const DARK = '#1a1a2e';
const LIGHT = '#ecf0f5';

async function showWaitingPage() {
  const window = mainWindow;
  const chosen = await session.defaultSession.cookies.get({ name: 'msrDarkMode' }).catch(() => []);
  const light = !texts.darkTheme(chosen.length > 0 ? chosen[chosen.length - 1].value : null, nativeTheme.shouldUseDarkColors);
  window.setBackgroundColor(light ? LIGHT : DARK);
  // Scaled down: the icon at full size makes the page's address too long for Chromium to load.
  const icon = nativeImage.createFromPath(path.join(resources, 'icon.png')); // empty in an unpackaged start
  const logo = icon.isEmpty() ? '' : `<img alt="" width="96" height="96" src="${icon.resize({ width: 192, height: 192, quality: 'best' }).toDataURL()}">`;
  const waiting = `<!doctype html><meta charset="utf-8"><title>MultiScholaR</title><style>
body{font:15px sans-serif;display:flex;flex-direction:column;align-items:center;justify-content:center;height:90vh;margin:0;
padding:0 24px;text-align:center;background:${light ? LIGHT : DARK};color:${light ? '#333' : '#e4e4e4'}}
.spin{width:32px;height:32px;margin:20px;border:4px solid #8886;border-top-color:#3c8dbc;border-radius:50%;animation:turn 1s linear infinite}
@keyframes turn{to{transform:rotate(360deg)}}
.late{visibility:hidden;animation:show 0s 60s forwards}@keyframes show{to{visibility:visible}}
</style><body>${logo}<div class="spin" aria-hidden="true"></div>
<div role="status">Starting MultiScholaR ${stamp.release}. This usually takes less than 10 seconds; the first start after installing can take longer.</div>
<p class="late" role="status">This is taking longer than usual. If nothing changes in the next few minutes, close this window and start MultiScholaR again.</p></body>`;
  if (window.isDestroyed() || answered) return;
  mainWindow.loadURL(`data:text/html;charset=utf-8,${encodeURIComponent(waiting)}`);
}

// ------------------------------------------------------------------ lifecycle
if (!app.requestSingleInstanceLock()) {
  // A second start joins the first: the first window comes to the front; no second R.
  if (testLog) fs.appendFileSync(testLog, `${JSON.stringify({ time: new Date().toISOString(), event: 'second-start-joined', pid: process.pid })}\n`);
  app.quit();
} else {
  app.on('second-instance', () => {
    record('second-instance');
    // G6-12: a start while this one is closing starts again once it has ended.
    if (quitting && !relaunching) {
      relaunching = true;
      app.relaunch();
    } else if (mainWindow) {
      if (mainWindow.isMinimized()) mainWindow.restore();
      mainWindow.focus();
    }
  });

  app.on('child-process-gone', (event, details) => record('child-process-gone', {
    startedAt, type: details.type, reason: details.reason, exitCode: details.exitCode, serviceName: details.serviceName, name: details.name,
  }));

  app.on('window-all-closed', async () => {
    quitting = true;
    record('window-closed');
    await stopR();
    removeTempFolder();
    record('quit', { rExited });
    app.quit();
  });

  app.on('before-quit', () => { quitting = true; });
  // A quit by app.quit() (the menu, a stopped engine) does not emit window-all-closed; will-quit comes on every quit.
  app.on('will-quit', removeTempFolder);

  app.whenReady().then(async () => {
    fs.mkdirSync(app.getPath('logs'), { recursive: true });
    shellLogFile = path.join(app.getPath('logs'), `shell-${startedAt}.log`);
    shellLog = fs.createWriteStream(shellLogFile, { flags: 'a' });
    startedMs = Date.now();
    record('start', {
      release: stamp.release, resources, runtime, packaged: app.isPackaged, platform: process.platform,
      electron: process.versions.electron, pid: process.pid, noSandbox: app.commandLine.hasSwitch('no-sandbox'),
      logs: app.getPath('logs'), startedAt,
      runAsNodeVariable: RUN_AS_NODE_VARIABLE === undefined ? null : RUN_AS_NODE_VARIABLE, about: stampLines(),
    });
    pruneLogs();
    buildMenu();
    powerMonitor.on('resume', () => { record('resume'); if (hangWatch) hangWatch.rested(); });
    // Registered once Electron is ready: it replaces Chromium's handler, which would ask the closing question.
    if (!isWindows) process.on('SIGTERM', onTerminate);
    try {
      const probe = probeLauncher();
      record('probe', probe);
      runFolder = newRunFolder();
      const port = await freePort();
      origin = `http://127.0.0.1:${port}`;
      createWindow();
      startR(port, runFolder, probe);
      const waited = await waitForApplication(port);
      if (rOutput) rOutput.drain(); // what R said before it answered
      record('application-answered', { port, ms: waited });
      answered = true;
      if (mainWindow) mainWindow.loadURL(`${origin}/`);
    } catch (error) {
      record('error', { message: String(error) });
      quitting = true;
      await stopR();
      let kind = 'other';
      if (error.message === 'R exited before the application answered') kind = 'stopped';
      else if (error.message === 'the application did not answer in time') kind = 'timeout';
      await askBox(texts.startFailure(kind, error.message, logFiles(), report), ['Close', ...ISSUE_BUTTONS, OPEN_LOGS], { type: 'error', cancelId: 0 });
      removeTempFolder();
      app.exit(1);
    }
  });
}
