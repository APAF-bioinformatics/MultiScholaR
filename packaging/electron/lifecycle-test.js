'use strict';
// KIT-134 P3: the lifecycle test of the packaged application (revision 2.0, 2.0.6). From the
// KIT-130 spike's smoke.js. Run with the runner's Node (test harness only; the application itself
// uses nothing from the runner).
//
// Usage: node lifecycle-test.js <label> <application executable> <application folder>
//            --expect-launcher <in-process|process|systemd> [--expect-reason <text>] [--network-closed]
//            [--expect-test-features <on|off>] [--expect-package-commit <sha>] [--expect-run-as-node-variable <value>]
//            [--fault-cases]   (KIT-376, pass 1 only: forced faults and what the shell logs for each)
//            [--dialog-cases]  (KIT-382, pass 1 only: the page-to-shell channel for the system's file and folder dialog)
//
// <application folder> is the installed or unpacked application; every process whose executable
// lies under it counts as "from the bundle", and those under its resources/runtime as R.
// The test: (1) start; the window loads the application and a live Shiny session renders the first
// tab; the launcher line says what was expected (and, with --expect-reason, its reason contains
// that text); the port answers 200. (2) A second start joins
// the first: it exits, the first window gets the event, and no second R starts. (3) The window is
// closed: the application exits 0, then no process from the bundle is left and the port refuses.
// (4) Started again and the shell killed hard: R is gone within 10 s. With --network-closed it
// first checks that this process cannot reach the network either (the caller closed it).
// KIT-176: with --expect-package-commit <sha>, the VERSION.json the application reads (beside the runtime folder)
// names that package commit, its package_on_release_line is a JSON boolean, and the About lines the application
// recorded at its start are the ones that VERSION.json gives. With --expect-run-as-node-variable <value>, the
// application's start shows that ELECTRON_RUN_AS_NODE reached it with that value.

const { spawn, execFileSync } = require('child_process');
const fs = require('fs');
const http = require('http');
const net = require('net');
const os = require('os');
const path = require('path');

const argv = process.argv.slice(2);
const flag = (name) => argv.includes(name);
const option = (name) => (argv.includes(name) ? argv[argv.indexOf(name) + 1] : undefined);
const [label, executable, folder] = argv;
const expectLauncher = option('--expect-launcher');
const expectReason = option('--expect-reason');
// KIT-156: --expect-test-features on|off: whether the test setting (MULTISCHOLAR_TEST_FEATURES=1) is expected, as R
// reports it (on: the RUV design panel and, KIT-443 PRE-1, the reference mapping). KIT-240: the served page's Integration tile is live either way (the
// package's default).
const expectTestFeatures = option('--expect-test-features');
const expectPackageCommit = option('--expect-package-commit');
const expectRunAsNode = option('--expect-run-as-node-variable');
if (!label || !executable || !folder || !expectLauncher) {
  console.error('usage: node lifecycle-test.js <label> <executable> <application folder> --expect-launcher <launcher> [--expect-reason <text>] [--network-closed]');
  process.exit(2);
}
if (flag('--expect-package-commit') && !/^[0-9a-f]{40}$/.test(expectPackageCommit || '')) {
  console.error(`--expect-package-commit needs a 40-character hexadecimal commit, not "${expectPackageCommit}"`);
  process.exit(2);
}
const isWindows = process.platform === 'win32';
const appFolder = canonical(fs.realpathSync(folder));
// The unpacked or Windows-installed application holds resources/ directly; the Linux install keeps
// the application under app/ beside its launcher script.
const runtimeFolder = [`${appFolder}/resources/runtime`, `${appFolder}/app/resources/runtime`]
  .find((candidate) => fs.existsSync(candidate)) || `${appFolder}/resources/runtime`;
const sleep = (ms) => new Promise((resolve) => setTimeout(resolve, ms));
const failures = [];
const check = (name, passed, detail = '') => {
  console.log(`${passed ? 'ok  ' : 'FAIL'} ${name}${detail ? `: ${detail}` : ''}`);
  if (!passed) failures.push(name);
};

function canonical(p) {
  const slashed = p.replace(/\\/g, '/').replace(/\/+$/, '');
  return isWindows ? slashed.toLowerCase() : slashed;
}

// Every running process with its executable path.
function processes() {
  if (isWindows) {
    const out = execFileSync('powershell.exe', ['-NoProfile', '-Command',
      'Get-CimInstance Win32_Process | Select-Object ProcessId, ExecutablePath | ConvertTo-Json -Compress'],
    { encoding: 'utf8', maxBuffer: 64 * 1024 * 1024 });
    return JSON.parse(out).filter((p) => p.ExecutablePath).map((p) => ({ pid: p.ProcessId, exe: canonical(p.ExecutablePath) }));
  }
  const list = [];
  for (const entry of fs.readdirSync('/proc')) {
    if (!/^\d+$/.test(entry)) continue;
    try { list.push({ pid: Number(entry), exe: canonical(fs.readlinkSync(`/proc/${entry}/exe`)) }); } catch (error) { /* gone or not ours */ }
  }
  return list;
}
const fromBundle = () => processes().filter((p) => p.exe.startsWith(`${appFolder}/`));
const rProcesses = () => processes().filter((p) => p.exe.startsWith(`${runtimeFolder}/`));

function fetchPage(url) {
  return new Promise((resolve) => {
    http.get(url, { timeout: 5000 }, (response) => {
      let body = '';
      response.on('data', (chunk) => { body += chunk; });
      response.on('end', () => resolve({ status: response.statusCode, body }));
    }).on('error', (error) => resolve({ status: null, error: String(error) }))
      .on('timeout', function onTimeout() { this.destroy(); });
  });
}

function reachable(host, port) {
  return new Promise((resolve) => {
    const socket = net.connect({ host, port, timeout: 5000 });
    socket.once('connect', () => { socket.destroy(); resolve(true); });
    socket.once('error', () => resolve(false));
    socket.once('timeout', () => { socket.destroy(); resolve(false); });
  });
}

function launch(env, args = []) {
  const child = spawn(executable, args, { env: { ...process.env, ...env }, stdio: 'ignore' });
  const state = { child, exit: undefined };
  child.once('exit', (code, signal) => { state.exit = code === null ? `signal ${signal}` : code; });
  child.once('error', (error) => { state.exit = `spawn error: ${error}`; });
  return state;
}

// KIT-176 (D5): the About lines for a VERSION.json, the form chosen by package_on_release_line first.
function aboutLines(stamp) {
  let commitLines;
  if (stamp.package_on_release_line === false) {
    commitLines = [`Analysis code: commit ${stamp.commit} (test build, not on the release line)`];
  } else if (stamp.package_commit === stamp.commit) {
    commitLines = [`Commit: ${stamp.package_commit}`];
  } else {
    commitLines = [`Analysis code: commit ${stamp.package_commit}`, `Test build from: commit ${stamp.commit}`];
  }
  return [`MultiScholaR ${stamp.release}`, ...commitLines, `Lockfile sha256: ${stamp.lockfile_sha256 || 'unknown'}`,
    `Package snapshot: ${stamp.snapshot || 'unknown'}`, `Built: ${stamp.build_date || 'unknown'} on ${stamp.runner_image || 'unknown'}`];
}

function reader(logFile) {
  const events = () => (fs.existsSync(logFile)
    ? fs.readFileSync(logFile, 'utf8').split('\n').filter(Boolean).map((line) => JSON.parse(line)) : []);
  return { events, find: (name) => events().find((event) => event.event === name) };
}

async function waitFor(predicate, ms, step = 500) {
  const started = Date.now();
  while (Date.now() - started < ms) {
    const value = predicate();
    if (value) return value;
    await sleep(step);
  }
  return predicate();
}

function killHard(pid) {
  if (isWindows) execFileSync('taskkill.exe', ['/PID', String(pid), '/F'], { stdio: 'ignore' });
  else process.kill(pid, 'SIGKILL');
}

// ------------------------------------------------------------------ KIT-376: the fault cases
// Run on lifecycle pass 1 only (--fault-cases). Each case starts the installed application with MSR_LIFECYCLE_LOG
// and a fault file (MSR_LIFECYCLE_FAULT), makes one fault, and reads the shell's own shell-<startedAt>.log from the
// logs folder the application reports, which is the file testers send.
const faultCases = flag('--fault-cases');
const SENTINEL = 'KIT376SENTINEL';
const NEW_EVENTS = ['render-process-gone', 'child-process-gone', 'uncaught-exception', 'unhandled-rejection',
  'r-exited-unexpectedly', 'window-unresponsive', 'window-responsive'];
// Fragments of the fault paths (main.js, FAULT_PATHS) that must be cut from the logged message and stack.
const CUT_FRAGMENTS = isWindows ? ['KIT376 projects', 'kit376-server'] : ['kit376 user'];
const KEPT_TEXT = isWindows ? ['.../private data/input.csv', '.../project/input.csv'] : ['.../private data/input.csv'];
const PATH_PATTERN = /(?<![\w.:/\\])((?:[A-Za-z]:[\\/]|\\\\|\/)[^\s'"`()<>|*?:]*)/g;

function lenientEvents(file) {
  if (!file || !fs.existsSync(file)) return [];
  return fs.readFileSync(file, 'utf8').split('\n').filter(Boolean).map((line) => {
    try { return JSON.parse(line); } catch (error) { return { event: 'unparsed', line: line.slice(0, 80) }; }
  });
}
const findEvent = (events, name) => events.find((event) => event.event === name);
// G6-01: the watch's box, which the lifecycle log records instead of showing it.
const notAnsweringBox = (run) => run.shell().find((event) => event.event === 'box' && event.title === 'MultiScholaR is not answering');

async function startFaultApp(workDir, name, word, extraEnv = {}) {
  for (const p of fromBundle()) { try { killHard(p.pid); } catch (error) { /* gone */ } }
  await waitFor(() => fromBundle().length === 0, 15000, 250);
  check(`${name}: no process from the bundle before the start`, fromBundle().length === 0, `${fromBundle().length} found`);
  const slug = name.replace(/[^a-z0-9]+/gi, '-');
  const files = { log: path.join(workDir, `${slug}.jsonl`), close: path.join(workDir, `${slug}-close`), fault: path.join(workDir, `${slug}-fault`) };
  // The planted variable is a guard: the shell never logs its environment.
  const env = { MSR_LIFECYCLE_LOG: files.log, MSR_LIFECYCLE_CLOSE: files.close, STRING_API_KEY: SENTINEL };
  if (word) env.MSR_LIFECYCLE_FAULT = files.fault;
  Object.assign(env, extraEnv);
  const app = launch(env);
  const log = reader(files.log);
  await waitFor(() => log.find('first-tab') || log.find('error') || app.exit !== undefined, 360000);
  const start = log.find('start') || {};
  const shellFile = start.logs ? path.join(start.logs, `shell-${start.startedAt}.log`) : '';
  check(`${name}: the first tab rendered`, Boolean(log.find('first-tab')), JSON.stringify(log.find('first-tab') || log.find('error') || { exit: app.exit }));
  check(`${name}: the shell's own log file exists`, Boolean(shellFile) && fs.existsSync(shellFile), shellFile);
  if (word) fs.writeFileSync(files.fault, word);
  return { app, log, files, start, shellFile, shell: () => lenientEvents(shellFile) };
}

// A bounded wait for the exit, then the hard kill of every process from the bundle (as the other steps do).
async function endFaultApp(run, name, checkLeft) {
  fs.writeFileSync(run.files.close, 'close');
  await waitFor(() => run.app.exit !== undefined, 20000, 250);
  if (checkLeft) {
    const left = await waitFor(() => fromBundle().length === 0, 10000, 250) ? [] : fromBundle();
    check(`${name}: no process from the bundle is left after the normal close`, left.length === 0, left.map((p) => `${p.pid} ${p.exe}`).join('; ') || 'none');
  }
  for (const p of fromBundle()) { try { killHard(p.pid); } catch (error) { /* gone */ } }
  await waitFor(() => fromBundle().length === 0, 15000, 250);
}

function pathsOutside(value, allowed) {
  const outside = [];
  for (const match of String(value).matchAll(PATH_PATTERN)) {
    const p = canonical(match[1]);
    if (!allowed.some((folder) => p === folder || p.startsWith(`${folder}/`))) outside.push(match[1].slice(0, 60));
  }
  return outside;
}

async function runFaultCases(workDir, logsDir) {
  const seen = []; // every new line, with the run's allowed folders
  const logFiles = [];
  const shellFiles = [];
  const collect = (run) => {
    logFiles.push(run.files.log);
    shellFiles.push(run.shellFile);
    const rStarted = run.log.find('r-started') || {};
    const allowed = [appFolder, run.start.logs, rStarted.runFolder].filter(Boolean).map(canonical);
    for (const event of run.shell()) if (NEW_EVENTS.includes(event.event)) seen.push({ event, allowed });
  };

  // Case 1: a forced renderer crash.
  let run = await startFaultApp(workDir, 'case 1 renderer crash', 'renderer');
  const crash = await waitFor(() => findEvent(run.shell(), 'render-process-gone'), 30000);
  check('case 1: the fault ran', Boolean(findEvent(run.shell(), 'test-fault')));
  check('case 1: render-process-gone with a reason', Boolean(crash && crash.reason), JSON.stringify(crash || 'no line'));
  collect(run);
  await endFaultApp(run, 'case 1', false);

  // Cases 2 and 8: R itself killed (bin/x64/Rscript.exe on Windows; the launcher exec's R on Linux).
  run = await startFaultApp(workDir, 'case 2 killed R', null);
  let pid;
  if (isWindows) {
    // The shell starts bin/Rscript.exe (the pid of the r-started line); the R below it is bin/x64/Rscript.exe in this
    // bundle (run 49197065934: no Rterm.exe runs under the shell's R; the callr workers use bin/x64/Rterm.exe), found
    // as the bundle's R process that is not the one the shell started.
    const started = (run.log.find('r-started') || {}).pid;
    const real = rProcesses().filter((p) => p.pid !== started);
    const rterm = real.find((p) => p.exe.endsWith('/rterm.exe')) || real[0];
    pid = rterm && rterm.pid;
    console.log(`case 2: shell-started pid ${started}; killing ${rterm ? `${rterm.pid} ${rterm.exe}` : 'none'}`);
  } else {
    pid = (run.log.find('r-started') || {}).pid;
  }
  check('case 2: found the R process to kill', Boolean(pid), `pid ${pid}`);
  if (pid) { try { killHard(pid); } catch (error) { /* gone */ } }
  const unexpected = await waitFor(() => findEvent(run.shell(), 'r-exited-unexpectedly'), 30000);
  const exited = findEvent(run.shell(), 'r-exited');
  check('case 2: the log holds r-exited', Boolean(exited), JSON.stringify(exited || 'no line'));
  check('case 2: the log holds r-exited-unexpectedly with the window open', Boolean(unexpected && unexpected.windowOpen === true), JSON.stringify(unexpected || 'no line'));
  if (isWindows) check('case 2: a non-null exit code', Boolean(unexpected) && unexpected.code !== null && unexpected.code !== undefined, JSON.stringify(unexpected || 'no line'));
  else check('case 2: code null with SIGKILL', Boolean(unexpected) && unexpected.code === null && unexpected.signal === 'SIGKILL', JSON.stringify(unexpected || 'no line'));
  check('case 8: its startedAt names an existing r-<startedAt>.log',
    Boolean(unexpected && unexpected.startedAt) && fs.existsSync(path.join(logsDir, `r-${unexpected.startedAt}.log`)), JSON.stringify(unexpected ? unexpected.startedAt : null));
  collect(run);
  await endFaultApp(run, 'case 2', false);

  // Case 3 and the new rules of case 5 (5b): an uncaught exception that carries paths only.
  run = await startFaultApp(workDir, 'case 3 uncaught exception', 'throw');
  const thrown = await waitFor(() => findEvent(run.shell(), 'uncaught-exception'), 30000);
  check('case 3: the fault ran', Boolean(findEvent(run.shell(), 'test-fault')));
  check('case 3: uncaught-exception with a message and a stack', Boolean(thrown && thrown.message && thrown.stack && thrown.message !== 'withheld'),
    JSON.stringify(thrown ? { name: thrown.name, startedAt: thrown.startedAt } : 'no line'));
  const thrownText = thrown ? `${thrown.message}\n${thrown.stack}` : '';
  check('case 5b: each path is cut to its last two segments, no full path left',
    Boolean(thrown) && KEPT_TEXT.every((text) => String(thrown.message).includes(text)) && CUT_FRAGMENTS.every((text) => !thrownText.includes(text)),
    JSON.stringify(thrown ? thrown.message : 'no line'));
  collect(run);
  await endFaultApp(run, 'case 3 (throw)', true);

  // Case 3 and 5a: an unhandled rejection whose message carries the sentinel.
  run = await startFaultApp(workDir, 'case 3 unhandled rejection', 'reject');
  const rejected = await waitFor(() => findEvent(run.shell(), 'unhandled-rejection'), 30000);
  check('case 3: the fault ran (reject)', Boolean(findEvent(run.shell(), 'test-fault')));
  check('case 5a: unhandled-rejection has message and stack both "withheld"', Boolean(rejected) && rejected.message === 'withheld' && rejected.stack === 'withheld',
    JSON.stringify(rejected ? { message: rejected.message, stack: String(rejected.stack).slice(0, 20) } : 'no line'));
  collect(run);
  await endFaultApp(run, 'case 3 (reject)', true);

  // Case 4: an unresponsive window. Never counted as a pass (see the ticket).
  if (isWindows) {
    run = await startFaultApp(workDir, 'case 4 unresponsive window', 'hang');
    const hung = await waitFor(() => findEvent(run.shell(), 'window-unresponsive'), 90000, 1000);
    console.log(hung ? `case 4: OBSERVED (not counted as a pass): ${JSON.stringify(hung)}`
      : `case 4: NOT VERIFIED: no window-unresponsive line within 90 s of a 45 s page loop with one input event (test-fault line ${findEvent(run.shell(), 'test-fault') ? 'present' : 'absent'})`);
    check('case 4: the watch reports a page that does not answer',
      Boolean(await waitFor(() => notAnsweringBox(run), 90000, 1000)));
    collect(run);
    await endFaultApp(run, 'case 4', false);
  } else {
    run = await startFaultApp(workDir, 'case 4 unresponsive window', 'hang');
    check('case 4: the watch reports a page that does not answer',
      Boolean(await waitFor(() => notAnsweringBox(run), 90000, 1000)));
    collect(run);
    await endFaultApp(run, 'case 4', false);
  }

  // Case 6: a page that waits for the user's answer is not a hung page. The question stays open for 60 s.
  run = await startFaultApp(workDir, 'case 6 open question', 'confirm');
  const asked = await waitFor(() => run.shell().some((e) => e.event === 'page-dialog' && e.open === true), 30000);
  check('case 6: the open question of the page is noticed', Boolean(asked));
  await sleep(60000);
  check('case 6: no box while the page waits for the answer', !notAnsweringBox(run));
  collect(run);
  await endFaultApp(run, 'case 6', false);

  // Case 7: the hook stays idle unless the lifecycle log is set as well.
  for (const p of fromBundle()) { try { killHard(p.pid); } catch (error) { /* gone */ } }
  await waitFor(() => fromBundle().length === 0, 15000, 250);
  const idleFault = path.join(workDir, 'case7-fault');
  fs.writeFileSync(idleFault, 'throw');
  const shellLogs = () => fs.readdirSync(logsDir).filter((name) => /^shell-.*\.log$/.test(name));
  const before = shellLogs();
  const idle = launch({ MSR_LIFECYCLE_FAULT: idleFault }, ['--disable-gpu']);
  const idleFile = await waitFor(() => {
    const fresh = shellLogs().find((name) => !before.includes(name));
    return fresh && findEvent(lenientEvents(path.join(logsDir, fresh)), 'first-tab') ? path.join(logsDir, fresh) : null;
  }, 360000, 1000);
  await sleep(4000); // the hook polls every 300 ms
  const idleEvents = lenientEvents(idleFile || path.join(logsDir, before[before.length - 1] || ''));
  check('case 7: the start without the lifecycle log reached the first tab', Boolean(idleFile), idleFile ? 'yes' : `exit ${idle.exit}`);
  check('case 7: with MSR_LIFECYCLE_FAULT set and MSR_LIFECYCLE_LOG unset nothing faults',
    Boolean(idleFile) && !findEvent(idleEvents, 'test-fault') && !findEvent(idleEvents, 'uncaught-exception'), idleEvents.map((e) => e.event).join(','));
  for (const p of fromBundle()) { try { killHard(p.pid); } catch (error) { /* gone */ } }
  await waitFor(() => fromBundle().length === 0, 15000, 250);

  // Case 5: the content of every new line, and the sentinel in no log file.
  check('case 5: at least one new line was written', seen.length > 0, `${seen.length} lines`);
  const problems = [];
  for (const { event, allowed } of seen) {
    const text = JSON.stringify(event);
    if (!event.time || !event.event) problems.push(`${event.event}: no time or event`);
    if (/authorization/i.test(text)) problems.push(`${event.event}: Authorization`);
    for (const value of Object.values(event)) {
      const outside = pathsOutside(value, allowed);
      if (outside.length > 0) problems.push(`${event.event}: path outside the install, logs and run folders: ${outside.join(', ')}`);
    }
  }
  check('case 5: every new line has time and event, no Authorization, no path outside the install, logs and run folders', problems.length === 0, problems.join('; ') || 'ok');
  const logTexts = [...fs.readdirSync(logsDir).map((name) => path.join(logsDir, name)), ...logFiles].filter((file) => fs.statSync(file).isFile());
  const unparsed = [];
  const withSentinel = [];
  const withSecret = [];
  const secrets = Object.entries(process.env).filter(([key, value]) => /KEY|TOKEN|SECRET/i.test(key) && String(value).length >= 8 && value !== SENTINEL);
  for (const file of logTexts) {
    const text = fs.readFileSync(file, 'utf8');
    if (text.includes(SENTINEL)) withSentinel.push(path.basename(file));
    for (const [key, value] of secrets) if (text.includes(value)) withSecret.push(`${path.basename(file)}: value of ${key}`);
    if (shellFiles.includes(file) && lenientEvents(file).some((event) => event.event === 'unparsed')) unparsed.push(path.basename(file));
  }
  check('case 5: the sentinel and the planted STRING_API_KEY are in no log file', withSentinel.length === 0, withSentinel.join(', ') || 'none');
  check('case 5: no value of an environment variable named KEY, TOKEN or SECRET is in any log file', withSecret.length === 0, withSecret.join('; ') || 'none');
  check('case 5: every shell log line parses as JSON', unparsed.length === 0, unparsed.join(', ') || 'ok');
}


// ------------------------------------------------------------------ KIT-382: the dialog cases
// Run on lifecycle pass 1 only (--dialog-cases). One start with MSR_LIFECYCLE_DIALOG (canned answers; the real dialog is
// never opened) and MSR_LIFECYCLE_PROBE (steps the shell runs in each page it loads). The chosen paths hold a sentinel
// folder name (C7). Results are read from the probe's line and the shell's own log lines.
const dialogCases = flag('--dialog-cases');
const DIALOG_SENTINEL = 'KIT382SENTINELFOLDER';

async function runDialogCases(workDir, logsDir) {
  const chosenFile = path.join(workDir, DIALOG_SENTINEL, 'chosen.tsv');
  const chosenFolder = path.join(workDir, DIALOG_SENTINEL, 'folder');
  const seamFolder = path.join(workDir, DIALOG_SENTINEL, 'seam');
  const answers = path.join(workDir, 'dialog-answers.json');
  const probe = path.join(workDir, 'dialog-probe.json');
  // Answers in order: C2 file, C2 folder, C3 cancel, C6 the seam. The bad requests of C4 and the foreign call of C5 use none.
  fs.writeFileSync(answers, JSON.stringify([chosenFile, chosenFolder, null, seamFolder]));
  fs.writeFileSync(probe, JSON.stringify({
    waiting: [{ type: 'call', name: 'foreign', request: { kind: 'file' } }],
    app: [
      { type: 'call', name: 'file', request: { kind: 'file', title: 'Select File' } },
      { type: 'call', name: 'folder', request: { kind: 'folder', title: 'Choose a directory' } },
      { type: 'call', name: 'cancel', request: { kind: 'file' } },
      { type: 'call', name: 'bad-kind', request: { kind: 'both' } },
      { type: 'call', name: 'bad-extra-key', request: { kind: 'file', defaultPath: '/' } },
      { type: 'call', name: 'bad-non-object', request: 'file' },
      { type: 'pair', name: 'seam' },
    ],
  }));
  const run = await startFaultApp(workDir, 'dialog cases', null, { MSR_LIFECYCLE_DIALOG: answers, MSR_LIFECYCLE_PROBE: probe });
  console.log(`dialog cases: noSandbox ${JSON.stringify(run.start.noSandbox)}`);
  const probeLine = (page) => run.shell().find((event) => event.event === 'test-probe' && event.page === page);
  const app = await waitFor(() => probeLine('app'), 90000, 500);
  const waiting = probeLine('waiting');
  const results = (line) => Object.fromEntries(((line && line.results) || []).map((r) => [r.name, r]));
  const appResults = results(app);
  const text = (value) => JSON.stringify(value === undefined ? null : value);
  const isPath = (r) => Boolean(r) && r.status === 'resolved' && Boolean(r.value) && r.value.string === true && r.value.matchesStub === true;

  const exposure = (app && app.exposure) || {};
  check('C1: window.msrShell exposes exactly choosePath and openResultsFolder; require, process and ipcRenderer are undefined',
    exposure.present === true && JSON.stringify(exposure.keys) === '["choosePath","openResultsFolder"]'
      && exposure.require === 'undefined' && exposure.process === 'undefined' && exposure.ipcRenderer === 'undefined', text(exposure));

  const stubs = run.shell().filter((event) => event.event === 'dialog-stub');
  const sameOptions = (event, expected) => Boolean(event) && JSON.stringify(event.options) === JSON.stringify(expected);
  check('C2: a file call and a folder call return the stub paths', isPath(appResults.file) && isPath(appResults.folder),
    text({ file: appResults.file, folder: appResults.folder }));
  check('C2: the stub saw only properties and title', sameOptions(stubs[0], { properties: ['openFile'], title: 'Select File' })
    && sameOptions(stubs[1], { properties: ['openDirectory'], title: 'Choose a directory' }), text(stubs.slice(0, 2).map((event) => event.options)));
  check('C3: a cancelled dialog returns null', Boolean(appResults.cancel) && appResults.cancel.status === 'resolved' && appResults.cancel.value === null,
    text(appResults.cancel));
  const bad = ['bad-kind', 'bad-extra-key', 'bad-non-object'];
  check('C4: kind "both", an extra defaultPath key and a non-object are rejected', bad.every((name) => appResults[name] && appResults[name].status === 'rejected'),
    text(bad.map((name) => appResults[name])));
  check('C4: the stub was called for the four chosen calls only (not for a bad request or the foreign call)', stubs.length === 4, `${stubs.length} calls`);
  const foreign = results(waiting).foreign;
  const refusedLines = run.shell().filter((event) => event.event === 'choose-path' && event.outcome === 'refused');
  check('C5: a call from the waiting page (data: URL) is rejected', Boolean(foreign) && foreign.status === 'rejected', text(foreign || 'no probe line'));
  check('C5: a refused line with reason origin is in the shell log', refusedLines.some((event) => event.reason === 'origin'), text(refusedLines));
  check('C5: the refusal reasons of the bad requests are arguments', refusedLines.filter((event) => event.reason === 'arguments').length === 3, text(refusedLines.map((e) => e.reason)));
  const seam = appResults.seam;
  check('C6: Browse (a pair that follows the page rule) fills the box with the stub path and no .sF-modal appears',
    Boolean(seam) && Boolean(seam.boxValue) && seam.boxValue.matchesStub === true && seam.modals === 0, text(seam));
  const lines = run.shell().filter((event) => event.event === 'choose-path');
  check('every choose-path line is chosen, canceled or refused, and holds no path', lines.length > 0 && lines.every((event) => ['chosen', 'canceled', 'refused'].includes(event.outcome)
    && Object.keys(event).every((key) => ['time', 'event', 'startedAt', 'kind', 'outcome', 'reason'].includes(key))), text(lines.slice(0, 3)));
  await endFaultApp(run, 'dialog cases', true);
  const logTexts = [...fs.readdirSync(logsDir).map((name) => path.join(logsDir, name)), run.files.log].filter((file) => fs.statSync(file).isFile());
  const withSentinel = logTexts.filter((file) => fs.readFileSync(file, 'utf8').includes(DIALOG_SENTINEL)).map((file) => path.basename(file));
  check('C7: the sentinel folder name of the stub paths is in no file of the logs folder or the test log', withSentinel.length === 0, withSentinel.join(', ') || 'none');
}

async function main() {
  const workDir = fs.mkdtempSync(path.join(os.tmpdir(), 'kit134-lifecycle-'));
  console.log(`${label}: ${executable}\napplication folder: ${appFolder}`);
  check('no process from the bundle before the start', fromBundle().length === 0, `${fromBundle().length} found`);

  if (flag('--network-closed')) {
    const out = await reachable('1.1.1.1', 443);
    check('the network is closed', !out, out ? 'a connection to 1.1.1.1:443 opened' : 'a connection to 1.1.1.1:443 failed');
  }

  // (1) Start: the first tab rendered by a live session.
  const first = { log: path.join(workDir, 'first.jsonl'), close: path.join(workDir, 'close-first') };
  const started = Date.now();
  const app1 = launch({ MSR_LIFECYCLE_LOG: first.log, MSR_LIFECYCLE_CLOSE: first.close });
  const log1 = reader(first.log);
  await waitFor(() => log1.find('first-tab') || log1.find('error') || app1.exit !== undefined, 360000);
  const startUp = log1.find('start') || {};
  const firstTab = log1.find('first-tab');
  const launcher = log1.find('launcher') || {};
  const answered = log1.find('application-answered') || {};
  check('the shell started', Boolean(startUp.pid), JSON.stringify({ electron: startUp.electron, noSandbox: startUp.noSandbox }));
  if (expectRunAsNode !== undefined) {
    check(`ELECTRON_RUN_AS_NODE=${expectRunAsNode} reached the application`, startUp.runAsNodeVariable === expectRunAsNode,
      JSON.stringify({ runAsNodeVariable: startUp.runAsNodeVariable === undefined ? '<absent>' : startUp.runAsNodeVariable }));
  }
  if (expectPackageCommit !== undefined) {
    const stampFile = path.join(path.dirname(runtimeFolder), 'VERSION.json');
    let stamp = null;
    try { stamp = JSON.parse(fs.readFileSync(stampFile, 'utf8')); } catch (error) { stamp = null; }
    check(`VERSION.json names the package commit ${expectPackageCommit}`, Boolean(stamp) && stamp.package_commit === expectPackageCommit,
      `${stampFile}: ${JSON.stringify(stamp ? { commit: stamp.commit, package_commit: stamp.package_commit, package_on_release_line: stamp.package_on_release_line } : null)}`);
    const onLine = Boolean(stamp) && typeof stamp.package_on_release_line === 'boolean';
    check('VERSION.json\'s package_on_release_line is a JSON boolean', onLine, JSON.stringify(stamp ? stamp.package_on_release_line : null));
    const expected = onLine ? aboutLines(stamp) : null;
    check('the About lines the application recorded are the ones VERSION.json gives',
      Boolean(expected) && JSON.stringify(startUp.about) === JSON.stringify(expected),
      `recorded ${JSON.stringify(startUp.about === undefined ? '<absent>' : startUp.about)}; expected ${JSON.stringify(expected)}`);
  }
  check('the probe ran', Boolean(log1.find('probe')), JSON.stringify(log1.find('probe') || {}));
  check('the window loaded the application and a live session rendered the first tab',
    Boolean(firstTab && firstTab.connected && firstTab.home && firstTab.rendered),
    `${JSON.stringify(firstTab || log1.find('error') || { exit: app1.exit })}; ${((Date.now() - started) / 1000).toFixed(1)} s after launch`);
  check(`the launcher is ${expectLauncher}`, launcher.launcher === expectLauncher, JSON.stringify(launcher));
  if (expectReason) {
    check(`the launcher's reason names "${expectReason}"`, String(launcher.reason || '').includes(expectReason), JSON.stringify(launcher.reason));
  }
  const url = `http://127.0.0.1:${answered.port}/`;
  const page = await fetchPage(url);
  check('the port serves the application', page.status === 200 && /MultiScholaR/.test(page.body || ''), `${url} -> ${page.status}`);
  if (expectTestFeatures) {
    const on = expectTestFeatures === 'on';
    const reported = log1.find('test-features');
    check(`the test setting is ${expectTestFeatures} as R reports it`, on
      ? Boolean(reported && reported.ruv_design_panel === true && reported.reference_mapping === true && !('integration_gui' in reported)) : !reported,
    JSON.stringify(reported || null));
    const tile = ((page.body || '').match(/<div[^>]*id="integration_box"[^>]*>/) || [''])[0];
    check('the Integration tile on the served page is live',
      Boolean(tile) && !/disabled/.test(tile), tile || 'no integration_box');
  }
  const r1 = rProcesses();
  check('R from the bundle is running', r1.length > 0, r1.map((p) => `${p.pid} ${p.exe}`).join('; '));

  // (2) A second start joins the first.
  const second = launch({ MSR_LIFECYCLE_LOG: first.log });
  await waitFor(() => second.exit !== undefined, 60000);
  check('a second start exits', second.exit === 0, `exit ${second.exit}`);
  check('the first window received the second start', Boolean(await waitFor(() => log1.find('second-instance'), 10000)));
  await sleep(2000);
  const r2 = rProcesses();
  check('no second R started', r2.length === r1.length && r2.every((p) => r1.some((q) => q.pid === p.pid)),
    `before ${r1.map((p) => p.pid).join(',')}; after ${r2.map((p) => p.pid).join(',')}`);

  // (3) Close the window.
  fs.writeFileSync(first.close, 'close');
  await waitFor(() => app1.exit !== undefined, 60000, 250);
  check('the application exited 0 after the window closed', app1.exit === 0, `exit ${app1.exit}`);
  const left = await waitFor(() => fromBundle().length === 0, 10000, 250) ? [] : fromBundle();
  check('no process from the bundle is left', left.length === 0, left.map((p) => `${p.pid} ${p.exe}`).join('; ') || 'none');
  const after = await fetchPage(url);
  check('the port refuses', after.status === null, String(after.error || after.status));
  if (faultCases) {
    // KIT-376 (case 2, guard): a normal close writes r-exited and no r-exited-unexpectedly.
    const normal = lenientEvents(path.join(startUp.logs || '', `shell-${startUp.startedAt}.log`));
    check('a normal close gives r-exited and no r-exited-unexpectedly',
      Boolean(findEvent(normal, 'r-exited')) && !findEvent(normal, 'r-exited-unexpectedly'), normal.map((event) => event.event).join(','));
  }

  // (4) Start again, then kill the shell hard: R must go within 10 s.
  const third = { log: path.join(workDir, 'third.jsonl') };
  const app3 = launch({ MSR_LIFECYCLE_LOG: third.log });
  const log3 = reader(third.log);
  await waitFor(() => log3.find('first-tab') || log3.find('error') || app3.exit !== undefined, 360000);
  const r3 = rProcesses();
  check('started again, R running', Boolean(log3.find('first-tab')) && r3.length > 0, `${r3.length} R processes`);
  killHard(app3.child.pid);
  const killedAt = Date.now();
  const gone = await waitFor(() => rProcesses().length === 0, 10000, 250);
  check('R is gone within 10 s of the shell being killed', Boolean(gone),
    gone ? `${((Date.now() - killedAt) / 1000).toFixed(1)} s` : rProcesses().map((p) => `${p.pid} ${p.exe}`).join('; '));
  for (const p of fromBundle()) { try { killHard(p.pid); } catch (error) { /* gone */ } }
  if (faultCases) {
    // KIT-376: the fault cases, after the existing steps have shown the application starts and stops normally.
    await runFaultCases(workDir, startUp.logs);
  }
  if (dialogCases) {
    // KIT-382: the page-to-shell channel for the system's file and folder dialog.
    await runDialogCases(workDir, startUp.logs);
  }

  console.log('--- shell events (first start)');
  for (const event of log1.events()) console.log(JSON.stringify(event));
  if (failures.length > 0 && startUp.logs) {
    // The application's own logs of the first start, for the diagnosis.
    for (const name of [`r-${startUp.startedAt}.log`, `shell-${startUp.startedAt}.log`]) {
      const file = path.join(startUp.logs, name);
      const lines = fs.existsSync(file) ? fs.readFileSync(file, 'utf8').split(/\r?\n/) : ['(missing)'];
      console.log(`--- ${name}, last 60 lines`);
      console.log(lines.slice(-60).join('\n'));
    }
  }
  if (failures.length > 0) {
    console.log(`KIT-134 CHECK FAILED: ${label}: ${failures.join('; ')}`);
    process.exit(1);
  }
  console.log(`KIT-134 CHECK PASSED: ${label}`);
}

main().catch((error) => {
  console.error(error);
  process.exit(1);
});
