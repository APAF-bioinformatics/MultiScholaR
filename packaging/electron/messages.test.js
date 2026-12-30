'use strict';
// node --test packaging/electron/messages.test.js
const test = require('node:test');
const assert = require('node:assert');
const texts = require('./messages');

const FILES = ['C:\\logs\\shell-a.log', 'C:\\logs\\r-a.log'];

test('start and engine-stop messages name both log files and no internal words', () => {
  for (const box of [texts.startFailure('stopped', 'R exited', FILES, {}), texts.startFailure('timeout', '', FILES, {}),
    texts.startFailure('other', 'MultiScholaR needs "which".', FILES, {}), texts.engineStopped(FILES, {})]) {
    const all = `${box.message}\n${box.detail}`;
    for (const name of ['shell-a.log', 'r-a.log']) assert.ok(all.includes(`\n${name}`), all);
    assert.doesNotMatch(all, /exit \d|R exited|send us/);
  }
});

test('low memory is read from the launcher reason', () => {
  const box = texts.lowMemory('no user bus; the plain launcher\'s trial failed: 1.5 GiB of memory available, 4 GiB needed');
  assert.match(box.message, /Only 1\.5 GB .* needs 4 GB/);
  assert.strictEqual(texts.lowMemory('the trial unit ended with timeout'), null);
});

test('closing is asked only when something would be lost', () => {
  assert.strictEqual(texts.closeQuestion({ running: false, unsaved: [] }), null);
  const running = texts.closeQuestion({ running: true, unsaved: [] });
  assert.deepStrictEqual(running.buttons, ['Keep MultiScholaR open', 'Stop the step and close']);
  const unsaved = texts.closeQuestion({ running: false, unsaved: ['Proteomics: press "X".'] });
  assert.match(unsaved.detail, /Proteomics: press "X"\./);
  assert.strictEqual(unsaved.buttons[1], 'Close without exporting');
  assert.strictEqual(texts.closeQuestion(null).buttons[1], 'Close MultiScholaR');
});

test('the stopped boxes say what the page banner says about saved files and sessions', () => {
  for (const detail of [texts.engineStopped(FILES, {}).detail, texts.PAGE_STOPPED.detail]) {
    assert.ok(detail.startsWith('Result files already written are in your project folder, but the open analysis cannot be continued'));
    assert.ok(detail.includes('load it with "Load Filtered Session" on the Differential expression tab'));
    assert.ok(detail.includes('open it on the Proteomics page with "Open peptide checkpoint"'));
  }
});

test('a closing question that waited for another box reads the state again when it can be shown', async () => {
  let release;
  let open = { kind: 'other', done: new Promise((resolve) => { release = resolve; }) };
  let value = 'before';
  const asked = texts.stateWhenFree(() => open, async () => value);
  value = 'after';
  open = (release(), null);
  assert.deepStrictEqual(await asked, { state: 'after' });
  assert.deepStrictEqual(await texts.stateWhenFree(() => ({ kind: 'hang' }), async () => value), { dropped: true });
});

test('the closing question says where the settings of a differential analysis are', () => {
  assert.match(texts.closeQuestion({ running: false, unsaved: ['x'], analysed: true }).detail, /Save Workflow Arguments/);
  const none = texts.closeQuestion({ running: false, unsaved: ['Integration: x'], analysed: false }).detail;
  assert.doesNotMatch(none, /Save Workflow Arguments|differential analysis/);
  assert.match(none, /Files already written to your project folder stay there\./);
});

// P-7: the addresses come from the one file the R package also reads.
const report = require('../../inst/report-problem.json');

test('every box that asks to report or send gives the issue page, the two files and that the page is public', () => {
  const boxes = [texts.startFailure('stopped', '', FILES, report), texts.engineStopped(FILES, report),
    texts.reportBox(report, FILES), texts.PAGE_STOPPED, texts.notAnswering(null), texts.lowMemory('1 GiB of memory available, 4 GiB needed')];
  const asking = boxes.filter((box) => /send|report/i.test(`${box.message}\n${box.detail}`));
  assert.strictEqual(asking.length, 3);
  for (const box of asking) {
    const all = `${box.message}\n${box.detail}`;
    for (const part of ['https://github.com/APAF-bioinformatics/MultiScholaR/issues', 'shell-a.log', 'r-a.log',
      'sample names and file paths', 'public']) assert.ok(all.includes(part), `${part}: ${all}`);
  }
});

test('nothing about e-mail is shown while no address is given', () => {
  assert.doesNotMatch(texts.reportText({ ...report, email: '' }, FILES), /mail|undefined/i);
  assert.match(texts.reportText({ ...report, email: 'someone@example.org' }, FILES), /by e-mail to someone@example\.org\.$/);
});

test('the theme is the one chosen, else the computer\'s', () => {
  assert.deepStrictEqual([texts.darkTheme(null, false), texts.darkTheme(null, true), texts.darkTheme('true', false),
    texts.darkTheme('false', true)], [false, true, true, false]);
});

test('without the address file no box says "undefined", and the two logs are still named', () => {
  const files = ['/logs/shell-1.log', '/logs/r-1.log'];
  for (const box of [texts.reportBox({}, files), texts.startFailure('other', 'x', files, {}), texts.engineStopped(files, {})]) {
    assert.doesNotMatch(box.detail, /undefined|issue page/);
    assert.match(box.detail, /shell-1\.log[\s\S]*r-1\.log/);
  }
});

// askBox as main.js has it, run with stand-ins for Electron.
test('a browser that cannot be opened leaves the box asking again, so a failed start still exits', async () => {
  const source = require('node:fs').readFileSync(require('node:path').join(__dirname, 'main.js'), 'utf8');
  const askBox = source.slice(source.indexOf('async function askBox('));
  const presses = [1, 0];
  const failures = [];
  const stands = {
    record: (event) => failures.push(event), testLog: null, DROPPED: Symbol('dropped'), openBox: null, ending: false,
    mainWindow: null, OPEN_LOGS: 'logs', OPEN_ISSUES: 'issues', report: { issues: 'https://example.invalid' },
    dialog: { showMessageBox: async () => ({ response: presses.shift() }) },
    shell: { openExternal: async () => { throw new Error('no program for web addresses'); } },
  };
  const run = new Function(...Object.keys(stands), `${askBox.slice(0, askBox.indexOf('\n}\n') + 2)}\nreturn askBox;`)(
    ...Object.values(stands));
  assert.strictEqual(await run({ title: 't', message: 'm' }, ['Close', 'issues']), 'Close');
  assert.deepStrictEqual(failures, ['box', 'open-issues-failed']);
});
