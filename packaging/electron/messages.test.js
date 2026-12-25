'use strict';
// node --test packaging/electron/messages.test.js
const test = require('node:test');
const assert = require('node:assert');
const texts = require('./messages');

const FILES = ['C:\\logs\\shell-a.log', 'C:\\logs\\r-a.log'];

test('start and engine-stop messages name both log files and no internal words', () => {
  for (const box of [texts.startFailure('stopped', 'R exited', FILES), texts.startFailure('timeout', '', FILES),
    texts.startFailure('other', 'MultiScholaR needs "which".', FILES), texts.engineStopped(FILES)]) {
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
  for (const detail of [texts.engineStopped(FILES).detail, texts.PAGE_STOPPED.detail]) {
    assert.ok(detail.startsWith('Result files already written are in your project folder, but the open analysis cannot be continued'));
    assert.ok(detail.includes('load it with "Load Filtered Session" on the Differential Expression tab'));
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
