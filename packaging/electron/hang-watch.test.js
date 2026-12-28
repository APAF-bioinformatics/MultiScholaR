'use strict';
// node --test packaging/electron/hang-watch.test.js
const test = require('node:test');
const assert = require('node:assert');
const { watchHang } = require('./hang-watch');
const texts = require('./messages');

const flush = async () => { for (let i = 0; i < 10; i += 1) await null; };

// A page whose answer the test controls, on a mocked clock.
function setUp(t, { reason = () => null, choice = false } = {}) {
  t.mock.timers.enable({ apis: ['setTimeout', 'setInterval', 'Date'] });
  const boxes = [];
  let answer;
  const watch = watchHang({
    ask: () => new Promise((resolve) => { answer = resolve; }),
    held: async () => reason(),
    show: (state, signal) => {
      boxes.push({ state, signal });
      return new Promise((resolve) => {
        signal.addEventListener('abort', () => resolve(false));
        if (choice !== null) resolve(choice);
      });
    },
  });
  const pass = async (seconds) => { for (let i = 0; i < seconds; i += 1) { t.mock.timers.tick(1000); await flush(); } };
  return { watch, boxes, pass, reply: async (state) => { answer(state); await flush(); } };
}

test('a page that does not answer for 30 s is reported, with the state it last gave, and again after "Wait"', async (t) => {
  const page = setUp(t);
  await page.pass(5);
  await page.reply({ unsaved: ['x'] });
  await page.pass(34);
  assert.strictEqual(page.boxes.length, 0);
  await page.pass(2);
  assert.strictEqual(page.boxes.length, 1);
  assert.deepStrictEqual(page.boxes[0].state, { unsaved: ['x'] });
  await page.pass(31);
  assert.strictEqual(page.boxes.length, 2);
  page.watch.stop();
});

test('a page that answers in time, or after the box appeared, is left alone', async (t) => {
  const page = setUp(t, { choice: null });
  for (let i = 0; i < 20; i += 1) { await page.pass(5); await page.reply({}); }
  assert.strictEqual(page.boxes.length, 0);
  await page.pass(36);
  assert.strictEqual(page.boxes.length, 1);
  await page.reply({});
  assert.strictEqual(page.boxes[0].signal.aborted, true);
  page.watch.stop();
});

test('no box while silence is expected; the hang is reported once it is not', async (t) => {
  let reason = 'window';
  const page = setUp(t, { reason: () => reason });
  await page.pass(300);
  assert.strictEqual(page.boxes.length, 0);
  reason = null;
  await page.pass(31);
  assert.strictEqual(page.boxes.length, 1);
  page.watch.stop();
});

test('a silent engine with no step recorded puts the box off for 5 minutes, not for good', async (t) => {
  const page = setUp(t, { reason: () => 'engine' });
  await page.pass(5 * 60);
  assert.strictEqual(page.boxes.length, 0);
  await page.pass(40);
  assert.strictEqual(page.boxes.length, 1);
  await page.pass(4 * 60); // "Wait" gives the same time again
  assert.strictEqual(page.boxes.length, 1);
  await page.pass(100);
  assert.strictEqual(page.boxes.length, 2);
  page.watch.stop();
});

test('a step that stays recorded keeps the box away for an hour, not for good', async (t) => {
  const page = setUp(t, { reason: () => 'step' });
  await page.pass(60 * 60);
  assert.strictEqual(page.boxes.length, 0);
  await page.pass(40);
  assert.strictEqual(page.boxes.length, 1);
  page.watch.stop();
});

test('after sleep, or a window that was closed, the page has 30 s again and an open box goes', async (t) => {
  const page = setUp(t, { choice: null });
  await page.pass(36);
  page.watch.rested();
  await flush();
  assert.strictEqual(page.boxes[0].signal.aborted, true);
  await page.pass(29);
  assert.strictEqual(page.boxes.length, 1);
  await page.pass(2);
  assert.strictEqual(page.boxes.length, 2);
  page.watch.stop();
});

test('a timer that comes far too late (the computer slept) raises no box at once', async (t) => {
  let clock = 0;
  t.mock.timers.enable({ apis: ['setTimeout', 'setInterval'] });
  const boxes = [];
  const watch = watchHang({ ask: () => new Promise(() => {}), held: async () => null,
    show: async () => { boxes.push(clock); return false; }, now: () => clock });
  const pass = async (ms) => { clock += ms; t.mock.timers.tick(ms); await flush(); };
  await pass(5000);
  clock += 3600000;
  await pass(30000);
  assert.strictEqual(boxes.length, 0);
  await pass(30000);
  assert.strictEqual(boxes.length, 1);
  watch.stop();
});

test('the box says that work is lost only as far as that is known', () => {
  const kept = 'Files already written to your project folder stay there.';
  const unsaved = texts.notAnswering({ unsaved: ['Proteomics: press "X".'] }).detail;
  assert.match(unsaved, /Proteomics: press "X"\.[^]*this work is lost/);
  const none = texts.notAnswering({ unsaved: [] }).detail;
  assert.match(none, /no finished step was waiting to be exported/);
  assert.doesNotMatch(none, /work is lost|analysis/);
  assert.match(texts.notAnswering(null).detail, /an analysis that is open is lost/);
  for (const detail of [unsaved, none]) assert.ok(detail.includes(kept));
  assert.doesNotMatch(none, /differential analysis/);
  for (const lines of [[], ['Proteomics: press "X".']]) {
    const analysed = texts.notAnswering({ unsaved: lines, analysed: true }).detail;
    assert.match(analysed, /Files already written to your project folder stay there\./);
    assert.match(analysed, /Work done since your last session export is lost, including a differential analysis run after it\.$/);
    assert.doesNotMatch(analysed, /load your session/); // there may be none to load
  }
});
