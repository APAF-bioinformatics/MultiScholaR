'use strict';
// node --test packaging/electron/output-tail.test.js
const test = require('node:test');
const assert = require('node:assert/strict');
const { spawn } = require('child_process');
const fs = require('fs');
const os = require('os');
const path = require('path');
const { followLines, openForAppend } = require('./output-tail');

const folder = () => fs.mkdtempSync(path.join(os.tmpdir(), 'msr-tail-'));

// A watch whose own beat never fires in a test: every read is a drain.
function watch(file) {
  const lines = [];
  const tail = followLines(file, (line) => lines.push(line), 3600000);
  return { lines, tail };
}

test('only whole lines written after the start are handed over, with either line end', (t) => {
  const file = path.join(folder(), 'r.log');
  fs.writeFileSync(file, 'from an earlier start\n');
  const { lines, tail } = watch(file);
  t.after(() => tail.stop());
  fs.appendFileSync(file, 'one\r\ntwo\nMSR-LAUNCH');
  tail.drain();
  assert.deepEqual(lines, ['one', 'two']);
  fs.appendFileSync(file, 'ER {}\r\n');
  tail.drain();
  assert.deepEqual(lines, ['one', 'two', 'MSR-LAUNCHER {}']);
});

test('a character written in two parts stays whole', (t) => {
  const file = path.join(folder(), 'r.log');
  const { lines, tail } = watch(file);
  t.after(() => tail.stop());
  const bytes = Buffer.from('Zoë µ\n', 'utf8');
  fs.writeFileSync(file, bytes.subarray(0, 3));
  tail.drain();
  fs.appendFileSync(file, bytes.subarray(3));
  tail.drain();
  assert.deepEqual(lines, ['Zoë µ']);
});

test('more than one chunk is read in one go', (t) => {
  const file = path.join(folder(), 'r.log');
  const { lines, tail } = watch(file);
  t.after(() => tail.stop());
  fs.writeFileSync(file, `${'x'.repeat(200000)}\nend\n`);
  tail.drain();
  assert.deepEqual(lines.map((line) => line.length), [200000, 3]);
});

test('a file that is not there yet is waited for', (t) => {
  const file = path.join(folder(), 'r.log');
  const { lines, tail } = watch(file);
  t.after(() => tail.stop());
  tail.drain();
  fs.writeFileSync(file, 'late\n');
  tail.drain();
  assert.deepEqual(lines, ['late']);
});

test('the watch reads by itself', async (t) => {
  const file = path.join(folder(), 'r.log');
  const lines = [];
  const tail = followLines(file, (line) => lines.push(line), 10);
  t.after(() => tail.stop());
  fs.writeFileSync(file, 'by itself\n');
  for (let i = 0; i < 500 && lines.length === 0; i += 1) await new Promise((resolve) => setTimeout(resolve, 10));
  assert.deepEqual(lines, ['by itself']);
});

test('a child that writes to the file and is killed leaves its last lines, both streams in order', async (t) => {
  const file = path.join(folder(), 'r.log');
  const opened = openForAppend([file], () => assert.fail('the log opens'));
  const { lines, tail } = watch(file);
  t.after(() => tail.stop());
  const code = "const fs = require('fs'); fs.writeSync(1, 'out\\n'); fs.writeSync(2, 'err\\n'); "
    + "fs.writeSync(1, `${[0, 1, 2].map((fd) => fs.fstatSync(fd).isFIFO() || fs.fstatSync(fd).isSocket())}\\n`); "
    + "process.kill(process.pid, 'SIGKILL');";
  const child = spawn(process.execPath, ['-e', code], {
    env: { ...process.env, ELECTRON_RUN_AS_NODE: '1' },
    stdio: ['ignore', opened.fd, opened.fd],
  });
  fs.closeSync(opened.fd);
  await new Promise((resolve) => child.once('exit', resolve));
  tail.stop();
  assert.deepEqual(lines, ['out', 'err', 'false,false,false']);
});

test('where the first log cannot be opened the second takes it, and a failure is told', () => {
  const root = folder();
  const bad = path.join(root, 'no-such-folder', 'r.log');
  const good = path.join(root, 'r.log');
  const failed = [];
  const opened = openForAppend([bad, good], (file) => failed.push(file));
  fs.closeSync(opened.fd);
  assert.equal(opened.file, good);
  assert.deepEqual(failed, [bad]);
  assert.equal(openForAppend([bad], () => {}), null);
});
