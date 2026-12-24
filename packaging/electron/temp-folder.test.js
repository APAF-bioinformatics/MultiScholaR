'use strict';
// node --test packaging/electron/temp-folder.test.js
// With MSR_TEMP_TEST_RSCRIPT set, R is started with the environment that spaceFreeTemp gives (and, where
// MSR_TEMP_TEST_NO_SHORT_NAMES is 1, on a Windows disk whose short names are switched off).
const test = require('node:test');
const assert = require('node:assert');
const { spawnSync } = require('child_process');
const fs = require('fs');
const os = require('os');
const path = require('path');
const { spaceFreeTemp } = require('./temp-folder');

const isWindows = process.platform === 'win32';
const root = fs.mkdtempSync(path.join(os.tmpdir(), 'msr-temp-test-'));
const spacedFolder = path.join(root, 'a user  name é', 'Temp');
fs.mkdirSync(spacedFolder, { recursive: true });
test.after(() => fs.rmSync(root, { recursive: true, force: true }));

const environment = () => {
  const env = { ...process.env };
  for (const key of Object.keys(env)) if (['TMPDIR', 'TMP', 'TEMP'].includes(key.toUpperCase())) delete env[key];
  return { ...env, TMP: spacedFolder, TEMP: spacedFolder };
};

test('a temporary folder without a space is left as it is', () => {
  const env = { ...environment(), TMP: root, TEMP: root };
  const before = { ...env };
  assert.strictEqual(spaceFreeTemp(env, isWindows), null);
  assert.deepStrictEqual(env, before);
});

test('R starts with a temporary folder that has spaces', () => {
  const env = environment();
  const made = spaceFreeTemp(env, isWindows);
  if (!isWindows) {
    assert.strictEqual(env.TMP, undefined);
    assert.strictEqual(env.TEMP, undefined);
  } else if (process.env.MSR_TEMP_TEST_NO_SHORT_NAMES === '1') {
    assert.ok(made && !/\s/.test(made), `a folder was made: ${made}`);
    assert.strictEqual(env.TMPDIR, made);
  }
  if (process.env.MSR_TEMP_TEST_RSCRIPT) {
    const run = spawnSync(process.env.MSR_TEMP_TEST_RSCRIPT, ['--vanilla', '-e', 'cat(tempdir())'], { env, encoding: 'utf8' });
    assert.strictEqual(run.status, 0, run.stderr);
    assert.doesNotMatch(run.stdout, /\s/);
  }
  if (made) fs.rmSync(made, { recursive: true, force: true });
});

test('a start removes what an earlier start of this user left, and nothing else', { skip: !isWindows }, () => {
  const programData = fs.mkdtempSync(path.join(os.tmpdir(), 'msr-pd-'));
  const user = `${process.env.USERDOMAIN || os.hostname()}\\${os.userInfo().username}`;
  const mine = `MultiScholaR-temp-${require('crypto').createHash('sha256').update(user.toLowerCase()).digest('hex').slice(0, 8)}-old`;
  for (const name of [mine, 'MultiScholaR-temp-00000000-other', 'another']) fs.mkdirSync(path.join(programData, name));
  spaceFreeTemp({ ...environment(), TMP: root, TEMP: root, ProgramData: programData }, true);
  assert.deepStrictEqual(fs.readdirSync(programData).sort(), ['MultiScholaR-temp-00000000-other', 'another']);
  fs.rmSync(programData, { recursive: true, force: true });
});
