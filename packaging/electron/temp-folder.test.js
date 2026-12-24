'use strict';
// node --test packaging/electron/temp-folder.test.js, and with the application's Electron, whose fs differs:
// (cd packaging/electron && ELECTRON_RUN_AS_NODE=1 npx --no-install electron temp-folder.test.js)
// With MSR_TEMP_TEST_RSCRIPT set, R is started with the environment that spaceFreeTemp gives (and, where
// MSR_TEMP_TEST_NO_SHORT_NAMES is 1, on a Windows disk whose short names are switched off).
const test = require('node:test');
const assert = require('node:assert');
const childProcess = require('child_process');
const { spawnSync } = childProcess;
const fs = require('fs');
const os = require('os');
const path = require('path');

// Lets a test put a junction in a folder's place between removeFolder's check and its removal.
let beforeRemoval = null;
childProcess.spawnSync = (command, args, options) => {
  if (beforeRemoval && /cmd\.exe$/i.test(command) && args.join(' ').includes('rd /s /q')) {
    const act = beforeRemoval;
    beforeRemoval = null;
    act();
  }
  return spawnSync(command, args, options);
};
const { spaceFreeTemp, removeFolder, noteFolder, removeNoted } = require('./temp-folder');

const isWindows = process.platform === 'win32';
const pauseFor = (ms) => Atomics.wait(new Int32Array(new SharedArrayBuffer(4)), 0, 0, ms);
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
  if (made) removeFolder(made);
});

// Removal and links (N1). A junction on Windows, a symbolic link elsewhere.
const link = (target, at) => fs.symlinkSync(target, at, isWindows ? 'junction' : 'dir');
const victim = (name) => {
  const folder = path.join(root, `victim-${name}`);
  fs.mkdirSync(path.join(folder, 'sub'), { recursive: true });
  fs.writeFileSync(path.join(folder, 'keep.txt'), 'k');
  fs.writeFileSync(path.join(folder, 'sub', 'deep.txt'), 'k');
  return folder;
};
const whole = (folder) => fs.existsSync(path.join(folder, 'keep.txt')) && fs.existsSync(path.join(folder, 'sub', 'deep.txt'));

test('a start removes nothing that it finds under ProgramData, whatever its name', () => {
  const programData = fs.mkdtempSync(path.join(root, 'pd-'));
  const user = `${process.env.USERDOMAIN || os.hostname()}\\${os.userInfo().username}`;
  const mine = `MultiScholaR-temp-${require('crypto').createHash('sha256').update(user.toLowerCase()).digest('hex').slice(0, 8)}-`;
  const [top, inside] = [victim('top'), victim('inside')];
  link(top, path.join(programData, `${mine}top`));
  fs.mkdirSync(path.join(programData, `${mine}in`));
  link(inside, path.join(programData, `${mine}in`, 'j'));
  const before = fs.readdirSync(programData).sort();
  // A temporary folder with spaces, so that where its disk has no short names the start makes its folder here.
  const made = spaceFreeTemp({ ...environment(), ProgramData: programData }, isWindows);
  if (process.env.MSR_TEMP_TEST_NO_SHORT_NAMES === '1') assert.ok(made && path.dirname(made) === programData, `made: ${made}`);
  if (made) removeFolder(made);
  assert.ok(whole(top) && whole(inside));
  assert.deepStrictEqual(fs.readdirSync(programData).sort(), before);
});

test('removing a folder does not follow a junction inside it', () => {
  const target = victim('own');
  const folder = fs.mkdtempSync(path.join(root, 'own-'));
  fs.mkdirSync(path.join(folder, 'deeper'));
  link(target, path.join(folder, 'j'));
  link(target, path.join(folder, 'deeper', 'j'));
  removeFolder(folder);
  assert.ok(whole(target));
  assert.ok(!fs.existsSync(folder));
});

test('a path that is itself a junction is left alone', () => {
  const target = victim('itself');
  const at = path.join(root, 'itself-link');
  link(target, at);
  removeFolder(at);
  assert.ok(whole(target));
  assert.ok(fs.lstatSync(at).isSymbolicLink());
});

test('removing a folder does not follow a link to a file', (t) => {
  const target = victim('file');
  const folder = fs.mkdtempSync(path.join(root, 'file-'));
  try { fs.symlinkSync(path.join(target, 'keep.txt'), path.join(folder, 'l'), 'file'); } catch (error) {
    t.skip(`no right to make a file link (${error.code})`);
    return;
  }
  removeFolder(folder);
  assert.ok(whole(target));
  assert.ok(!fs.existsSync(folder));
});

test('a folder swapped for a junction between the check and the removal is not followed', { skip: !isWindows }, () => {
  const target = victim('swapped');
  const folder = fs.mkdtempSync(path.join(root, 'swap-'));
  let swapped = false;
  beforeRemoval = () => {
    fs.renameSync(folder, `${folder}-moved`);
    link(target, folder);
    swapped = true;
  };
  removeFolder(folder);
  assert.ok(swapped);
  assert.ok(whole(target));
});

test('a folder whose name cmd would read is removed, and nothing else', () => {
  const parent = fs.mkdtempSync(path.join(root, 'odd-'));
  const folder = path.join(parent, 'a %TEMP% & ^ !x! (1)');
  fs.mkdirSync(path.join(folder, 'sub'), { recursive: true });
  fs.writeFileSync(path.join(parent, 'beside.txt'), 'k');
  removeFolder(folder);
  assert.ok(!fs.existsSync(folder));
  assert.ok(fs.existsSync(path.join(parent, 'beside.txt')));
});

test('a start removes exactly the folders that the note names, and deletes the note once they are gone', () => {
  const programData = fs.mkdtempSync(path.join(root, 'note-'));
  const note = path.join(root, 'user data', 'temp-folders.txt');
  assert.deepStrictEqual(removeNoted(note), []);
  const [left, other] = ['MultiScholaR-temp-a', 'MultiScholaR-temp-b'].map((name) => path.join(programData, name));
  for (const folder of [left, other]) fs.mkdirSync(folder);
  fs.writeFileSync(path.join(left, 'data.tsv'), 'k');
  const beside = victim('note');
  noteFolder(note, left);
  noteFolder(note, beside); // not a folder that the application makes: dropped, and left as it is
  assert.deepStrictEqual(removeNoted(note), []);
  assert.ok(!fs.existsSync(left) && fs.existsSync(other) && whole(beside));
  assert.ok(!fs.existsSync(note));
});

test('a noted folder that cannot be removed stays in the note', { skip: !isWindows }, () => {
  const folder = fs.mkdtempSync(path.join(root, 'MultiScholaR-temp-'));
  const note = path.join(root, 'held.txt');
  // A process whose working folder it is holds it open.
  const holder = childProcess.spawn(process.execPath, ['-e', 'setTimeout(() => {}, 60000)'],
    { cwd: folder, env: { ...process.env, ELECTRON_RUN_AS_NODE: '1' }, stdio: 'ignore' });
  try {
    noteFolder(note, folder);
    pauseFor(2000);
    assert.deepStrictEqual(removeNoted(note, [200]), [folder]);
    assert.strictEqual(fs.readFileSync(note, 'utf8'), `${folder}\n`);
  } finally { holder.kill(); }
  pauseFor(2000);
  assert.deepStrictEqual(removeNoted(note), []);
  assert.ok(!fs.existsSync(note) && !fs.existsSync(folder));
});
