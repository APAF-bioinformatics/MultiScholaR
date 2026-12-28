'use strict';
// node --test packaging/electron/results-folder.test.js
const test = require('node:test');
const assert = require('node:assert');
const fs = require('fs');
const os = require('os');
const path = require('path');
const { readProjectFolder } = require('./results-folder');
const texts = require('./messages');

const scratch = () => fs.mkdtempSync(path.join(os.tmpdir(), 'msr-results-'));
const write = (run, value) => fs.writeFileSync(path.join(run, 'project-folder.json'), JSON.stringify(value));
// Spaces, accents, brackets, & and ' (all allowed in folder names on both systems).
const ODD = "Étude d'été (run 1) [final] & more";

test('the recorded project folder is the one opened, odd characters included', () => {
  const run = scratch();
  const project = path.join(scratch(), ODD);
  fs.mkdirSync(project);
  write(run, { projectDir: project.replace(/\\/g, '/') }); // R writes forward slashes on Windows
  assert.deepStrictEqual(readProjectFolder(run), { folder: project });
});

test('nothing is opened without a project, and a folder that is gone is named', () => {
  const run = scratch();
  const none = { folder: null, missing: null };
  assert.deepStrictEqual(readProjectFolder(run), none);
  assert.deepStrictEqual(readProjectFolder(null), none);
  for (const value of [{ projectDir: null }, {}, { projectDir: 'relative/folder' }, { projectDir: ['x'] }, null]) {
    write(run, value);
    assert.deepStrictEqual(readProjectFolder(run), none, JSON.stringify(value));
  }
  const gone = path.join(run, 'gone');
  write(run, { projectDir: gone });
  assert.deepStrictEqual(readProjectFolder(run), { folder: null, missing: gone });
  fs.writeFileSync(path.join(run, 'file'), 'x'); // a file is never opened
  write(run, { projectDir: path.join(run, 'file') });
  assert.strictEqual(readProjectFolder(run).folder, null);
});

test('the folder boxes use no internal words', () => {
  const boxes = [texts.noResultsFolder({ missing: null }).message, texts.noResultsFolder({ missing: '/p' }).detail,
    texts.resultsFolderNotOpened('/p', 'no file manager').message];
  for (const text of boxes) assert.doesNotMatch(text, /launcher|systemd|in-process|session|R process|\bslice\b/i, text);
});
