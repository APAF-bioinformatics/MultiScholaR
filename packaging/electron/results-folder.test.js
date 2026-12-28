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

test('About gives version, licence, folders and the citation, and asks nobody to send anything', () => {
  const facts = { release: '0.9.2', built: '2026-12-20T01:02:03Z', project: { folder: null, missing: null },
    newProjects: '/home/u/MultiScholaR', logs: '/home/u/logs', launcher: 'in-process', memoryEnforced: false,
    citation: 'Pang I (2026). MultiScholaR.', technical: ['Commit: abc'] };
  const box = texts.aboutBox(facts);
  assert.strictEqual(box.message, 'MultiScholaR 0.9.2');
  assert.match(box.detail, /Built: 2026-12-20\n/);
  assert.match(box.detail, /Licence: GNU Lesser General Public License, version 3 or later/);
  assert.match(box.detail, /No project is open\. New projects are suggested in \/home\/u\/MultiScholaR\n/);
  assert.match(box.detail, /Log folder: \/home\/u\/logs\nAnalysis steps: run inside the application\n/);
  assert.match(box.detail, /How to cite:\nPang I \(2026\)\. MultiScholaR\.\n\nTechnical details\nCommit: abc$/);
  assert.doesNotMatch(box.detail, /TODO|doi|send|report a problem|undefined|null/i);
  assert.match(texts.aboutBox({ ...facts, project: { folder: '/p/x' } }).detail, /This project is in \/p\/x\n/);
  assert.match(texts.citeBox(undefined).detail, /not known yet/);
});

test('the notice and the folder boxes use no internal words', () => {
  const boxes = [texts.IN_PROCESS_NOTICE, texts.noResultsFolder({ missing: null }).message,
    texts.noResultsFolder({ missing: '/p' }).detail, texts.resultsFolderNotOpened('/p', 'no file manager').message];
  for (const text of boxes) assert.doesNotMatch(text, /launcher|systemd|in-process|session|R process|\bslice\b/i, text);
});
