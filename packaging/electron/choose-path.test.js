'use strict';
// KIT-382 (F382-01): run with `node --test packaging/electron/choose-path.test.js`. Built-in runner, no dependency; this
// file is not packed into the application.
const test = require('node:test');
const assert = require('node:assert');
const { checkChoosePathCall, dialogOptions } = require('./choose-path');

const origin = 'http://127.0.0.1:41234';
const good = { senderUrl: `${origin}/`, isMainFrame: true, isOurWindow: true, origin, request: { kind: 'file', title: 'Select File' } };
const call = (changes) => checkChoosePathCall({ ...good, ...changes });
const refused = (result, reason) => { assert.strictEqual(result.ok, false); assert.strictEqual(result.reason, reason); };

test('the exact origin is accepted, with and without a path or query', () => {
  assert.deepStrictEqual(call({}), { ok: true });
  assert.deepStrictEqual(call({ senderUrl: `${origin}/some/page?x=1#y` }), { ok: true });
  assert.deepStrictEqual(call({ request: { kind: 'folder' } }), { ok: true });
});

test('lookalike and foreign origins are refused', () => {
  for (const senderUrl of [
    'http://127.0.0.1:412340/', 'http://127.0.0.1:41234.evil/', 'http://127.0.0.1:41234@evil/', 'http://127.0.0.1.evil:41234/',
    'https://127.0.0.1:41234/', 'http://localhost:41234/', 'data:text/html;charset=utf-8,x', 'about:blank', 'file:///etc/passwd',
    'not a url', '',
  ]) refused(call({ senderUrl }), 'origin');
});

test('no frame, a subframe, another window: refused as frame', () => {
  refused(call({ senderUrl: null }), 'frame');
  refused(call({ senderUrl: undefined }), 'frame');
  refused(call({ isMainFrame: false }), 'frame');
  refused(call({ isOurWindow: false }), 'frame');
});

test('an origin that is still null refuses every call', () => {
  refused(call({ origin: null }), 'origin');
  refused(call({ origin: undefined }), 'origin');
  refused(call({ origin: '' }), 'origin');
});

test('a bad request is refused as arguments', () => {
  for (const request of [
    { kind: 'both' }, { kind: 'File' }, {}, { title: 'x' }, { kind: 'file', defaultPath: '/' }, { kind: 'file', filters: [] },
    { kind: 'file', properties: ['openFile'] }, { kind: 'file', title: 5 }, { kind: 'file', title: 'x'.repeat(201) },
    { kind: 'file', title: ['x'] }, null, undefined, 'file', 5, ['file'], () => ({ kind: 'file' }), Object.create({ kind: 'file' }),
  ]) refused(call({ request }), 'arguments');
});

test('a title of 200 characters and an absent or undefined title are accepted', () => {
  assert.strictEqual(call({ request: { kind: 'file', title: 'x'.repeat(200) } }).ok, true);
  assert.strictEqual(call({ request: { kind: 'file', title: undefined } }).ok, true);
  assert.strictEqual(call({ request: { kind: 'file', title: '' } }).ok, true);
});

test('the dialog options hold properties and title only', () => {
  assert.deepStrictEqual(dialogOptions({ kind: 'file', title: 'Select File' }), { properties: ['openFile'], title: 'Select File' });
  assert.deepStrictEqual(dialogOptions({ kind: 'folder' }), { properties: ['openDirectory'] });
  assert.deepStrictEqual(Object.keys(dialogOptions({ kind: 'folder', title: 't' })).sort(), ['properties', 'title']);
});

test('G6-09: a file window gets the known types and All files as second choice', () => {
  assert.strictEqual(call({ request: { kind: 'file', types: ['fasta', 'fa'] } }).ok, true);
  assert.deepStrictEqual(dialogOptions({ kind: 'file', types: ['fasta', 'fa'] }).filters, [
    { name: 'Supported files (.fasta, .fa)', extensions: ['fasta', 'fa'] }, { name: 'All files', extensions: ['*'] }]);
  for (const request of [{ kind: 'folder', types: ['fa'] }, { kind: 'file', types: 'fa' }, { kind: 'file', types: ['*'] },
    { kind: 'file', types: ['../x'] }, { kind: 'file', types: [5] }, { kind: 'file', types: Array(21).fill('a') }]) {
    refused(call({ request }), 'arguments');
  }
});
