'use strict';
// KIT-382: the checks of one request from the page to open the system's file or folder dialog. Pure functions: this
// file does not load electron, so the built-in test runner can run it (choose-path.test.js). main.js calls it from the
// one IPC handler; preload.js is the only other part of the channel.
//
// Request: { kind: 'file' | 'folder', title?: string, types?: string[] }, nothing else. `types` are file name endings for
// a file window, shown first with all files as second choice (the package's resolver still checks the type). No start
// folder, no multiple selection. The answer is one path string or null.

const KINDS = ['file', 'folder'];
const MAX_TITLE = 200;
const MAX_TYPES = 20;
const TYPE = /^[A-Za-z0-9]{1,12}$/;

// The reason words are the ones the shell log may carry (KIT-382, F382-09): frame, origin, arguments.
function checkRequest(request) {
  if (request === null || typeof request !== 'object' || Array.isArray(request)) return false;
  const prototype = Object.getPrototypeOf(request);
  if (prototype !== Object.prototype && prototype !== null) return false;
  const keys = Object.keys(request);
  if (!keys.every((key) => key === 'kind' || key === 'title' || key === 'types')) return false;
  if (!KINDS.includes(request.kind)) return false;
  if ('title' in request && request.title !== undefined) {
    if (typeof request.title !== 'string' || request.title.length > MAX_TITLE) return false;
  }
  if ('types' in request && request.types !== undefined) {
    const types = request.types;
    if (request.kind !== 'file' || !Array.isArray(types) || types.length > MAX_TYPES) return false;
    if (!types.every((type) => typeof type === 'string' && TYPE.test(type))) return false;
  }
  return true;
}

// { senderUrl, isMainFrame, isOurWindow, origin, request } -> { ok: true } or { ok: false, reason }.
// senderUrl: the URL of the frame that sent the call, or null when there is no frame. isMainFrame: that frame is the
// window's top frame. isOurWindow: the sender is the application's own window. origin: the application's origin
// (http://127.0.0.1:<port>), or null before the port is chosen. The origin is compared exactly, never by prefix.
function checkPageSender({ senderUrl, isMainFrame, isOurWindow, origin }) {
  if (senderUrl === null || senderUrl === undefined || isMainFrame !== true || isOurWindow !== true) {
    return { ok: false, reason: 'frame' };
  }
  if (typeof origin !== 'string' || origin === '') return { ok: false, reason: 'origin' };
  let senderOrigin;
  try { senderOrigin = new URL(String(senderUrl)).origin; } catch (error) { return { ok: false, reason: 'origin' }; }
  if (senderOrigin !== origin) return { ok: false, reason: 'origin' };
  return { ok: true };
}

// The same, and the request of a file or folder window.
function checkChoosePathCall({ request, ...sender }) {
  const verdict = checkPageSender(sender);
  if (!verdict.ok) return verdict;
  if (!checkRequest(request)) return { ok: false, reason: 'arguments' };
  return { ok: true };
}

// The options of dialog.showOpenDialog: properties, title and, for a file window with known types, the two filters.
function dialogOptions(request) {
  const options = { properties: [request.kind === 'file' ? 'openFile' : 'openDirectory'] };
  if (typeof request.title === 'string' && request.title !== '') options.title = request.title;
  if (Array.isArray(request.types) && request.types.length > 0) {
    options.filters = [{ name: `Supported files (${request.types.map((type) => `.${type}`).join(', ')})`,
      extensions: [...request.types] }, { name: 'All files', extensions: ['*'] }];
  }
  return options;
}

module.exports = { checkChoosePathCall, checkPageSender, dialogOptions, KINDS, MAX_TITLE };
