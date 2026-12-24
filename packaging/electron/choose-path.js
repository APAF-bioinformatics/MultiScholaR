'use strict';
// KIT-382: the checks of one request from the page to open the system's file or folder dialog. Pure functions: this
// file does not load electron, so the built-in test runner can run it (choose-path.test.js). main.js calls it from the
// one IPC handler; preload.js is the only other part of the channel.
//
// Request: { kind: 'file' | 'folder', title?: string }, nothing else. No filters (the package's resolver checks the
// type), no start folder, no multiple selection. The answer is one path string or null.

const KINDS = ['file', 'folder'];
const MAX_TITLE = 200;

// The reason words are the ones the shell log may carry (KIT-382, F382-09): frame, origin, arguments.
function checkRequest(request) {
  if (request === null || typeof request !== 'object' || Array.isArray(request)) return false;
  const prototype = Object.getPrototypeOf(request);
  if (prototype !== Object.prototype && prototype !== null) return false;
  const keys = Object.keys(request);
  if (!keys.every((key) => key === 'kind' || key === 'title')) return false;
  if (!KINDS.includes(request.kind)) return false;
  if ('title' in request && request.title !== undefined) {
    if (typeof request.title !== 'string' || request.title.length > MAX_TITLE) return false;
  }
  return true;
}

// { senderUrl, isMainFrame, isOurWindow, origin, request } -> { ok: true } or { ok: false, reason }.
// senderUrl: the URL of the frame that sent the call, or null when there is no frame. isMainFrame: that frame is the
// window's top frame. isOurWindow: the sender is the application's own window. origin: the application's origin
// (http://127.0.0.1:<port>), or null before the port is chosen. The origin is compared exactly, never by prefix.
function checkChoosePathCall({ senderUrl, isMainFrame, isOurWindow, origin, request }) {
  if (senderUrl === null || senderUrl === undefined || isMainFrame !== true || isOurWindow !== true) {
    return { ok: false, reason: 'frame' };
  }
  if (typeof origin !== 'string' || origin === '') return { ok: false, reason: 'origin' };
  let senderOrigin;
  try { senderOrigin = new URL(String(senderUrl)).origin; } catch (error) { return { ok: false, reason: 'origin' }; }
  if (senderOrigin !== origin) return { ok: false, reason: 'origin' };
  if (!checkRequest(request)) return { ok: false, reason: 'arguments' };
  return { ok: true };
}

// The options of dialog.showOpenDialog: properties and title only.
function dialogOptions(request) {
  const options = { properties: [request.kind === 'file' ? 'openFile' : 'openDirectory'] };
  if (typeof request.title === 'string' && request.title !== '') options.title = request.title;
  return options;
}

module.exports = { checkChoosePathCall, dialogOptions, KINDS, MAX_TITLE };
