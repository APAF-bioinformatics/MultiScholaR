'use strict';
// R stops at start-up ("'R_TempDir' contains space") when its temporary folder's path holds a space. R takes the first
// existing folder of TMPDIR, TMP and TEMP, else /tmp; on Windows it first asks for that folder's short (8.3) name, which
// a disk can have switched off, so a user name with a space can stop R. This file does not load electron, so node can
// test it (temp-folder.test.js).

const { spawnSync } = require('child_process');
const fs = require('fs');
const os = require('os');
const path = require('path');

const NAMES = ['TMPDIR', 'TMP', 'TEMP'];

const spaced = (value) => /\s/.test(value);

function isFolder(folder) {
  try { return fs.statSync(folder).isDirectory(); } catch (error) { return false; }
}

// The short name Windows gives the folder; the long name where it has none.
function shortName(folder) {
  const found = spawnSync('cmd.exe', ['/d', '/s', '/c', `"for %I in ("${folder}") do @echo %~sI"`],
    { windowsVerbatimArguments: true, windowsHide: true, encoding: 'utf8', timeout: 10000 });
  return found.status === 0 && found.stdout.trim() ? found.stdout.trim() : folder;
}

// A new folder under ProgramData that only this user can open.
function privateFolder(parent) {
  if (spaced(parent)) throw new Error(`${parent} has a space too`);
  const folder = fs.mkdtempSync(path.join(parent, 'MultiScholaR-temp-'));
  const user = `${process.env.USERDOMAIN || os.hostname()}\\${os.userInfo().username}`;
  const granted = spawnSync('icacls.exe', [folder, '/inheritance:r', '/grant:r', `${user}:(OI)(CI)F`],
    { windowsHide: true, timeout: 30000 });
  if (granted.status !== 0) {
    fs.rmSync(folder, { recursive: true, force: true });
    throw new Error('its access rights could not be set');
  }
  return folder;
}

// Changes env so that R can start. Returns the folder made for it (to remove on quit), else null; throws, in words for
// the start-up dialog, where no folder without a space can be had.
function spaceFreeTemp(env, isWindows) {
  const keys = NAMES.map((name) => Object.keys(env).find((key) => (isWindows ? key.toUpperCase() : key) === name))
    .filter((key) => key !== undefined);
  const used = keys.find((key) => env[key] && isFolder(env[key]));
  if (used === undefined || !spaced(env[used])) return null;
  if (!isWindows) {
    for (const key of keys) if (spaced(env[key])) delete env[key];
    return null;
  }
  const current = env[used];
  if (!spaced(shortName(current))) return null;
  try {
    env.TMPDIR = privateFolder(env.ProgramData || env.PROGRAMDATA || 'C:\\ProgramData');
  } catch (error) {
    throw new Error(`The temporary folder ${current} has a space in its name, and no other folder could be made `
      + `(${error.message}). Set the TEMP and TMP environment variables to a folder without spaces, then start `
      + 'MultiScholaR again.');
  }
  return env.TMPDIR;
}

module.exports = { spaceFreeTemp };
