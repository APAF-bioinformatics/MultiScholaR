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

const account = () => `${process.env.USERDOMAIN || os.hostname()}\\${os.userInfo().username}`;

const PREFIX = 'MultiScholaR-temp-';

const pause = (ms) => Atomics.wait(new Int32Array(new SharedArrayBuffer(4)), 0, 0, ms);

// Removes a folder without ever following a link or junction, at the top or inside; a path that is itself a link is
// left alone. On Windows the application's fs.rmSync follows junctions, so cmd's rd does it: the folder's name reaches
// cmd only through a variable, which cmd does not read again. A few short tries, for a file another program (a virus
// scanner, R just ending) still has open.
function removeFolder(folder) {
  try {
    if (fs.lstatSync(folder).isSymbolicLink()) return;
    if (process.platform !== 'win32') {
      fs.rmSync(folder, { recursive: true, force: true });
      return;
    }
    const cmd = path.join(process.env.SystemRoot || 'C:\\Windows', 'System32', 'cmd.exe');
    for (let attempt = 0; attempt < 5 && fs.existsSync(folder); attempt += 1) {
      if (attempt > 0) pause(200);
      spawnSync(cmd, ['/d', '/v:off', '/s', '/c', '"rd /s /q "%MSR_REMOVE_FOLDER%""'], { windowsVerbatimArguments: true,
        windowsHide: true, timeout: 30000, env: { ...process.env, MSR_REMOVE_FOLDER: folder } });
    }
  } catch (error) { /* not there, or in use: it stays */ }
}

// A new folder under ProgramData. It first inherits ProgramData's rights (other users may read and add files); icacls
// then leaves this user alone, before R puts anything in it.
function privateFolder(parent) {
  if (spaced(parent)) throw new Error(`${parent} has a space too`);
  const folder = fs.mkdtempSync(path.join(parent, PREFIX));
  const granted = spawnSync('icacls.exe', [folder, '/inheritance:r', '/grant:r', `${account()}:(OI)(CI)F`],
    { windowsHide: true, timeout: 30000 });
  if (granted.status !== 0) {
    removeFolder(folder);
    throw new Error('its access rights could not be set');
  }
  return folder;
}

// Changes env so that R can start. Each start removes only the folder it made itself: what an application that was
// killed left stays (other users can plant entries in ProgramData, so nothing there is removed by its name).
// Returns the folder made for it (to remove on quit), else null; throws, in words for
// the start-up dialog, where no folder without a space can be had.
function spaceFreeTemp(env, isWindows) {
  const programData = env.ProgramData || env.PROGRAMDATA || 'C:\\ProgramData';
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
    env.TMPDIR = privateFolder(programData);
  } catch (error) {
    throw new Error(`The temporary folder ${current} has a space in its name, and no other folder could be made `
      + `(${error.message}). Set the TEMP and TMP environment variables to a folder without spaces, then start `
      + 'MultiScholaR again.');
  }
  return env.TMPDIR;
}

module.exports = { spaceFreeTemp, removeFolder };
