'use strict';
// G6-08: which folder "Open results folder" opens. R writes the present project's folder to project-folder.json in this
// start's run folder (writeDesktopProjectFolder, R/utils_desktop_shell.R); the page is never asked for a path. Pure
// function: this file does not load electron (results-folder.test.js).

const fs = require('fs');
const path = require('path');

// { folder } when there is a folder to open; else { folder: null, missing } where `missing` is the recorded folder that
// is not there, or null when no project is open.
function readProjectFolder(runFolder) {
  const none = { folder: null, missing: null };
  let recorded;
  try { // also when there is no run folder yet
    recorded = JSON.parse(fs.readFileSync(path.join(runFolder, 'project-folder.json'), 'utf8')).projectDir;
  } catch (error) { return none; }
  if (typeof recorded !== 'string' || !path.isAbsolute(recorded)) return none;
  const folder = path.normalize(recorded); // Windows: the system takes backslashes
  try { if (fs.statSync(folder).isDirectory()) return { folder }; } catch (error) { /* not there */ }
  return { folder: null, missing: folder };
}

module.exports = { readProjectFolder };
