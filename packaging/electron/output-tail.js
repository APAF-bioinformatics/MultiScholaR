'use strict';
// Windows: the engine writes its output to its log file, not to a pipe. R 4.6.1 reads past the end of a pipe's name
// when it asks whether an output is a terminal, and now and then dies there (R_is_redirection_tty). This follows the
// file and hands over its whole lines. Pure: this file does not load electron (output-tail.test.js).
const fs = require('fs');

const EVERY_MS = 250;
const CHUNK = 65536;

// onLine(line) gets every whole line written after the file's present end. drain() reads what is there now; stop()
// drains once more and ends the watch. Lines are cut at the newline byte before they are decoded, so a UTF-8
// character written in two parts stays whole. The file is open only while it is read.
function followLines(file, onLine, everyMs = EVERY_MS) {
  let offset = 0;
  try { offset = fs.statSync(file).size; } catch (error) { /* not there yet */ }
  let rest = Buffer.alloc(0);

  function read() {
    let fd = null;
    const parts = [];
    try {
      fd = fs.openSync(file, 'r');
      const chunk = Buffer.alloc(CHUNK);
      let length = fs.readSync(fd, chunk, 0, CHUNK, offset);
      while (length > 0) {
        parts.push(Buffer.from(chunk.subarray(0, length)));
        offset += length;
        length = fs.readSync(fd, chunk, 0, CHUNK, offset);
      }
    } catch (error) { /* read again at the next beat */ } finally {
      if (fd !== null) fs.closeSync(fd);
    }
    return parts;
  }

  function drain() {
    const parts = read();
    if (parts.length === 0) return;
    rest = Buffer.concat([rest, ...parts]);
    let end = rest.indexOf(10);
    while (end !== -1) {
      const line = rest.toString('utf8', 0, end).replace(/\r$/, '');
      rest = rest.subarray(end + 1);
      onLine(line);
      end = rest.indexOf(10);
    }
  }

  const beat = setInterval(drain, everyMs);
  return {
    drain,
    stop() {
      clearInterval(beat);
      drain();
    },
  };
}

// The first of `files` that can be opened for appending, as { file, fd }, or null. `failed(file, error)` hears of each
// that cannot.
function openForAppend(files, failed) {
  for (const file of files) {
    try { return { file, fd: fs.openSync(file, 'a') }; } catch (error) { failed(file, error); }
  }
  return null;
}

module.exports = { followLines, openForAppend };
