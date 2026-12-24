'use strict';
// The words of the shell's boxes and the decisions behind them (DRAFT wording; the owner sets the final text). Pure
// functions: this file does not load electron, so the built-in test runner can run it (messages.test.js).

// File names only: the system's box cuts a full path short; "Open the logs folder" leads there.
const logLines = (files) => files.map((file) => file.split(/[\\/]/).pop()).join('\n');

// G6-03: one box when R ends, or does not answer, before the first page. `kind`: 'stopped', 'timeout' or 'other'.
function startFailure(kind, detail, files) {
  const first = {
    stopped: 'its analysis engine stopped while loading. Close other programs and try again.',
    timeout: 'its analysis engine did not answer within 5 minutes. Close other programs and try again.',
  }[kind] || detail;
  return {
    title: 'MultiScholaR could not start',
    message: `MultiScholaR could not start: ${first}`,
    detail: `If it happens again, keep these two files from the logs folder to report the problem:\n${logLines(files)}`,
  };
}

// G6-03: R ends after the first page.
function engineStopped(files) {
  return {
    title: 'MultiScholaR stopped',
    message: 'The analysis engine stopped, so MultiScholaR has to close.',
    detail: 'Files already written to your project folder are still there. The open analysis cannot be continued: '
      + 'MultiScholaR starts empty. If you exported a session, you can load it again.\n\nIf this happens again, keep '
      + `these two files from the logs folder to report the problem:\n${logLines(files)}`,
  };
}

// G6-01: the page's process is gone, or it has not answered for 30 s.
const PAGE_STOPPED = {
  title: 'MultiScholaR stopped',
  message: 'The MultiScholaR page stopped working.',
  detail: 'Files already written to your project folder are still there. The open analysis cannot be continued: '
    + 'MultiScholaR starts empty. If you exported a session, you can load it again.',
};

const NOT_ANSWERING = {
  title: 'MultiScholaR is not answering',
  message: 'MultiScholaR is not answering. Drawing a large figure or table can take a while.',
  detail: 'If you close or restart it, the open analysis is lost. Files already written to your project folder stay there.',
};

// desktop-09: the launcher's reason when free memory was short (R/run_app.R, runPackagedTrialUnit), else null.
function lowMemory(reason) {
  const found = /([\d.]+) GiB of memory available, (\d+) GiB needed/.exec(String(reason || ''));
  if (!found) return null;
  return {
    title: 'Little free memory',
    message: `Only ${found[1]} GB of memory was free when MultiScholaR started; it needs ${found[2]} GB to run each step separately.`,
    detail: 'The analysis still works, but the memory a step uses is not released until you close MultiScholaR, and some '
      + 'diagnostics run only when you press Compute. To change this, close other programs, then close MultiScholaR and '
      + 'start it again.',
  };
}

const KEEP_OPEN = 'Keep MultiScholaR open';

// G1-36 (owner decision P-2): the question before the window closes, or null when nothing would be lost.
// state: { running: boolean, unsaved: [sentence, ...] }, or null when the page does not answer.
function closeQuestion(state) {
  if (state === null) {
    return {
      title: 'Close MultiScholaR?',
      message: 'MultiScholaR is not answering, so it cannot check whether a step is running or work is not exported.',
      detail: 'If you close it, the open analysis is lost. Files already written to your project folder stay there.',
      buttons: [KEEP_OPEN, 'Close MultiScholaR'],
    };
  }
  const unsaved = Array.isArray(state.unsaved) ? state.unsaved.filter((line) => typeof line === 'string') : [];
  if (!state.running && unsaved.length === 0) return null;
  const parts = [];
  if (state.running) {
    parts.push('If you close MultiScholaR now, the running step is stopped and its result is not saved.');
  }
  if (unsaved.length > 0) {
    parts.push(`MultiScholaR cannot reopen this analysis after it is closed. Not exported:\n${unsaved.join('\n')}`);
  }
  parts.push('Files already written to your project folder stay there.');
  return {
    title: 'Close MultiScholaR?',
    message: state.running ? 'A step is still running.' : 'Finished steps have not been exported.',
    detail: parts.join('\n\n'),
    buttons: [KEEP_OPEN, state.running ? 'Stop the step and close' : 'Close without exporting'],
  };
}

module.exports = { startFailure, engineStopped, lowMemory, closeQuestion, PAGE_STOPPED, NOT_ANSWERING };
