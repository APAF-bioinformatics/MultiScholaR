'use strict';
// The words of the shell's boxes and the decisions behind them (DRAFT wording; the owner sets the final text). Pure
// functions: this file does not load electron, so the built-in test runner can run it (messages.test.js).

// File names only: the system's box cuts a full path short; "Open the logs folder" leads there.
const logLines = (files) => files.map((file) => file.split(/[\\/]/).pop()).join('\n');

// P-7: where a problem is reported. `report` is inst/report-problem.json, the one place for the addresses; while its
// e-mail address is empty nothing about e-mail is shown. Without the file (no address) only the two logs are named.
function reportText(report, files) {
  if (!report.issues) {
    return `The two log files:\n${logLines(files)}\nLogs can hold sample names and file paths.`;
  }
  return `To report a problem, open an issue at ${report.issues} and attach these two files from the logs folder:\n${
    logLines(files)}\nLogs can hold sample names and file paths, and the issue page is public: anyone can read what you attach.${
    report.email ? ` You can also send them by e-mail to ${report.email}.` : ''}`;
}

// G6-10: Help > Report a problem.
function reportBox(report, files) {
  return { title: 'Report a problem', message: 'Report a problem', detail: reportText(report, files) };
}

// G6-03: one box when R ends, or does not answer, before the first page. `kind`: 'stopped', 'timeout' or 'other'.
function startFailure(kind, detail, files, report) {
  const first = {
    stopped: 'its analysis engine stopped while loading. Close other programs and try again.',
    timeout: 'its analysis engine did not answer within 5 minutes. Close other programs and try again.',
  }[kind] || detail;
  return {
    title: 'MultiScholaR could not start',
    message: `MultiScholaR could not start: ${first}`,
    detail: `If it happens again, keep the two files named below.\n${reportText(report, files)}`,
  };
}

// What is true after a stop, in the words of the page's own banner (disconnectNoticeText).
const STOPPED = 'Result files already written are in your project folder, but the open analysis cannot be continued: '
  + 'MultiScholaR starts empty. If you exported a session on the Normalisation tab, you can load it with "Load Filtered '
  + 'Session" on the Differential expression tab (Differential abundance for lipids and metabolites). If you saved a DIA '
  + 'peptide checkpoint, you can open it on the Proteomics page with "Open peptide checkpoint".';

// G6-03: R ends after the first page.
function engineStopped(files, report) {
  return {
    title: 'MultiScholaR stopped',
    message: 'The analysis engine stopped, so MultiScholaR has to close.',
    detail: `${STOPPED}\n\nIf this happens again, keep the two files named below.\n${reportText(report, files)}`,
  };
}

// G6-01: the page's process is gone, or it has not answered for 30 s.
const PAGE_STOPPED = {
  title: 'MultiScholaR stopped',
  message: 'The MultiScholaR page stopped working.',
  detail: STOPPED,
};

// `state`: what the page last gave (PAGE_STATE in main.js), or null when it never answered.
function notAnswering(state) {
  const kept = 'Files already written to your project folder stay there.';
  const unsaved = state && Array.isArray(state.unsaved) ? state.unsaved.filter((line) => typeof line === 'string') : null;
  let lost = `If you close or restart MultiScholaR, an analysis that is open is lost. ${kept}`;
  if (unsaved && unsaved.length > 0) {
    lost = `Not exported:\n${unsaved.join('\n')}\n\nIf you close or restart MultiScholaR, this work is lost. ${kept}`;
  } else if (unsaved) {
    lost = 'When MultiScholaR last answered, no finished step was waiting to be exported. If you close or restart it, '
      + `anything typed and not saved is lost. ${kept}`;
  }
  // An export does not keep a differential analysis run after it; one run before it comes back with the session. The
  // sentence holds for both, and where nothing was exported: the shell cannot tell them apart.
  if (unsaved && state.analysed) {
    lost += '\n\nA differential analysis has been run. Work done since your last session export is lost, including a '
      + 'differential analysis run after it.';
  }
  return {
    title: 'MultiScholaR is not answering',
    message: 'MultiScholaR is not answering. Drawing a large figure or table can take a while.',
    detail: lost,
  };
}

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
// state: { running: boolean, unsaved: [sentence, ...], analysed: boolean }, or null when the page does not answer.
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
  parts.push('Files already written to your project folder stay there.' + (state.analysed
    ? ' A differential analysis writes its result files there, but its settings are added to the study parameters record '
      + 'only when you press "Save Workflow Arguments" on the summary tab.' : ''));
  return {
    title: 'Close MultiScholaR?',
    message: state.running ? 'A step is still running.' : 'Finished steps have not been exported.',
    detail: parts.join('\n\n'),
    buttons: [KEEP_OPEN, state.running ? 'Stop the step and close' : 'Close without exporting'],
  };
}

// A question that had to wait for another box is asked about the state as it is when it can be shown. `open` gives the
// box that is on screen (or null), `read` the page's state. Resolves with null when the open box offers closing itself.
async function stateWhenFree(open, read) {
  for (;;) {
    while (open()) {
      if (open().kind === 'hang') return { dropped: true };
      await open().done;
    }
    const state = await read();
    if (!open()) return { state };
  }
}

// G6-08: "Open results folder" without a folder to open, and a folder the system would not open.
function noResultsFolder({ missing }) {
  if (!missing) {
    return { title: 'No results folder yet', message: 'No project is open yet. Start an analysis on the Home page first.' };
  }
  return {
    title: 'Results folder not found',
    message: 'The project folder is not there any more.',
    detail: `${missing}\n\nIt may have been moved or deleted, or its drive is not connected.`,
  };
}

function resultsFolderNotOpened(folder, reason) {
  return {
    title: 'Results folder not opened',
    message: 'The folder could not be opened. You can open it yourself in your file manager.',
    detail: `${folder}\n\n${reason}`,
  };
}

// G6-10: Help > How to cite. The citation is the package's own (inst/CITATION), as R reports it.
function citeBox(citation) {
  return {
    title: 'How to cite MultiScholaR',
    message: 'How to cite MultiScholaR',
    detail: citation || 'The citation is not known yet. Try again when MultiScholaR has finished starting.',
  };
}

// G6-10: Help > About. `facts`: release, built (ISO date or none), project ({ folder, missing }), newProjects (the folder
// a new project is suggested in, or none), logs, launcher, memoryEnforced, citation, technical (lines).
function aboutBox(facts) {
  let project = `No project is open.${facts.newProjects ? ` New projects are suggested in ${facts.newProjects}` : ''}`;
  if (facts.project.folder) project = `This project is in ${facts.project.folder}`;
  else if (facts.project.missing) project = `This project's folder is not there any more: ${facts.project.missing}`;
  const steps = { systemd: 'run separately from the application', process: 'run separately from the application',
    'in-process': 'run inside the application' }[facts.launcher] || 'not known yet';
  const detail = [
    ...(facts.built ? [`Built: ${String(facts.built).slice(0, 10)}`] : []),
    'Licence: GNU Lesser General Public License, version 3 or later (LGPL-3.0-or-later)',
    '',
    `Project folder: ${project}`,
    `Log folder: ${facts.logs}`,
    `Analysis steps: ${steps}`,
    // DRAFT wording (KIT-431). The state decides, not the operating system.
    `Memory limit: ${facts.memoryEnforced ? 'enforced by the system'
      : 'applied when steps are planned, not enforced by the system'}`,
    '',
    'How to cite:',
    citeBox(facts.citation).detail,
    '',
    'Technical details',
    ...facts.technical,
  ];
  return { title: 'About MultiScholaR', message: `MultiScholaR ${facts.release}`, detail: detail.join('\n') };
}

// G6-03: the notice when steps run inside the application for a reason other than little memory.
const IN_PROCESS_NOTICE = 'MultiScholaR could not run the analysis steps separately on this computer, so they run inside '
  + 'the application. The analysis still works, but the memory a step uses is not released until you close MultiScholaR, '
  + 'and some diagnostics run only when you press Compute. Help > About MultiScholaR gives the reason.';

// D5: dark or light before the page is there: the user's choice (the page's cookie) else the computer's setting.
function darkTheme(chosen, systemDark) {
  if (chosen === 'true') return true;
  if (chosen === 'false') return false;
  return systemDark;
}

module.exports = { stateWhenFree, startFailure, engineStopped, lowMemory, closeQuestion, PAGE_STOPPED, notAnswering,
  IN_PROCESS_NOTICE, reportText, reportBox, darkTheme, noResultsFolder, resultsFolderNotOpened, citeBox, aboutBox };
