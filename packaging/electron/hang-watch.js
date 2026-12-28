'use strict';
// G6-01: a page that stops answering is noticed by asking it something small every 5 s. Chromium's own 'unresponsive'
// needs input and was not raised in the runs. A page that does not answer is not yet a hung page: it also waits while a
// window asks the user something, the computer sleeps or a step runs. Then there is no box, and the wait starts again.
// Pure: this file does not load electron (hang-watch.test.js).

const BEAT_MS = 5000;
const HANG_AFTER_MS = 30000;
const LATE_MS = 10000; // a timer this late means the computer slept

// ask(): a promise of the page's state. held(): a promise of why silence is expected now, or null. show(state, signal):
// the box, with the last state the page gave (null: none yet); a promise that resolves true when the application is
// ending. The signal closes the box when the page answers after all.
function watchHang({ ask, held, show, now = Date.now }) {
  let waiting = null;
  let last = null;
  let ended = false;

  function arm(asked) {
    clearTimeout(asked.timer);
    asked.since = now();
    asked.timer = setTimeout(() => check(asked), HANG_AFTER_MS);
  }

  async function check(asked) {
    if (waiting !== asked || ended) return;
    const since = asked.since;
    if (now() - since > HANG_AFTER_MS + LATE_MS) { arm(asked); return; }
    const reason = await held();
    if (waiting !== asked || ended || asked.since !== since) return;
    if (reason) { arm(asked); return; }
    const box = new AbortController();
    asked.box = box;
    if (await show(last, box.signal)) { ended = true; return; }
    if (waiting === asked && !box.signal.aborted) arm(asked); // "Wait"
  }

  const beat = setInterval(() => {
    if (waiting || ended) return;
    const asked = { box: null, timer: null, since: 0 };
    waiting = asked;
    arm(asked);
    const done = () => {
      clearTimeout(asked.timer);
      if (asked.box) asked.box.abort();
      if (waiting === asked) waiting = null;
    };
    ask().then((state) => { last = state; done(); }, done);
  }, BEAT_MS);

  return {
    // The computer woke, or a window that stopped the page was closed: the wait starts again and a box goes.
    rested() {
      if (!waiting || ended) return;
      if (waiting.box) waiting.box.abort();
      waiting.box = null;
      arm(waiting);
    },
    stop() {
      clearInterval(beat);
      if (waiting) clearTimeout(waiting.timer);
      waiting = null;
      ended = true;
    },
  };
}

module.exports = { watchHang, BEAT_MS, HANG_AFTER_MS };
