'use strict';
// G1-41 in the INSTALLED application: a finished project, "Start another project", a second finished project of the same
// label in another folder, a third left unexported, a fourth of another omic; earlier folders are hashed throughout.
const crypto = require('crypto');
const fs = require('fs');
const path = require('path');
const L = require('./lib');
const F = require('./flow');
const { sleep, log, shot } = L;

const P = (n) => path.join(L.WORK, 'projects', n);
function hashes(dir, out = {}) {
  if (!fs.existsSync(dir)) return out;
  for (const e of fs.readdirSync(dir, { withFileTypes: true })) {
    const p = path.join(dir, e.name);
    if (e.isDirectory()) hashes(p, out);
    else {
      try { out[path.relative(L.WORK, p)] = crypto.createHash('sha256').update(fs.readFileSync(p)).digest('hex'); } catch (er) { out[path.relative(L.WORK, p)] = `unreadable ${er.code}`; }
    }
  }
  return out;
}
let failures = 0;
function check(ok, what) { log(ok ? 'CHECK ok' : 'CHECK FAILED', what); if (!ok) failures += 1; }
function same(before, dir, what) {
  const after = hashes(dir);
  const names = new Set([...Object.keys(before), ...Object.keys(after)]);
  const changed = [...names].filter((n) => before[n] !== after[n]);
  check(changed.length === 0, `${what}: ${Object.keys(before).length} files, changed ${JSON.stringify(changed.slice(0, 10))}`);
}
function daTables(dir) {
  const found = {};
  for (const name of Object.keys(hashes(dir)).filter((n) => /[\\/]de_[^\\/]*\.tsv$/.test(n))) {
    found[path.basename(name)] = fs.readFileSync(path.join(L.WORK, name), 'utf8');
  }
  return found;
}
const events = (name) => L.shellEvents().filter((e) => e.event === name).length;
const enginePids = () => L.rProcs().filter((p) => /entry\.R/.test(p.cmd)).map((p) => p.pid).sort();

async function full(page, dir) {
  await F.home(page);
  await F.setup(page, 'evidence', dir);
  F.uniprotCache(dir, 'evidence');
  await F.importData(page, F.small);
  await F.design(page);
  await F.qc(page);
  await F.norm(page);
  await F.da(page);
  await F.report(page, 'evidence');
}

async function startAnother(page, label, picture) {
  const pids = enginePids();
  await page.click('.sidebar-menu a[data-value="home"]');
  await page.eval(`(()=>{window.msrOldPage=true;sessionStorage.removeItem('msrBox');new MutationObserver(()=>{if(document.getElementById('msr-disconnect-box'))sessionStorage.setItem('msrBox','shown');}).observe(document.body,{childList:true});})()`);
  await page.idle(8000, 600000);
  await page.testid('btn-start-analysis');
  try {
    await page.waitFor(`(document.getElementById('shiny-modal')||{textContent:''}).textContent.indexOf('The project ${label} is open')>=0`, 600000, 'the question');
  } catch (e) {
    log('no question', await page.eval("JSON.stringify({busy:document.documentElement.classList.contains('shiny-busy'),connected:Shiny.shinyapp.isConnected(),modal:(document.getElementById('shiny-modal')||{textContent:'none'}).textContent.slice(0,400),notes:Array.from(document.querySelectorAll('.shiny-notification')).map(n=>n.innerText.slice(0,200)),value:Shiny.shinyapp.$inputValues['start_analysis:shiny.action'],keys:Object.keys(Shiny.shinyapp.$inputValues).filter(k=>/start/.test(k))})"));
    throw e;
  }
  await sleep(1000);
  shot(`${picture}-question`);
  await page.notes(`${picture} question`);
  // The first button: the window closes, the project stays.
  await page.eval(`document.querySelector('#shiny-modal [data-dismiss=modal]').click()`);
  await sleep(2000);
  check(await page.eval("window.msrOldPage===true && !document.getElementById('shiny-modal') && document.querySelectorAll('#dynamic_tabs .tab-pane').length>0"), `${picture}: "Go on with" keeps the project open`);
  await page.testid('btn-start-analysis');
  await page.waitFor(`(document.getElementById('shiny-modal')||{textContent:''}).textContent.indexOf('The project ${label} is open')>=0`, 600000, 'the question again');
  await sleep(1000);
  await page.eval(`document.querySelector('[data-testid="btn-start-other-project"]').click()`);
  await page.waitFor("!window.msrOldPage && window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected() && document.getElementById('proteomics_box') && document.getElementById('log_terminal_ui') && document.getElementById('log_terminal_ui').children.length>0", 180000, 'the fresh Home page');
  await sleep(8000);
  shot(`${picture}-fresh`);
  check(await page.eval("sessionStorage.getItem('msrBox')===null && !document.getElementById('msr-disconnect-box')"), `${picture}: no lost-connection text`);
  check(await page.eval("document.querySelectorAll('.omic-selection-box.selected').length===0 && document.querySelectorAll('#dynamic_tabs .tab-pane').length===0"), `${picture}: fresh page, nothing selected, no omic pages`);
  check(JSON.stringify(enginePids()) === JSON.stringify(pids) && pids.length > 0, `${picture}: same application R process ${pids} -> ${enginePids()}`);
  check(events('r-exited') === 0 && events('window-closed') === 0, `${picture}: the shell did not take the reload for an end`);
  check(events('close-question') === 0, `${picture}: no close question on reload`);
  log('R processes', L.rProcs().map((p) => ({ pid: p.pid, cmd: p.cmd.slice(-80) })));
}

L.scenario('second', async () => {
  const { page } = await L.start();
  await full(page, P('one'));
  const one = hashes(P('one'));
  check(Object.keys(daTables(P('one'))).length > 0, 'first project has differential abundance tables');
  await startAnother(page, 'evidence', 'after-first');
  same(one, P('one'), 'first project after Start another project');
  await F.home(page);
  await F.setup(page, 'evidence', P('two'));
  F.uniprotCache(P('two'), 'evidence');
  await F.importData(page, F.small);
  await F.design(page);
  same(one, P('one'), 'first project after the second has its own import and design');
  check(fs.existsSync(path.join(P('two'), 'evidence', 'results', 'proteomics')), 'the second project of the same label has its own folder');
  const two = hashes(P('two'));
  await startAnother(page, 'evidence', 'after-second');
  await F.home(page);
  await F.setup(page, 'third', P('three'));
  F.uniprotCache(P('three'), 'third');
  await F.importData(page, F.small);
  await startAnother(page, 'third', 'after-unexported');
  await page.testid('tile-lipidomics');
  await page.testid('btn-start-analysis');
  fs.mkdirSync(P('four'), { recursive: true });
  await page.set('experiment_label', 'fats');
  await page.set('project_dir', P('four').replace(/\\/g, '/'));
  await page.testid('btn-confirm-setup');
  await page.waitFor("document.querySelector('[data-testid=\"lipid-tab-import\"]')", 90000, 'the lipidomics page');
  await page.idle(3000);
  shot('fourth-lipidomics');
  check(fs.existsSync(path.join(P('four'), 'fats', 'results', 'lipidomics')), 'fourth project has its own lipidomics folder');
  same(one, P('one'), 'first project at the end');
  same(two, P('two'), 'second project at the end');
  L.closeWindow();
  await sleep(8000);
  shot('after-close-button');
  L.logEvents('after close');
  check(events('close-question') <= 1, `close asked at most once (${events('close-question')})`);
  await L.stop();
  check(failures === 0, `${failures} failed checks`);
  fs.writeFileSync(path.join(L.OUT, failures ? 'FAILED' : 'DONE'), `${failures}\n`);
}, 41);
