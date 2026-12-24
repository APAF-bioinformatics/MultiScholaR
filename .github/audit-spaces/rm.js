const T = require(process.cwd() + '/packaging/electron/temp-folder'); const fs = require('fs'), p = require('path'), cp = require('child_process');
const E = !!process.versions.electron, tag = E ? 'e' : 'n', say = (...a) => console.log('AUDIT R', E ? 'electron' : 'node', process.versions.node, ...a);
const PD = 'C:\\ProgramData', env = { ...process.env }; delete env.TMPDIR; env.TEMP = env.TMP = 'C:\\ux no short name\\a  Temp'; fs.mkdirSync(env.TEMP, { recursive: true });
const start = () => { delete env.TMPDIR; return T.spaceFreeTemp(env, true); };
const victim = (n) => { const v = `C:\\victims\\${tag}-${n}`; fs.mkdirSync(v + '\\sub', { recursive: true }); fs.writeFileSync(v + '\\keep.txt', 'k'); fs.writeFileSync(v + '\\sub\\deep.txt', 'k'); return v; };
const ok = (v) => fs.existsSync(v + '\\keep.txt') && fs.existsSync(v + '\\sub\\deep.txt'); const state = (v) => ok(v) ? 'target whole' : 'TARGET FILES DELETED';
const sleep = (ms) => Atomics.wait(new Int32Array(new SharedArrayBuffer(4)), 0, 0, ms);
const other = (cmd) => { fs.writeFileSync('C:\\auditout\\cmd.txt', cmd); const r = cp.spawnSync('pwsh', ['-NoProfile', '-NonInteractive', '-File', 'C:\\auditout\\as-other.ps1'], { encoding: 'utf8', timeout: 60000 }); return (r.stdout + r.stderr).trim(); };
const time = (f) => { const t = Date.now(); f(); return Date.now() - t; };
// 1 the start: old and new name patterns planted by the other user
const hash = require('crypto').createHash('sha256').update(`${process.env.USERDOMAIN || require('os').hostname()}\\${require('os').userInfo().username}`.toLowerCase()).digest('hex').slice(0, 8);
let v = victim('start'); other(`mklink /J ${PD}\\MultiScholaR-temp-${hash}-${tag}1 ${v} & mklink /J ${PD}\\MultiScholaR-temp-${tag}bcdef ${v} & mkdir ${PD}\\MultiScholaR-temp-${tag}in & mklink /J ${PD}\\MultiScholaR-temp-${tag}in\\j ${v}`);
const b4 = fs.readdirSync(PD).filter((n) => /^MultiScholaR/.test(n)).length; const made = start(); say('start with planted entries:', state(v), '| entries before', b4, 'after', fs.readdirSync(PD).filter((n) => /^MultiScholaR/.test(n)).length, '| made', made);
// 2 who can touch the made folder
fs.writeFileSync(made + '\\x.txt', 's'); say('other user on the made folder:', other(`dir ${made} & type ${made}\\x.txt & move ${made} ${made}m & rd /s /q ${made} & mkdir ${made}\\y & mklink /J ${made}\\j C:\\victims`).replace(/\s+/g, ' '));
say('still there', fs.existsSync(made + '\\x.txt'), '| rights', cp.spawnSync('icacls.exe', [made], { encoding: 'utf8' }).stdout.replace(/\s+/g, ' ')); T.removeFolder(made); say('own removal, left', fs.existsSync(made));
// 3 links inside; the folder itself a link
for (const [name, plant] of Object.entries({ junction: (d, t) => fs.symlinkSync(t, d + '\\j', 'junction'), 'nested junction': (d, t) => { fs.mkdirSync(d + '\\a\\b', { recursive: true }); fs.symlinkSync(t, d + '\\a\\b\\j', 'junction'); },
  'directory symlink': (d, t) => fs.symlinkSync(t, d + '\\j', 'dir'), 'file symlink': (d, t) => fs.symlinkSync(t + '\\keep.txt', d + '\\f', 'file'), 'read-only file': (d) => { fs.writeFileSync(d + '\\ro', 'x'); fs.chmodSync(d + '\\ro', 0o444); } })) {
  v = victim('l-' + name.replace(/ /g, '')); const d = fs.mkdtempSync('C:\\w-'); plant(d, v); T.removeFolder(d); say(name, 'inside:', state(v), '| removed', !fs.existsSync(d)); }
for (const kind of ['junction', 'dir']) { v = victim('t-' + kind); const d = `C:\\top-${tag}-${kind}`; fs.symlinkSync(v, d, kind); T.removeFolder(d); say('the folder is itself a', kind + ':', state(v)); }
// 4 names
fs.mkdirSync('C:\\names-' + tag); const root = 'C:\\names-' + tag;
for (const n of ['%TEMP%', '%MSR_REMOVE_FOLDER%', 'a%b', '!x!', 'a^b', 'a^', 'a&echo x>C%canary', 'a & rd', "it's", 'a  b', ' lead', 'a,b;c=d', '(1)', '@x', 'd\u00e0ta \u65e5\u672c', '-q', 'a`$(b)', '~1', '%~dp0', '*x'.replace('*', '+')]) {
  const d = p.join(root, n); fs.mkdirSync(p.join(d, 's'), { recursive: true }); fs.writeFileSync(p.join(d, 's', 'f'), 'x'); fs.writeFileSync(p.join(root, 'beside'), 'k'); const ms = time(() => T.removeFolder(d));
  if (fs.existsSync(d) || !fs.existsSync(p.join(root, 'beside'))) say('NAME', JSON.stringify(n), 'removed', !fs.existsSync(d), 'neighbour', fs.existsSync(p.join(root, 'beside')), 'ms', ms); }
say('names tried 20; left in the parent:', fs.readdirSync(root).join(' | '));
// 5 long paths: a folder with a deep tree, and one with a long own path
for (const deep of [6, 12]) { const d = `C:\\long-${tag}-${deep}`; const q = p.join(d, ...Array(deep).fill('n'.repeat(40))); fs.mkdirSync(q, { recursive: true }); fs.writeFileSync(p.join(q, 'f.txt'), 'x'); const ms = time(() => T.removeFolder(d)); say('deepest path', p.join(q, 'f.txt').length, 'characters: removed', !fs.existsSync(d), 'ms', ms); }
// 6 in use: a process with its working folder inside (a running step); a file held open 0.5 s and 5 s
{ const d = fs.mkdtempSync('C:\\u-'); fs.mkdirSync(d + '\\Rtmp\\msr-x', { recursive: true }); fs.writeFileSync(d + '\\Rtmp\\table.tsv', 'x'); const h = cp.spawn('cmd.exe', ['/c', 'ping -n 30 127.0.0.1 > nul'], { cwd: d + '\\Rtmp\\msr-x', stdio: 'ignore' }); sleep(500);
  const ms = time(() => T.removeFolder(d)); say('a step still runs in it: ms', ms, 'left', fs.existsSync(d) ? fs.readdirSync(d, { recursive: true }).join(' ') : 'nothing'); cp.spawnSync('taskkill', ['/pid', String(h.pid), '/T', '/F']); }
for (const s of [0.5, 5]) { const d = fs.mkdtempSync('C:\\h-'); fs.writeFileSync(d + '\\o', 'x'); fs.rmSync('C:\\auditout\\held', { force: true }); cp.spawn('pwsh', ['-NoProfile', '-Command', `$f=[IO.File]::Open('${d}\\o','Open','ReadWrite','None');Set-Content C:\\auditout\\held 1;Start-Sleep ${s};$f.Close()`], { stdio: 'ignore' }); while (!fs.existsSync('C:\\auditout\\held')) sleep(50); const ms = time(() => T.removeFolder(d)); say('file held', s, 's: ms', ms, 'left', fs.existsSync(d)); }
// 7 during the removal: a subfolder swaps between a folder and a junction
{ const race = `const fs=require('fs');const d=process.argv[1],t=process.argv[2];for(;;){try{fs.mkdirSync(d)}catch(e){}try{fs.writeFileSync(d+'\\\\z','')}catch(e){}try{fs.unlinkSync(d+'\\\\z')}catch(e){}try{fs.rmdirSync(d)}catch(e){}try{fs.symlinkSync(t,d,'junction')}catch(e){}try{fs.rmdirSync(d)}catch(e){}try{fs.unlinkSync(d)}catch(e){}}`;
  v = victim('race'); let lost = 0, n = 0; const t0 = Date.now(); while (Date.now() - t0 < 120000) { const d = `C:\\race-${tag}-${n % 4}`; fs.mkdirSync(d, { recursive: true }); const ks = ['a', 'b', 'c'].map((x) => cp.spawn(process.execPath, ['-e', race, `${d}\\${x}`, v], { stdio: 'ignore' })); sleep(250);
    for (let i = 0; i < 25; i += 1) { fs.mkdirSync(d, { recursive: true }); T.removeFolder(d); if (!ok(v)) { lost += 1; victim('race'); } n += 1; } ks.forEach((k) => k.kill()); sleep(50); }
  say('swapped during the removal:', n, 'removals, target files deleted in', lost); }
// 8 the time between creation and closing of the rights: the other user watches ProgramData and plants inside
{ fs.writeFileSync('C:\\auditout\\w.js', `const fs=require('fs');const P='C:\\\\ProgramData';const seen=new Set(fs.readdirSync(P));const end=Date.now()+25000;let got=0,all=0;fs.writeFileSync('C:\\\\auditout\\\\ready${tag}','');while(Date.now()<end){for(const n of fs.readdirSync(P)){if(seen.has(n)||!n.startsWith('MultiScholaR-temp-'))continue;seen.add(n);all++;try{fs.mkdirSync(P+'\\\\'+n+'\\\\planted');fs.symlinkSync('C:\\\\victims','C:\\\\ProgramData\\\\'+n+'\\\\planted\\\\j','junction');got++}catch(e){}}}
    let later=0;for(const n of fs.readdirSync(P))try{fs.writeFileSync(P+'\\\\'+n+'\\\\planted\\\\later.txt','x');later++}catch(e){};console.log('seen',all,'planted in',got,'can still write into its own planted folder in',later)`);
  const w = cp.spawn('pwsh', ['-NoProfile', '-NonInteractive', '-File', 'C:\\auditout\\as-other.ps1', 'watch'], { stdio: 'inherit' }); fs.writeFileSync('C:\\auditout\\watch.txt', `"${process.env.AUDIT_NODE}" C:\\auditout\\w.js`); let i = 0; while (!fs.existsSync('C:\\auditout\\ready' + tag) && i++ < 200) sleep(100);
  const list = []; for (let k = 0; k < 20; k += 1) { list.push(start()); sleep(100); } const inside = list.filter((d) => fs.readdirSync(d).length); say('20 starts with the other user watching: folders that held something of theirs', inside.length); sleep(24000); sleep(4000);
  say('the watcher:', fs.existsSync('C:\\auditout\\o.txt') ? fs.readFileSync('C:\\auditout\\o.txt', 'utf8').trim() : 'no output'); if (inside[0]) say('rights of the planted folder', cp.spawnSync('icacls.exe', [inside[0] + '\\planted'], { encoding: 'utf8' }).stdout.replace(/\s+/g, ' ')); list.forEach((d) => T.removeFolder(d)); say('left after removal', list.filter((d) => fs.existsSync(d)).length); }
