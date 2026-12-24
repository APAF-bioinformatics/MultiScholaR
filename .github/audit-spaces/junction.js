// Which planted item makes the sweep delete outside its folder? One victim folder for each case.
const T = require(process.cwd() + '/packaging/electron/temp-folder'); const fs = require('fs'), p = require('path'), cp = require('child_process');
const say = (...a) => console.log('AUDIT J', process.versions.electron ? 'electron' : 'node', process.versions.node, ...a);
const PD = 'C:\\ProgramData', tag = process.versions.electron ? 'e' : 'n';
const env = { ...process.env }; delete env.TMPDIR; env.TEMP = env.TMP = 'C:\\ux no short name\\a  Temp'; fs.mkdirSync(env.TEMP, { recursive: true });
const start = () => { delete env.TMPDIR; return T.spaceFreeTemp(env, true); };
const pre = p.basename(start()).slice(0, 27);
const victim = (n) => { const v = `C:\\victims\\${tag}-${n}`; fs.mkdirSync(v + '\\sub', { recursive: true }); fs.writeFileSync(v + '\\keep.txt', 'k'); fs.writeFileSync(v + '\\sub\\deep.txt', 'k'); return v; };
const state = (v) => `${fs.existsSync(v) ? 'folder there' : 'FOLDER GONE'}, ${fs.existsSync(v + '\\keep.txt') ? 'file there' : 'FILE DELETED'}, ${fs.existsSync(v + '\\sub\\deep.txt') ? 'deep file there' : 'DEEP FILE DELETED'}`;
const other = (cmd) => { fs.writeFileSync('C:\\auditout\\cmd.txt', cmd); const r = cp.spawnSync('pwsh', ['-NoProfile', '-NonInteractive', '-File', 'C:\\auditout\\as-other.ps1'], { encoding: 'utf8', timeout: 60000 }); return (r.stdout + r.stderr).trim(); };
// control: nothing planted
let v = victim('control'); start(); say('control, no junction:', state(v));
// 1 the entry itself is a junction made by the other user
v = victim('top'); say(other(`mklink /J ${PD}\\${pre}top ${v}`)); start(); say('other user, entry is a junction:', state(v), '| entry left', fs.existsSync(`${PD}\\${pre}top`));
// 2 a folder of the other user with a junction inside
v = victim('in'); say(other(`mkdir ${PD}\\${pre}in & mklink /J ${PD}\\${pre}in\\j ${v}`)); start(); say('other user, junction inside a folder:', state(v), '| entry left', fs.existsSync(`${PD}\\${pre}in`));
// 3 this user's own old folder with a junction inside
v = victim('own'); fs.mkdirSync(`${PD}\\${pre}own`); fs.symlinkSync(v, `${PD}\\${pre}own\\j`, 'junction'); start(); say('own folder, junction inside:', state(v));
// removal calls on their own, on a folder with a junction inside and on a junction
const ways = { 'rmSync': (d) => fs.rmSync(d, { recursive: true, force: true }), 'rmSync with retries': (d) => fs.rmSync(d, { recursive: true, force: true, maxRetries: 10, retryDelay: 200 }), 'cmd rd /s /q': (d) => cp.spawnSync('cmd.exe', ['/c', 'rd', '/s', '/q', d]) };
for (const [name, rm] of Object.entries(ways)) for (const kind of ['inside', 'itself']) {
  v = victim(`${name.replace(/\W/g, '')}-${kind}`); const d = `C:\\ways-${tag}-${name.replace(/\W/g, '')}-${kind}`;
  if (kind === 'inside') { fs.mkdirSync(d); fs.symlinkSync(v, d + '\\j', 'junction'); } else fs.symlinkSync(v, d, 'junction');
  let e = ''; try { rm(d); } catch (x) { e = x.code; } say(name, '| junction', kind, ':', state(v), '| removed', !fs.existsSync(d), e);
}
