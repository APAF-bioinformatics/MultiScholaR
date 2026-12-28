// tty.js <cells file> : each cell starts Rscript with node's own spawn, the call the desktop shell makes (stdio pipe/ignore/file).
const { spawn } = require('child_process'); const fs = require('fs'); const os = require('os'); const path = require('path');
const R = process.env.RSCRIPT; const script = path.join(__dirname, 'tty.R'); let serial = 0;
function one(c) { return new Promise((done) => {
  const log = path.join(os.tmpdir(), `tty-${process.pid}-${serial++}.txt`); const files = [];
  const std = c.stdio.map((s) => { if (s !== 'file') return s; const f = fs.openSync(`${log}.out${files.length}`, 'w'); files.push(f); return f; });
  const env = { ...process.env, TTY_LOG: log, TTY_FD: String(c.fd), TTY_CALLS: String(c.calls), TTY_MODE: c.mode || 'calls', TTY_SCRIPT: script };
  const t = Date.now();
  const p = c.record ? spawn('python', [path.join(__dirname, 'clear.py'), R, '--vanilla', script], { stdio: std, env, windowsHide: true })
    : spawn(R, ['--vanilla', script], { stdio: std, env, windowsHide: true });
  let text = ''; if (p.stdout) p.stdout.on('data', (d) => { text += d; }); if (p.stderr) p.stderr.on('data', (d) => { text += d; });
  p.on('close', (code) => { files.forEach((f) => fs.closeSync(f)); const l = fs.existsSync(log) ? fs.readFileSync(log, 'utf8').trim().split(/\r?\n/) : ['no log'];
    done({ code, last: l[l.length - 1], first: l[0], calls: Number((l.join(' ').match(/(?:calls|DONE) (\d+)/g) || ['x 0']).pop().split(' ')[1]), text: text.slice(-400), s: (Date.now() - t) / 1000 }); });
}); }
(async () => { for (const c of JSON.parse(fs.readFileSync(process.argv[2]))) {
  const end = Date.now() + c.minutes * 60000; const n = {}; let runs = 0; let crashes = 0; let calls = 0;
  const worker = async () => { while (Date.now() < end && runs < c.runs && crashes < c.stop) { runs++; const r = await one(c);
    const code = r.code === 0 ? 'ok' : (r.code === null ? 'null' : '0x' + (r.code >>> 0).toString(16)); n[code] = (n[code] || 0) + 1; calls += r.calls;
    if (code !== 'ok') crashes++;
    if (code !== 'ok' || runs === 1) console.log(`  ${c.name}: ${code} after ${r.s.toFixed(1)} s, ${r.calls} calls recorded; first "${r.first}", last "${r.last}" ${code === 'ok' || c.quiet ? '' : r.text}`); } };
  await Promise.all(Array.from({ length: c.par || 1 }, worker));
  console.log(`CELL ${c.name}: processes ${runs}, outcomes ${JSON.stringify(n)}, calls ${calls}`);
} })();
