'use strict';
// Stands in for the application's R in the shell-only probes: args --vanilla entry.R <port> <run folder> <shell pid>.
const http = require('http'); const fs = require('fs');
const a = process.argv.slice(2).filter((x) => x !== '--vanilla');
const port = Number(a[1]); const shell = Number(a[3]);
const desktop = fs.readFileSync(process.env.STUB_STATE, 'utf8');
console.log(`MSR-LAUNCHER ${JSON.stringify({ launcher: 'process', reason: 'stub' })}`);
setInterval(() => { try { process.kill(shell, 0); } catch (e) { process.exit(0); } }, 2000);
http.createServer((q, r) => {
  if (q.url.startsWith('/dl')) { r.setHeader('Content-Disposition', 'attachment; filename="../../../evil name.sh"'); r.end('x'); return; }
  r.setHeader('Content-Type', 'text/html');
  r.end(`<!doctype html><title>stub</title><body><div id="shiny-tab-home">stub page</div><a id="a1" download="..\\..\\..\\evil.bat" href="data:text/plain,x">a1</a><a id="a2" href="/dl" target="_blank">a2</a><script>window.msrDesktop=${desktop};</script></body>`);
}).listen(port, '127.0.0.1');
