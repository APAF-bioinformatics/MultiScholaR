# loop.py <script> <minutes> <parallel> <max runs> <stop after n crashes> [NAME=VALUE|NAME2=VALUE2 ...]  variants alternate
import os, subprocess, sys, tempfile, threading, time, urllib.request, collections, socket
import ctypes
print('error mode before', ctypes.windll.kernel32.SetErrorMode(0), 'now', ctypes.windll.kernel32.GetErrorMode())  # inherited flags suppress crash records
script, minutes, par, most, stop = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
variants = sys.argv[6:] or [""]
R = os.environ["RSCRIPT"]; here = os.path.dirname(os.path.abspath(__file__)); end = time.time() + 60 * minutes
lock = threading.Lock(); n = 0; count = collections.Counter(); crashes = 0; secs = []
def ping(port, p):
    while p.poll() is None:
        try: urllib.request.urlopen("http://127.0.0.1:%d/" % port, timeout=5).read()
        except Exception: pass
        time.sleep(0.05)
def work():
    global n, crashes
    while True:
        with lock:
            if time.time() > end or n >= most or crashes >= stop: return
            n += 1; k = n
        v = variants[k % len(variants)]
        s = socket.socket(); s.bind(("127.0.0.1", 0)); port = s.getsockname()[1]; s.close()
        env = dict(os.environ, HUNT=here, HUNT_PORT=str(port))
        for a in filter(None, v.split(",")): env.__setitem__(*a.split("=", 1))
        if env.get("HUNT_PRE") == "kill":
            q = subprocess.Popen([R, "--vanilla", os.path.join(here, "victim.R")], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=env, stdin=subprocess.DEVNULL)
            time.sleep(12); subprocess.call(["taskkill", "/F", "/T", "/PID", str(q.pid)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL); time.sleep(5)
        out = tempfile.TemporaryFile(); t = time.time()
        p = subprocess.Popen([R, "--vanilla", os.path.join(here, script)], stdout=out, stderr=subprocess.STDOUT, env=env, stdin=subprocess.DEVNULL)
        if script == "idle.R": threading.Thread(target=ping, args=(port, p), daemon=True).start()
        try: code = p.wait(1500)
        except subprocess.TimeoutExpired: subprocess.call(["taskkill", "/F", "/T", "/PID", str(p.pid)], stdout=subprocess.DEVNULL); code = "timeout"
        out.seek(0); text = out.read().decode("utf8", "replace")
        ok = code == 0 and "DONE" in text
        with lock:
            count[(v, str(code) if not ok else "ok")] += 1; secs.append(time.time() - t)
            if k <= 1 or not ok:
                print("RUN %d [%s] code %s after %.1f s\n%s" % (k, v, code, time.time() - t, "\n".join("   | " + x for x in text.splitlines()[-22:])), flush=True)
            if not ok: crashes += 1
ts = [threading.Thread(target=work) for _ in range(par)]
[t.start() for t in ts]; [t.join() for t in ts]
print("RESULT", script, dict(count), "runs", sum(count.values()), "mean seconds %.1f" % (sum(secs) / max(1, len(secs))))
