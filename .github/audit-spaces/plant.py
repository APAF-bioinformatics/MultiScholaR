# Another user of the computer: reads the run folder's path from the monitor's command line and makes the folder first.
import hashlib, os, sys, time
end = time.time() + 120
while time.time() < end:
    for p in os.listdir('/proc'):
        if not p.isdigit(): continue
        try: args = open('/proc/%s/cmdline' % p, 'rb').read().split(b'\0')
        except OSError: continue
        for a in args:
            if a.endswith(b'/application-monitor.rds'):
                root = os.path.dirname(a)
                f = '/var/tmp/msr-' + hashlib.sha256(root + b'/application').hexdigest()[:32]
                try:
                    os.mkdir(f); os.chmod(f, 0o777); print('AUDIT PLANT made first:', f, 'for', root.decode(), flush=True)
                except FileExistsError: print('AUDIT PLANT too late:', f, flush=True)
                import subprocess
                for d in [x for x in os.listdir('/var/tmp') if x.startswith('multischolar-tmp-')]:
                    d = '/var/tmp/' + d
                    for what, act in (('list', lambda: os.listdir(d)), ('rename', lambda: os.rename(d, d + 'x')), ('mkdir inside', lambda: os.mkdir(d + '/' + os.path.basename(f))), ('rmdir', lambda: os.rmdir(d))):
                        try: act(); print('AUDIT PLANT', what, d, 'WORKED', flush=True)
                        except OSError as e: print('AUDIT PLANT', what, d, e.strerror, flush=True)
                for _ in range(300):
                    r = [x for x in os.listdir(f) if x.startswith('Rtmp')]
                    if r: break
                    time.sleep(0.1)
                if r:
                    time.sleep(15)
                    try:
                        os.rename(f + '/' + r[0], f + '/moved'); os.mkdir(f + '/' + r[0]); os.chmod(f + '/' + r[0], 0o777)
                        print('AUDIT PLANT replaced the application\'s own R folder', r[0], 'by one of mine', flush=True)
                    except OSError as e: print('AUDIT PLANT could not replace', r[0], e, flush=True)
                sys.exit()
    time.sleep(0.02)
print('AUDIT PLANT saw no monitor')
