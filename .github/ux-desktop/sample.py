# Watches every worker folder outside a project (msr-*) while the installed application runs: peak bytes and largest files.
import glob, os, time
peak = {}
last = time.time()
while True:
    for d in (glob.glob('/tmp/Rtmp*/msr-*') + glob.glob('/var/tmp/msr-*') + glob.glob('/var/tmp/multischolar-tmp-*/msr-*')):
        files = []
        for r, _, n in os.walk(d):
            for f in n:
                try: s = os.stat(os.path.join(r, f)); files.append((s.st_blocks * 512, os.path.join(r, f)[len(d):]))
                except OSError: pass
        t = sum(x[0] for x in files)
        if t >= peak.get(d, (-1,))[0]: peak[d] = (t, sorted(files, reverse=True)[:3])
    if time.time() - last > 5:
        last = time.time()
        with open(os.environ['SAMPLE_OUT'], 'w') as o:
            print('folders seen', len(peak), 'largest', max([p[0] for p in peak.values()], default=0), file=o)
            for d, p in sorted(peak.items(), key=lambda x: -x[1][0]): print(p[0], os.path.basename(d), p[1], file=o)
            print('present now', (glob.glob('/tmp/Rtmp*/msr-*') + glob.glob('/var/tmp/msr-*') + glob.glob('/var/tmp/multischolar-tmp-*/msr-*')), file=o)
    time.sleep(0.1)
