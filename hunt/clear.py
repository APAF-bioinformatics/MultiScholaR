import ctypes, subprocess, sys
ctypes.windll.kernel32.SetErrorMode(0)  # node's children inherit flags that suppress crash records
sys.exit(subprocess.call(sys.argv[1:], close_fds=False))
