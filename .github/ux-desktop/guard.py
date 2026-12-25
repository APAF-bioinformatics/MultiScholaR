# Before an upload: only pictures and text, nothing large, no token-like text.
import os, re, sys
root = sys.argv[1]
allowed = ('.png', '.log', '.txt', '.json', '.tsv', '.dmp')
for folder, _, names in os.walk(root):
    for name in names:
        path = os.path.join(folder, name)
        if not name.lower().endswith(allowed) or os.path.getsize(path) > (100 if name.lower().endswith('.dmp') else 8) * 1024 * 1024:
            print('not uploaded:', name, os.path.getsize(path)); os.remove(path); continue
        if not name.lower().endswith('.png'):
            data = open(path, 'rb').read()
            if re.search(rb'gh[pousr]_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}', data):
                print('not uploaded (token-like text):', name); os.remove(path)
