# Before an upload: only pictures, small figures (fig-*.pdf) and small text or tables, never a program or an archive, no token-like text.
import os, re, sys
root = sys.argv[1]
allowed = ('.png', '.log', '.txt', '.json', '.jsonl', '.tsv', '.csv', '.pdf')
for folder, _, names in os.walk(root):
    for name in names:
        path = os.path.join(folder, name)
        if os.path.islink(path) or not name.lower().endswith(allowed) or os.path.getsize(path) > 8 * 1024 * 1024:
            print('not uploaded:', name); os.remove(path); continue
        if name.lower().endswith('.png'):
            with open(path, 'rb') as f: ok = f.read(8) == b'\x89PNG\r\n\x1a\n'
            if not ok: print('not uploaded (not a picture):', name); os.remove(path)
            continue
        if re.fullmatch(r'fig-\d+-.*\.pdf', name): # small synthetic figures
            with open(path, 'rb') as f: ok = f.read(5) == b'%PDF-' and os.path.getsize(path) < 400000
            if not ok: print('not uploaded (not a small figure):', name); os.remove(path)
            continue
        with open(path, 'rb') as f: data = f.read()
        if b'\0' in data[:4096] or re.search(rb'gh[pousr]_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}', data):
            print('not uploaded (binary or token-like):', name); os.remove(path)
