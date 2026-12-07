#!/usr/bin/env python3
# Stream the LMFDB public mirror's av_fq_isog COPY chunks and keep small-q rows for g in 2..5
# with per-class counts: jacobian_count, hyp_count, principal_polarization_count, size.
import os, re, subprocess, sys, json, gzip
M = '/Volumes/data/workspaces/lmfdb-public-mirror-20261019/resumable'
OUT = '/Volumes/SSD990/llm/tmp/opencode/hyperiso/avfq_smallq.tsv'
QMAX = {2: 64, 3: 16, 4: 8, 5: 4}
cols = None
for root, ds, fs in os.walk(M + '/history'):
    for f in fs:
        if f.startswith('schema.'):
            b = open(os.path.join(root, f), 'rb').read().decode('utf8', 'replace')
            i = b.find('av_fq_isog (')
            j = b.find('\n);', i)
            body = b[i:j].split('\n')[1:]
            cols = [ln.strip().split()[0] for ln in body if ln.strip() and not ln.strip().startswith('CONSTRAINT')]
            break
    if cols: break
assert cols, 'no schema'
idx = {c: k for k, c in enumerate(cols)}
want = ['id', 'label', 'g', 'q', 'poly_str', 'is_simple', 'is_geometrically_simple', 'jacobian_count', 'hyp_count',
        'principal_polarization_count', 'size', 'curve_count', 'abvar_count']
print('columns', len(cols), {w: idx.get(w) for w in want}, file=sys.stderr)
d = M + '/chunks/table_1822085363'
chunks = sorted(f for f in os.listdir(d) if f.endswith('.copy.zst'))
n = 0
with open(OUT, 'w') as fo:
    fo.write('\t'.join(want) + '\n')
    for ch in chunks:
        p = subprocess.Popen(['zstd', '-dc', os.path.join(d, ch)], stdout=subprocess.PIPE, bufsize=1 << 22)
        for raw in p.stdout:
            ln = raw.decode('utf8', 'replace').rstrip('\n')
            if not ln or ln.startswith('\\N'): continue
            parts = ln.split('\t')
            if len(parts) < len(cols): continue
            try:
                g = int(parts[idx['g']]); q = int(parts[idx['q']])
            except ValueError:
                continue
            if g in QMAX and q <= QMAX[g]:
                fo.write('\t'.join(parts[idx[w]] for w in want) + '\n'); n += 1
        p.wait()
print('rows kept', n, file=sys.stderr)
