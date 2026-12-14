#!/usr/bin/env python3
"""Read ppiclF par*/parout*.vtu files (raw appended binary) and compare two.

Usage:
  par_vtu.py A.vtu            summary of one file
  par_vtu.py A.vtu B.vtu      particles in A that are missing from B
                              (matched on tag01..03 = rank, birth cycle, index)
"""
import re, sys
import numpy as np

def read(path):
    raw = open(path, 'rb').read()
    i = raw.index(b'<AppendedData encoding="raw">')
    head = raw[:i].decode('latin1')
    n = int(re.search(r'NumberOfPoints="(\d+)"', head).group(1))
    t = float(re.search(r'Name="TIME"[^>]*>\s*([-+0-9.Ee]+)', head).group(1))
    arrs = re.findall(r'<DataArray type="(\w+)" Name="([^"]*)"'
                      r'(?: NumberOfComponents="(\d+)")? format="append" offset="(\d+)"', head)
    p = raw.index(b'_', i + 29) + 1
    out = {}
    for typ, name, nc, off in arrs:
        nc = int(nc or 1)
        q = p + int(off)
        nb = int(np.frombuffer(raw[q:q+4], '<i4')[0])
        dt = '<f4' if typ == 'Float32' else '<i4'
        a = np.frombuffer(raw[q+4:q+4+nb], dt)
        out[name.strip()] = a.reshape(n, nc) if nc > 1 else a
    return t, n, out

def keys(d):
    return [tuple(r) for r in np.stack([d['tag01'], d['tag02'], d['tag03']], 1).astype(np.int64)]

def describe(d, idx, L=(5.0, 3.2, 5.0)):
    pos = d['Position'][idx]
    dp = d['rpro02'][idx] * 1e6
    print(f'  count {len(idx)}')
    for k, ax in enumerate('xyz'):
        v = pos[:, k]
        print(f'  {ax}: min {v.min():.4f} max {v.max():.4f} mean {v.mean():.4f}')
    wall = np.minimum.reduce([pos[:, 0], L[0]-pos[:, 0], pos[:, 1], L[1]-pos[:, 1],
                              pos[:, 2], L[2]-pos[:, 2]])
    print(f'  distance to nearest wall: min {wall.min():.4f} median {np.median(wall):.4f} m')
    u, c = np.unique(np.round(dp, 1), return_counts=True)
    print('  dp (um): ' + ', '.join(f'{a:g}:{b}' for a, b in zip(u, c)))
    tg = d['tag01'][idx].astype(int)
    u, c = np.unique(tg, return_counts=True)
    print(f'  tag01 (birth rank): {len(u)} distinct; ' +
          ', '.join(f'{a}:{b}' for a, b in list(zip(u, c))[:40]))

if __name__ == '__main__':
    tA, nA, A = read(sys.argv[1])
    print(f'{sys.argv[1]}: t = {tA}, {nA} particles')
    if len(sys.argv) == 2:
        describe(A, np.arange(nA))
        sys.exit()
    tB, nB, B = read(sys.argv[2])
    print(f'{sys.argv[2]}: t = {tB}, {nB} particles')
    kB = set(keys(B))
    miss = np.array([i for i, k in enumerate(keys(A)) if k not in kB], dtype=int)
    print(f'missing from B ({len(miss)}), their state in A:')
    if len(miss): describe(A, miss)
    print('all of A, for comparison:')
    describe(A, np.arange(nA))
