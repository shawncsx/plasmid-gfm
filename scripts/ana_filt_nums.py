import json, numpy as np
from pathlib import Path
R = Path(r'D:\shawn\git\GFM-map\plasmid-gfm\results')
def J(n): return json.load(open(R/n))
for t in ['t1w','t2w','t3w']:
    for tag, files in [('unfilt', [f'{t}_v4_L12.json', f'{t}_v4s1_L12.json']),
                       ('filt', [f'{t}_v4filt_L12.json', f'{t}_v4filt_s1_L12.json'])]:
        d = [J(f) for f in files]
        print(t, tag, 'mean %.4f -> %.3f' % (np.mean([x['mean'] for x in d]), np.mean([x['mean'] for x in d])),
              'min %.4f -> %.3f' % (np.mean([x['min'] for x in d]), np.mean([x['min'] for x in d])))
print()
for t in ['t1w','t2w','t3w']:
    for tag, files in [('unfilt', [f'lgout_{t}_v4.json', f'lgout_{t}_v4s1.json']),
                       ('filt', [f'lgout_{t}_v4filt.json', f'lgout_{t}_v4filt_s1.json'])]:
        d = [J(f) for f in files]
        print(t, tag, ['%.3f/%.3f' % (x['summary']['mean'], x['summary']['min']) for x in d])
print()
# zero-shot subsets exact
H7 = set(["Klebsiella","Staphylococcus","Enterococcus","Levilactobacillus","Acinetobacter","Escherichia","Borreliella"])
for t in ['t1w','t2w','t3w']:
    b = J(f'lgout_{t}_2k.json')['per_genus']
    fs = [J(f'lgout_{t}_v4filt.json')['per_genus'], J(f'lgout_{t}_v4filt_s1.json')['per_genus']]
    us = [J(f'lgout_{t}_v4.json')['per_genus'], J(f'lgout_{t}_v4s1.json')['per_genus']]
    for nm, cond in [('zs', lambda g: g in H7), ('seen', lambda g: g not in H7)]:
        gg = [g for g in b if cond(g)]
        if not gg: continue
        print(t, nm, 'n', len(gg),
              'base %.4f' % np.mean([b[g]['auc'] for g in gg]),
              'filt', ['%.4f' % np.mean([f[g]['auc'] for g in gg]) for f in fs],
              'unfilt', ['%.4f' % np.mean([f[g]['auc'] for g in gg]) for f in us])
print()
for t in ['t1w','t2w','t3w']:
    b = J(f'lgout_{t}_2k.json')['per_genus']
    fs = [J(f'lgout_{t}_v4filt.json')['per_genus'], J(f'lgout_{t}_v4filt_s1.json')['per_genus']]
    for f in fs:
        common = [g for g in f if g in b]
        d = np.array([f[g]['auc'] - b[g]['auc'] for g in common])
        print(t, 'paired dmean %+.4f better %d/%d' % (d.mean(), (d>0).sum(), len(d)))
    # also seed means by subset for paired