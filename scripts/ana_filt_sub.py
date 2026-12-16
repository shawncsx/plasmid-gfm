import json, numpy as np
from pathlib import Path
R = Path(r'D:\shawn\git\GFM-map\plasmid-gfm\results')
HOLD7 = set(["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
             "Acinetobacter", "Escherichia", "Borreliella"])

def J(name):
    return json.load(open(R / name))

for t in ['t1w', 't2w', 't3w']:
    b = J(f'lgout_{t}_2k.json')
    f = [J(f'lgout_{t}_v4filt.json'), J(f'lgout_{t}_v4filt_s1.json')]
    u = [J(f'lgout_{t}_v4.json'), J(f'lgout_{t}_v4s1.json')]
    gs = list(b['per_genus'].keys())
    for name, gg in [('HOLD7(zero-shot)', [g for g in gs if g in HOLD7]),
                     ('seen-in-adapter', [g for g in gs if g not in HOLD7])]:
        if not gg:
            continue
        bm = np.mean([b['per_genus'][g]['auc'] for g in gg])
        fm = [np.mean([x['per_genus'][g]['auc'] for g in gg]) for x in f]
        um = [np.mean([x['per_genus'][g]['auc'] for g in gg]) for x in u]
        print(t, name, 'n=%d' % len(gg), 'base %.3f' % bm, 'v4 %.3f/%.3f' % (um[0], um[1]),
              'filt %.3f/%.3f' % (fm[0], fm[1]))
    print()

for t in ['t2w', 't3w']:
    b = J(f'lgout_{t}_2k.json')['per_genus']
    f0 = J(f'lgout_{t}_v4filt.json')['per_genus']; f1 = J(f'lgout_{t}_v4filt_s1.json')['per_genus']
    u0 = J(f'lgout_{t}_v4.json')['per_genus']
    print('==', t)
    for g in sorted(b, key=lambda g: -b[g]['auc']):
        print(f"{g:22s} n={b[g]['n_test']:5d} base {b[g]['auc']:.3f} f0 {f0[g]['auc']:.3f} "
              f"f1 {f1[g]['auc']:.3f}  v4 {u0[g]['auc']:.3f}")