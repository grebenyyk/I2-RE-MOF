#!/usr/bin/env python3
"""Seeds for one I2 in the bare st framework (option 3), one I2 per cell.

Donor groups (framework indices are 1-based in the output):
  arene ring      4 rings, from the arene carbons (two C neighbours, no O)
  hydroxyl        O with an H neighbour (C-O-H)
  phenolate       ring C-O bound to Y, no H (C-O ~1.34 A)
  carboxylate     C-O bound to Y, short C-O (~1.27 A), no H
Each seed = I2 (2.69 A) with its near iodine at a fixed distance from the donor,
in several orientations.  Seeds clashing with the framework are discarded.
"""
import sys, json, itertools, collections
import numpy as np
from lib_structs import load_st
Ms, s_el, s_fr = load_st()
Minv = np.linalg.inv(Ms)
IMS = np.array(list(itertools.product((-1, 0, 1), repeat=3)), dtype=float)
RV = np.array([{'C': 1.70, 'H': 1.20, 'O': 1.52, 'Y': 2.00}[e] for e in s_el])
DII = 2.69

def mic_cart(fa, fb):
    d = fb - fa; d -= np.round(d)
    return d @ Ms

def nb(i, name, cut):
    out = []
    for j in range(72):
        if s_el[j] != name or j == i: continue
        d = mic_cart(s_fr[i], s_fr[j]); r = np.linalg.norm(d)
        if r < cut: out.append((j, d / r, r))
    return out

OH = [i for i in range(72) if s_el[i] == 'O' and nb(i, 'H', 1.10)]
OH_H = {i: nb(i, 'H', 1.10)[0] for i in OH}
PHEN = [i for i in range(72) if s_el[i] == 'O' and not nb(i, 'H', 1.10)
        and len(nb(i, 'C', 1.60)) == 1 and nb(i, 'C', 1.60)[0][2] > 1.30]
CARB = [i for i in range(72) if s_el[i] == 'O' and len(nb(i, 'C', 1.60)) == 1 and nb(i, 'C', 1.60)[0][2] < 1.30]
# benzene-ring carbons: aromatic C with 2 or 3 C neighbours (carboxyl C has only 1);
# substitution by O is allowed -- each dhtp ring carries 4 O-bearing carbons
ringC = [i for i in range(72) if s_el[i] == 'C' and len(nb(i, 'C', 1.60)) in (2, 3)]
rings = []
for i in ringC:                       # walk 5 steps around from each start, keep closed 6-rings
    for first in [j for j, u, r in nb(i, 'C', 1.60) if j in ringC]:
        ring = [i, first]
        ok = True
        for _ in range(4):
            nx = [j for j, u, r in nb(ring[-1], 'C', 1.60) if j in ringC and j not in ring]
            if len(nx) != 1: ok = False; break
            ring.append(nx[0])
        if ok and i in [j for j, u, r in nb(ring[-1], 'C', 1.60)]:
            if frozenset(ring) not in [frozenset(x) for x in rings]: rings.append(ring)
rings.sort()
print(f'donors: hydroxyl O {len(OH)}, phenolate O {len(PHEN)}, carboxylate O {len(CARB)}, arene rings {len(rings)}')

def clearance(pf):
    p = pf @ Ms
    d = p[:, None, :] - (s_fr @ Ms)[None, :, :]
    df = d @ Minv; df -= np.round(df)
    r = np.linalg.norm(df @ Ms, axis=2)
    return (r - RV[None, :]).min(1)

def perp(u):
    g = np.array([0, 0, 1.0]) if abs(u[2]) < 0.9 else np.array([1.0, 0, 0])
    e1 = np.cross(u, g); e1 /= np.linalg.norm(e1)
    return e1, np.cross(u, e1)

seeds = []
def add(kind, label, p1, p2, donor, min_clr=-0.30):
    pf = np.array([p1, p2]) @ Minv
    c = clearance(pf)
    if (c > min_clr).all():
        seeds.append({'kind': kind, 'label': label, 'I': [list(pf[0] % 1.0), list(pf[1] % 1.0)],
                      'donor': donor, 'min_clearance': round(float(c.min()), 2)})

# ---- arene rings: above the ring centre, both faces ----
for k, ring in enumerate(rings):
    pts = [s_fr[ring[0]].copy()]
    for a in range(1, 6):
        pts.append(pts[-1] + mic_cart(pts[-1], s_fr[ring[a]]) @ Minv)
    c = np.mean(pts, axis=0) @ Ms
    n = np.cross(mic_cart(pts[0], pts[2]), mic_cart(pts[0], pts[4])); n /= np.linalg.norm(n)
    e1, e2 = perp(n)
    for sg, face in ((1, 'fa'), (-1, 'fb')):
        for ori, axis in (('perp', sg * n), ('par1', e1), ('par2', e2),
                          ('tilt', sg * n * np.cos(np.radians(50)) + e1 * np.sin(np.radians(50)))):
            p1 = c + sg * n * 3.60
            add('arene', f'arene{k+1}_{face}_{ori}', p1, p1 + axis * DII, [int(x) + 1 for x in ring])
# ---- hydroxyl: along O-H (H...I) and along the opposite side of O ----
for i in OH:
    _, uoh, _ = OH_H[i]
    for nm, u, h in (('Hside', uoh, 2.95), ('Oside', -uoh, 3.15)):
        e1, e2 = perp(u)
        for ori, axis in (('along', u), ('perp1', e1), ('perp2', e2)):
            p1 = s_fr[i] @ Ms + u * h
            add('hydroxyl', f'OH{i+1}_{nm}_{ori}', p1, p1 + axis * DII, int(i) + 1)
# ---- phenolate / carboxylate O: several outward directions ----
for kind, group, h in (('phenolate', PHEN, 3.35), ('carboxylate', CARB, 3.35)):
    for i in group:
        ref = np.zeros(3)
        for j, u, r in nb(i, 'Y', 2.85) + nb(i, 'C', 1.60):
            ref = ref + u
        ref /= np.linalg.norm(ref)                       # away from the atoms it is bound to
        e1, e2 = perp(ref)
        for nm, u in (('out', ref), ('c1', 0.5 * ref + 0.866 * e1), ('c2', 0.5 * ref - 0.866 * e1),
                      ('l1', 0.34 * ref + 0.94 * e2), ('l2', 0.34 * ref - 0.94 * e2)):
            f1, f2 = perp(u)
            for ori, axis in (('along', u), ('perp1', f1), ('perp2', f2)):
                p1 = s_fr[i] @ Ms + u * h
                add(kind, f'{kind}{i+1}_{nm}_{ori}', p1, p1 + axis * DII, int(i) + 1)
# ---- open pore, no specific donor ----
c = np.array([0.067, 0.800, 0.217]) @ Ms
add('pore', 'pore_centre', c, c + np.array([DII, 0, 0]), None, min_clr=-9)
print('seeds by donor type:', dict(collections.Counter(s['kind'] for s in seeds)), ' total', len(seeds))
json.dump(seeds, open('seeds.json', 'w'), indent=1)
