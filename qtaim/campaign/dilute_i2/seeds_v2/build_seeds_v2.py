#!/usr/bin/env python3
"""Corrected dilute-I2 seeds: near arene rings / hydroxyl groups, FAR from yttrium, no steric clash.

Why a v2. The original seeding (campaign/dilute_i2/build_seeds.py) computed clearance as
    d(I...framework) - r_vdw(framework atom)
i.e. it OMITTED the iodine's own van der Waals radius, then allowed a further -0.30 A. That
let 56 of 57 seeds start with an iodine 1.06-2.13 A from a framework atom, deep inside the
covalent shell (a proper I...O contact is ~3.5 A). Every relaxation therefore began by
relieving a severe clash, and a molecule launched out of a 1.1 A overlap lands in the largest
available void -- which is the unsaturated Y pocket. So "all minima are Y-coordinated" is
confounded by clash-driven relaxation and cannot carry the conclusion.

This script fixes the criterion and inverts the objective:
  * hard constraint: every iodine at least (r_vdw_framework + r_vdw_I - TOL) from EVERY
    framework atom, TOL = 0.25 A of allowed compression for a seed;
  * objective: maximise the distance to the nearest Y, while keeping a genuine contact with
    an arene ring or a hydroxyl group.
If the pore cannot satisfy both, that is itself the answer, and the table below reports the
best trade-off found rather than silently dropping the requirement.

Search: 0.25 A grid over the cell x orientations on a Fibonacci sphere; both iodines checked.
"""
import itertools, json, csv, os
import numpy as np

D = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results_442/dilute_i2'
ST = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results/landscape_3variants/rd_empty_Yst.in'
OUT = f'{D}/seeds_v2'
os.makedirs(OUT, exist_ok=True)

VDW = {'C': 1.70, 'H': 1.20, 'O': 1.52, 'Y': 2.00, 'I': 1.98}
TOL = 0.25          # allowed vdW compression for a SEED (a proper contact would be TOL=0)
DII = 2.75          # seed I-I length (gas 2.69, in-MOF relaxed 2.88-2.97)

st = open(ST).read()
cell = np.array([[float(x) for x in l.split()] for l in
                 st.split('CELL_PARAMETERS angstrom\n')[1].split('ATOMIC_POSITIONS')[0].strip().splitlines()])
pos = st.split('ATOMIC_POSITIONS crystal\n')[1].split('K_POINTS')[0].strip().splitlines()
el = [l.split()[0] for l in pos]
fr = np.array([[float(v) for v in l.split()[1:4]] for l in pos])
assert len(el) == 72
cart = fr @ cell
rs = np.array([VDW[e] for e in el])
rsum = rs + VDW['I']                      # minimum allowed I...X distance


def mic_cart(fa, fb):
    d = fb - fa; d -= np.round(d)
    return d @ cell


# ---- donors: arene ring centres + normals, hydroxyl O-H ----
def nb(i, name, cut):
    out = []
    for j in range(72):
        if el[j] != name or j == i:
            continue
        v = mic_cart(fr[i], fr[j]); r = np.linalg.norm(v)
        if r < cut:
            out.append((j, v / r, r))
    return out


ringC = [i for i in range(72) if el[i] == 'C' and len(nb(i, 'C', 1.60)) in (2, 3)]
rings = []
for i in ringC:
    for first in [j for j, u, r in nb(i, 'C', 1.60) if j in ringC]:
        ring = [i, first]; ok = True
        for _ in range(4):
            nx = [j for j, u, r in nb(ring[-1], 'C', 1.60) if j in ringC and j not in ring]
            if len(nx) != 1:
                ok = False; break
            ring.append(nx[0])
        if ok and i in [j for j, u, r in nb(ring[-1], 'C', 1.60)]:
            if frozenset(ring) not in [frozenset(x) for x in rings]:
                rings.append(ring)
ring_centres, ring_normals, ring_labels = [], [], []
for k, ring in enumerate(rings):
    pts = [fr[ring[0]].copy()]
    for a in range(1, 6):
        pts.append(pts[-1] + mic_cart(pts[-1], fr[ring[a]]) @ np.linalg.inv(cell))
    c = np.mean(pts, axis=0)
    n = np.cross(mic_cart(pts[0], pts[2]), mic_cart(pts[0], pts[4])); n /= np.linalg.norm(n)
    ring_centres.append(c); ring_normals.append(n); ring_labels.append([int(x) + 1 for x in ring])

OH = [i for i in range(72) if el[i] == 'O' and nb(i, 'H', 1.10)]
OH_H = {i: nb(i, 'H', 1.10)[0] for i in OH}

Yidx = [i for i in range(72) if el[i] == 'Y']
print(f'framework: {len(rings)} arene rings, {len(OH)} hydroxyl O-H, {len(Yidx)} Y')
print(f'minimum allowed seed contacts: I...C {VDW["C"]+VDW["I"]-TOL:.2f} A, I...O {VDW["O"]+VDW["I"]-TOL:.2f} A, '
      f'I...H {VDW["H"]+VDW["I"]-TOL:.2f} A, I...Y {VDW["Y"]+VDW["I"]-TOL:.2f} A')

# ---- clearance field on a grid ----
h = 0.20
gx = np.arange(0, 1, h / 8.9348); gy = np.arange(0, 1, h / 9.6608); gz = np.arange(0, 1, h / 17.017)
G = np.array(list(itertools.product(gx, gy, gz)))            # (N,3) fractional
print(f'grid: {len(G)} points at {h} A spacing')


def clearances(P):
    """min over framework atoms of (d - rsum) for each point in P (fractional, (N,3))"""
    d = P[:, None, :] - fr[None, :, :]
    d -= np.round(d)
    r = np.linalg.norm(d @ cell, axis=2)
    return (r - rsum[None, :]).min(1), r


clr, R = clearances(G)
free = clr >= -TOL
print(f'grid points where one iodine fits without clash: {free.sum()} of {len(G)}')

# distance to nearest Y, ring centre, hydroxyl O for the free points
dY = np.linalg.norm(((G[:, None, :] - fr[Yidx][None, :, :]) - np.round(
    G[:, None, :] - fr[Yidx][None, :, :])) @ cell, axis=2).min(1)
def min_dist(P, Q):
    d = P[:, None, :] - Q[None, :, :]
    d -= np.round(d)
    return np.linalg.norm(d @ cell, axis=2).min(1)

dRing = min_dist(G, np.array(ring_centres))
dOH = min_dist(G, fr[OH])

# ---- orientations ----
K = 42
golden = np.pi * (3 - np.sqrt(5))
ORI = np.array([[np.cos(golden * k) * np.sqrt(1 - (2 * (k + .5) / K - 1) ** 2),
                 np.sin(golden * k) * np.sqrt(1 - (2 * (k + .5) / K - 1) ** 2),
                 2 * (k + .5) / K - 1] for k in range(K)])

Minv = np.linalg.inv(cell)
survivors = []
for k in np.where(free)[0]:
    p1 = G[k]
    P2 = (p1 @ cell + DII * ORI) @ Minv               # all K orientations at once
    c2, _ = clearances(P2)
    for q in np.where(c2 >= -TOL)[0]:
        survivors.append((p1, P2[q] % 1.0, float(min(clr[k], c2[q]))))

cand = []
for p1, p2, cl in survivors:
    pts = np.array([p1, p2])
    cand.append(dict(p1=p1 % 1.0, p2=p2, clr=cl,
                     dY=float(min_dist(pts, fr[Yidx]).min()),
                     dRing=float(min_dist(pts, np.array(ring_centres)).min()),
                     dOH=float(min_dist(pts, fr[OH]).min())))
print(f'candidate placements passing the clash test: {len(cand)}')

# ---- keep the ones with a genuine donor contact, then rank by distance from Y ----
good = [c for c in cand if c['dRing'] <= 4.30 or c['dOH'] <= 4.00]
print(f'...of those with a ring (<=4.30 A) or hydroxyl (<=4.00 A) contact: {len(good)}')
good.sort(key=lambda c: -c['dY'])

# ---- dedupe by position (1.0 A), one orientation per site ----
picked = []
for c in good:
    if any(np.linalg.norm(mic_cart(c['p1'], p['p1'])) < 1.0 and
           np.linalg.norm(mic_cart(c['p2'], p['p2'])) < 1.0 for p in picked):
        continue
    picked.append(c)
print(f'distinct sites after dedupe: {len(picked)}')

# ---- classify and report ----
rows = []
for n, c in enumerate(picked):
    kind = ('arene+OH' if c['dRing'] <= 4.30 and c['dOH'] <= 4.00 else
            'arene' if c['dRing'] <= 4.30 else 'OH' if c['dOH'] <= 4.00 else 'weak')
    rows.append(dict(n=n + 1, kind=kind, **{k: c[k] for k in ('p1', 'p2', 'clr', 'dY', 'dRing', 'dOH')}))

print(f"\n{'#':>3} {'type':>9s} {'d(Y) min':>9s} {'d(ring)':>8s} {'d(OH)':>7s} {'clearance':>10s}")
for r in rows:
    print(f"{r['n']:3d} {r['kind']:>9s} {r['dY']:9.2f} {r['dRing']:8.2f} {r['dOH']:7.2f} {r['clr']:+10.2f}")

json.dump([{k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in r.items()} for r in rows],
          open(f'{OUT}/seeds_v2.json', 'w'), indent=1)

# ---- CIFs ----
lab, cnt = [], {}
for e in el:
    cnt[e] = cnt.get(e, 0) + 1
    lab.append(f'{e}{cnt[e]}')
a, b, c_ = (np.linalg.norm(cell[i]) for i in range(3))
al = np.degrees(np.arccos(cell[1] @ cell[2] / (b * c_)))
be = np.degrees(np.arccos(cell[0] @ cell[2] / (a * c_)))
ga = np.degrees(np.arccos(cell[0] @ cell[1] / (a * b)))
for r in rows:
    with open(f'{OUT}/v2_{r["n"]:02d}_{r["kind"]}_dY{r["dY"]:.2f}_SEED.cif', 'w') as f:
        f.write(f'data_seed_v2_{r["n"]:02d}\n')
        f.write(f"_audit_creation_method  'CORRECTED SEED (v2), before optimisation. I2 placed near an "
                f"arene ring and/or hydroxyl group and as far from yttrium as the pore allows, with NO "
                f"steric clash: every iodine at least r_vdw(framework)+r_vdw(I)-0.25 A from every framework "
                f"atom. Nearest Y {r['dY']:.2f} A, nearest ring centre {r['dRing']:.2f} A, nearest "
                f"hydroxyl O {r['dOH']:.2f} A, worst vdW clearance {r['clr']:+.2f} A. "
                f"Framework = the 4x4x2-relaxed st geometry.'\n")
        f.write(f'_cell_length_a {a:.4f}\n_cell_length_b {b:.4f}\n_cell_length_c {c_:.4f}\n')
        f.write(f'_cell_angle_alpha {al:.4f}\n_cell_angle_beta {be:.4f}\n_cell_angle_gamma {ga:.4f}\n')
        f.write("_symmetry_space_group_name_H-M 'P 1'\n_symmetry_Int_Tables_number 1\n")
        f.write('loop_\n_atom_site_label\n_atom_site_type_symbol\n')
        f.write('_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n')
        for l, e, x in zip(lab, el, fr % 1.0):
            f.write(f'{l} {e} {x[0]:.6f} {x[1]:.6f} {x[2]:.6f}\n')
        for nm, x in (('I1', r['p1']), ('I2', r['p2'])):
            f.write(f'{nm} I {x[0]:.6f} {x[1]:.6f} {x[2]:.6f}\n')

with open(f'{OUT}/seeds_v2_index.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['#', 'cif', 'type', 'd_nearest_Y_A', 'd_ring_centre_A', 'd_hydroxyl_O_A', 'vdw_clearance_A'])
    for r in rows:
        w.writerow([r['n'], f'v2_{r["n"]:02d}_{r["kind"]}_dY{r["dY"]:.2f}_SEED.cif', r['kind'],
                    f"{r['dY']:.2f}", f"{r['dRing']:.2f}", f"{r['dOH']:.2f}", f"{r['clr']:+.2f}"])
print(f'\nwrote {len(rows)} corrected seed CIFs + index to {OUT}')
