#!/usr/bin/env python3
"""Curate the v2 seed search into an inspectable set, and extract the headline number.

Two questions this answers:
 1. Over ALL clash-free I2 placements in the pore -- with no donor requirement at all --
    how far from yttrium can a molecule actually get? If that maximum is ~4 A, then yttrium
    is geometrically unavoidable and "every minimum is Y-coordinated" is a property of the
    framework, not an artefact of the seeding.
 2. Which are the best distinct near-ring / near-hydroxyl sites, ranked by distance from Y?
"""
import json, csv, os, glob
import numpy as np

OUT = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results_442/dilute_i2/seeds_v2'
ST = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results/landscape_3variants/rd_empty_Yst.in'

st = open(ST).read()
cell = np.array([[float(x) for x in l.split()] for l in
                 st.split('CELL_PARAMETERS angstrom\n')[1].split('ATOMIC_POSITIONS')[0].strip().splitlines()])
pos = st.split('ATOMIC_POSITIONS crystal\n')[1].split('K_POINTS')[0].strip().splitlines()
el = [l.split()[0] for l in pos]
fr = np.array([[float(v) for v in l.split()[1:4]] for l in pos]) % 1.0


def mic(a, b):
    d = b - a; d -= np.round(d)
    return d @ cell


rows = json.load(open(f'{OUT}/seeds_v2.json'))
print(f'{len(rows)} clash-free candidate placements with a donor contact, '
      f'd(Y) ranging {min(r["dY"] for r in rows):.2f} - {max(r["dY"] for r in rows):.2f} A')

# ---- 1. the constraint: how far from Y can ANY clash-free I2 go? ----
# rerun the geometric part of the search without the donor requirement
import itertools
VDW = {'C': 1.70, 'H': 1.20, 'O': 1.52, 'Y': 2.00, 'I': 1.98}
TOL = 0.25
DII = 2.75
rsum = np.array([VDW[e] for e in el]) + VDW['I']
Yidx = [i for i, e in enumerate(el) if e == 'Y']


def clr_of(P):
    d = P[:, None, :] - fr[None, :, :]
    d -= np.round(d)
    return (np.linalg.norm(d @ cell, axis=2) - rsum[None, :]).min(1)


h = 0.25
G = np.array(list(itertools.product(np.arange(0, 1, h / 8.9348), np.arange(0, 1, h / 9.6608),
                                   np.arange(0, 1, h / 17.017))))
free = clr_of(G) >= -TOL
K = 26
golden = np.pi * (3 - np.sqrt(5))
ORI = np.array([[np.cos(golden * k) * np.sqrt(1 - (2 * (k + .5) / K - 1) ** 2),
                 np.sin(golden * k) * np.sqrt(1 - (2 * (k + .5) / K - 1) ** 2),
                 2 * (k + .5) / K - 1] for k in range(K)])
Minv = np.linalg.inv(cell)
best = (0.0, None)
for k in np.where(free)[0]:
    P2 = (G[k] @ cell + DII * ORI) @ Minv
    ok = clr_of(P2) >= -TOL
    if not ok.any():
        continue
    pts = np.array([G[k]] + [P2[q] for q in np.where(ok)[0]])
    dy = np.linalg.norm(((pts[:, None, :] - fr[Yidx][None, :, :]) - np.round(
        pts[:, None, :] - fr[Yidx][None, :, :])) @ cell, axis=2).min(1).max()
    if dy > best[0]:
        best = (float(dy), pts)
print(f'\nMAXIMUM distance from yttrium reachable by ANY clash-free I2 in this pore: '
      f'{best[0]:.2f} A   (no donor requirement at all)')
print(f'  for comparison, the relaxed Y-bound minima sit at d(Y) = 3.19-3.44 A,')
print(f'  and the best donor-contacting seeds reach d(Y) = {max(r["dY"] for r in rows):.2f} A.')

# ---- 2. curated, diverse set ----
for f in glob.glob(f'{OUT}/*_SEED.cif'):
    os.remove(f)
rows.sort(key=lambda r: -r['dY'])
picked = []
for r in rows:
    c = (np.array(r['p1']) + np.array(r['p2'])) / 2
    if any(np.linalg.norm(mic(c, q['c'])) < 1.6 for q in picked):
        continue
    picked.append(dict(r, c=c))
cur = picked[:24]
print(f'\ncurated set: {len(cur)} distinct sites (1.6 A centroid separation), ranked by d(Y)')

lab, cnt = [], {}
for e in el:
    cnt[e] = cnt.get(e, 0) + 1
    lab.append(f'{e}{cnt[e]}')
a, b, c_ = (np.linalg.norm(cell[i]) for i in range(3))
al = np.degrees(np.arccos(cell[1] @ cell[2] / (b * c_)))
be = np.degrees(np.arccos(cell[0] @ cell[2] / (a * c_)))
ga = np.degrees(np.arccos(cell[0] @ cell[1] / (a * b)))
index = []
for n, r in enumerate(cur, 1):
    # which ring / which hydroxyl, for the header
    ri = int(np.argmin([np.linalg.norm(mic(np.array(r['p1']), rc)) for rc in
                        [np.array(x) for x in []]])) if False else None
    name = f'v2_{n:02d}_{r["kind"]}_dY{r["dY"]:.2f}_SEED.cif'
    with open(f'{OUT}/{name}', 'w') as f:
        f.write(f'data_seed_v2_{n:02d}\n')
        f.write(f"_audit_creation_method  'CORRECTED SEED v2 (before optimisation). I2 near an arene "
                f"ring and/or a hydroxyl group, pushed as far from yttrium as the pore allows, with NO "
                f"steric clash: both iodines at least r_vdw(framework)+r_vdw(I)-0.25 A from every "
                f"framework atom (worst clearance {r['clr']:+.2f} A). Nearest Y {r['dY']:.2f} A, nearest "
                f"ring centre {r['dRing']:.2f} A, nearest hydroxyl O {r['dOH']:.2f} A. "
                f"Framework = the 4x4x2-relaxed st geometry.'\n")
        f.write(f'_cell_length_a {a:.4f}\n_cell_length_b {b:.4f}\n_cell_length_c {c_:.4f}\n')
        f.write(f'_cell_angle_alpha {al:.4f}\n_cell_angle_beta {be:.4f}\n_cell_angle_gamma {ga:.4f}\n')
        f.write("_symmetry_space_group_name_H-M 'P 1'\n_symmetry_Int_Tables_number 1\n")
        f.write('loop_\n_atom_site_label\n_atom_site_type_symbol\n')
        f.write('_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n')
        for l, e, x in zip(lab, el, fr):
            f.write(f'{l} {e} {x[0]:.6f} {x[1]:.6f} {x[2]:.6f}\n')
        for nm, x in (('I1', np.array(r['p1'])), ('I2', np.array(r['p2']))):
            f.write(f'{nm} I {x[0] % 1:.6f} {x[1] % 1:.6f} {x[2] % 1:.6f}\n')
    index.append([n, name, r['kind'], f"{r['dY']:.2f}", f"{r['dRing']:.2f}",
                  f"{r['dOH']:.2f}", f"{r['clr']:+.2f}"])
with open(f'{OUT}/seeds_v2_index.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['#', 'cif', 'type', 'd_nearest_Y_A', 'd_ring_centre_A', 'd_hydroxyl_O_A', 'vdw_clearance_A'])
    w.writerows(index)
print(f"\n{'#':>3} {'type':>10s} {'d(Y)':>6s} {'d(ring)':>8s} {'d(OH)':>7s} {'clearance':>10s}")
for r in index:
    print(f'{r[0]:3d} {r[2]:>10s} {r[3]:>6s} {r[4]:>8s} {r[5]:>7s} {r[6]:>10s}')
print(f'\nwrote {len(cur)} curated seed CIFs + seeds_v2_index.csv to {OUT}')
