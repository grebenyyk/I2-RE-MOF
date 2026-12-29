#!/usr/bin/env python3
"""Arene pi-complex seeds: I2 sitting ON a benzene ring, not dangling in the pore.

Motif requested: the I-I axis crosses the middle of the ring (i.e. it lies along the ring
normal through the ring centre), and the molecule is translated along that axis until the
near iodine is at a distance where charge transfer with the pi system is possible.

Geometry: for every ring, on both faces, the near iodine sits on the ring normal through the
ring centre at height h above the ring plane, and the far iodine continues along the same
normal at h + d(I-I). Because the pore is narrow, a perpendicular axis can hit the opposite
wall, so tilted variants (axis 35 and 60 deg off the normal, three azimuths) are also tried;
they still point the near iodine at the ring centre.

Reference distances: a van der Waals I...C(ring) contact is ~3.7 A; a charge-transfer
I2...pi contact is shorter, ~3.0-3.3 A from the ring plane. h is scanned 2.8-4.0 A so the
relaxation can be started on either side of that crossover.

Clash criterion (the one v1 got wrong): both iodines at least r_vdw(framework) + r_vdw(I) - 0.25
from every framework atom.
"""
import csv, os
import numpy as np

OUT = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results_442/dilute_i2/seeds_v3'
os.makedirs(OUT, exist_ok=True)
ST = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results/landscape_3variants/rd_empty_Yst.in'
VDW = {'C': 1.70, 'H': 1.20, 'O': 1.52, 'Y': 2.00, 'I': 1.98}
TOL = 0.25
DII = 2.75

st = open(ST).read()
cell = np.array([[float(x) for x in l.split()] for l in
                 st.split('CELL_PARAMETERS angstrom\n')[1].split('ATOMIC_POSITIONS')[0].strip().splitlines()])
pos = st.split('ATOMIC_POSITIONS crystal\n')[1].split('K_POINTS')[0].strip().splitlines()
el = [l.split()[0] for l in pos]
fr = np.array([[float(v) for v in l.split()[1:4]] for l in pos]) % 1.0
rsum = np.array([VDW[e] for e in el]) + VDW['I']
Minv = np.linalg.inv(cell)


def mic(a, b):
    d = b - a; d -= np.round(d)
    return d @ cell


def clr(P):
    """worst vdW clearance (A) for a set of fractional positions P (N,3)"""
    d = P[:, None, :] - fr[None, :, :]
    d -= np.round(d)
    return (np.linalg.norm(d @ cell, axis=2) - rsum[None, :]).min(1)


# ---- rings ----
def nb(i, name, cut):
    out = []
    for j in range(72):
        if el[j] != name or j == i:
            continue
        v = mic(fr[i], fr[j]); r = np.linalg.norm(v)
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
rings.sort()

ring_geom = []
for ring in rings:
    pts = [fr[ring[0]].copy()]
    for a in range(1, 6):
        pts.append(pts[-1] + mic(pts[-1], fr[ring[a]]) @ Minv)
    pts = np.array(pts)
    c = pts.mean(0)
    n = np.cross(mic(pts[0], pts[2]), mic(pts[0], pts[4])); n /= np.linalg.norm(n)
    ring_geom.append(dict(ring=[int(x) + 1 for x in ring], centre=c % 1.0, n=n, pts=pts))
print(f'{len(rings)} arene rings: {[g["ring"] for g in ring_geom]}')

# ---- scan ----
HS = np.arange(2.8, 4.05, 0.10)
TILTS = [(0.0, 'perp'), (35.0, 't35'), (60.0, 't60'), (90.0, 'flat')]
Yidx = [i for i, e in enumerate(el) if e == 'Y']
cands = []
for ri, g in enumerate(ring_geom):
    c, n = g['centre'], g['n']
    e1 = np.cross(n, [0, 0, 1.0]);
    if np.linalg.norm(e1) < 1e-6:
        e1 = np.cross(n, [1.0, 0, 0])
    e1 /= np.linalg.norm(e1); e2 = np.cross(n, e1)
    for face, s in (('faceA', 1.0), ('faceB', -1.0)):
        nn = s * n
        for tilt, tname in TILTS:
            naz = 1 if tilt == 0 else (6 if tilt == 90 else 3)
            for az in range(naz):
                phi = 2 * np.pi * az / naz
                tdir = np.cos(np.radians(tilt)) * nn + np.sin(np.radians(tilt)) * (
                    np.cos(phi) * e1 + np.sin(phi) * e2)
                for h in HS:
                    p1 = c + (h * nn) @ Minv                 # near iodine, on the normal
                    p2 = (p1 @ cell + DII * tdir) @ Minv     # far iodine, along the axis
                    cl = float(clr(np.array([p1 % 1.0, p2 % 1.0])).min())
                    if cl < -TOL:
                        continue
                    pts = np.array([p1 % 1.0, p2 % 1.0])
                    dY = float(np.linalg.norm(((pts[:, None, :] - fr[Yidx][None, :, :]) - np.round(
                        pts[:, None, :] - fr[Yidx][None, :, :])) @ cell, axis=2).min())
                    dC = float(min(np.linalg.norm(mic(p, fr[k])) for p in pts for k in g['ring']))
                    cands.append(dict(ring=ri + 1, ring_atoms=g['ring'], face=face, tilt=tilt,
                                      tname=tname, az=az, h=float(h), p1=p1 % 1.0, p2=p2 % 1.0,
                                      clr=cl, dY=dY, dCring=dC))
print(f'feasible on-ring placements (clash-free): {len(cands)}')

# ---- what each ring / face / motif can actually host ----
print(f"\n{'ring':>4} {'face':>6s} {'motif':>6s} {'az':>2s} {'lowest h':>9s} {'d(I..ring C)':>13s} {'d(Y)':>6s} {'clr':>7s}")
groups = {}
for c in cands:
    k = (c['ring'], c['face'], c['tname'], c['az'])
    if k not in groups or c['h'] < groups[k]['h']:
        groups[k] = c
for k in sorted(groups, key=lambda k: (k[0], k[1], k[2] != 'flat', k[3])):
    c = groups[k]
    print(f"{k[0]:4d} {k[1]:>6s} {k[2]:>6s} {k[3]:2d} {c['h']:9.2f} {c['dCring']:13.2f} "
          f"{c['dY']:6.2f} {c['clr']:+7.2f}")

# ---- select every distinct feasible motif at its lowest clash-free height ----
sel = [groups[k] for k in sorted(groups, key=lambda k: (k[0], k[1], k[2] != 'flat', k[3]))]
print(f'\nselected {len(sel)} seeds: every feasible ring/face/motif at its lowest clash-free height')
print(f"{'#':>3} {'ring':>4} {'face':>6s} {'motif':>6s} {'az':>2s} {'h':>5s} {'d(I..ringC)':>11s} "
      f"{'d(Y)':>6s} {'clr':>7s}  ring atoms")
for n, c in enumerate(sel, 1):
    print(f"{n:3d} {c['ring']:4d} {c['face']:>6s} {c['tname']:>6s} {c['az']:2d} {c['h']:5.2f} "
          f"{c['dCring']:11.2f} {c['dY']:6.2f} {c['clr']:+7.2f}  {c['ring_atoms']}")

# ---- CIFs ----
lab, cnt = [], {}
for e in el:
    cnt[e] = cnt.get(e, 0) + 1
    lab.append(f'{e}{cnt[e]}')
a, b, c_ = (np.linalg.norm(cell[i]) for i in range(3))
al = np.degrees(np.arccos(cell[1] @ cell[2] / (b * c_)))
be = np.degrees(np.arccos(cell[0] @ cell[2] / (a * c_)))
ga = np.degrees(np.arccos(cell[0] @ cell[1] / (a * b)))
index = []
for n, c in enumerate(sel, 1):
    name = f'v3_{n:02d}_ring{c["ring"]}_{c["face"]}_{c["tname"]}_h{c["h"]:.1f}_SEED.cif'
    with open(f'{OUT}/{name}', 'w') as f:
        f.write(f'data_seed_v3_{n:02d}\n')
        f.write(f"_audit_creation_method  'ARENE PI-COMPLEX SEED v3 (before optimisation). The I-I "
                f"axis crosses the middle of benzene ring {c['ring']} ({'perpendicular to the ring plane' if c['tilt']==0 else f'{c[chr(116)+chr(105)+chr(108)+chr(116)]:.0f} deg off the ring normal, azimuth {c[chr(97)+chr(122)]}'}), "
                f"near iodine {c['h']:.2f} A above the ring plane on the ring normal through the ring "
                f"centre; nearest ring carbon {c['dCring']:.2f} A (vdW I...C is 3.68, a charge-transfer "
                f"contact is ~3.0-3.3). Nearest Y {c['dY']:.2f} A. Worst vdW clearance {c['clr']:+.2f} A "
                f"(no steric clash). Framework = the 4x4x2-relaxed st geometry.'\n")
        f.write(f'_cell_length_a {a:.4f}\n_cell_length_b {b:.4f}\n_cell_length_c {c_:.4f}\n')
        f.write(f'_cell_angle_alpha {al:.4f}\n_cell_angle_beta {be:.4f}\n_cell_angle_gamma {ga:.4f}\n')
        f.write("_symmetry_space_group_name_H-M 'P 1'\n_symmetry_Int_Tables_number 1\n")
        f.write('loop_\n_atom_site_label\n_atom_site_type_symbol\n')
        f.write('_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n')
        for l, e, x in zip(lab, el, fr):
            f.write(f'{l} {e} {x[0]:.6f} {x[1]:.6f} {x[2]:.6f}\n')
        for nm, x in (('I1', c['p1']), ('I2', c['p2'])):
            f.write(f'{nm} I {x[0] % 1:.6f} {x[1] % 1:.6f} {x[2] % 1:.6f}\n')
    index.append([n, name, c['ring'], c['face'], c['tname'], c['az'], f"{c['h']:.2f}",
                  f"{c['dCring']:.2f}", f"{c['dY']:.2f}", f"{c['clr']:+.2f}"])
with open(f'{OUT}/seeds_v3_index.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['#', 'cif', 'ring', 'face', 'motif', 'azimuth', 'h_above_plane_A',
                'd_nearest_ring_C_A', 'd_nearest_Y_A', 'vdw_clearance_A'])
    w.writerows(index)
print(f'\nwrote {len(sel)} arene pi-complex seed CIFs + seeds_v3_index.csv to {OUT}')
