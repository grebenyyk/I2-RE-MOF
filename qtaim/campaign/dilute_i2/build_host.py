#!/usr/bin/env python3
"""Dilute-I2 host, step 1: map experimental DMF + coordinated water into the st cell.

Framework alignment is a pure axis mapping with a positive diagonal (same lattice,
handedness preserved): experimental lattice (a, b, c) -> st lattice (a/2, b, 2c).
Only the origin is searched.  Nearest-image matching per element, no free rotation.
The same mapping then carries the solvent.
"""
import itertools
import json
import numpy as np

D = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results_442/dilute_i2'
ST = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results/landscape_3variants/rd_empty_Yst.in'

s = open(f'{D}/LZY8_experimental_Rietveld.cif').read()
a, b, c = 17.021, 9.904, 9.048
be = np.radians(103.22)
Me = np.array([[a, 0, 0], [0, b, 0], [c*np.cos(be), 0, c*np.sin(be)]])
lab = s.index('_atom_site_fract_z')
asym = [(q[0], q[1], np.array([float(q[2]), float(q[3]), float(q[4])]))
        for q in (l.split() for l in s[lab:].splitlines()) if len(q) >= 8 and q[1] in 'CHNOY']
ops = [lambda f: f,
       lambda f: np.array([-f[0], f[1] + 0.5, -f[2] + 0.5]),
       lambda f: np.array([-f[0], -f[1], -f[2]]),
       lambda f: np.array([f[0], -f[1] + 0.5, f[2] + 0.5])]
FW = ('C1', 'C2', 'C3', 'C4', 'H1', 'C5', 'C6', 'C7', 'C8', 'H2',
      'O1', 'O2', 'O3', 'O4', 'O5', 'O6', 'H10', 'Y1')
DMF = ('C9', 'H3', 'O7', 'N1', 'C10', 'H4', 'H5', 'H6', 'C11', 'H7', 'H8', 'H9')
WAT = ('O8', 'H11', 'H12')
e_fw = [(n, e, op(f)) for n, e, f in asym if n in FW for op in ops]
e_dmf = [(n, e, op(f), k) for n, e, f in asym if n in DMF for k, op in enumerate(ops)]
e_wat = [(n, e, op(f), k) for n, e, f in asym if n in WAT for k, op in enumerate(ops)]
assert len(e_fw) == 72

st = open(ST).read()
Ms = np.array([[float(x) for x in l.split()] for l in
               st.split('CELL_PARAMETERS angstrom\n')[1].split('ATOMIC_POSITIONS')[0].strip().splitlines()])
_pos = st.split('ATOMIC_POSITIONS crystal\n')[1].split('K_POINTS')[0].strip().splitlines()
st_atoms = [(k, l.split()[0], np.array([float(x) for x in l.split()[1:4]])) for k, l in enumerate(_pos)]
Minv = np.linalg.inv(Ms)

T = np.array([[0.5, 0, 0], [0, 1, 0], [0, 0, 2.0]])     # exp fractional -> st fractional
ef = np.array([f for _, _, f in e_fw]) @ T               # origin not yet applied
sf = np.array([f for _, _, f in st_atoms])
ee = np.array([e for _, e, _ in e_fw])
se = np.array([e for _, e, _ in st_atoms])


def residuals(origin, tol):
    d = (ef + origin)[:, None, :] - sf[None, :, :]
    d -= np.round(d)
    r = np.linalg.norm(d @ Ms, axis=2)
    r += 100 * (ee[:, None] != se[None, :])
    j = r.argmin(1)
    dmin = r[np.arange(72), j]
    return dmin, j


best = None
# dense origin scan, in st fractional coordinates
for oa in np.arange(0, 1, 0.125):
    for ob in np.arange(0, 1, 0.125):
        for oc in np.arange(0, 1, 0.0625):
            dmin, _ = residuals(np.array([oa, ob, oc]), 0.9)
            n = (dmin < 0.6).sum()
            score = (n, -np.sort(dmin)[:40].mean())
            if best is None or score > best[0]:
                best = (score, np.array([oa, ob, oc]))
_, origin = best
# local refine
for _ in range(6):
    improved = False
    for sh in itertools.product((-1, 0, 1), repeat=3):
        o2 = origin + np.array(sh) * 0.015625
        d2, _ = residuals(o2, 0.9)
        sc = ((d2 < 0.6).sum(), -np.sort(d2)[:40].mean())
        if sc > best[0]:
            best = (sc, o2); origin = o2; improved = True
    if not improved:
        break
dmin, j = residuals(origin, 0.9)
w = dmin < 0.6
rms = np.sqrt((dmin[w]**2).mean())
print(f'framework alignment: {int(w.sum())}/72 experimental atoms matched within 0.6 A, RMSD {rms:.3f} A')
print('by element: ' + ', '.join(
    f'{e}: {int((w & (ee == e)).sum())}/{int((ee == e).sum())} matched, RMS {np.sqrt((dmin[w & (ee == e)]**2).mean()) if (w & (ee == e)).any() else float("nan"):.2f}'
    for e in 'YOC'))
print('unmatched:', [(e_fw[i][0], e_fw[i][1], round(float(dmin[i]), 2)) for i in range(72) if not w[i]])
print('worst matched:', sorted([(round(float(dmin[i]), 2), e_fw[i][0]) for i in range(72) if w[i]], reverse=True)[:6])
print('origin (st fractional):', np.round(origin % 1.0, 4).tolist())

# ---- solvent carried with the same mapping ----
guests = []
for grp, name in ((e_dmf, 'DMF'), (e_wat, 'H2O')):
    for k in range(4):
        mol = [(n, e, f) for n, e, f, kk in grp if kk == k]
        new = (np.array([f for _, _, f in mol]) @ T + origin)
        guests.append({'kind': name, 'exp_symop': k + 1,
                       'atoms': [(n, e, (f % 1.0).round(6).tolist()) for (n, e, _), f in zip(mol, new)]})
Yc = np.array([f for _, e, f in st_atoms if e == 'Y'])
print('\nmapped guests, unrelaxed anchoring contacts:')
for g in guests:
    lab_o = 'O7' if g['kind'] == 'DMF' else 'O8'
    o = np.array([f for n, _, f in g['atoms'] if n == lab_o][0])
    d = (Yc - o); d -= np.round(d)
    dd = np.linalg.norm(d @ Ms, axis=1)
    k = int(dd.argmin())
    g['Y_index'] = k
    print(f"  {g['kind']} (symop {g['exp_symop']}): {len(g['atoms'])} atoms, {lab_o}...Y = {dd.min():.2f} A")
json.dump({'cell': Ms.tolist(), 'origin': origin.tolist(),
           'framework': [(e, f.round(6).tolist()) for _, e, f in st_atoms],
           'guests': guests}, open(f'{D}/host_mapped.json', 'w'), indent=1)
print('\nwrote host_mapped.json')
