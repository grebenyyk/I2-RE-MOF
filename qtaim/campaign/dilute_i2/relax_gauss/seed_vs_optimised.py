#!/usr/bin/env python3
"""Seed geometries (before optimisation) as CIFs, and a quantitative before/after comparison
of WHERE the I2 actually sits.

The question this answers: the 57 seeds were placed at specific donors (arene ring faces,
hydroxyl O-H, phenolate O, carboxylate O, pore centre). If those seeds really do start away
from yttrium and every optimised structure ends up in a Y pocket, then "the coordinatively
unsaturated Y is the only binding site" is a RESULT. If the seeds were already sitting next to
a Y, it is not.

For each seed we report, before and after optimisation:
  nearest heavy framework atom (C/O/Y) and distance   -- the "who is it bound to" measure
  nearest Y and distance                              -- the "is it in the Y pocket" measure
  nearest H and distance                              -- arene-C-H / hydroxyl contacts
Distances are measured from the closer of the two iodines, min-image.
"""
import re, os, glob, csv
import numpy as np

T = '/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2/relax_gauss'
OUT = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results_442/dilute_i2/seed_geometries'
os.makedirs(OUT, exist_ok=True)
RY = 1312.81


def cell_params(M):
    a, b, c = (np.linalg.norm(M[i]) for i in range(3))
    al = np.degrees(np.arccos(M[1] @ M[2] / (b * c)))
    be = np.degrees(np.arccos(M[0] @ M[2] / (a * c)))
    ga = np.degrees(np.arccos(M[0] @ M[1] / (a * b)))
    return a, b, c, al, be, ga


def positions(inp):
    cell = np.array([[float(x) for x in l.split()] for l in
                     inp.split('CELL_PARAMETERS angstrom\n')[1].split('ATOMIC_POSITIONS')[0].strip().splitlines()])
    pos = [l.split()[:4] for l in
           inp.split('ATOMIC_POSITIONS crystal\n')[1].split('K_POINTS')[0].strip().splitlines()]
    el = [p[0] for p in pos]
    fr = np.array([[float(v) for v in p[1:4]] for p in pos]) % 1.0
    return cell, el, fr


def final_positions(tag):
    p = f'{T}/{tag}.out'
    if not os.path.exists(p):
        return None
    txt = open(p, errors='ignore').read()
    if 'Begin final coordinates' not in txt:
        return None
    tail = txt[txt.index('Begin final coordinates'):]
    pm = re.search(r'ATOMIC_POSITIONS \(crystal\)\s*\n((?:\s*\S+\s+[-\d\.]+\s+[-\d\.]+\s+[-\d\.]+.*\n)+)', tail)
    return np.array([[float(v) for v in l.split()[1:4]] for l in pm.group(1).splitlines()]) % 1.0


def contacts(cell, el, fr):
    """(nearest heavy atom, nearest Y, nearest H) measured from the closer iodine"""
    d = fr[72:, None, :] - fr[None, :72, :]; d -= np.round(d)
    r = np.linalg.norm(d @ cell, axis=2)          # (2, 72)
    lab = [f'{e}{i + 1}' for i, e in enumerate(el[:72])]
    out = {}
    for name, sel in (('heavy', [i for i, e in enumerate(el[:72]) if e != 'H']),
                      ('Y', [i for i, e in enumerate(el[:72]) if e == 'Y']),
                      ('H', [i for i, e in enumerate(el[:72]) if e == 'H'])):
        best = None
        for k in range(2):
            j = min(sel, key=lambda j: r[k, j])
            if best is None or r[k, j] < best[0]:
                best = (r[k, j], lab[j], k)
        out[name] = best
    return out


rows = []
for inp_path in sorted(glob.glob(f'{T}/r*.in')):
    tag = os.path.basename(inp_path)[:-3]
    inp = open(inp_path).read()
    cell, el, fr = positions(inp)
    seed = tag.split('_', 1)[1]
    donor = ('carboxylate' if 'carboxylate' in seed else
             'phenolate' if 'phenolate' in seed else
             'hydroxyl' if seed.startswith('OH') else
             'arene' if seed.startswith('arene') else
             'pore' if 'pore' in seed else '?')
    cs = contacts(cell, el, fr)
    fr1 = final_positions(tag)
    co = contacts(cell, el, fr1) if fr1 is not None else None
    rows.append(dict(tag=tag, donor=donor, seed=cs, opt=co,
                     converged=os.path.exists(f'{T}/{tag}.done')))
    # ---- seed CIF ----
    a, b, c, al, be, ga = cell_params(cell)
    cnt, lab = {}, []
    for e in el[:-2]:
        cnt[e] = cnt.get(e, 0) + 1
        lab.append(f'{e}{cnt[e]}')
    lab += ['I1', 'I2']
    with open(f'{OUT}/{tag}_SEED.cif', 'w') as f:
        f.write(f'data_SEED_{tag}\n')
        f.write(f"_audit_creation_method  'INITIAL SEED geometry, before any optimisation: "
                f"the ATOMIC_POSITIONS of {tag}.in. Donor targeted by the seeding: {donor}. "
                f"Nearest heavy framework atom to either iodine: {cs['heavy'][1]} at {cs['heavy'][0]:.2f} A; "
                f"nearest Y: {cs['Y'][1]} at {cs['Y'][0]:.2f} A. "
                f"Framework = the 4x4x2-relaxed st geometry (frozen).'\n")
        f.write(f'_cell_length_a {a:.4f}\n_cell_length_b {b:.4f}\n_cell_length_c {c:.4f}\n')
        f.write(f'_cell_angle_alpha {al:.4f}\n_cell_angle_beta {be:.4f}\n_cell_angle_gamma {ga:.4f}\n')
        f.write("_symmetry_space_group_name_H-M 'P 1'\n_symmetry_Int_Tables_number 1\n")
        f.write('loop_\n_atom_site_label\n_atom_site_type_symbol\n')
        f.write('_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n')
        for l, e, x in zip(lab, el, fr):
            f.write(f'{l} {e} {x[0]:.6f} {x[1]:.6f} {x[2]:.6f}\n')

# ---- summary ----
print(f'{len(rows)} seed CIFs written to {OUT}\n')
print('SEED (before optimisation): what is the closest heavy atom, and how far is the nearest Y?')
print(f"{'donor targeted':13s} {'n':>3s}  {'closest heavy atom is Y':>24s}  {'median d(Y)':>11s}  {'median d(heavy)':>15s}")
for donor in ('arene', 'hydroxyl', 'phenolate', 'carboxylate', 'pore'):
    sel = [r for r in rows if r['donor'] == donor]
    if not sel:
        continue
    ny = sum(1 for r in sel if r['seed']['Y'][1].startswith('Y') and
             r['seed']['heavy'][1] == r['seed']['Y'][1])
    dy = np.median([r['seed']['Y'][0] for r in sel])
    dh = np.median([r['seed']['heavy'][0] for r in sel])
    print(f'{donor:13s} {len(sel):3d}  {ny:>3d}/{len(sel):<3d} {"":>16s}  {dy:11.2f}  {dh:15.2f}')

print('\nPER SEED: closest heavy atom before -> after (only seeds that converged are shown "after")')
print(f"{'job':32s} {'donor':11s} {'SEED: heavy':>14s} {'d(Y)':>6s}   {'OPT: heavy':>14s} {'d(Y)':>6s}")
for r in sorted(rows, key=lambda x: (x['donor'], x['tag'])):
    s, o = r['seed'], r['opt']
    so = f"{s['heavy'][1]:>10s} {s['heavy'][0]:4.2f}" if True else ''
    oo = f"{o['heavy'][1]:>10s} {o['heavy'][0]:4.2f}" if o else '   (not converged)'
    oy = f"{o['Y'][0]:4.2f}" if o else '  -  '
    print(f"{r['tag']:32s} {r['donor']:11s} {so} {s['Y'][0]:6.2f}   {oo} {oy}")

with open(f'{OUT}/seed_vs_optimised_contacts.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['job', 'donor_targeted', 'converged', 'seed_closest_heavy', 'seed_d_heavy_A',
                'seed_nearest_Y', 'seed_d_Y_A', 'opt_closest_heavy', 'opt_d_heavy_A',
                'opt_nearest_Y', 'opt_d_Y_A'])
    for r in sorted(rows, key=lambda x: (x['donor'], x['tag'])):
        s, o = r['seed'], r['opt']
        w.writerow([r['tag'], r['donor'], r['converged'],
                    s['heavy'][1], f"{s['heavy'][0]:.2f}", s['Y'][1], f"{s['Y'][0]:.2f}"] +
                   ([o['heavy'][1], f"{o['heavy'][0]:.2f}", o['Y'][1], f"{o['Y'][0]:.2f}"]
                    if o else ['', '', '', '']))
print(f'\nwrote {OUT}/seed_vs_optimised_contacts.csv')
