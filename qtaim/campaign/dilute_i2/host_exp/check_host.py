#!/usr/bin/env python3
"""Compare the relaxed solvated host with the crystallographic starting structure.

Writes a CIF of the relaxed structure (same labels/order as host_from_input.cif) and prints:
  - per-atom displacement (framework vs solvent), worst atoms
  - Y coordination before/after (water and DMF still bound?)
  - shortest unusual contacts
"""
import re, sys, collections
import numpy as np
sys.path.insert(0, '/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2')
Me = np.array([[17.021, 0, 0], [0, 9.904, 0], [9.048 * np.cos(np.radians(103.22)), 0, 9.048 * np.sin(np.radians(103.22))]])
D = '/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2/host_exp'
OUT = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results_442/dilute_i2'
cif = [l.split() for l in open(f'{D}/host_from_input.cif').read().split('_atom_site_fract_z\n')[1].splitlines() if l.strip()]
lab = [c[0] for c in cif]; el = [c[1] for c in cif]; x0 = np.array([[float(v) for v in c[2:5]] for c in cif])
txt = open(f'{D}/host_exp_relax.out', errors='ignore').read()
assert 'bfgs converged' in txt, 'relaxation has not converged'
for blk in reversed(txt.split('ATOMIC_POSITIONS (crystal)')[1:]):
    rows = [l.split() for l in blk.split('\n\n')[0].strip().splitlines()]
    if len(rows) == len(el): break
assert all(r[0] == e for r, e in zip(rows, el)), 'atom order changed'
x1 = np.array([[float(v) for v in r[1:4]] for r in rows])
E = re.findall(r'!\s+total energy\s+=\s+(-?\d+\.\d+)', txt)[-1]
disp = np.linalg.norm(((x1 - x0) - np.round(x1 - x0)) @ Me, axis=1)
site = np.array([re.match(r'[A-Z][a-z]?\d+', l).group(0)[:-len(re.search(r'\d+$', l).group(0))] for l in lab])
kind = np.array(['solvent' if s in ('C9', 'H3', 'O7', 'N1', 'C10', 'H4', 'H5', 'H6', 'C11', 'H7', 'H8', 'H9', 'O8', 'H11', 'H12') else 'framework' for s in site])
print(f'relaxed energy {E} Ry   bfgs steps {txt.count("Total force")}   SCF cycles {txt.count("convergence has been achieved")}')
for k in ('framework', 'solvent'):
    d = disp[kind == k]
    print(f'  {k:9s} n={len(d):3d}  displacement: median {np.median(d):.3f} A  max {d.max():.3f} A')
heav = np.array([e != 'H' for e in el])
print(f'  heavy atoms only: median {np.median(disp[heav]):.3f} A  max {disp[heav].max():.3f} A')
print('  largest displacements:', [(lab[i], round(float(disp[i]), 2)) for i in np.argsort(-disp)[:8]])
# ---- Y coordination ----
R = x1[:, None, :] - x1[None, :, :]; R -= np.round(R); R = np.linalg.norm(R @ Me, axis=2); np.fill_diagonal(R, 9)
R0 = x0[:, None, :] - x0[None, :, :]; R0 -= np.round(R0); R0 = np.linalg.norm(R0 @ Me, axis=2); np.fill_diagonal(R0, 9)
print('\nY coordination (O within 2.9 A), before -> after:')
for i in np.where(np.array(el) == 'Y')[0]:
    b = sorted((round(float(R0[i, j]), 2), site[j]) for j in np.where(R0[i] < 2.9)[0] if el[j] == 'O')
    a = sorted((round(float(R[i, j]), 2), site[j]) for j in np.where(R[i] < 2.9)[0] if el[j] == 'O')
    print(f'  {lab[i]:6s} {len(b)} O: {[x[1] + " " + str(x[0]) for x in b]}')
    print(f'         {len(a)} O: {[x[1] + " " + str(x[0]) for x in a]}')
# ---- short contacts ----
cut = {('C', 'C'): 1.35, ('C', 'N'): 1.25, ('C', 'O'): 1.20, ('O', 'H'): 0.85, ('C', 'H'): 0.90, ('N', 'H'): 0.85, ('O', 'O'): 2.2, ('O', 'N'): 2.2, ('C', 'C'): 1.35}
bad = sorted((round(float(R[i, j]), 2), lab[i], lab[j]) for i in range(len(el)) for j in range(i + 1, len(el))
             if el[i] != 'Y' and el[j] != 'Y' and R[i, j] < cut.get(tuple(sorted((el[i], el[j]))), 0))
print('\nshort contacts (non-bonded pairs below a safe distance):', bad or 'none')
with open(f'{OUT}/host_relaxed_from_input.cif', 'w') as f:
    f.write("data_LZY8_P1_solvated_host_relaxed\n")
    f.write("_audit_creation_method  'From the final ATOMIC_POSITIONS of host_exp_relax.out: Rietveld P1 host (framework + 4 DMF + 4 coordinated H2O), all atoms relaxed at fixed experimental cell, Gamma, PBE-D3(BJ), degauss 0.04'\n")
    f.write("_cell_length_a 17.021000\n_cell_length_b 9.904000\n_cell_length_c 9.048000\n")
    f.write("_cell_angle_alpha 90.0\n_cell_angle_beta 103.22\n_cell_angle_gamma 90.0\n")
    f.write("_symmetry_space_group_name_H-M 'P 1'\n_symmetry_Int_Tables_number 1\n")
    f.write("loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n")
    for l, e, x in zip(lab, el, x1):
        f.write(f'{l} {e} {x[0] % 1:.6f} {x[1] % 1:.6f} {x[2] % 1:.6f}\n')
print(f'\nwrote {OUT}/host_relaxed_from_input.cif')
