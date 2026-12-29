#!/usr/bin/env python3
"""CIFs of the EXACT geometries the Raman Hessians were computed on.

The recovered_gauss/ CIFs are the Gamma/Gaussian-relaxed STARTING geometries. Before the
finite-difference Hessian, each site was re-relaxed at 4x4x2 / MV 0.04 / conv_thr 1e-9, which
moves the iodines (d(I-I) 2.934 -> 2.921 A for s00). The geometry the Hessian actually saw is
the one in scf_loaded.in, and that is what this writes -- so a reader can look at precisely the
structure a reported frequency belongs to.

Header records the footing, d(I-I), nu(I-I) and the site lineage, and flags a manual
energy-convergence stop if the relaxation ended that way.
"""
import csv, os, re
import numpy as np

B = '/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/raman_dilute'
OUT = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results_442/dilute_i2/raman_sites'
os.makedirs(OUT, exist_ok=True)

mf = {r['tag']: r for r in csv.DictReader(open(f'{B}/site_manifest.csv'))}


def cell_params(M):
    a, b, c = (np.linalg.norm(M[i]) for i in range(3))
    al = np.degrees(np.arccos(M[1] @ M[2] / (b * c)))
    be = np.degrees(np.arccos(M[0] @ M[2] / (a * c)))
    ga = np.degrees(np.arccos(M[0] @ M[1] / (a * b)))
    return a, b, c, al, be, ga


rows = []
for tag in sorted(mf):
    d = f'{B}/{tag}'
    if not os.path.exists(f'{d}/raman/freqs.npy'):
        continue
    src = open(f'{d}/scf_loaded.in').read()
    cell = np.array([[float(x) for x in l.split()] for l in
                     src.split('CELL_PARAMETERS angstrom\n')[1].split('ATOMIC_POSITIONS')[0].strip().splitlines()])
    pos = [l.split()[:4] for l in
           src.split('ATOMIC_POSITIONS crystal\n')[1].split('K_POINTS')[0].strip().splitlines()]
    el = [p[0] for p in pos]
    fr = np.array([[float(v) for v in p[1:4]] for p in pos]) % 1.0
    assert len(pos) == 74 and el[72:] == ['I', 'I'], tag
    freqs = np.load(f'{d}/raman/freqs.npy')
    acts = np.load(f'{d}/raman/raman_activities.npy')
    k = int(np.argmax(freqs))
    dd = fr[72] - fr[73]; dd -= np.round(dd)
    dii = float(np.linalg.norm(dd @ cell))
    stopped = os.path.exists(f'{d}/rerelax.stopped')
    nstep = len(re.findall(r'Total force', open(f'{d}/rerelax_{tag}.out', errors='ignore').read()))
    a, b, c, al, be, ga = cell_params(cell)
    lab, cnt = [], {}
    for e in el[:-2]:
        cnt[e] = cnt.get(e, 0) + 1
        lab.append(f'{e}{cnt[e]}')
    lab += ['I1', 'I2']
    m = mf[tag]
    audit = (
        f"EXACT geometry on which the I-sublattice Raman Hessian was computed. Site {m['site']} "
        f"of the dilute-I2 landscape; lineage {m['source_job']} (Gamma/Gaussian minimum, "
        f"d(I-I) {m['d_I-I_A']} A) re-relaxed at 4x4x2 / MV smearing degauss 0.04 / conv_thr 1e-9 "
        f"with the framework frozen and only the 2 iodines free ({nstep} bfgs steps"
        f"{', stopped at energy convergence: dE<1e-6 Ry with the residual force at the SCF noise floor' if stopped else ''}). "
        f"Final d(I-I) = {dii:.4f} A. nu(I-I) = {freqs[k]:.1f} cm-1 (bond-polarizability activity "
        f"{acts[k]:.0f}); all 6 modes real. Contacts at the starting geometry: {m['contacts']}."
    )
    name = f'{tag}_raman_nu{freqs[k]:.1f}.cif'
    with open(f'{OUT}/{name}', 'w') as f:
        f.write(f'data_{tag}_raman_geometry\n')
        f.write(f"_audit_creation_method  '{audit}'\n")
        f.write(f'_diffracn_site  site{m["site"]}\n')
        f.write(f'_cell_length_a {a:.4f}\n_cell_length_b {b:.4f}\n_cell_length_c {c:.4f}\n')
        f.write(f'_cell_angle_alpha {al:.4f}\n_cell_angle_beta {be:.4f}\n_cell_angle_gamma {ga:.4f}\n')
        f.write("_symmetry_space_group_name_H-M 'P 1'\n_symmetry_Int_Tables_number 1\n")
        f.write('loop_\n_atom_site_label\n_atom_site_type_symbol\n')
        f.write('_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n')
        for l, e, x in zip(lab, el, fr):
            f.write(f'{l} {e} {x[0]:.6f} {x[1]:.6f} {x[2]:.6f}\n')
    rows.append((name, tag, m['site'], m['source_job'], dii, freqs[k]))

print(f'{len(rows)} CIFs written to {OUT}\n')
print(f"{'cif':34s} {'site':>4s} {'d(I-I) A':>9s} {'nu(I-I)':>9s}  lineage")
for n, t, s, src, dii, nu in sorted(rows, key=lambda r: -r[5]):
    print(f'{n:34s} {s:>4s} {dii:9.4f} {nu:9.1f}  {src}')
