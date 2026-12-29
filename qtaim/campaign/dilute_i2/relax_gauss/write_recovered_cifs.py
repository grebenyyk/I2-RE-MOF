#!/usr/bin/env python3
"""CIFs of the recovered dilute-I2 minima, for visual inspection.

Reads every converged job (.done marker, written only on verified 'bfgs converged') in the
Gaussian recovery pass, takes the FINAL ATOMIC_POSITIONS from its .out, and writes one CIF
per minimum plus an index CSV.

Two gotchas honoured here:
  * fractional coordinates are normalised with f % 1.0 -- NEVER folded to [-0.5, 0.5),
    which jams half-cell atoms onto the framework and makes the structure look wrong;
  * the cell is taken from the .in, not from the CIF-style rounding of _cell_length_*,
    since QE's exact CELL_PARAMETERS is the authoritative one.

Footing (identical to the first MV pass except the smearing function):
PBE-D3(BJ) PAW, ecut 50/400 Ry, Gamma, conv_thr 1e-6, etot 1e-5, forc 5e-3,
occupations smearing GAUSS degauss 0.02, framework frozen (if_pos 0 0 0), 2 iodines free.
"""
import re, csv, os, glob
import numpy as np

T = '/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2/relax_gauss'
OUT = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results_442/dilute_i2/recovered_gauss'
os.makedirs(OUT, exist_ok=True)
RY_KJ = 1312.81
BOHR = 0.529177210563


def cell_params(M):
    a, b, c = (np.linalg.norm(M[i]) for i in range(3))
    al = np.degrees(np.arccos(M[1] @ M[2] / (b * c)))
    be = np.degrees(np.arccos(M[0] @ M[2] / (a * c)))
    ga = np.degrees(np.arccos(M[0] @ M[1] / (a * b)))
    return a, b, c, al, be, ga


rows = []
for done in sorted(glob.glob(f'{T}/*.done')):
    tag = os.path.basename(done)[:-5]
    txt = open(f'{T}/{tag}.out', errors='ignore').read()
    assert 'bfgs converged' in txt, f'{tag}: .done but not converged'

    # exact cell + species from the input
    inp = open(f'{T}/{tag}.in').read()
    cell = np.array([[float(x) for x in l.split()] for l in
                     inp.split('CELL_PARAMETERS angstrom\n')[1].split('ATOMIC_POSITIONS')[0].strip().splitlines()])
    # final geometry
    tail = txt[txt.index('Begin final coordinates'):]
    pm = re.search(r'ATOMIC_POSITIONS \(crystal\)\s*\n((?:\s*\S+\s+[-\d\.]+\s+[-\d\.]+\s+[-\d\.]+.*\n)+)', tail)
    pos = [l.split()[:4] for l in pm.group(1).splitlines()]
    el = [p[0] for p in pos]
    fr = np.array([[float(v) for v in p[1:4]] for p in pos])
    assert len(pos) == 74 and el[72:] == ['I', 'I'], tag
    fr = fr % 1.0                                   # normalise, do NOT fold

    # seed geometry, for the drift column
    bl0 = re.search(r'ATOMIC_POSITIONS \(crystal\)\s*\n((?:\s*\S+\s+[-\d\.]+\s+[-\d\.]+\s+[-\d\.]+.*\n)+)',
                    inp.split('ATOMIC_POSITIONS crystal\n')[0] + txt)
    seed = re.findall(r'ATOMIC_POSITIONS \(crystal\)\s*\n((?:\s*\S+\s+[-\d\.]+\s+[-\d\.]+\s+[-\d\.]+.*\n)+)', txt)[0]
    fr0 = np.array([[float(v) for v in l.split()[1:4]] for l in seed.splitlines()])

    E = float(re.findall(r'!\s+total energy\s+=\s+(-?\d+\.\d+)', txt)[-1])
    nstep = txt.count('Total force')
    d = fr[72] - fr[73]; d -= np.round(d)
    dii = float(np.linalg.norm(d @ cell))
    dr = (fr[72:] - fr0[72:]); dr -= np.round(dr)
    drift = float(np.linalg.norm(dr @ cell, axis=1).max())
    # nearest framework contacts
    dfr = fr[72:, None, :] - fr[None, :72, :]; dfr -= np.round(dfr)
    r = np.linalg.norm(dfr @ cell, axis=2)
    fwlab = [f'{e}{i + 1}' for i, e in enumerate(el[:72])]
    contacts = ' ; '.join(f'{fwlab[int(r[i].argmin())]} {r[i].min():.2f}'
                          for i in range(2))
    a, b, c, al, be, ga = cell_params(cell)

    # centroid MUST be taken on the unwrapped molecule: a bare mean of the two fractional
    # positions is meaningless when I2 straddles the periodic boundary (0.99 / 0.01 -> 0.5)
    mi = fr[73] - fr[72]; mi -= np.round(mi)          # min-image vector I1 -> I2
    centroid = fr[72] + 0.5 * mi
    TSm = re.findall(r'smearing contrib\. \(-TS\)\s*=\s*(-?\d+\.\d+)', txt)
    # d(I-I) > 3.5 A means the molecule fell apart onto separate metal sites: a
    # chemically different state, kept apart from the molecular minima everywhere
    dissoc = dii > 3.5
    rows.append(dict(tag=tag, E=E, F=E, TS=(float(TSm[-1]) if TSm else 0.0), dii=dii,
                     drift=drift, contacts=contacts, nstep=nstep, dissoc=dissoc,
                     centroid=centroid, seed=tag.split('_', 1)[1]))

E0 = min(r['E'] for r in rows if not r['dissoc'])   # molecular reference
# group into distinct sites by I2-centroid separation (>1.5 A = different pocket)
for r in rows:
    r['site'] = None
site_of = []                      # lowest-energy member of each distinct site
# dissociated states get no site id: they are not I2@site configurations
for r in rows:
    if r['dissoc']:
        r['site'] = -1
for r in sorted([x for x in rows if not x['dissoc']], key=lambda x: x['E']):   # site 0 = lowest
    for k, q in enumerate(site_of):
        d = r['centroid'] - q['centroid']; d -= np.round(d)
        if np.linalg.norm(d @ cell) < 1.5:        # same pocket, different orientation
            r['site'] = k
            break
    else:
        r['site'] = len(site_of)
        site_of.append(r)
nsites = len(site_of)

# ---- write the CIFs ----
for r in rows:
    tag, fr = r['tag'], None
    txt = open(f'{T}/{tag}.out', errors='ignore').read()
    inp = open(f'{T}/{tag}.in').read()
    cell = np.array([[float(x) for x in l.split()] for l in
                     inp.split('CELL_PARAMETERS angstrom\n')[1].split('ATOMIC_POSITIONS')[0].strip().splitlines()])
    tail = txt[txt.index('Begin final coordinates'):]
    pm = re.search(r'ATOMIC_POSITIONS \(crystal\)\s*\n((?:\s*\S+\s+[-\d\.]+\s+[-\d\.]+\s+[-\d\.]+.*\n)+)', tail)
    pos = [l.split()[:4] for l in pm.group(1).splitlines()]
    el = [p[0] for p in pos]
    fr = np.array([[float(v) for v in p[1:4]] for p in pos]) % 1.0
    a, b, c, al, be, ga = cell_params(cell)
    lab = []
    cnt = {}
    for e in el[:-2]:
        cnt[e] = cnt.get(e, 0) + 1
        lab.append(f'{e}{cnt[e]}')
    lab += ['I1', 'I2']
    audit = (
        f"Gaussian recovery pass: final geometry of {tag}.out "
        f"(PBE-D3(BJ) PAW 50/400 Ry, Gamma, smearing gauss 0.02 Ry, conv_thr 1e-6, "
        f"framework frozen at the 4x4x2-relaxed st geometry, only the 2 iodines free, "
        f"bfgs converged in {r['nstep']} steps). Seed = {r['seed']}, which migrated "
        f"{r['drift']:.2f} A from where it was seeded. "
        f"E = {r['E']:.5f} Ry, d(I-I) = {r['dii']:.3f} A, nearest contacts: {r['contacts']}. "
        f"Relative energy {(r['E']-E0)*RY_KJ:+.1f} kJ/mol vs the lowest recovered minimum"
    )
    with open(f'{OUT}/{tag}.cif', 'w') as f:
        f.write(f'data_dilute_I2_site{r["site"]}_{tag}\n')
        f.write(f"_audit_creation_method  '{audit}'\n")
        f.write(f'_diffracn_site  site{r["site"]}\n')
        f.write(f'_cell_length_a {a:.4f}\n_cell_length_b {b:.4f}\n_cell_length_c {c:.4f}\n')
        f.write(f'_cell_angle_alpha {al:.4f}\n_cell_angle_beta {be:.4f}\n_cell_angle_gamma {ga:.4f}\n')
        f.write("_symmetry_space_group_name_H-M 'P 1'\n_symmetry_Int_Tables_number 1\n")
        f.write('loop_\n_atom_site_label\n_atom_site_type_symbol\n')
        f.write('_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n')
        for l, e, x in zip(lab, el, fr):
            f.write(f'{l} {e} {x[0]:.6f} {x[1]:.6f} {x[2]:.6f}\n')

# ---- index ----
with open(f'{OUT}/recovered_sites_index.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['cif', 'site', 'state', 'seed_job', 'donor_group', 'dE_vs_lowest_kJ', 'E_tot_Ry', 'd_I-I_A',
                'drift_from_seed_A', 'bfgs_steps', 'nearest_framework_contacts'])
    for r in sorted(rows, key=lambda x: (x['site'], x['E'])):
        donor = 'carboxylate' if 'carboxylate' in r['seed'] else (
            'phenolate' if 'phenolate' in r['seed'] else (
                'hydroxyl' if r['seed'].startswith('OH') else (
                    'water' if 'water' in r['seed'] else 'arene')))
        w.writerow([f"{r['tag']}.cif", r['site'],
                    'dissociated' if r['dissoc'] else 'molecular', r['tag'], donor,
                    f"{(r['E']-E0)*RY_KJ:+.1f}", f"{r['E']:.5f}", f"{r['dii']:.3f}",
                    f"{r['drift']:.2f}", r['nstep'], r['contacts']])

# ---- adsorption energies (uniform Gaussian footing; references computed in this dir) ----
def _fe(p):
    t = open(p, errors='ignore').read()
    F = float(re.findall(r'!\s+total energy\s+=\s+(-?\d+\.\d+)', t)[-1])
    ts = re.findall(r'smearing contrib\. \(-TS\)\s*=\s*(-?\d+\.\d+)', t)
    return F, (float(ts[-1]) if ts else 0.0)
if os.path.exists(f'{T}/empty_gauss_ref.out') and os.path.exists(f'{T}/gas_gauss_ref.out'):
    Ffw, TSfw = _fe(f'{T}/empty_gauss_ref.out'); Fg, TSg = _fe(f'{T}/gas_gauss_ref.out')
    with open(f'{OUT}/recovered_adsorption_energies.csv', 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['cif', 'site', 'state', 'seed_job', 'dE_ads_F_kJ', 'dE_ads_internal_kJ', '-TS_Ry',
                    'E_tot_Ry', 'd_I-I_A', 'nearest_framework_contacts'])
        for r in sorted(rows, key=lambda x: (x['site'], x['E'])):
            dF = (r['F'] - Ffw - Fg) * RY_KJ
            dE = ((r['F'] - r['TS']) - (Ffw - TSfw) - (Fg - TSg)) * RY_KJ
            w.writerow([f"{r['tag']}.cif", r['site'],
                        'dissociated' if r['dissoc'] else 'molecular', r['tag'], f'{dF:.1f}', f'{dE:.1f}',
                        f"{r['TS']:+.5f}", f"{r['F']:.5f}", f"{r['dii']:.3f}", r['contacts']])
    print(f'adsorption energies written (F-based and internal-E based)')

nd = sum(1 for r in rows if r['dissoc'])
print(f'{len(rows)} CIFs written to {OUT}  ->  {nsites} distinct molecular sites '
      f'(centroid separation > 1.5 A), {nd} DISSOCIATED (d(I-I) > 3.5 A, no site id)')
print(f"\n{'site':>4} {'job':34s} {'dE kJ':>7s} {'d(I-I)':>7s} {'drift':>6s}  contacts")
for r in sorted(rows, key=lambda x: (x['site'], x['E'])):
    print(f"{r['site']:>4} {r['tag']:34s} {(r['E']-E0)*RY_KJ:7.1f} {r['dii']:7.3f} "
          f"{r['drift']:6.2f}  {r['contacts']}")
