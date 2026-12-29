#!/usr/bin/env python3
"""QE inputs for the v2 (pore-seeded, clash-free) and v3 (on-ring pi-complex) seeds, on the
SAME footing as the Gaussian recovery pass, so all minima are directly comparable:

  PBE-D3(BJ) PAW, ecut 50/400 Ry, Gamma, occupations smearing GAUSS degauss 0.02,
  conv_thr 1e-6, etot_conv_thr 1e-5, forc_conv_thr 5e-3, nstep 200,
  framework frozen (if_pos 0 0 0), only the 2 iodines free.

Then the queue is rebuilt in the agreed priority order: v3 (on-ring, the question that
matters) -> v2 (pore-seeded) -> the v1 seeds that have not converged yet.
"""
import csv, glob, os, re
import numpy as np

G = '/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2/relax_gauss'
V2 = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results_442/dilute_i2/seeds_v2'
V3 = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results_442/dilute_i2/seeds_v3'
ST = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results/landscape_3variants/rd_empty_Yst.in'

st = open(ST).read()
cell_txt = ('CELL_PARAMETERS angstrom\n' +
            st.split('CELL_PARAMETERS angstrom\n')[1].split('ATOMIC_POSITIONS')[0])
fw_pos = st.split('ATOMIC_POSITIONS crystal\n')[1].split('K_POINTS')[0].strip().splitlines()
fw = [(l.split()[0], np.array([float(x) for x in l.split()[1:4]])) for l in fw_pos]
assert len(fw) == 72

TPL = """&CONTROL
  calculation = 'relax'
  prefix = 'g{tag}'
  outdir = './tmp_g{tag}'
  pseudo_dir = '/workspace/qe-7.5/pseudo'
  tprnfor = .true.
  tstress = .false.
  etot_conv_thr = 1.0d-5
  forc_conv_thr = 5.0d-3
  nstep = 200
/
&SYSTEM
  ibrav = 0
  nat = 74
  ntyp = 5
  ecutwfc = 50
  ecutrho = 400
  occupations = 'smearing'
  smearing = 'gauss'
  degauss = 0.02
  nspin = 1
  input_dft = 'pbe'
  vdw_corr = 'grimme-d3'
  dftd3_version = 4
/
&ELECTRONS
  conv_thr = 1.0d-6
  diagonalization = 'david'
  diago_david_ndim = 2
  mixing_mode = 'local-TF'
  mixing_beta = 0.2
  mixing_ndim = 16
  electron_maxstep = 300
/
&IONS
  ion_dynamics = 'bfgs'
/
ATOMIC_SPECIES
  C  12.011  C.pbe-n-kjpaw_psl.1.0.0.UPF
  H  1.008  H.pbe-kjpaw.UPF
  O  15.999  O.pbe-kjpaw.UPF
  Y  88.906  Y.pbe-spn-kjpaw_psl.1.0.0.UPF
  I  126.904  I.pbe-n-kjpaw_psl.1.0.0.UPF
"""


def write_input(tag, I_frac):
    with open(f'{G}/{tag}.in', 'w') as f:
        f.write(TPL.format(tag=tag))
        f.write(cell_txt)
        f.write('ATOMIC_POSITIONS crystal\n')
        for e, x in fw:
            f.write(f'  {e:<2s}  {x[0]:.10f}  {x[1]:.10f}  {x[2]:.10f}  0 0 0\n')
        for x in I_frac:
            f.write(f'  I   {x[0] % 1:.10f}  {x[1] % 1:.10f}  {x[2] % 1:.10f}  1 1 1\n')
        f.write('K_POINTS automatic\n  1 1 1 0 0 0\n')


def iodines_from_cif(p):
    rows = [l.split() for l in open(p).read().split('_atom_site_fract_z\n')[1].splitlines() if l.strip()]
    I = [np.array([float(v) for v in r[2:5]]) for r in rows if r[1] == 'I']
    assert len(I) == 2, p
    return I


v3, v2 = [], []
for row in csv.DictReader(open(f'{V3}/seeds_v3_index.csv')):
    cif = f"{V3}/{row['cif']}"
    h = row['h_above_plane_A'].replace('.', '')
    tag = f"v3_{int(row['#']):02d}_ring{row['ring']}_{row['face']}_{row['motif']}_h{h}"
    write_input(tag, iodines_from_cif(cif))
    v3.append(tag)
for row in csv.DictReader(open(f'{V2}/seeds_v2_index.csv')):
    cif = f"{V2}/{row['cif']}"
    dY = row['d_nearest_Y_A'].replace('.', '')
    tag = f"v2_{int(row['#']):02d}_{row['type'].replace('+', '')}_dY{dY}"
    write_input(tag, iodines_from_cif(cif))
    v2.append(tag)
print(f'wrote {len(v3)} v3 + {len(v2)} v2 inputs')

# ---- v1 seeds not yet converged ----
done = {os.path.basename(d)[:-5] for d in glob.glob(f'{G}/r*.done')}
v1 = [os.path.basename(p)[:-3] for p in sorted(glob.glob(f'{G}/r*.in'))
      if os.path.basename(p)[:-3] not in done]
print(f'v1 still to run: {len(v1)}')

queue = v3 + v2 + v1
for k in (0, 1):
    with open(f'{G}/lane{k}.list', 'w') as f:
        for t in queue[k::2]:
            f.write(t + '\n')
    print(f'lane{k}.list: {len(queue[k::2])} jobs, starts with {queue[k::2][:3]}')
print(f'\ntotal queue: {len(queue)} jobs (v3 {len(v3)} -> v2 {len(v2)} -> v1 {len(v1)})')
