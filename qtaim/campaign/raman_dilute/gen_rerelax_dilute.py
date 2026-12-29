#!/usr/bin/env python3
"""Stage-1 inputs for the dilute Raman campaign: tight I-only re-relaxation of the
three dilute-I2 minima at the 4x4x2 mesh (the same footing as campaign/raman_442).

Geometry seed = the deposited CIFs in PBE_final_results_442/dilute_i2/ (verified to
be the exact final ATOMIC_POSITIONS of the Gamma relaxations r051/r003/r009, and the
framework block is bit-identical to the 4x4x2-relaxed rd_empty_Yst cell). Framework
atoms get if_pos 0 0 0; only the 2 iodines move, at conv_thr 1e-9 / forc 1e-5 Ry/bohr
(the Gamma relaxations were done at 1e-6 / 5e-3 -- far too loose for finite-difference
phonons). Occupations = smearing mv 0.02, the production footing of the dilute campaign
(the dilute cell is gapped: -TS = 0.9 kJ/mol at 442, so no Fermi-bisection floor).
"""
import math
import numpy as np

D = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results_442/dilute_i2'
ST = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results/landscape_3variants/rd_empty_Yst.in'
BASE = '/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/raman_dilute'
SYS = [('s1_carbox58', 'S1'), ('s2_arene1fb', 'S2'), ('s3_arene3fa', 'S3')]
SPECIES = [('C', 12.011, 'C.pbe-n-kjpaw_psl.1.0.0.UPF'),
           ('H', 1.008, 'H.pbe-kjpaw.UPF'),
           ('O', 15.999, 'O.pbe-kjpaw.UPF'),
           ('Y', 88.906, 'Y.pbe-spn-kjpaw_psl.1.0.0.UPF'),
           ('I', 126.904, 'I.pbe-n-kjpaw_psl.1.0.0.UPF')]
NAT = 74
DEGAUSS = 0.02

TPL = """&CONTROL
  calculation = 'relax'
  prefix = 'ramandil_{tag}_rerelax'
  outdir = './tmp_rerelax'
  pseudo_dir = '/workspace/qe-7.5/pseudo'
  tprnfor = .true.
  tstress = .true.
  etot_conv_thr = 1.0d-6
  forc_conv_thr = 1.0d-5
  nstep = 300
/
&SYSTEM
  ibrav = 0
  nat = {nat}
  ntyp = 5
  ecutwfc = 50
  ecutrho = 400
  occupations = 'smearing'
  smearing = 'mv'
  degauss = {degauss}
  nspin = 1
  input_dft = 'pbe'
  vdw_corr = 'grimme-d3'
  dftd3_version = 4
/
&ELECTRONS
  conv_thr = 1.0d-9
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
""" + ''.join(f'  {e}  {m:.3f}  {p}\n' for e, m, p in SPECIES)

# the exact st cell: taken from the canonical 4x4x2-relaxed empty-framework input,
# NOT from the CIF's rounded _cell_length_* / _cell_angle_beta (which lose ~1e-3 A
# in the c*cos(beta) component and would put the FD set on a slightly different cell)
st = open(ST).read()
cell = np.array([[float(x) for x in l.split()] for l in
                 st.split('CELL_PARAMETERS angstrom\n')[1].split('ATOMIC_POSITIONS')[0].strip().splitlines()])
fw = np.array([[float(x) for x in l.split()[1:4]] for l in
               st.split('ATOMIC_POSITIONS crystal\n')[1].split('K_POINTS')[0].strip().splitlines()])
assert cell.shape == (3, 3) and len(fw) == 72, (cell.shape, len(fw))

for tag, site in SYS:
    s = open(f'{D}/{site}_I2_one_per_cell.cif').read()
    lab = s.index('_atom_site_fract_z')
    fr = []
    for l in s[lab:].splitlines():
        q = l.split()
        if len(q) >= 5 and q[1] in ('C', 'H', 'O', 'Y', 'I'):
            fr.append((q[1], float(q[2]), float(q[3]), float(q[4])))
    assert len(fr) == NAT, (tag, len(fr))
    assert [e for e, *_ in fr[-2:]] == ['I', 'I'], 'the last 2 atoms must be the iodines'
    # the framework block must be the 4x4x2-relaxed st framework, atom for atom
    x = np.array([[a, b, c] for _, a, b, c in fr[:72]])
    assert np.abs(x - fw).max() < 1e-6, f'{tag}: framework is not rd_empty_Yst'
    with open(f'{BASE}/{tag}/rerelax_{tag}.in', 'w') as f:
        f.write(TPL.format(tag=tag, nat=NAT, degauss=DEGAUSS))
        f.write('CELL_PARAMETERS angstrom\n')
        for r in cell:
            f.write('  %.10f  %.10f  %.10f\n' % tuple(r))
        f.write('ATOMIC_POSITIONS crystal\n')
        for e, a, b, c in fr:
            free = '  1 1 1' if e == 'I' else '  0 0 0'
            f.write(f'  {e:<2s}  {a:.10f}  {b:.10f}  {c:.10f}{free}\n')
        f.write('K_POINTS automatic\n  4 4 2 0 0 0\n')
    nfree = sum(1 for e, *_ in fr if e == 'I')
    print(f'{tag}: rerelax_{tag}.in written ({nfree} free iodines, V={abs(np.linalg.det(cell)):.1f} A^3)')
