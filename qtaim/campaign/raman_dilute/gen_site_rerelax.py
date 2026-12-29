#!/usr/bin/env python3
"""Stage-1 inputs for the Raman campaign on the 12 recovered dilute-I2 sites.

Geometry seed = the lowest-energy member of each of the 12 distinct molecular sites found by
the Gaussian recovery pass (campaign/dilute_i2/relax_gauss/, 88 converged minima -> 66
molecular in 12 sites + 22 dissociated). Read from the .out final ATOMIC_POSITIONS, not from
the CIF, to avoid 6-decimal rounding.

Footing = the s1_carbox58 protocol, i.e. the raman_442 protocol, so these are directly
comparable with the published polyiodide numbers:
  PBE-D3(BJ) PAW, ecut 50/400 Ry, 4x4x2 Gamma-centred mesh, MV smearing degauss 0.02,
  conv_thr 1e-9, etot_conv_thr 1e-6, forc_conv_thr 1e-5, framework frozen (if_pos 0 0 0),
  only the 2 iodines free.

Site 3 is s1_carbox58's site (r051). It is INCLUDED rather than skipped: relaxing it from the
recovered geometry with the identical protocol makes the whole set uniform, and if it
reproduces s1's geometry and 162.6 cm-1 that is a free consistency check on the pipeline.

Known risk (measured, not guessed): at MV 0.02 the arene-like sites floor at ~2e-8 Ry and never
reach conv_thr 1e-9 -- s2_arene1fb did exactly that. The proven remedy is MV 0.04 (converges in
35 iterations), but a mixed-width Hessian is invalid, so a system that floors must have its
WHOLE 12-SCF set regenerated at the new width. That is the raman_442 precedent (st 0.03,
act/actmol 0.04) and is applied per system, footnoted per system.
"""
import csv, os, re
import numpy as np

RG = '/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2/relax_gauss'
DEP = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results_442/dilute_i2/recovered_gauss'
BASE = '/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/raman_dilute'
ST = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results/landscape_3variants/rd_empty_Yst.in'
NAT = 74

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
  degauss = 0.02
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
  C  12.011  C.pbe-n-kjpaw_psl.1.0.0.UPF
  H  1.008  H.pbe-kjpaw.UPF
  O  15.999  O.pbe-kjpaw.UPF
  Y  88.906  Y.pbe-spn-kjpaw_psl.1.0.0.UPF
  I  126.904  I.pbe-n-kjpaw_psl.1.0.0.UPF
"""

# exact st cell from the canonical empty-framework input
st = open(ST).read()
cell = np.array([[float(x) for x in l.split()] for l in
                 st.split('CELL_PARAMETERS angstrom\n')[1].split('ATOMIC_POSITIONS')[0].strip().splitlines()])
fw = np.array([[float(x) for x in l.split()[1:4]] for l in
               st.split('ATOMIC_POSITIONS crystal\n')[1].split('K_POINTS')[0].strip().splitlines()])

# ---- site representatives ----
rows = [r for r in csv.DictReader(open(f'{DEP}/recovered_sites_index.csv')) if r['state'] == 'molecular']
by = {}
for r in rows:
    by.setdefault(int(r['site']), []).append(r)
manifest = []
for site in sorted(by):
    m = min(by[site], key=lambda r: float(r['dE_vs_lowest_kJ']))
    manifest.append(dict(site=site, job=m['seed_job'], dE=float(m['dE_vs_lowest_kJ']),
                         dii=m['d_I-I_A'], contacts=m['nearest_framework_contacts']))

order = []
for rec in manifest:
    tag = f's{rec["site"]:02d}'
    out = f'{RG}/{rec["job"]}.out'
    txt = open(out, errors='ignore').read()
    assert 'bfgs converged' in txt, rec['job']
    tail = txt[txt.index('Begin final coordinates'):]
    pm = re.search(r'ATOMIC_POSITIONS \(crystal\)\s*\n((?:\s*\S+\s+[-\d\.]+\s+[-\d\.]+\s+[-\d\.]+.*\n)+)', tail)
    pos = [l.split()[:4] for l in pm.group(1).splitlines()]
    assert len(pos) == NAT and [p[0] for p in pos[-2:]] == ['I', 'I'], rec['job']
    # the framework block must be the frozen st framework, atom for atom
    x = np.array([[float(v) for v in p[1:4]] for p in pos[:72]])
    assert np.abs(x - fw).max() < 1e-6, f'{tag}: framework is not rd_empty_Yst'
    os.makedirs(f'{BASE}/{tag}', exist_ok=True)
    with open(f'{BASE}/{tag}/rerelax_{tag}.in', 'w') as f:
        f.write(TPL.format(tag=tag, nat=NAT))
        f.write('CELL_PARAMETERS angstrom\n')
        for r in cell:
            f.write('  %.10f  %.10f  %.10f\n' % tuple(r))
        f.write('ATOMIC_POSITIONS crystal\n')
        for e, a, b, c in [(p[0], p[1], p[2], p[3]) for p in pos]:
            free = '  1 1 1' if e == 'I' else '  0 0 0'
            f.write(f'  {e:<2s}  {float(a):.10f}  {float(b):.10f}  {float(c):.10f}{free}\n')
        f.write('K_POINTS automatic\n  4 4 2 0 0 0\n')
    order.append(tag)
    print(f'{tag}: site {rec["site"]:2d} from {rec["job"]:34s} dE {rec["dE"]:+6.1f} kJ  d(I-I) {rec["dii"]} A')

# queue: two lanes, ordered by site energy so the deepest sites report first
for k in (0, 1):
    with open(f'{BASE}/site_lane{k}.list', 'w') as f:
        for t in order[k::2]:
            f.write(t + '\n')
    print(f'site_lane{k}.list: {order[k::2]}')

with open(f'{BASE}/site_manifest.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['tag', 'site', 'source_job', 'dE_vs_lowest_kJ', 'd_I-I_A', 'contacts'])
    for rec in manifest:
        w.writerow([f's{rec["site"]:02d}', rec['site'], rec['job'], rec['dE'], rec['dii'], rec['contacts']])
print(f'\n12 stage-1 inputs written; queue = {len(order)} systems')
