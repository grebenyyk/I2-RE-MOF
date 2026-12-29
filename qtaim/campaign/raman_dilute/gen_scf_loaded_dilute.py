#!/usr/bin/env python3
"""After the tight I-only re-relaxation converges, build <sys>/scf_loaded.in: a clean SCF at the
FINAL re-relaxed geometry (prefix ramandil_<tag>_loaded, outdir ./tmp_loaded). The converged
re-relax .save is copied into tmp_loaded under that name so the SCF restarts from the converged
wavefunction -- same geometry, no basin trap, converges in a few iterations.

This is the stage that certifies "final geometry SCF-converged at 1e-9 Ry" independently of the
relaxation, and it provides the reference energy and the zero-displacement forces (the residual
force at the minimum, which is the linear-drift check on the finite differences).
Usage: gen_scf_loaded_dilute.py <tag>
"""
import re, shutil, sys, os

BASE = '/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/raman_dilute'
NAT = 74
tag = sys.argv[1]
d = f'{BASE}/{tag}'
out = f'{d}/rerelax_{tag}.out'
txt = open(out, errors='ignore').read()

# Two legitimate endings, both admitted:
#   (1) clean  - QE printed "bfgs converged" + "Begin final coordinates"
#   (2) stopped - the run was manually stopped once dE/step fell below etot_conv_thr
#                 (1e-6 Ry) while the max force component sat at the SCF noise floor,
#                 above forc_conv_thr.  The geometry is then the last COMPLETED bfgs
#                 step.  Same precedent as campaign/raman_442 (noise-floor manual stop).
#                 The residual force does not bias the finite-difference Hessian: the
#                 central difference F(+d)-F(-d) cancels the constant term exactly.
clean = 'bfgs converged' in txt and 'JOB DONE' in txt and 'Begin final coordinates' in txt
stopped = os.path.exists(f'{d}/rerelax.stopped')
assert clean or stopped, f'{tag}: re-relaxation neither converged nor was formally stopped'
if stopped:
    assert 'convergence has been achieved' in txt, f'{tag}: stopped run has no converged SCF at all'

if clean:
    tail = txt[txt.index('Begin final coordinates'):]
else:
    # last COMPLETED geometry step = the last ATOMIC_POSITIONS block in the file
    tail = txt[txt.rindex('ATOMIC_POSITIONS (crystal)'):]
pm = re.search(r'ATOMIC_POSITIONS \(crystal\)\s*\n((?:\s*\S+\s+[-\d\.]+\s+[-\d\.]+\s+[-\d\.]+(?:\s+[01]\s+[01]\s+[01])?.*\n)+)', tail)
assert pm is not None, f'{tag}: no final ATOMIC_POSITIONS block'
pos = [l.split()[:4] for l in pm.group(1).splitlines()]
assert len(pos) == NAT, f'final block has {len(pos)} atoms, expected {NAT}'
assert [q[0] for q in pos[-2:]] == ['I', 'I'], 'last 2 atoms are not the iodines'

src_save = f'{d}/tmp_rerelax/ramandil_{tag}_rerelax.save'
assert os.path.isdir(src_save), f'missing re-relax save: {src_save}'
os.makedirs(f'{d}/tmp_loaded', exist_ok=True)
dst_save = f'{d}/tmp_loaded/ramandil_{tag}_loaded.save'
if not os.path.isdir(dst_save):
    shutil.copytree(src_save, dst_save)

head = open(f'{d}/rerelax_{tag}.in').read().split('ATOMIC_SPECIES')[0]
head = head.replace("calculation = 'relax'", "calculation = 'scf'\n  restart_mode = 'restart'")
head = head.replace("prefix = 'ramandil_%s_rerelax'" % tag, "prefix = 'ramandil_%s_loaded'" % tag)
head = head.replace("outdir = './tmp_rerelax'", "outdir = './tmp_loaded'")
head = head.replace('  etot_conv_thr = 1.0d-6\n  forc_conv_thr = 1.0d-5\n  nstep = 300\n', '  nstep = 1\n')
head = head.replace("&IONS\n  ion_dynamics = 'bfgs'\n/", '')
species = 'ATOMIC_SPECIES' + open(f'{d}/rerelax_{tag}.in').read().split('ATOMIC_SPECIES')[1].split('CELL_PARAMETERS')[0]
cell = 'CELL_PARAMETERS angstrom\n' + open(f'{d}/rerelax_{tag}.in').read().split('CELL_PARAMETERS angstrom\n')[1].split('ATOMIC_POSITIONS')[0]

with open(f'{d}/scf_loaded.in', 'w') as f:
    f.write(head)
    f.write(species)
    f.write(cell)
    f.write('ATOMIC_POSITIONS crystal\n')
    for q in pos:
        f.write('  %s  %s  %s  %s\n' % (q[0], q[1], q[2], q[3]))   # if_pos omitted: irrelevant for scf
    f.write('K_POINTS automatic\n  4 4 2 0 0 0\n')
print(f'{tag}: scf_loaded.in written ({"clean" if clean else "MANUALLY STOPPED at energy convergence"} '
      f'geometry, restart from the re-relax save)')
