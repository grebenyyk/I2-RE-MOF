#!/usr/bin/env python3
"""Restart a stalled stage-1 relaxation from its own last geometry, with a FRESH density.

WHY THIS EXISTS
  At MV degauss 0.02 some sites pin at an SCF accuracy floor (s08: 6.8e-6 Ry for 286 iterations;
  s09: 1.05e-6 Ry) and never reach conv_thr 1e-9. That looks like the smearing width being too
  large for the gap, but it is NOT: rebuilding the density from the atomic superposition at the
  EXACT SAME geometry converges cleanly (s08: 43 iterations to 8.5e-10, monotonic, no floor).
  The floor is a density/mixing-history artifact, so the cure is restart_mode='from_scratch'
  and NOT a change of degauss -- which would have changed the physics and forced the whole
  12-SCF Hessian to be regenerated at the new width.

WHAT IT DOES
  Takes the LAST ATOMIC_POSITIONS block QE printed in the .out (the geometry the stalled SCF
  cycle was running on, i.e. the most advanced point reached), and writes it back into the
  stage-1 input with every other setting byte-identical. Archives the stalled run first.

  QE prints frozen atoms with their if_pos columns but OMITS them for free atoms, so the two
  iodines come back as 4 fields and their `1 1 1` has to be restored by hand. Forgetting this
  silently produces a relaxation with the iodines frozen too.

usage: restart_from_scratch.py <tag>      (e.g. s09)
"""
import re
import sys
import numpy as np

T = '/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/raman_dilute'
tag = sys.argv[1]
d = f'{T}/{tag}'
inp, out = f'{d}/rerelax_{tag}.in', f'{d}/rerelax_{tag}.out'
arc_out, arc_in = f'{d}/rerelax_{tag}_attempt1_stalled.out', f'{d}/rerelax_{tag}_attempt1.in'

POS = r'ATOMIC_POSITIONS \(crystal\)\s*\n((?:\s*\S+\s+[-\d\.]+\s+[-\d\.]+\s+[-\d\.]+.*\n)+)'

# ---- archive the stalled attempt: the floor is evidence, keep it ----
# Never clobber an earlier archive. A system can stall more than once, and the earlier
# archive may have a different suffix (s10 had attempt1_interrupted.out from a node death
# before it produced a stalled one), so scan every attempt*N* file for this tag.
import glob, os
prior = [int(m) for f in glob.glob(f'{d}/rerelax_{tag}_attempt*')
         for m in re.findall(r'_attempt(\d+)', f)]
n = max(prior, default=0) + 1
arc_out = f'{d}/rerelax_{tag}_attempt{n}_stalled.out'
arc_in = f'{d}/rerelax_{tag}_attempt{n}.in'
assert not os.path.exists(arc_out) and not os.path.exists(arc_in)

stalled = open(out, errors='ignore').read()
open(arc_out, 'w').write(stalled)
old = open(inp).read()
open(arc_in, 'w').write(old)

cyc = stalled.split('convergence has been achieved')
acc = [float(v) for v in re.findall(r'estimated scf accuracy\s+<\s+([\d.E+-]+)', cyc[-1])]
blocks = re.findall(POS, stalled)
assert blocks, f'{tag}: no ATOMIC_POSITIONS block in the output'
pos = [l.split() for l in blocks[-1].strip().splitlines()]
assert len(pos) == 74 and [p[0] for p in pos[-2:]] == ['I', 'I'], f'{tag}: unexpected position block'
for p in pos:
    if len(p) == 4:                       # free atom -- QE dropped if_pos, put it back
        assert p[0] == 'I', p
        p += ['1', '1', '1']

# ---- rebuild the input: identical footing + from_scratch, nothing else ----
head = old.split('ATOMIC_POSITIONS crystal')[0]
tail = old.split('K_POINTS')[1]
# a resume after a node death leaves restart_mode='restart' behind -- replace it, since
# restarting from the saved density is exactly the thing that is failing here
if 'restart_mode' in head:
    head = re.sub(r"restart_mode\s*=\s*'\S+'", "restart_mode = 'from_scratch'", head)
else:
    head = head.replace("  calculation = 'relax'",
                        "  calculation = 'relax'\n  restart_mode = 'from_scratch'")
assert "restart_mode = 'from_scratch'" in head
assert head.count('restart_mode') == 1, f'{tag}: duplicate restart_mode'

with open(inp, 'w') as f:
    f.write(head + 'ATOMIC_POSITIONS crystal\n')
    for p in pos:
        f.write('  {:<2s}  {}  {}  {}  {} {} {}\n'.format(*p))
    f.write('K_POINTS' + tail)

# ---- verify: the framework is untouched, and only the iodines moved ----
new = open(inp).read()
# +1 line only when restart_mode was INSERTED; replacing an existing one keeps the count
assert len(new.splitlines()) == len(old.splitlines()) + (0 if 'restart_mode' in old else 1)
op = [l.split() for l in re.findall(POS.replace('\\(crystal\\)', 'crystal'), old)[0].strip().splitlines()]
a = np.array([[float(v) for v in p[1:4]] for p in op])
b = np.array([[float(v) for v in p[1:4]] for p in pos])
assert np.abs(a[:72] - b[:72]).max() == 0.0, f'{tag}: framework moved -- refusing'
assert [p[4:] for p in pos[-2:]] == [['1'] * 3] * 2
assert [p[4:] for p in pos[:72]] == [['0'] * 3] * 72

dr = b[72:] - a[72:]; dr -= np.round(dr)
print(f'{tag}: archived -> {arc_out.split('/')[-1]}')
print(f'  stalled cycle: {len(acc)} iterations, floor {min(acc):.2e} Ry (conv_thr 1e-9)')
print(f'  restarting from the geometry it reached; iodines moved {np.round(np.abs(dr).max(), 4)} frac')
print(f'  footing unchanged except + restart_mode = from_scratch; framework frozen and identical')
