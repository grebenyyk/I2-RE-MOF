#!/usr/bin/env python3
"""Recovery pass for the 57-seed dilute-I2 landscape: identical inputs, only the
SMEARING FUNCTION changed (Marzari-Vanderbilt -> Gaussian) at the same width 0.02 Ry.

Why: the first pass (campaign/dilute_i2/relax/) lost 52 of 57 seeds. Diagnosis
(2026-12-21, see campaign/dilute_i2/scf_test/):
  * `occupations='fixed'` is NOT the cure -- it DIVERGES on these seeds (best accuracy
    4.8e-2 Ry, oscillating 0.07<->1.6 Ry) because the gap is small and the occupation
    step function flips between iterations.
  * The culprit is the MV (cold-smearing) functional: its entropy kernel is
    non-monotonic, so the Newton search for E_F has multiple roots -> "Minimization
    algorithm failed to find Fermi energy: reverting to bisection" (up to 292 of 300
    iterations) -> stalled SCF.
  * Proof: the `arene` seed, same geometry, same degauss 0.02, conv_thr 1e-6 --
    MV: not converged in 300 iterations (best 1.85e-6, 292 Fermi failures);
    Gaussian: CONVERGED in 25 iterations, 0 Fermi failures.

Everything else is byte-identical to the first pass (ecut 50/400, PBE-D3(BJ), Gamma,
conv_thr 1e-6, etot 1e-5, forc 5e-3, nstep 200, framework frozen, only the 2 iodines
free), so this is a single-variable experiment: MV lost 52/57, Gaussian loses N/57.

All 57 seeds are re-run from their ORIGINAL seed geometries -- the 52 lost ones to
recover them, and the 5 that converged as a CONTROL (they must reproduce the same
minima, otherwise the new minima could be blamed on the functional).

Job order: the 10 Fermi-deadlock seeds first (fastest verdict on the cure), then the
rest, split alternately across the two GPU lanes.
"""
import os, re, csv, shutil

SRC = '/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2/relax'
DST = '/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2/relax_gauss'
os.makedirs(DST, exist_ok=True)

jobs = []
for f in sorted(os.listdir(SRC)):
    if not (f.startswith('r') and f.endswith('.in')):
        continue
    tag = f[:-3]
    out = f'{SRC}/{tag}.out'
    txt = open(out, errors='ignore').read() if os.path.exists(out) else ''
    it = txt.count('iteration #')
    ff = txt.count('Minimization algorithm failed')
    jobs.append({'tag': tag, 'seed': tag.split('_', 1)[1],
                 'converged_before': 'bfgs converged' in txt,
                 'fermi_rate': ff / max(it, 1)})
assert len(jobs) == 57, f'expected 57 seeds, found {len(jobs)}'
lost = [j for j in jobs if not j['converged_before']]
print(f'{len(jobs)} seeds: {len(jobs)-len(lost)} converged in the MV pass, {len(lost)} lost')

# Fermi-deadlock seeds first (the clearest test of the cure), then the rest
jobs.sort(key=lambda j: (not (j['fermi_rate'] > 0.20 and not j["converged_before"]), j['tag']))
lanes = [[], []]
for k, j in enumerate(jobs):
    j['lane'] = k % 2
    lanes[k % 2].append(j)

for j in jobs:
    s = open(f'{SRC}/{j["tag"]}.in').read()
    assert "smearing = 'mv'" in s and 'degauss = 0.02' in s, j['tag']
    t = s.replace("smearing = 'mv'", "smearing = 'gauss'")
    t = t.replace(f"prefix = '{j['tag']}'", f"prefix = 'g{j['tag']}'")
    t = t.replace(f"outdir = './tmp_{j['tag']}'", f"outdir = './tmp_g{j['tag']}'")
    assert "smearing = 'gauss'" in t and 'degauss = 0.02' in t and "'mv'" not in t
    with open(f'{DST}/{j["tag"]}.in', 'w') as fh:
        fh.write(t)

for k, lane in enumerate(lanes):
    with open(f'{DST}/lane{k}.list', 'w') as fh:
        for j in lane:
            fh.write(j['tag'] + '\n')
    print(f'lane{k}.list: {len(lane)} jobs, first 5: {[j["tag"] for j in lane[:5]]}')

with open(f'{DST}/gauss_rerun_manifest.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['job', 'seed', 'lane', 'converged_in_MV_pass', 'MV_fermi_fail_rate', 'role'])
    for j in jobs:
        w.writerow([j['tag'], j['seed'], j['lane'], j['converged_before'],
                    f'{j["fermi_rate"]:.2f}',
                    'control' if j['converged_before'] else 'recovery'])
print(f'wrote {len(jobs)} gauss inputs + manifest to {DST}')
print(f'deadlock-first order: {sum(1 for j in jobs if j["fermi_rate"] > 0.20 and not j["converged_before"])} '
      f'Fermi-deadlock seeds lead the queues')
