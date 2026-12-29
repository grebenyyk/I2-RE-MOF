#!/usr/bin/env python3
"""Final deliverables for the 12-site dilute-I2 Raman campaign.

Read-only vs the campaign outputs; writes tables + figures into
PBE_final_results_442/dilute_i2/, next to the per-site CIFs in raman_sites/.

Supersedes the 3-system pilot version of this script, which was scoped to
(s1_carbox58, s2_arene1fb, s3_arene3fa) and required 'bfgs converged'.  None of the
12 sites converged by QE's own criterion: every one was manually stopped once dE/step
fell below etot_conv_thr = 1e-6 Ry with the residual force flat at the SCF noise floor
(see each system's rerelax.stopped).  So the geometry and energy are taken from
scf_loaded.in/.out -- the tight SCF at the final geometry, i.e. exactly the geometry the
finite-difference Hessian was computed on.

With one I2 per cell there is exactly one I-I bond, so the bond-polarizability model gives
one Raman-active band per site (the I-I stretch); the other 5 modes are the molecule's
librations and translations against the frozen framework and carry no bond-stretch
polarizability.
"""
import csv
import os
import re

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

C = '/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/raman_dilute'
OUT = '/workspace/dimitry/calc/qe/i2_mof/PBE_final_results_442/dilute_i2'
os.makedirs(OUT, exist_ok=True)

RY_KJ = 1312.81
GAS_I2 = 214.5            # cm-1, gas-I2 validation of this same pipeline (campaign/raman_442)
EXP_INTACT = 202.5        # cm-1, experimental intact I2 in the MOF
EXP_BRIDGED = 167.0       # cm-1, experimental chain-bridged / I3-nucleation band

# Three structural families, defined by where the molecule sits -- and they turn out to be
# exactly the three frequency clusters, which is the campaign's main result.
FAMILY = {
    'A': ('Y pocket', '#2b6cb0'),
    'B': ('flat on arene, h = 3.8 A', '#e8a33d'),
    'C': ('arene / O-side, no Y', '#3ea66b'),
}
SYS = [('s00', 0, 'A'), ('s01', 1, 'A'), ('s02', 2, 'A'), ('s03', 3, 'A'),
       ('s04', 4, 'B'), ('s05', 5, 'B'), ('s06', 6, 'B'), ('s07', 7, 'B'),
       ('s08', 8, 'C'), ('s09', 9, 'C'), ('s10', 10, 'C'), ('s11', 11, 'C')]

MAN = {r['tag']: r for r in csv.DictReader(open(f'{C}/site_manifest.csv'))}


def hessian_geometry(tag):
    """(cell 3x3 A, frac (74,3), elements, E) at the geometry the Hessian saw."""
    txt = open(f'{C}/{tag}/scf_loaded.in', errors='ignore').read()
    cell = np.array([[float(x) for x in l.split()] for l in
                     txt.split('CELL_PARAMETERS angstrom\n')[1].split('ATOMIC_POSITIONS')[0].strip().splitlines()])
    pos = [l.split()[:4] for l in txt.split('ATOMIC_POSITIONS crystal\n')[1].split('K_POINTS')[0].strip().splitlines()]
    el = [p[0] for p in pos]
    fr = np.array([[float(v) for v in p[1:4]] for p in pos]) % 1.0    # normalise, do NOT fold
    assert len(pos) == 74 and el[72:] == ['I', 'I'], tag
    out = open(f'{C}/{tag}/scf_loaded.out', errors='ignore').read()
    assert out.count('convergence has been achieved') == 1, f'{tag}: stage-2 SCF not converged'
    E = float(re.findall(r'!\s+total energy\s+=\s+(-?\d+\.\d+)', out)[-1])
    return cell, fr, el, E


def d_ii(cell, fr):
    d = fr[72] - fr[73]
    d -= np.round(d)                       # min image: I2 can straddle the boundary
    return float(np.linalg.norm(d @ cell))


# ---------------- site table ----------------
geo = {}
for tag, site, fam in SYS:
    cell, fr, el, E = hessian_geometry(tag)
    geo[tag] = (cell, fr, E)
    assert el[72] == 'I' and el[73] == 'I'
E0 = min(geo[t][2] for t, _, _ in SYS)

with open(f'{OUT}/dilute_sites_442.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['site', 'system', 'family', 'environment', 'lineage', 'nearest_framework_contacts',
                'E_tot_Ry', 'dE_vs_lowest_kJ_mol', 'd_I-I_A', 'nu_I-I_cm-1',
                'red_shift_vs_gas_cm-1', 'lowest_external_mode_cm-1', 'bfgs_steps', 'stopped_at_energy_conv'])
    for tag, site, fam in SYS:
        cell, fr, E = geo[tag]
        f = np.load(f'{C}/{tag}/raman/freqs.npy')
        nu, low = float(f.max()), float(np.sort(f)[0])
        stopped = os.path.exists(f'{C}/{tag}/rerelax.stopped')
        nstep = len(re.findall(r'Total force', open(f'{C}/{tag}/rerelax_{tag}.out', errors='ignore').read()))
        m = MAN[tag]
        w.writerow([site, tag, fam, FAMILY[fam][0], m['source_job'], m['contacts'],
                    f'{E:.5f}', f'{(E - E0) * RY_KJ:+.2f}', f'{d_ii(cell, fr):.4f}', f'{nu:.2f}',
                    f'{GAS_I2 - nu:.1f}', f'{low:.1f}', nstep, stopped])
print(f'dilute_sites_442.csv: {len(SYS)} sites')

# ---------------- mode table ----------------
rows = []
for tag, site, fam in SYS:
    cell = np.load(f'{C}/{tag}/raman/cell.npy')
    Ifrac = np.load(f'{C}/{tag}/raman/I_frac_ref.npy')
    f = np.load(f'{C}/{tag}/raman/freqs.npy')
    a = np.load(f'{C}/{tag}/raman/raman_activities.npy')
    e = np.load(f'{C}/{tag}/raman/evecs.npy')
    u = (Ifrac[0] - Ifrac[1]); u -= np.round(u); u = (u @ cell) / np.linalg.norm(u @ cell)
    for k, ix in enumerate(np.argsort(f)[::-1]):
        d0, d1 = e[0:3, ix], e[3:6, ix]                  # mass-weighted, equal masses
        stretch = (d1 - d0) @ u / np.sqrt(2)
        perp = np.linalg.norm((d1 - d0) - ((d1 - d0) @ u) * u) / np.sqrt(2)
        common = np.linalg.norm(d0 + d1) / 2
        parts = sorted([(abs(stretch), 'I-I stretch'), (perp, 'libration'), (common, 'translation')],
                       reverse=True)
        char = parts[0][1]
        if parts[1][0] > 0.35:
            char += ' + ' + parts[1][1]
        rows.append((site, tag, fam, k + 1, round(float(f[ix]), 2), round(float(a[ix]), 2), char))
with open(f'{OUT}/raman_modes_dilute.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['site', 'system', 'family', 'mode#', 'freq_cm-1', 'rel_activity', 'character'])
    w.writerows(rows)
print(f'raman_modes_dilute.csv: {len(rows)} modes')

# ---------------- per-site spectra (3x4) ----------------
X = np.linspace(120, 235, 1400)
GAMMA = 5.0
fig, axes = plt.subplots(3, 4, figsize=(13.2, 9.0), sharex=True, sharey=True)
for ax, (tag, site, fam) in zip(axes.ravel(), SYS):
    f = np.load(f'{C}/{tag}/raman/freqs.npy')
    a = np.load(f'{C}/{tag}/raman/raman_activities.npy')
    d = d_ii(*geo[tag][:2])
    y = np.zeros_like(X)
    for fx, act_ in zip(f, a):
        if act_ < 0.5:
            continue
        y += act_ * np.exp(-((X - fx) ** 2) / (2 * GAMMA ** 2))
    y *= 1.0 / y.max()
    ax.fill_between(X, y, color=FAMILY[fam][1], alpha=0.55, lw=0)
    ax.plot(X, y, color=FAMILY[fam][1], lw=1.1)
    for x0, c in ((EXP_INTACT, '#e8a33d'), (EXP_BRIDGED, '#3ea66b')):
        ax.axvspan(x0 - 4, x0 + 4, color=c, alpha=0.18, lw=0)
        ax.axvline(x0, color=c, lw=0.6, ls=':')
    ax.axvline(GAS_I2, color='0.35', lw=0.8, ls='--')
    ax.set_title(f'{tag}  site {site}, family {fam}\n$d_{{I-I}}$ = {d:.3f} Å,  '
                 f'$\\nu_{{I-I}}$ = {f.max():.1f} cm$^{{-1}}$', fontsize=9)
    ax.set_xlim(120, 235)
    ax.set_ylim(0, 1.12)
    ax.set_xlabel('Raman shift (cm$^{-1}$)', fontsize=8.5)
axes[0, 0].set_ylabel('relative activity (norm.)', fontsize=9)
axes[1, 0].set_ylabel('relative activity (norm.)', fontsize=9)
axes[2, 0].set_ylabel('relative activity (norm.)', fontsize=9)
axes[0, 0].text(EXP_INTACT, 1.06, 'exp. 202–203', color='#b0730f', fontsize=7, ha='center')
axes[0, 0].text(EXP_BRIDGED, 1.06, 'exp. ~167', color='#22663f', fontsize=7, ha='center')
axes[0, 0].text(GAS_I2 + 1.5, 0.98, 'gas I$_2$ 214.5', color='0.35', fontsize=7, ha='left', va='top')
fig.suptitle('Dilute I$_2$@Y-MOF (one I$_2$ per cell): I–I stretch at 12 distinct sites, '
             'from 4×4×2 finite-difference Hessians\n'
             'PBE-D3(BJ) PAW 50/400 Ry, framework frozen, sticks broadened by 5 cm$^{-1}$', fontsize=11)
fig.text(0.99, 0.012, 'uniform MV smearing 0.02 Ry, conv 10$^{-9}$; activities = bond-polarizability model '
         '(one I–I bond per cell → a single active band per site)', ha='right', fontsize=7, color='0.35')
fig.subplots_adjust(left=0.06, right=0.99, top=0.88, bottom=0.06, wspace=0.05, hspace=0.42)
fig.savefig(f'{OUT}/raman_spectra_dilute.png', dpi=200)
fig.savefig(f'{OUT}/raman_spectra_dilute.pdf')
plt.close(fig)
print('raman_spectra_dilute.png/.pdf written')

# ---------------- summary: all 12 sites vs the experimental bands ----------------
fig, ax = plt.subplots(figsize=(9.2, 4.6))
for i, (tag, site, fam) in enumerate(SYS):
    f = np.load(f'{C}/{tag}/raman/freqs.npy')
    a = np.load(f'{C}/{tag}/raman/raman_activities.npy')
    k = int(np.argmax(a))
    d = d_ii(*geo[tag][:2])
    ax.add_patch(plt.Rectangle((i - 0.32, 130), 0.64, f[k] - 130, color=FAMILY[fam][1], alpha=0.80, lw=0))
    ax.text(i, f[k] + 2.0, f'{f[k]:.1f}', ha='center', va='bottom', fontsize=8,
            color=FAMILY[fam][1], fontweight='bold')
    ax.text(i, 132.5, f'{d:.3f}', ha='center', va='bottom', fontsize=6.8, color='white')
for x0, c, lab in ((EXP_INTACT, '#e8a33d', 'exp. intact I$_2$ (202–203)'),
                   (EXP_BRIDGED, '#3ea66b', 'exp. chain-bridged (~167)')):
    ax.axhspan(x0 - 3, x0 + 3, color=c, alpha=0.22, lw=0)
    ax.axhline(x0, color=c, lw=0.7, ls=':')
    ax.text(-0.55, x0 + 2.2, lab, color=c, fontsize=7.5, va='bottom', ha='left')
ax.axhline(GAS_I2, color='0.35', lw=0.9, ls='--')
ax.text(-0.55, GAS_I2 + 2.2, 'gas I$_2$ 214.5', color='0.35', fontsize=7.5, va='bottom', ha='left')
ax.set_xticks(range(12))
ax.set_xticklabels([f'{t}\nsite {s}' for t, s, _ in SYS], fontsize=7.5)
ax.set_ylabel('$\\nu_{I-I}$ (cm$^{-1}$)', fontsize=9.5)
ax.set_xlim(-0.6, 11.6)
ax.set_ylim(130, 232)
ax.set_title('I–I stretch across the 12 dilute-I$_2$ sites: three structural families\n'
             '(bar height = $\\nu_{I-I}$; white number inside = $d_{I-I}$ in Å)', fontsize=10.5)
handles = [plt.Rectangle((0, 0), 1, 1, color=FAMILY[k][1]) for k in 'ABC']
ax.legend(handles, [f'family {k}: {FAMILY[k][0]}' for k in 'ABC'],
          fontsize=8, loc='upper right', framealpha=0.9)
fig.subplots_adjust(left=0.075, right=0.99, top=0.84, bottom=0.14)
fig.savefig(f'{OUT}/raman_sites_summary.png', dpi=200)
fig.savefig(f'{OUT}/raman_sites_summary.pdf')
plt.close(fig)
print('raman_sites_summary.png/.pdf written')

print()
print(f"{'site':>4s} {'sys':5s} {'fam':3s} {'d(I-I)A':>9s} {'nu(I-I)':>8s} {'E (Ry)':>14s} "
      f"{'dE kJ/mol':>10s} {'lowest mode':>11s}")
for tag, site, fam in SYS:
    cell, fr, E = geo[tag]
    f = np.load(f'{C}/{tag}/raman/freqs.npy')
    print(f'{site:>4d} {tag:5s} {fam:3s} {d_ii(cell, fr):9.4f} {f.max():8.2f} {E:14.5f} '
          f'{(E - E0) * RY_KJ:+10.2f} {np.sort(f)[0]:11.1f}')
