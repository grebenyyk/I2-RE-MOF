# Dilute I₂@Y-MOF: the I–I Raman stretch at all 12 molecular sites

**12/12 sites complete.** One I₂ per cell, sited at each of the 12 distinct molecular pockets
found by the Gaussian recovery pass (`recovered_gauss/`), re-relaxed and given a full
finite-difference Hessian on one uniform footing.

Deposited 2026-12-29. Footing throughout: **PBE-D3(BJ) PAW, ecut 50/400 Ry, 4×4×2 Γ-centred,
MV smearing degauss 0.02 Ry, conv_thr 1e-9, framework frozen**, only the 2 iodines free.
Frequencies from a 6×6 mass-weighted dynamical matrix (2 I atoms × 3 Cartesian), central
finite differences at ±0.01 Å, 12 single-point force calculations per system. Relative
Raman activities from the bond-polarizability model (I–I stretch polarizability derivative).
With one I₂ per cell there is exactly one I–I bond, hence **one Raman-active band per site**;
the other five modes are the molecule's librations and translations against the framework and
carry no bond-stretch polarizability.

## The result

| family | sites | ν(I–I) cm⁻¹ | d(I–I) Å | E vs lowest | lowest external mode |
|---|---|---|---|---|---|
| **A** Y pocket | 0–3 | **168.85 – 168.92** | 2.7977 – 2.7979 | **+1.90 kJ/mol** | 28.3 – 28.4 |
| **B** flat on arene, h = 3.8 Å | 4–7 | **145.34 – 145.78** | 2.8563 – 2.8569 | **0.00** (global min) | 22.3 – 22.6 |
| **C** arene / O-side, no Y | 8–11 | **141.60 – 143.54** | 2.8340 – 2.8405 | **+24.9 to +25.1** | 8.3 – 11.0 |

Each family is internally tight — 0.07, 0.44 and 1.9 cm⁻¹ spread respectively — against a
27 cm⁻¹ spread across the whole set. The three groups are structural, not noise: the
frequencies cluster exactly where the sites cluster geometrically.

Per-site numbers, all six modes each, and the CIF of the exact Hessian geometry:
`dilute_sites_442.csv`, `raman_modes_dilute.csv`, `raman_sites/*.cif`.
Figures: `raman_sites_summary.png` (all 12 vs the experimental bands), `raman_spectra_dilute.png`
(per-site broadened spectra).

### 1. d(I–I) does not order these frequencies

Family C has a **shorter** bond than family B (2.834–2.841 Å vs 2.856 Å) yet a **lower**
frequency (141.6–143.5 vs 145.3–145.8). The three shortest bonds in the whole set — s10 2.8340,
s08 2.8393, s09 2.8405 — are the three **lowest** frequencies, not the highest. Bond length
orders the frequency *within* a family and fails *across* families.

What distinguishes C is the softness of its external modes: 8–11, 21, 31, 33 cm⁻¹, against
B's 22, 45, 48, 58 and A's 28, 34, 47, 68. A molecule held loosely in a floppy pocket has its
stretch mixed with, and red-shifted by, those librations, independent of how long the bond is.
Any model that predicts ν(I–I) from d(I–I) alone — a Badger's-rule fit, a bond-order argument —
will mis-rank these sites by up to 20 cm⁻¹.

### 2. The frequency does not track binding strength either

Family B, the **most strongly bound** (global minimum), sits in the *middle* of the frequency
range. Family A is 1.90 kJ/mol higher in energy and has the *highest* frequency. Family C is
25 kJ/mol higher and has the *lowest*. Stronger binding shortens the bond in A (2.798 Å, the
shortest of all) and stiffens the stretch; in B it lengthens it (2.856 Å, the longest) and
softens it. Two opposite responses to binding, which is why neither bond length nor binding
energy orders the three families on its own.

### 3. The energy ordering overturns the earlier landscape ranking

At 4×4×2 with MV 0.02, **family B (flat on arene, h = 3.8 Å) is the global minimum**, with the
Y pocket 1.90 kJ/mol above it and the weakly-bound arene/O-side sites 25 kJ/mol above. The
earlier Gamma/Gaussian survey (`recovered_gauss/README.md`) ranked the Y pocket (site 0) lowest
and sites 4–5 at +7.7 kJ/mol. **The ordering of the two deepest families is reversed** on the
tighter footing, and the reversal is small — 1.9 kJ/mol — so it should be read as "A and B are
close to degenerate", not as a robust re-ranking. Both are thermally accessible; family C is not.

### Relevance to the 160–170 cm⁻¹ window

Only **family A reaches it**, at 168.9 cm⁻¹, and A is the Y pocket — the site the original
seeding already found. Families B and C overshoot down to 141–146, into the polyiodide region
rather than onto the ~167 cm⁻¹ chain-bridged band. So a *single* dilute I₂ can be red-shifted
into the window, but only by yttrium, and the sites that bind most strongly (B) do not.

## Systematic you must carry with these numbers

**The smearing width is the dominant uncertainty, and it is common-mode.** Family A was also
computed at MV 0.04 (archived in `campaign/raman_dilute/mv004_reference/`):

| | d(I–I) Å | ν(I–I) cm⁻¹ |
|---|---|---|
| MV 0.04 | 2.9203 – 2.9205 | 138.41 – 138.54 |
| MV 0.02 | 2.7977 – 2.7979 | 168.85 – 168.92 |
| shift | −0.123 Å | **+30.4 to +30.5** |

0.02 Ry was chosen over 0.04 because σ/gap is 0.47–1.36 there against 0.85–2.7 at 0.04, and
−TS is 2–4× smaller — 0.04 over-populates the I–I σ*, lengthening the bond by 0.12 Å and
red-shifting by 30 cm⁻¹. But 30 cm⁻¹ is *larger than the 27 cm⁻¹ family spread*, so:

- the **family splittings and the ordering** are the trustworthy result;
- the **absolute scale** carries a common-mode uncertainty of order 30 cm⁻¹, because the width
  is not converged — only family A was tested at a second width, so "common-mode" is an
  extrapolation for B and C.

Caveats that follow from the protocol: the framework is frozen (no deformation term), and the
activities are a bond-polarizability model, not a full Raman tensor — intensities are
qualitative.

## How the 12 were obtained, and what went wrong

Every system's relaxation was **manually stopped at energy convergence**: dE/step fell below
etot_conv_thr = 1e-6 Ry while the residual force sat flat at the SCF noise floor (1.3–5.8e-4
Ry/Bohr against forc_conv_thr 1e-5). QE's bfgs needs *both* criteria, so it would have run to
nstep = 300. All SCF cycles in every run genuinely converged at 1e-9. The residual force does
not bias the Hessian — the central difference F(+d) − F(−d) cancels the constant term exactly.
Per-system record in each `rerelax.stopped`.

**Four SCF accuracy floors, all one artifact.** s08, s09, s10 and s11 each pinned at a
constant accuracy against conv_thr 1e-9 — 6.8e-6 (286 iterations), 1.05e-6 (273), 3.00e-7 (89)
and 1.11e-5 (125) respectively — which looks exactly like "the smearing width is too large for
the gap". It is not. Rebuilding the density from the atomic superposition *at the same
geometry*, with every other setting identical, converged in 43–44 iterations to below 1e-9 in
all four cases. **The floor is a density/mixing-history artifact; the cure is
`restart_from_scratch.py <tag>`, never a change of degauss.** This supersedes the earlier belief
that arene-like sites need MV 0.04.

**One 120 h HPC task limit.** It killed s10 and s11 mid-relaxation. Both were resumed with
`restart_mode='restart'` from their saved density and bfgs Hessian; the `.save` held a geometry
matching the last printed position block to 5e-11, so nothing was lost. s10 reproduced its
pre-crash energy to the last digit on the first SCF (1 iteration). s11 landed 1.26e-4 Ry
(0.17 kJ/mol) *lower*, with the force dropping 7.5e-3 → 3.4e-3 — the same MV-0.02 occupation
near-degeneracy, resolved onto the lower branch, which is the correct one to relax on.
Interrupted outputs are archived as `rerelax_<tag>_attempt1_interrupted.out`, the stalled
attempts as `rerelax_<tag>_attempt2_stalled.out`.

**s03 supersedes the s1_carbox58 pilot** (162.6 cm⁻¹ at 2.8190 Å). Same pocket, but the pilot
stopped 0.021 Å short of the true minimum, which is exactly the 6 cm⁻¹ difference. The uniform
campaign value is 168.9.

## Files

| file | what |
|---|---|
| `dilute_sites_442.csv` | the 12-site table: ν, d(I–I), E, dE, family, contacts, low mode, stop record |
| `raman_modes_dilute.csv` | all 72 modes with frequency, activity and stretch/libration/translation character |
| `raman_sites/*.cif` | 12 CIFs of the **exact geometries the Hessians were computed on**, named `<tag>_raman_nu<ν>.cif` |
| `raman_sites_summary.png/.pdf` | all 12 stretches vs the 202–203, ~167 and gas-214.5 cm⁻¹ references |
| `raman_spectra_dilute.png/.pdf` | per-site broadened spectra, 3×4 |
| `recovered_gauss/` | the 88-minimum landscape these 12 sites came from |
| `campaign/raman_dilute/mv004_reference/` | family A at MV 0.04, the width-sensitivity set |
| `campaign/raman_dilute/restart_from_scratch.py` | the SCF-floor cure, with its diagnosis in the docstring |

## Reproduce

`campaign/raman_dilute/`: `gen_site_rerelax.py` (stage-1 inputs from the landscape),
`raman_driver_dilute.py` (gen/run/status/hessian/raman), `run_lane.sh` (the 3-stage chain per
system; every stage idempotent, `.done` written only on verified convergence),
`write_raman_cifs.py`, `make_deliverables_dilute.py`, `restart_from_scratch.py`, `site_status.sh`.

Two lane-script gotchas, both learned here: pw.x must be given `< /dev/null` inside a
`while read` loop or it eats the lane list and the lane silently ends after one job; and never
put a `pkill -f <pattern>` in the same command line as a string matching that pattern — it
kills the invoking shell mid-sequence.
