# Dilute-I2 landscape in Y-MOF (one I2 per cell) — the Gaussian recovery campaign

**88 converged minima, 0 lost, from 88 seeds.** 66 molecular I2@site configurations in
**12 distinct sites**, plus 22 in which the molecule **dissociated** onto two yttrium atoms.
Deposited 2026-12-23. Footing throughout: PBE-D3(BJ) PAW, ecut 50/400 Ry, **Gamma**,
occupations smearing **Gaussian degauss 0.02 Ry**, conv_thr 1e-6, framework frozen at the
4x4x2-relaxed st geometry, only the 2 iodines free.

## The three results

### 1. The smearing functional, not the occupations, lost the first landscape

The original 57-seed pass (`campaign/dilute_i2/relax/`) used Marzari-Vanderbilt smearing and
converged only 5/57. Diagnosis:

| same seed, same geometry, Gamma, conv_thr 1e-6 | outcome |
|---|---|
| MV, degauss 0.02 (original) | 300 iterations, **never converged**, 292 Fermi-search failures |
| **`occupations='fixed'`** | **diverges** — best 4.8e-2 Ry, oscillating 0.07 ↔ 1.6 Ry |
| MV, degauss 0.04 | converged, 25 iterations |
| **Gaussian, degauss 0.02** | **converged, 25 iterations, 0 Fermi failures** |

MV's cold-smearing entropy kernel is non-monotonic, so the Newton search for E_F has multiple
roots ("Minimization algorithm failed to find Fermi energy: reverting to bisection"). Changing
the *function* at the same width cures it; fixing the occupations makes it far worse because the
small-gap occupation step function flips between iterations.

Re-running all 57 with Gaussian gave **57/57 converged** — every seed MV lost, including all
10 hard Fermi deadlocks.

### 2. The original seeding was invalid, and the v1 result was confounded

`build_seeds.py` computed clearance as `d(I···framework) − r_vdw(framework)`, **omitting the
iodine's own van der Waals radius**, then allowed a further −0.30 Å. Consequence: **56 of 57
seeds started with an iodine 1.06–2.13 Å from a framework atom** — deep inside the covalent
shell (a proper I···O contact is ~3.5 Å). Every relaxation began by relieving a severe clash,
so "all minima are Y-coordinated" could not carry any conclusion. Two corrected seed families
were built (`seeds_v2/`, `seeds_v3/`) with the criterion
`d ≥ r_vdw(framework) + r_vdw(I) − 0.25 Å`.

### 3. With correct seeds, yttrium still wins — and the deep π-contact cleaves I2

| seed family | n | seeded distance from Y | outcome |
|---|---|---|---|
| **v2** clash-free, pushed as far from Y as the pore allows | 19 | 4.18–5.28 Å (median 5.03) | **0/19 stayed away**; all relaxed to d(Y) 3.08–3.34 Å |
| **v3** I2 lying ON a benzene ring | 12 | — | π-complex **never survives** (min drift 1.83 Å) |

**v3 is a clean structure–reactivity threshold, reproduced on 2 rings × 2 faces:**

| motif | ring 1 | ring 3 | fate |
|---|---|---|---|
| flat, h = 3.2 Å above the ring plane | A ✗, B ✗ | A ✗, B ✗ | **dissociated 4/4** |
| flat, h = 3.8 Å | A ✓, B ✓ | A ✓, B ✓ | molecular 4/4, all to the *same* product |
| leaning 60°, h = 3.2 | A ✓, B ✗ | A ✓, B ✓ | 3 molecular, 1 dissociated |

At 3.8 Å the ring only perturbs the molecule (d(I–I) 2.75 → 2.88 Å); at 3.2 Å the ring donation
into the I–I σ* cleaves it (d(I–I) → 5.19–5.27 Å). The framework's headroom above a ring caps
out at **4.65 Å**, so the dissociating geometry is only just reachable — which is presumably why
some I2 survives in the material at all. **Arene π-binding is not a stable terminus; it is the
entry channel to dissociation on the unsaturated Y sites.**

The axial (perpendicular) I2–arene complex is **sterically impossible** here: the near iodine
needs h ≥ 3.15 Å, which puts the far iodine at ≥ 5.90 Å, beyond the 4.65 Å ceiling. Rings 2 and 4
have no free space on either face at all.

## The 12 molecular sites

| site | n | dE_int (kJ/mol) | d(I–I) (Å) | d(Y) (Å) |
|---|---|---|---|---|
| 0 | 10 | 0.0 | 2.874–3.009 | 3.20–3.32 |
| 1–3 | 17 | +0.5 | 2.877–3.049 | 3.19–3.29 |
| 4–5 | 16 | +7.7 | **2.795–3.147** | 3.23–3.44 |
| 6 | 9 | +13.2 | 2.884–3.007 | 3.22–3.29 |
| 7 | 7 | +16.4 | 2.905–2.965 | 3.23–3.26 |
| 8–9 | 4 | +20.0 | 2.955–2.973 | 3.25–3.26 |
| 10 | 1 | +39.8 | 2.945 | 3.29 |
| 11 | 2 | +43.5 | 2.987–3.023 | 3.31–3.34 |

Sites 1–3 are symmetry copies of site 0 (the four on-ring h=3.8 products all landed there).
Sites 4–5 are the two-carboxylate-chelated pockets with the shortest bonds (2.795 Å); the
3.147 Å members of those sites are the near-dissociated hydroxyl-derived configurations.

## The dissociated state

22 of 88 seeds (25 %) gave **two iodines each capping a separate yttrium** at 3.05–3.09 Å,
d(I–I) 4.72–9.77 Å. The deepest dissociated states are **41 kJ/mol below the best molecular
minimum** (internal energy). These are *not* I2@site configurations: they have **no I–I bond and
therefore no I–I Raman stretch**, so they contribute lost intensity rather than a shifted band.
They are excluded from the site table and given `site = -1` in the CSVs.

## Files

| file | what |
|---|---|
| `*.cif` (88) | final converged geometry of every minimum, named by job; `_diffracn_site` holds the site id (-1 = dissociated) |
| `recovered_sites_index.csv` | site, state, job, donor group, dE, d(I–I), drift, contacts |
| `recovered_adsorption_energies.csv` | dE_ads from both F and internal energy, with the −TS term |
| `campaign_summary.json` | machine-readable summary |
| `../seeds_v2/`, `../seeds_v3/` | the corrected seed geometries (CIFs + index), before relaxation |
| `../seed_geometries/` | the **original v1 seed** geometries, with their actual closest contacts, and `seed_vs_optimised_contacts.csv` |

Energies: adsorption values are given both from F = E − TS (what QE prints) and from the
internal energy E. For these small-gap cells −TS is 3–24 kJ/mol and does **not** cancel against
the framework reference, so the internal-energy column is the physically meaningful one.
References, on the identical footing: bare st framework −2734.91248 Ry, relaxed gas I2
−757.80004 Ry.

## What is not settled

- **Raman on these sites is not yet computed.** s1 (MV 0.02, 4×4×2) gives ν(I–I) = 162.6 cm⁻¹ at
  d(I–I) = 2.819 Å. These 88 are Gamma-relaxed on the Gaussian surface; a like-for-like Raman set
  needs re-relaxation and Hessians on one common footing.
- **The framework is frozen** throughout, at the 4×4×2-relaxed st geometry. These are
  rigid-framework adsorption energies with no deformation term.
- **Gamma only.** The dilute cell is gapped (0.27–0.60 eV) so this is defensible for a survey,
  but the k-mesh was not convergence-tested for the new sites.

## Reproduce

`campaign/dilute_i2/relax_gauss/`: `build_gauss_rerun.py` (v1 → Gaussian),
`build_v2_v3_inputs.py` (v2/v3 inputs + queue), `run_lane.sh`, `resume.sh`, `status.sh`,
`write_recovered_cifs.py` (this deposit), `seed_vs_optimised.py` (v1 seed post-mortem).
Seed generators: `campaign/dilute_i2/seeds_v2/build_seeds_v2.py` + `curate_seeds_v2.py`,
`campaign/dilute_i2/seeds_v3/build_seeds_v3.py`.
Lane script note: pw.x must be given `< /dev/null` inside a `while read` loop, or it eats the
lane list and the lane silently ends after one job.
