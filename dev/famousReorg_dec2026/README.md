# dev/famousReorg_dec2026 — reorganisation of the gallery (famousEquations, BCs, Nitsche, famousProblems)

Claude-authored, from 28 Dec 2026. **Phase A**: everything in this mirror, nothing in `src/`. **Phase B**: each step
is proposed to N. Fuji with its diff, and goes to `src/` only after his OK.

The proposal, with N. Fuji's decisions and the full name table, is
`~/IPGP Dropbox/nobuaki fuji/Applications/Overleaf/What_cant_we_do_with_flexOPT/proposal_famousEquations_reorg.md`.
Earlier versions are in `~/flexOPT_backups_20261223/`.

## Decisions (N. Fuji, 28 Dec 2026)

- Names: `elastic` instead of `sismo`, so that `viscoelastic` fits; a `Homo` version for every case and dimension,
  except the 1-D spherical entries (their r², r weights stay fields, so a Homo recipe would not be cheaper).
- Signs: the src sign everywhere, ERT and Poisson included.
- Files: everything in `famousEquations.jl`.
- Order: Nitsche into src before `famousProblems.jl`.
- ω, l, m: never symbolic. When their values are coupled (rotation, lateral heterogeneity, …), the problem is one
  block system (`ParameterCoupling`, `assembleCoupled`).
- Method: build the whole mirror in dev, verify it, then move to src step by step.

## Layout

| file | role |
|---|---|
| `motorsOPT/famousEquations_newBlock.jl` | new entries, rules R1–R4, generic `homogenizedEntry`, 2.5-D registration, aliases, frozen legacy list |
| `motorsOPT/famousBoundaryConditions_newBlock.jl` | BCs with mass fields (`_m`), 1-D welded and fluid–Q BCs, 3-D u–p BCs |
| `motorsOPT/famousProblems.jl` | `FamousProblem` types, gallery, `problemMassFields`, `assembleCoupled`, `describeProblem` |
| `cutCells/nitscheInterfaces.jl` | `nitscheBoundaryScheme`, `nitscheBoundaryRows`, boundary moments 1-D/2-D, `nitscheWeldedBlocks`, `nitscheFluidSolidBlocks` |
| `tools/makeMirror.jl` | writes `motorsOPT/famousEquations.jl` and `famousBoundaryConditions.jl` (src + new block, entries renamed); with `root DIR` it also builds a test root (a copy of src with the mirror files and includes) |
| `tools/aliasTable.jl` | old → new names (for the checks) |
| `checks/entries.jl`, `compareEntries.jl` | every entry builds; the src names give the same entry text in the mirror |
| `checks/recipes.jl`, `compareRecipes.jl` | recipes old vs new: A_new = −A_old (ρω² = −ω²ρ), Γ equal, renamed entries bit-identical, affine form |
| `checks/nitscheBar1D.jl` | the dev Nitsche rows vs `flexOPT.nitsche*`, and the 1-D two-layer bar with the new entry |

## Running

```sh
S=<scratch dir>; julia dev/famousReorg_dec2026/tools/makeMirror.jl root $S/famousReorgRoot
FLEXOPT_ROOT=$S/famousReorgRoot ENTRIES_OUT=$S/entries_mirror.jls NAMES_FILE=all julia --project=. -t 1 dev/famousReorg_dec2026/checks/entries.jl
RECIPE_SIDE=new FLEXOPT_ROOT=$S/famousReorgRoot RECIPE_OUT=$S/recipes_new.jls julia --project=. -t 1 dev/famousReorg_dec2026/checks/recipes.jl
RECIPE_SIDE=old FLEXOPT_ROOT=$PWD RECIPE_OUT=$S/recipes_old.jls julia --project=. -t 1 dev/famousReorg_dec2026/checks/recipes.jl
FLEXOPT_ROOT=$S/famousReorgRoot RECIPE_DIR=$S julia --project=. -t 1 dev/famousReorg_dec2026/checks/compareRecipes.jl
FLEXOPT_ROOT=$S/famousReorgRoot julia --project=. -t 1 dev/famousReorg_dec2026/checks/nitscheBar1D.jl
```

The test root path must contain `famousReorgRoot`, because makeMirror deletes it before rebuilding.

## Status (28 Dec 2026)

- **Entries:** 235 entries build in the mirror (rerun 28 Dec 15:34), with no method overwritten. The 79 src names give identical entry text (renamed, alias, frozen).
- **3-D entries of 23 Dec (Stokes, A–Ψ induction iso/VTI, heat with advection, commit 6286057 on main):** missing from the mirror until 28 Dec 15:30; makeMirror now takes everything f596d7d appends (from the "Caroline plate" header). They build. Plan of step B1: `B1_plan.md`.
- **Step B1 done (28 Dec, N. Fuji's OK):** `src/motorsOPT/famousEquations.jl` = the mirror; backup `~/flexOPT_backups_20261223/famousEquations.jl.pre_B1_20261228`; checks in `B1_plan.md` (235 entries, 79 names identical, 30 recipes identical, CMAME bench1D bit-identical before/after). Not committed.
- **Step B2 done (28 Dec, N. Fuji's OK on the card "Oui, B2 dans ce worktree", 16:40):** `src/motorsOPT/famousBoundaryConditions.jl`
  = the old file, unchanged byte for byte, followed by `famousBoundaryConditions_newBlock.jl` (539 lines, +241 lines). Backup:
  `~/flexOPT_backups_20261223/famousBoundaryConditions.jl.pre_B2_20261228`. Not committed. Checks (`checks/bcs.jl`, `checks/upOperatorDump.jl`,
  real root against a test root holding the backup):
  - flexOPT loads; the 17 BCs build (11 before);
  - the 11 old ones give the same text;
  - `fluidSolidUPFreq2D_m` and `oceanMassLoadFreq2D_m` equal their ω versions symbolically;
  - no code in src, dev/japanTrench_dec2026 or the flute (dev/geodynamica_dec2026, modal) calls the BC gallery, and the src
    u + p cut operator (japanTrench path, 20° tilt, 24 × 20, 1440 × 1440) is identical before and after B2 at 0.1 and 0.3 Hz
    (difference 0, constrained rows equal).
- **Step B3 done (28 Dec, N. Fuji's OK on the card "Oui, B3 dans ce worktree", 16:58):** new file
  `src/cutCells/nitscheInterfaces.jl` = `cutCells/nitscheInterfaces.jl` of this mirror (only the three header lines changed),
  and two lines in `src/cutCells/cutCells.jl` that include it after ghostBoundaries.jl (backup
  `~/flexOPT_backups_20261223/cutCells.jl.pre_B3_20261228`). No existing function changed. Not committed. Checks on the real root:
  - flexOPT loads; the geometry-only load of cutCells (dev/cutCells/run.jl) still works;
  - `checks/nitscheBar1D.jl`: dev boundaryRows vs `flexOPT.nitscheBoundaryRows` identical (max |Δ| 0); 1-D two-layer bar with
    `1DelasticSHFreqHetero`: static rows 6.4e-16 / 7.3e-16, errors 2.119e-1 … 6.997e-5 at ppw 6–32, the same as before B3;
  - `checks/nitscheCMBICB.jl` (light): on circles of CMB-like and ICB-like radius (32.8 and 11.5 cells), dev boundaryMoments2D
    (the one spherical25DLayered.jl uses) and `flexOPT.nitscheBoundaryMoments2D` are identical for p = 2, 3, 5; the welded
    combination of boundaryMomentTerms25D equals `nitscheWeldedBlocks(…; symmetric = false)` (max |Δ| 0).
- **Step B4 done (28 Dec, N. Fuji's OK on the card "Oui, B4 dans ce worktree", 17:07):** new file `src/motorsOPT/famousProblems.jl`
  (the mirror, only the three header lines changed) and one include line in `src/flexOPT.jl` after fluidSolidCut.jl (backup
  `~/flexOPT_backups_20261223/flexOPT.jl.pre_B4_20261228`). Checks on the real root (`checks/problems.jl`, `assembleProblem1D.jl`,
  `assembleProblemUP.jl`): flexOPT loads; the 11 problems build with all their entries and BCs; describeProblem prints;
  problemMassFields as expected; assembleCoupled vs the dense reference max |Δ| 0; assembleProblem 1-D bar 2.119e-1 … 6.997e-5
  at ppw 6–32 (as before); assembleProblem u + p vs the direct src call, tilted sea floor, 1440 × 1440: |Δ|max 0 at 0.1 and 0.3 Hz.
  With B4 the four phase-B steps are in src; dev/famousReorg_dec2026 keeps the checks and the history.
- **Anisotropic block:** since 28 Dec, makeMirror appends the anisotropic entries of the local main commit f596d7d (`VTI_REV`; read with `git show`, nothing merged here) after the src content.
  Their alias line for `3DelasticTimeAnisoHetero` is dropped, because the mirror renames the entry itself (one definition). `3DelasticTimeAnisoHomo` comes from that block, not from `homogenizedEntry`.
  Before B1, the src base must be the famousEquations.jl of f596d7d plus this worktree's changes.
- **Recipes:** 26 old/new pairs checked.
  - SH 1-D (Hetero, Homo), spherical SH, SH src, P-SV, fluid, and ERT 2.5-D: |A_new + A_old|/|A_old| ≤ 3e-16, Γ equal.
  - 2-D P-SV frequency, 2-D acoustic, 2-D radar, 2.5-D MT m2 OPT5: bit-identical.
  - All new recipes are affine; the old 1-D ones were `Num`. Build time is only 1.1–2× shorter.
- **Poisson:** identical at `centre`, but different at `:all` (19–130 %).
  - Cause, verified: the legacy entries pass through `mySimplify`, i.e. `expand_derivatives`, so they discretise
    κ′T′ + κT″. With the same expansion the new sign matches to 0.
  - The new entries keep the divergence form (natural flux, needed for Nitsche). **Decided by N. Fuji (card, 28 Dec 08:36): divergence form; the legacy entries stay frozen for CMAME.**
- **Nitsche:** `flexOPT.nitsche*` rows are identical to the dev ones.
  - 1-D bar with `1DelasticSHFreqHetero`: static check 6e-16; convergence 7.0e-5 at 32 ppw, order 4.2–5.1,
    identical to the dev entry `1DbmFreq`.
- **BCs:** the 17 BCs of the mirror build. The `_m` variants equal the ω versions symbolically once ρfω² = −ρf ω²
  (and mwh = −ω² ρw h) is substituted (`checks/problems.jl`).
- **famousProblems:** the 11 problems build and all their entries and BCs exist.
  `problemMassFields` is right, `assembleCoupled` equals a dense reference (difference 0), and `describeProblem`
  prints the composition.
- **A5:** the entry `1DsphericalElasticPSVFreqIsoSelfGravityHetero` is written. flexOPT's natural weak form of it
  equals −(the sgSystem element integrand of `selfGravSphere.jl`) in all 9 blocks U/V/P × U/V/P, within 8e-16
  (relative, per block, 5 random draws; `checks/selfGravityWeakForm.jl`). Its OPT5 recipe is affine (25 s).
  The surface term −(l+1) a P/(4πG) belongs to the problem's boundary.
- **1-D spherical system (PREM, OPT5, near-boundary family `:clippedFamily`, h = 100 km), `checks/spherical1Dsystem.jl`:**
  the whole global system of `dev/spherical1Delastic` is built with the old dev entries and with the new ones.
  For the new ones, the ω slot is removed and the mass slot of the Ω² set is negated.
  - SH: T, H0, Hk, HΛ of the new system equal −(old) within 1.5e-16.
  - P-SV with the fluid core (solid–fluid G&O coupling numerical): within 2.3e-16.
  - One solve with the R2 source sign gives the same solution: 1.1e-12 (SH, ill-conditioned) and 1.5e-14 (P-SV).
  - So the switch of dev/spherical1Delastic to the new names is: the names, the two slot changes, and the sign of the
    source load. Not done in dev/spherical1Delastic itself (the wrapper is in the check).
- **assembleProblem (mirror, `motorsOPT/famousProblems.jl`):**
  - 1-D, two domains with a Nitsche interface: entries, materials and ω come from the problem (`problemModels`,
    `problemMassFields`). On `1DelasticBarTwoLayers` it gives the same convergence as `checks/nitscheBar1D.jl`:
    2.1e-1 … 3.0e-4, 7.0e-5 at 32 ppw, order 4.2–5.1 (`checks/assembleProblem1D.jl`).
  - 2-D/3-D u + p: `cutUPParts` / `cutUPOperator` of src/fluidSolid, built with the recipe of the problem's elastic
    entry. On a 20°-tilted sea floor (24 × 20, 0.1 and 0.3 Hz), the operator equals the direct src call with the old
    name 2DsismoFreqIsoHetero to 0 (`checks/assembleProblemUP.jl`). So the japanTrench cut / tilt / trench numbers
    hold for the problems 2DfluidSolidUPFreq, 2DoceanColumnUP, 2DfluteUP, 3DjapanTrenchUP.
    The level set, material arrays, outer boundary rows (Bloch, sponges, p = 0) and source stay the caller's.
  - Not covered: 2.5-D (the spherical runs keep `dev/spherical25D_dec2026`), the ocean mass load, self-gravity in 2-D.
- **Not done yet:** PEGS with an OPT scheme (the present PEGS uses hand-written linear elements, whose weak form is
  identical to the entry's); assembleProblem for 2.5-D.
