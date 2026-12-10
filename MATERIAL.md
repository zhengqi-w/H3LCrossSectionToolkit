# Material truth grid (hyperdir_material_v1)

Run from the **H3LCrossSectionToolkit repo root**. Original coarse templates,
models, accepted run and all 120 reco cells are read-only. Do not rebuild
coarse unless missing. Pick one environment block:

```bash
# Local macOS reference, from ROOTWorkFlow/H3LCrossSectionToolkit
PY=/opt/anaconda3/envs/MLenv/bin/python
TREES=../../AbsorptionTreesHyperDir/Reweighted/LHC25_0_90
BASE=../Outputs/H3LCrossSectionToolkit/LHC25_both
OUT=work/material_reference_20261210/Outputs
```

```bash
# alipap1, in the original accepted run's Python environment
PY=python
H=/home/zhengqiw/alice/task/phy/HyperAna
TREES=$H/Inputs/AbsorptionTreesHyperDir/Reweighted/LHC25_0_90
BASE=$H/Work/CrossSection25BothSupported
OUT=$H/Work/CrossSection25DirectRecoOnly/templates
COARSE=$H/Work/CrossSection25DirectRecoOnly
```

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
"$PY" -m CodeSpace.CrossSection.direct_templates --grid material --trees "$TREES" --output "$OUT/material.npz"
"$PY" -m CodeSpace.CrossSection.material_audit --templates "$OUT/material.npz" --base "$BASE" --output "$OUT/audit"
"$PY" -m unittest discover -s CodeSpace/tests -p 'test_direct*.py' -v
```

The second command replays common-preselection MC before any BDT cut and checks transport
support, **without a Data/profile fit**. It writes `audit.json`, per-factor
`inputs.csv` (weighted ROOT SHA-256, entries, survivors, overflows, absorption
audit), `truth_mapping.csv`, `H_table.csv`, `reco_support.csv` and
`calibration.npz` (both train transfers, independent injection transfer,
support statistics, H, jackknife SE and integer reco/truth occupancy).
For cross-machine validation add `--reference /copied/local/material.npz`
and/or `--reference-audit /copied/local/audit` to the audit invocation.
Exact integer counts, axes, source digests, support and map are required;
float moments and derived transfers use rtol 2e-12 / atol 1e-12, with
identical missing-value masks. The archive SHA alone is **not** a portable
identity (embedded source paths). Failures keep the audit and exit nonzero.
Use new output paths on repeat runs.

**Frozen grid.** Truth R edges (cm) are
`0,1.5,2.1,3,4,5,6,8,10,12.5,15,17.5,20,25,30,35,120`.
The inner band is [0,1.5); 14 bands match the 1.5-35 cm reco bands exactly.
Same q, |y| and pT as coarse. The two local geometric-ct halves split at
M*R_anchor/pT_mid: R_anchor is the band midpoint except in the 35-120 cm
tail where it is fixed at 42 cm. There are 448 **atomic** bins before pooling
(coarse has 168); the effective H resolution is the published per-q,pT map.
The last bin is not an extrapolation beyond 120 cm.

**Support rule.** Use only surviving, ptWeight-weighted **even training
chunks**. Use the minimum effective endpoint N across all 32 f, N=sumw^2/sumw2.
Keep both ct halves where each meets 80. Otherwise pool both halves of the
same q,pT,R before taking any ratio. Below 20 cm R never merges. At and
above 20 cm accumulate adjacent outer radii from outside inward, closing
at the first full-ct group that reaches 80; join an insufficient final
remainder to its contiguous outer neighbor. Never cross 20 cm or q,pT.
An exhausted low-stat group remains labeled below target. All folds,
estimators and block deletions use this exact map. The existing hard floor
of 20 effective starts/endpoints still applies to nominal train and holdout
ratios; a planning target is not a guarantee of independent support.
No neighbor supplies a factor of one.

**Inner control.** The primary comparison is unpinned. For a separate
log-slope scan only, `--inner-zero` pins supported inner H=-beta to zero,
never the raw holdout. It requires all 32 complete, verified inputs, at least
one absorption per input and zero absorptions at R <= 1.5 cm in every file.
The audit uses actual absoX,Y for **all** absorbed primaries before cuts.
No weak ct is assigned to them. Zero observed interactions is finite-MC
evidence, not proof of exactly zero physical hazard.

**Blind comparison** (set COARSE to the existing coarse scan parent):

```bash
"$PY" -m CodeSpace.CrossSection.direct_scan --estimator log-slope --templates "$OUT/material.npz" \
  --base "$BASE" --output "$COARSE/material_log_slope"
"$PY" -m CodeSpace.CrossSection.material_compare --coarse "$COARSE/coarse_log_slope" \
  --coarse-templates "$COARSE/templates/coarse.npz" --material "$COARSE/material_log_slope" --output "$COARSE/comparison.json"
```

Compare like estimators. Each pair fits identical pseudo-yields on the same
frozen cells, once with the raw material holdout as truth and again with the
raw coarse holdout; both grids must share the source manifest, cohort and
chunk seeds. Same nominal exposure and Data-statistical errors, no observed
best f in the score. Report all injected f, fitted f/tau, expected profiles
and paired jackknife SE of their difference. The descriptive decision uses
mean absolute recovered-f error at 0.25,0.5,0.75,1,1.25,1.5x, in both
injection directions. Tied or unsupported near-grid recovery is inconclusive.
Unchanged, worse and inconsistent results are retained, not retuned.
