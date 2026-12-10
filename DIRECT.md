# HyperDir direct multiplier scan

The original six-R-band grid is **coarse**. For the separate material-aligned grid,
trained pooling map, local/Farm audit and paired blind comparison, see [MATERIAL.md](MATERIAL.md).

From the toolkit root, with the same Python/hipe4ml/XGBoost environment as
the accepted run (plus scipy, uproot). The checkout must include the nominal
`grid3d.extraction.reco_mc` helper. No HYPER_INPUTS, hazard, AO2D access,
new training, mass fits, or pipeline stages are required.

```bash
H=/home/zhengqiw/alice/task/phy/HyperAna
NEW=$H/Work/CrossSection25DirectRecoOnly
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m CodeSpace.CrossSection.direct_templates \
  --trees "$H/Inputs/AbsorptionTreesHyperDir/Reweighted/LHC25_0_90" \
  --output "$NEW/templates/coarse.npz"
python -m CodeSpace.CrossSection.direct_scan --templates "$NEW/templates/coarse.npz" \
  --base "$H/Work/CrossSection25BothSupported" --output "$NEW/coarse_direct"
python -m CodeSpace.CrossSection.direct_scan --estimator log-slope \
  --templates "$NEW/templates/coarse.npz" --base "$H/Work/CrossSection25BothSupported" \
  --output "$NEW/coarse_log_slope"
python -m unittest discover -s CodeSpace/tests -p 'test_direct*.py'
```

The build streams 32 files (0.25 through 8 in steps of 0.25), verifying
the weighted file digests in the source manifest. Absolute paths embedded by
the original writer need not exist on the Farm. Keep the template for reuse;
the scan needs a **new** output directory outside the accepted run.

**Truth contract.** In each charge and initial pT bin let P be the sum of
`ptWeight` over **all primary starts**, including absorbed, censored and
non-two-body rows, within |y| < 1. S additionally requires a two-body decay
endpoint in the truth R,ct bin. For these decays only, R is transverse
displacement and ct is the 3-D displacement times M/(pT cosh eta) in cm,
matching the geometric MC convention; endpoint transport time for an
absorbed particle is not a weak-decay time. S/P is a two-body endpoint
yield per primary, not a unit-area survivor shape or a pure branching-free
survival probability. The ratio used on a pre-BDT reco row is (S_f/P_f)/(S_1/P_1).
Only P, never an integral over survivors in an R band, normalizes a factor.

Axes are fixed before fitting: pT [1,2,3,4,5,6,8,10) GeV/c and R
[0,1.8,3,5,10,20,120) cm, with both charges separate. Each pT,R band
splits geometric ct at M R_anchor / pT_mid; R anchors are
0.9,2.4,4,7.5,15,24 cm. This deliberately coarse conditional ct split
avoids empty Cartesian corners; it is not continuous interpolation. Bins
are left-closed; the upper ct half has no upper cut. The flattened truth
index is C order (charge: matter=0, anti=1; pT; R; ct half).

**Fold and fit.** The default historical input is the SHA-pinned 480-row status table with 120 accepted IDs;
new LHC25 both v2 runs must pass production validation. Output records the actual source hashes. Reuse reco_mc on the same
single-period BW090 G4list snapshots; verify saved yields, WP, period and the full pre-WP count
per accepted cell; the historical transport cache is not reused. Lost/rejected cells never become zero yields.
Each selected row contributes the truth ratio times
exp[(1/tau0 - 1/tau) ct/c]. There is **no second BW weight**, no hazard,
and no MC BDT cut. Divide the Data mass-fit yield and its error by the cell's fixed WP efficiency. A common MC exposure and the tau0/tau
prefactor are absorbed by the free amplitude. The fit uses the nominal
Gaussian profiled statistic with variance (raw_err/wp_eff)^2 + A_pt^2 sumw2_MC.
A_pt is shared over charge, R and ct in each **reco** pT bin. Tau is profiled
on the frozen lifetime grid including tau0; f is strictly discrete.

**Expected and holdout.** Even zero-based chunk indices train; indices 1 mod 4
provide independent injected endpoints, 3 mod 4 their independent 1x
reference. No holdout chunk enters training. Generator rows and chunk
identities are checked across factors; transport retries are recorded.
Holdout injects 0.25,0.5,0.75,1,1.25,1.5,4,8 at tau0 using the same pre-BDT reco response and
nominal per-pT amplitudes (also for the expected 1x). Even the 1x holdout
does not divide a sample by itself. This tests transport transfer, **not**
independent detector or mass-fit closure. Eight grouped chunk deletions
preserve pairing across f. Per-bin ratio errors, injected-yield errors and
the jackknife SE of observed/expected profile contrasts quantify finite
transport statistics separately; these are not covariance-profiled limits.
MC sumw2 treats pre-BDT reco rows as independent. Mass-fit cross-cell covariance,
uncertainty of the reference detector response model, truth sub-bin shape,
and detector/transport systematics are not covered.

**Outputs.** All NPZ files are pickle-free. Fit archives contain `axes_json`.

- `templates.npz`: production and surviving sumw/sumw2 by factor, fold and
  block, axes, original chunk seeds, cohort/source digests and out-of-R counts.
- `scan/folded.npz`: unnormalized `mu[tau,f,cell]`, `var[tau,f,cell]`
  (pre-BDT reco sumw2 only), `supported[f,cell]`, `tau_ps`, `tau_ref_ps`,
  `factors`, `cell_id`, `pt_lo/hi`, `radius_lo/hi`, `ct_lo/hi`, `group`,
  `raw`, `raw_err`, `wp_eff`, corrected `fit_yield`, `fit_yield_stat`, and **one** `asimov_1x[cell]`. Use this same vector,
  errors and cell order for pT-only versus (pT,R) norm comparisons.
- `source_grid.csv` retains the full original status table. `support.csv`
  counts unmatched pre-BDT reco rows per accepted cell/factor. A constituent
  truth bin needs >=20 effective endpoints and starts on both sides
  (effective N = sumw^2/sumw2). No clipping, unit weights or dropping rows:
  an unsupported contribution invalidates that cell and that profile point.
- `scan.npz`: data, expected and independent-injection surfaces; transfer
  ratios and jackknife errors, accepted truth occupancy, predictions and
  delete-block profile contrasts. `summary.json`: discrete best points,
  boundary flags, profile ordinates and signed profiled contrasts relative
  to 1x (especially 1.25 and 1.5). Delta<=1 grid points are descriptive,
  not continuous or coverage-calibrated confidence intervals.

An incomplete support grid exits nonzero **after** writing its diagnostics.
Inspect support and held-out recovery before interpreting Data. A shallow
expected profile, large jackknife variation or a boundary minimum is not a
resolved cross section; do not retune to move the measured minimum.

## Predefined log-slope control

`--estimator direct` (default) does not smooth. `--estimator log-slope` uses
the **same template archive and original response**. Never overwrite the
direct run. A log-slope run also computes the direct **expected and holdout**
benchmark internally; a previous-version direct run need not be rerun.

For each truth bin independently set x=f-1 and y=log[(S_f/P_f)/(S_1/P_1)].
Fit y=beta*x by generalized least squares to supported nonunit f over the
full fixed grid. The working covariance on these points is
C_ij = delta_ij/n_i + 1/n_1, where n=(sumw)^2/sumw2 of surviving endpoints.
P cancels across f for the checked identical training cohort. The second
term is the **shared** nominal denominator. This is a count-noise weighting
approximation, not an independent-Poisson likelihood for the paired files.
Binomial effects and other cross-f correlations are not modeled by C;
reported calibration errors refit the weights and slopes on paired chunk
deletions, not the diagonal regression error. The transfer is exp(beta*x),
not a continuous fitted cross section. Either sign is allowed: imposing a
nonnegative attenuation on noisy local endpoint populations can manufacture
an absorption effect at the null. A positive slope is not negative material.

A supported 1x is exactly one. Nonunit targets require their **own** direct
support plus training support below and above 1x. No interpolation into
holes, cross-bin pooling or exact inner-material override: [0,1.8) cm
straddles 1.5 cm. For jackknife refits, the full-sample factor mask is frozen;
loss of a contributing point makes that slope replicate unavailable.

**Read method_comparison.json before interpreting Data.** Both calibrations
see exactly the same nominal Asimov, data-statistical scale and **unsmoothed**
independent injections. No observed best f, extra cuts, or validation-driven
choice of slope sign/range enters this comparison.

- `expected_profile_minus_1x`: signed expected contrasts and paired jackknife
  SE of their difference; index by the supplied factors, especially 1.25/1.5.
- `heldout`: injected versus recovered f and tau, tau-fixed best f, profile
  penalty at truth and signed chi2(1x)-chi2(injected f). Positive favors the
  injection over 1x; near-nominal comparisons include paired deletion errors.
  Positive `distance_reduction_toward_1x` means the recovered f moved inward.
  A single split is a recovery diagnostic, not a repeated-sampling bias estimate.
- `*_shape`: at tau0, compare reco-cell log changes from each sample's own 1x,
  centered within reco pT and weighted equally over cells. Compare model RMS,
  unsmoothed holdout RMS and residual RMS, including the paired SE of the
  residual-RMS difference. Centering is **diagnostic only**; injected yields
  use the independent holdout 1x denominator, not a unit-area rescaling.
- `lifetime_only`: inject f=1 with the independent endpoints at the nearest
  available lifetime on each side of tau0 +/-20 ps; report actual injected
  tau, profiled/fixed-tau recovery, ties and boundaries. A shifted best f
  may absorb lifetime or endpoint noise, not material. Do not use it to tune.
- `scan.npz` adds per-truth-bin signed slope and jackknife SE, unsmoothed
  training transfer and number of supported nonunit factors. The folded,
  support, profile and jackknife axis conventions are unchanged.

High f has more slope leverage. True curvature, finite-bin response changes
or noisy 1x can reduce apparent small-f structure without improving recovery.
Two reproducible toy checks distinguish the effects: at a true null with
1000 independent Poisson replicas (600 mean endpoints/factor), SD of the
0.75x transfer falls from 0.0582 to 0.00079; with deliberately curved
transport, injecting 0.75x instead gives a best log-slope point of 0.25x
(direct: 0.75x). These are software stress tests, not LHC25 sensitivities.
