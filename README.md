# H3L Cross Section Toolkit

The production entry point is `cross_section.py`. Its analysis key is a reconstructed
**(radius, pT, ct)** cell, not a 2-D mode or a working directory. Each eligible cell
gets its own XGBoost model, ROOT working-point scan and ROOT DSCB + background fit.
The project vendors the calibrated AO2D readers, single-model training functions and
RooFit kernels; production never invokes the H3L workflow dispatcher or writes native pt_ct configs.

## Direct HyperDir scan on alipap1

The development checkout is `~/HyperAnalysis/H3LCrossSectionToolkit`.
`~/alice/task/phy/HyperAna/H3LCrossSectionToolkit` on **the same host** is a compatibility link.
For the frozen LHC25 both-charge measurement, use the [direct scan](DIRECT.md) to
read the 32 weighted transport ROOT files and forward-fold their endpoint ratios;
it is an alternative to the nominal integrated-hazard model below, not a second correction.

```bash
cd ~/HyperAnalysis/H3LCrossSectionToolkit
bash run_direct_lhc25.sh coarse
bash run_direct_lhc25.sh material
```

Each command requires fresh per-variant output names under
`$H3L_ANALYSIS_HOME/Work/CrossSection25DirectRecoOnly` (override with `DIRECT_OUT`). To reuse existing truth-only tables without rebuilding them,
set `DIRECT_TEMPLATE_DIR` to the directory containing `coarse.npz` and `material.npz`.
`DIRECT_BASE` can point to a validated LHC25 both v2 run or the pinned v1 source of mass fits.
The frozen training, mass fits and input AO2Ds are not modified. The PDF distinguishes
the observed fit, transport holdouts, 1x expected sensitivity and the effect of
keeping relative radial yields. Do not interpret the 1x Asimov center as a Data result.

## Run

Use a conda environment with ROOT/RooFit, hipe4ml, XGBoost, uproot, pandas,
numpy, matplotlib, PyYAML and the nlohmann C++ headers. From the repository root:

```bash
export HYPER_INPUTS=/path/to/Inputs
export CROSS_SECTION_HAZARD=/path/to/radial_hazard.npz
python cross_section.py dry-run --config configs/lhc25_fine.yaml --base /path/to/new-run
python cross_section.py prepare --config configs/lhc25_fine.yaml --base /path/to/new-run
python cross_section.py run --base /path/to/new-run --workers 12
python cross_section.py verify --base /path/to/new-run
```

Pass `--periods` and `--charge both|matter|antimatter` to preparation (and dry-run).
Each period is PID-calibrated separately; merged snapshots preserve a period index.
`cell --base DIR --cell-id 74` runs one real cell and `scan --base DIR` refolds the completed set.
A frozen manifest and source stamps guard against changed inputs. Preparation requires an empty directory.
A stopped run resumes completed cells; failed cells are retained, never merged into a neighbor.
For migration only, `prepare --from-audited-snapshots OLD_RUN` accepts hashed, occupancy-checked **unscored**
single-period ROOT snapshots. It does not import previous models, WPs or fit yields.

## Production layout

```text
preparation/
  run.json          # selected inputs, parameters and every requested cell
  SnapshotsData/    # data_<3D key>.root, mc_<3D key>.root (one pair per occupied cell)
  Models/           # independent model weights
  TrainingQA/       # detailed training diagnostics
  WorkingPoints/    # score-efficiency curves, WP ROOT objects, QA/
  Records/          # terminal cell statuses and intermediate transport arrays
  Logs/             # compressed per-cell driver logs
work/
  MassFits/         # per-cell MC and post-WP data mass fit PDF
  BDT/              # fitted signal, folded response and WP efficiency QA
  Scan/             # lifetime vs multiplier PDF, scan.npz and summary.json
  grid_status.csv   # every original cell, including empty and failed cells
  grid_coverage.pdf
```

A typical key is `g074_R_1.5_2.1_pt_4_5_ct_1_2.6_LHC25_PbPb_pass1_both`.
No additional snapshot copies, per-cell workdirs, radius shards or corrected pt_ct spectra are produced.
Cuts use strict cell edges. Both training classes are necessary, not sufficient, for extraction.
Only numerically reliable Data **and** MC fits, valid response support, finite positive yields
and uncertainties, and successful score replay enter the scan. Other yields are blank, not zero.

## Forward model

Data still pass the cell-specific BDT working point before the DSCB fit. The scan observable is that cell's fitted yield divided by its saved WP signal efficiency. The 1x G4list response uses reconstructed two-body candidates with surviving event selection and reconstructed MC collision, the same reco cell, common preselection and mass-fit range, **without a BDT cut**. A sample of stored **data** scores is replayed to check the score convention. Only generated variables enter the physics variation; migrations into reconstructed cells remain in the MC sample.

For period p, let E_p be the selected 0-90% events from its AnalysisResults histogram, and G_p the number of generated two-body MC rows with 2 <= |gen pT| < 8 and |gen y| < 1 (no reco or radial requirement). Reweighting was by subsampling the input AO2D. The period weight is w_p = (E_p / sum E) / G_p. This is not the training-candidate balancing weight. G_p normalizes the sample, not a cut at the reconstructed pT boundaries: migration is retained.

For each selected MC row k, H_k is the integrated 1x HyperDir absorption hazard at its **generated charge, |pT|, |eta| and decay radius**. Unsupported transport cells are errors. With generated proper length L_k in cm, c=0.0299792458 cm/ps, and nominal tau0=263.2 ps:

```text
u_k(f,tau) = w_p exp[-(f-1) H_k - (1/tau-1/tau0) L_k/c]
M_i = sum_{k in reco cell i} u_k         V_i = sum u_k^2
y_i = Nraw_i / wp_eff_i                  s_i = stat_i / wp_eff_i
chi2(f,tau) = min_{A_g>0} sum_i (y_i - A_g M_i)^2 / (s_i^2 + A_g^2 V_i)
```

The omitted common tau0/tau factor is absorbed by the fitted amplitudes. Each A_g is shared across **all R and ct** in its reco pT group. Use the frozen per-cell `wp_eff`, not the replayed MC pass fraction or a global average. It is held fixed: its calibration uncertainty is not included in the quoted mass-fit statistical error. Scan archives preserve the unmodified `raw` and `raw_err`; `fit_yield` and `fit_yield_stat` are the actual likelihood inputs. New productions use schema `rad_pt_ct/2`. A v1 run can be verified read-only, but cannot be resumed with its post-WP response cache. The dedicated LHC25 direct scan can reuse its frozen fits and recompute reco rows in a fresh output. The native downstream corrected ct spectra, including any independently configured absorption factor, are not inputs to this scan.

`both` is a pooled charge fit with MC charge composition and one amplitude per reco pT. For a common multiplier/lifetime with **independent normalization for each charge and pT**, run the disjoint matter and antimatter modes, then `python combine_charges.py /work/matter /work/antimatter --output /work/common`. It adds the two unshifted chi-square surfaces at the same f and tau, not two separately minimized profile curves. Never combine a pooled sample with either subset.

Provide the fingerprinted HyperDir calibration or rebuild from the reweighted transport trees with `python build_hazard.py /path/to/HyperDir/Reweighted/LHC25_0_90 /path/to/calibration`. A changed calibration needs an explicit digest change. The model assumes linear hazard scaling, a fixed conditional reco response, fixed production spectrum and nominal G4list effectively corresponding to 1x. The Asimov reference checks numerical self-consistency, not external closure. A boundary minimum or poor goodness of fit is not a cross-section measurement. Detector/transport systematics, held-out coverage, and sparse-cell mass-fit validation are required for physics interpretation.
