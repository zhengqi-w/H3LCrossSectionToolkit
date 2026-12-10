# H3L Cross Section Toolkit

Each row of the reconstructed **(pT, decay radius, ct)** grid is a separate signal extraction. An R slice has its own native working directory; the native pt_ct runner then trains an independent Python BDT, optimizes a ROOT working point and performs a ROOT DSCB + background mass fit for every (pT,ct) in that slice. Models, score cuts and yields are never shared across slices. The scan uses the extended full-fit-range signal count, not a 3-sigma candidate count.

## Run

Use the analysis environment with PyROOT/RooFit, hipe4ml, XGBoost, uproot, numpy, pandas, matplotlib and PyYAML. The dedicated `CodeSpace/` ships the native runtime, C++ fitting code, calibration and defaults copied from [H3LAnalysisToolkit](https://github.com/zhengqi-w/H3LAnalysisToolkit) at `949078b837ec083a238ad5378c1b98c22032ad5f`. No sibling checkout or native installation is required. Do not point this pipeline at another study's caches.

```bash
export HYPER_INPUTS=/path/to/Inputs
export H3L_DATA_ROOT="$HYPER_INPUTS"
export H3L_ABSORPTION_ROOT="$HYPER_INPUTS/absorptiontrees"
export CROSS_SECTION_HAZARD=/path/to/radial_hazard.npz
python cross_section.py plan configs/lhc25_smoke.yaml --work /path/to/test25
python cross_section.py run  configs/lhc25_smoke.yaml --work /path/to/test25
python cross_section.py scan configs/lhc25_smoke.yaml --work /path/to/test25
python -m unittest -v
```

Set `--periods LHC23_PbPb_pass5 LHC24ar_pass3 LHC25_PbPb_pass1` for merged training and signal extraction; one name selects a single period. Set `--charge both|matter|antimatter`; use a different work directory per configuration. The LHC25 test grid is deliberately coarse: 2 R slices, 2 pT groups and 2 ct cells per pair = **8 models, 8 WPs, 8 fits**. It is not the 174-cell study. The period inputs are the data AO2D, the 0-90% pT-reweighted G4list AO2D and the data AnalysisResults.

## Grid and output contract

The LHC25 `both` production definition is `configs/lhc25_fine.yaml`: 16 R intervals times (7+7+6+5+5) ct intervals across five pT groups = 480 distinct cells. Before launching the full fit, use `python cross_section.py audit configs/lhc25_fine.yaml --work /path/to/fine25`. This counts native sideband Data and signal-window reco MC for **every** strict-edge cell. A zero training class makes an independent BDT mathematically undefined, not an efficiency or yield of zero. No small-bin merging or fallback classifiers.

Grid input forms:

- A rectangular grid: `grid: {pt_edges: [2, 4, 8], ct_edges: [1, 4, 10], radius_edges: [1.5, 5, 12.5]}`. All Cartesian cells are used.
- An explicit list of R slices with pT edges and ct edges per pT interval, as in the example config.
- Original unpooled axes with per-pT ct edges: `radius_edges`, `pt_edges`, `ct_edges_by_pt`.
- A flat table: `grid: {cells_csv: path/to/grid.csv}` (relative to the YAML). Columns are `pt_lo,pt_hi,radius_lo,radius_hi,ct_lo,ct_hi` and optional `charge`. Exact bins, including gaps, are preserved. Overlapping cells are rejected. All radial slices use consistent pT groups. Native strict inequalities are retained at bin edges.

`configs/legacy174.csv` is the exact prior, charge-resolved adaptive layout: 87 matter and 87 antimatter rows. The charge layouts are not identical; it intentionally has no pooled `both` rows. `import_grid.py archive.npz template.yaml new_dir` can reproduce the table and two runnable charge-specific configurations. No pooling is performed by this toolkit.

- `grid_manifest.csv`: all planned cells, including R bounds, shard and native label.
- `grid_yields.csv`: one row per input cell with the model fingerprint, WP score/efficiency, DSCB raw signal and statistical error, or an explicit incomplete status. Use `fit` to run the BDT/WP/RooFit stages without scanning; use `extract` to rebuild this table without retraining or opening the hazard map.
- `radius_*/`: resolved native configuration, immutable native stage records, snapshots, trained models, score-efficiency QA, ROOT WP scan, RooFit canvases and primary signal-extraction outputs. A cell is identified by **shard + label**, not label alone.
- `joint_scan/mass_fits/`: one native fitted mass canvas per 3D cell, with R in its filename.
- `joint_scan/cells.csv`: exact edges, model digest, score threshold, nominal and replay BDT efficiencies, data counts after WP, fitted raw yield/error, signal significance, fit chi-square, available native fit-quality flags, and MC counts by period.
- `joint_scan/lifetime_absorption_profile.pdf`, `cell_response_qa.pdf`, `scan.npz`, `summary.json`: statistical scan, reconstructed shape checks and numerical output. Missing fit/model/WP, an empty supported cell, changed config, or failed stage must be investigated, not filled with a default value.

## Forward model

The observable is the mass-fit raw signal in cell i. The 1x G4list response uses reconstructed two-body candidates with surviving event selection and reconstructed MC collision, the same reco cell, native preselection, calibrated features, native mass-fit range and actual model score above that cell's threshold. A sample of stored **data** scores is replayed to check the score convention. Only generated variables enter the physics variation; migrations into reconstructed cells remain in the MC sample.

For period p, let E_p be the selected 0-90% events from its AnalysisResults histogram, and G_p the number of generated two-body MC rows with 2 <= |gen pT| < 8 and |gen y| < 1 (no reco or radial requirement). Reweighting was by subsampling the input AO2D. The period weight is w_p = (E_p / sum E) / G_p. This is not the training-candidate balancing weight. G_p normalizes the sample, not a cut at the reconstructed pT boundaries: migration is retained.

For each selected MC row k, H_k is the integrated 1x HyperDir absorption hazard at its **generated charge, |pT|, |eta| and decay radius**. Unsupported transport cells are errors. With generated proper length L_k in cm, c=0.0299792458 cm/ps, and nominal tau0=263.2 ps:

```text
u_k(f,tau) = w_p exp[-(f-1) H_k - (1/tau-1/tau0) L_k/c]
M_i = sum_{k in reco cell i} u_k         V_i = sum u_k^2
chi2(f,tau) = min_{A_g>0} sum_i (Nraw_i - A_g M_i)^2 /
                                    (stat_i^2 + A_g^2 V_i)
```

The omitted common tau0/tau factor is absorbed by the fitted amplitudes. Each A_g is shared across **all R and ct** in its reco pT group. Reported WP efficiency is a QA quantity: the predicted sample already passed the WP, so do **not** divide the data by that efficiency as well. The native downstream corrected ct spectra, including any independently configured absorption factor, are not inputs to this scan.

`both` is a pooled charge fit with MC charge composition and one amplitude per reco pT. For a common multiplier/lifetime with **independent normalization for each charge and pT**, run the disjoint matter and antimatter modes, then `python combine_charges.py /work/matter /work/antimatter --output /work/common`. It adds the two unshifted chi-square surfaces at the same f and tau, not two separately minimized profile curves. Never combine a pooled sample with either subset.

Provide the fingerprinted HyperDir calibration or rebuild from the reweighted transport trees with `python build_hazard.py /path/to/HyperDir/Reweighted/LHC25_0_90 /path/to/calibration`. A changed calibration needs an explicit digest change. The model assumes linear hazard scaling, a fixed conditional reco response, fixed production spectrum and nominal G4list effectively corresponding to 1x. The Asimov reference checks numerical self-consistency, not external closure. A boundary minimum or poor goodness of fit is not a cross-section measurement. Detector/transport systematics, held-out coverage, and sparse-cell mass-fit validation are required for physics interpretation.
