# Reference resources

`reweight/ReweightFunc.root` is copied byte-for-byte from the original canonical
`configs/ReweightFunc.root`. `reference/` contains the original OO and Pb-Pb
Run 2 fit parameter text tables. Their numerical contents are unchanged.

`reweight/PaperBGBW.root` is the Paper preset's WP spectrum input. It contains
nine top-level TF1 objects, `BlastWave_0_5` through `BlastWave_70_90`, cloned
from the Paper result's nominal BGBW fits without refitting or renormalizing.
The source, object mapping, parameters and numerical export checks are recorded
in `reweight/PaperBGBW.provenance.json`. The spectra are per-species
`d²N/(dy dpT)`; BR, rapidity width and the both-species factor are applied by WP.
The original `ReweightFunc.root` remains the shared default for other presets.

The unused legacy plotting reweight file is not distributed. It must not
silently replace either documented input.
All small reference files and the AliPWGFunc sources are identified by SHA256
in `manifest.json`. Check them with `python scripts/resource_catalog.py`.

Large AO2D, AnalysisResults, and absorption samples are not included. Configure
their locations explicitly. Portable profiles use `${H3L_DATA_ROOT}` for the
parent of `derived/` and `${H3L_ABSORPTION_ROOT}/` for the external
absorption trees. The existing tree names, cross-section factors, generator
settings, G4list choice, and reweighting must remain the same for a replay.

The external resource location does not imply permission to redistribute data.
