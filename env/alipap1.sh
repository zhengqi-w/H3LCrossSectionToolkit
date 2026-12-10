# Source this file on alipap1 to use the same Python/ROOT environment as the LHC25 run.
export CONDA_PREFIX="${H3L_ENV_PREFIX:-$HOME/miniforge3/envs/pih3l-femto}"
if [ ! -x "$CONDA_PREFIX/bin/python" ] || [ ! -f "$CONDA_PREFIX/etc/conda/activate.d/activate-root.sh" ]; then
    printf 'Missing analysis environment: %s\n' "$CONDA_PREFIX" >&2
    return 1
fi
export PATH="$CONDA_PREFIX/bin:$PATH"
. "$CONDA_PREFIX/etc/conda/activate.d/activate-root.sh"
export H3L_ANALYSIS_HOME="${H3L_ANALYSIS_HOME:-$HOME/alice/task/phy/HyperAna}"
export HYPER_INPUTS="$H3L_ANALYSIS_HOME/Inputs"
export H3L_TOOLKIT_ROOT="$HOME/HyperAnalysis/H3LCrossSectionToolkit/CodeSpace"
export CROSS_SECTION_HAZARD="$H3L_ANALYSIS_HOME/Work/CrossSectionInputs/radial_hazard.npz"
export HYPERDIR_TREES="$HYPER_INPUTS/AbsorptionTreesHyperDir/Reweighted/LHC25_0_90"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 ROOT_MAX_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
