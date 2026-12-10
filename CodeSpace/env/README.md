# Runtime Environment

The resolver, preflight, dry-run, and runtime unit tests use Python 3.10 or newer
and PyYAML (`>=6.0.2,<7`; observed pin 6.0.2). They do not import ROOT or ML
packages. Those are loaded only by analysis/preprocessing stages, not the launcher.

`environment.yml` pins direct versions observed in the current working MLenv.
`osx-arm64.observed-spec.txt` additionally records observed conda build pins. It
is deliberately named a specification, not a solved or verified lockfile.
Neither file asserts cross-platform reproducibility. Other platforms require
their own environment solve and the numerical and image regression suite.

```bash
conda env create -f env/environment.yml
conda activate h3l-toolkit
python -m pip install -e . --no-build-isolation
export PYTHON_EXECUTABLE="$(command -v python)"
export ROOT_EXECUTABLE="$(command -v root)"
h3l doctor --probe
```

Optuna is optional and separately pinned in `requirements-optuna.txt`; install
it only for configured hyperparameter optimization. O2/O2Physics, grid clients,
and download tooling are separate upstream production dependencies. No O2
version is invented or installed by this environment. Use validated AO2D input
files and record the upstream production provenance for analysis.

The runtime never activates a named conda environment or searches a personal
installation path. `PYTHON_EXECUTABLE` and `ROOT_EXECUTABLE` select the actual
executables. The shell entry honors the Python selection as well.

## Optional C++ Build

The observed MLenv contains clang 16.0.6 with a newer libc++ header set. Its
compiled regression build passed only with the explicit
`H3L_DISABLE_LIBCPP_AVAILABILITY=ON` CMake workaround. This is not a claim that
the observed toolchain is a clean, portable compiler lock. `environment.yml`
does not pin this mixed compiler stack or silently enable that workaround.
Use a compiler and standard-library pair compatible with the selected ROOT
build for new environments, then run CTest and the physics regressions.

## Wheel Installation

Editable checkout installation is the primary development route. Non-editable
wheels ship the maintained ROOT/Python source assets and reference resources
under `share/h3l-toolkit`. The runtime locates that directory from the install
prefix (including pip `--target` layouts); `H3L_TOOLKIT_ROOT` can explicitly
select a complete external checkout instead. No run directories, personal
input data, caches, or outputs are included in the wheel.
