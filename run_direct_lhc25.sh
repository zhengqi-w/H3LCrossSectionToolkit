#!/usr/bin/env bash
# Rebuild one predeclared truth-grid variant from weighted ROOT files on alipap1.
set -eo pipefail
cd "$(dirname "$0")"
source env/alipap1.sh
set -u
case "${1:-}" in coarse|material) grid="$1" ;; *) echo 'Usage: bash run_direct_lhc25.sh coarse|material' >&2; exit 64 ;; esac
base="${DIRECT_BASE:-$H3L_ANALYSIS_HOME/Work/CrossSection25BothSupported}"
out="${DIRECT_OUT:-$H3L_ANALYSIS_HOME/Work/CrossSection25DirectRecoOnly}"
table="${DIRECT_TEMPLATE_DIR:-$out/templates}/$grid.npz"
pkg=CodeSpace.CrossSection
mkdir -p "$out/templates"
# Refuse a stale or partially produced variant. Nominal training and yields are read-only.
for mode in direct log_slope inner_zero; do test ! -e "$out/${grid}_$mode"; done
if [[ -n "${DIRECT_TEMPLATE_DIR:-}" ]]; then
    test -f "$table"  # Reuse only the transport table, never a fitted response.
else
    test ! -e "$table"
    python -m "$pkg.direct_templates" --grid "$grid" --trees "$HYPERDIR_TREES" --output "$table"
fi
run_fit() {
    local tag="$1" estimator="$2"; shift 2
    local dest="$out/${grid}_$tag"
    python -m "$pkg.direct_scan" --base "$base" --templates "$table" --estimator "$estimator" --output "$dest" "$@"
    python -m "$pkg.direct_report" --scan "$dest" --name "$grid / $tag"
}
run_fit direct direct
run_fit log_slope log-slope
if [[ "$grid" == material ]]; then
    if python -c 'import sys,numpy as np; a=np.load(sys.argv[1])["absorption_audit"]; sys.exit(0 if (a[:,0]>0).all() and (a[:,1]==0).all() else 2)' "$table"; then
        run_fit inner_zero log-slope --inner-zero
    else
        rc=$?; [[ $rc == 2 ]] || exit "$rc"
        echo 'Inner-region constraint not applied: no all-factor material-free evidence.'
    fi
fi
