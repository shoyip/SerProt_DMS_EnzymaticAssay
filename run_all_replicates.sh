#!/usr/bin/env bash
# Run the analyses on each replicate, starting from data/interim/Replicate<N>_updated.json
# (the JSON files with the selected intervals):
#   1. 01_plot_kinetic_fits.py      -> results/kinetic_fits_<N>.pdf  (adds the fits to Replicate<N>_updated.json)
#   2. 02_fit_michaelis_menten.py   -> results/michaelis_menten_fits_<N>.pdf
# then, once all replicates are done:
#   3. 03_average_replicates.py     -> results/vmax_km_ratio_average.pdf (average of the ratios + test vs Tr)
#   4. 04_plot_mcherry_levels.py    -> results/mcherry_levels.pdf (mCherry level per variant and replicate)
#
# Usage:  ./run_all_replicates.sh [N ...]      (default: 1 2 3)
# Extra options for 03_average_replicates.py can be given through AVG_OPTS, e.g.
#         AVG_OPTS="--reference Tr --alpha 0.05" ./run_all_replicates.sh

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON="$ROOT/.venv/bin/python"
DATA="$ROOT/data/interim"
RESULTS="$ROOT/results"
REPLICATES=("${@:-1 2 3}")
read -r -a REPLICATES <<< "${REPLICATES[*]}"

mkdir -p "$RESULTS"
done_jsons=()

for n in "${REPLICATES[@]}"; do
    json="$DATA/Replicate${n}_updated.json"
    if [[ ! -f "$json" ]]; then
        echo "!! $json not found, skipping replicate $n" >&2
        continue
    fi

    echo "=================== Replicate $n ($json) ==================="

    echo "--- Step 1: kinetic fits (slopes)"
    "$PYTHON" "$ROOT/01_plot_kinetic_fits.py" "$json" \
        --output-pdf "$RESULTS/kinetic_fits_${n}.pdf"

    echo "--- Step 2: Michaelis-Menten fits"
    "$PYTHON" "$ROOT/02_fit_michaelis_menten.py" "$json" \
        --output-pdf "$RESULTS/michaelis_menten_fits_${n}.pdf"
    done_jsons+=("$json")
    echo
done

if (( ${#done_jsons[@]} > 0 )); then
    echo "=================== Average of the replicates (${#done_jsons[@]}) ==================="
    echo "--- Step 3: average of the ratios and compatibility test"
    # shellcheck disable=SC2086
    "$PYTHON" "$ROOT/03_average_replicates.py" "${done_jsons[@]}" \
        --output-pdf "$RESULTS/vmax_km_ratio_average.pdf" ${AVG_OPTS:-}

    echo "--- Step 4: mCherry levels"
    "$PYTHON" "$ROOT/04_plot_mcherry_levels.py" "${done_jsons[@]}" \
        --output-pdf "$RESULTS/mcherry_levels.pdf"
fi
