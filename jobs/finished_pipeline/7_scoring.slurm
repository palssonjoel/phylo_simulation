#!/usr/bin/env bash

#SBATCH --job-name=calc_accuracy_10y_10s
#SBATCH --partition=project
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10s/logs/accuracy/accuracy_%A_%a.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10s/logs/accuracy/accuracy_%A_%a.err
#SBATCH --time=02:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --array=1-10

set -euo pipefail


# ----------------------------------------------------------------------
# Configuration
# ----------------------------------------------------------------------

SIM_NAME="sim_10y_10s"
PROJECT_DIR="/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean"
SIM_ROOT="${PROJECT_DIR}/output/${SIM_NAME}"
PYTHON_BIN="python"
CALC_SCRIPT="${PROJECT_DIR}/code/analysis/calc_reconstuction_accuracy.py"
SUM_DIR_NAME="DTA_results"
TRUE_TREE_NAME="reduced_tree.nwk"
HOST_TABLE_NAME="sim_data/host_table_full.csv"
TOOL_NAME="DTA"
SIM_ID="${SLURM_ARRAY_TASK_ID}"
SIM_DIR="${SIM_ROOT}/${SIM_ID}"
SUM_DIR="${SIM_DIR}/${SUM_DIR_NAME}"
TRUE_TREE="${SIM_DIR}/${TRUE_TREE_NAME}"
HOST_TABLE="${SIM_DIR}/${HOST_TABLE_NAME}"
OUTPUT_DIR="${SUM_DIR}/accuracy"

# ----------------------------------------------------------------------
# Validate Python and paths
# ----------------------------------------------------------------------

if ! command -v "$PYTHON_BIN" >/dev/null 2>&1; then
    echo "ERROR: Python command not found: $PYTHON_BIN" >&2
    exit 1
fi

echo "Using Python: $(command -v "$PYTHON_BIN")"
"$PYTHON_BIN" --version

set -euo pipefail

source /dpssi/data/Tools/Conda/latest/etc/profile.d/conda.sh
conda activate /dpssi/home/paljoe/conda_envs/phylo

PYTHON_BIN="$(command -v python)"

echo "Using Python: $PYTHON_BIN"
"$PYTHON_BIN" --version

"$PYTHON_BIN" -c "
import phylotreelib
import pandas
print('Required packages are available')
"

if [[ ! -f "$CALC_SCRIPT" ]]; then
    echo "ERROR: Analysis script not found:"
    echo "       $CALC_SCRIPT" >&2
    exit 1
fi

if [[ ! -d "$SIM_DIR" ]]; then
    echo "ERROR: Simulation directory not found:"
    echo "       $SIM_DIR" >&2
    exit 1
fi

if [[ ! -f "$TRUE_TREE" ]]; then
    echo "ERROR: True tree not found:"
    echo "       $TRUE_TREE" >&2
    exit 1
fi

if [[ ! -f "$HOST_TABLE" ]]; then
    echo "ERROR: Host table not found:"
    echo "       $HOST_TABLE" >&2
    exit 1
fi

mkdir -p "$OUTPUT_DIR"


# ----------------------------------------------------------------------
# Run the analysis for each summary tree
# ----------------------------------------------------------------------

for LABEL in biased_1 biased_2 prop_1 prop_2; do

    SUMMARY_TREE="${SUM_DIR}/${LABEL}_sumtree.tree"

    if [[ ! -f "$SUMMARY_TREE" ]]; then
        echo "WARNING: Summary tree not found, skipping:"
        echo "         $SUMMARY_TREE"
        continue
    fi

    if [[ "$LABEL" =~ ^(biased|prop)_([0-9]+)$ ]]; then
        SAMPLING_SCHEME="${BASH_REMATCH[1]}"
        SAMPLING_REPEAT="${BASH_REMATCH[2]}"
    else
        echo "ERROR: Could not parse sampling metadata from ${LABEL}" >&2
        exit 1
    fi

    ANALYSIS_ID="sim$(printf '%02d' "$SIM_ID")_${TOOL_NAME}_${LABEL}"
    NODE_RESULTS="${OUTPUT_DIR}/${ANALYSIS_ID}_node_results.csv"
    SUMMARY_RESULTS="${OUTPUT_DIR}/${ANALYSIS_ID}_summary.csv"

    #if [[ -s "$NODE_RESULTS" && -s "$SUMMARY_RESULTS" ]]; then
    #    echo "SKIP, results already exist for ${ANALYSIS_ID}"
    #    continue
    #fi

    echo
    echo "============================================================"
    echo "Simulation:       ${SIM_ID}"
    echo "Sampling scheme:  ${SAMPLING_SCHEME}"
    echo "Sampling repeat:  ${SAMPLING_REPEAT}"
    echo "Summary tree:     ${SUMMARY_TREE}"
    echo "True tree:        ${TRUE_TREE}"
    echo "Host table:       ${HOST_TABLE}"
    echo "Output directory: ${OUTPUT_DIR}"
    echo "============================================================"
    echo

    "$PYTHON_BIN" "$CALC_SCRIPT" \
        --consensus-tree "$SUMMARY_TREE" \
        --true-tree "$TRUE_TREE" \
        --host-table "$HOST_TABLE" \
        --output-dir "$OUTPUT_DIR" \
        --simulation-id "$SIM_ID" \
        --tool "$TOOL_NAME" \
        --sampling-scheme "$SAMPLING_SCHEME" \
        --sampling-repeat "$SAMPLING_REPEAT" \
        --analysis-id "$ANALYSIS_ID"

done

echo
echo "Finished simulation ${SIM_ID}"
