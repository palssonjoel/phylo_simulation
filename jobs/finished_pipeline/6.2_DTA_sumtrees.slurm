#!/usr/bin/env bash

#SBATCH --job-name=treeannotator_10y_10s
#SBATCH --partition=project
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10s/logs/treeannotator/treeannotator_10y_10s_%A_%a.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10s/logs/treeannotator/treeannotator_10y_10s_%A_%a.err
#SBATCH --time=02:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --array=1-10

set -euo pipefail


# ----------------------------------------------------------------------
# Configuration
# ----------------------------------------------------------------------

SIM_NAME="sim_10y_10s"

PROJECT_DIR="/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean"

SIM_DIR="${PROJECT_DIR}/output/${SIM_NAME}"

TREEANNOTATOR="${HOME}/software/BEASTv10.5.0/bin/treeannotator"

# Burn-in percentage applied by TreeAnnotator.
# Logcombiner already applies a 20% burnin
BURNIN=0

SIM_ID="${SLURM_ARRAY_TASK_ID}"

DTA_RESULTS="${SIM_DIR}/${SIM_ID}/DTA_results"

COMBINED_DIR="${DTA_RESULTS}/combined"


# ----------------------------------------------------------------------
# Validation
# ----------------------------------------------------------------------

if [[ ! -x "$TREEANNOTATOR" ]]; then
    echo "ERROR: TreeAnnotator not found or not executable:"
    echo "       $TREEANNOTATOR" >&2
    exit 1
fi

if [[ ! -d "$DTA_RESULTS" ]]; then
    echo "ERROR: DTA_results directory not found:"
    echo "       $DTA_RESULTS" >&2
    exit 1
fi

if [[ ! -d "$COMBINED_DIR" ]]; then
    echo "ERROR: Combined-tree directory not found:"
    echo "       $COMBINED_DIR" >&2
    exit 1
fi


# ----------------------------------------------------------------------
# Process each expected combined tree
# ----------------------------------------------------------------------

for LABEL in biased_1 biased_2 prop_1 prop_2; do

    echo
    echo "------------------------------------------------------------"
    echo "Processing: ${LABEL}"
    echo "Simulation: ${SIM_ID}"
    echo "------------------------------------------------------------"

    shopt -s nullglob

    ALL_INPUT_FILES=(
        "$COMBINED_DIR/${LABEL}_${LABEL}"*.trees
    )

    shopt -u nullglob

    INPUT_FILES=()

    # Exclude files manually marked as having bad ESS
    for TREE_FILE in "${ALL_INPUT_FILES[@]}"; do

        BASENAME="$(basename "$TREE_FILE")"

        if [[ "$BASENAME" == *BAD_ESS.trees ]]; then
            echo "SKIP, bad ESS:"
            echo "     $TREE_FILE"
            continue
        fi

        INPUT_FILES+=( "$TREE_FILE" )
    done

    # No usable input tree for this label
    if (( ${#INPUT_FILES[@]} == 0 )); then
        echo "SKIP, no usable combined tree found for ${LABEL}"
        continue
    fi

    # More than one usable input tree indicates an unexpected naming issue
    if (( ${#INPUT_FILES[@]} > 1 )); then
        echo "ERROR: Multiple usable combined trees found for ${LABEL}:" >&2
        printf '  %s\n' "${INPUT_FILES[@]}" >&2
        exit 1
    fi

    INPUT_TREE="${INPUT_FILES[0]}"

    OUTPUT_TREE="${DTA_RESULTS}/${LABEL}_sumtree.tree"

    # Do not overwrite an existing summary tree
    #if [[ -s "$OUTPUT_TREE" ]]; then
    #    echo "SKIP, output already exists:"
    #    echo "     $OUTPUT_TREE"
    #    continue
    #fi

    echo "Input tree:"
    echo "    $INPUT_TREE"

    echo "Output tree:"
    echo "    $OUTPUT_TREE"

    echo "Running TreeAnnotator with:"
    echo "    topology: HIPSTR"
    echo "    burn-in:  ${BURNIN}%"
    echo "    heights:  median"

    "$TREEANNOTATOR" \
        -type HIPSTR \
        -burnin "$BURNIN" \
	-limit 0.0 \
	-limitCount 0 \
        -heights median \
        "$INPUT_TREE" \
        "$OUTPUT_TREE"

    echo "Finished:"
    echo "    $OUTPUT_TREE"

done


echo
echo "Completed simulation ${SIM_ID}"
