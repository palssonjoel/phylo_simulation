#!/bin/bash
#SBATCH --job-name=BASTA_150s_10y
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1/BASTA_150s_10y_%j.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1/BASTA_150s_10y_%j.err
#SBATCH --time=72:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G

set -euo pipefail

# ---- Paths: new BIT-SCA / BEAST X installation ----
BASTA_ROOT="$HOME/software/basta"
BEAST_JAR="$BASTA_ROOT/beast-mcmc-BigFastTreeModel/build/dist/beast.jar"
BEAGLE_LIB="$BASTA_ROOT/local/lib"

DATADIR="/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1"

# List XML files so you can identify the intended analysis
find "$DATADIR" -maxdepth 1 -type f -name '*.xml' -print

XML="$DATADIR/prop_150_1_BASTA.xml"

# Dedicated output directory
OUTDIR="$DATADIR/BASTA"

mkdir -p "$OUTDIR"

# ---- Validate inputs ----
if [[ ! -f "$BEAST_JAR" ]]; then
    echo "ERROR: BEAST X JAR not found: $BEAST_JAR"
    exit 1
fi

if [[ ! -f "$XML" ]]; then
    echo "ERROR: XML file not found: $XML"
    exit 1
fi

if [[ ! -d "$BEAGLE_LIB" ]]; then
    echo "ERROR: BASTA BEAGLE library directory not found: $BEAGLE_LIB"
    exit 1
fi

# ---- Load the new BEAGLE libraries only for this job ----
export LD_LIBRARY_PATH="$BEAGLE_LIB${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"

# Avoid oversubscription by limiting common numerical-library threads
export OMP_NUM_THREADS=8
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

cd "$OUTDIR"

echo "Job started: $(date)"
echo "Host: $(hostname)"
echo "BEAST JAR: $BEAST_JAR"
echo "XML: $XML"
echo "Output directory: $OUTDIR"
echo "CPUs allocated: ${SLURM_CPUS_PER_TASK:-8}"

# ---- Run BIT-SCA ----
java -Xmx12g \
    -jar "$BEAST_JAR" \
    -threads "${SLURM_CPUS_PER_TASK:-8}" \
    -beagle \
    -beagle_threading openmp \
    -beagle_basta_threads "${SLURM_CPUS_PER_TASK:-8}" \
    "$XML"

status=$?

echo "Job finished: $(date)"
echo "Exit status: $status"
exit "$status"
