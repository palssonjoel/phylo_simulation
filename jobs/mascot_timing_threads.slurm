#!/bin/bash
#SBATCH --job-name=MASCOT_timing_threads
#SBATCH --partition=project
#SBATCH --output=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1/MASCOT_timing_threads_%j.out
#SBATCH --error=/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean/output/sim_10y_10states/1/MASCOT_timing_threads_%j.err
#SBATCH --time=01:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G

PROJECT_DIR="/dpssi/data/Projects/inf_fluzoomark/proj/JOELP/phylo_simulation_clean"
SIM_DIR="${PROJECT_DIR}/output/sim_10y_10states/1"
XML="real_500_1_fixedclock.xml"
RUN_TIME=12m

source $(conda info --base)/etc/profile.d/conda.sh
conda activate phylo
export LD_LIBRARY_PATH=~/conda_envs/phylo/lib:$LD_LIBRARY_PATH
BEAST=~/software/beast_v2.7.8/beast/bin/beast

cd "${SIM_DIR}"

echo "Start: $(date)"
echo "Allocated CPUs: ${SLURM_CPUS_PER_TASK}"

for T in 2 4 8; do
    echo "=== threads ${T} ==="
    rm -rf timing_threads${T}
    mkdir -p timing_threads${T}
    timeout ${RUN_TIME} $BEAST -threads ${T} -instances ${T} -seed 1 -overwrite \
        -statefile timing_threads${T}/t.state -prefix timing_threads${T}/ ${XML} \
        > timing_threads${T}/screen.log 2>&1 || true
    echo "threads ${T}: $(grep 'Msamples' timing_threads${T}/screen.log | tail -1)"
    echo "           last sample: $(grep -E '^ +[0-9]+ ' timing_threads${T}/screen.log | tail -1 | awk '{print $1}')"
done

echo "Finished: $(date)"
