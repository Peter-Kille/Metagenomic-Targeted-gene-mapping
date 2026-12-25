#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32000            # in megabytes, unless unit explicitly stated
#SBATCH --time=12:00:00        # walltime limit

# Step 3C: combine the genes, their look-alikes and rpoB as proteins, and build the DIAMOND database

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"
echo "SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK}"

# Write jobscript to output file (good for reproducibility)
cat $0

module load ${apptainer_module}
source "${scriptdir}/containers.sh"
set -e    # stop at the first command that fails

db="${dbdir}/${dbname}/${dbname}"

amr python3 "${scriptdir}/prepare_proteins.py" \
    --proteins "${proteins}" --annotation "${db}.annotation.tsv" \
    ${lookalikes:+--lookalikes "${lookalikes}"} --rpob "${rpob}" \
    --output "${db}"

diamond_run diamond makedb --in "${db}.faa" --db "${db}.dmnd"
