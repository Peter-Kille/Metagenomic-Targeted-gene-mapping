#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32000            # in megabytes, unless unit explicitly stated
#SBATCH --time=04:00:00        # walltime limit

# Step 6: combine the samples into one table per level, and compare BWA with KMA

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"
echo "SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK}"

# Write jobscript to output file (good for reproducibility)
cat $0

module load ${apptainer_module}
source "${scriptdir}/containers.sh"
set -e    # stop at the first command that fails

for db in ${db_list}; do
    mkdir -p "${outdir}/${db}"
    snp_option=""
    if [[ "$db" == "megares" && "$snp" == "yes" ]]; then snp_option="--snp"; fi

    amr python3 "${scriptdir}/merge_counts.py" \
        --samples "${samples}" --aligners ${aligners} --pairs-dir "${trimdir}" \
        --counts "${countdir}/${db}" --annotation "${dbdir}/${db}/${db}.annotation.tsv" \
        ${snp_option} --output "${outdir}/${db}/${NAME}_${db}"

    # KMA's own tables: identity, coverage and depth per gene
    if [[ "${aligners}" == *kma* ]]; then
        mkdir -p "${outdir}/${db}/kma_res"
        while read -r base; do
            cp "${mapdir}/${db}/kma/${base}.res" "${outdir}/${db}/kma_res/"
        done < "${samples}"
    fi
done
