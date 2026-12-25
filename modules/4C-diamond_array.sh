#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32000            # in megabytes, unless unit explicitly stated
#SBATCH --time=1-00:00:00        # walltime limit

# Step 4C: search the trimmed reads, translated in all six reading frames, against the proteins with DIAMOND

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"
echo "SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK}"

# Write jobscript to output file (good for reproducibility)
cat $0

# Which sample is this array task? Task 3 takes line 3 of the sample list
base=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${samples}")
echo "Sample: ${base}"

module load ${apptainer_module}
source "${scriptdir}/containers.sh"
set -eo pipefail    # stop if any command fails, also inside a pipe

out="${mapdir}/${dbname}/diamond"
mkdir -p "${out}/tmp"

# The two reads of a pair are searched separately, and put together again when they are counted (step 5A).
# --top 5 reports every protein that scores within 5% of the best one, which decides the taxonomic level
for read in 1 2; do
    diamond_run diamond blastx --db "${dbdir}/${dbname}/${dbname}.dmnd" \
            --query "${trimdir}/${base}_trim_${read}.fastq.gz" \
            --threads ${SLURM_CPUS_PER_TASK} --tmpdir "${out}/tmp" \
            ${diamond_options} --top 5 --compress 1 \
            --outfmt 6 qseqid sseqid pident length bitscore sstart send \
            --out "${out}/${base}_${read}.tmp.gz"
done

# The final names only appear when both searches are complete
for read in 1 2; do
    mv "${out}/${base}_${read}.tmp.gz" "${out}/${base}_${read}.tsv.gz"
done
