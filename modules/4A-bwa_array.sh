#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32000            # in megabytes, unless unit explicitly stated
#SBATCH --time=1-00:00:00        # walltime limit

# Step 4A: map the trimmed reads to each database with BWA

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

for db in ${db_list}; do
    out="${mapdir}/${db}/bwa"
    mkdir -p "${out}"

    # -G 12 drops pairs in which neither read mapped; sort -n keeps the two reads of a pair together
    amr bwa mem -t ${SLURM_CPUS_PER_TASK} -K 100000000 \
            -R "@RG\tID:${base}\tSM:${base}" \
            "${dbdir}/${db}/${db}.fasta" \
            "${trimdir}/${base}_trim_1.fastq.gz" "${trimdir}/${base}_trim_2.fastq.gz" \
        | amr samtools view -b -G 12 - \
        | amr samtools sort -n -@ 4 -T "${out}/${base}.sort.${SLURM_JOB_ID}" -o "${out}/${base}.tmp.bam" -

    # The final name only appears when the file is complete
    mv "${out}/${base}.tmp.bam" "${out}/${base}.bam"
done
