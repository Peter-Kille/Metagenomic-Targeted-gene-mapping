#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2000            # in megabytes, unless unit explicitly stated
#SBATCH --time=04:00:00        # walltime limit

# Step 2D: link reads that are already trimmed (replaces 2A to 2C when -t is used)

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"
echo "SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK}"

# Write jobscript to output file (good for reproducibility)
cat $0

# Which sample is this array task? Task 3 takes line 3 of the sample list
base=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${samples}")
echo "Sample: ${base}"

for mate in 1 2; do
    # the files may be called <sample>_trim_1.fastq.gz or <sample>_1.fastq.gz
    file="${trimmed_input}/${base}_trim_${mate}.fastq.gz"
    [[ -e "$file" ]] || file="${trimmed_input}/${base}_${mate}.fastq.gz"
    ln -sfn "$(readlink -f "$file")" "${trimdir}/${base}_trim_${mate}.fastq.gz" || exit 1
done

# Number of read pairs (a FASTQ record is 4 lines), for the mapping summary
set -o pipefail
zcat ${trimdir}/${base}_trim_1.fastq.gz | awk 'END{print NR/4}' > ${trimdir}/${base}.pairs
