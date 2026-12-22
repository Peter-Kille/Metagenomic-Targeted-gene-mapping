#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32000            # in megabytes, unless unit explicitly stated
#SBATCH --time=12:00:00        # walltime limit

# Step 2B: trim with fastp (same settings as metagenomic_slurm)

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"
echo "SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK}"

# Write jobscript to output file (good for reproducibility)
cat $0

# Which sample is this array task? Task 3 takes line 3 of the sample list
base=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${samples}")
echo "Sample: ${base}"

module load ${fastp_module}

fastp -q 20 -u 10 --cut_right \
      --detect_adapter_for_pe \
      --thread ${SLURM_CPUS_PER_TASK} \
      -i ${rawdir}/${base}_1.fastq.gz \
      -I ${rawdir}/${base}_2.fastq.gz \
      -o ${trimdir}/${base}_trim_1.fastq.gz \
      -O ${trimdir}/${base}_trim_2.fastq.gz \
      -j ${trimdir}/${base}_trim.json \
      -h ${trimdir}/${base}_trim.html || exit 1

# Number of read pairs left after trimming (a FASTQ record is 4 lines), for the mapping summary
set -o pipefail
zcat ${trimdir}/${base}_trim_1.fastq.gz | awk 'END{print NR/4}' > ${trimdir}/${base}.pairs
