#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8000            # in megabytes, unless unit explicitly stated
#SBATCH --time=12:00:00        # walltime limit

# Step 2A: FastQC on the raw reads

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"
echo "SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK}"

# Write jobscript to output file (good for reproducibility)
cat $0

# Which sample is this array task? Task 3 takes line 3 of the sample list
base=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${samples}")
echo "Sample: ${base}"

module load ${fastqc_module}

fastqc -t 2 ${rawdir}/${base}_1.fastq.gz ${rawdir}/${base}_2.fastq.gz --outdir ${qcdir}
