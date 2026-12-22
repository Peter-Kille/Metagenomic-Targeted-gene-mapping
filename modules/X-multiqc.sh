#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000            # in megabytes, unless unit explicitly stated
#SBATCH --time=04:00:00        # walltime limit

# Step X: MultiQC report of the QC steps

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"
echo "SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK}"

# Write jobscript to output file (good for reproducibility)
cat $0

module load ${multiqc_module}

multiqc --force ${qcdir} ${trimdir} ${trimqc} --outdir ${multiqcdir} || exit 1

mkdir -p ${outdir}/multiqc
cp -R ${multiqcdir}/* ${outdir}/multiqc/
