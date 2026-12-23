#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32000            # in megabytes, unless unit explicitly stated
#SBATCH --time=1-00:00:00        # walltime limit

# Step 4B: map the trimmed reads to each database with KMA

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

R1="${trimdir}/${base}_trim_1.fastq.gz"
R2="${trimdir}/${base}_trim_2.fastq.gz"

for db in ${db_list}; do
    out="${mapdir}/${db}/kma"
    mkdir -p "${out}"

    # KMA also writes <sample>.res (identity, coverage and depth per gene) and <sample>.fsa (consensus sequences)
    # -sam 2096 writes only the reads that KMA accepted. Plain -sam also writes the alignments that KMA itself
    # rejected (chance matches of about 20 bases), and those would then be counted as if they were real hits.
    kma_run kma -ipe "${R1}" "${R2}" -t_db "${dbdir}/${db}/${db}.kma" -o "${out}/${base}" \
            -t ${SLURM_CPUS_PER_TASK} ${kma_options} -na -nf -sam 2096 \
        | gzip -c > "${out}/${base}.kma.sam.gz"

    # Give KMA's output the same layout as BWA's (see scripts/kma_sam_fix.py), then add the NM tag for the identity filter
    amr python3 "${scriptdir}/kma_sam_fix.py" --sam "${out}/${base}.kma.sam.gz" --mode pe \
            --fastq "${R1}" "${R2}" --rg-id "${base}" --sample "${base}" \
        | amr samtools calmd -Q -u - "${dbdir}/${db}/${db}.fasta" \
        | amr samtools sort -n -@ 4 -T "${out}/${base}.sort.${SLURM_JOB_ID}" -o "${out}/${base}.tmp.bam" -

    # The final name only appears when the file is complete
    mv "${out}/${base}.tmp.bam" "${out}/${base}.bam"
    rm -f "${out:?}/${base:?}.kma.sam.gz"
done
