#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=48000            # in megabytes, unless unit explicitly stated
#SBATCH --time=12:00:00        # walltime limit

# Step 5A: count read pairs per gene and per level, for each database and aligner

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
set -e    # stop at the first command that fails

for db in ${db_list}; do
    # A pair whose two reads hit different genes: for MEGARes both genes count at every level, as in AMR++.
    # For a taxonomy the pair counts once per taxon.
    if [[ "$db" == "megares" ]]; then level_counting="sum"; else level_counting="fragment"; fi

    for aligner in $(aligners_for "$db"); do
        out="${countdir}/${db}/${aligner}"
        mkdir -p "${out}"
        if [[ "$aligner" == "diamond" ]]; then
            # The same tables, and <sample>.kinds.tsv: read pairs of the genes, the look-alikes and rpoB
            amr python3 "${scriptdir}/count_diamond.py" \
                --hits "${mapdir}/${db}/diamond/${base}_1.tsv.gz" "${mapdir}/${db}/diamond/${base}_2.tsv.gz" \
                --annotation "${dbdir}/${db}/${db}.annotation.tsv" \
                ${diamond_count_options} --output "${out}/${base}"
            continue
        fi
        # Writes <sample>.genes.tsv, <sample>.levels.tsv and <sample>.coverage.tsv
        amr python3 "${scriptdir}/count_genes_taxa.py" \
            --bam "${mapdir}/${db}/${aligner}/${base}.bam" --aligner ${aligner} \
            --annotation "${dbdir}/${db}/${db}.annotation.tsv" \
            --analyzer-dir "${scriptdir}" \
            --level-counting ${level_counting} ${count_options} \
            --output "${out}/${base}"
    done
done
