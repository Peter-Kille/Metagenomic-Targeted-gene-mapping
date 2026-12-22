#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32000            # in megabytes, unless unit explicitly stated
#SBATCH --time=12:00:00        # walltime limit

# Step 3B: check the gene and taxonomy files, and build the BWA and KMA indexes

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"
echo "SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK}"

# Write jobscript to output file (good for reproducibility)
cat $0

module load ${apptainer_module}
source "${scriptdir}/containers.sh"
set -e    # stop at the first command that fails

for db in ${db_list}; do
    echo "== ${db} =="
    mkdir -p "${dbdir}/${db}" "${outdir}/${db}"

    if [[ "$db" == "megares" ]]; then
        fasta="${megares_fasta}"
        options="--taxonomy ${megares_annotation} --levels ${megares_levels}"
    else
        fasta="${genes}"
        options="${taxonomy:+--taxonomy ${taxonomy}}"
    fi

    # Writes <db>.fasta (clean names), <db>.annotation.tsv (gene, length, lineage) and <db>.report.txt
    amr python3 "${scriptdir}/prepare_db.py" --fasta "${fasta}" ${options} --output "${dbdir}/${db}/${db}"

    if [[ "${aligners}" == *bwa* ]]; then
        amr bwa index "${dbdir}/${db}/${db}.fasta"
    fi
    if [[ "${aligners}" == *kma* ]]; then
        kma_run kma_index -i "${dbdir}/${db}/${db}.fasta" -o "${dbdir}/${db}/${db}.kma"
    fi

    # Keep the annotation with the results
    cp "${dbdir}/${db}/${db}.annotation.tsv" "${dbdir}/${db}/${db}.report.txt" "${outdir}/${db}/"
done
