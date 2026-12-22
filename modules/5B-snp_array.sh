#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32000            # in megabytes, unless unit explicitly stated
#SBATCH --time=12:00:00        # walltime limit

# Step 5B: SNP verification of MEGARes genes (same steps as in AMR++)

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

for aligner in ${aligners}; do
    genes_table="${countdir}/megares/${aligner}/${base}.genes.tsv"
    snpdir="${countdir}/megares/${aligner}/snp"
    result="${snpdir}/${base}.snp_genes.tsv"
    mkdir -p "${snpdir}"

    # The tool cannot handle a sample without any resistance genes
    if [[ $(wc -l < "${genes_table}") -le 1 ]]; then
        echo "${base} has no MEGARes hits with ${aligner} - nothing to verify"
        cp "${genes_table}" "${result}"
        continue
    fi

    # The tool must be run from a folder that holds its files, and it misreads sample names with a dot.
    # So work in a new temporary folder, on a sample simply called "sample".
    tmp=$(mktemp -d "${snpdir}/tmp_${base}_XXXXXX")
    cp -r "${snp_tool_dir}"/* "${tmp}/"
    cd "${tmp}"
    { echo "gene_accession,sample"; tail -n +2 "${genes_table}" | tr '\t' ','; } > matrix.csv

    # Leave out the few reads that crash the tool (listed in the dropped_reads file)
    amr python3 "${scriptdir}/snp_read_guard.py" -i "${mapdir}/megares/${aligner}/${base}.bam" -o sample.bam \
        --dropped "${snpdir}/${base}.dropped_reads.tsv" -t ${SLURM_CPUS_PER_TASK}

    amr python3 -u SNP_Verification.py -c config.ini -t ${SLURM_CPUS_PER_TASK} -a true \
        -i sample.bam -o SNPs --count_matrix matrix.csv --detailed_output=all

    amr python3 "${scriptdir}/extract_snp_column.py" --sample-id sample \
        --matrix SNPs/SNPs_matrix.csv --out-tsv snp_genes.tsv
    for table in snp_coverage_stats snp_verification_summary resistant_reads; do
        if [[ -f "SNPs/sample/SNPs_${table}.csv" ]]; then
            cp "SNPs/sample/SNPs_${table}.csv" "${snpdir}/${base}.${table}.csv"
        fi
    done
    mv snp_genes.tsv "${result}"

    cd "${workdir}"
    rm -rf "${tmp:?}"
done
