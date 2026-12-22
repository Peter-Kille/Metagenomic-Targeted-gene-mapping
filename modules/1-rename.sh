#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1000            # in megabytes, unless unit explicitly stated
#SBATCH --time=01:00:00        # walltime limit

# Step 1: give the reads standard names and write the sample list

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"
echo "SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK}"

# Write jobscript to output file (good for reproducibility)
cat $0

shopt -s nullglob    # a pattern that matches nothing disappears instead of staying as text

if [[ -n "${trimmed_input}" ]]; then
    # Already trimmed reads: leave them as they are, just list the samples
    folder="${trimmed_input}"
else
    # Rename to <sample>_1.fastq.gz and <sample>_2.fastq.gz
    folder="${rawdir}"
    for mate in 1 2; do
        for file in "${rawdir}"/*_R${mate}_001.f*q.gz "${rawdir}"/*_R${mate}.f*q.gz "${rawdir}"/*_${mate}.fq.gz; do
            base=$(basename "$file" | sed -E "s/(_R${mate}_001|_R${mate}|_${mate})\.(fastq|fq)\.gz$//")
            target="${rawdir}/${base}_${mate}.fastq.gz"
            if [[ -e "$target" ]]; then
                echo "Error: cannot rename $file, $target already exists" >&2
                exit 1
            fi
            mv -v "$file" "$target" || exit 1
        done
    done
fi

# One sample name per line. Every sample needs both files of the pair.
missing=0
: > "${samples}.tmp"
for file in "${folder}"/*_1.fastq.gz; do
    if [[ ! -e "${file%_1.fastq.gz}_2.fastq.gz" ]]; then
        echo "Error: no matching _2.fastq.gz for $file" >&2
        missing=1
    fi
    base=$(basename "$file" _1.fastq.gz)
    echo "${base%_trim}" >> "${samples}.tmp"
done
[[ "$missing" -eq 0 ]] || exit 1

if grep -n '[^A-Za-z0-9._-]' "${samples}.tmp" >&2; then
    echo "Error: sample names may only contain letters, numbers, . _ and - (see above)" >&2
    exit 1
fi
if [[ -n "$(sort "${samples}.tmp" | uniq -d)" ]]; then
    echo "Error: two files give the same sample name: $(sort "${samples}.tmp" | uniq -d | tr '\n' ' ')" >&2
    exit 1
fi
mv "${samples}.tmp" "${samples}"
echo "Samples found: $(wc -l < "${samples}")"
