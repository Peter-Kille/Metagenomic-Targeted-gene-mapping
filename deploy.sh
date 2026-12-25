#!/bin/bash
# Pipeline launcher / driver (same design as metagenomic_slurm).
#  - Run normally, it validates the configuration and then re-submits ITSELF as one small Slurm "driver" job,
#    so nothing has to stay alive on the head node.
#  - The driver submits ONE stage at a time with `sbatch --wait` and only moves on if that stage succeeded.
#  - Finished stages leave a marker in ${workdir}/.done_<stage>; a rerun skips them.
#  - Use -F/--foreground to run the driver in the current shell (e.g. inside tmux/screen) instead.

pipedir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
source "${pipedir}/config/arguments"
source "${pipedir}/config/folders"
source "${pipedir}/config/programs"

# ---- hand over to a driver job ----
if [[ -z "${PIPELINE_DRIVER}" && "${foreground}" != "yes" ]]; then
    driver_id=$(sbatch --parsable \
        --job-name="${NAME}_driver" --partition=${driver_part} \
        --time="${driver_time}" --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=1G \
        --output="${log}/0_driver_%J.out" --error="${log}/0_driver_%J.err" \
        --export=ALL,PIPELINE_DRIVER=1 \
        --wrap "cd '$(pwd -P)' && bash ${CMDLINE}")
    if [[ -z "${driver_id}" ]]; then
        echo "Error: the driver job could not be submitted (try -D epyc -T 3-00:00:00)" >&2
        exit 1
    fi
    echo "Driver job submitted: ${driver_id} (partition ${driver_part}, walltime ${driver_time})"
    echo "  progress: tail -f ${log}/0_driver_${driver_id}.out"
    echo "  cancel:   scancel ${driver_id}   (then scancel any running stage: squeue -u \$USER -n ${NAME})"
    exit 0
fi

# ---- driver: below here runs inside the driver job (or the foreground shell) ----
# the child sbatch calls must not inherit the driver's own memory request
unset SLURM_MEM_PER_NODE SLURM_MEM_PER_CPU SLURM_MEM_PER_GPU

# Usage: run STEP_NAME  <sbatch options...>  <module script>
# Submits one stage, waits for it to finish, and stops the pipeline if it failed.
# STEP_NAME is a label (we use the module's filename without .sh); it names the done-marker file.
run() {
    step_name="$1"       # first argument: a label for this stage
    shift                # remove it, leaving only the sbatch arguments

    marker="${workdir}/.done_${step_name}"

    # 1. Already finished in an earlier run? Then skip it.
    if [ -e "$marker" ]; then
        echo "$(date '+%F %T') SKIP   ${step_name} (done marker found)"
        return 0
    fi

    # 2. Submit the job and wait until it finishes.
    echo "$(date '+%F %T') SUBMIT ${step_name}"
    sbatch --wait --job-name=${NAME} --partition=${PART} \
        --error="${log}/${step_name}_%J.err" --output="${log}/${step_name}_%J.out" "$@"
    exit_code=$?

    # 3. Success: leave a marker. Failure: stop everything.
    if [ "$exit_code" -eq 0 ]; then
        touch "$marker"
        echo "$(date '+%F %T') DONE   ${step_name}"
    else
        echo "$(date '+%F %T') FAILED ${step_name} - stopping the pipeline (see ${log}/${step_name}_*)" >&2
        exit 1
    fi
}

# Usage: redo_if_changed LABEL "current settings" STEP...
# Compares the settings with those of the last run in this work folder. If they changed, the done
# markers of the steps named are removed, so those stages run again instead of keeping old results.
redo_if_changed() {
    label="$1"
    current="$2"
    shift 2
    saved="${workdir}/.settings_${label}"

    if [ -e "$saved" ] && [ "$(cat "$saved")" != "$current" ]; then
        echo "$(date '+%F %T') ${label} changed since the last run in ${workdir} - these stages will run again: $*"
        for step in "$@"; do
            rm -f "${workdir:?}/.done_${step:?}"
        done
    fi
    echo "$current" > "$saved"
}

# Step 1: Rename the reads and list the samples
# INPUT: rawdir (or trimmed_input)   OUTPUT: ${samples}, one sample name per line
# Always runs (it takes seconds), so samples that were added later are noticed.
rm -f "${workdir:?}/.done_1-rename"
run 1-rename "${moduledir}/1-rename.sh"

sample_number=$(wc -l < "${samples}")
if [[ "$sample_number" -eq 0 ]]; then
    echo "Error: no samples found (see ${log}/1-rename_*)" >&2
    exit 1
fi
echo "Samples: ${sample_number}"
if [[ "$sample_number" -gt "$submit_limit" ]]; then
    echo "Error: ${sample_number} samples is more than the ${submit_limit} jobs that can be queued on '${PART}'." >&2
    echo "Use -p epyc, or split the samples over several runs." >&2
    exit 1
fi

# Which stages have to be repeated if something changed since the last run in this work folder?
redo_if_changed samples "${trimmed_input:-${rawdir}} $(cat "${samples}")" \
    2A-fastqc_array 2B-fastp_array 2C-fastqc-trim 2D-link_trimmed_array 4A-bwa_array 4B-kma_array 4C-diamond_array 5A-count_array 5B-snp_array 6-merge X-multiqc
redo_if_changed databases "$(database_settings)" \
    3B-prepare_db 3C-prepare_proteins 4A-bwa_array 4B-kma_array 5A-count_array 5B-snp_array 6-merge
redo_if_changed counting "${count_options}" \
    5A-count_array 5B-snp_array 6-merge
if [[ "${aligners}" == *diamond* ]]; then
    redo_if_changed proteins "$(protein_settings)" \
        3C-prepare_proteins 4C-diamond_array 5A-count_array 6-merge
    redo_if_changed diamond_counting "${diamond_count_options}" \
        5A-count_array 6-merge
fi
redo_if_changed aligners "${aligners}, snp ${snp}, run ${NAME}" \
    3A-containers 3B-prepare_db 5A-count_array 5B-snp_array 6-merge X-multiqc

# The containers are kept outside the work folder, so check that they are still there
if [[ ! -s "${amr_sif}" || ( "${aligners}" == *kma* && ! -s "${kma_sif}" ) || ( "${aligners}" == *diamond* && ! -s "${diamond_sif}" ) ]]; then
    rm -f "${workdir:?}/.done_3A-containers"
fi

# Steps 2 and 3: QC/trimming and the databases do not depend on each other, so they run CONCURRENTLY.
# Mapping (step 4) only starts if every one of them succeeded.
prep_pids=()
(
if [[ -n "${trimmed_input}" ]]; then
    # The reads are already trimmed: link them instead of repeating the QC
    run 2D-link_trimmed_array --array="1-${sample_number}%20" "${moduledir}/2D-link_trimmed_array.sh"
else
    run 2A-fastqc_array --array="1-${sample_number}%20" "${moduledir}/2A-fastqc_array.sh"
    run 2B-fastp_array  --array="1-${sample_number}%20" "${moduledir}/2B-fastp_array.sh"
    run 2C-fastqc-trim  --array="1-${sample_number}%20" "${moduledir}/2C-fastqc-trim.sh"
fi
) &
prep_pids+=($!)

(
run 3A-containers "${moduledir}/3A-containers.sh"
run 3B-prepare_db "${moduledir}/3B-prepare_db.sh"
if [[ "${aligners}" == *diamond* ]]; then
    run 3C-prepare_proteins "${moduledir}/3C-prepare_proteins.sh"
fi
) &
prep_pids+=($!)

prep_failed=0
for pid in "${prep_pids[@]}"; do
    wait "$pid" || prep_failed=1
done
if [[ "$prep_failed" -ne 0 ]]; then
    echo "$(date '+%F %T') QC / database stage failed - NOT starting the mapping (finished stages keep their done markers)" >&2
    exit 1
fi

# Step 4: map the trimmed reads to every database, with the aligners side by side
# INPUT: trimdir, dbdir   WORK: mapdir/<database>/<aligner>/<sample>.bam
# (DIAMOND: mapdir/<genes>/diamond/<sample>_1.tsv.gz and _2.tsv.gz)
# Every array task counts towards the partition's submit limit, so if the arrays
# would not fit in the queue together they run one after the other.
map_pids=()
map_failed=0
aligner_number=$(wc -w <<< "${aligners}")
for aligner in ${aligners}; do
    case "$aligner" in
        bwa) step="4A-bwa_array" ;;
        kma) step="4B-kma_array" ;;
        diamond) step="4C-diamond_array" ;;
    esac
    run "${step}" --array="1-${sample_number}%6" "${moduledir}/${step}.sh" &
    pid=$!
    if [[ $((aligner_number * sample_number)) -gt "$submit_limit" ]]; then
        echo "Too many samples to queue ${aligners} together on '${PART}' - running one aligner at a time"
        wait "$pid" || map_failed=1
    else
        map_pids+=("$pid")
    fi
done
for pid in "${map_pids[@]}"; do
    wait "$pid" || map_failed=1
done
if [[ "$map_failed" -ne 0 ]]; then
    echo "$(date '+%F %T') Mapping failed - NOT counting (finished stages keep their done markers)" >&2
    exit 1
fi

# Step 5: count reads per gene and per level (taxonomic rank, or MEGARes class/mechanism/group)
# INPUT: mapdir   WORK: countdir/<database>/<aligner>/<sample>.*
run 5A-count_array --array="1-${sample_number}%10" "${moduledir}/5A-count_array.sh"

# Step 5B: check resistance genes that need a point mutation (MEGARes only)
if [[ "${snp}" == "yes" ]]; then
    run 5B-snp_array --array="1-${sample_number}%6" "${moduledir}/5B-snp_array.sh"
fi

# Step 6: combine the samples into tables, and compare the aligners
# INPUT: countdir   OUTPUT: outdir/<NAME>/
run 6-merge "${moduledir}/6-merge.sh"

# Step X: MultiQC report (only if the QC was run here)
if [[ -z "${trimmed_input}" ]]; then
    run X-multiqc "${moduledir}/X-multiqc.sh"
fi

echo "$(date '+%F %T') FINISHED - results are in ${outdir}"
