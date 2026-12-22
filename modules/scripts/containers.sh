# Shortcuts for running a program inside a container. Used by the modules:
#   amr bwa mem ...        runs bwa from the AMR++ container (bwa, samtools, python)
#   kma_run kma ...        runs kma from the KMA container

# Folders outside the pipeline that the containers need to see as well: the gene and
# taxonomy files, and the reads that ${trimdir} links to when -t is used
[[ -n "${genes}" ]]    && bind_folders="${bind_folders},$(dirname "${genes}")"
[[ -n "${taxonomy}" ]] && bind_folders="${bind_folders},$(dirname "${taxonomy}")"
[[ -n "${trimmed_input}" ]] && bind_folders="${bind_folders},$(
    readlink -f "${trimmed_input}"/*.fastq.gz | xargs -n 1 dirname | sort -u | paste -sd,)"

# Do not pick up python packages from the user's home folder
export PYTHONNOUSERSITE=1

amr()     { apptainer exec --bind "${bind_folders}" "${amr_sif}" "$@"; }
kma_run() { apptainer exec --bind "${bind_folders}" "${kma_sif}" "$@"; }
