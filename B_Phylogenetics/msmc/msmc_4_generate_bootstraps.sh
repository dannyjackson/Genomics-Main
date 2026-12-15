#!/bin/bash

# all parameters come from the msmc_param control file
# make edits there before using this script!

# Check for at least one argument (parameter file path)
if [ $# -lt 1 ]; then
    echo "Usage: $0 -p <path_to_parameter_file>"
    echo "This script generates input files for MSMC. Easiest run in a slurm array for mulitple populations"
    echo "Required Argument:"
    echo "  -p   Path to msmc parameter file"
    echo "Optional Argument:"
    echo "  -r   Boolean to automatically run MSMC after bootstraps are generated. Defaults to false"
    exit 1
fi

RUN_MSMC=false

# Parse command-line arguments
while getopts ":p:r" opt; do
    case "${opt}" in
        p) PARAMS=${OPTARG} ;;
        r) RUN_MSMC=true ;;
        *) echo "Invalid option: -${OPTARG}"
           exit 1 
           ;;
    esac
done

# Ensure parameter file is provided and exists
if [ -z "${PARAMS}" ]; then
    echo "Error: No parameter file provided." >&2
    exit 1
elif [ ! -f "${PARAMS}" ]; then
    echo "Error: Parameter file '${PARAMS}' not found." >&2
    exit 1
fi

source "${PARAMS}"


if [ -d "${OUTDIR}/datafiles/bootstraps/${POP_OR_IND}" ]; then
    echo "${POP_OR_IND} bootstrap input directory found"
else
    mkdir -p ${OUTDIR}/datafiles/bootstraps/${POP_OR_IND}/log_and_loop
fi

#input for the bootstrapping
BS_INPUT=`for s in $(cat ${OUTDIR}/referencelists/SCAFFOLDS.txt); do find ${OUTDIR}/datafiles/msmc/input/ -maxdepth 1 -name "msmc_input.*${POP_OR_IND}.${s}*.txt"; done`

echo "Bootstrap_Input: ${BS_INPUT}"

#output from the bootstrapping 
BS_OUTPUT=${OUTDIR}/datafiles/msmc/bootstraps/${POP_OR_IND}/${POP_OR_IND}.bootstrap
echo $BS_OUTPUT

echo "generating bootstraps for ${IND}"
python3 ${PROGDIR}/msmc-tools/multihetsep_bootstrap.py --out_dir_prefix $BS_OUTPUT --files $BS_INPUT

ls -d ${OUTDIR}/datafiles/msmc/bootstraps/${POP_OR_IND}/${POP_OR_IND}.bootstrap_* > ${OUTDIR}/datafiles/msmc/bootstraps/boots_file_lsts/${POP_OR_IND}.bs_list.txt

echo "Finished generating bootstraps for ${POP_OR_IND}"

if [[ "$RUN_MSMC" == true ]]; then
    echo "Submitting slurm array to run MSMC on Bootstraps for ${POP_OR_IND}"
    sbatch --account=mcnew \
        --job-name=bootstrap_msmc_array.${POP_OR_IND} \
        --partition=standard \
        --output=%x_%a.out \
        --nodes=1 \
        --ntasks=${THREADS} \
        --time=72:00:00 \
        --array=1-20 <<EOF
#!/bin/bash
BOOT="\$(sed "\${SLURM_ARRAY_TASK_ID}q;d" ${OUTDIR}/datafiles/msmc/bootstraps/boots_file_lsts/${POP_OR_IND}.bs_list.txt )"
source ${SCRIPTDIR}/Genomics-Main/B_Phylogenetics/msmc/msmc_4_run_bootstraps.sh -p ${PARAMS} -b "\${BOOT}"
EOF
fi