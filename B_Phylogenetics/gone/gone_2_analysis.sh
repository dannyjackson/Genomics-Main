#!/bin/bash

if [ $# -lt 1 ]; then
    echo "Usage: $0 -p <parameter_file>

Use GONE2 to generate estimates of recent Ne from variant data. All input files should be placed into a single input directory and named with the same prefix (as required by GONE2).
Assumes genotype data file is VCF
This script designed to be run for multiple replicate runs of the same inputs

Required argument:
  -p  Path to the gone parameter file (must reference base parameter file).
  -r  Replicate Number"
    exit 1
fi

REC_RATE=NONE
GENO_DTYPE=0

# Parse command-line arguments
while getopts p:r: option; do
    case "${option}" in
        p) PARAMS=${OPTARG};;
        r) REP=${OPTARG};;
        *) echo "Invalid option: -${OPTARG}" >&2; exit 1;;
    esac
done

if [ -z "${PARAMS}" ]; then
    echo "Error: No parameter file provided." >&2
    exit 1
fi

# Load parameters
source "${PARAMS}"

printf "\n\n\n\n"
date
echo "Current script: gone_2_analysis.sh"

echo "Pulling input files from directory: ${INPUTDIR}"
echo "Using genotype data type option: ${GENO_DTYPE}"

INPUTFILE=$(find ${INPUTDIR}/*.vcf)

RECOMB_OPT=""
if [ "$REC_RATE" == "NONE" ]; then
    echo "Assuming properly named recombination map provided in input directory..."
    echo "Running GONE with ${NUMIND} individuals with recombination map..."
else
    echo "User provided constant recombination rate ${REC_RATE}. Proceeding without recombination map"
    echo "Running GONE with ${NUMIND} individuals with constant recombination rate of ${REC_RATE}..."
    RECOMB_OPT="-r ${REC_RATE}"
fi

SNP_OPT=""
if [ "$NUM_SNPS" == "ALL" ]; then
    echo "Using all SNPs in input file..."
else
    echo "User provided SNP count ${NUM_SNPS}..."
    SNP_OPT="-s ${NUM_SNPS}"
fi

RESULT_DIR=${OUTDIR}/analyses/gone2/${OUTNAME}_${REP}
if [ ! -d "$RESULT_DIR" ]; then
  echo "Directory ${RESULT_DIR} does not exist. Creating it now..."
  mkdir -p "$RESULT_DIR" # -p creates parent directories if they don't exist
else
  echo "Directory ${RESULT_DIR} already exists. Moving on..."
fi

${PROGDIR}/GONE2/gone2 -g $GENO_DTYPE -i $NUMIND -t ${THREADS} ${RECOMB_OPT} ${SNP_OPT} ${INPUTFILE} -M ${MAF} -o ${RESULT_DIR}/${OUTNAME}_${REP} # -S ${SEED}

echo "Completed GONE Analysis for $OUTNAME Replicate $REP"