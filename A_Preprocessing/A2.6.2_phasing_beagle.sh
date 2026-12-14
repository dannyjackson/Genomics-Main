#!/bin/bash

# Usage message function
usage() {
    echo "Usage: $0 -p <parameter_file> -i <individual list file> -o <outfile name>"
    echo ""
    echo "This script phases a VCF file using BEAGLE. This is an ALTERNATIVE script to A2.6.2_phasing_whatshap.sh."
    echo "Unlike whatshap phasing that uses the IND-VCFs and MASKs generated in A2.4_individual_mask_vcf.sh, this BEAGLE pipeline will phase just from the VCFs"
    echo "This script will first bcftools merge all INDVCFs by user-defined population and chromosome, then phase for each chromosome. Unmerges phased VCF afterwards"
    echo "It is best run as a Slurm array that calls this script for each population."
    echo ""
    echo "Required arguments:"
    echo "  -p  Path to the parameter file (e.g., params_preprocessing.sh in the GitHub repository)."
    echo "  -i  File containing list of individuals to include in the merged VCF. You should be careful in defining your populations for phasing (ie: probably shouldn't phase temporally separated populations together)."
    echo "  -o  Intermediate merged output file name"
    exit 1
}

# Parse command-line arguments
while getopts ":p:i:o:" option; do
    case "${option}" in
        p) PARAMS=${OPTARG} ;;
        i) IND_LST=${OPTARG} ;;
        o) OUTNAME=${OPTARG} ;;
        *) echo "Invalid option: -${OPTARG}" >&2; usage ;;
    esac
done

# Ensure all required arguments are provided
if [[ -z "$PARAMS" || -z "$OUTNAME" || -z "$IND_LST" ]]; then
    echo "Error: Missing required arguments."
    usage
fi

# Load parameters
source "${PARAMS}"

# Ensure OUTDIR is set
if [ -z "$OUTDIR" ]; then
    echo "Error: OUTDIR is not defined. Please set this variable."
    exit 1
fi

echo "Merging VCFs by Sample Set: $IND_LST"
echo "Assuming INDVCFs in ${OUTDIR}/datafiles/msmc/vcf..."

# Ensure the scaffold list exists
SCAFFOLD_LIST="${OUTDIR}/referencelists/SCAFFOLDS.txt"
if [[ ! -f "$SCAFFOLD_LIST" ]]; then
    echo "Error: Scaffold list file not found: $SCAFFOLD_LIST"
    exit 1
fi

while read -r SCAFFOLD; do
    echo "Processing scaffold: $SCAFFOLD"

    VCF_MERGED="${OUTDIR}/datafiles/msmc/vcf/${OUTNAME}.${SCAFFOLD}.vcf.gz"
    VCF_PHASED="${OUTDIR}/datafiles/msmc/vcf/${OUTNAME}.${SCAFFOLD}.phased"
    
    # Get list of IndVCFs to include in merge from sample names
    for ind in $(cat ${IND_LST})
        do
        INDVCF=${OUTDIR}/datafiles/msmc/vcf/${ind}.${SCAFFOLD}.vcf 
        if [[ ! -f "$INDVCF.gz" ]]; then
            bgzip ${INDVCF} --keep
            tabix ${INDVCF}.gz
        fi
        echo $INDVCF.gz >> ${OUTDIR}/datafiles/msmc/vcf/${OUTNAME}_${SCAFFOLD}_IND.tmp
    done

    # Merge
    echo "Merging VCF for $SCAFFOLD"
    bcftools merge -Oz -o ${VCF_MERGED} `cat ${OUTDIR}/datafiles/msmc/vcf/${OUTNAME}_${SCAFFOLD}_IND.tmp`
    bcftools index ${VCF_MERGED}

    # Phase
    echo "Phasing merged VCF"
    beagle -Xmx14g gt=${VCF_MERGED} out=${VCF_PHASED}
    bcftools index ${VCF_PHASED}.vcf.gz

    # Unmerge
    for ind in $(cat ${IND_LST})
        do 
        echo "Splitting $SCAFFOLD VCF by $ind"
        bcftools view -s ${ind} -Oz -o "${OUTDIR}/datafiles/msmc/vcf/${ind}.${SCAFFOLD}.phased.vcf.gz" ${VCF_PHASED}.vcf.gz
    done

    rm ${OUTDIR}/datafiles/msmc/vcf/${OUTNAME}_${SCAFFOLD}_IND.tmp

done < "$SCAFFOLD_LIST"



echo "VCF phasing for ${OUTNAME} completed."
date