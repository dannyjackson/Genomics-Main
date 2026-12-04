# GONE2 Pipeline - Estimating Recent Effective Population Size
===========================================

Estimating Recent Effective Population Size (Ne) over time in GONE2 should follow the outline below.

## Script Requirements
- Run `gone_setup.sh`. NOTE: Some GONE2 scripts may require executable permissions to run. `chmod +x file_name`
- Depending on sample size, you may need to boost the memory limit/max loci allowed by GONE2. See the developer docs and `gone_setup.sh` for examples.

===========================================
# Pipeline

**Generating Input Files**

Run `gone_1_input_generation.sh` or similar VCF filtering. 

GONE2 requires chromosomes larger than 20cM, so subsetting is almost always required. Also filtering for no missing data, only biallelic polymorphic sites, and user-specified minor allele frequency threshold (GONE2 defaults to 0.05).

There is a basic example of using PLINK to generate a .map file. This step will not contain info on genetic distances (cM) per SNP (required by GONE2). If you have a suitable reference recombination map for your organism, you can consider using it in later analysis

**Running GONE2**

Run GONE2 using `gone_2_analysis.sh`. Requires a parameter file (see example: `params_gone.sh`). 

**Plotting Outputs**

Ne estimates are stored under the filename `outname_GONE2_Ne` file, a tab-delimited file denoting the mean estimates of population size for each generation. You can use `gone_3_plot.r` for a basic example of how to plot a demography comparison between two populations.

Additional run stats are stored in `popname_GONE2_STATS`.


===========================================
# Additional Notes

- Original GONE Publication: https://doi.org/10.1093/molbev/msaa169
- GONE1 Repo: https://github.com/esrud/GONE
- GONE2 Repo: https://github.com/esrud/GONE2.git

===========================================
