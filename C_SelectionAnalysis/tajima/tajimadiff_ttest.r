library(dplyr) 
library(ggplot2) 
library(ggfortify)
library(optparse)

# Define options
option_list = list(
  make_option("--pop1_file", type="character",
              help="Path to filtered autosomes theta file for pop1"),
  make_option("--pop2_file", type="character",
              help="Path to filtered autosomes theta file for pop2"),
  make_option(c("-o", "--outdir"), type="character",
              help="Output directory of T-Test results file")
);
# Parse options
opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

pop1 <- read.delim(opt$pop1_file, header=FALSE)
pop2 <- read.delim(opt$pop2_file, header=FALSE)

pop1 <- pop1 %>%
  na.omit() 
colnames(pop1) <- c("info", "Chr", "WinCenter", "tW", "tP", "tF", "tH", "tL", "Tajima", "fuf", "fud", "fayh", "zeng", "nSites")

pop2 <- pop2 %>%
  na.omit() 
colnames(pop2) <- c("info", "Chr", "WinCenter", "tW", "tP", "tF", "tH", "tL", "Tajima", "fuf", "fud", "fayh", "zeng", "nSites")


result <- t.test(pop1$Tajima, pop1$Tajima, paired=TRUE)
capture.output(result, file=paste0(outdir, '/', 'TajimaDiff_Ttest.txt'))

