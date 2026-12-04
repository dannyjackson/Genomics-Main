# Basic example of plotting gone results across multiple populations in a time series
library(dplyr)
library(ggplot2)

cat("Parsing command-line arguments...\n")
# Parse command-line arguments
args <- commandArgs(trailingOnly = TRUE)
pop1_ne_fpath <- args[1]
pop2_ne_fpath <- args[2]
num_gens <- args[3] # Number of generations
pop1_color <- args[4]
pop2_color <- args[5]
outname <- args[6]

 
df_pop1 <- read.csv(pop1_ne_fpath, sep = '\t')
df_pop2 <- read.csv(pop2_ne_fpath, sep = '\t')

df_pop1 <- df_pop1 %>% mutate(pop='pop1')
df_pop2 <- df_pop2 %>% mutate(pop='pop2')

df_full <- rbind(df_pop1, df_pop2) # Combine data comparing Ne estimates between time-separated populations
df_full <- df_full %>%
  filter(Generation <=num_gens) # Apply whatever data filters you want. GONE is only good up to 200 generations

color_codes <- c(pop1=pop1_color, pop2=pop2_color)

df_full %>%
  ggplot(aes(x=Generation, y=Ne_diploids, color = time)) +
  geom_step() +
  scale_color_manual(values = color_codes, name='Population')

plot_fname = paste(c('gone_', opt$outname, '.png'), collapse = '')
ggsave(filename = plot_fname, plot = plot, device = 'png', width = 8, height = 5)