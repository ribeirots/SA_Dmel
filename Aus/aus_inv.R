# =========================
# Load required libraries
# =========================
library(poolfstat)  # handling Pool-Seq data and VCFs
library(dplyr)      # data manipulation
library(tidyr)      # reshaping data
library(ggplot2)    # plotting


# =========================
# Filtering parameters
# =========================
mincov = 10        # minimum coverage per pool
# ensures that the smallest non-zero frequency is >= ~0.05 (2/40)
minmaf = 0.05      # minimum minor allele frequency
mincov_from_all_pops = 40  # not explicitly used later
full_alt_freq <- c()       # container for all SNP alt allele frequencies


# =========================
# Loop over chromosomes
# =========================
for(chrm in c("X","2L","2R", "3L", "3R")){
  
  # Read VCF and convert to pooldata object
  aus_pools_full <- vcf2pooldata(
    vcf.file = paste0("/dados/tiago/Oceania/dest.oceania_", chrm, ".vcf.gz"),
    poolsizes = c(17*2, 634*2, 634*2, 634*2, 634*2, 634*2, 634*2, 634*2),
    poolnames = c("Que", "Inn", "Yep", "Isl", "Ham", "MtG", "Luc", "Hil"),
    min.cov.per.pool = 1,
    min.maf = 0.01,
    remove.indels = TRUE,
    min.dist.from.indels = 3
  )
  
  # Subset data:
  #  - remove Que (pool.index starts at Inn)
  #  - enforce coverage and MAF thresholds
  aus_pools <- pooldata.subset(
    aus_pools_full,
    pool.index = c(2, 3, 4, 5, 6, 7, 8),
    min.cov.per.pool = mincov,
    min.maf = minmaf,
    return.snp.idx = TRUE,
    verbose = FALSE
  )
  
  # =========================
  # Loop over SNPs
  # =========================
  for(i in seq_len(aus_pools@nsnp)){
    
    # Calculate reference allele frequencies
    popfreqs <- aus_pools@refallele.readcount[i, ] /
      aus_pools@readcoverage[i, ]
    
    # Convert to alternate allele frequencies
    df <- data.frame(t(1 - popfreqs))
    colnames(df) <- aus_pools@poolnames
    
    # Extract SNP metadata (chromosome, position, alleles, etc.)
    infosite <- as.data.frame(aus_pools@snp.info[i, , drop = TRUE])
    
    # Combine SNP info with allele frequencies
    alt_freqs <- cbind(infosite, df)
    
    # Append to full dataset
    full_alt_freq <- rbind(full_alt_freq, alt_freqs)
  }
}


# =========================
# Save per-SNP alt frequencies
# =========================
write.table(
  full_alt_freq,
  file = "/dados/tiago/Oceania/alt_frequencies.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)


# =========================
# Load inversion marker metadata (Kapun et al. 2014)
# =========================
df_inv_kapun <- read.table(
  "/home/tiagoribeiro/SA_cline_smk/dados/meta/inv_alleles_kapun2014.csv",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

# Standardize column names
names(df_inv_kapun)[names(df_inv_kapun) == "Position_v6"] <- "Position"
names(df_inv_kapun)[names(df_inv_kapun) == "Allele"] <- "KapunAllele"

# Remove unused position column
df_inv_kapun$Position_v5 <- NULL


# =========================
# Merge SNP frequencies with inversion data
# =========================
inv_freq <- merge(
  full_alt_freq,
  df_inv_kapun,
  by = c("Chromosome", "Position")
)

# Sanity check: confirm alternate allele corresponds to inversion allele
inv_freq$AltAllele == inv_freq$KapunAllele


# =========================
# Average frequencies per inversion
# =========================
summ_inv_freq <- aggregate(
  inv_freq[, c("Inn", "Yep", "Isl", "Ham", "MtG", "Luc", "Hil")],
  by = list(Inversion = inv_freq$Inversion),
  FUN = mean,
  na.rm = TRUE
)

# Save summarized inversion frequencies
write.table(
  summ_inv_freq,
  file = "/dados/tiago/Oceania/inv_summary_frequencies.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)


# =========================
# Latitude information (north → south)
# =========================
lat = c(17.51, 23.13, 25.17, 37.43, 37.82, 41.23, 43)


# =========================
# Transpose summary for plotting
# =========================
# Remove inversion column and transpose
summ_t <- as.data.frame(
  t(summ_inv_freq[, -which(names(summ_inv_freq) == "Inversion")])
)

# Use inversion names as column headers
colnames(summ_t) <- summ_inv_freq$Inversion

# Add latitude and population identifiers
summ_t$latitude <- lat
summ_t$Population <- rownames(summ_t)
rownames(summ_t) <- NULL


# =========================
# Convert to long format for ggplot
# =========================
inv_gg_df <- summ_t %>%
  pivot_longer(
    cols = -c(Population, latitude),
    names_to = "Inversion",
    values_to = "Frequencies"
  ) %>%
  rename(Latitude = latitude)


# =========================
# Order populations by latitude
# =========================
pop_levels <- inv_gg_df %>%
  distinct(Population, Latitude) %>%
  arrange(Latitude) %>%
  pull(Population)

inv_gg_df <- inv_gg_df %>%
  mutate(Population = factor(Population, levels = pop_levels))

# Lookup table for x-axis labels
pop_labs <- inv_gg_df %>%
  distinct(Population, Latitude) %>%
  arrange(Latitude)


# =========================
# Plot inversion clines
# =========================
gg_inv <- ggplot(
  inv_gg_df,
  aes(x = Latitude, y = Frequencies, color = Inversion, group = Inversion)
) +
  geom_point() +
  geom_line() +
  scale_x_continuous(
    breaks = pop_labs$Latitude,
    labels = pop_labs$Population
  ) +
  theme_bw() +
  labs(
    x = "Population (N to S)",
    y = "Frequencies"
  )


# =========================
# Save figures
# =========================
ggsave("/dados/tiago/Oceania/gg_inv.pdf", gg_inv, width = 8, height = 5)
ggsave("/dados/tiago/Oceania/gg_inv.png", gg_inv, width = 8, height = 5, dpi = 300)
