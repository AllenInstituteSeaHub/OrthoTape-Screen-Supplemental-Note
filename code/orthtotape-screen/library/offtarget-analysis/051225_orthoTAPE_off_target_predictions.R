# orthoTAPE off target prediction of gRNA spacers in screen
# Date: May 12, 2025
# Author: Florence Chardon
# For: Write team (Emily Cliff, Molly Gasperini)

# Input data: outputs of CRISPRoff, run in batches through this webserver: https://rth.dk/resources/crispr/crisproff/ (batches of 100)

# Goal: Go into each subfolder in CRISPRoff directory, find all *.CRISPRoff.final.tsv.gz files,
# and for each, count number of "CRITICAL", "MAJOR", or "MODERATE" rows.
# Also extract the ONTARGET sequence (TargetSeq column) and write a summary CSV.

# Note on 5/12 - the results df only has 947 gRNAs, but it should have 957; not sure why there is this discrepancy (need to look into it)

library(dplyr)
library(readr)
library(stringr)
library(ggplot2)

# Set working directory
root_dir <- "/Users/flo.chardon/Library/CloudStorage/GoogleDrive-florence.chardon@alleninstitute.org/.shortcut-targets-by-id/1QG5AZidmgP9URvNgHtgYmvV85i-HwF9l/Lab - Dexter Yard/Read/Analysis_results/051225_orthoTAPE_off_target_predictions/CRISPRoff/results/"

# Find all matching subfolders
subdirs <- list.dirs(root_dir, recursive = FALSE)
subdirs <- subdirs[grepl("CRISPRoff_[A-Za-z0-9_]+$", subdirs)]
subdirs

# Initialize results
results <- data.frame()

# Severity levels of interest
levels_of_interest <- c("CRITICAL", "MAJOR", "MODERATE")

for (subdir in subdirs) {
  subfolder_name <- basename(subdir)
  files <- list.files(subdir, pattern = "CRISPRoff\\.final\\.tsv\\.gz$", full.names = TRUE)
  
  for (file in files) {
    lines <- readLines(gzfile(file))
    
    # Extract genome assembly from header (want to confirm that it uses the mouse genome!)
    genome_line <- grep("genome assembly", lines, value = TRUE)
    genome_assembly <- if (length(genome_line) > 0) {
      match <- str_match(genome_line, "assembly:\\s*'([^']+)'")
      if (!is.na(match[1, 2])) match[1, 2] else NA
    } else {
      NA
    }
    
    # Identify where data begins (first non-# line)
    data_start <- which(!startsWith(lines, "#"))[1]
    
    # Read data from first non-comment line onward
    df <- read_tsv(file, skip = data_start - 1, show_col_types = FALSE)
    
    # Skip if expected columns are missing
    if (!all(c("Off-targeting level", "TargetSeq") %in% colnames(df))) next
    
    # Extract gRNA sequence from ONTARGET row
    ontarget_row <- df %>% filter(`Off-targeting level` == "ONTARGET") %>% slice(1)
    gRNA_seq <- if (nrow(ontarget_row) > 0) ontarget_row$TargetSeq else NA
    
    # Count severity levels
    counts <- df %>%
      filter(`Off-targeting level` %in% levels_of_interest) %>%
      count(`Off-targeting level`) %>%
      tidyr::pivot_wider(names_from = `Off-targeting level`, values_from = n, values_fill = 0)
    
    # Add missing columns if not present
    for (level in levels_of_interest) {
      if (!(level %in% colnames(counts))) {
        counts[[level]] <- 0
      }
    }
    
    # Record results
    results <- bind_rows(results, data.frame(
      CRISPRoff_subfolder = subfolder_name,
      gRNA_sequence = gRNA_seq,
      genome_assembly = genome_assembly,
      CRITICAL = counts$CRITICAL,
      MAJOR = counts$MAJOR,
      MODERATE = counts$MODERATE
    ))
  }
}

# Write to CSV
write_csv(results, "~/Downloads/gRNA_summary.csv")
cat("Results written to ~/Downloads/gRNA_summary.csv\n")

# Reshape to long format
df_long <- results %>%
  pivot_longer(cols = c(CRITICAL, MAJOR, MODERATE),
               names_to = "Category",
               values_to = "Count")

df_long <- df_long %>%
  mutate(highlight = ifelse(CRISPRoff_subfolder == "CRISPRoff_TAPE_spacer_Choi_et_al", "highlight", "normal"))

ggplot(df_long, aes(x = Count, fill = Category)) +
  geom_histogram(bins = 100, position = "identity", alpha = 1) +
  scale_fill_manual(values = c(
    "MODERATE" = "#FDB863",
    "MAJOR" = "#E66101",
    "CRITICAL" = "#B2182B"
  )) +
  theme_minimal()+
labs(
  title = "Distribution of off-target hit counts by category",
  x = "Count",
  y = "Number of gRNA targets",
  fill = "Category"
) +
  geom_vline(xintercept = 1460, linetype = "dashed", color = "#FDB863")+
  geom_vline(xintercept = 886, linetype = "dashed", color = "#E66101")+
  geom_vline(xintercept = 149, linetype = "dashed", color = "#B2182B")

#log scale x axis
ggplot(df_long, aes(x = Count, fill = Category)) +
  geom_histogram(bins = 100, position = "identity", alpha = 1) +
  scale_fill_manual(values = c(
    "MODERATE" = "#FDB863",
    "MAJOR" = "#E66101",
    "CRITICAL" = "#B2182B"
  )) +
  theme_minimal()+
  labs(
    title = "Distribution of off-target hit counts by category",
    x = "Count",
    y = "Number of gRNA targets",
    fill = "Category"
  ) +
  geom_vline(xintercept = 1460, linetype = "dashed", color = "#FDB863")+
  geom_vline(xintercept = 886, linetype = "dashed", color = "#E66101")+
  geom_vline(xintercept = 149, linetype = "dashed", color = "#B2182B")+
  scale_x_log10()

#facet wrapped
vline_data <- data.frame(
  Category = c("MODERATE", "MAJOR", "CRITICAL"),
  xintercept = c(1460, 886, 149)
)

ggplot(df_long, aes(x = Count, fill = Category)) +
  geom_histogram(bins = 100, position = "identity", alpha = 1) +
  scale_fill_manual(values = c(
    "MODERATE" = "#FDB863",
    "MAJOR" = "#E66101",
    "CRITICAL" = "#B2182B"
  )) +
  facet_wrap(~ Category, nrow = 3, scales = "free_y") +
  theme_minimal() +
  labs(
    title = "Distribution of off-target hit counts by category",
    x = "Count",
    y = "Number of gRNA targets",
    fill = "Category"
  ) +
  geom_vline(
    data = vline_data,
    aes(xintercept = xintercept),
    linetype = "dashed",
    inherit.aes = FALSE
  ) +
  scale_color_manual(values = c(
    "MODERATE" = "#FDB863",
    "MAJOR" = "#E66101",
    "CRITICAL" = "#B2182B"
  ))+
  scale_x_log10()

## b.	Dot plot of number of total off target predictions (above selected score/level cut off) vs. percent of predictions 
## that would edit within a gene. Each dot represents a pegRNA spacer sequence from the orthoTAPE library. 
## – CRISPRoff v1.2 only.

# orthoTAPE off target prediction of gRNA spacers
# Updated to compute: total off-targets and % overlapping a gene
# Date: May 12, 2025
# Author: Florence Chardon

library(dplyr)
library(readr)
library(stringr)
library(ggplot2)

# Set root directory
root_dir <- "/Users/flo.chardon/Library/CloudStorage/GoogleDrive-florence.chardon@alleninstitute.org/.shortcut-targets-by-id/1QG5AZidmgP9URvNgHtgYmvV85i-HwF9l/Lab - Dexter Yard/Read/Analysis_results/051225_orthoTAPE_off_target_predictions/CRISPRoff/results/"

# Find matching subdirectories
subdirs <- list.dirs(root_dir, recursive = FALSE)
subdirs <- subdirs[grepl("CRISPRoff_[A-Za-z0-9_]+$", subdirs)]

# Initialize results
results <- data.frame()
levels_of_interest <- c("CRITICAL", "MAJOR", "MODERATE")

# Loop through subdirs and files
for (subdir in subdirs) {
  subfolder_name <- basename(subdir)
  files <- list.files(subdir, pattern = "CRISPRoff\\.final\\.tsv\\.gz$", full.names = TRUE)
  
  for (file in files) {
    lines <- readLines(gzfile(file))
    
    # Extract genome assembly
    genome_line <- grep("genome assembly", lines, value = TRUE)
    genome_assembly <- if (length(genome_line) > 0) {
      match <- str_match(genome_line, "assembly:\\s*'([^']+)'")
      if (!is.na(match[1, 2])) match[1, 2] else NA
    } else {
      NA
    }
    
    # First non-comment line
    data_start <- which(!startsWith(lines, "#"))[1]
    df <- read_tsv(file, skip = data_start - 1, show_col_types = FALSE)
    
    if (!all(c("Off-targeting level", "TargetSeq", "OverlappingGene") %in% colnames(df))) next
    
    # Extract ONTARGET sequence
    ontarget_row <- df %>% filter(`Off-targeting level` == "ONTARGET") %>% slice(1)
    gRNA_seq <- if (nrow(ontarget_row) > 0) ontarget_row$TargetSeq else NA
    
    # Off-targets only
    offtargets <- df %>% filter(`Off-targeting level` %in% levels_of_interest)
    
    # Count severity levels
    counts <- offtargets %>%
      count(`Off-targeting level`) %>%
      tidyr::pivot_wider(names_from = `Off-targeting level`, values_from = n, values_fill = 0)
    
    # Ensure all columns are present
    for (level in levels_of_interest) {
      if (!(level %in% colnames(counts))) {
        counts[[level]] <- 0
      }
    }
    
    # Total off-targets
    total_offtargets <- nrow(offtargets)
    
    # Off-targets overlapping genes
    gene_hits <- offtargets %>%
      filter(!is.na(OverlappingGene), OverlappingGene != "intergenic") %>%
      nrow()
    
    percent_gene_hits <- if (total_offtargets > 0) {
      100 * gene_hits / total_offtargets
    } else {
      NA
    }
    
    # Append to results
    results <- bind_rows(results, data.frame(
      CRISPRoff_subfolder = subfolder_name,
      gRNA_sequence = gRNA_seq,
      genome_assembly = genome_assembly,
      CRITICAL = counts$CRITICAL,
      MAJOR = counts$MAJOR,
      MODERATE = counts$MODERATE,
      total_offtargets = total_offtargets,
      percent_gene_hits = percent_gene_hits
    ))
  }
}

results <- results %>%
  mutate(group = ifelse(grepl("CRISPRoff_TAPE_spacer_Choi_et_al", CRISPRoff_subfolder), "TAPE", "Other"))

# Save results if desired
write_csv(results, "~/Downloads/gRNA_offtarget_gene_overlap_summary.csv")
cat("Results written to ~/Downloads/gRNA_offtarget_gene_overlap_summary.csv\n")

# Plot: total off-targets vs. % overlapping a gene
ggplot(results, aes(x = total_offtargets, y = percent_gene_hits, color = group)) +
  geom_point(alpha = 0.5, size = 2) +
  scale_color_manual(values = c("TAPE" = "#B2182B", "Other" = "#2b8cbe")) +
  theme_minimal() +
  labs(
    title = "Off-target predictions with overlapping gene percentages",
    x = "Total off-target predictions (MAJOR + MODERATE + CRITICAL)",
    y = "Percent off-targets within a gene",
    caption = "Each dot represents a gRNA spacer sequence"
  )

# log scale
ggplot(results, aes(x = total_offtargets, y = percent_gene_hits, color = group)) +
  geom_point(alpha = 0.5, size = 2) +
  scale_color_manual(values = c("TAPE" = "#B2182B", "Other" = "#2b8cbe")) +
  theme_minimal() +
  labs(
    title = "Off-target predictions with overlapping gene percentages",
    x = "Total off-target predictions (MAJOR + MODERATE + CRITICAL)",
    y = "Percent off-targets within a gene",
    caption = "Each dot represents a gRNA spacer sequence"
  )+
  scale_x_log10()















