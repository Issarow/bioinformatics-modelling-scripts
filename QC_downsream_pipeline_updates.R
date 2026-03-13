##=======================
## Universal Pipeline (DIA-NN, Spectronaut, and MaxQuant)
## Normalizes using loess and median
## Protein-level quantification and analysis
## Enhanced with QC flagging and recommendations
##=======================
suppressPackageStartupMessages({
  library(protti)
  library(tidyverse)
  library(pheatmap)
  library(limma)
  library(clusterProfiler)
  library(org.Hs.eg.db) 
  library(enrichplot)
  library(DOSE)
  library(pathview)
  library(gridExtra)
  library(grid)
  library(ReactomePA)
})

### ===============================
### Directories
### ===============================
input_dir <- "D:/2099mass"  
output_dir <- file.path(input_dir, "outputs")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

### ===============================
### QC Thresholds (Customize as needed)
### ===============================
QC_THRESHOLDS <- list(
  min_proteins = 1000,
  max_cv = 30,
  min_completeness = 50,
  max_rle_iqr = 0.5, #0.5
  min_correlation = 0.85, 
  max_intensity_shift = 1.5 
)

### ===============================
### Load Annotation
### ===============================
annotation <- read_csv(file.path(input_dir, "annotation.csv"), show_col_types = FALSE)
annotation <- annotation %>% filter(!is.na(Sample_Group))
message("Loaded ", nrow(annotation), " samples from annotation file")

### ===============================
### Detect Proteomics Input File
### ===============================
data_file <- list.files(input_dir,
                        pattern = "(?i)report\\.tsv$|report\\.pg_matrix\\.tsv$|proteinGroups\\.txt$|evidence\\.txt$|PGReport",
                        full.names = TRUE)[1]

if (is.na(data_file) || !file.exists(data_file)) {
  stop("No data file found in: ", input_dir)}
message("Loading file: ", basename(data_file))
file_name <- basename(data_file)

### ===============================
### Load Data and Standardize Columns
### ===============================

if (str_detect(file_name, "report\\.pg_matrix")) {
  # DIA-NN pg_matrix
  raw <- read_delim(data_file, show_col_types = FALSE)
  protein_col <- names(raw)[1]
  sample_cols <- names(raw)[str_detect(names(raw), "^[0-9]+")]
  data <- raw %>% rename(Protein.Group = all_of(protein_col)) %>% 
    pivot_longer(cols = all_of(sample_cols), names_to = "sample", values_to = "intensity")
  
} else if (str_detect(file_name, "report\\.tsv")) {
  # DIA-NN report.tsv
  raw <- read_delim(data_file, show_col_types = FALSE) %>%
    filter(Q.Value <= 0.01, PG.Q.Value <= 0.01, Global.Q.Value <= 0.01) %>%
    filter(!grepl("DECOY", Protein.Group, ignore.case = TRUE)) %>%
    filter(!grepl("CON__", Protein.Group, ignore.case = TRUE))
  
  if ("PG.MaxLFQ" %in% colnames(raw)) {
    data <- raw %>% filter(!is.na(PG.MaxLFQ), PG.MaxLFQ > 0) %>%
      dplyr::select(Protein.Group, sample = Run, intensity = PG.MaxLFQ) %>%
      distinct(Protein.Group, sample, .keep_all = TRUE)
  } else {data <- raw %>% 
    filter(!is.na(Precursor.Quantity), Precursor.Quantity > 0) %>% 
    group_by(Protein.Group, Run) %>% 
    summarise(intensity = sum(Precursor.Quantity), .groups = "drop") %>% 
    rename(sample = Run)}
  
} else if (str_detect(file_name, "proteinGroups")) {
  # MaxQuant proteinGroups
  raw <- read_delim(data_file, show_col_types = FALSE)
  intensity_cols <- names(raw)[str_detect(names(raw), "^LFQ")]
  data <- raw %>%
    dplyr::select(Protein.Group = `Protein IDs`, all_of(intensity_cols)) %>%
    pivot_longer(cols = -Protein.Group, names_to = "sample", values_to = "intensity") %>%
    mutate(sample = str_remove(sample, "LFQ intensity "))
  
} else if (str_detect(file_name, "evidence")) {
  # MaxQuant evidence
  raw <- read_delim(data_file, show_col_types = FALSE)
  required_cols <- c("Raw file", "Sequence", "Intensity")
  
  if (!all(required_cols %in% names(raw))) {
    stop("evidence.txt missing required columns: ", paste(required_cols, collapse = ", "))
  }
  
  data <- raw %>% 
    select(Protein.Group = Sequence, sample = `Raw file`, intensity = Intensity)
  # Spectronaut
} else if (str_detect(file_name, "PGReport")) {
  raw <- read_delim(data_file, show_col_types = FALSE)
  annotation_cols <- c("PG.ProteinGroups", "PG.ProteinDescriptions", 
                       "PG.UniProtIds", "PG.NrOfStrippedSequencesIdentified (Experiment-wide)")
  intensity_cols <- setdiff(names(raw), annotation_cols)
  data <- raw %>%
    rename_with(~ "Protein.Group", .cols = "PG.ProteinGroups") %>%  
    select(Protein.Group, all_of(intensity_cols)) %>%
    pivot_longer(cols = -Protein.Group, names_to = "sample", values_to = "intensity")
  
} else {stop("Unrecognized input format: ", data_file)}

message("Loaded ", n_distinct(data$Protein.Group), " proteins across ", 
        n_distinct(data$sample), " samples")

### ===============================
### Exclude unwanted samples (Comment this line if no samples to exclude)
### ===============================
exclude_samples <- c("8325_250905_2099MASS_AM6_S3-B12", "8330_250905_2099MASS_CF1_S3-A1")
data <- data %>% filter(!sample %in% exclude_samples)
message("Excluded ", length(exclude_samples), " pre-defined samples")

### Merge with annotation
data_merged <- left_join(data, annotation, by = "sample") %>%
  mutate(intensity_log2 = log2(intensity)) %>%
  filter(!is.na(intensity_log2), is.finite(intensity_log2))

### Remove unwanted groups (comment this line if no group to exclude)
data_merged <- data_merged %>% 
  filter(!Sample_Group %in% c("Pool")) %>% 
  filter(!is.na(Sample_Group))

message("Final dataset: ", n_distinct(data_merged$sample), " samples, ", 
        n_distinct(data_merged$Protein.Group), " proteins")

### ===============================
### Normalization Function
### ===============================
normalise_flex <- function(data_merged, sample, intensity, method = c("median", "loess")) {
  method <- match.arg(method)
  
  if (method == "median") {
    data_merged %>% 
      group_by({{sample}}) %>% 
      mutate(normalised_intensity_log2 = {{intensity}} - median({{intensity}}, na.rm = TRUE)) %>% 
      ungroup()
    
  } else if (method == "loess") {
    mat <- data_merged %>% 
      group_by(Protein.Group, {{sample}}) %>% 
      summarise(val = mean({{intensity}}, na.rm = TRUE), .groups = "drop") %>%
      pivot_wider(names_from = {{sample}}, values_from = val) %>%
      column_to_rownames("Protein.Group") %>% 
      as.matrix()
    
    loess_mat <- limma::normalizeCyclicLoess(mat)
    
    norm_long <- as.data.frame(loess_mat) %>%
      rownames_to_column("Protein.Group") %>%
      pivot_longer(-Protein.Group,
                   names_to = rlang::as_name(rlang::ensym(sample)),
                   values_to = "normalised_intensity_log2")
    
    data_merged %>% 
      left_join(norm_long, by = c("Protein.Group", rlang::as_name(rlang::ensym(sample))))
  }
}

norm_method <- "median"
norm_data <- normalise_flex(data_merged, sample, intensity_log2, method = norm_method)
message("Applied ", norm_method, " normalization")
#names(norm_data)

### ===============================
### QC Metric Calculations
### ===============================
## Protein IDs per sample
protein_ids <- data_merged %>%
  group_by(sample, Sample_Group) %>%
  summarise(n_proteins = n_distinct(Protein.Group), .groups = "drop")

## CV per group
cv_stats <- data_merged %>%
  group_by(Protein.Group, Sample_Group) %>%
  summarise(
    mean_int = mean(intensity_log2, na.rm = TRUE),
    sd_int = sd(intensity_log2, na.rm = TRUE),
    .groups = "drop") %>%
  mutate(cv = (sd_int / mean_int) * 100) %>%
  group_by(Sample_Group) %>%
  summarise(median_cv = median(cv, na.rm = TRUE), .groups = "drop")

## Data completeness per sample
completeness <- data_merged %>%
  group_by(sample, Sample_Group) %>%
  summarise(n_detected = n(), 
            n_possible = n_distinct(data_merged$Protein.Group), 
            completeness = (n_detected / n_possible) * 100, 
            .groups = "drop")

## RLE statistics
rle_matrix <- data_merged %>%
  group_by(Protein.Group, sample) %>%
  summarise(intensity_log2 = median(intensity_log2, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = sample, values_from = intensity_log2) %>%
  column_to_rownames("Protein.Group") %>%
  as.matrix() %>% sweep(1, apply(., 1, median, na.rm = TRUE))

rle_long <- as.data.frame(rle_matrix) %>% 
  rownames_to_column("Protein.Group") %>%
  pivot_longer(-Protein.Group, names_to = "sample", values_to = "RLE") %>%
  left_join(annotation, by = "sample")

rle_stats <- rle_long %>% group_by(sample, Sample_Group) %>% 
  summarise(rle_iqr = IQR(RLE, na.rm = TRUE), 
            rle_median = median(RLE, na.rm = TRUE), 
            .groups = "drop")

## Sample correlation with group median
cor_data <- data_merged %>% group_by(Protein.Group, sample) %>% 
  summarise(intensity_log2 = mean(intensity_log2, na.rm = TRUE), .groups = "drop") %>% 
  pivot_wider(names_from = sample, values_from = intensity_log2)

cor_matrix <- cor(cor_data[, -1], use = "pairwise.complete.obs", method = "pearson")

sample_cor <- data_merged %>% 
  left_join(
    data_merged %>% group_by(Protein.Group, Sample_Group) %>% 
      summarise(group_median = median(intensity_log2, na.rm = TRUE), .groups = "drop"), 
    by = c("Protein.Group", "Sample_Group")) %>% 
  group_by(sample, Sample_Group) %>% summarise(
    cor_with_group = cor(intensity_log2, group_median, use = "complete.obs"), 
    .groups = "drop")

## Intensity distribution shift
intensity_stats <- data_merged %>%
  group_by(sample, Sample_Group) %>%
  summarise(median_intensity = median(intensity_log2, na.rm = TRUE), .groups = "drop") %>%
  group_by(Sample_Group) %>%
  mutate(
    group_median = median(median_intensity),
    intensity_shift = abs(median_intensity - group_median)
  ) %>% ungroup()

### ===============================
### Compile QC Summary
### ===============================
qc_summary <- protein_ids %>%
  left_join(completeness, by = c("sample", "Sample_Group")) %>%
  left_join(rle_stats, by = c("sample", "Sample_Group")) %>%
  left_join(sample_cor, by = c("sample", "Sample_Group")) %>%
  left_join(intensity_stats, by = c("sample", "Sample_Group")) %>%
  dplyr::select(sample, Sample_Group, n_proteins, completeness, rle_iqr, 
                cor_with_group, intensity_shift)

### ===============================
### Flag Samples Based on QC Thresholds
### ===============================
qc_flags <- qc_summary %>%
  mutate(
    flag_low_proteins = n_proteins < QC_THRESHOLDS$min_proteins,
    flag_low_completeness = completeness < QC_THRESHOLDS$min_completeness,
    flag_high_rle = rle_iqr > QC_THRESHOLDS$max_rle_iqr,
    flag_low_correlation = cor_with_group < QC_THRESHOLDS$min_correlation,
    flag_intensity_shift = intensity_shift > QC_THRESHOLDS$max_intensity_shift,
    n_flags = flag_low_proteins + flag_low_completeness + flag_high_rle + 
      flag_low_correlation + flag_intensity_shift,
    qc_status = case_when(n_flags == 0 ~ "PASS", 
                          n_flags <= 2 ~ "WARNING",TRUE ~ "FAIL"
                          )) %>% arrange(desc(n_flags), sample)

qc_flags <- qc_flags %>%
  mutate(issues = case_when(
    n_flags == 0 ~ "None", TRUE ~ paste(
      c(if_else(flag_low_proteins, "Low protein count", NA_character_), 
        if_else(flag_low_completeness, "Low completeness", NA_character_), 
        if_else(flag_high_rle, "High RLE variation", NA_character_), 
        if_else(flag_low_correlation, "Low correlation", NA_character_), 
        if_else(flag_intensity_shift, "Intensity shift", NA_character_)
        )[!is.na(c(
          if_else(flag_low_proteins, "Low protein count", NA_character_), 
          if_else(flag_low_completeness, "Low completeness", NA_character_),
          if_else(flag_high_rle, "High RLE variation", NA_character_),
          if_else(flag_low_correlation, "Low correlation", NA_character_),
          if_else(flag_intensity_shift, "Intensity shift", NA_character_)
        ))], collapse = "; ")))

### ===============================
### Generate Improvement Recommendations
### ===============================
generate_recommendations <- function(flags_df) {
  recommendations <- character(nrow(flags_df))
  for (i in 1:nrow(flags_df)) {
    row <- flags_df[i, ]
    recs <- c()
    if (row$flag_low_proteins) {
      recs <- c(recs, "• Increase MS acquisition time or optimize gradient")}
    if (row$flag_low_completeness) {
      recs <- c(recs, "• Check for sample degradation or preparation issues")}
    if (row$flag_high_rle) {
      recs <- c(recs, "• Review normalization strategy; possible batch effect")}
    if (row$flag_low_correlation) {
      recs <- c(recs, "• Verify biological replicate or check for sample mix-up")}
    if (row$flag_intensity_shift) {
      recs <- c(recs, "• Check for injection volume or ionization efficiency issues")}
    
    recommendations[i] <- if (length(recs) == 0) {
      "No action needed"
    } else {paste(recs, collapse = "\n")}}
  
  flags_df$recommendations <- recommendations
  return(flags_df)}

qc_flags <- generate_recommendations(qc_flags)

message("QC analysis complete: ", 
        sum(qc_flags$qc_status == "PASS"), " PASS, ",
        sum(qc_flags$qc_status == "WARNING"), " WARNING, ",
        sum(qc_flags$qc_status == "FAIL"), " FAIL")

### ===============================
### Improved helper function for text tables with proper spacing
### ===============================
create_text_table <- function(df, title, max_rows = 30) {
  # Create title with proper top margin
  title_grob <- textGrob(
    title, gp = gpar(fontsize = 14, fontface = "bold"),
    x = 0.5, y = 0.9, just = "top")
  
  # Create table with improved theme
  table_grob <- tableGrob(
    df[1:min(nrow(df), max_rows), ], rows = NULL,
    theme = ttheme_minimal(core = list(
      fg_params = list(cex = 0.7), 
      padding = unit(c(4, 4), "mm")), colhead = list(
        fg_params = list(cex = 0.8, fontface = "bold"), 
        padding = unit(c(4, 4), "mm"))))
  
  # Arrange with proper spacing
  grid.arrange(title_grob, table_grob, ncol = 1, 
               heights = unit(c(1, 1), c("inches", "null")), 
               vp = viewport(width = 0.95, height = 0.95))}

### ===============================
### Improved plot creation function with title spacing
### ===============================
create_plot_with_title <- function(plot_obj, title_text) {
  title_grob <- textGrob(
    title_text, gp = gpar(fontsize = 14, fontface = "bold"), 
    x = 0.5, y = 0.95, just = "top")
  
  grid.arrange(title_grob, plot_obj, ncol = 1,
    heights = unit(c(1, 1), c("inches", "null")),
    vp = viewport(width = 0.95, height = 0.95))}

### =============================== QC PDF
### Generate QC Report PDF with improved spacing
### ===============================
pdf(file.path(output_dir, "QC_Report_with_Flags.pdf"), width = 16, height = 10)

##################
### Title Page
grid.newpage()
grid.text("Sample Quality Control Report", 
          y = 0.85, gp = gpar(fontsize = 28, fontface = "bold"))
grid.text(sprintf("Project: %s", basename(input_dir)), 
          y = 0.75, gp = gpar(fontsize = 18))
grid.text(sprintf("Date: %s", Sys.Date()), 
          y = 0.70, gp = gpar(fontsize = 16))
grid.text(sprintf("Total Samples: %d", nrow(qc_summary)), 
          y = 0.60, gp = gpar(fontsize = 14))
grid.text(sprintf("Total Groups: %d", length(unique(qc_summary$Sample_Group))), 
          y = 0.55, gp = gpar(fontsize = 14))
grid.text(sprintf("QC Status: %d PASS | %d WARNING | %d FAIL",
                  sum(qc_flags$qc_status == "PASS"),
                  sum(qc_flags$qc_status == "WARNING"),
                  sum(qc_flags$qc_status == "FAIL")), 
          y = 0.45, gp = gpar(fontsize = 16, fontface = "bold"))

#grid.text(sprintf("Total proteins: ", n_distinct(data$Protein.Group), " across ", 
#        n_distinct(data$sample), " samples"), 
#y = 0.35, gp = gpar(fontsize = 16))


grid.text("Samples classified as PASS are suitable for full downstream analysis.
WARNING samples may proceed with caution.
FAIL samples should be reviewed before inclusion to ensure analytical integrity.", 
          gp = gpar(fontsize = 16),#, fontface = "bold"),
          y = 0.30)
###################

### QC Summary Statistics
#grid.newpage()
summary_table <- qc_flags %>%
  dplyr::select(Sample = sample, Group = Sample_Group, Status = qc_status, 
                Proteins = n_proteins, `Complete%` = completeness, 
                RLE_IQR = rle_iqr, Correlation = cor_with_group) %>%
  mutate(across(where(is.numeric), ~ round(., 2)))

create_text_table(summary_table,"QC Summary: Sample Quality Metrics")

### Flagged Samples Report
grid.newpage()
flagged_samples <- qc_flags %>% filter(qc_status != "PASS") %>% 
  dplyr::select(Sample = sample, Group = Sample_Group, Status = qc_status, 
                Flags = n_flags, Issues = issues)

if (nrow(flagged_samples) > 0) {
  create_text_table(
    flagged_samples,
    paste0("Flagged Samples Report (", nrow(flagged_samples), 
           " samples require attention)")
  )
} else {
  # grid.newpage()
  grid.text(
    "✓ All samples passed QC checks", 
    gp = gpar(fontsize = 16, col = "darkgreen", fontface = "bold"),
    vp = viewport(width = 0.95, height = 0.95))
}

### Improvement Recommendations
grid.newpage()
rec_table <- qc_flags %>% filter(qc_status != "PASS") %>% 
  dplyr::select(Sample = sample, Status = qc_status, 
                Recommendations = recommendations) %>% 
  mutate(Recommendations = str_wrap(Recommendations, width = 60))

if (nrow(rec_table) > 0) {create_text_table(
  rec_table, "Improvement Recommendations for Flagged Samples")
} else {
  #grid.newpage()
  grid.text(
    "No recommendations needed - all samples passed QC", 
    gp = gpar(fontsize = 16, col = "darkgreen", fontface = "bold"),
    vp = viewport(width = 0.95, height = 0.95))
}

### QC Thresholds Used
#grid.newpage()
threshold_df <- data.frame(
  Metric = c("Minimum Proteins", "Maximum CV%", "Minimum Completeness%", 
             "Maximum RLE IQR", "Minimum Correlation", "Maximum Intensity Shift"),
  Threshold = c(QC_THRESHOLDS$min_proteins, QC_THRESHOLDS$max_cv, 
                QC_THRESHOLDS$min_completeness, QC_THRESHOLDS$max_rle_iqr,
                QC_THRESHOLDS$min_correlation, QC_THRESHOLDS$max_intensity_shift))

create_text_table(threshold_df, "QC Thresholds Applied in Sample QC Analysis")

### Log2 Intensities
#grid.newpage()
p1 <- ggplot(data_merged, aes(x = sample, y = intensity_log2, fill = Sample_Group)) +
  geom_boxplot() + theme_minimal() + 
  labs(y = "Log2 Intensity", x = "Sample", 
       title = "Log2 Intensity Distribution per Sample",
       subtitle = "Good QC: Similar median intensities and narrow IQRs across samples indicate stable MS performance.
Bad QC: Large shifts or wide distributions suggest injection, ionization, or instrument instability.
Action: Verify injection volume, spray stability, and instrument sensitivity.") + 
  theme(
    text = element_text(size = 14), 
    axis.text.x = element_text(angle = 80, hjust = 1, size = 12),
    plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"), 
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 14))

###  RLE
#grid.newpage()
p2 <- ggplot(rle_long, aes(x = sample, y = RLE, fill = Sample_Group)) +
  geom_boxplot() + 
  geom_hline(yintercept = 0, linetype = "dashed", color = "red", linewidth = 1.2) +
  theme_minimal() + 
  labs(y = "RLE", x = "Sample", title = "Relative Log Expression (RLE)", 
       subtitle = "Good QC: Distributions centered around zero with small IQR indicate effective normalization.
Bad QC: Systematic shifts or wide IQRs (> threshold) indicate batch effects or normalization failure.
Action: Review normalization strategy and check for batch-specific artefacts") +
  theme(
    text = element_text(size = 14),
    axis.text.x = element_text(angle = 80, hjust = 1, size = 12),
    plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 14))

### CV
#grid.newpage()
p3 <- qc_cvs(
  data = data_merged, 
  grouping = Protein.Group, 
  condition = Sample_Group,
  intensity = intensity, 
  plot = TRUE, 
  plot_style = "violin"
) + 
  labs(title = "Coefficient of Variation (CV)", 
       subtitle = "Good QC: Low CV values indicate reproducible protein quantification across replicates.
Bad QC: Elevated CV suggests technical variability or inconsistent sample preparation.
Action: Inspect sample preparation steps and MS acquisition consistency.") +
  theme(
    text = element_text(size = 14),
    plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"), 
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 14))

### Protein IDs
#grid.newpage()
p4 <- ggplot(protein_ids, aes(x = sample, y = n_proteins, fill = Sample_Group)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = QC_THRESHOLDS$min_proteins, 
             linetype = "dashed", color = "red", linewidth = 1.2) +
  theme_minimal() + labs(y = "Number of Proteins",x = "Sample",
                         title = "Protein Identification Counts",
                         subtitle = paste(
                           "Good QC: Samples exceed the minimum threshold (", QC_THRESHOLDS$min_proteins, ") with comparable depth.
Bad QC: Low protein counts indicate under-sampling or acquisition issues.
Action: Increase acquisition time, optimize gradient, or inspect raw data quality.")) +
  theme(text = element_text(size = 14), 
        axis.text.x = element_text(angle = 80, hjust = 1, size = 12), 
        plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"), 
        plot.title = element_text(face = "bold", size = 14), 
        plot.subtitle = element_text(size = 14))


###Data Completeness
#grid.newpage()
p5 <- ggplot(completeness, aes(x = sample, y = completeness, fill = Sample_Group)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = QC_THRESHOLDS$min_completeness, 
             linetype = "dashed", color = "red", linewidth = 1.2) +
  theme_minimal() + labs(y = "Completeness (%)", x = "Sample", 
                         title = "Data Completeness", 
                         subtitle = paste("Good QC: High completeness (>", QC_THRESHOLDS$min_completeness,"%) indicates consistent protein detection across samples.
Poor QC: Low completeness reflects missing values due to detection or alignment issues.
Action: Review identification thresholds and LC–MS stability")) +
  theme(text = element_text(size = 14), 
        axis.text.x = element_text(angle = 80, hjust = 1, size = 12), 
        plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"),
        plot.title = element_text(face = "bold", size = 14), 
        plot.subtitle = element_text(size = 14))


##PCA Scree
#grid.newpage()
p6 <- qc_pca(data = data_merged, sample = sample, 
             grouping = Protein.Group, 
             intensity = intensity_log2, 
             condition = Sample_Group, 
             plot_style = "scree") + 
  labs(title = "PCA Scree Plot", subtitle = "Good QC: First principal components explain the majority of variance.
Bad QC: Flat scree profile indicates noise-dominated data.
Action: Review preprocessing, filtering, and normalization steps") + 
  theme(text = element_text(size = 14), 
        plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"), 
        plot.title = element_text(face = "bold", size = 14), 
        plot.subtitle = element_text(size = 14))

### PCA Clustering
#grid.newpage()
pc <- qc_pca(data = data_merged, sample = sample, grouping = Protein.Group, 
             intensity = intensity_log2, condition = Sample_Group, 
             components = c("PC1", "PC2"), plot_style = "pca")

pc_with_qc <- pc$data %>%
  left_join(qc_flags %>% dplyr::select(sample, qc_status), by = "sample")

p7 <- ggplot(pc_with_qc, aes(x = PC1, y = PC2, color = Sample_Group, shape = qc_status)) +
  geom_point(size = 4) + #scale_color_manual(
  #values = c("PASS" = "darkgreen", "WARNING" = "orange", "FAIL" = "red")) + 
  theme_bw() + 
  labs(color = "Sample Group", shape = "QC Status", 
       title = "PCA Sample Clustering (colored by Sample Group)", 
       subtitle = "Good QC: Replicates cluster tightly and conditions separate logically.
Bad QC: Outliers or mixed clusters indicate technical artefacts or sample mix-up.
Action: Verify sample annotation and investigate flagged samples.") + 
  theme(text = element_text(size = 14), 
        plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"),
        plot.title = element_text(face = "bold", size = 14), 
        plot.subtitle = element_text(size = 14)) 

### Correlation Heatmap
#grid.newpage()
corr_percent <- round(cor_matrix, 2) #cor_matrix * 100, 0
corr_labels <- matrix(
  paste0(corr_percent, ""), #%
  nrow = nrow(corr_percent), 
  ncol = ncol(corr_percent)
)
rownames(corr_labels) <- rownames(corr_percent)
colnames(corr_labels) <- colnames(corr_percent)

row_annotation <- qc_flags %>% dplyr::select(sample, qc_status) %>% 
  column_to_rownames("sample")

annotation_colors <- list(
  qc_status = c("PASS" = "darkgreen", "WARNING" = "orange", "FAIL" = "red")
)

pheatmap_obj <- pheatmap(
  cor_matrix, cluster_rows = FALSE, cluster_cols = FALSE, 
  color = colorRampPalette(c("blue", "white", "red"))(100), 
  display_numbers = corr_labels, number_color = "black", 
  fontsize_number = 8, fontsize_col = 10, fontsize_row = 10,
  annotation_col = row_annotation,
  annotation_colors = annotation_colors, silent = TRUE, 
  main = paste0(
    "Figure 8: Sample Correlation Heatmap
Good QC: High inter-sample correlations (> ",
    round(QC_THRESHOLDS$min_correlation, 2),
    ") indicate reproducible measurements.
Poor QC: Low correlations indicate technical or biological inconsistency.
Action: Inspect flagged samples and confirm experimental design."
  ))
corr2_grob <- pheatmap_obj$gtable

print(p1)
print(p2)
print(p3)
print(p4)
print(p5)
print(p6)
print(p7)
grid.newpage()
grid::grid.draw(corr2_grob)
dev.off()



### =============================== Downstream analysis
### Heatmap of top variable proteins
### ===============================
cor_data <- norm_data %>% # Used norm_data and normalised_intensity_log2 if you want normalized heatmap.
  group_by(Protein.Group, sample) %>%   ###i.e. normalised_intensity_log2 = mean(normalised_intensity_log2
  summarise(intensity_log2 = mean(intensity_log2, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = sample, values_from = intensity_log2)

heatmap_data <- cor_data %>% 
  column_to_rownames("Protein.Group") %>% as.matrix()
heatmap_data <- heatmap_data[names(sort(apply(heatmap_data, 1, var), decreasing = TRUE)), ]
#heatmap_data <- heatmap_data[names(sort(apply(heatmap_data, 1, var), decreasing = TRUE)[0:100]), ] #use this if you want top 100 or 50 varible proteins
sample_annot <- annotation %>% column_to_rownames("sample")
pheatmap(heatmap_data, annotation_col = sample_annot, scale = "row", 
         show_rownames = FALSE, show_colnames = FALSE,
         filename = file.path(output_dir, "heatmap.pdf"), width = 8, height = 6)

### ===============================
### Differential Expression using Limma (with normalized data)
### ===============================
design <- model.matrix(~ 0 + Sample_Group, data = annotation)
colnames(design) <- levels(factor(annotation$Sample_Group))
rownames(design) <- annotation$sample

# Use normalized data for differential expression
expr_mat <- norm_data %>% group_by(Protein.Group, sample) %>% 
  summarise(normalised_intensity_log2 = mean(normalised_intensity_log2), .groups = "drop") %>%
  pivot_wider(names_from = sample, values_from = normalised_intensity_log2) %>%
  column_to_rownames("Protein.Group") %>% as.matrix()

common_samples <- intersect(colnames(expr_mat), rownames(design))
expr_mat <- expr_mat[, common_samples]
design <- design[common_samples, ]

fit <- lmFit(expr_mat, design)
contrast <- makeContrasts(Treatment_vs_Control = Treatment - Control, levels = design)
fit2 <- contrasts.fit(fit, contrast) %>% eBayes()
result <- topTable(fit2, coef = "Treatment_vs_Control", number = Inf, adjust = "BH") %>% 
  rownames_to_column("Protein.Group")

### ===============================
### Volcano Plot
### ===============================
result$Diff_expression <- "Not significant"
result$Diff_expression[result$logFC > 1 & result$P.Value < 0.05] <- "Up regulated"
result$Diff_expression[result$logFC < -1 & result$P.Value < 0.05] <- "Down regulated"

mycolors <- c("grey", "red", "blue")
names(mycolors) <- c("Not significant", "Up regulated", "Down regulated")

# Save results
write_csv(result, file.path(output_dir, "Treatment_vs_Control_results.csv"))

ggplot(result, aes(x = logFC, y = -log10(P.Value), color = Diff_expression)) +
  geom_point(size = 3) + 
  scale_colour_manual(values = mycolors) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, alpha = 0.5, color = "red") + 
  geom_vline(xintercept = c(-1, 1), linetype = 2, alpha = 0.5) +
  theme_bw() + 
  theme(text = element_text(size = 16)) + 
  labs(title = "Treatment_vs_Control", y = "-log10(p-value)") + 
  xlim(-8, 8)
ggsave(file.path(output_dir, "Treatment_vs_Control.pdf"), width = 8, height = 6, dpi = 300)

### ===============================
### Enrichment Analysis: ORA (GO & KEGG)
### ===============================
gene_df <- bitr(result$Protein.Group, fromType = "UNIPROT", 
                toType = "ENTREZID", OrgDb = org.Hs.eg.db)
gene_ids <- gene_df$ENTREZID  

# GO enrichment
ego <- enrichGO(gene = gene_ids, OrgDb = org.Hs.eg.db, ont = "CC", 
                pvalueCutoff = 0.05, qvalueCutoff = 0.2)

pdf(file.path(output_dir, "CC_GO_enrichment.pdf"), width = 8, height = 6)
barplot(ego, showCategory = 10)
dotplot(ego, showCategory = 10)
cnetplot(ego, circular = TRUE)
dev.off()

write_csv(as.data.frame(ego), file.path(output_dir, "CC_GO_enrichment.csv"))

# KEGG enrichment
ekegg <- enrichKEGG(gene = gene_ids, organism = 'hsa', pvalueCutoff = 0.05) %>%
  setReadable(OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

dotplot(ekegg, showCategory = 10) 
ggsave(file.path(output_dir, "KEGG_dotplot.pdf"), width = 8, height = 6, dpi = 300)
write_csv(as.data.frame(ekegg), file.path(output_dir, "KEGG_enrichment.csv"))

### ===============================
### Gene Set Enrichment Analysis (GSEA)
### ===============================
gene_list <- sort(setNames(result$logFC, result$Protein.Group), decreasing = TRUE)
gene_list <- na.omit(gene_list)

# GSEA-GO
gse <- gseGO(geneList = gene_list, ont = "MF", keyType = "UNIPROT", OrgDb = org.Hs.eg.db,
             minGSSize = 10, maxGSSize = 500, pvalueCutoff = 0.05, verbose = TRUE, 
             pAdjustMethod = "none")
dotplot(gse, showCategory = 10, split = ".sign") + facet_grid(. ~ .sign)
ggsave(file.path(output_dir, "MF_enriched_facet.pdf"), width = 8, height = 6, dpi = 300)

# GSEA-KEGG
ids <- bitr(names(gene_list), fromType = "UNIPROT", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
ids <- ids[!duplicated(ids$UNIPROT), ]
df2 <- result[result$Protein.Group %in% ids$UNIPROT, ]
df2$ENTREZ_ID <- ids$ENTREZID[match(df2$Protein.Group, ids$UNIPROT)]
kegg_gene_list <- setNames(df2$logFC, df2$ENTREZ_ID)
kegg_gene_list <- sort(na.omit(kegg_gene_list), decreasing = TRUE)
kegg_gene_list <- kegg_gene_list[!duplicated(names(kegg_gene_list))]

keg <- gseKEGG(geneList = kegg_gene_list, organism = "hsa", minGSSize = 10, maxGSSize = 500,
               pvalueCutoff = 0.05, pAdjustMethod = "none", keyType = "kegg")
dotplot(keg, showCategory = 10, split = ".sign") + facet_grid(. ~ .sign)
ggsave(file.path(output_dir, "KEGG_Enriched_facet.pdf"), width = 8, height = 6, dpi = 300)


### ===============================
### Reactome Enrichment: ORA (Over-Representation Analysis)
### ===============================
ereact <- enrichPathway(gene = gene_ids, organism = "human", 
                        pvalueCutoff = 0.05, 
                        qvalueCutoff  = 0.2, 
                        readable = TRUE)

# Save plots
pdf(file.path(output_dir, "Reactome_ORA_enrichment.pdf"), width = 8, height = 6)
barplot(ereact, showCategory = 10)
dotplot(ereact, showCategory = 10)
cnetplot(ereact, circular = TRUE)
dev.off()

# Save table
write_csv(as.data.frame(ereact),
          file.path(output_dir, "Reactome_ORA_enrichment.csv"))

### ===============================
### Reactome GSEA
### ===============================
# Map UNIPROT → ENTREZ for gene list
react_ids <- bitr(names(gene_list), fromType = "UNIPROT", 
                  toType = "ENTREZID", OrgDb = org.Hs.eg.db)

react_ids <- react_ids[!duplicated(react_ids$UNIPROT), ]

react_df <- result[result$Protein.Group %in% react_ids$UNIPROT, ]
react_df$ENTREZID <- react_ids$ENTREZID[
  match(react_df$Protein.Group, react_ids$UNIPROT)
]

react_gene_list <- setNames(react_df$logFC, react_df$ENTREZID)
react_gene_list <- sort(na.omit(react_gene_list), decreasing = TRUE)
react_gene_list <- react_gene_list[!duplicated(names(react_gene_list))]

# Run Reactome GSEA
gse_react <- gsePathway(
  geneList      = react_gene_list,
  organism      = "human",
  minGSSize     = 10,
  maxGSSize     = 500,
  pvalueCutoff  = 0.05,
  pAdjustMethod = "none",
  verbose       = TRUE
)

# Plot
dotplot(gse_react, showCategory = 10, split = ".sign") +
  facet_grid(. ~ .sign)

ggsave(file.path(output_dir, "Reactome_GSEA_facet.pdf"), 
       width = 8, height = 6, dpi = 300)

# Save table
write_csv(as.data.frame(gse_react),
          file.path(output_dir, "Reactome_GSEA_enrichment.csv"))

