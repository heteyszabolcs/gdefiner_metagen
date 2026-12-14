# Load required libraries ----
library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(ALDEx2)
library(ComplexHeatmap)
library(viridis)
library(circlize)
library(purrr)
library(tibble)
library(ggVennDiagram)
library(ComplexUpset)

# Set results folder ----
result_folder <- "../results/aldex2/"
dir.create(result_folder, showWarnings = FALSE, recursive = TRUE)

# Load data ----
metaphlan <- fread(
  "../data/METAPHLAN_SPECIES_OUTPUT-w_clinical_compl_w_nor.tsv"
)
metaphlan <- metaphlan %>% filter(!timepoint == "bewkur3extra") %>%
  mutate(sex = case_when(sex == "F" ~ "Women", .default = "Men"))

feca_t <- fread("../data/feca_patients_w_t2.tsv")
feca_t <- feca_t %>% 
  mutate(sex = case_when(sex == "F" ~ "Women", .default = "Men"))
feca <- fread("../data/feca_annotations.tsv")
feca <- feca %>% filter(!timepoint == "bewkur3extra")
feca <- feca %>% 
  mutate(sex = case_when(sex == "F" ~ "Women", .default = "Men"))

# percentages
top10_species <- metaphlan %>%
  group_by(species) %>%
  summarise(
    total_abundance = sum(relative_abundance, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  mutate(
    percentage = (total_abundance / sum(total_abundance)) * 100
  ) %>%
  arrange(desc(percentage)) %>%
  slice(1:10)
top10_species

t2s = feca_t %>% filter(timepoint == "T2") %>% pull("TubeID")
top10_t2_species <- metaphlan %>%
  filter(sample %in% t2s) %>% # keep T2 samples
  group_by(species) %>%
  summarise(
    total_abundance = sum(relative_abundance, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  mutate(
    percentage = (total_abundance / sum(total_abundance)) * 100
  ) %>%
  arrange(desc(percentage)) %>%
  slice(1:10)
top10_t2_species


# View results
top10_species


# Prepare abundance matrix function ----
prepare_abundance_matrix <- function(metaphlan_data, samples) {
  # Filter for selected samples
  data_filtered <- metaphlan_data %>%
    filter(sample %in% samples)
  
  # Ensure relative_abundance is numeric
  data_filtered <- data_filtered %>%
    mutate(relative_abundance = as.numeric(relative_abundance))
  
  # Create abundance matrix (species x samples)
  abundance_matrix <- data_filtered %>%
    dplyr::select(species, sample, relative_abundance) %>%
    pivot_wider(names_from = sample, values_from = relative_abundance, values_fn = mean) %>%
    as.data.frame()
  
  rownames(abundance_matrix) <- abundance_matrix$species
  abundance_matrix <- abundance_matrix %>% dplyr::select(-species)
  
  # Replace NA with 0
  abundance_matrix[is.na(abundance_matrix)] <- 0
  
  # Convert to numeric matrix
  abundance_matrix <- as.matrix(abundance_matrix)
  mode(abundance_matrix) <- "numeric"
  
  # Convert to counts (ALDEx2 works with counts, multiply by a constant and round)
  # Using 10000 as scaling factor
  abundance_matrix <- round(abundance_matrix * 10000)
  
  return(abundance_matrix)
}

# Run ALDEx2 with covariates ----
run_aldex2_with_covariates <- function(abundance_matrix, metadata, comparison_var, 
                                       covariates = NULL) {
  # Ensure sample order matches between abundance matrix and metadata
  # Keep only samples present in both
  common_samples <- intersect(colnames(abundance_matrix), metadata$TubeID)
  
  if (length(common_samples) == 0) {
    stop("No common samples between abundance matrix and metadata")
  }
  
  # Filter and order both
  abundance_matrix <- abundance_matrix[, common_samples, drop = FALSE]
  metadata <- metadata[match(common_samples, metadata$TubeID), ]
  
  # Remove rows with NA in key variables
  if (!is.null(covariates)) {
    formula_vars <- c(comparison_var, covariates)
  } else {
    formula_vars <- comparison_var
  }
  
  # Keep only variables that exist in metadata
  formula_vars <- formula_vars[formula_vars %in% colnames(metadata)]
  
  # Remove samples with missing values in any of the formula variables
  complete_idx <- complete.cases(metadata[, ..formula_vars, drop = FALSE])
  
  if (sum(complete_idx) == 0) {
    stop("No samples with complete data for all covariates")
  }
  
  metadata <- metadata[complete_idx, ]
  abundance_matrix <- abundance_matrix[, metadata$TubeID, drop = FALSE]
  
  # Create model matrix
  formula_str <- paste("~", paste(formula_vars, collapse = " + "))
  model_matrix <- model.matrix(as.formula(formula_str), data = metadata)
  
  # Verify dimensions match
  if (ncol(abundance_matrix) != nrow(model_matrix)) {
    stop(paste("Dimension mismatch: abundance matrix has", ncol(abundance_matrix), 
               "samples but model matrix has", nrow(model_matrix), "rows"))
  }
  
  # Run ALDEx2
  aldex_clr <- aldex.clr(abundance_matrix, model_matrix, mc.samples = 128, denom = "all")
  aldex_glm <- aldex.glm(aldex_clr, model_matrix)
  
  return(aldex_glm)
}

# Create volcano plot ----
create_volcano_plot <- function(aldex_results, effect_col, pval_col, title, 
                                top_n = 10, effect_threshold = 0.5,
                                pos_sign_label = "Positive Significant",
                                neg_sign_label = "Negative Significant") {
  # Prepare data frame
  df <- data.frame(
    species = rownames(aldex_results),
    Est = aldex_results[[effect_col]],
    pval = aldex_results[[pval_col]],
    stringsAsFactors = FALSE
  )
  
  df$neglog10_p <- -log10(df$pval)
  
  # Create significance categories with direction
  df$sig <- ifelse(df$pval < 0.05 & df$Est > effect_threshold, 
                   pos_sign_label,
                   ifelse(df$pval < 0.05 & df$Est < -effect_threshold,
                          neg_sign_label,
                          "Not Significant"))
  
  # Select top significant features for labeling
  df_sig <- df %>% 
    filter(sig %in% c(pos_sign_label, neg_sign_label)) %>%
    arrange(pval) %>%
    head(top_n)
  
  top_labels <- df_sig
  
  # Color palette - using setNames to dynamically assign colors
  cols <- c("#a6bddb", "#fc9272", "grey70")
  names(cols) <- c(pos_sign_label, neg_sign_label, "Not Significant")
  
  # Create plot
  p <- ggplot(df, aes(x = Est, y = neglog10_p, fill = sig)) +
    geom_point(alpha = 0.7, size = 2.5, shape = 21, color = "black") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black", size = 0.8) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black", size = 0.8) +
    geom_text_repel(
      data = top_labels,
      aes(label = species),
      size = 6,
      color = "black",
      max.overlaps = Inf
    ) +
    scale_fill_manual(values = cols) +
    labs(
      title = title,
      x = "Effect size (Est)",
      y = "-log10(p-value)",
      fill = ""
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", size = 20, margin = margin(b = 15)),
      axis.text.x = element_text(color = "black", size = 16, margin = margin(t = 5)),
      axis.text.y = element_text(color = "black", size = 16, margin = margin(r = 5)),
      axis.title.x = element_text(color = "black", size = 18, margin = margin(t = 10)),
      axis.title.y = element_text(color = "black", size = 18, margin = margin(r = 10)),
      legend.position = "bottom",
      legend.title = element_text(color = "black", size = 16),
      legend.text = element_text(color = "black", size = 14),
      legend.key.size = unit(12, "pt"),
      plot.margin = margin(20, 20, 20, 20)
    )
  
  return(list(plot = p, data = df))
}

# Create heatmap ----
create_heatmap <- function(metaphlan_data, metadata, aldex_results, pval_col, 
                          top_n = 20, title, sex_specific_hm = FALSE) {
  # Get top significant species
  df_results <- data.frame(
    species = rownames(aldex_results),
    pval = aldex_results[[pval_col]],
    stringsAsFactors = FALSE
  )
  
  top_species <- df_results %>%
    arrange(pval) %>%
    head(top_n) %>%
    pull(species)
  
  # Filter abundance data for top species and samples
  abundance_data <- metaphlan_data %>%
    filter(species %in% top_species) %>%
    filter(sample %in% metadata$TubeID) %>%
    dplyr::select(species, sample, relative_abundance) %>%
    pivot_wider(names_from = sample, values_from = relative_abundance, 
                values_fill = 0, values_fn = mean) %>%
    as.data.frame()
  
  rownames(abundance_data) <- abundance_data$species
  abundance_data <- abundance_data %>% dplyr::select(-species)
  
  # Match column order with metadata
  columns = intersect(metadata$TubeID, colnames(abundance_data))
  abundance_data <- abundance_data[, columns]
  
  # Log transform for visualization
  abundance_matrix <- as.matrix(abundance_data)
  abundance_matrix_log <- log10(abundance_matrix + 1e-5)
  
  # Create column annotation
  if (sex_specific_hm) {
    metadata_anno <- metadata %>%
      dplyr::select(TubeID, cancer_type.c, toxicity, country) %>%
      distinct(TubeID, .keep_all = TRUE) %>%  # Keep only unique TubeIDs
      as.data.frame()
    metadata_anno <- metadata_anno[match(colnames(abundance_data), metadata_anno$TubeID), ]
    rownames(metadata_anno) <- metadata_anno$TubeID
    metadata_anno <- metadata_anno %>% dplyr::select(-TubeID, -cancer_type.c, -country)
    
  } else {
    metadata_anno <- metadata %>%
      dplyr::select(TubeID, sex, cancer_type.c, toxicity, country) %>%
      distinct(TubeID, .keep_all = TRUE) %>%  # Keep only unique TubeIDs
      as.data.frame()
    metadata_anno <- metadata_anno[match(colnames(abundance_data), metadata_anno$TubeID), ]
    rownames(metadata_anno) <- metadata_anno$TubeID
    metadata_anno <- metadata_anno %>% dplyr::select(-TubeID, -cancer_type.c, -country)
  }

  # Define colors for annotations
  anno_colors <- list(
    sex = c("Men" = "#9ecae1", "Women" = "#fc9272"),
    toxicity = c("yes" = "#fec44f", "no" = "#a1d99b")
  )
  
  ha <- HeatmapAnnotation(
    df = metadata_anno,
    col = anno_colors,
    show_legend = TRUE,
    annotation_name_side = "left"
  )
  
  # Create heatmap
  ht <- Heatmap(
    abundance_matrix_log,
    name = "log10(RA)",
    col = viridis(100),
    top_annotation = ha,
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    show_row_names = TRUE,
    show_column_names = FALSE,
    row_names_gp = gpar(fontsize = 14),
    column_title = title,
    column_title_gp = gpar(fontsize = 16, fontface = "bold"),
    heatmap_legend_param = list(
      title = "log10(Rel. Abundance)",
      title_gp = gpar(fontsize = 14),
      labels_gp = gpar(fontsize = 12)
    )
  )
  
  return(ht)
}

# Analysis 1: Men vs Women at T0 with toxicity ----
cat("Analysis 1: Men vs Women at T0 (toxicity = yes)\n")

# Prepare metadata
meta_t0_tox <- feca %>%
  filter(timepoint == "T0", toxicity == "yes") %>%
  dplyr::select(TubeID, sex, PPI, country, Cortisone, NSAID, Asprin, AB, cancer_type.c, toxicity)

cat("  Independent participants in Analysis 1:", nrow(meta_t0_tox), "\n")

# Prepare abundance matrix
samples_t0_tox <- meta_t0_tox$TubeID
abundance_t0_tox <- prepare_abundance_matrix(metaphlan, samples_t0_tox)

cat("  Tested taxa in Analysis 1:", nrow(abundance_t0_tox), "\n")

# Run ALDEx2
aldex_t0_tox <- run_aldex2_with_covariates(
  abundance_t0_tox, 
  meta_t0_tox,
  comparison_var = "sex",
  covariates = c("PPI", "country", "Cortisone", "NSAID", "Asprin", "AB")
)

# Create plots
volcano_t0_tox <- create_volcano_plot(
  aldex_t0_tox,
  effect_col = "sexWomen:Est",
  pval_col = "sexWomen:pval",
  title = "Men vs Women (T0 timepoint, toxicity = yes)",
  pos_sign_label = "Enriched in Men",
  neg_sign_label = "Enriched in Women"
)
volcano_t0_tox

# Save volcano plot
# Export as PDF
ggsave(
  filename = paste0(result_folder, "volcano_Males_vs_Females_w_tox-T0.pdf"),
  plot = volcano_t0_tox$plot,
  width = 10, height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  filename = paste0(result_folder, "volcano_Males_vs_Females_w_tox-T0.jpg"),
  plot = volcano_t0_tox$plot,
  width = 10, height = 8,
  dpi = 300
)

# Create and save heatmap
# Export as PDF
pdf(paste0(result_folder, "heatmap_Males_vs_Females_w_tox-T0_top20.pdf"), width = 12, height = 10)
ht_t0_tox <- create_heatmap(
  metaphlan, 
  meta_t0_tox, 
  aldex_t0_tox,
  pval_col = "sexWomen:pval",
  title = "Top 20 Species: Men vs Women (T0, toxicity = yes)"
)
draw(ht_t0_tox)
dev.off()

# Export as JPEG with 300 dpi
png(paste0(result_folder, "heatmap_Males_vs_Females_w_tox-T0_top20.jpg"), width = 12, height = 10, units = "in", res = 300)
ht_t0_tox <- create_heatmap(
  metaphlan, 
  meta_t0_tox, 
  aldex_t0_tox,
  pval_col = "sexWomen:pval",
  title = "Top 20 Species: Men vs Women (T0, toxicity = yes)"
)
draw(ht_t0_tox)
dev.off()

# Save results
write.csv(aldex_t0_tox, paste0(result_folder, "aldex2_Males_vs_Females_w_tox-T0.csv"))

# Analysis 2: Men vs Women at T0 (all patients) ----
cat("Analysis 2: Men vs Women at T0 (all patients)\n")

# Prepare metadata
meta_t0_all <- feca %>%
  filter(timepoint == "T0") %>%
  dplyr::select(TubeID, sex, PPI, country, Cortisone, NSAID, Asprin, AB, cancer_type.c, toxicity)

cat("  Independent participants in Analysis 2:", nrow(meta_t0_all), "\n")

# Prepare abundance matrix
samples_t0_all <- meta_t0_all$TubeID
abundance_t0_all <- prepare_abundance_matrix(metaphlan, samples_t0_all)

cat("  Tested taxa in Analysis 2:", nrow(abundance_t0_all), "\n")

# Run ALDEx2
aldex_t0_all <- run_aldex2_with_covariates(
  abundance_t0_all, 
  meta_t0_all,
  comparison_var = "sex",
  covariates = c("PPI", "country", "Cortisone", "NSAID", "Asprin", "AB")
)

# Create plots
volcano_t0_all <- create_volcano_plot(
  aldex_t0_all,
  effect_col = "sexWomen:Est",
  pval_col = "sexWomen:pval",
  title = "Men vs Women (T0 timepoint)",
  pos_sign_label = "Enriched in Men",
  neg_sign_label = "Enriched in Women"
)
volcano_t0_all

# Save volcano plot
# Export as PDF
ggsave(
  filename = paste0(result_folder, "volcano_Males_vs_Females_w-T0.pdf"),
  plot = volcano_t0_all$plot,
  width = 10, height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  filename = paste0(result_folder, "volcano_Males_vs_Females_w-T0.jpg"),
  plot = volcano_t0_all$plot,
  width = 10, height = 8,
  dpi = 300
)

# Create and save heatmap
# Export as PDF
pdf(paste0(result_folder, "heatmap_Males_vs_Females_w-T0_top20.pdf"), width = 12, height = 10)
ht_t0_all <- create_heatmap(
  metaphlan, 
  meta_t0_all, 
  aldex_t0_all,
  pval_col = "sexWomen:pval",
  title = "Top 20 Species: Men vs Women (T0)"
)
draw(ht_t0_all)
dev.off()

# Export as JPEG with 300 dpi
png(paste0(result_folder, "heatmap_Males_vs_Females_w-T0_top20.jpg"), width = 12, height = 10, units = "in", res = 300)
ht_t0_all <- create_heatmap(
  metaphlan, 
  meta_t0_all, 
  aldex_t0_all,
  pval_col = "sexWomen:pval",
  title = "Top 20 Species: Men vs Women (T0)"
)
draw(ht_t0_all)
dev.off()

# Save results
write.csv(aldex_t0_all, paste0(result_folder, "aldex2_Males_vs_Females_w-T0.csv"))

# Analysis 3: Men vs Women at T2 ----
cat("Analysis 3: Men vs Women at T2\n")

# Prepare metadata
meta_t2 <- feca %>%
  filter(timepoint == "T2") %>%
  dplyr::select(TubeID, sex, PPI, country, Cortisone, NSAID, Asprin, AB, cancer_type.c, toxicity)

cat("  Independent participants in Analysis 3:", nrow(meta_t2), "\n")

# Prepare abundance matrix
samples_t2 <- meta_t2$TubeID
abundance_t2 <- prepare_abundance_matrix(metaphlan, samples_t2)

cat("  Tested taxa in Analysis 3:", nrow(abundance_t2), "\n")

# Run ALDEx2
aldex_t2 <- run_aldex2_with_covariates(
  abundance_t2, 
  meta_t2,
  comparison_var = "sex",
  covariates = c("PPI", "country", "Cortisone", "NSAID", "Asprin", "AB")
)

# Create plots
volcano_t2 <- create_volcano_plot(
  aldex_t2,
  effect_col = "sexWomen:Est",
  pval_col = "sexWomen:pval",
  title = "Men vs Women (T2 timepoint)",
  pos_sign_label = "Enriched in Men",
  neg_sign_label = "Enriched in Women"
)
volcano_t2

# Save volcano plot
# Export as PDF
ggsave(
  filename = paste0(result_folder, "volcano_Males_vs_Females_w-T2.pdf"),
  plot = volcano_t2$plot,
  width = 10, height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  filename = paste0(result_folder, "volcano_Males_vs_Females_w-T2.jpg"),
  plot = volcano_t2$plot,
  width = 10, height = 8,
  dpi = 300
)

# Create and save heatmap
# Export as PDF
pdf(paste0(result_folder, "heatmap_Males_vs_Females_w-T2_top20.pdf"), width = 12, height = 10)
ht_t2 <- create_heatmap(
  metaphlan, 
  meta_t2, 
  aldex_t2,
  pval_col = "sexWomen:pval",
  title = "Top 20 Species: Men vs Women (T2)"
)
draw(ht_t2)
dev.off()

# Export as JPEG with 300 dpi
png(paste0(result_folder, "heatmap_Males_vs_Females_w-T2_top20.jpg"), width = 12, height = 10, units = "in", res = 300)
ht_t2 <- create_heatmap(
  metaphlan, 
  meta_t2, 
  aldex_t2,
  pval_col = "sexWomen:pval",
  title = "Top 20 Species: Men vs Women (T2)"
)
draw(ht_t2)
dev.off()

# Save results
write.csv(aldex_t2, paste0(result_folder, "aldex2_Males_vs_Females_w-T2.csv"))

# Analysis 4: T2 vs T0 in Men ----
cat("Analysis 4: T2 vs T0 in Men\n")

# Prepare metadata for males only
meta_males <- feca %>%
  filter(sex == "Men", timepoint %in% c("T0", "T2")) %>%
  dplyr::select(TubeID, patient_code, timepoint, PPI, country, Cortisone, NSAID, Asprin, AB, cancer_type.c, toxicity)

cat("  Independent participants in Analysis 4:", nrow(meta_males), "\n")

# Prepare abundance matrix
samples_males <- meta_males$TubeID
abundance_males <- prepare_abundance_matrix(metaphlan, samples_males)

cat("  Tested taxa in Analysis 4:", nrow(abundance_males), "\n")

# Run ALDEx2
aldex_males <- run_aldex2_with_covariates(
  abundance_males, 
  meta_males,
  comparison_var = "timepoint",
  covariates = c("PPI", "country", "Cortisone", "NSAID", "Asprin", "AB")
)

# Create plots
volcano_males <- create_volcano_plot(
  aldex_males,
  effect_col = "timepointT2:Est",
  pval_col = "timepointT2:pval",
  title = "T2 vs T0 in Men",
  pos_sign_label = "Enriched in T2",
  neg_sign_label = "Enriched in T0"
)
volcano_males

# Save volcano plot
# Export as PDF
ggsave(
  filename = paste0(result_folder, "volcano_T2vsT0_Males.pdf"),
  plot = volcano_males$plot,
  width = 10, height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  filename = paste0(result_folder, "volcano_T2vsT0_Males.jpg"),
  plot = volcano_males$plot,
  width = 10, height = 8,
  dpi = 300
)

# Create and save heatmap
# Export as PDF
pdf(paste0(result_folder, "heatmap_T2vsT0_Males.pdf"), width = 12, height = 10)
ht_males <- create_heatmap(
  metaphlan, 
  meta_males, 
  aldex_males,
  pval_col = "timepointT2:pval",
  title = "Top 20 Species: T2 vs T0 in Men",
  sex_specific_hm = TRUE
)
draw(ht_males)
dev.off()

# Export as JPEG with 300 dpi
png(paste0(result_folder, "heatmap_T2vsT0_Males.jpg"), width = 12, height = 10, units = "in", res = 300)
ht_males <- create_heatmap(
  metaphlan, 
  meta_males, 
  aldex_males,
  pval_col = "timepointT2:pval",
  title = "Top 20 Species: T2 vs T0 in Men",
  sex_specific_hm = TRUE
)
draw(ht_males)
dev.off()

# Save results
write.csv(aldex_males, paste0(result_folder, "aldex2_results_T2vsT0_Males.csv"))

# Analysis 5: T2 vs T0 in Women ----
cat("Analysis 5: T2 vs T0 in Women\n")

# Prepare metadata for females only
meta_females <- feca %>%
  filter(sex == "Women", timepoint %in% c("T0", "T2")) %>%
  dplyr::select(TubeID, patient_code, timepoint, PPI, country, Cortisone, NSAID, Asprin, AB, cancer_type.c, toxicity)

cat("  Independent participants in Analysis 5:", nrow(meta_females), "\n")

# Prepare abundance matrix
samples_females <- meta_females$TubeID
abundance_females <- prepare_abundance_matrix(metaphlan, samples_females)

cat("  Tested taxa in Analysis 5:", nrow(abundance_females), "\n")

# Run ALDEx2
aldex_females <- run_aldex2_with_covariates(
  abundance_females, 
  meta_females,
  comparison_var = "timepoint",
  covariates = c("PPI", "country", "Cortisone", "NSAID", "Asprin", "AB")
)

# Create plots
volcano_females <- create_volcano_plot(
  aldex_females,
  effect_col = "timepointT2:Est",
  pval_col = "timepointT2:pval",
  title = "T2 vs T0 in Women",
  pos_sign_label = "Enriched in T2",
  neg_sign_label = "Enriched in T0"
)
volcano_females

# Save volcano plot
# Export as PDF
ggsave(
  filename = paste0(result_folder, "volcano_T2vsT0_Females.pdf"),
  plot = volcano_females$plot,
  width = 10, height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  filename = paste0(result_folder, "volcano_T2vsT0_Females.jpg"),
  plot = volcano_females$plot,
  width = 10, height = 8,
  dpi = 300
)

ggarrange(volcano_males$plot, volcano_females$plot)

# Export as PDF
ggsave(
  filename = paste0(result_folder, "volcano_T2vsT0_MalesFemales.pdf"),
  plot = last_plot(),
  width = 16, height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  filename = paste0(result_folder, "volcano_T2vsT0_MalesFemales.jpg"),
  plot = last_plot(),
  width = 16, height = 8,
  dpi = 300
)


# Create and save heatmap
# Export as PDF
pdf(paste0(result_folder, "heatmap_T2vsT0_Females.pdf"), width = 12, height = 10)
ht_females <- create_heatmap(
  metaphlan, 
  meta_females, 
  aldex_females,
  sex_specific_hm = TRUE,
  pval_col = "timepointT2:pval",
  title = "Top 20 Species: T2 vs T0 in Women"
)
draw(ht_females)
dev.off()

# Export as JPEG with 300 dpi
png(paste0(result_folder, "heatmap_T2vsT0_Females.jpg"), width = 12, height = 10, units = "in", res = 300)
ht_females <- create_heatmap(
  metaphlan, 
  meta_females, 
  aldex_females,
  sex_specific_hm = TRUE,
  pval_col = "timepointT2:pval",
  title = "Top 20 Species: T2 vs T0 in Women"
)
draw(ht_females)
dev.off()

# Save results
write.csv(aldex_females, paste0(result_folder, "aldex2_results_T2vsT0_Females.csv"))

# Analysis 6: toxicity vs non-toxicity ----
cat("Analysis 6: toxicity vs non-toxicity \n")

# Prepare metadata for females only
meta_tox <- feca %>%
  filter(toxicity %in% c("yes", "no")) %>%
  dplyr::select(TubeID, patient_code, sex, timepoint, PPI, country, 
                Cortisone, NSAID, Asprin, AB, cancer_type.c, toxicity)

cat("  Independent participants in Analysis 6:", nrow(meta_tox), "\n")

# Prepare abundance matrix
samples_tox <- meta_tox$TubeID
abundance_tox <- prepare_abundance_matrix(metaphlan, samples_tox)

cat("  Tested taxa in Analysis 6:", nrow(abundance_tox), "\n")

# Run ALDEx2
aldex_tox <- run_aldex2_with_covariates(
  abundance_tox, 
  meta_tox,
  comparison_var = "toxicity",
  covariates = c("PPI", "country", "Cortisone", "NSAID", "Asprin", "AB", "sex", "timepoint")
)

# Create plots
volcano_tox <- create_volcano_plot(
  aldex_tox,
  effect_col = "toxicityyes:Est",
  pval_col = "toxicityyes:pval",
  title = "with-toxicity vs without-toxicity",
  pos_sign_label = "Enriched in with-toxicity",
  neg_sign_label = "Enriched in without-toxicity"
)
volcano_tox

ggsave(
  filename = paste0(result_folder, "volcano_toxvsnotox.pdf"),
  plot = last_plot(),
  width = 16, height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  filename = paste0(result_folder, "volcano_toxvsnotox.jpg"),
  plot = last_plot(),
  width = 16, height = 8,
  dpi = 300
)


# Summary Report ----
cat("\n=== Analysis Complete ===\n")
cat("Results saved to:", result_folder, "\n")
cat("\nSummary:\n")
cat("1. Males vs Females (T0, toxicity=yes):", nrow(volcano_t0_tox$data %>% filter(sig == "Enriched in Women")), 
    "significant species enriched in Females\n")
cat("1. Males vs Females (T0, toxicity=yes):", nrow(volcano_t0_tox$data %>% filter(sig == "Enriched in Men")), 
    "significant species enriched in Males\n")
cat("2. Males vs Females (T0, all patients):", nrow(volcano_t0_all$data %>% filter(sig == "Enriched in Women")), 
    "significant species enriched in Females\n")
cat("2. Males vs Females (T0, all patients):", nrow(volcano_t0_all$data %>% filter(sig == "Enriched in Men")), 
    "significant species enriched in Males\n")
cat("3. Males vs Females (T2):", nrow(volcano_t2$data %>% filter(sig == "Enriched in Women")), 
    "significant species enriched in Females\n")
cat("3. Males vs Females (T2):", nrow(volcano_t2$data %>% filter(sig == "Enriched in Men")), 
    "significant species enriched in Males\n")
cat("4. T2 vs T0 in Males:", nrow(volcano_males$data %>% filter(sig == "Enriched in T0")), 
    "significant species enriched in T0\n")
cat("4. T2 vs T0 in Males:", nrow(volcano_males$data %>% filter(sig == "Enriched in T2")), 
    "significant species enriched in T2\n")
cat("5. T2 vs T0 in Females:", nrow(volcano_females$data %>% filter(sig == "Enriched in T0")), 
    "significant species enriched in T0\n")
cat("5. T2 vs T0 in Females:", nrow(volcano_females$data %>% filter(sig == "Enriched in T2")), 
    "significant species enriched in T2\n")
cat("6. tox vs no-tox:", nrow(volcano_tox$data %>% filter(sig == "Enriched in with-toxicity")), 
    "significant species enriched in with-tox\n")
cat("6. tox vs no-tox:", nrow(volcano_tox$data %>% filter(sig == "Enriched in without-toxicity")), 
    "significant species enriched in without-tox\n")

cat("\nAll plots and results have been saved!\n")

# Venn input
aldex_list <- list(
  T0_all   = volcano_t0_all$data,
  T0_tox   = volcano_t0_tox$data,
  T2_tox   = volcano_t2$data,
  T2_vs_T0_male   = volcano_males$data,
  T2_vs_T0_female = volcano_females$data
)

pval_col <- "pval"   # change if needed

# Extract significant taxa (p < 0.05)
sig_lists <- purrr::map(aldex_list, function(df) {
  df %>%
    dplyr::filter(.data[[pval_col]] < 0.05) %>%
    dplyr::pull(species) %>%
    unique()
})

# All unique species across all comparisons
all_species <- unique(unlist(sig_lists))

# Binary matrix: species x comparison
venn_matrix <- sapply(sig_lists, function(x) {
  all_species %in% x
})

venn_df <- as.data.frame(venn_matrix)
rownames(venn_df) <- all_species

# Convert logical to binary (0/1)
venn_binary <- venn_df * 1

# Count all intersection patterns
overlap_table <- venn_binary %>%
  as_tibble(rownames = "species") %>%
  group_by(across(-species)) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(desc(count))

overlap_table

ggVennDiagram(sig_lists, label_alpha = 0) +
  scale_fill_gradient(low = "white", high = "#a1d99b") +
  theme(legend.position = "none")

colnames(venn_df) = c("M vs. W (T0)", "M vs. W (T0, tox)", "M vs. W (T2)", "T2 vs. T0 (M)", 
                      "T2 vs. T0 (W)")

ComplexUpset::upset(
  venn_df,
  intersect = colnames(venn_df),
) + ggtitle("Overlap of species with nominal significance (p < 0.05) across comparisons")

ggsave(
  filename = paste0(result_folder, "upset_plot_species_p0.05.pdf"),
  plot = last_plot(),
  width = 10, height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  filename = paste0(result_folder, "upset_plot_species_p0.05.jpg"),
  plot = last_plot(),
  width = 10, height = 8,
  dpi = 300
)
