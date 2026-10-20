# Required libraries
library(dplyr)
library(tidyr)
library(tidyverse)
library(vegan)
library(ggplot2)
library(ggpubr)
library(data.table)
library(glue)

# results folder
result_folder = "../results/beta_diversity/"
dir.create(result_folder, showWarnings = FALSE, recursive = TRUE)

# data
#metaphlan = fread("../data/METAPHLAN_SPECIES_OUTPUT-w_clinical_compl.tsv")
metaphlan = fread("../data/METAPHLAN_SPECIES_OUTPUT-w_clinical_compl_w_nor.tsv")
metaphlan = metaphlan %>% filter(!timepoint == "bewkur3extra")
feca_t = fread("../data/SWE-feca_patients_w_t2.tsv")
feca = fread("../data/feca_annotations.tsv")
feca = feca %>% filter(!timepoint == "bewkur3extra")

meta_merged <- metaphlan %>%
  left_join(
    feca,
    by = c("sample" = "TubeID"),
    suffix = c(".meta", ".feca")
  ) %>% 
  mutate(sex.meta = case_when(sex.meta == "F" ~ "Women", .default = "Men"))

# helpers 
P_LAB <- "p"   # raw (unadjusted) Wilcoxon p-values
p_label <- function(p) {
  stars <- as.character(cut(p, c(-Inf, 0.001, 0.01, 0.05, Inf), c("***", "**", "*", "ns")))
  paste0(P_LAB, ifelse(p < 0.001, " < 0.001", paste0(" = ", signif(p, 2))), " ", stars)
}

bracket_layer <- function(df, ann) {
  ann <- ann[!is.na(ann$p), ]
  if (nrow(ann) == 0) return(list())
  ann$label      <- p_label(ann$p)
  ann$y.position <- max(df$distance) + 0.08 * diff(range(df$distance))
  list(stat_pvalue_manual(ann, label = "label", xmin = "group1", xmax = "group2",
                          y.position = "y.position", size = 6, tip.length = 0.01),
       scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))))
}

# ------------------------
# Beta diversity analysis
# ------------------------
compute_bray_pcoa <- function(df) {
  
  otu <- df %>%
    dplyr::select(sample, species, relative_abundance) %>%
    group_by(sample, species) %>%
    summarise(relative_abundance = mean(relative_abundance, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(
      names_from = species,
      values_from = relative_abundance,
      values_fill = 0
    ) %>%
    column_to_rownames("sample")
  
  bray <- vegdist(otu, method = "bray")
  
  pcoa <- cmdscale(bray, eig = TRUE, k = 2)
  
  scores <- as.data.frame(pcoa$points)
  colnames(scores) <- c("PCoA1", "PCoA2")
  scores$sample <- rownames(scores)
  
  list(
    bray = bray,
    scores = scores,
    eig = pcoa$eig
  )
}


plot_pcoa <- function(scores_df,
                      title,
                      var_exp,
                      R2_val,
                      p_val,
                      colored_by = sex.meta,
                      group_1 = "Men",
                      group_2 = "Women",
                      legend_title = "Sex") {
  
  ggplot(scores_df, aes(PCoA1, PCoA2, color = {{colored_by}})) +
    geom_point(size = 3.5, alpha = 1) +
    stat_ellipse(type = "t") +
    labs(
      title = title,
      x = paste0("PCoA1 (", round(var_exp[1], 1), "%)"),
      y = paste0("PCoA2 (", round(var_exp[2], 1), "%)"),
      color = legend_title
    ) +
    annotate(
      "text",
      x = Inf, y = Inf,
      label = paste0(
        "PERMANOVA\n",
        "R² = ", round(R2_val, 3), "\n",
        "p = ", signif(p_val, 3)
      ),
      hjust = 1.1, vjust = 1.1,
      size = 7
    ) +
    scale_color_manual(values = setNames(
      c("#9ecae1", "#fc9272"),
      c(group_1, group_2)
    )) +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", size = 17, margin = margin(b = 15)),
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
}

plot_dispersion <- function(bray, meta_df, title, 
                            feature = sex.meta,
                            group_1 = "Men", 
                            group_2 = "Women",
                            x_axis_title = "Sex",
                            legend_title = "Sex") {
  
  feature_quo <- rlang::enquo(feature)
  feature_name <- rlang::as_name(feature_quo)
  
  disp <- betadisper(bray, meta_df[[feature_name]])
  
  dist_df <- data.frame(
    sample = names(disp$distances),
    distance = disp$distances
  ) %>%
    left_join(meta_df, by = "sample")
  
  # Wilcoxon p-value (same test as before), shown as a bracket
  tb  <- compare_means(as.formula(paste("distance ~", feature_name)),
                       data = dist_df, method = "wilcox.test")
  ann <- data.frame(group1 = tb$group1, group2 = tb$group2, p = tb$p)
  
  ggplot(dist_df, aes(x = {{ feature }}, y = distance, fill = {{ feature }})) +
    geom_boxplot(outlier.shape = NA, alpha = 1) +
    geom_jitter(
      aes(fill = {{ feature }}),
      width = 0.15,
      size = 2.5,
      alpha = 1,
      shape = 21,
      color = "black"
    ) +
    bracket_layer(dist_df, ann) +
    labs(
      title = title,
      x = x_axis_title,
      y = "Distance to centroid (Bray–Curtis)",
      fill = legend_title
    ) +
    scale_fill_manual(
      values = setNames(
        c("#9ecae1", "#fc9272"),
        c(group_1, group_2)
      )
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
}

# Beta diversity: Men vs Women (all samples)
df_all <- meta_merged %>% 
  filter(!is.na(sex.meta)) %>%
  dplyr::select(sample, sex.meta, everything()) %>%
  distinct()

res_all <- compute_bray_pcoa(df_all)

scores_all <- res_all$scores %>%
  left_join(df_all %>% dplyr::select(sample, sex.meta), by = "sample")

var_exp_all <- res_all$eig / sum(res_all$eig) * 100

bray_samples <- rownames(as.matrix(res_all$bray))

df_all <- df_all %>%
  dplyr::select(sample, sex.meta) %>%   
  distinct(sample, .keep_all = TRUE) %>%
  filter(sample %in% bray_samples) %>%
  arrange(match(sample, bray_samples))

adonis_all <- adonis2(res_all$bray ~ sex.meta, data = df_all)
R2_val <- adonis_all$R2[1]
p_val  <- adonis_all$`Pr(>F)`[1]

plot_pcoa(
  scores_all,
  "PCoA (Bray–Curtis) – Men vs Women (All samples)",
  var_exp_all,
  R2_val = R2_val,
  p_val = p_val,
  colored_by = sex.meta,
  group_1 = "Men",
  group_2 = "Women",
  legend_title = "Sex"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}beta_diversity-pcoa_sex_all.pdf"
  ),
  last_plot(),
  width = 8,
  height = 6
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}beta_diversity-pcoa_sex_all.jpg"
  ),
  last_plot(),
  width = 8,
  height = 6,
  dpi = 300
)

print(glue("Number of Men (all) datapoint: {df_all %>% filter(sex.meta == 'Men') %>% 
  pull(sample) %>% unique %>% length}"))
print(glue("Number of Women (all) datapoint: {df_all %>% filter(sex.meta == 'Women') %>% 
  pull(sample) %>% unique %>% length}"))

plot_dispersion(
  res_all$bray,
  df_all,
  "Beta dispersion – Men vs Women (All samples)",
  legend_title = "Sex"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}beta_diversity-dispersion_sex_all.pdf"
  ),
  last_plot(),
  width = 8,
  height = 6
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}beta_diversity-dispersion_sex_all.jpg"
  ),
  last_plot(),
  width = 8,
  height = 6,
  dpi = 300
)

# Beta diversity: Men vs Women at T0 
df_T0 <- meta_merged %>%
  filter(timepoint.feca == "T0", !is.na(sex.meta)) %>%
  dplyr::select(sample, sex.meta, everything()) %>%
  distinct()

res_T0 <- compute_bray_pcoa(df_T0)

scores_T0 <- res_T0$scores %>%
  left_join(df_T0 %>% dplyr::select(sample, sex.meta), by = "sample")

var_exp_T0 <- res_T0$eig / sum(res_T0$eig) * 100

df_T0 <- df_T0 %>%
  dplyr::select(sample, sex.meta) %>%   
  distinct(sample, .keep_all = TRUE) %>%
  filter(sample %in% bray_samples) %>%
  arrange(match(sample, bray_samples))

adonis_T0 <- adonis2(res_T0$bray ~ sex.meta, data = df_T0)
R2_val <- adonis_T0$R2[1]
p_val  <- adonis_T0$`Pr(>F)`[1]

plot_pcoa(
  scores_T0,
  "PCoA (Bray–Curtis) – Men vs Women at T0",
  var_exp_T0,
  R2_val = R2_val,
  p_val = p_val,
  colored_by = sex.meta,
  group_1 = "Men",
  group_2 = "Women",
  legend_title = "Sex"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}beta_diversity-pcoa_sex_t0.pdf"
  ),
  last_plot(),
  width = 8,
  height = 6
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}beta_diversity-pcoa_sex_t0.jpg"
  ),
  last_plot(),
  width = 8,
  height = 6,
  dpi = 300
)

print(glue("Number of Men (T0) datapoint: {df_T0 %>% filter(sex.meta == 'Men') %>% 
  pull(sample) %>% unique %>% length}"))
print(glue("Number of Women (T0) datapoint: {df_T0 %>% filter(sex.meta == 'Women') %>% 
  pull(sample) %>% unique %>% length}"))

plot_dispersion(
  res_T0$bray,
  df_T0,
  "Beta dispersion – Men vs Women at T0",
  legend_title = "Sex"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}beta_diversity-dispersion_sex_t0.pdf"
  ),
  last_plot(),
  width = 8,
  height = 6
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}beta_diversity-dispersion_sex_t0.jpg"
  ),
  last_plot(),
  width = 8,
  height = 6,
  dpi = 300
)

# Beta diversity: Men vs Women at T0 + toxicity only
df_T0_tox <- meta_merged %>%
  filter(
    timepoint.feca == "T0",
    toxicity.feca == "yes",
    !is.na(sex.meta)
  ) %>%
  dplyr::select(sample, sex.meta, everything()) %>%
  distinct()

res_T0_tox <- compute_bray_pcoa(df_T0_tox)

scores_T0_tox <- res_T0_tox$scores %>%
  left_join(df_T0_tox %>% dplyr::select(sample, sex.meta), by = "sample")

var_exp_T0_tox <- res_T0_tox$eig / sum(res_T0_tox$eig) * 100

df_T0_tox <- df_T0_tox %>%
  dplyr::select(sample, sex.meta) %>%   
  distinct(sample, .keep_all = TRUE) %>%
  filter(sample %in% bray_samples) %>%
  arrange(match(sample, bray_samples))

adonis_T0_tox <- adonis2(res_T0_tox$bray ~ sex.meta, data = df_T0_tox)
R2_val <- adonis_T0_tox$R2[1]
p_val  <- adonis_T0_tox$`Pr(>F)`[1]

plot_pcoa(
  scores_T0_tox,
  "PCoA (Bray–Curtis) – Men vs Women at T0 (Toxicity)",
  var_exp_T0_tox,
  R2_val = R2_val,
  p_val = p_val,
  colored_by = sex.meta,
  group_1 = "Men",
  group_2 = "Women",
  legend_title = "Sex"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}beta_diversity-pcoa_sex_t0_tox.pdf"
  ),
  last_plot(),
  width = 8,
  height = 6
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}beta_diversity-pcoa_sex_t0_tox.jpg"
  ),
  last_plot(),
  width = 8,
  height = 6,
  dpi = 300
)

print(glue("Number of Men (T0, toxicity) datapoint: {df_T0_tox %>% filter(sex.meta == 'Men') %>% 
  pull(sample) %>% unique %>% length}"))
print(glue("Number of Women (T0, toxicity) datapoint: {df_T0_tox %>% filter(sex.meta == 'Women') %>% 
  pull(sample) %>% unique %>% length}"))

plot_dispersion(
  res_T0_tox$bray,
  df_T0_tox,
  "Beta dispersion – Men vs Women at T0 (Toxicity)",
  legend_title = "Sex"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}beta_diversity-dispersion_sex_t0_tox.pdf"
  ),
  last_plot(),
  width = 8,
  height = 6
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}beta_diversity-dispersion_sex_t0_tox.jpg"
  ),
  last_plot(),
  width = 8,
  height = 6,
  dpi = 300
)

# Beta diversity: Men vs Women at T2 
df_T2 <- meta_merged %>%
  filter(timepoint.feca == "T2", !is.na(sex.meta)) %>%
  dplyr::select(sample, sex.meta, everything()) %>%
  distinct()

res_T2 <- compute_bray_pcoa(df_T2)

scores_T2 <- res_T2$scores %>%
  left_join(df_T2 %>% dplyr::select(sample, sex.meta), by = "sample")

var_exp_T2 <- res_T2$eig / sum(res_T2$eig) * 100

df_T2 <- df_T2 %>%
  dplyr::select(sample, sex.meta) %>%   
  distinct(sample, .keep_all = TRUE) %>%
  filter(sample %in% bray_samples) %>%
  arrange(match(sample, bray_samples))

adonis_T2 <- adonis2(res_T2$bray ~ sex.meta, data = df_T2)
R2_val <- adonis_T2$R2[1]
p_val  <- adonis_T2$`Pr(>F)`[1]

plot_pcoa(
  scores_T2,
  "PCoA (Bray–Curtis) – Men vs Women at T2",
  var_exp_T2,
  R2_val = R2_val,
  p_val = p_val,
  colored_by = sex.meta,
  group_1 = "Men",
  group_2 = "Women",
  legend_title = "Sex"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}beta_diversity-pcoa_sex_t2.pdf"
  ),
  last_plot(),
  width = 8,
  height = 6
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}beta_diversity-pcoa_sex_t2.jpg"
  ),
  last_plot(),
  width = 8,
  height = 6,
  dpi = 300
)

print(glue("Number of Men (T2, toxicity) datapoint: {df_T2 %>% filter(sex.meta == 'Men') %>% 
  pull(sample) %>% unique %>% length}"))
print(glue("Number of Women (T2, toxicity) datapoint: {df_T2 %>% filter(sex.meta == 'Women') %>% 
  pull(sample) %>% unique %>% length}"))

plot_dispersion(
  res_T2$bray,
  df_T2,
  "Beta dispersion – Men vs Women at T2",
  legend_title = "Sex"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}beta_diversity-dispersion_sex_t2.pdf"
  ),
  last_plot(),
  width = 8,
  height = 6
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}beta_diversity-dispersion_sex_t2.jpg"
  ),
  last_plot(),
  width = 8,
  height = 6,
  dpi = 300
)

# Beta diversity: Men vs Women at T2 + toxicity only
df_T2_tox <- meta_merged %>%
  filter(
    timepoint.feca == "T2",
    toxicity.feca == "yes",
    !is.na(sex.meta)
  ) %>%
  dplyr::select(sample, sex.meta, everything()) %>%
  distinct()

res_T2_tox <- compute_bray_pcoa(df_T2_tox)

scores_T2_tox <- res_T2_tox$scores %>%
  left_join(df_T2_tox %>% dplyr::select(sample, sex.meta), by = "sample")

var_exp_T2_tox <- res_T2_tox$eig / sum(res_T2_tox$eig) * 100

df_T2_tox <- df_T2_tox %>%
  dplyr::select(sample, sex.meta) %>%   
  distinct(sample, .keep_all = TRUE) %>%
  filter(sample %in% bray_samples) %>%
  arrange(match(sample, bray_samples))

adonis_T2_tox <- adonis2(res_T2_tox$bray ~ sex.meta, data = df_T2_tox)
R2_val <- adonis_T2_tox$R2[1]
p_val  <- adonis_T2_tox$`Pr(>F)`[1]

plot_pcoa(
  scores_T2_tox,
  "PCoA (Bray–Curtis) – Men vs Women at T2 (Toxicity)",
  var_exp_T2_tox,
  R2_val = R2_val,
  p_val = p_val,
  colored_by = sex.meta,
  group_1 = "Men",
  group_2 = "Women",
  legend_title = "Sex"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}beta_diversity-pcoa_sex_t2_tox.pdf"
  ),
  last_plot(),
  width = 8,
  height = 6
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}beta_diversity-pcoa_sex_t2_tox.jpg"
  ),
  last_plot(),
  width = 8,
  height = 6,
  dpi = 300
)

print(glue("Number of Men (T2, toxicity) datapoint: {df_T2_tox %>% filter(sex.meta == 'Men') %>% 
  pull(sample) %>% unique %>% length}"))
print(glue("Number of Women (T2, toxicity) datapoint: {df_T2_tox %>% filter(sex.meta == 'Women') %>% 
  pull(sample) %>% unique %>% length}"))

plot_dispersion(
  res_T2_tox$bray,
  df_T2_tox,
  "Beta dispersion – Men vs Women at T2 (Toxicity)",
  legend_title = "Sex"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}beta_diversity-dispersion_sex_t2_tox.pdf"
  ),
  last_plot(),
  width = 8,
  height = 6
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}beta_diversity-dispersion_sex_t2_tox.jpg"
  ),
  last_plot(),
  width = 8,
  height = 6,
  dpi = 300
)

# Beta diversity: toxicity vs non-toxicity (all samples)
df_tox <- meta_merged %>%
  filter(
    !is.na(toxicity.meta)
  ) %>%
  dplyr::select(sample, toxicity.meta, everything()) %>%
  distinct()

res_tox <- compute_bray_pcoa(df_tox)

scores_tox <- res_tox$scores %>%
  left_join(df_tox %>% dplyr::select(sample, toxicity.meta), by = "sample")

var_exp_tox <- res_tox$eig / sum(res_tox$eig) * 100

df_tox <- df_tox %>%
  dplyr::select(sample, toxicity.meta) %>%   
  distinct(sample, .keep_all = TRUE) %>%
  filter(sample %in% bray_samples) %>%
  arrange(match(sample, bray_samples))

adonis_tox <- adonis2(res_tox$bray ~ toxicity.meta, data = df_tox)
R2_val <- adonis_tox$R2[1]
p_val  <- adonis_tox$`Pr(>F)`[1]

plot_pcoa(
  scores_tox,
  "PCoA (Bray–Curtis) – with-toxicity vs without-toxicity",
  var_exp_tox,
  R2_val = R2_val,
  p_val = p_val,
  colored_by = toxicity.meta,
  group_1 = "yes",
  group_2 = "no",
  legend_title = "Toxicity"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}beta_diversity-pcoa_tox.pdf"
  ),
  last_plot(),
  width = 8,
  height = 6
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}beta_diversity-pcoa_tox.jpg"
  ),
  last_plot(),
  width = 8,
  height = 6,
  dpi = 300
)

plot_dispersion(
  res_tox$bray,
  df_tox,
  "Beta dispersion – with-toxicity vs without-toxicity",
  feature = toxicity.meta,
  group_1 = "yes",
  group_2 = "no",
  x_axis_title = "Toxicity status",
  legend_title = "Toxicity"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}beta_diversity-dispersion_tox.pdf"
  ),
  last_plot(),
  width = 8,
  height = 6
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}beta_diversity-dispersion_tox.jpg"
  ),
  last_plot(),
  width = 8,
  height = 6,
  dpi = 300
)

## grouped boxplot by toxicity within sex (T0)
df_T0_sextox <- meta_merged %>%
  filter(
    timepoint.feca == "T0",
    !is.na(sex.meta),
    !is.na(toxicity.feca)
  ) %>%
  dplyr::select(sample, sex.meta, toxicity.feca, species, relative_abundance)

# OTU table
otu_T0_sextox <- df_T0_sextox %>%
  group_by(sample, species) %>%
  summarise(relative_abundance = mean(relative_abundance, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(
    names_from = species,
    values_from = relative_abundance,
    values_fill = 0
  ) %>%
  column_to_rownames("sample")

# Bray distance
bray_T0_sextox <- vegdist(otu_T0_sextox, method = "bray")

# Metadata aligned to distance matrix
meta_T0_sextox <- df_T0_sextox %>%
  dplyr::select(sample, sex.meta, toxicity.feca) %>%
  distinct() %>%
  filter(sample %in% rownames(as.matrix(bray_T0_sextox))) %>%
  arrange(match(sample, rownames(as.matrix(bray_T0_sextox))))

# Create combined grouping variable
meta_T0_sextox <- meta_T0_sextox %>%
  mutate(sex_tox = paste(sex.meta, toxicity.feca, sep = "_"))

# Betadisper by sex × toxicity
disp_T0_sextox <- betadisper(bray_T0_sextox, meta_T0_sextox$sex_tox)

beta_df_T0_sextox <- data.frame(
  sample = names(disp_T0_sextox$distances),
  distance = disp_T0_sextox$distances
) %>%
  left_join(meta_T0_sextox, by = "sample")

beta_df_T0_sextox <- beta_df_T0_sextox %>%
  mutate(
    toxicity.feca = factor(toxicity.feca, levels = c("no", "yes")),
    sex.meta = factor(sex.meta, levels = c("Men", "Women")),
    sex_tox = paste(sex.meta, toxicity.feca, sep = "_")
  )

print(glue("Number of Men without tox: {beta_df_T0_sextox %>% filter(sex.meta == 'Men' & toxicity.feca == 'no') %>% 
  pull(sample) %>% unique %>% length}"))
print(glue("Number of Men with tox: {beta_df_T0_sextox %>% filter(sex.meta == 'Men' & toxicity.feca == 'yes') %>% 
  pull(sample) %>% unique %>% length}"))
print(glue("Number of Women without tox: {beta_df_T0_sextox %>% filter(sex.meta == 'Women' & toxicity.feca == 'no') %>% 
  pull(sample) %>% unique %>% length}"))
print(glue("Number of Women with tox: {beta_df_T0_sextox %>% filter(sex.meta == 'Women' & toxicity.feca == 'yes') %>% 
  pull(sample) %>% unique %>% length}"))

ggplot(beta_df_T0_sextox, aes(x = toxicity.feca, y = distance, fill = sex_tox)) +
  geom_boxplot(outlier.shape = NA, alpha = 1) +
  geom_jitter(
    width = 0.15,
    size = 2.5,
    alpha = 1,
    shape = 21,
    color = "black"
  ) +
  facet_wrap(~ sex.meta, nrow = 1) +
  stat_compare_means(
    aes(group = toxicity.feca),
    method = "wilcox.test",
    label.y = 0.95,
    label.x = 1.3,
    size = 6
  ) +
  scale_fill_manual(values = c(
    "Men_no"  = "#deebf7",
    "Men_yes" = "#9ecae1",
    "Women_no"  = "#fee0d2",
    "Women_yes" = "#fc9272"
  )) +
  labs(
    title = "Bray–Curtis centroid distances by toxicity within sex",
    x = "Toxicity",
    y = "Distance to centroid (Bray–Curtis)",
    fill = "Toxicity"
  ) +
  guides(fill = "none") +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 20, margin = margin(b = 15)),
    strip.text.x = element_text(size = 16),
    axis.text.x = element_text(color = "black", size = 16, margin = margin(t = 5)),
    axis.text.y = element_text(color = "black", size = 16, margin = margin(r = 5)),
    axis.title.y = element_text(color = "black", size = 18, margin = margin(r = 10)),
    axis.title.x = element_text(color = "black", size = 18, margin = margin(t = 10)),
    strip.text = element_text(color = "black", size = 16),
    plot.margin = margin(20, 20, 20, 20)
  )

# Export as PDF
ggsave(
  glue(
    "{result_folder}beta_diversity_dispersion-sextox_grouped_bp.pdf"
  ),
  last_plot(),
  width = 10,
  height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}beta_diversity_dispersion-sextox_grouped_bp.jpg"
  ),
  last_plot(),
  width = 10,
  height = 8,
  dpi = 300
)
