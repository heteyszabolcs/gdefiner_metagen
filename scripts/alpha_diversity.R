# Required libraries
library(dplyr)
library(tidyr)
library(vegan)
library(ggplot2)
library(ggpubr)
library(data.table)
library(tidyverse)
library(glue)

# results folder
result_folder = "../results/alpha_diversity/"
dir.create(result_folder, showWarnings = FALSE, recursive = TRUE)

# data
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
# `by` = facet column: bracket height is set per facet, because the facets
# use free y-scales (one bracket per alpha metric)
bracket_layer <- function(df, ann, value = "distance", by = NULL) {
  ann <- ann[!is.na(ann$p), ]
  if (nrow(ann) == 0) return(list())
  ann$label <- p_label(ann$p)
  top <- function(v) max(v, na.rm = TRUE) + 0.08 * diff(range(v, na.rm = TRUE))
  ann$y.position <- if (is.null(by)) {
    top(df[[value]])
  } else {
    vapply(as.character(ann[[by]]),
           function(k) top(df[[value]][as.character(df[[by]]) == k]), numeric(1))
  }
  list(stat_pvalue_manual(ann, label = "label", xmin = "group1", xmax = "group2",
                          y.position = "y.position", size = 6, tip.length = 0.01),
       scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))))
}



# ------------------------
# Alpha diversity analysis
# ------------------------
compute_alpha <- function(df) {
  
  # species x sample matrix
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
  
  alpha <- data.frame(
    sample = rownames(otu),
    Observed = specnumber(otu),
    Shannon = diversity(otu, index = "shannon"),
    Simpson = diversity(otu, index = "simpson"),
    InvSimpson = diversity(otu, index = "invsimpson"),
    Evenness = diversity(otu, index = "shannon") / log(specnumber(otu))
  )
  
  alpha
}

# Visualization
plot_alpha <- function(alpha_df, title,
                       colored_by = sex.meta,
                       group_1 = "Men",
                       group_2 = "Women",
                       x_axis_title = "Sex") {
  
  # Capture variable
  colored_quo <- rlang::enquo(colored_by)
  colored_name <- rlang::as_name(colored_quo)
  
  alpha_long <- alpha_df %>%
    tidyr::pivot_longer(
      cols = -c(sample, !!colored_quo),
      names_to = "Metric",
      values_to = "Value"
    )
  
  # Wilcoxon p-value per alpha metric (same test as before), shown as brackets
  tb  <- compare_means(as.formula(paste("Value ~", colored_name)),
                       data = alpha_long %>% filter(is.finite(Value)),
                       method = "wilcox.test", group.by = "Metric")
  ann <- data.frame(Metric = as.character(tb$Metric),
                    group1 = tb$group1, group2 = tb$group2, p = tb$p)
  
  ggplot(alpha_long, aes(x = {{ colored_by }}, y = Value, fill = {{ colored_by }})) +
    geom_boxplot(outlier.shape = NA, alpha = 1) +
    geom_jitter(
      aes(fill = {{ colored_by }}),
      width = 0.15,
      size = 2.5,
      alpha = 1,
      shape = 21,
      color = "black"
    ) +
    bracket_layer(alpha_long, ann, value = "Value", by = "Metric") +
    facet_wrap(~ Metric, scales = "free_y") +
    labs(
      title = title,
      x = x_axis_title,
      y = "Alpha diversity value",
      fill = "Sex"
    ) +
    scale_fill_manual(
      values = setNames(
        c("#9ecae1", "#fc9272"),
        c(group_1, group_2)
      )
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", size = 17, margin = margin(b = 15)),
      axis.text.x = element_text(color = "black", size = 16, margin = margin(t = 5)),
      axis.text.y = element_text(color = "black", size = 16, margin = margin(r = 5)),
      axis.title.x = element_text(color = "black", size = 18, margin = margin(t = 10)),
      axis.title.y = element_text(color = "black", size = 18, margin = margin(r = 10)),
      strip.text = element_text(color = "black", size = 16, face = "bold", margin = margin(b = 5)),
      legend.title = element_text(color = "black", size = 16),
      legend.text = element_text(color = "black", size = 14),
      legend.key.size = unit(12, "pt"),
      plot.margin = margin(20, 20, 20, 20)
    ) 
}

# ------------------------
# Runs
# ------------------------

# Alpha diversity: Men vs Women (all samples)
df_all <- meta_merged %>%
  filter(!is.na(sex.meta))

alpha_all <- compute_alpha(df_all) %>%
  left_join(
    df_all %>% dplyr::select(sample, sex.meta) %>% distinct(),
    by = "sample"
  )

print(glue("Number of Men (all) datapoint: {alpha_all %>% filter(sex.meta == 'Men') %>% 
  pull(sample) %>% unique %>% length}"))
print(glue("Number of Women (all) datapoint: {alpha_all %>% filter(sex.meta == 'Women') %>% 
  pull(sample) %>% unique %>% length}"))

plot_alpha(
  alpha_all,
  title = "Alpha diversity comparison: Men vs Women (All samples)",
  x_axis_title = "Sex"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}alpha_diversity-sex_all.pdf"
  ),
  last_plot(),
  width = 10,
  height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}alpha_diversity-sex_all.jpg"
  ),
  last_plot(),
  width = 10,
  height = 8,
  dpi = 300
)

# Alpha diversity: with-toxicity vs without-toxicity (all samples)
df_tox_all <- meta_merged %>%
  filter(!is.na(toxicity.meta))

alpha_tox_all <- compute_alpha(df_tox_all) %>%
  left_join(
    df_tox_all %>% dplyr::select(sample, toxicity.meta) %>% distinct(),
    by = "sample"
  )

print(glue("Number of toxicity datapoint: {alpha_tox_all %>% filter(toxicity.meta == 'yes') %>% 
  pull(sample) %>% unique %>% length}"))
print(glue("Number of non-toxicity datapoint: {alpha_tox_all %>% filter(toxicity.meta == 'no') %>% 
  pull(sample) %>% unique %>% length}"))

plot_alpha(
  alpha_tox_all,
  title = "Alpha diversity comparison: With vs Without Toxicity (All samples)",
  colored_by = toxicity.meta,
  group_1 = "yes",
  group_2 = "no",
  x_axis_title = "Toxicity status"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}alpha_diversity-tox_all.pdf"
  ),
  last_plot(),
  width = 10,
  height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}alpha_diversity-tox_all.jpg"
  ),
  last_plot(),
  width = 10,
  height = 8,
  dpi = 300
)

# Alpha diversity: Men vs Women at T0 only
df_T0 <- meta_merged %>%
  filter(timepoint.feca == "T0", !is.na(sex.meta))

alpha_T0 <- compute_alpha(df_T0) %>%
  left_join(
    df_T0 %>% dplyr::select(sample, sex.meta) %>% distinct(),
    by = "sample"
  )

print(glue("Number of Men (T0) datapoint: {alpha_T0 %>% filter(sex.meta == 'Men') %>% 
  pull(sample) %>% unique %>% length}"))
print(glue("Number of Women (T0) datapoint: {alpha_T0 %>% filter(sex.meta == 'Women') %>% 
  pull(sample) %>% unique %>% length}"))

plot_alpha(
  alpha_T0,
  title = "Alpha diversity comparison: Men vs Women at T0",
  x_axis_title = "Sex"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}alpha_diversity-sex_t0_only.pdf"
  ),
  last_plot(),
  width = 10,
  height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}alpha_diversity-sex_t0_only.jpg"
  ),
  last_plot(),
  width = 10,
  height = 8,
  dpi = 300
)

# Alpha diversity: Men vs Women at T0 + toxicity only
df_T0_tox <- meta_merged %>%
  filter(
    timepoint.feca == "T0",
    toxicity.feca == "yes",
    !is.na(sex.meta)
  )


alpha_T0_tox <- compute_alpha(df_T0_tox) %>%
  left_join(
    df_T0_tox %>% dplyr::select(sample, sex.meta) %>% distinct(),
    by = "sample"
  )

print(glue("Number of Men (T0, toxicity) datapoint: {alpha_T0_tox %>% filter(sex.meta == 'Men') %>% 
  pull(sample) %>% unique %>% length}"))
print(glue("Number of Women (T0, toxicity) datapoint: {alpha_T0_tox %>% filter(sex.meta == 'Women') %>% 
  pull(sample) %>% unique %>% length}"))

plot_alpha(
  alpha_T0_tox,
  title = "Alpha diversity comparison: Men vs Women at T0 with Toxicity",
  x_axis_title = "Sex"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}alpha_diversity-sex_t0_only_tox.pdf"
  ),
  last_plot(),
  width = 10,
  height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}alpha_diversity-sex_t0_only_tox.jpg"
  ),
  last_plot(),
  width = 10,
  height = 8,
  dpi = 300
)

# Alpha diversity: Men vs Women at T2 only
df_T2 <- meta_merged %>%
  filter(timepoint.feca == "T2", !is.na(sex.meta))

alpha_T2 <- compute_alpha(df_T2) %>%
  left_join(
    df_T2 %>% dplyr::select(sample, sex.meta) %>% distinct(),
    by = "sample"
  )

print(glue("Number of Men (T2) datapoint: {alpha_T2 %>% filter(sex.meta == 'Men') %>% 
  pull(sample) %>% unique %>% length}"))
print(glue("Number of Women (T2) datapoint: {alpha_T2 %>% filter(sex.meta == 'Women') %>% 
  pull(sample) %>% unique %>% length}"))

plot_alpha(
  alpha_T2,
  title = "Alpha diversity comparison: Men vs Women at T2",
  x_axis_title = "Sex"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}alpha_diversity-sex_t2_only.pdf"
  ),
  last_plot(),
  width = 10,
  height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}alpha_diversity-sex_t2_only.jpg"
  ),
  last_plot(),
  width = 10,
  height = 8,
  dpi = 300
)

# Alpha diversity: Men vs Women at T2 + toxicity only
df_T2_tox <- meta_merged %>%
  filter(
    timepoint.feca == "T2",
    toxicity.feca == "yes",
    !is.na(sex.meta)
  )


alpha_T2_tox <- compute_alpha(df_T2_tox) %>%
  left_join(
    df_T2_tox %>% dplyr::select(sample, sex.meta) %>% distinct(),
    by = "sample"
  )

print(glue("Number of Men (T2, toxicity) datapoint: {alpha_T2_tox %>% filter(sex.meta == 'Men') %>% 
  pull(sample) %>% unique %>% length}"))
print(glue("Number of Women (T2, toxicity) datapoint: {alpha_T2_tox %>% filter(sex.meta == 'Women') %>% 
  pull(sample) %>% unique %>% length}"))

plot_alpha(
  alpha_T2_tox,
  title = "Alpha diversity comparison: Men vs Women at T2 with Toxicity",
  x_axis_title = "Sex"
)

# Export as PDF
ggsave(
  glue(
    "{result_folder}alpha_diversity-sex_t2_only_tox.pdf"
  ),
  last_plot(),
  width = 10,
  height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{result_folder}alpha_diversity-sex_t2_only_tox.jpg"
  ),
  last_plot(),
  width = 10,
  height = 8,
  dpi = 300
)