# =====================================================================
# Pooled Wilcoxon analysis on UniFrac dispersion:
# =====================================================================
library(dplyr)
library(tidyr)
library(tibble)
library(ape)
library(data.table)
library(phyloseq)
library(glue)
library(ggplot2)
library(ggpubr)
library(vegan)

set.seed(666)

# tree statistics
# helper function
tree_stats <- function(tree) {
  el <- tree$edge.length
  data.frame(
    n_tips        = Ntip(tree),
    n_internal    = Nnode(tree),
    rooted        = is.rooted(tree),
    binary        = is.binary(tree),
    has_edge_len  = !is.null(el),
    min_len       = if (!is.null(el)) min(el) else NA,
    median_len    = if (!is.null(el)) median(el) else NA,
    max_len       = if (!is.null(el)) max(el) else NA,
    total_len     = if (!is.null(el)) sum(el) else NA,
    n_unique_len  = if (!is.null(el)) length(unique(el)) else NA,
    ultrametric   = if (!is.null(el)) is.ultrametric(tree) else NA
  )
}

# results folder
result_folder = "../results/unifrac/pooled_wilcoxon/"
dir.create(result_folder, showWarnings = FALSE, recursive = TRUE)
phylo_tree_path = "../results/unifrac/"

pcoa_folder = "../results/unifrac/pcoa_plots/"
dir.create(pcoa_folder, showWarnings = FALSE, recursive = TRUE)

# data
metaphlan = fread("../data/METAPHLAN_SPECIES_OUTPUT-w_clinical_compl_w_nor.tsv")
feca = fread("../data/feca_annotations.tsv")
phylo_tree = readRDS(glue("{phylo_tree_path}phylo_tree.Rds"))

genus_table <- metaphlan %>%
  mutate(genus = sub("_.*$", "", species))

genus_tax <- genus_table %>%
  group_by(genus, sample) %>%
  summarise(relative_abundance = sum(relative_abundance, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = sample, values_from = relative_abundance, values_fill = 0)

otu_mat <- genus_tax %>% column_to_rownames("genus") %>% as.matrix()

phylo_tree$tip.label <- sub("^g__", "", phylo_tree$tip.label)

# taxa retained
in_tree <- rownames(otu_mat) %in% phylo_tree$tip.label
cat("Genera in profile:", nrow(otu_mat),
    "\nGenera retained (in tree):", sum(in_tree),
    "\nGenera dropped:", sum(!in_tree), "\n")

retained <- colSums(otu_mat[in_tree, , drop = FALSE]) / colSums(otu_mat)
print(summary(retained))      # fraction of each sample's abundance kept

dropped <- data.frame(
  genus      = rownames(otu_mat)[!in_tree],
  mean_abund = rowMeans(otu_mat[!in_tree, , drop = FALSE]),
  prevalence = rowMeans(otu_mat[!in_tree, , drop = FALSE] > 0)
) %>% arrange(desc(mean_abund))
head(dropped, 20)

cat("Tips in tree not in profile:", sum(!phylo_tree$tip.label %in% rownames(otu_mat)), "\n")
tree_stats_full <- tree_stats(phylo_tree)   # tree before pruning

common_tips <- intersect(phylo_tree$tip.label, rownames(otu_mat))
phylo_tree <- drop.tip(phylo_tree, setdiff(phylo_tree$tip.label, common_tips))

tree_stats(phylo_tree)
summary(phylo_tree$edge.length)

# OTU matrix
otu_mat <- otu_mat[phylo_tree$tip.label, , drop = FALSE]

feca_aligned <- feca %>%
  filter(TubeID %in% colnames(otu_mat)) %>%
  distinct(TubeID, .keep_all = TRUE) %>%
  arrange(match(TubeID, colnames(otu_mat)))
rownames(feca_aligned) <- feca_aligned$TubeID
stopifnot(all(colnames(otu_mat) == rownames(feca_aligned)))
stopifnot(all(rownames(otu_mat) %in% phylo_tree$tip.label))

ps <- phyloseq(
  otu_table(otu_mat, taxa_are_rows = TRUE),
  feca_aligned,
  phy_tree(phylo_tree)
)

# duplicated TubeIDs in `feca` would duplicate rows in the joins below
if (anyDuplicated(feca$TubeID)) warning("feca has duplicated TubeID: joins will duplicate samples")

# ---- distances + betadisper by toxicity -------
wuf_dist <- phyloseq::distance(ps, method = "wunifrac")
uwf_dist <- phyloseq::distance(ps, method = "unifrac")
df_meta  <- data.frame(feca_aligned)

beta_w  <- betadisper(wuf_dist, df_meta$toxicity)
beta_uw <- betadisper(uwf_dist, df_meta$toxicity)

# betadisper by SEX (centroids defined by sex), used for the sex comparisons
sex_f <- factor(ifelse(df_meta$sex == "F", "Women", "Men"), levels = c("Men", "Women"))
beta_w_sex  <- betadisper(wuf_dist, sex_f)
beta_uw_sex <- betadisper(uwf_dist, sex_f)
stopifnot(identical(names(beta_w$distances),  names(beta_w_sex$distances)),
          identical(names(beta_uw$distances), names(beta_uw_sex$distances)))

beta_df    <- data.frame(distance = beta_w$distances,  toxicity = df_meta$toxicity)
beta_uw_df <- data.frame(distance = beta_uw$distances, toxicity = df_meta$toxicity)
# same layout (distance + toxicity) so join_meta() below is unchanged; only the distances differ
beta_df_sex    <- data.frame(distance = beta_w_sex$distances,  toxicity = df_meta$toxicity)
beta_uw_df_sex <- data.frame(distance = beta_uw_sex$distances, toxicity = df_meta$toxicity)

join_meta <- function(b) {
  b %>%
    rownames_to_column("id") %>%
    inner_join(., feca, by = c("id" = "TubeID")) %>%
    dplyr::select(distance, sex, toxicity = toxicity.x, timepoint) %>%
    mutate(sex = case_when(sex == "F" ~ "Women", .default = "Men"))
}
beta_df_joined    <- join_meta(beta_df)
beta_df_joined_uw <- join_meta(beta_uw_df)
beta_df_joined_sex    <- join_meta(beta_df_sex)      # distances to sex centroids
beta_df_joined_uw_sex <- join_meta(beta_uw_df_sex)

# ---- plotting theme and helper ---------------------
theme_ms <- theme_minimal() +
  theme(
    plot.title   = element_text(face = "bold", size = 20, margin = margin(b = 15)),
    axis.text.x  = element_text(color = "black", size = 16, margin = margin(t = 5)),
    axis.text.y  = element_text(color = "black", size = 16, margin = margin(r = 5)),
    axis.title.x = element_text(color = "black", size = 18, margin = margin(t = 10)),
    axis.title.y = element_text(color = "black", size = 18, margin = margin(r = 10)),
    strip.text   = element_text(color = "black", size = 16),
    strip.text.x = element_text(size = 16),
    legend.title = element_text(color = "black", size = 16),
    legend.text  = element_text(color = "black", size = 14),
    legend.key.size = unit(12, "pt"),
    plot.margin  = margin(20, 20, 20, 20)
  )

cols_sex <- c("Men" = "#9ecae1", "Women" = "#fc9272")
cols_tox <- c("yes" = "#9ecae1", "no" = "#fc9272")

# ---- bracket-style p-value annotation --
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

bp <- function(df, x, fills, title, legend_title = "Group") {
  lv <- if (x == "sex") c("Men", "Women") else c("no", "yes")
  df[[x]] <- factor(df[[x]], levels = lv)
  tb  <- compare_means(as.formula(paste("distance ~", x)), data = df, method = "wilcox.test")
  ann <- data.frame(group1 = tb$group1, group2 = tb$group2, p = tb$p)
  ggplot(df, aes(x = .data[[x]], y = distance, fill = .data[[x]])) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 2.5, alpha = 1, shape = 21, color = "black") +
    bracket_layer(df, ann) +
    labs(x = "", y = "Distance to centroid", title = title, fill = legend_title) +
    scale_fill_manual(values = fills) +
    theme_ms
}

save_fig <- function(p, name, w = 10, h = 8) {
  ggsave(glue("{result_folder}{name}.pdf"), p, width = w, height = h)
  ggsave(glue("{result_folder}{name}.jpg"), p, width = w, height = h, dpi = 300)
}

# ---- p-value table (same test as stat_compare_means: unpaired wilcox.test) --
wtab <- list()
add_tab <- function(df, var, subset, metric, centroid, by = NULL) {
  df[[var]] <- factor(df[[var]])
  tb <- compare_means(as.formula(paste("distance ~", var)), data = df,
                      method = "wilcox.test", group.by = by)
  tb$facet <- if (is.null(by)) NA_character_ else as.character(tb[[by]])
  tb$subset <- subset; tb$metric <- metric; tb$centroid <- centroid; tb$n <- nrow(df)
  wtab[[length(wtab) + 1]] <<- tb[, c("metric", "subset", "centroid", "facet", "group1", "group2",
                                      "n", "p", "p.format", "p.signif")]
}

# ---- sex and toxicity boxplots (all samples / T2 / T0 with toxicity) -------
dat <- list(
  w  = list(label = "Weighted",   d = beta_df_joined,    d_sex = beta_df_joined_sex),
  uw = list(label = "Unweighted", d = beta_df_joined_uw, d_sex = beta_df_joined_uw_sex)
)
plt <- list()
for (m in names(dat)) {
  L <- dat[[m]]$label
  d <- dat[[m]]$d                 # distances to TOXICITY centroids (toxicity comparisons)
  ds <- dat[[m]]$d_sex            # distances to SEX centroids (sex comparisons)
  ds_t2  <- ds %>% filter(timepoint == "T2")
  ds_t0t <- ds %>% filter(timepoint == "T0" & toxicity == "yes")
  
  plt[[paste0(m, "_sex")]]    <- bp(ds,     "sex",      cols_sex, glue("{L} UniFrac dispersion"), legend_title = "Sex")
  plt[[paste0(m, "_t2")]]     <- bp(ds_t2,  "sex",      cols_sex, glue("{L} UniFrac dispersion at T2"), legend_title = "Sex")
  plt[[paste0(m, "_t0tox")]]  <- bp(ds_t0t, "sex",      cols_sex, glue("{L} UniFrac dispersion at T0 with toxicity"), legend_title = "Sex")
  plt[[paste0(m, "_tox")]]    <- bp(d,      "toxicity", cols_tox, glue("{L} UniFrac dispersion at toxicity level"), legend_title = "Toxicity")
  
  add_tab(ds,     "sex",      "all",    m, centroid = "sex")
  add_tab(ds_t2,  "sex",      "T2",     m, centroid = "sex")
  add_tab(ds_t0t, "sex",      "T0_tox", m, centroid = "sex")
  add_tab(d,      "toxicity", "all",    m, centroid = "toxicity")
}
save_fig(plt$w_sex,    "w_unifrac_dist-sex_bp");             save_fig(plt$uw_sex,   "uw_unifrac_dist-sex_bp")
save_fig(plt$w_t2,     "w_unifrac_dist_T2-sex_bp");          save_fig(plt$uw_t2,    "uw_unifrac_dist_T2-sex_bp")
save_fig(plt$w_t0tox,  "w_unifrac_dist_T0_w_tox-sex_bp");    save_fig(plt$uw_t0tox, "uw_unifrac_dist_T0_w_tox-sex_bp")
save_fig(plt$w_tox,    "w_unifrac_dist-tox_bp");             save_fig(plt$uw_tox,   "uw_unifrac_dist-tox_bp")

fig_tox <- ggarrange(plt$w_tox, plt$uw_tox, ncol = 2, nrow = 1)
save_fig(fig_tox, "unifrac_dist-tox_bp_combined", w = 18, h = 8)

# ---- sex-tox grouped boxplots (toxicity no vs yes within each sex) ---------
cols_group <- c("Men_no" = "#deebf7", "Men_yes" = "#9ecae1",
                "Women_no" = "#fee0d2", "Women_yes" = "#fc9272")
grouped_bp <- function(d, L) {
  d <- d %>% mutate(toxicity = factor(toxicity, levels = c("no", "yes")),
                    sex = factor(sex, levels = c("Men", "Women")),
                    sex_tox = paste(sex, toxicity, sep = "_"))
  tb  <- compare_means(distance ~ toxicity, data = d, method = "wilcox.test", group.by = "sex")
  ann <- data.frame(sex = as.character(tb$sex), group1 = tb$group1, group2 = tb$group2, p = tb$p)
  ggplot(d, aes(x = toxicity, y = distance, fill = sex_tox)) +
    geom_boxplot(outlier.shape = NA, alpha = 1) +
    geom_jitter(width = 0.15, size = 2.5, alpha = 1, shape = 21, color = "black") +
    facet_wrap(~ sex, nrow = 1) +
    bracket_layer(d, ann) +
    scale_fill_manual(values = cols_group) +
    labs(title = glue("{L} UniFrac distances by toxicity within sex"),
         x = "Toxicity", y = glue("{L} UniFrac distance")) +
    guides(fill = "none") +
    theme_ms
}
w_grouped  <- grouped_bp(beta_df_joined,    "Weighted")
uw_grouped <- grouped_bp(beta_df_joined_uw, "Unweighted")
save_fig(w_grouped,  "w_unifrac_dist-sextox_grouped_bp")
save_fig(uw_grouped, "uw_unifrac_dist-sextox_grouped_bp")

add_tab(beta_df_joined    %>% mutate(sex = factor(sex)), "toxicity", "all_grouped", "w",  centroid = "toxicity", by = "sex")
add_tab(beta_df_joined_uw %>% mutate(sex = factor(sex)), "toxicity", "all_grouped", "uw", centroid = "toxicity", by = "sex")

# ---- composite figures (objects passed explicitly) -------------------------
fig_grouped <- ggarrange(w_grouped, uw_grouped, ncol = 1, nrow = 2)
save_fig(fig_grouped, "unifrac_tox_grouped")

fig_bps <- ggarrange(plt$w_t0tox, plt$uw_t0tox, plt$w_t2, plt$uw_t2)
save_fig(fig_bps, "unifrac_bps")

# ---- export p-value table ---------------------------------------------------
wilcox_table <- bind_rows(wtab)
print(wilcox_table, n = Inf)
write.csv(wilcox_table, glue("{result_folder}unifrac_wilcoxon_pvalues.csv"), row.names = FALSE)


# =====================================================================
# PCoA plots
# =====================================================================

# Example: weighted UniFrac
ord_w <- ordinate(ps, method = "PCoA", distance = "wunifrac")
orduw <- ordinate(ps, method = "PCoA", distance = "unifrac")

# Convert to data.frame for ggplot
pco_w_df <- data.frame(phyloseq::plot_ordination(ps, ord_w, type="samples")$data)
pco_uw_df <- data.frame(phyloseq::plot_ordination(ps, orduw, type="samples")$data)

pco_w_df_joined = pco_w_df %>% 
  rownames_to_column("id") %>% 
  inner_join(., feca, by = c("id" = "TubeID")) %>% 
  dplyr::select(Axis.1, Axis.2, sex, toxicity, timepoint) %>% 
  mutate(sex = case_when(sex == "F" ~ "Women", .default = "Men"))

# Weighted UniFrac distance
wuf_dist <- phyloseq::distance(ps, method = "wunifrac")
# Unweighted UniFrac distance
uwf_dist <- phyloseq::distance(ps, method = "unifrac")

# PERMANOVA (adonis2)
df_meta <- data.frame(feca_aligned)
adonis_w <- adonis2(wuf_dist ~ sex, data=df_meta)
R2_w <- round(adonis_w$R2[1], 2)
p_w  <- round(adonis_w$`Pr(>F)`[1], 4)
adonis_uw <- adonis2(uwf_dist ~ sex, data=df_meta)
R2_uw <- round(adonis_uw$R2[1], 2)
p_uw  <- round(adonis_uw$`Pr(>F)`[1], 4)

# Plot weighted UniFrac
ggplot(pco_w_df_joined, aes(x=Axis.1, y=Axis.2, color=sex)) +
  geom_point(size=3.5, alpha=1) +
  stat_ellipse(aes(group=toxicity), linetype=2) +
  scale_color_manual(values = c("Men" = "#9ecae1", "Women" = "#fc9272")) +
  labs(x="PCoA1", y="PCoA2", title="Weighted UniFrac PCoA", color="Sex") +
  annotate(
    "text",
    x = Inf, y = Inf,
    label = paste0(
      "PERMANOVA\n",
      "R² = ", round(R2_w, 3), "\n",
      "p = ", signif(p_w, 3)
    ),
    hjust = 1.1, vjust = 1.1,
    size = 7
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face="bold", size = 20, margin = margin(b = 15)),
    axis.text.x = element_text(color="black", size = 16, margin = margin(t = 5)),
    axis.text.y = element_text(color="black", size = 16, margin = margin(r = 5)),
    axis.title.x = element_text(color = "black", size = 18, margin = margin(t = 10)),
    axis.title.y = element_text(color = "black", size = 18, margin = margin(r = 10)),
    strip.text = element_text(color="black", size = 16),
    legend.position = "bottom",
    legend.title = element_text(color = "black", size = 16),
    legend.text = element_text(color = "black", size = 14),
    legend.key.size = unit(12, "pt"),
    plot.margin = margin(20, 20, 20, 20)
  )

ggplot(pco_w_df_joined, aes(x=Axis.1, y=Axis.2, color=sex)) +
  geom_point(size=3.5, alpha=1) +
  stat_ellipse(aes(group=sex), linetype=2) +
  scale_color_manual(values = c("Men" = "#9ecae1", "Women" = "#fc9272")) +
  labs(x="PCoA1", y="PCoA2", title="Weighted UniFrac PCoA", color="Sex") +
  annotate(
    "text",
    x = Inf, y = Inf,
    label = paste0(
      "PERMANOVA\n",
      "R² = ", round(R2_w, 3), "\n",
      "p = ", signif(p_w, 3)
    ),
    hjust = 1.1, vjust = 1.1,
    size = 7
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face="bold", size = 20, margin = margin(b = 15)),
    axis.text.x = element_text(color="black", size = 16, margin = margin(t = 5)),
    axis.text.y = element_text(color="black", size = 16, margin = margin(r = 5)),
    axis.title.x = element_text(color = "black", size = 18, margin = margin(t = 10)),
    axis.title.y = element_text(color = "black", size = 18, margin = margin(r = 10)),
    strip.text = element_text(color="black", size = 16),
    legend.position = "bottom",
    legend.title = element_text(color = "black", size = 16),
    legend.text = element_text(color = "black", size = 14),
    legend.key.size = unit(12, "pt"),
    plot.margin = margin(20, 20, 20, 20)
  )

ggsave(
  glue(
    "{pcoa_folder}w_unifrac_pcoa-sex.pdf"
  ),
  last_plot(),
  width = 10,
  height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{pcoa_folder}w_unifrac_pcoa-sex.jpg"
  ),
  last_plot(),
  width = 10,
  height = 8,
  dpi = 300
)

pco_uw_df_joined = pco_uw_df %>% 
  rownames_to_column("id") %>% 
  inner_join(., feca, by = c("id" = "TubeID")) %>% 
  dplyr::select(Axis.1, Axis.2, sex, toxicity, timepoint) %>% 
  mutate(sex = case_when(sex == "F" ~ "Women", .default = "Men"))

# Plot unweighted UniFrac
ggplot(pco_uw_df_joined, aes(x=Axis.1, y=Axis.2, color=sex)) +
  geom_point(size=3.5, alpha=1) +
  stat_ellipse(aes(group=sex), linetype=2) +
  scale_color_manual(values = c("Men" = "#9ecae1", "Women" = "#fc9272")) +
  labs(x="PCoA1", y="PCoA2", title="Unweighted UniFrac PCoA", color="Sex") +
  annotate(
    "text",
    x = Inf, y = Inf,
    label = paste0(
      "PERMANOVA\n",
      "R² = ", round(R2_uw, 3), "\n",
      "p = ", signif(p_uw, 3)
    ),
    hjust = 1.1, vjust = 1.1,
    size = 7
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face="bold", size = 20, margin = margin(b = 15)),
    axis.text.x = element_text(color="black", size = 16, margin = margin(t = 5)),
    axis.text.y = element_text(color="black", size = 16, margin = margin(r = 5)),
    axis.title.x = element_text(color = "black", size = 18, margin = margin(t = 10)),
    axis.title.y = element_text(color = "black", size = 18, margin = margin(r = 10)),
    strip.text = element_text(color="black", size = 16),
    legend.position = "bottom",
    legend.title = element_text(color = "black", size = 16),
    legend.text = element_text(color = "black", size = 14),
    legend.key.size = unit(12, "pt"),
    plot.margin = margin(20, 20, 20, 20)
  )

ggsave(
  glue(
    "{pcoa_folder}uw_unifrac_pcoa-sex.pdf"
  ),
  last_plot(),
  width = 10,
  height = 8
)

# Export as JPEG with 300 dpi
ggsave(
  glue(
    "{pcoa_folder}uw_unifrac_pcoa-sex.jpg"
  ),
  last_plot(),
  width = 10,
  height = 8,
  dpi = 300
)