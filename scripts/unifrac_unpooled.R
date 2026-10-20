# =====================================================================
# UniFrac statistics: sex x toxicity
# =====================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ape)
  library(tidyverse)
  library(data.table)
  library(phyloseq)
  library(data.tree)
  library(glue)
  library(ggplot2)
  library(ggpubr)
  library(viridis)
  library(vegan)
})

# results folder
result_folder = "../results/unifrac/unpooled_stat/"
phylo_tree_path = "../results/unifrac/"
dir.create(result_folder, showWarnings = FALSE, recursive = TRUE)

# ---- data (same as original) ----------------------------------------------
metaphlan = fread("../data/METAPHLAN_SPECIES_OUTPUT-w_clinical_compl_w_nor.tsv")
feca = fread("../data/feca_annotations.tsv")
phylo_tree = readRDS(glue("{phylo_tree_path}phylo_tree.Rds"))

genus_table <- metaphlan %>%
  mutate(
    genus = sub("_.*$", "", species)  # take everything before the first underscore
  )

genus_tax <- genus_table %>%
  group_by(genus, sample) %>%
  summarise(
    relative_abundance = sum(relative_abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = sample,
    values_from = relative_abundance,
    values_fill = 0
  )

otu_mat <- genus_tax %>%
  column_to_rownames("genus") %>%
  as.matrix()

# Use the genus names as tip labels
# Remove g__ prefix if present in tree
phylo_tree$tip.label <- sub("^g__", "", phylo_tree$tip.label)

# Only keep tips present in OTU table
common_tips <- intersect(phylo_tree$tip.label, rownames(otu_mat))
phylo_tree <- drop.tip(phylo_tree, setdiff(phylo_tree$tip.label, common_tips))

# Reorder OTU matrix to match tree tips
otu_mat <- otu_mat[phylo_tree$tip.label, , drop = FALSE]

feca_aligned <- feca %>%
  filter(TubeID %in% colnames(otu_mat)) %>%
  distinct(TubeID, .keep_all = TRUE) %>%
  arrange(match(TubeID, colnames(otu_mat)))

rownames(feca_aligned) <- feca_aligned$TubeID
stopifnot(all(colnames(otu_mat) == rownames(feca_aligned)))
stopifnot(all(rownames(otu_mat) %in% phylo_tree$tip.label))

# create phyloseq object
ps <- phyloseq(
  otu_table(otu_mat, taxa_are_rows = TRUE),
  feca_aligned,
  phy_tree(phylo_tree)
)
ps

set.seed(123)
NPERM       <- 9999
patient_col <- NULL      # e.g. "PatientID"; if set, each stratum must have 1 sample/patient

# ---- 1. Metadata: explicit, aligned to the phyloseq object --------------
meta <- as.data.frame(feca_aligned)
rownames(meta) <- meta$TubeID
meta <- meta[sample_names(ps), ]
stopifnot(all(meta$sex %in% c("F", "M")), !anyNA(meta$toxicity))
meta <- meta %>% mutate(
  sex      = factor(ifelse(sex == "F", "Women", "Men"), levels = c("Men", "Women")),
  toxicity = factor(toxicity, levels = c("no", "yes")),
  group    = factor(paste(sex, toxicity, sep = "_"))
)

# ---- 2. Distances: computed ONCE, reused everywhere ---------------------
dists <- list(
  weighted   = phyloseq::distance(ps, "wunifrac"),
  unweighted = phyloseq::distance(ps, "unifrac")
)
stopifnot(!anyNA(as.matrix(dists$weighted)))   # NaN = empty sample after tree pruning

# ---- 3. Strata: one sample per patient (independent observations) -------
strata <- list(
  T0       = meta$timepoint == "T0",
  T2       = meta$timepoint == "T2",
  T0_tox   = meta$timepoint == "T0" & meta$toxicity == "yes",
  T0_noTox = meta$timepoint == "T0" & meta$toxicity == "no"
)

# ---- 4. Test battery for one stratum x one distance ---------------------
tidy_adonis <- function(a) {
  a <- as.data.frame(a)
  a$term <- rownames(a)
  a <- a[!a$term %in% c("Residual", "Total"), ]
  data.frame(term = a$term,
             effect = a$R2,
             p = a$`Pr(>F)`)
}

run_tests <- function(d, md, subset, metric) {
  # drop groups with <3 samples, then subset the distance matrix
  keep <- names(which(table(md$group) >= 3))
  md   <- droplevels(md[md$group %in% keep, ])
  if (!is.null(patient_col))
    stopifnot(!anyDuplicated(md[[patient_col]]))
  dm   <- as.matrix(d)[rownames(md), rownames(md)]
  d    <- as.dist(dm)
  res  <- list()
  add  <- function(test, term, n, effect, p)
    res[[length(res) + 1]] <<- data.frame(subset, metric, test, term, n, effect, p)
  
  facs <- Filter(function(f)
    nlevels(md[[f]]) > 1, c("sex", "toxicity"))
  
  # (a) PERMANOVA, each factor alone (effect = R2)
  for (f in facs) {
    a <- tidy_adonis(adonis2(
      reformulate(f, "d"),
      data = md,
      permutations = NPERM
    ))
    add("PERMANOVA", f, nrow(md), a$effect, a$p)
  }
  # (b) PERMANOVA adjusted for each other + interaction
  if (length(facs) == 2) {
    a <- tidy_adonis(adonis2(
      d ~ sex + toxicity,
      data = md,
      by = "margin",
      permutations = NPERM
    ))
    for (i in seq_len(nrow(a)))
      add("PERMANOVA_adjusted", a$term[i], nrow(md), a$effect[i], a$p[i])
    a <- tidy_adonis(adonis2(
      d ~ sex * toxicity,
      data = md,
      by = "terms",
      permutations = NPERM
    ))
    add("PERMANOVA_interaction",
        "sex:toxicity",
        nrow(md),
        a$effect[3],
        a$p[3])
  }
  # (c) Dispersion (betadisper + permutest) for each factor and the 4-group factor
  for (f in c(facs, if (nlevels(md$group) > 1)
    "group")) {
    bd <- betadisper(d, md[[f]])                    # centroid defined by THIS factor
    pt <- permutest(bd,
                    pairwise = (f == "group"),
                    permutations = NPERM)
    add("betadisper", f, nrow(md), pt$tab[1, "F"], pt$tab[1, "Pr(>F)"])
    if (f == "group")
      for (nm in names(pt$pairwise$permuted))
        add("betadisper_pairwise",
            nm,
            nrow(md),
            NA,
            pt$pairwise$permuted[[nm]])
  }
  # (d) Pairwise PERMANOVA between the sex_toxicity groups
  if (nlevels(md$group) > 2)
    for (pr in combn(levels(md$group), 2, simplify = FALSE)) {
      idx <- rownames(md)[md$group %in% pr]
      a <- tidy_adonis(adonis2(
        as.dist(dm[idx, idx]) ~ group,
        data = droplevels(md[idx, ]),
        permutations = NPERM
      ))
      add("PERMANOVA_pairwise",
          paste(pr, collapse = " vs "),
          length(idx),
          a$effect,
          a$p)
    }
  bind_rows(res)
}

# ---- 5. Run everything, adjust p-values, save ---------------------------
results <- bind_rows(lapply(names(strata), function(s)
  bind_rows(lapply(names(dists), function(m)
    run_tests(dists[[m]], droplevels(meta[strata[[s]] %in% TRUE, ]), s, m))))) %>%
  group_by(test) %>%                                   # BH within each test family
  mutate(p_adj_BH = p.adjust(p, method = "BH")) %>%
  ungroup()

print(results, n = Inf)
write.csv(results,
          file.path(result_folder, "unifrac_stats_all_tests.csv"),
          row.names = FALSE)

# =====================================================================
# Boxplots annotated with p-values taken from the `results` table.
# Run AFTER unifrac_stats_workflow.R (needs: results, meta, dists,
# strata, result_folder). Not run against your data.
# =====================================================================
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggpubr)
  library(vegan)
  library(glue)
})

# ---- Settings ------------------------------------------------------------
P_COL <- "p"          # "p_adj_BH" (adjusted) or "p" (raw permutation p-value)
P_LAB <- if(P_COL == "p_adj_BH"){"p(BH)"} else {"p"}

strata_lab <- c(
  T0 = "at T0",
  T2 = "at T2",
  T0_tox = "at T0 with toxicity",
  T0_noTox = "at T0 without toxicity"
)
metric_lab <- c(weighted = "Weighted", unweighted = "Unweighted")
metric_pre <- c(weighted = "w", unweighted = "uw")

cols_sex   <- c("Men" = "#9ecae1", "Women" = "#fc9272")
cols_tox   <- c("yes" = "#9ecae1", "no" = "#fc9272")
cols_group <- c(
  "Men_no" = "#deebf7",
  "Men_yes" = "#9ecae1",
  "Women_no" = "#fee0d2",
  "Women_yes" = "#fc9272"
)

# ---- Same theme as the original code --------------------------------------
theme_ms <- theme_minimal() +
  theme(
    plot.title   = element_text(
      face = "bold",
      size = 20,
      margin = margin(b = 15)
    ),
    axis.text.x  = element_text(
      color = "black",
      size = 16,
      margin = margin(t = 5)
    ),
    axis.text.y  = element_text(
      color = "black",
      size = 16,
      margin = margin(r = 5)
    ),
    axis.title.x = element_text(
      color = "black",
      size = 18,
      margin = margin(t = 10)
    ),
    axis.title.y = element_text(
      color = "black",
      size = 18,
      margin = margin(r = 10)
    ),
    strip.text   = element_text(color = "black", size = 16),
    plot.margin  = margin(20, 20, 20, 20)
  )

# ---- Helpers ---------------------------------------------------------------
# Distances to centroid, recomputed per stratum with the SAME filtering and the
# SAME grouping factor as the betadisper test stored in `results`.
bd_df <- function(s, m, f) {
  md   <- meta[strata[[s]] %in% TRUE, ]
  keep <- names(which(table(md$group) >= 3))
  md   <- droplevels(md[md$group %in% keep, ])
  d    <- as.dist(as.matrix(dists[[m]])[rownames(md), rownames(md)])
  bd   <- betadisper(d, md[[f]])
  data.frame(distance = as.numeric(bd$distances),
             md[, c("sex", "toxicity", "group")],
             row.names = NULL)
}

# p-value lookup in the results table (pairwise terms may be stored as A-B or B-A)
get_p <- function(s, m, tst, trm) {
  r <- results[results$subset == s & results$metric == m &
                 results$test == tst & results$term %in% trm, ]
  if (nrow(r) == 0)
    NA_real_
  else
    r[[P_COL]][1]
}

p_label <- function(p) {
  stars <- as.character(cut(p, c(-Inf, 0.001, 0.01, 0.05, Inf), c("***", "**", "*", "ns")))
  paste0(P_LAB, ifelse(p < 0.001, " < 0.001", paste0(" = ", signif(p, 2))), " ", stars)
}

box_plot <- function(df,
                     xvar,
                     fillvar,
                     fills,
                     title,
                     ann,
                     facet = NULL,
                     xlab = "") {
  p <- ggplot(df, aes(x = .data[[xvar]], y = distance, fill = .data[[fillvar]])) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(
      width = 0.15,
      size = 2.5,
      alpha = 1,
      shape = 21,
      color = "black"
    )
  if (!is.null(facet))
    p <- p + facet_wrap(as.formula(paste("~", facet)), nrow = 1)
  ann <- ann[!is.na(ann$p), ]
  if (nrow(ann) > 0) {
    ann$label      <- p_label(ann$p)
    ann$y.position <- max(df$distance) + 0.08 * diff(range(df$distance))
    p <- p + stat_pvalue_manual(
      ann,
      label = "label",
      xmin = "group1",
      xmax = "group2",
      y.position = "y.position",
      size = 6,
      tip.length = 0.01
    )
  }
  p + scale_fill_manual(values = fills) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
    guides(fill = "none") +
    labs(x = xlab, y = "Distance to centroid", title = title) +
    theme_ms
}

make_plot <- function(s, m, kind) {
  ttl <- function(txt)
    paste(metric_lab[[m]], "UniFrac", txt, strata_lab[[s]])
  if (kind == "sex") {
    df <- bd_df(s, m, "sex")
    if (nlevels(df$sex) < 2)
      return(NULL)
    ann <- data.frame(
      group1 = "Men",
      group2 = "Women",
      p = get_p(s, m, "betadisper", "sex")
    )
    box_plot(df, "sex", "sex", cols_sex, ttl("dispersion by sex"), ann)
  } else if (kind == "toxicity") {
    df <- bd_df(s, m, "toxicity")
    if (nlevels(df$toxicity) < 2)
      return(NULL)
    df$toxicity <- factor(df$toxicity, levels = c("no", "yes"))
    ann <- data.frame(
      group1 = "no",
      group2 = "yes",
      p = get_p(s, m, "betadisper", "toxicity")
    )
    box_plot(df,
             "toxicity",
             "toxicity",
             cols_tox,
             ttl("dispersion by toxicity"),
             ann,
             xlab = "Toxicity")
  } else {
    # sex x toxicity grouped, facet by sex
    df <- bd_df(s, m, "group")
    if (nlevels(df$toxicity) < 2)
      return(NULL)
    ann <- data.frame(
      sex = c("Men", "Women"),
      group1 = "no",
      group2 = "yes",
      p = c(
        get_p(
          s,
          m,
          "betadisper_pairwise",
          c("Men_no-Men_yes", "Men_yes-Men_no")
        ),
        get_p(
          s,
          m,
          "betadisper_pairwise",
          c("Women_no-Women_yes", "Women_yes-Women_no")
        )
      )
    )
    box_plot(
      df,
      "toxicity",
      "group",
      cols_group,
      ttl("dispersion by toxicity within sex"),
      ann,
      facet = "sex",
      xlab = "Toxicity"
    )
  }
}

save_fig <- function(p, name, w = 10, h = 8) {
  ggsave(glue("{result_folder}{name}.pdf"),
         p,
         width = w,
         height = h)
  ggsave(
    glue("{result_folder}{name}.jpg"),
    p,
    width = w,
    height = h,
    dpi = 300
  )
}

# ---- Build, show and save every plot --------------------------------------
plots <- list()
for (m in names(dists))
  for (s in names(strata))
    for (kind in c("sex", "toxicity", "grouped")) {
      p <- make_plot(s, m, kind)
      if (is.null(p))
        next
      nm <- paste(m, s, kind, sep = "_")
      plots[[nm]] <- p
      save_fig(p, glue("{metric_pre[[m]]}_unifrac_dist_{s}-{kind}_bp"))
    }

# ---- Composite figures (objects passed explicitly to ggsave) ---------------
pick <- function(...)
  Filter(Negate(is.null), plots[c(...)])

fig_sex <- ggarrange(
  plotlist = pick(
    "weighted_T0_tox_sex",
    "unweighted_T0_tox_sex",
    "weighted_T2_sex",
    "unweighted_T2_sex"
  ),
  ncol = 2,
  nrow = 2
)
save_fig(fig_sex, "unifrac_bps", w = 18, h = 14)

fig_grouped <- ggarrange(
  plotlist = pick(
    "weighted_T0_grouped",
    "unweighted_T0_grouped",
    "weighted_T2_grouped",
    "unweighted_T2_grouped"
  ),
  ncol = 2,
  nrow = 2
)
save_fig(fig_grouped,
         "unifrac_tox_grouped",
         w = 18,
         h = 14)
