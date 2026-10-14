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

# results folder
result_folder = "../results/unifrac/"

# data
metaphlan = fread("../data/METAPHLAN_SPECIES_OUTPUT-w_clinical_compl.tsv")
feca = fread("../data/feca_annotations.tsv")

# chocophlan
# choco = fread("../data/mpa_vJan21_CHOCOPhlAnSGB_202103_species.txt", header = FALSE)
# # Split the taxonomy string into columns
# tax_df <- choco %>%
#   separate(V2, into = c("k","p","c","o","f","g","s"), sep="\\|", fill="right") %>%
#   mutate(
#     g = ifelse(is.na(g), s, g),  # fallback if genus missing
#     tip_label = g  # we will use this as tree tip
#   ) %>%
#   dplyr::select(tip_label, k, p, c, o, f)
# 
# tax_df_unique <- tax_df %>%
#   distinct(tip_label, .keep_all = TRUE) %>%
#   mutate(tip_label = make.unique(as.character(tip_label)))  # avoid duplicate row names
# tax_df_unique <- tax_df_unique %>%
#   mutate(
#     pathString = paste(
#       "root",
#       k,
#       p,
#       c,
#       o,
#       f,
#       tip_label,
#       sep = "/"
#     )
#   )
# 
# # Create phylogenetic tree
# # Convert to Node
# tax_tree <- as.Node(tax_df_unique, pathName = "pathString")
# # Convert Node to phylo
# phylo_tree <- as.phylo(tax_tree) # Computationally heavy!!!
# saveRDS(phylo_tree, glue("{result_folder}phylo_tree.Rds"))