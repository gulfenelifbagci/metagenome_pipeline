# =============================================================================
#  Metagenome visualization: MetaPhlAn 4 (taxonomy) + HUMAnN 3 (function)
# =============================================================================
#
#  HOW TO USE THIS FILE
#  - Open it in RStudio.
#  - Run it ONE SECTION AT A TIME: select the lines and press Cmd+Enter.
#  - After each section, look at what was created (Environment panel, Plots
#    panel, or the printed output) before moving on.
#  - Lines starting with # are explanations. R ignores them.
#
#  FILES THIS SCRIPT EXPECTS (in ~/metagenome_results)
#    metaphlan/merged_species_table.txt            MetaPhlAn, species only (%)
#    metaphlan/merged_abundance_table.txt          MetaPhlAn, all levels (%)
#    metadata.csv                                  one row per person (Section 2)
#    humann/pathabundance_relab_unstratified.tsv   HUMAnN pathways (Section 7)
#
#  Plots are saved into ~/metagenome_results/figures/
# =============================================================================


# -----------------------------------------------------------------------------
# SECTION 0. Packages and working folder
# -----------------------------------------------------------------------------
# A "package" is a set of extra R functions written by other people.
#   tidyverse : reading, reshaping and plotting data (includes ggplot2, dplyr, tidyr)
#   vegan     : the standard ecology package (diversity indices, Bray-Curtis, PERMANOVA)
#   pheatmap  : simple, good-looking heatmaps
#
# install.packages() downloads a package. It's needed only ONCE per computer,
# so remove the # in front of the next line, run it once, then put the # back.
# install.packages(c("tidyverse", "vegan", "pheatmap"))

# library() loads an installed package. This is needed EVERY time you open R.
library(tidyverse)
library(vegan)
library(pheatmap)

# setwd = "set working directory": the folder R reads files from and saves files to.
setwd("~/metagenome_results")
dir.create("figures", showWarnings = FALSE)   # folder for the plots


# -----------------------------------------------------------------------------
# SECTION 1. Read the MetaPhlAn species table
# -----------------------------------------------------------------------------
# read.delim() reads a tab-separated text file into a "data frame" (a table).
#   row.names = 1      -> use the first column (species names) as row names
#   check.names = FALSE -> keep the sample names exactly as they are
species <- read.delim("metaphlan/merged_species_table.txt", row.names = 1, check.names = FALSE)

# Make the species names nicer: "s__Bacteroides_uniformis" -> "Bacteroides uniformis"
rownames(species) <- gsub("_", " ", sub("^s__", "", rownames(species)))

# LOOK at what you loaded. Always do this after reading a file.
dim(species)          # number of rows (species) and columns (samples)
species[1:5, 1:4]     # top-left corner of the table
colSums(species)      # sum of each sample. QUESTION: what should these be, and why?


# -----------------------------------------------------------------------------
# SECTION 2. Sample information (metadata)
# -----------------------------------------------------------------------------
# The abundance table knows nothing about the people. That information is in
# metadata.csv: one row per person (S6, S7, ...), with the columns
#   sample_id : the person, exactly as in the table columns
#   biosample : the ENA sample accession (optional)
#   group     : the group to compare. This study has 15 healthy adults and no
#               comparison groups, so group = "Healthy" for everyone.
# Metadata must come from the study (paper, ENA), never from the results.
meta <- read.csv("metadata.csv")

# CHECK that the sample names match. This must print TRUE.
all(colnames(species) %in% meta$sample_id)

# Put the metadata rows in the same order as the table's columns.
meta <- meta[match(colnames(species), meta$sample_id), ]

# Order of the people in every plot: by number, as in samples.txt on TRUBA.
# The tables themselves list the people in text order (S13 before S6); the
# plots use this order instead. factor(..., levels = sample_order) tells ggplot
# the order, and [ , sample_order] puts heatmap columns in this order.
sample_order <- c("S6","S7","S13","S20","S23","S25","S27","S28","S34","S36","S44","S51","S61","S65","S72")
all(sample_order %in% colnames(species))   # must be TRUE


# -----------------------------------------------------------------------------
# SECTION 3. Stacked bar plots (community composition)
# -----------------------------------------------------------------------------
# ggplot2 wants data in "long" format: one row per (sample, taxon, value).
# Our table is "wide" (taxa in rows, samples in columns), so we reshape it.
#
#   WIDE:  species | S6 | S7              LONG:  species | sample_id | abundance
#          A       | 10 | 20                     A       | S6        | 10
#                                                A       | S7        | 20
#
# The pipe %>% means "take the result on the left and give it to the next function".

# --- 3a. Phylum level -------------------------------------------------------
# The full table has every level (kingdom ... strain) in one file.
# comment.char = "#" skips the first line (#mpa_vJun23...), the database version.
all_levels <- read.delim("metaphlan/merged_abundance_table.txt", comment.char = "#",
                         row.names = 1, check.names = FALSE)

# A phylum row contains "p__" but NOT "c__" (otherwise it would be a class or lower).
is_phylum <- grepl("p__", rownames(all_levels)) & !grepl("c__", rownames(all_levels))
phylum <- all_levels[is_phylum, ]
rownames(phylum) <- sub(".*p__", "", rownames(phylum))   # keep only the phylum name
phylum

phylum_long <- phylum %>%
  rownames_to_column("phylum") %>%                         # row names -> a real column
  pivot_longer(-phylum, names_to = "sample_id", values_to = "abundance") %>%
  left_join(meta, by = "sample_id") %>%                    # add group info to each row
  mutate(sample_id = factor(sample_id, levels = sample_order))  # S6, S7, S13 ... on the x axis

p_phylum <- ggplot(phylum_long, aes(x = sample_id, y = abundance, fill = phylum)) +
  geom_col() +                                             # bars, stacked automatically
  facet_grid(~ group, scales = "free_x", space = "free_x") + # one panel per group
  scale_fill_brewer(palette = "Paired") +
  labs(x = NULL, y = "Relative abundance (%)", fill = "Phylum") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
p_phylum
ggsave("figures/01_phylum_barplot.pdf", p_phylum, width = 10, height = 5)

# --- 3b. Top 10 species + "Other" ------------------------------------------
# There are hundreds of species, which is too many colours to read. We keep
# the 10 with the highest MEAN abundance across samples and add up the rest
# as "Other".
top_n <- 10
top_species <- names(sort(rowMeans(species), decreasing = TRUE))[1:top_n]
top_species

species_long <- species %>%
  rownames_to_column("species") %>%
  pivot_longer(-species, names_to = "sample_id", values_to = "abundance") %>%
  left_join(meta, by = "sample_id")

species_top_long <- species_long %>%
  mutate(species = ifelse(species %in% top_species, species, "Other")) %>%
  group_by(sample_id, group, species) %>%                  # add up all the "Other"s
  summarise(abundance = sum(abundance), .groups = "drop") %>%
  mutate(species = factor(species, levels = c(top_species, "Other")),  # legend order
         sample_id = factor(sample_id, levels = sample_order))         # x axis order

p_species <- ggplot(species_top_long, aes(x = sample_id, y = abundance, fill = species)) +
  geom_col() +
  facet_grid(~ group, scales = "free_x", space = "free_x") +
  scale_fill_brewer(palette = "Paired") +
  labs(x = NULL, y = "Relative abundance (%)", fill = "Species") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        legend.text = element_text(face = "italic"))
p_species
ggsave("figures/02_species_barplot.pdf", p_species, width = 11, height = 5)
# TRY: change top_n to 15, or use "genus" instead (rows with g__ but not s__).


# -----------------------------------------------------------------------------
# SECTION 4. Alpha diversity: diversity WITHIN each sample
# -----------------------------------------------------------------------------
#   Richness = how many species are present (abundance > 0).
#   Shannon  = combines richness AND evenness. A sample with 50 species of equal
#              abundance has a higher Shannon index than one with 50 species
#              where 1 species makes up 90%.
#
# vegan expects SAMPLES IN ROWS, so we transpose the table with t().
alpha <- data.frame(
  sample_id = colnames(species),
  richness  = colSums(species > 0),
  shannon   = diversity(t(species), index = "shannon")
) %>%
  left_join(meta, by = "sample_id") %>%
  mutate(sample_id = factor(sample_id, levels = sample_order)) %>%
  arrange(sample_id)                               # print the table in S6 ... S72 order
alpha

alpha_long <- alpha %>%
  pivot_longer(c(richness, shannon), names_to = "metric", values_to = "value")

p_alpha <- ggplot(alpha_long, aes(x = group, y = value, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.4) +  # the box: median and quartiles
  geom_jitter(width = 0.1, size = 2) +             # the dots: each individual sample
  facet_wrap(~ metric, scales = "free_y") +        # one panel per metric, own y-axis
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(legend.position = "none")
p_alpha
ggsave("figures/03_alpha_diversity.pdf", p_alpha, width = 7, height = 4)
# NOTE: MetaPhlAn richness depends on sequencing depth. Deeper samples detect
# more rare species. Keep this in mind when comparing samples.

# --- 4b. The same values for each person (S6 ... S72) ---------------------------
# With one group the box plot shows all people together; this plot shows each one.
p_alpha_person <- ggplot(alpha_long, aes(x = sample_id, y = value)) +
  geom_col(fill = "rosybrown2") +
  facet_wrap(~ metric, ncol = 1, scales = "free_y") +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
p_alpha_person
ggsave("figures/03b_alpha_per_person.pdf", p_alpha_person, width = 7, height = 5)


# -----------------------------------------------------------------------------
# SECTION 5. Beta diversity: how DIFFERENT the samples are from each other
# -----------------------------------------------------------------------------
# Bray-Curtis dissimilarity compares two samples' compositions:
#   0 = identical composition,  1 = no species in common.
# vegdist() calculates it for every pair of samples: a "distance matrix".
bray <- vegdist(t(species), method = "bray")
round(as.matrix(bray)[1:5, 1:5], 2)    # look at a corner of the matrix

# PCoA (Principal Coordinates Analysis) turns that distance matrix into a
# 2-D map: samples that are similar end up close together.
# Each axis explains a % of the total variation. Always report it on the axes.
pcoa <- cmdscale(bray, k = 2, eig = TRUE)
var_expl <- round(100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0]), 1)
var_expl

pcoa_df <- data.frame(sample_id = rownames(pcoa$points),
                      PC1 = pcoa$points[, 1],
                      PC2 = pcoa$points[, 2]) %>%
  left_join(meta, by = "sample_id")

p_pcoa <- ggplot(pcoa_df, aes(x = PC1, y = PC2, colour = group)) +
  geom_point(size = 3) +
  geom_text(aes(label = sample_id), size = 2.5, vjust = -1, show.legend = FALSE) +
  labs(x = paste0("PCoA1 (", var_expl[1], "%)"),
       y = paste0("PCoA2 (", var_expl[2], "%)"),
       colour = "Group", title = "Bray-Curtis PCoA (species)") +
  theme_bw()
p_pcoa
ggsave("figures/04_pcoa_bray.pdf", p_pcoa, width = 7, height = 5)
# QUESTION: which people are close together, and which are far from the rest?
# Compare with the bar plots: what makes the distant ones different?

# --- 5b. (Statistics, optional) PERMANOVA ------------------------------------
# Tests whether the groups differ in composition more than expected by chance.
# R2 = fraction of variation explained by group; Pr(>F) = p-value.
# This study has only one group (Healthy), so there is nothing to test: skip it.
# Kept for studies with groups:
# adonis2(bray ~ group, data = meta, permutations = 999)


# -----------------------------------------------------------------------------
# SECTION 6. Heatmap of the top 20 species
# -----------------------------------------------------------------------------
# Abundances range from 0.01% to 60%, so on a normal scale only the few biggest
# species would show colour. log10 spreads them out.
# log10(0) is impossible (minus infinity), so we add a tiny "pseudocount" (0.01).
top20 <- names(sort(rowMeans(species), decreasing = TRUE))[1:20]
species_mat <- log10(species[top20, sample_order] + 0.01)   # columns in S6 ... S72 order

# Coloured bar above the heatmap showing each sample's group.
ann <- data.frame(group = meta$group, row.names = meta$sample_id)

pheatmap(species_mat,
         cluster_cols = FALSE,          # keep S6 ... S72; TRUE = group similar people instead
         annotation_col = ann,
         main = "Top 20 species (log10 %)",
         filename = "figures/05_species_heatmap.pdf", width = 10, height = 7)
# The tree on the side is "clustering": rows with similar patterns are placed
# next to each other. The columns keep the S6 ... S72 order (cluster_cols = FALSE).
# TIP: remove the 'filename = ...' argument to see the plot in RStudio instead.


# -----------------------------------------------------------------------------
# SECTION 7. HUMAnN: metabolic pathways
# -----------------------------------------------------------------------------
# We use the UNSTRATIFIED, relative-abundance table:
#   unstratified = one row per pathway, summed over all species
#                  (the stratified rows "pathway|species" say WHICH species contribute)
#   relab        = each sample sums to 1 (comparable between samples)
path <- read.delim("humann/pathabundance_relab_unstratified.tsv",
                   row.names = 1, check.names = FALSE)

# HUMAnN names columns "S6_Abundance". Strip the ending.
colnames(path) <- sub("_Abundance.*$", "", colnames(path))
all(colnames(path) %in% meta$sample_id)        # must be TRUE

# Two special rows are not real pathways:
#   UNMAPPED     = reads that matched no gene at all
#   UNINTEGRATED = genes found, but not part of any complete pathway
# Look at them first. They're useful quality information.
path[c("UNMAPPED", "UNINTEGRATED"), ]
path <- path[!rownames(path) %in% c("UNMAPPED", "UNINTEGRATED"), ]
dim(path)

# Heatmap of the 25 most abundant pathways.
# scale = "row" converts each row to a z-score: it shows where a pathway is
# HIGHER or LOWER than its own average, instead of absolute amounts.
top_paths <- names(sort(rowMeans(path), decreasing = TRUE))[1:25]
path_mat <- path[top_paths, sample_order]                 # columns in S6 ... S72 order
rownames(path_mat) <- substr(rownames(path_mat), 1, 70)   # shorten long names

pheatmap(path_mat,
         scale = "row",
         cluster_cols = FALSE,          # keep S6 ... S72; TRUE = group similar people instead
         annotation_col = ann,
         main = "Top 25 MetaCyc pathways (row z-score)",
         filename = "figures/06_pathway_heatmap.pdf", width = 12, height = 8)

# EXERCISE: make a Bray-Curtis PCoA of the PATHWAYS by copying Section 5 and
# replacing 'species' with 'path'. Do samples cluster the same way by function
# as by taxonomy?


# =============================================================================
#  Part B visualization: MAGs (quality, taxonomy, ARGs) + contig-level ARGs
# =============================================================================
#
#  HOW TO USE THIS FILE
#  - Open it in RStudio.
#  - Run it ONE SECTION AT A TIME: select the lines and press Cmd+Enter.
#  - After each section, look at what was created (Environment panel, Plots
#    panel, or the printed output) before moving on.
#  - Lines starting with # are explanations. R ignores them.
#
#  FILES THIS SCRIPT EXPECTS (in ~/metagenome_results/assembly_based, copied from TRUBA)
#    mag_master_catalog.tsv     one row per MAG: tier, CheckM2, GTDB-Tk, AMRFinderPlus summary
#    all_amrfinder.tsv          every AMRFinderPlus hit in the 93 MAGs
#    all_card_hits_linked.tsv   every CARD hit on the contigs of the 15 people + location
#
#  Plots are saved into ~/metagenome_results/figures/ (numbers 07-13, after the
#  Part A plots 01-06).
# =============================================================================


# -----------------------------------------------------------------------------
# SECTION 0. Packages, working folder, the 15 people
# -----------------------------------------------------------------------------
library(tidyverse)
library(pheatmap)

setwd("~/metagenome_results")
dir.create("figures", showWarnings = FALSE)

# Sequencing depth = size of each person's R1 file of dehosted reads (GB), from
# "ls -lh" on TRUBA. Not a perfect measure (it is file size, not read count), but
# good enough to see whether people with more data gave more MAGs (Section 3).
depth <- tibble(
  Sample = c("S6","S20","S13","S25","S23","S7","S27","S44","S28","S51","S72","S34","S65","S61","S36"),
  R1_GB  = c(1.20, 1.17, 1.07, 0.77, 0.57, 0.49, 0.45, 0.39, 0.21, 0.19, 0.19, 0.13, 0.11, 0.09, 0.06)
)

# Order of the people on every x axis below: by number, as in samples.txt.
# factor() with "levels" tells ggplot the order; without it, R sorts names as
# text (S13 before S6).
person_order <- c("S6","S7","S13","S20","S23","S25","S27","S28","S34","S36","S44","S51","S61","S65","S72")


# -----------------------------------------------------------------------------
# SECTION 1. Read the tables and look at them
# -----------------------------------------------------------------------------
# check.names = FALSE keeps column names like "% Identity to reference" as they are.
mags <- read.delim("assembly_based/mag_master_catalog.tsv", check.names = FALSE)
amr  <- read.delim("assembly_based/all_amrfinder.tsv",      check.names = FALSE)
card <- read.delim("assembly_based/all_card_hits_linked.tsv", check.names = FALSE)

dim(mags)      # expected: 93 rows (MAGs), 21 columns
dim(amr)       # one row per AMRFinderPlus hit (AMR + STRESS + VIRULENCE)
dim(card)      # expected: 1288 rows (CARD hits)
head(mags[, c("MAG_ID", "Sample", "Tier", "Completeness", "Contamination", "Genus", "n_AMR")])

table(mags$Tier)            # QUESTION: do these match the CheckM2 step (55 HQ, 38 MQ)?
table(card$Location)        # in_MAG / unbinned_2kb / short_contig


# -----------------------------------------------------------------------------
# SECTION 2. MAG quality: completeness vs contamination
# -----------------------------------------------------------------------------
# Each point is one MAG. The dashed lines are the cutoffs we used:
#   HQ: completeness >= 90 and contamination <= 5
#   MQ: completeness >= 50 and contamination < 10
p_quality <- ggplot(mags, aes(x = Completeness, y = Contamination, colour = Tier)) +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_vline(xintercept = c(50, 90), linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = c(5, 10),  linetype = "dashed", colour = "grey50") +
  scale_colour_manual(values = c(HQ = "#1b7837", MQ = "#e08214")) +
  labs(x = "Completeness (%)", y = "Contamination (%)", colour = "Tier",
       title = "Quality of the 93 MAGs (CheckM2)") +
  theme_bw()
p_quality
ggsave("figures/07_mag_quality.pdf", p_quality, width = 6, height = 4.5)
# QUESTION: where do most MAGs sit? Are there MQ MAGs that are complete but
# slightly too contaminated for HQ?


# -----------------------------------------------------------------------------
# SECTION 3. MAGs per person, sorted by sequencing depth
# -----------------------------------------------------------------------------
# count() counts rows per Sample and Tier. complete() adds the people with no
# MAGs (S36, S61) as 0, so they still appear on the plot.
mags_per_person <- mags %>%
  count(Sample, Tier) %>%
  complete(Sample = person_order, Tier, fill = list(n = 0)) %>%
  mutate(Sample = factor(Sample, levels = person_order))

p_per_person <- ggplot(mags_per_person, aes(x = Sample, y = n, fill = Tier)) +
  geom_col() +
  scale_fill_manual(values = c(HQ = "#1b7837", MQ = "#e08214")) +
  labs(x = "Person", y = "Number of MAGs", fill = "Tier") +
  theme_bw()
p_per_person
ggsave("figures/08_mags_per_person.pdf", p_per_person, width = 7, height = 4)

# The same idea as numbers: MAGs vs data per person.
# cor(..., method = "spearman") = rank correlation (does more data go with more MAGs?)
mag_totals <- mags %>% count(Sample, name = "MAGs") %>%
  right_join(depth, by = "Sample") %>%
  mutate(MAGs = replace_na(MAGs, 0))
mag_totals
cor(mag_totals$R1_GB, mag_totals$MAGs, method = "spearman")


# -----------------------------------------------------------------------------
# SECTION 4. MAG taxonomy: phyla and genera
# -----------------------------------------------------------------------------
# --- 4a. MAGs per phylum, split by tier ---------------------------------------
# fct_infreq() orders the phyla from most to least MAGs; fct_rev() flips it so
# the largest bar is on top after coord_flip().
p_phylum <- ggplot(mags, aes(x = fct_rev(fct_infreq(Phylum)), fill = Tier)) +
  geom_bar() +
  coord_flip() +                                   # horizontal bars: long names stay readable
  scale_fill_manual(values = c(HQ = "#1b7837", MQ = "#e08214")) +
  labs(x = NULL, y = "Number of MAGs", fill = "Tier", title = "MAGs per phylum (GTDB R232)") +
  theme_bw()
p_phylum
ggsave("figures/09_mag_phyla.pdf", p_phylum, width = 6, height = 4)

# --- 4b. Which phyla were recovered from which person -------------------------
phylum_person <- mags %>%
  count(Sample, Phylum) %>%
  mutate(Sample = factor(Sample, levels = person_order))

p_phylum_person <- ggplot(phylum_person, aes(x = Sample, y = n, fill = Phylum)) +
  geom_col() +
  scale_x_discrete(drop = FALSE) +                 # keep S36 and S61 on the axis (no MAGs)
  scale_fill_brewer(palette = "Set2") +
  labs(x = "Person", y = "Number of MAGs", fill = "Phylum") +
  theme_bw()
p_phylum_person
ggsave("figures/10_mag_phyla_per_person.pdf", p_phylum_person, width = 8, height = 4.5)

# --- 4c. The 15 most frequent genera (as a table) ----------------------------
mags %>% count(Genus, Phylum, sort = TRUE) %>% head(15)

# The two MAGs without a GTDB species (possible new species)
mags %>% filter(Novel_species == "yes") %>%
  select(MAG_ID, Sample, Tier, Completeness, Contamination, Species)


# -----------------------------------------------------------------------------
# SECTION 5. MAG-level ARGs (AMRFinderPlus): which genus carries which gene
# -----------------------------------------------------------------------------
# Keep only antibiotic resistance hits (Type == "AMR") and add each MAG's genus.
amr_mag <- amr %>%
  filter(Type == "AMR") %>%
  select(MAG_ID = Name, Gene = `Element symbol`, Class, Method) %>%
  left_join(mags %>% select(MAG_ID, Sample, Tier, Phylum, Genus), by = "MAG_ID")

nrow(amr_mag)                  # expected: 61 AMR hits
n_distinct(amr_mag$MAG_ID)     # expected: 45 MAGs

# How confident are the hits? (HMM = family profile only, weakest evidence)
count(amr_mag, Method, sort = TRUE)

# Matrix for the heatmap: rows = genus, columns = gene, value = number of MAGs
# of that genus carrying the gene. distinct() counts each gene once per MAG.
gene_genus <- amr_mag %>%
  distinct(MAG_ID, Genus, Gene) %>%
  count(Genus, Gene) %>%
  pivot_wider(names_from = Gene, values_from = n, values_fill = 0) %>%
  column_to_rownames("Genus") %>%
  as.matrix()
gene_genus[1:5, 1:5]

# Row labels with the number of MAGs of each genus, e.g. "Alistipes (18)"
n_mags_genus <- table(mags$Genus)
rownames(gene_genus) <- paste0(rownames(gene_genus), " (", n_mags_genus[rownames(gene_genus)], ")")

# The drug class of each gene, shown as a coloured bar above the columns
gene_class <- amr_mag %>% distinct(Gene, Class) %>%
  group_by(Gene) %>% summarise(Class = first(Class)) %>%
  column_to_rownames("Gene")

pheatmap(gene_genus,
         color = c("white", colorRampPalette(c("#fee0b6", "#b35806"))(max(gene_genus))),
         cluster_rows = TRUE, cluster_cols = TRUE,  # similar genera / genes next to each other
         annotation_col = gene_class,
         display_numbers = TRUE, number_format = "%.0f",
         fontsize_number = 7, fontsize_row = 8, fontsize_col = 8,
         main = "AMR genes in MAGs: number of MAGs per genus",
         filename = "figures/11_mag_amr_heatmap.pdf", width = 10, height = 7)
# The heatmap is written straight to the PDF (filename = ...). To see it in
# RStudio as well, run the same pheatmap(...) call without the last line.
# QUESTION: which genes are found in many MAGs of one genus (intrinsic genes)?
# Which genes appear in only one MAG (often acquired, mobile genes)?


# -----------------------------------------------------------------------------
# SECTION 6. Contig-level ARGs (CARD): where do they sit?
# -----------------------------------------------------------------------------
# Location of each hit:
#   in_MAG        in one of the 93 MAGs (we know the species)
#   unbinned_2kb  contig >= 2 kb but in no MAG (mobile elements? species without MAG?)
#   short_contig  contig < 2 kb: never entered binning
# "whole" = the hit covers >= 80 % of the CARD gene (a complete gene, not a fragment)
card <- card %>%
  mutate(Location = factor(Location, levels = c("in_MAG", "unbinned_2kb", "short_contig")),
         Sample = factor(Sample, levels = person_order))

# Two panels: all hits, and whole genes only. bind_rows() stacks the two versions.
card_panels <- bind_rows(
  card %>% mutate(Panel = "All hits"),
  card %>% filter(CARD_coverage >= 80) %>% mutate(Panel = "Whole genes (coverage >= 80 %)")
)

p_location <- ggplot(card_panels, aes(x = Sample, fill = Location)) +
  geom_bar() +
  facet_wrap(~ Panel, ncol = 1, scales = "free_y") +
  scale_x_discrete(drop = FALSE) +
  scale_fill_manual(values = c(in_MAG = "#2166ac", unbinned_2kb = "#92c5de", short_contig = "#d9d9d9"),
                    labels = c(in_MAG = "in a MAG", unbinned_2kb = "unbinned contig >= 2 kb",
                               short_contig = "contig < 2 kb")) +
  labs(x = "Person", y = "Number of CARD hits", fill = "Location") +
  theme_bw()
p_location
ggsave("figures/12_card_location.pdf", p_location, width = 8, height = 6)

# The same as a table (compare with the arg_mag_link.sh output on TRUBA)
card_panels %>% count(Panel, Location) %>% pivot_wider(names_from = Location, values_from = n)
# QUESTION: why does the picture change so much between the two panels?


# -----------------------------------------------------------------------------
# SECTION 7. Contig-level ARGs: drug classes per person (present / absent)
# -----------------------------------------------------------------------------
# Hit COUNTS depend on sequencing depth, so they are not compared between people.
# Instead we show only whether a drug class was found at all (1) or not (0).
#
# CARD gives several classes for multidrug genes ("fluoroquinolone antibiotic;
# macrolide antibiotic;..."). For a readable plot, genes with more than one
# class are grouped as "multidrug". " antibiotic" is removed from the names.
card <- card %>%
  mutate(Drug_group = if_else(str_detect(Drug_class, ";"), "multidrug",
                              str_remove(Drug_class, " antibiotic$")))
count(card, Drug_group, sort = TRUE)

class_person <- card %>%
  distinct(Sample, Drug_group) %>%                 # one row per person and class
  mutate(present = 1) %>%
  pivot_wider(names_from = Sample, values_from = present, values_fill = 0) %>%
  column_to_rownames("Drug_group") %>%
  as.matrix()
class_person <- class_person[, person_order]        # columns in depth order

pheatmap(class_person,
         color = c("white", "#762a83"), legend = FALSE,
         cluster_rows = TRUE, cluster_cols = FALSE,   # keep the S6 ... S72 order of people
         border_color = "grey80",
         fontsize_row = 8, fontsize_col = 9,
         main = "Drug classes found in each person (CARD, all contigs; purple = present)",
         filename = "figures/13_card_drug_classes.pdf", width = 8, height = 6)
# QUESTION: which drug classes are found in (almost) everyone? Do the people
# with little data simply have fewer classes?


# -----------------------------------------------------------------------------
# SECTION 8. Save the small summary tables (for the thesis text)
# -----------------------------------------------------------------------------
dir.create("assembly_based/summary", showWarnings = FALSE)
write.csv(mag_totals, "assembly_based/summary/mags_per_person.csv", row.names = FALSE)
write.csv(mags %>% count(Phylum, Tier) %>% pivot_wider(names_from = Tier, values_from = n, values_fill = 0),
          "assembly_based/summary/mags_per_phylum.csv", row.names = FALSE)
write.csv(card_panels %>% count(Panel, Location),
          "assembly_based/summary/card_location.csv", row.names = FALSE)

sessionInfo()   # R and package versions, for the methods section

