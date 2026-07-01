# =============================================================================
# DESeq2 Differential Abundance Analysis
# Gastric Cancer Microbiome Study (PRJEB26931)
# Wang et al. (2020) Front. Microbiol. 11:997
# =============================================================================
# Input:  data/feature-table.tsv  — ASV count table (exported from QIIME 2)
#         data/taxonomy.tsv       — SILVA 138 taxonomy assignments
#         data/sample-metadata.txt — sample histopathology labels
# Output: MA plots for 21 pairwise comparisons across histopathological groups
#         all_sig_taxa — union of significant ASVs used downstream in ML
# =============================================================================

library(phyloseq)
library(DESeq2)
library(tidyverse)

# -----------------------------------------------------------------------------
# 1. Load data
# -----------------------------------------------------------------------------

# Feature table (ASV counts, rows = features, cols = samples)
feature_table <- read.table(
  "data/feature-table.tsv",
  sep          = "\t",
  header       = TRUE,
  row.names    = 1,
  check.names  = FALSE,
  skip         = 1        # skip the BIOM comment line
)

# Taxonomy table
taxonomy_raw <- read.table(
  "data/taxonomy.tsv",
  sep     = "\t",
  header  = TRUE
)
taxonomy_split <- strsplit(as.character(taxonomy_raw$Taxon), ";")
taxonomy_df    <- do.call(rbind, taxonomy_split)
colnames(taxonomy_df) <- c("Kingdom", "Phylum", "Class",
                            "Order",   "Family", "Genus", "Species")
rownames(taxonomy_df) <- taxonomy_raw$Feature.ID
tax_mat <- tax_table(as.matrix(taxonomy_df))

# Sample metadata
metadata <- read.table(
  "data/sample-metadata.txt",
  sep      = "\t",
  header   = TRUE,
  row.names = 1
)

# -----------------------------------------------------------------------------
# 2. Align sample names and build phyloseq object
# -----------------------------------------------------------------------------

common_samples <- intersect(colnames(feature_table), rownames(metadata))
feature_table  <- feature_table[, common_samples, drop = FALSE]
metadata       <- metadata[common_samples, , drop = FALSE]

cat("Samples in analysis:", length(common_samples), "\n")

otu  <- otu_table(as.matrix(feature_table), taxa_are_rows = TRUE)
samp <- sample_data(metadata)
ps   <- phyloseq(otu, tax_mat, samp)

# -----------------------------------------------------------------------------
# 3. DESeq2 — model by Histopathology
# -----------------------------------------------------------------------------

# Clean factor levels so DESeq2 accepts them as valid R names
sample_data(ps)$Histopathology <- factor(sample_data(ps)$Histopathology)
levels(sample_data(ps)$Histopathology) <-
  make.names(levels(sample_data(ps)$Histopathology))

cat("Histopathology groups:\n")
print(levels(sample_data(ps)$Histopathology))

dds <- phyloseq_to_deseq2(ps, ~ Histopathology)
dds <- DESeq(dds)

# -----------------------------------------------------------------------------
# 4. Pairwise MA plots (21 comparisons)
# -----------------------------------------------------------------------------
# Each comparison contrasts two histopathological groups.
# Significant taxa (padj < 0.05) are used to build the ML feature matrix.

run_contrast <- function(dds, grp1, grp2, label) {
  res     <- results(dds, contrast = c("Histopathology", grp1, grp2))
  res_sig <- res[which(res$padj < 0.05), ]
  plotMA(res,
         main = paste("MA Plot:", label),
         ylim = c(-2, 2))
  return(rownames(res_sig))
}

# -- vs. Normal gastric mucosa ------------------------------------------------
sig1  <- run_contrast(dds, "Cardia",
                      "Normal.gastric.mucosa.",
                      "Cardia vs. Normal")

sig2  <- run_contrast(dds, "Gastric.high.grade.IN",
                      "Normal.gastric.mucosa.",
                      "Gastric High-Grade IN vs. Normal")

sig3  <- run_contrast(dds, "Gastric.low.grade.IN",
                      "Normal.gastric.mucosa.",
                      "Gastric Low-Grade IN vs. Normal")

sig4  <- run_contrast(dds,
                      "Gastric.mucosal.chronic.inflammation.accompanying.IM",
                      "Normal.gastric.mucosa.",
                      "Gastric Chronic Inflammation w/ IM vs. Normal")

sig5  <- run_contrast(dds,
                      "Gastric.mucosal.chronic.inflammation.with.no.atrophic.change.",
                      "Normal.gastric.mucosa.",
                      "Gastric w/o Atrophic Change vs. Normal")

sig6  <- run_contrast(dds, "Non.cardia",
                      "Normal.gastric.mucosa.",
                      "Non-Cardia vs. Normal")

# -- Cardia vs. other groups --------------------------------------------------
sig7  <- run_contrast(dds, "Cardia", "Gastric.high.grade.IN",
                      "Cardia vs. Gastric High-Grade IN")

sig8  <- run_contrast(dds, "Cardia", "Gastric.low.grade.IN",
                      "Cardia vs. Gastric Low-Grade IN")

sig9  <- run_contrast(dds, "Cardia",
                      "Gastric.mucosal.chronic.inflammation.accompanying.IM",
                      "Cardia vs. Gastric Chronic Inflammation w/ IM")

sig10 <- run_contrast(dds, "Cardia",
                      "Gastric.mucosal.chronic.inflammation.with.no.atrophic.change.",
                      "Cardia vs. Gastric w/o Atrophic Change")

sig11 <- run_contrast(dds, "Cardia", "Non.cardia",
                      "Cardia vs. Non-Cardia")

# -- Gastric High-Grade IN vs. other groups -----------------------------------
sig12 <- run_contrast(dds, "Gastric.high.grade.IN", "Gastric.low.grade.IN",
                      "Gastric High-Grade IN vs. Low-Grade IN")

sig13 <- run_contrast(dds, "Gastric.high.grade.IN",
                      "Gastric.mucosal.chronic.inflammation.accompanying.IM",
                      "Gastric High-Grade IN vs. Inflammation w/ IM")

sig14 <- run_contrast(dds, "Gastric.high.grade.IN",
                      "Gastric.mucosal.chronic.inflammation.with.no.atrophic.change.",
                      "Gastric High-Grade IN vs. w/o Atrophic Change")

sig15 <- run_contrast(dds, "Gastric.high.grade.IN", "Non.cardia",
                      "Gastric High-Grade IN vs. Non-Cardia")

# -- Gastric Low-Grade IN vs. other groups ------------------------------------
sig16 <- run_contrast(dds, "Gastric.low.grade.IN",
                      "Gastric.mucosal.chronic.inflammation.accompanying.IM",
                      "Gastric Low-Grade IN vs. Inflammation w/ IM")

sig17 <- run_contrast(dds, "Gastric.low.grade.IN",
                      "Gastric.mucosal.chronic.inflammation.with.no.atrophic.change.",
                      "Gastric Low-Grade IN vs. w/o Atrophic Change")

sig18 <- run_contrast(dds, "Gastric.low.grade.IN", "Non.cardia",
                      "Gastric Low-Grade IN vs. Non-Cardia")

# -- Inflammation groups vs. other groups -------------------------------------
sig19 <- run_contrast(dds,
                      "Gastric.mucosal.chronic.inflammation.accompanying.IM",
                      "Gastric.mucosal.chronic.inflammation.with.no.atrophic.change.",
                      "Gastric Inflammation w/ IM vs. w/o Atrophic Change")

sig20 <- run_contrast(dds,
                      "Gastric.mucosal.chronic.inflammation.accompanying.IM",
                      "Non.cardia",
                      "Gastric Inflammation w/ IM vs. Non-Cardia")

sig21 <- run_contrast(dds,
                      "Gastric.mucosal.chronic.inflammation.with.no.atrophic.change.",
                      "Non.cardia",
                      "Gastric w/o Atrophic Change vs. Non-Cardia")

# -----------------------------------------------------------------------------
# 5. Collect all significant taxa for ML feature matrix
# -----------------------------------------------------------------------------

all_sig_taxa <- unique(c(
  sig1,  sig2,  sig3,  sig4,  sig5,  sig6,  sig7,
  sig8,  sig9,  sig10, sig11, sig12, sig13, sig14,
  sig15, sig16, sig17, sig18, sig19, sig20, sig21
))

cat("Total significant taxa (union across all comparisons):",
    length(all_sig_taxa), "\n")

# Normalized count matrix for significant taxa only (samples × features)
count_data <- counts(dds, normalized = TRUE)
sig_counts  <- count_data[all_sig_taxa, ]

# Transpose: rows = samples, cols = ASV features
X <- t(sig_counts)
y <- sample_data(ps)$Histopathology

cat("Feature matrix dimensions:", dim(X), "\n")
cat("Class distribution:\n")
print(table(y))

# Save for use in ml_classification.R
saveRDS(list(X = X, y = y), file = "data/deseq2_features.rds")
cat("Saved feature matrix to data/deseq2_features.rds\n")
