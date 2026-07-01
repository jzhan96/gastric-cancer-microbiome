# Gastric Cancer Microbiome Analysis

A bioinformatics and machine learning pipeline for identifying microbial signatures associated with histological stages of gastric carcinogenesis, reproducing and extending the analysis of [Wang et al. (2020)](https://doi.org/10.3389/fmicb.2020.00997).

## Background

Gastric cancer is the fifth most common cancer worldwide. Alterations in the gastric mucosal microbiome have been implicated in cancer progression, yet the microbial signatures that distinguish histopathological stages remain incompletely characterized. This project applies a hybrid QIIME 2 + R pipeline to 16S rRNA amplicon sequencing data to:

- Characterize microbial community composition across 7 histopathological groups
- Identify differentially abundant taxa between groups using DESeq2
- Classify histopathological categories from microbial features using Random Forest

## Data

- **Source**: European Nucleotide Archive, accession [PRJEB26931](https://www.ebi.ac.uk/ena/browser/view/PRJEB26931)
- **Reference**: Wang Z, et al. *Frontiers in Microbiology* 11 (2020): 997
- **Samples**: 132 gastric mucosal biopsies
- **Sequencing**: Illumina MiSeq, paired-end 2×250 bp, 16S rRNA V3-V4 region (primers 341F/805R)
- **Histopathological groups** (7 categories):
  - Normal gastric mucosa (n=30)
  - Non-atrophic chronic gastritis (n=21)
  - Gastric intestinal metaplasia (n=27)
  - Intraepithelial neoplasia — low grade (n=25)
  - Intraepithelial neoplasia — high grade
  - Cardia (n=5)
  - Non-cardia

## Repository Structure

```
gastric-cancer-microbiome/
├── pipeline/
│   └── qiime2_pipeline.sh      # QIIME 2 upstream processing (steps 1–8)
├── analysis/
│   ├── deseq2.R                # DESeq2 differential abundance analysis
│   └── ml_classification.R     # Random Forest + XGBoost classification
├── data/
│   ├── sample-metadata.txt     # Sample histopathology labels
│   ├── feature-table.tsv       # ASV count table (QIIME 2 export)
│   ├── taxonomy.tsv            # SILVA 138 taxonomy assignments
│   └── importance_score.csv    # QIIME 2 Random Forest feature importance
└── results/                    # Output directory (figures, confusion matrices)
```

## Methods

### 1. QIIME 2 Pipeline (`pipeline/qiime2_pipeline.sh`)

Raw paired-end FASTQ reads were processed in QIIME 2 (v2024.2):

| Step | Tool | Parameters |
|------|------|------------|
| Denoising | DADA2 | forward truncation 250 bp, reverse 200 bp |
| Singleton filtering | `feature-table filter-features` | min-frequency = 2 |
| Taxonomic classification | `feature-classifier classify-sklearn` | SILVA 138 |
| Rarefaction | `diversity core-metrics-phylogenetic` | depth = 9,400 |
| Diversity | Weighted & unweighted UniFrac PCoA | — |

### 2. Differential Abundance Analysis (`analysis/deseq2.R`)

- Phyloseq object constructed from the exported QIIME 2 feature table
- DESeq2 applied with `~ Histopathology` design formula
- 21 pairwise contrasts performed across all histopathological group combinations
- Significance threshold: adjusted p-value < 0.05
- Union of significant ASVs across all comparisons retained as the feature matrix for classification

### 3. Machine Learning Classification (`analysis/ml_classification.R`)

- **Feature matrix**: DESeq2-normalized counts for significant ASVs (samples × features)
- **Train/test split**: 70/30 stratified by histopathological group
- **Primary model**: Random Forest (500 trees, 10-fold cross-validation)
- **Validation**: 100-iteration bootstrap resampling on fixed test set
- **Comparison model**: Gradient Boosting (XGBoost, 100 rounds)
- **Feature selection**: Recursive Feature Elimination (RFE); accuracy plateaus at ~100 features

## Results

### Model Performance

| Model | Accuracy |
|-------|----------|
| Random Forest (10-fold CV) | 86.2% (95% CI: 75.3%–93.5%) |
| Random Forest (bootstrap mean) | 85.6% |
| Gradient Boosting (XGBoost) | 76.1% |

Random Forest achieved higher overall accuracy. XGBoost improved classification of the minority Cardia class (n=5) at the cost of overall accuracy — a trade-off driven by class imbalance rather than model failure.

### Key Findings

- *H. pylori* status is the dominant driver of beta diversity, explaining 30–40% of variance in both weighted and unweighted UniFrac PCoA
- Gastric High-Grade IN is the most distinctly classified group (near-perfect accuracy)
- Cardia is the most difficult to classify due to severe class imbalance (n=5) and microbial overlap with Non-cardia
- RFE shows a sharp accuracy gain within the first 50–100 features, with diminishing returns beyond ~100 ASVs

## Reproducing This Analysis

### Requirements

**QIIME 2 pipeline**
```bash
conda activate qiime2-amplicon-2024.2
```

**R analysis** (R ≥ 4.2)
```r
install.packages(c("tidyverse", "caret", "randomForest", "xgboost"))
BiocManager::install(c("phyloseq", "DESeq2"))
```

### Steps

```bash
# 1. Download raw reads from ENA (see pipeline script for options)
#    Accession: PRJEB26931

# 2. Run QIIME 2 pipeline
bash pipeline/qiime2_pipeline.sh

# 3. Run DESeq2 differential abundance analysis
Rscript analysis/deseq2.R

# 4. Run ML classification
Rscript analysis/ml_classification.R
```

The `data/` folder already contains the QIIME 2 exported feature table and taxonomy, so steps 3–4 can be run directly without re-running the QIIME 2 pipeline.

## Limitations

- Cardia subtype (n=5) is severely underrepresented; classification results for this group should be interpreted with caution
- 16S V3-V4 amplicon sequencing provides genus-level resolution; species-level inference is not reliable
- Results are specific to this Chinese hospital cohort and may not generalize across populations

## References

Wang Z, et al. "Changes of the gastric mucosal microbiome associated with histological stages of gastric carcinogenesis." *Frontiers in Microbiology* 11 (2020): 997.

Bolyen E, et al. "Reproducible, interactive, scalable and extensible microbiome data science using QIIME 2." *Nature Biotechnology* 37 (2019): 852–857.

Love MI, Huber W, Anders S. "Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2." *Genome Biology* 15 (2014): 550.
