# NBDA-project-26

Analysis pipeline and computational framework for **Network-Based Data Analysis (NBDA)** applied to transcriptomic data from **TCGA-PRAD** (Prostate Adenocarcinoma).

The project implements an end-to-end workflow starting from raw RNA-seq count retrieval and quality control, moving through supervised and unsupervised machine learning for biomarker selection, co-expression network analysis (WGCNA) for module and hub identification, and finishing with canonical and network-based functional enrichment analyses (STRING, Cytoscape EnrichmentMap).

---

## Pipeline Overview

### 1. Exploratory Data Analysis & Preprocessing (`scripts/EDA.r`)
- Fetches TCGA-PRAD raw RNA-seq counts and clinical metadata via `recount3`.
- Performs dataset health checks (zero-inflation, missingness, distribution audits).
- Downsamples/balances cohorts while preserving class proportions (Primary Tumor vs. Solid Tissue Normal).
- Applies variance stabilizing transformation (`DESeq2::vst`) and filters for the top most variable genes.
- Conducts differential expression analysis (`DESeq2`) and PCA diagnostic profiling.

### 2. Unsupervised Learning (`scripts/UnsupLearning.r`)
- Evaluates sample structure and inherent groupings using Hierarchical Clustering (Euclidean distance, complete linkage).
- Evaluates clustering results projected onto principal component space (PCA).

### 3. Supervised Learning & Consensus DEGs (`scripts/SupLearning.r`)
- Implements a 10-fold nested cross-validation framework with inner 5-fold CV hyperparameter tuning across three classifiers:
  - **Random Forest** (`randomForest` via `caret`)
  - **Support Vector Machines** with radial basis function kernel (`kernlab` via `caret`)
  - **Regularized Generalized Linear Models** (`glmnet` via `caret`)
- Evaluates classification performance via pooled out-of-fold ROC-AUC with 95% confidence intervals (`pROC`).
- Extracts top feature importances from each model, maps directionality with `DESeq2` $\log_2\text{FC}$, and extracts a high-confidence consensus set of Differentially Expressed Genes (majority vote / intersections visualized with `ggvenn`).

### 4. Co-Expression Network Analysis & Hub Selection (`scripts/networkDEGs.r`)
- Constructs signed weighted gene co-expression networks with `WGCNA`.
- Determines the soft-thresholding power ($\beta$) for scale-free topology fit.
- Identifies co-expression modules and correlates module eigengenes (MEs) with clinical traits (Primary Tumor vs. Normal).
- Runs hypergeometric overrepresentation tests (Fisher's exact test) to identify modules significantly enriched with the machine learning consensus DEGs.
- Extracts central hub genes by jointly thresholding Module Membership ($|MM| > 0.80$) and Gene Significance ($|GS| > 0.30$).

### 5. Canonical Enrichment Analysis (`scripts/canonEA.r`)
- Maps Ensembl gene IDs to official HGNC symbols using `org.Hs.eg.db`.
- Performs over-representation analysis using `clusterProfiler` for:
  - **Gene Ontology (GO)**: Biological Process (BP), Molecular Function (MF), and Cellular Component (CC).
  - **KEGG Pathway Enrichment**.
- Visualizes significant terms with dotplots (`enrichplot`).

### 6. Network-Based Enrichment Analysis (`scripts/networkEA.r`)
- Prepares hub gene lists for protein-protein interaction (PPI) analysis in **Cytoscape** via the STRINGapp.
- Queries multiple pathway databases via `enrichR` (GO BP, GO MF, GO CC, KEGG).
- Exports reformatted enrichment results into generic input tables for **Cytoscape EnrichmentMap** network visualization and clustering.

---

## R Packages and Dependencies

### Bioconductor Packages
- **`recount3`**: Direct access and downloading of TCGA-PRAD RNA-seq expression data and metadata.
- **`DESeq2`**: Variance stabilizing transformation (VST) and differential expression analysis.
- **`edgeR`**: RNA-seq data structures and genomic analysis utilities.
- **`clusterProfiler`**: Functional enrichment analysis (GO and KEGG).
- **`org.Hs.eg.db`**: Genome-wide annotation for Human (*Homo sapiens*), ID mapping.
- **`enrichplot`**: Visualization of functional enrichment results.

### CRAN Packages
- **Machine Learning & Modeling:**
  - `caret`: Machine learning workflow, cross-validation, and hyperparameter tuning.
  - `randomForest`: Random forest classifier.
  - `kernlab`: Support vector machine implementation (`svmRadial`).
  - `glmnet`: Elastic net / lasso / ridge regularized regression models.
  - `pROC`: ROC curves, AUC computations, and confidence intervals.
  - `ClusterR`: Clustering algorithms and evaluation.
- **Network Analysis & Annotation:**
  - `WGCNA`: Weighted Gene Co-expression Network Analysis.
  - `STRINGdb`: Interaction and access tools for the STRING PPI database.
  - `enrichR`: Interface to the Enrichr pathway database API.
- **Data Manipulation & Visualization:**
  - `tidyverse` (`dplyr`, `tidyr`, `tibble`, `readr`, `purrr`): Data manipulation and wrangling.
  - `ggplot2`: Data visualization.
  - `pheatmap`: Heatmap visualizations.
  - `ggvenn`: Venn diagrams for DEG overlaps across classifiers.
  - `patchwork`: Multi-panel plot composition.

### External Software
- **[Cytoscape](https://cytoscape.org/)** (with **STRINGapp** and **EnrichmentMap** plugins) for PPI subnetwork visualization and pathway enrichment networks.

---

## Directory Structure

```
NBDA-project-26/
├── README.md
├── scripts/
│   ├── EDA.r               # Exploratory data analysis, filtering, and normalization
│   ├── UnsupLearning.r     # Hierarchical clustering and unsupervised PCA
│   ├── SupLearning.r       # Nested CV classification (RF, SVM, GLMNET) & consensus DEGs
│   ├── networkDEGs.r       # WGCNA co-expression network analysis & hub gene selection
│   ├── canonEA.r           # Over-representation analysis (GO & KEGG via clusterProfiler)
│   └── networkEA.r         # Preparation of inputs for Cytoscape (STRINGapp & EnrichmentMap)
├── results/
│   ├── plots/              # Diagnostic, EDA, ML, WGCNA, and enrichment PDF figures
│   ├── nets&maps/          # Cytoscape sessions (.cx2) and EnrichmentMap formatted files
│   ├── hub_genes.tsv       # High-confidence hub genes exported for STRINGapp
│   └── model_*_final.txt   # Final trained model summaries
└── *.rData / *.rds         # Cached intermediate datasets, models, and gene lists
```
