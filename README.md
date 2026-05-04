# DOCK5-HGSC-scRNA-seq

Single-cell RNA-seq analysis of DOCK5 gene function in High-Grade Serous Ovarian Carcinoma (HGSC), focusing on cell-cell communication networks in the tumor microenvironment.

## Data Source

- **GEO Accession**: [GSE300897](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE300897)
- **Samples**: 9 HGSC patients across 3 anatomical locations (Omentum, Peritoneum, Mesentery)
- **Cells**: 19,156 cells after QC filtering
- **Treatment**: All treatment-naive; response status: Sensitive vs. Refractory
- **Cell Types**: 9 subtypes — Ovarian.cancer.cell, Myeloid.cell, T.cell, B.cell, Dendritic.cell, Endothelial.cell, Fibroblast, Mast.cell, Plasma.cell

## Directory Structure

```
DOCK5-HGSC-scRNA-seq/
├── data/              # Raw data (GEO GSE300897)
├── scripts/           # Analysis pipeline (ordered)
│   ├── 01_qc_batch_correction.R    # QC + Harmony batch correction → Seurat object
│   ├── 02_annotation_embedding.R   # Embed annotations + UMAP visualization
│   ├── 03_cellchat_analysis.R      # CellChat cell-cell communication
│   ├── 04_correlation_analysis.R   # DOCK5 vs target gene Spearman correlation
│   ├── 05_cytfly_dock5_analysis.R  # Cytfly linkET analysis (DOCK5-expressed vs zero)
│   └── 06_m1_m2_polarization.R    # M1/M2 macrophage polarization analysis
├── utils/             # Helper functions (Cytfly_enhanced.R, Cytfly_simple.R)
├── figures/           # Publication-ready figures
│   ├── umap/          # UMAP dimensionality reduction plots
│   ├── cellchat/      # CellChat network and pathway plots
│   ├── correlation/   # DOCK5-gene correlation scatter plots
│   ├── cytfly/        # Cytfly linkET double-triangle visualizations
│   └── m1_m2_boxplot.pdf
└── results/           # Numerical results and analysis reports
    ├── cellchat/      # CellChat pathway summary
    ├── correlation/   # Spearman correlation statistics
    ├── cytfly/        # Mantel test results and Cytfly outputs
    └── m1_m2/         # M1/M2 polarization analysis report
```

## Methods

### 1. QC & Batch Correction (`01_qc_batch_correction.R`)
- Read UMI count matrix with `data.table::fread`
- Create Seurat object, add cell annotations
- QC filtering: remove cells with high mitochondrial percentage
- Normalize → FindVariableFeatures → ScaleData → PCA
- **Harmony** batch correction on patient/sample
- UMAP embedding and clustering

### 2. CellChat Analysis (`03_cellchat_analysis.R`)
- Cell-cell communication network across 9 cell types
- 32 signaling pathways analyzed (MIF, CXCL, CCL, SPP1, etc.)
- Global communication and pathway-specific circle plots

### 3. DOCK5 Correlation (`04_correlation_analysis.R`)
- Spearman correlation of DOCK5 expression with: CXCL8, ICAM1, CD48, CCL3, CCL4
- Key findings: DOCK5 positively correlates with CXCL8 (r=0.196) and ICAM1 (r=0.187)

### 4. Cytfly Analysis (`05_cytfly_dock5_analysis.R`)
- Split cells into DOCK5-expressed vs. DOCK5-zero groups
- Run CellChat separately on each group
- Compute cell-cell communication probability matrices
- Mantel test for differential communication patterns
- linkET double-triangle visualization

### 5. M1/M2 Polarization (`06_m1_m2_polarization.R`)
- Myeloid cell subset analysis
- M1/M2 macrophage module scoring
- Wilcoxon tests on downstream signaling genes (ARHGDIA, CDC42, PAK2, WASF2) stratified by DOCK5 expression

## Key Results

| Analysis | Key Finding |
|----------|-------------|
| CellChat | 32 signaling pathways identified across 9 cell types; CXCL and CCL are major chemokine pathways |
| DOCK5 Correlation | DOCK5 positively correlates with CXCL8 (r=0.196) and ICAM1 (r=0.187) |
| Cytfly (Mantel test) | Significant differential cell-cell communication between DOCK5-expressed and DOCK5-zero groups |
| M1/M2 Polarization | DOCK5 expression associated with differential M1/M2 macrophage marker gene expression |

## Dependencies

- R >= 4.3
- [Seurat](https://satijalab.org/seurat/) (scRNA-seq analysis)
- [harmony](https://immunogenomics.github.io/harmony/) (batch correction)
- [CellChat](https://github.com/jinworks/CellChat) (cell-cell communication)
- [Cytfly](https://github.com/Zac-lzh/Cytfly) (cytokine communication analysis)
- [linkET](https://github.com/HelixWalker/linkET) (Mantel test visualization)
- data.table, ggplot2, dplyr

## Usage

```r
# Run the full pipeline sequentially:
source("scripts/01_qc_batch_correction.R")
source("scripts/02_annotation_embedding.R")
source("scripts/03_cellchat_analysis.R")
source("scripts/04_correlation_analysis.R")
source("scripts/05_cytfly_dock5_analysis.R")
source("scripts/06_m1_m2_polarization.R")
```

> **Note**: Large Seurat objects (`.rds`, `.RData`) are excluded from this repository via `.gitignore`. The raw data can be downloaded from [GEO GSE300897](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE300897) and placed in the `data/` directory.

## Citation

If you use this analysis, please cite the original dataset:
- GEO accession: GSE300897

## License

This project is licensed under the MIT License — see [LICENSE](LICENSE) for details.
