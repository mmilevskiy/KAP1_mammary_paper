# Kap1 ML DA Peak Transition Analysis

Analysis of single-cell accessibility states and WT → KO transitions for the mature luminal (ML) differentially accessible (DA) ATAC peaks (clusters DA-1 to DA-7) from the Kap1 scMultiome dataset.

## Workflow

A single R Markdown workbook, run top to bottom:

| Workbook | Description |
|---|---|
| `DA_class_transitions.Rmd` | DA cluster assignment, % cells open per cell type, clonality states, WT → KO transition classes, ML clonality Sankeys, peak size and GC content, repeat overlap, peak–gene links |

The workbook is organised into numbered sections:

| Section | Content |
|---|---|
| 0 | Setup: packages, output folders, thresholds, labels, colours and helper functions |
| 1 | Read accessibility tables and assign peaks to DA clusters |
| 2 | Peak size by DA cluster |
| 3 | % of cells with each peak open (Basal, LP, ML; WT and KO) |
| 4 | Clonality states (closed, rare, intermediate, clonal, ubiquitous) |
| 5 | Transition classes (Acquired, Co-opted, Amplified, Stable, Reduced, Extinction) |
| 6 | WT → KO ML clonality transitions (Sankey plots) |
| 7 | Peak size and GC content |
| 8 | Repeat overlap (bp-level, enrichment over genome and over all ATAC peaks) |
| 9 | Peak–gene links per DA cluster and transition class |
| 10 | Exports: tables, peak lists, BED files, Prism-ready tables |

All paths are set in the `params` block of the YAML header. All thresholds, labels and colours are defined once in Section 0.3.

## Directory structure

```
<repository>/
├── DA_class_transitions.Rmd
└── data/
    ├── MM_ATAC_nCellsExpr_WT.csv
    ├── MM_ATAC_nCellsExpr_KO.csv
    ├── DA_clusters/
    │   ├── DA-1.bed
    │   ├── ...
    │   └── DA-7.bed
    ├── links/
    │   ├── WT_links.bed
    │   └── KO_links.bed
    └── Repeats_mm10_sorted.bed   # not included; download as described below
```

All input data are included except the RepeatMasker annotation (~200 MB), which exceeds GitHub's file size limit.

## Inputs

| File | Description |
|---|---|
| `MM_ATAC_nCellsExpr_WT.csv`, `MM_ATAC_nCellsExpr_KO.csv` | One row per ATAC peak (`peak` = `chr-start-end`), with `Basal_percentCellsExpr`, `LP_percentCellsExpr` and `ML_percentCellsExpr` (% of cells with the peak open, 0–100) |
| `DA_clusters/DA-1.bed` … `DA-7.bed` | ML differentially accessible peak clusters DA-1 to DA-7 |
| `links/WT_links.bed`, `links/KO_links.bed` | Signac `LinkPeaks` peak–gene links per genotype. Must contain a `peak` column |
| `Repeats_mm10_sorted.bed` | RepeatMasker mm10 annotation: `chr, start, end, strand, class, family` (see below) |

Genome build is **mm10** throughout.

### RepeatMasker annotation

Repeats are the [RepeatMasker](https://www.repeatmasker.org) annotation of mm10, distributed by UCSC as the `rmsk` table. Download and convert to the BED format used here (`chr, start, end, strand, repeat class, repeat family`):

```bash
wget https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/rmsk.txt.gz
gzip -cd rmsk.txt.gz \
  | awk 'BEGIN{OFS="\t"} {print $6, $7, $8, $10, $12, $13}' \
  | sort -k1,1 -k2,2n > data/Repeats_mm10_sorted.bed
```

## Running the analysis

Install the required packages:

```r
install.packages(c("data.table", "ggplot2", "ggalluvial", "ggExtra", "rmarkdown"))
BiocManager::install(c("GenomicRanges", "IRanges", "Biostrings", "BSgenome.Mmusculus.UCSC.mm10"))
```

From the repository root:

```r
setwd("path/to/this/repository")
rmarkdown::render("DA_class_transitions.Rmd")
```

Alternatively, open `DA_class_transitions.Rmd` in RStudio and click **Knit**.

## Outputs

All outputs are written to `results/` (created on first run):

```
results/
├── tables/       # Annotated peak tables, summary statistics, repeat and link summaries
├── prism/        # Prism-ready source data tables
├── peak_lists/   # One peak list per transition class
└── bed/
    ├── DA_cluster/
    ├── transition_class/
    ├── clonality_WT_ML/
    └── clonality_KO_ML/
```

The master per-peak table, with all clonality states, transition flags and final class labels, is `tables/DA_peaks_transition_classes.csv`. An `.rds` copy is saved alongside it.
