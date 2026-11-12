# TEB Ki67 and PR IHC quantification

Counts Ki67- and PR-positive nuclei in mammary terminal end buds (TEBs) from brightfield DAB immunohistochemistry, then compares the proportion of positive nuclei between genotypes with the mouse as the unit of analysis.

Two steps:

1. `teb_nuclear_counts.py` detects nuclei inside Fiji TEB outlines and scores each one for DAB. It writes one row per TEB.
2. `IHC_TEB_Ki67_PR_stats.Rmd` sums counts per mouse and fits the statistical models.

## Contents

```
KAP1_TEB_IHC_quantification/
├── teb_nuclear_counts.py         # step 1: nuclear detection and DAB scoring
├── IHC_TEB_Ki67_PR_stats.Rmd     # step 2: per-mouse statistics
├── requirements.txt              # Python packages
└── data/
    ├── images/                   # not included (see below)
    ├── rois/Ki67/                # TEB outlines, Fiji ROI Manager sets, one per mouse
    ├── rois/PR/
    ├── manifest.csv              # marker, mouse, image, ROI set for each image
    ├── IHC_TEB_counts.csv        # output of step 1 (included so step 2 runs without Python)
    └── mouse_groups.csv          # mouse -> genotype
```

The images (16 RGB TIFF fields, 20×, exported from Olympus `.vsi` scans) are not included in the repository and are available on request. `manifest.csv` lists each file by name; the names keep the crop position from the original scan (`x_…_y_…_w_…_h_…`). To rerun step 1, place the images in `data/images/`. Step 2 runs from the included counts without them. ROI sets open directly in Fiji (ROI Manager → More → Open).

## Step 1: count nuclei (Python)

```bash
pip install -r requirements.txt
python teb_nuclear_counts.py data/manifest.csv data/IHC_TEB_counts.csv --qc qc
```

Requires the images in `data/images/`. This reproduces `data/IHC_TEB_counts.csv` exactly. The optional `--qc` folder gets an overlay per image showing the outline, positive nuclei (red) and negative nuclei (blue).

What the script does, inside each TEB outline:

| Step | Method | Parameters |
| --- | --- | --- |
| White balance | Each RGB channel scaled so its background equals 255 | 97th percentile per channel |
| Stain separation | Colour deconvolution into haematoxylin and DAB optical density (OD), Ruifrok and Johnston vectors (`skimage.color.rgb2hed`) | |
| Tissue mask | Total OD threshold, removing lumen and adipocytes; gives epithelial area | OD > 0.12, opening radius 3 px |
| Nuclear detection | Local maxima of band-pass-filtered total OD | Difference of Gaussians σ = 3 and 15 px; peak > 0.02; ≥ 9 px apart |
| Nuclear DAB | Mean DAB OD around each nucleus | 9 × 9 px window |
| Local background | 25th percentile of DAB OD around each nucleus | 29 × 29 px window |
| Positive call | Background-corrected DAB OD | > 0.025 (primary) |

Pixel size is 0.274 µm (20×), so 9 px ≈ 2.5 µm and 29 px ≈ 7.9 µm. Total OD is used for detection because the haematoxylin counterstain is too weak to segment on its own. The local background correction compensates for diffuse cytoplasmic DAB, which varied between sections.

Positives are also counted at five alternative cutoffs (corrected > 0.015; raw DAB OD > 0.02, 0.03, 0.045, 0.06) for the sensitivity analysis in step 2. All parameters are fixed at the top of the script.

## Step 2: statistics (R)

Open `IHC_TEB_Ki67_PR_stats.Rmd` in RStudio and knit. Requires `glmmTMB`, `emmeans`, `dplyr`, `tidyr`, `readr`, `ggplot2` and `knitr`.

- **Primary test:** positive and negative nuclei summed per mouse, beta-binomial GLM `cbind(pos, neg) ~ genotype`, reported as odds ratios (KO vs WT) with 95% CIs. Holm-adjusted across Ki67 and PR.
- **Sensitivity:** per-TEB binomial GLMM with mouse and observation-level random effects; quasibinomial GLM on per-mouse counts; the primary model refitted at all six cutoffs.
- **Density:** positive nuclei per mm² epithelium, negative binomial GLM with `offset(log(area))`, reported as rate ratios.

Exclusions are listed in the workbook and were decided from the QC overlays before genotypes were revealed:

- Mouse 1297, both markers: diffuse cytoplasmic DAB on both sections.
- Mouse 84, PR TEB 1: cut off by the field edge.

Outputs go to `results/`: per-mouse counts, model results, cutoff sensitivity, and one CSV per marker and metric formatted for GraphPad Prism.

## Software

Developed with Python 3.12 (NumPy 2.5, scikit-image 0.26, Pillow 13, roifile 2026.11) and R with glmmTMB and emmeans; the workbook ends with `sessionInfo()`.
