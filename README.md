# PMC6646055 Synovial Fluid Untargeted Metabolomics (OA Stages & Sub-Phenotypes)

Reproducible R Markdown workflow (`pmc6646055_untargeted_summary.Rmd`) analyzing Carlson et al. (*Osteoarthritis and Cartilage*, 2019; `PMC6646055` / `NIHMS1529725`) untargeted synovial fluid metabolomics across **Healthy** (Outerbridge grade 0), **Early OA** (`E` / grades I-II, sub-phenotypes `E1` vs. `E2`), and **Late OA** (`L` / grades III-IV, sub-phenotypes `L1` vs. `L2`).

## Cohort Demographics & Age Context (Table 1)

Individual donor ages are not paired with sample IDs in the processed matrices (`NIHMS1529725-supplement-4.csv` and `NIHMS1529725-supplement-5.csv`). Group-level summary statistics from Table 1 (`pmc6646055_table1_cohort_demographics.csv`) are integrated as cohort context:

- **Healthy (n = 7):** 35 +/- 12.7 yrs (range 13-49, IQR 24-43), 57.14% male, BMI 24.2 +/- 6.7
- **Early OA (n = 55):** 55.5 +/- 16.0 yrs (range 26-94, IQR 46-64), 52.73% male, BMI 27.8 +/- 7.0 - split into **Phenotype E1** (n = 33, 56.5 +/- 16.0 yrs, 54.55% male) and **Phenotype E2** (n = 22, 54 +/- 16.4 yrs, 50% male)
- **Late OA (n = 14):** 68.5 +/- 15.9 yrs (range 42-90, IQR 55.5-83), 41.18% male, BMI 29.3 +/- 11.9 - split into **Phenotype L1** (n = 11, 66 +/- 16.5 yrs, 27.27% male, BMI 31.9 +/- 12.3) and **Phenotype L2** (n = 6, 78.9 +/- 12.3 yrs, 66.67% male, BMI 25.6 +/- 11.7)

![Cohort Age by Stage and Sub-Phenotype](r_outputs/pmc6646055_cohort_age_dotplot.png)

## Visual Outputs (Distributions, PCA, HCA & Lipid Headclasses)

### Log10 Intensity Distributions
![Supplement 4 Log10 Intensity Distribution](r_outputs/supp4_log10_intensity_distribution.png)
![Supplement 5 Log10 Intensity Distribution](r_outputs/supp5_log10_intensity_distribution.png)

### Unsupervised PCA With Group Ellipses
![Supplement 4 PCA (E vs. L)](r_outputs/supp4_pca_e_vs_l_circled.png)
![Supplement 5 PCA (E2 vs. L2)](r_outputs/supp5_pca_e2_vs_l2_circled.png)

### Hierarchical Clustering Dendrogram (Euclidean + Ward.D2)
![Supplement 4 HCA Dendrogram](r_outputs/supp4_hca_dendrogram_2d.png)

### Lipid Headclass Enrichment (Early OA vs. Healthy Baseline)
![Early OA vs. Healthy Lipid Headclasses](r_outputs/supp6_first_col_early_vs_healthy_bluered_600dpi.jpg)

## What the Untargeted OA Data Tells Us About Eicosanoids

In the `PMC6646055` pathway enrichment tables (`Supp Table 2`), eicosanoid pathways are the clearest lipid signal, and their direction across stages tells a coherent story:

- **Early dip relative to healthy synovial fluid:** In **Early OA (Grades I-II) vs. Healthy (Grade 0)**, *Leukotriene metabolism* (8/16 hits, FET = 0.00036), *Prostaglandin formation from arachidonate* (7/20 hits, FET = 0.010), and *Prostaglandin formation from dihomo-gamma-linolenic acid* (2/2 hits, FET = 0.017) appear in the downregulated block.
- **Rebound/elevation in Late OA over Early OA:** When comparing **Late OA (Grades III-IV) vs. Early OA (Grades I-II)**, *Leukotriene metabolism* (7/16 hits, FET = 0.0057) and *Prostaglandin formation from dihomo-gamma-linolenic acid* (2/2 hits, FET = 0.023) are enriched in the upregulated block - pointing to a shift back toward higher eicosanoid activity as joint disease advances.
- **Sub-phenotype split (L1 vs. L2):** Within Late OA, *Leukotriene metabolism* leans toward the `L1` inflammatory/redox side (FET = 0.063, gamma = 0.00037) rather than `L2` (which carries greater structural/matrix catabolism and has a higher mean donor age in Table 1).
- **Cohort age caution:** Because `Healthy` donors (35 +/- 12.7 yrs) are younger than `Early OA` (55.5 +/- 16.0 yrs) and `Late OA` (68.5 +/- 15.9 yrs), stage comparisons naturally carry an age offset alongside disease stage.

## How This Compares to the RA and OA Analysis (PMC5890938)

Both analyses are maintained in separate workflows because they examine distinct data structures and statistical summaries (`PMC6646055` evaluates `mummichog` pathway enrichment across OA stages and sub-phenotypes, whereas `PMC5890938` evaluates METLIN candidate lipid headgroups and cluster pathways across RA and OA).

From `PMC5890938_Headgroup_DotPlot_MuscleOrder_660dpi.jpg` among pre-filtered METLIN candidates (|FC| > 2, p < 0.05):

- **Shared membrane phospholipid elevation (LPC and PC):** Both RA and OA show positive median log2FC values for lysophosphatidylcholine (`LPC`) and phosphatidylcholine (`PC`), pointing to shared membrane phospholipid remodeling in inflamed/diseased synovial fluid.
- **Divergent free fatty acid (FA) direction:** Free fatty acids sit negative (< 0) in **RA vs. Healthy** (*#) but positive (> 0) in **OA vs. Healthy** (*#), indicating a split between RA and OA in how free fatty acid pools behave in this filtered candidate set.
- **Broader headgroup spread in OA:** In this plot, `Acylcarnitine (CAR)`, `LPE`, `PG`, `PS`, and `PI` appear on the **OA vs. Healthy** side with positive median log2FC values, whereas `PE` is positive in both and appears in the RA panel as well.
- **Boundary on inference:** Because `PMC5890938` plots median log2FC across pre-filtered METLIN candidates (where a single m/z can match multiple lipid names at 15 ppm) rather than raw targeted standards or full-dataset FDR, treat these headgroup patterns as hypothesis-generating candidate signals rather than final species-level proof.
