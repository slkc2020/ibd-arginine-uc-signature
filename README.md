# Arginine Metabolic Network Signature in Ulcerative Colitis

Analysis code for: **"Directional Transcriptional Reprogramming of the Arginine Metabolic Network in Ulcerative Colitis Defines a Five-Gene Mucosal Signature Tracking Disease Activity"**

## Data sources

All expression data are public (Gene Expression Omnibus):

| Dataset | Platform | Use |
|---|---|---|
| GSE87466 | GPL13158 | Training (PURSUIT program) |
| GSE75214 | GPL6244 | External validation, three-state activity |
| GSE47908 | GPL570 | External validation |
| GSE224758 | Illumina RNA-seq | External validation (n = 22) |
| GSE116222 | 10x scRNA | Single-cell cross-state comparisons |
| GSE16879 | GPL570 | Infliximab paired biopsies (Arijs et al., Gut 2009) |
| GSE23597 | GPL570 | Infliximab W0/W8/W30 trajectories (Toedter et al., AJG 2011) |
| GSE92415 | GPL13158 | Golimumab PURSUIT-SC trial, continuous Mayo scores |
| GSE111889 (iHMP) | RNA-seq | Host layer, paired 16S from IBDMDB portal |

Platform annotations: GPL6244, GPL570, GPL13158 (GEO).

## Scripts (run order)

1. `boost_gse92415.R` — GSE92415 fixed-score analyses: continuous Mayo correlation, 65 paired W0/W6 trajectories, healthy-vs-UC AUC, permutation control. Also reproduces the GSE75214 three-state positive control (subset-internal z-scaling: control −2.61 / inactive −1.65 / active +0.90).
2. `boost_longitudinal.R` — GSE16879 (24 UC pairs, before/after infliximab) and GSE23597 (W0/W8/W30 trios) fixed-score longitudinal analyses.
3. `boost_tier2.R` — CD direction concordance (GSE16879), GSE92415 permutation control, single-gene longitudinal decomposition.
4. `boost_fix_recalc.R` — Treatment-arm × response four-cell stratification (golimumab/placebo × responder/non-responder), three-state SD/rho re-derivation, GSE16879 baseline AUC.
5. `boost_fix_singlegene.R` — Single-gene decomposition in golimumab responders (n = 24) and all responders (n = 32).
6. `boost_figs_longitudinal_v3.R` — Figure 9 (continuous Mayo scatter; four-cell paired trajectories; GSE16879 pairs; GSE23597 trios).
7. `boost_fig1_design_v4.R` — Figure 1 (study design).

## Fixed-score definition

Per cohort, each hub gene is z-scored across the analysis sample set after multi-probe mean aggregation; score = mean z(ASS1, NOS2, SMOX) − mean z(OTC, PADI2). No regression weights are fitted in any evaluation cohort.

## Result tables

- `gse92415_scores.csv` — per-sample scores and clinical annotations (GSE92415)
- `gse92415_paired_delta.csv` — 65 paired W0/W6 deltas by arm and response
- `gse16879_paired_delta.csv` — 24 paired before/after deltas (GSE16879)
- `gse23597_trajectory.csv` — 22 complete trios (GSE23597)
- `Table_S4_v4.csv` — treatment-response analyses (Table S4)

Environment: R 4.4.2 (limma, pROC, ggplot2, patchwork).
