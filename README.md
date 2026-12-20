# Pan-Lineage Multi-Omic Deconstruction of the Genomic Complexity Cliff in Multiple Myeloma

<!-- ZENODO-DOI-BADGE:START -->
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25447190.svg)](https://doi.org/10.5281/zenodo.25447190)
<!-- ZENODO-DOI-BADGE:END -->

Reproducible analytical pipeline, locked statistical tables, derived single-sample multi-omic scores, and publication-grade figures for the study:

> **Pan-Lineage Multi-Omic Deconstruction of the Genomic Complexity Cliff in Multiple Myeloma versus Indolent Mature B-Cell Malignancies (CLL, WM, and MALT Lymphoma)**

---

## Scientific Overview

Multiple myeloma (MM), chronic lymphocytic leukemia (CLL), Waldenström macroglobulinemia (WM), and mucosa-associated lymphoid tissue (MALT) lymphoma all arise along the elderly mature B-cell to terminal plasma-cell (PC) continuum, yet MM exhibits an abrupt **genomic complexity cliff** across point mutations, arm/focal copy-number variations (CNVs), structural breakpoints, and chromothripsis-like (CT-like) oscillations.

Integrating **22 independent public multi-omic cohorts**—spanning 717 normal single-cell lymphocyte whole genomes (Machado *Nature* 2022), 995 `MMRF-CoMMpass` multi-omic MM patients (959 WXS MAF, 908 euchromatic QC-filtered WGS CNV, 787 baseline STAR RNA-seq, 726–753 complete paired multi-omics), 1,048 `CLLmap` CLL patients (925 `epiCMIT`, 623 paired RNA-seq), 88 SMM/NDMM/RRMM WGS tumors (Rustad *Nat Commun* 2020), a 1,023-sample same-platform GPL570 4-disease super-atlas, zero-batch GPL96 `GSE6691` (`n = 56`), 111 FACS-purified normal PC→LLPC→MGUS/AL/MM bulk RNA-seq (`GSE175384`), a **73,491-cell integrated scRNA-seq atlas** (`GSE230705` + `GSE193531` + `GSE111014`), 190 DNA methylation profiles (`GSE21304`), 559 UAMS NDMM (`GSE24080`), 264 APEX bortezomib RCT (`GSE9782`), DepMap 26Q1 CRISPR, and GDSC Release 8.5 (39,301 drug-line pairs)—this pipeline quantitatively partitions five competing/synergistic hypotheses (**H1–H5**) alongside chronological host age (**H0**):

- **WP1 (Age-Adjusted Complexity Cliff)**: After exact age adjustment, MM exceeds CLL in coding TMB (`P = 8.0e-21`), driver mutations (`P = 1.4e-11`), and arm/recurrent CNVs (**5.5-fold**, `P = 2.1e-146`), with median 41 euchromatic WGS breakpoints and 30.9% CT-like incidence (`t(14;16/20)_MAF` peaking at 53.8% CT-like and 61.8% APOBEC).
- **WP2 & WP4 (LLPC Quiescence vs Biphasic OIS Escape)**: Physiological CD19⁻CD81⁻ LLPC maturation (`GSE230705` paired donor `P = 0.025`) is decoupled from oncogene-induced senescence (OIS). OIS barrier peaks in MGUS and collapses monotonically through SMM → NDMM → RRMM (`GSE6477`); early erosion of `LLPC_Identity` at diagnosis predicts SMM progression (`GSE117847`, **AUROC = 0.808, P = 0.016**), while genomic OIS checkpoint collapse nearly doubles CT-like incidence (**36.6% vs 23.4%**, `OR = 1.93, P = 9.3e-5`).
- **WP3 (Mutational Clocks & Epigenetic Mitotic Cliff)**: `SBS5` scales linearly with age (`ρ = 0.243, P = 4.2e-11`), whereas APOBEC and structural breakpoints act as age-independent bursts. DNA methylation `epiCMIT_hypo` remains quiescent from Normal PC (`0.359`) to MGUS (`0.384, P = 0.629`) before doubling catastrophically in NDMM (`0.770, P = 8.1e-6`).
- **WP5 (Exact Shapley/LMG Variance Partitioning & 1,000-Bootstrap SEM)**: In MM (`n = 726, R² = 36.6%`), composite complexity is driven by **H2 primary GC/chromosomal initiation (35.5%)** and **H3 APOBEC/CIN bursts (28.7%; 59.9% of TMB; 20× higher share than CLL's non-significant 1.45%)**, robust to excluding HRD (`n = 753, R² = 33.2%`, H3 = 34.2% #1). SEM proves the primary causal cascade **`H4 OIS Escape → H3 APOBEC/CIN → Complexity`** (`indirect β = +0.0925, boot P = 0.001`), restrained by retained **`H1 LLPC Identity`** (`-0.0625, boot P = 0.001`).
- **WP6 & Pre-Submission Strengthening**:
  - **Full High-Risk Cytogenetics Cox Sensitivity (`n = 705`, 145 deaths)**: Adjusted simultaneously for Age + ISS + `gain(1q)` + `del(17p)` + `t(4;14)` + `t(14;16/20)`, both `Senescence_Escape_Index` (**`HR = 1.39, P = 0.0003`**) and `LLPC_Identity` (**`HR = 0.80, P = 0.0079`**) remain independently prognostic (**LRT χ² = 25.9, `P = 2.4e-6`**, `C-index: 0.723 → 0.746`), with strongest risk separation inside cytogenetically high-risk MM (`HR = 1.59, P < 1e-4`, `C = 0.753`).
  - **Zero-Retrain Cross-Platform Classifier Transfer**: Frozen 10-module models trained strictly on Affymetrix GPL570 achieve external **AUROC = 0.967** (`Strict CD138+ WM-PC vs MM`, GPL96 `GSE6691`), **AUROC = 1.000** (`Bulk RNA-seq CoMMpass vs CLLmap, n = 1,410` and `GSE175384 vs CLLmap, n = 655`), and **AUROC = 1.000** (`10x scRNA-seq GSE193531 vs GSE111014, n = 35`).
  - **Subtype Polarization & Survival-Armor Paradox**: Quiet `t(11;14)` retains a higher `log2(BCL2/MCL1)` ratio (`P = 0.0005` vs `MAF`), whereas catastrophic `MAF` and `t(4;14)` surge in `MCL1`, `IGF1R`, `GPRC5D`, and `APOBEC3B` (`KW P < 1e-4`). DepMap 26Q1 + GDSC 8.5 prove MM selectively depends on inherited LLPC/UPR survival armor (`IRF4`, `PRDM1`, `XBP1`, `PIM2`, `PSMB5`, `MCL1`) while showing intrinsic monotherapy resistance to DDR/checkpoint inhibitors (`AZD6738`, `Palbociclib`, `MK-1775`, `AZD7762`).

---

## Repository Structure

```text
.
├── scripts/
│   ├── config.py                                          # Relative paths, repo auto-discovery, 11 gene modules
│   ├── 01*_*.py                                           # Public cohort acquisition & zero-redundancy CoMMpass mergers
│   ├── 02_wp2_llpc_trajectory_and_grn.py                  # WP2 FACS normal LLPC trajectory & CollecTRI GRN partitioning
│   ├── 02b_sc_cll_and_pan_b_validation.py                 # WP2 73,491-cell pan-lineage scRNA-seq integration & FigS1
│   ├── 03_wp1_wp3_pan_genomic_complexity_and_clocks.py    # WP1 age-adjusted complexity, WGS CNV QC & WP3 SBS96 refit
│   ├── 04_wp2_wp4_pan_4disease_atlas.py                   # WP2/WP4 GPL570 super-atlas (n=1,023) & validation cohorts
│   ├── 05_wp5_variance_partition_sem_and_survival.py      # WP5 Shapley/LMG variance partition, SEM & Cox validation
│   ├── 06_wp6_depmap_gdsc_vulnerabilities.py              # WP6 DepMap 26Q1 CRISPR & GDSC Release 8.5 pharmacogenomics
│   ├── 07_wp6_clinical_survival_and_bortezomib.py         # WP3 methylation clock & WP6 UAMS/CLL/APEX clinical validation
│   ├── 08_generate_publication_figures.py                 # Publication-grade Main Figures 1–6 (300 DPI PNG + vector PDF)
│   └── 09_presubmission_strengthening.py                  # High-risk cyto Cox, cross-platform ROC, subtype targets & FigS2
├── results/tables/                                        # 39 locked statistical summary tables (.tsv)
├── data_derived/                                          # Lightweight harmonized patient/cell-level feature matrices
├── figures/                                               # 8 publication-grade multi-panel figures (Fig1–Fig6, FigS1–FigS2)
├── docs/BRANCH1_COMPLETE_REPORT.md                        # Full scientific report & journal strategy
├── CITATION.cff                                           # Machine-readable citation metadata
└── LICENSE                                                # MIT License
```

---

## Reproduction Guide

### Software Environment
- **Python 3.12+** with `numpy`, `pandas`, `scipy`, `statsmodels`, `scikit-learn`, `lifelines`, `matplotlib`, `seaborn`, `scanpy`, `anndata`, `requests`, `openpyxl`.
- **R 4.4+** (optional, used once to extract the `mmsig` hematology 96-trinucleotide reference matrix).

### External Public Data Provenance
Raw bulk/WGS/WXS/scRNA-seq source repositories are intentionally excluded from Git/Zenodo to keep the archive lightweight; point the environment variable `OMICS_DATA_REPOS` to your local directory containing downloaded public datasets from **NCBI GEO** (`GSE5900`, `GSE24080`, `GSE6477`, `GSE47552`, `GSE171739`, `GSE9656`, `GSE6691`, `GSE25550`, `GSE13314`, `GSE18736`, `GSE132929`, `GSE22762`, `GSE10138`, `GSE117847`, `GSE21304`, `GSE9782`, `GSE175384`, `GSE230705`, `GSE193531`, `GSE111014`), **NCI GDC** (`MMRF-COMMPASS` open-access WXS MAF, WGS CNV, STAR RNA-seq), **CLLmap** (Knisbacher *Nat Genet* 2022), **Machado *Nature* 2022** (`MOESM4`), **Rustad *Nat Commun* 2020** (`MOESM4–10`), **DepMap 26Q1**, and **GDSC Release 8.5**.

To regenerate all downstream WP5/WP6 statistical tables and Figures 1–6 & S2 directly from the included `data_derived/` and `results/tables/` artifacts:

```bash
export PYTHONDONTWRITEBYTECODE=1
python scripts/08_generate_publication_figures.py
python scripts/09_presubmission_strengthening.py
```

---

## License & Contact

Released under the [MIT License](LICENSE).  
**Corresponding Author**: Chao Guo (`guochao@cjfh.org.cn`, ORCID: [0000-0003-3729-4594](https://orcid.org/0000-0003-3729-4594)), Department of Hematology, China-Japan Friendship Hospital.
