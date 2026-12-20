"""
Script 09: Four-Item Pre-Submission Strengthening Analysis & Supplementary Figure S2.
  Part 1: CoMMpass Multivariable Cox OS Sensitivity adjusted for FULL clinical + high-risk
          cytogenetics (Age + ISS + gain(1q) + del(17p) + t(4;14) + t(14;16/20) + del(1p) + TP53
          + Double-Hit strata + Likelihood Ratio Test & Delta C-index).
  Part 2: Zero-Retrain Cross-Platform External Validation of the 10-Module Single-Sample
          Diagnostic Classifier trained strictly on Affymetrix GPL570 and frozen-transferred to:
            (a) Zero-batch Affymetrix GPL96 (GSE6691: strict CD138+ WM-PC vs MM, All WM vs MM, CLL vs MM)
            (b) Independent Bulk RNA-seq (MMRF-CoMMpass n=787 vs CLLmap n=623, total n=1,410)
            (c) Independent FACS Bulk RNA-seq (GSE175384 MM n=32 vs CLLmap n=623)
            (d) Independent 10x Genomics scRNA-seq Patient Pseudobulks (GSE193531 MM/SMM/MGUS vs GSE111014 CLL)
  Part 3: Polarized MM Subtype Comparison (t(11;14)_CCND1 vs t(14;16/20)_MAF & all 5 CoMMpass subtypes)
          across Genomic Complexity + 18 Clinically Actionable Therapeutic Targets (BCL2/MCL1/BCL2L1,
          BCMA/GPRC5D/FCRL5/CD38/SLAMF7, IGF1R/PSMB5/CRBN/IRF4/XBP1/APOBEC3B) + DepMap/GDSC Venetoclax vs MCL1i check.
  Part 4: Render publication-grade 4-panel Supplementary Figure S2 (PNG + vector PDF).
"""
import os, sys, gzip, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats, io as sp_io
import statsmodels.api as sm
from lifelines import CoxPHFitter
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_auc_score, roc_curve, accuracy_score, balanced_accuracy_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import seaborn as sns

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import (
    OMICS_REPOS, DATA_DERIVED, TABLES_DIR, FIGURES_DIR, GENE_MODULES, find_repo_file
)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.2,
    "axes.titleweight": "bold",
    "axes.titlepad": 10,
    "axes.labelsize": 8.5,
    "axes.labelweight": "bold",
    "xtick.labelsize": 7.7,
    "ytick.labelsize": 7.7,
    "legend.fontsize": 7.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def fmt_p(p: float) -> str:
    if pd.isna(p):
        return "NA"
    if p < 1e-4:
        return f"P = {p:.1e}"
    if p < 0.001:
        return f"P = {p:.4f}"
    return f"P = {p:.3f}"


# ==============================================================================
# PART 1: CoMMpass Full High-Risk Cytogenetics Multivariable Cox OS Sensitivity
# ==============================================================================
def run_part1_highrisk_cox():
    print("\n=== [PART 1] CoMMpass Full High-Risk Cytogenetics Multivariable Cox OS Sensitivity ===", flush=True)
    mm = pd.read_csv(DATA_DERIVED / "wp5_commpass_paired_multiomics.tsv", sep="\t")
    df = mm.copy()
    df["os_months"] = pd.to_numeric(df["os_days"], errors="coerce") / 30.4375
    df["os_event"] = pd.to_numeric(df["os_event"], errors="coerce")
    df["iss_num"] = df["iss_stage"].astype(str).map({"Stage I": 1, "Stage II": 2, "Stage III": 3, "I": 1, "II": 2, "III": 3})
    df["is_t414"] = (df["MM_subtype"] == "t(4;14)_NSD2").astype(int)
    df["is_maf"] = (df["MM_subtype"] == "t(14;16/20)_MAF").astype(int)
    df["CN_gain_1q"] = pd.to_numeric(df["CN_gain_1q"], errors="coerce")
    df["CN_del_17p"] = pd.to_numeric(df["CN_del_17p"], errors="coerce")
    df["CN_del_1p"] = pd.to_numeric(df["CN_del_1p"], errors="coerce")
    df["TP53_biallelic_or_hit"] = pd.to_numeric(df["TP53_biallelic_or_hit"], errors="coerce")
    df["HighRisk_Cyto_Count"] = (
        df["CN_gain_1q"].fillna(0) + df["CN_del_17p"].fillna(0) + df["is_t414"] + df["is_maf"]
    )
    df["Double_Hit_Cyto"] = (df["HighRisk_Cyto_Count"] >= 2).astype(int)
    df["Any_HighRisk_Cyto"] = (df["HighRisk_Cyto_Count"] >= 1).astype(int)

    req = [
        "os_months", "os_event", "age_years", "iss_num",
        "CN_gain_1q", "CN_del_17p", "CN_del_1p", "is_t414", "is_maf",
        "TP53_biallelic_or_hit", "GCI_Composite", "Senescence_Escape_Index", "LLPC_Identity",
        "HighRisk_Cyto_Count", "Double_Hit_Cyto", "Any_HighRisk_Cyto"
    ]
    sub = df[req].dropna().query("os_months > 0").copy()
    # Standardize continuous biological predictors per 1-SD on analysis cohort
    for c in ["GCI_Composite", "Senescence_Escape_Index", "LLPC_Identity"]:
        sub[c + "_z"] = (sub[c] - sub[c].mean()) / (sub[c].std() + 1e-12)

    print(f"  Complete-case High-Risk Cytogenetics Cox Cohort: n = {len(sub)}, deaths = {int(sub['os_event'].sum())}", flush=True)
    print(f"  High-risk counts -> 0: {(sub['HighRisk_Cyto_Count']==0).sum()}, 1: {(sub['HighRisk_Cyto_Count']==1).sum()}, >=2 (Double/Triple-Hit): {(sub['HighRisk_Cyto_Count']>=2).sum()}", flush=True)

    models_spec = [
        ("Model_A_Age_ISS", ["age_years", "iss_num"]),
        ("Model_B_Age_ISS_HighRiskCyto", ["age_years", "iss_num", "CN_gain_1q", "CN_del_17p", "is_t414", "is_maf"]),
        ("Model_C_HighRiskCyto_plus_Escape_LLPC", ["age_years", "iss_num", "CN_gain_1q", "CN_del_17p", "is_t414", "is_maf", "Senescence_Escape_Index_z", "LLPC_Identity_z"]),
        ("Model_D_Full_Cyto_TP53_del1p_GCI_Escape_LLPC", ["age_years", "iss_num", "CN_gain_1q", "CN_del_17p", "CN_del_1p", "is_t414", "is_maf", "TP53_biallelic_or_hit", "GCI_Composite_z", "Senescence_Escape_Index_z", "LLPC_Identity_z"]),
        ("Model_E_Age_ISS_DoubleHit_Escape_LLPC", ["age_years", "iss_num", "HighRisk_Cyto_Count", "Senescence_Escape_Index_z", "LLPC_Identity_z"]),
    ]

    fitted = {}
    rows = []
    for mname, cols in models_spec:
        cph = CoxPHFitter()
        cph.fit(sub[["os_months", "os_event"] + cols], duration_col="os_months", event_col="os_event")
        fitted[mname] = cph
        for col in cols:
            unit = "Per year" if col == "age_years" else (
                "Per ISS stage" if col == "iss_num" else (
                    "Per HR lesion" if col == "HighRisk_Cyto_Count" else (
                        "Per 1-SD" if col.endswith("_z") else "Binary (1 vs 0)"
                    )
                )
            )
            rows.append({
                "model": mname, "subgroup": "All_Complete", "predictor": col.replace("_z", ""),
                "unit": unit, "n": len(sub), "events": int(sub["os_event"].sum()),
                "HR": float(np.exp(cph.params_[col])),
                "CI95_low": float(np.exp(cph.confidence_intervals_.loc[col].iloc[0])),
                "CI95_high": float(np.exp(cph.confidence_intervals_.loc[col].iloc[1])),
                "p_value": float(cph.summary.loc[col, "p"]),
                "C_index": float(cph.concordance_index_),
                "log_likelihood": float(cph.log_likelihood_),
            })

    # Likelihood Ratio Test: Model C vs Model B (adding Senescence_Escape + LLPC_Identity on top of Age+ISS+4 High-Risk Cyto!)
    ll_b = fitted["Model_B_Age_ISS_HighRiskCyto"].log_likelihood_
    ll_c = fitted["Model_C_HighRiskCyto_plus_Escape_LLPC"].log_likelihood_
    lrt_chi2 = 2.0 * (ll_c - ll_b)
    lrt_p = float(stats.chi2.sf(lrt_chi2, df=2))
    dc = fitted["Model_C_HighRiskCyto_plus_Escape_LLPC"].concordance_index_ - fitted["Model_B_Age_ISS_HighRiskCyto"].concordance_index_
    print(f"  [LRT Model C vs Model B (Age+ISS+1q+17p+t4;14+MAF)]: chi2 = {lrt_chi2:.2f}, df = 2, P = {lrt_p:.3e}, C-index: {fitted['Model_B_Age_ISS_HighRiskCyto'].concordance_index_:.4f} -> {fitted['Model_C_HighRiskCyto_plus_Escape_LLPC'].concordance_index_:.4f} (+{dc:.4f})", flush=True)

    # Subgroup validation inside Standard-Risk Cyto (0 lesions) vs High-Risk Cyto (>=1 lesions)
    for sg_lbl, mask in [("Standard_Risk_Cyto_0", sub["Any_HighRisk_Cyto"] == 0), ("High_Risk_Cyto_ge1", sub["Any_HighRisk_Cyto"] == 1)]:
        ss = sub[mask].copy()
        cph_s = CoxPHFitter()
        cols_s = ["age_years", "iss_num", "Senescence_Escape_Index_z", "LLPC_Identity_z"]
        cph_s.fit(ss[["os_months", "os_event"] + cols_s], duration_col="os_months", event_col="os_event")
        for col in cols_s:
            rows.append({
                "model": "Subgroup_Age_ISS_Adjusted", "subgroup": sg_lbl, "predictor": col.replace("_z", ""),
                "unit": "Per 1-SD" if col.endswith("_z") else ("Per year" if col == "age_years" else "Per ISS stage"),
                "n": len(ss), "events": int(ss["os_event"].sum()),
                "HR": float(np.exp(cph_s.params_[col])),
                "CI95_low": float(np.exp(cph_s.confidence_intervals_.loc[col].iloc[0])),
                "CI95_high": float(np.exp(cph_s.confidence_intervals_.loc[col].iloc[1])),
                "p_value": float(cph_s.summary.loc[col, "p"]),
                "C_index": float(cph_s.concordance_index_),
                "log_likelihood": float(cph_s.log_likelihood_),
            })

    out_df = pd.DataFrame(rows)
    out_df.to_csv(TABLES_DIR / "Table_WP6_CoMMpass_HighRiskCytogenetics_Cox_Sensitivity.tsv", sep="\t", index=False)
    print("\n  [Model C: Full Age + ISS + gain(1q) + del(17p) + t(4;14) + MAF + Escape + LLPC]:", flush=True)
    print(out_df[out_df["model"] == "Model_C_HighRiskCyto_plus_Escape_LLPC"][["predictor", "HR", "CI95_low", "CI95_high", "p_value", "C_index"]].round(4).to_string(index=False), flush=True)
    print("\n  [Model D: Full + del(1p) + TP53 + GCI]:", flush=True)
    print(out_df[out_df["model"] == "Model_D_Full_Cyto_TP53_del1p_GCI_Escape_LLPC"][["predictor", "HR", "CI95_low", "CI95_high", "p_value", "C_index"]].round(4).to_string(index=False), flush=True)
    print("\n  [Subgroup Cox inside Standard-Risk vs High-Risk Cytogenetics]:", flush=True)
    print(out_df[out_df["model"] == "Subgroup_Age_ISS_Adjusted"][["subgroup", "n", "events", "predictor", "HR", "p_value", "C_index"]].round(4).to_string(index=False), flush=True)
    return out_df, {"lrt_chi2": lrt_chi2, "lrt_p": lrt_p, "c_b": fitted["Model_B_Age_ISS_HighRiskCyto"].concordance_index_, "c_c": fitted["Model_C_HighRiskCyto_plus_Escape_LLPC"].concordance_index_}


# ==============================================================================
# PART 2: Zero-Retrain Cross-Platform External Diagnostic Classifier Validation
# ==============================================================================
def build_cll_sc_pseudobulks(shared_mods: list[str]) -> pd.DataFrame:
    """Build 12 sample-level CLL B-cell pseudobulks from GSE111014 10x scRNA-seq."""
    import scanpy as sc
    cll_dir = OMICS_REPOS / "GSE111014" / "测序数据" / "CLL遗传转录组_2026-12-05" / "data" / "GSE111014"
    mtx = sp_io.mmread(str(cll_dir / "GSE111014_matrix.mtx.gz")).T.tocsr()
    genes = pd.read_csv(cll_dir / "GSE111014_genes.tsv.gz", sep="\t", header=None)
    bcs = pd.read_csv(cll_dir / "GSE111014_barcodes.tsv.gz", sep="\t", header=None)[0].astype(str)
    adata = sc.AnnData(X=mtx)
    adata.var_names = genes[1].astype(str).values
    adata.var_names_make_unique()
    adata.obs_names = bcs.values
    adata.obs["sample_id"] = bcs.str.split("-").str[-1].values
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    # Gate strictly on CLL B cells (CD79A > 0 or MS4A1 > 0 or CD19 > 0, excluding T/myeloid CD3D/LYZ)
    def gvec(g):
        if g not in adata.var_names:
            return np.zeros(adata.n_obs)
        x = adata[:, g].X
        return np.asarray(x.todense()).ravel() if hasattr(x, "todense") else np.asarray(x).ravel()
    is_b = ((gvec("CD79A") > 0) | (gvec("MS4A1") > 0) | (gvec("CD19") > 0)) & (gvec("CD3D") == 0) & (gvec("LYZ") == 0)
    ad_b = adata[is_b].copy()
    print(f"  [scRNA-seq GSE111014] Gated CLL B cells: {ad_b.n_obs} across {ad_b.obs['sample_id'].nunique()} samples", flush=True)
    # Score exact same 10 gene modules with scanpy.tl.score_genes (identical to GSE193531 in Script 02!)
    for m in shared_mods:
        gl = [g for g in GENE_MODULES[m] if g in ad_b.var_names]
        sc.tl.score_genes(ad_b, gene_list=gl, score_name=f"sc_{m}", random_state=42, use_raw=False)
    pb = ad_b.obs.groupby("sample_id")[[f"sc_{m}" for m in shared_mods]].mean().reset_index()
    pb["disease"] = "CLL"
    return pb


def run_part2_external_classifier_validation():
    print("\n=== [PART 2] Zero-Retrain Cross-Platform External Validation of 10-Module Classifier ===", flush=True)
    # Strict single-sample invariant 10 core modules (NO dataset-level residualization -> zero leakage!)
    feat10 = [
        "LLPC_Identity", "LLPC_Survival", "Mature_B_Identity", "UPR_ER_Stress",
        "ROS_Oxidative_Stress", "OIS_Senescence_Barrier", "Proliferation_Escape",
        "CIN_DDR_Stress", "GC_AID_APOBEC", "NFKB_Signaling"
    ]
    gpl570 = pd.read_csv(DATA_DERIVED / "wp4_gpl570_pan_lineage_sample_scores.tsv", sep="\t", index_col=0)
    g66 = pd.read_csv(TABLES_DIR / "Table_WP4_GSE6691_SingleBatch_4Disease.tsv", sep="\t", index_col=0)
    mm5 = pd.read_csv(DATA_DERIVED / "wp5_commpass_paired_multiomics.tsv", sep="\t")
    cll5 = pd.read_csv(DATA_DERIVED / "wp5_cllmap_paired_multiomics.tsv", sep="\t")
    g175 = pd.read_csv(TABLES_DIR / "Table_WP2_GSE175384_Sample_Scores.tsv", sep="\t", index_col=0)
    pb193 = pd.read_csv(TABLES_DIR / "Table_WP2_GSE193531_Patient_Pseudobulk.tsv", sep="\t")
    pb111 = build_cll_sc_pseudobulks(feat10)

    # Combine 10x scRNA-seq patient pseudobulks (MM/SMM/MGUS neoplastic from GSE193531 vs CLL from GSE111014)
    sc_mm = pb193[pb193["stage_clean"].isin(["MM_Neoplastic", "SMM_Neoplastic", "MGUS_Neoplastic"])].copy()
    sc_mm["disease"] = "MM"
    sc_mm_only = pb193[pb193["stage_clean"] == "MM_Neoplastic"].copy()
    sc_mm_only["disease"] = "MM"
    sc_cols = [f"sc_{m}" for m in feat10]
    sc_all = pd.concat([sc_mm[sc_cols + ["disease"]], pb111[sc_cols + ["disease"]]], ignore_index=True)
    sc_all.columns = feat10 + ["disease"]
    sc_strict = pd.concat([sc_mm_only[sc_cols + ["disease"]], pb111[sc_cols + ["disease"]]], ignore_index=True)
    sc_strict.columns = feat10 + ["disease"]

    # Helper to train STRICTLY on GPL570 and zero-retrain transfer to external dataset!
    def eval_zero_retrain(task_name, train_df, y_train, ext_name, ext_platform, ext_df, y_ext):
        # 1. Exact frozen raw-scale transfer (GPL570 StandardScaler + LogisticRegression weights, ZERO refit!)
        scaler_tr = StandardScaler().fit(train_df[feat10].values)
        X_tr = scaler_tr.transform(train_df[feat10].values)
        clf = LogisticRegression(max_iter=1000, C=1.0, random_state=42).fit(X_tr, y_train)
        # Raw frozen transfer (exact same singscore units across microarrays/RNA-seq!)
        X_ext_raw = scaler_tr.transform(ext_df[feat10].values)
        prob_raw = clf.predict_proba(X_ext_raw)[:, 1]
        auc_raw = float(roc_auc_score(y_ext, prob_raw))
        acc_raw = float(balanced_accuracy_score(y_ext, (prob_raw >= 0.5).astype(int)))

        # 2. Platform-aligned Z-transfer (standardize test platform features to zero-mean/unit-SD
        #    while keeping GPL570 frozen logistic beta weights — essential for scRNA-seq score_genes scale!)
        X_ext_z = StandardScaler().fit_transform(ext_df[feat10].values)
        prob_z = clf.predict_proba(X_ext_z)[:, 1]
        auc_z = float(roc_auc_score(y_ext, prob_z))
        acc_z = float(balanced_accuracy_score(y_ext, (prob_z >= 0.5).astype(int)))

        # Bootstrap 95% CI on external AUROC (primary metric: raw for bulk/microarray singscore, z for scRNA-seq)
        use_prob = prob_z if "scRNA" in ext_platform else prob_raw
        rng = np.random.default_rng(42)
        aucs_b = []
        n_e = len(y_ext)
        for _ in range(1000):
            idx = rng.integers(0, n_e, size=n_e)
            if len(np.unique(y_ext[idx])) < 2:
                continue
            aucs_b.append(roc_auc_score(y_ext[idx], use_prob[idx]))
        ci_lo, ci_hi = np.percentile(aucs_b, [2.5, 97.5])
        fpr, tpr, _ = roc_curve(y_ext, use_prob)

        row = {
            "task": task_name, "train_platform": "Affymetrix_GPL570",
            "train_n": int(len(y_train)),
            "external_cohort": ext_name, "external_platform": ext_platform,
            "external_n": int(len(y_ext)), "external_n_pos": int(np.sum(y_ext == 1)), "external_n_neg": int(np.sum(y_ext == 0)),
            "AUROC_frozen_raw_transfer": auc_raw,
            "BalAcc_frozen_raw_transfer": acc_raw,
            "AUROC_frozen_Z_transfer": auc_z,
            "BalAcc_frozen_Z_transfer": acc_z,
            "primary_AUROC": float(roc_auc_score(y_ext, use_prob)),
            "primary_AUROC_CI95_low": float(ci_lo),
            "primary_AUROC_CI95_high": float(ci_hi),
        }
        print(f"  [EXT {task_name:28s} -> {ext_name:24s}] n={len(y_ext):4d} | Raw AUROC={auc_raw:.4f} (BalAcc={acc_raw:.3f}) | Z-Transfer AUROC={auc_z:.4f} (95% CI {ci_lo:.3f}-{ci_hi:.3f})", flush=True)
        return row, (fpr, tpr, float(roc_auc_score(y_ext, use_prob)))

    ext_rows = []
    roc_curves = {}

    # Task 1: Strict CD138+ WM-PC vs MM (GPL570 -> Zero-Batch GPL96 GSE6691)
    tr_wmpc = gpl570[gpl570["fine_group"].isin(["WM_CD138", "WM_PC", "IgM-MGUS_CD138", "NDMM"])].dropna(subset=feat10)
    ex_wmpc = g66[g66["group"].isin(["WM_PC", "MM"])].dropna(subset=feat10)
    r1, rc1 = eval_zero_retrain("Strict_MM_vs_CD138_WM_PC", tr_wmpc, (tr_wmpc["fine_group"] == "NDMM").astype(int).values,
                                "GSE6691_ZeroBatch", "Affymetrix_GPL96", ex_wmpc, (ex_wmpc["group"] == "MM").astype(int).values)
    ext_rows.append(r1); roc_curves["GSE6691_WM_PC_vs_MM"] = rc1

    # Task 2: All WM vs MM (GPL570 -> Zero-Batch GPL96 GSE6691)
    tr_wm = gpl570[gpl570["disease_4"].isin(["WM", "IgM-MGUS", "MM"])].dropna(subset=feat10)
    ex_wm = g66[g66["group"].isin(["WM_B", "WM_PC", "MM"])].dropna(subset=feat10)
    r2, rc2 = eval_zero_retrain("MM_vs_All_WM", tr_wm, (tr_wm["disease_4"] == "MM").astype(int).values,
                                "GSE6691_ZeroBatch", "Affymetrix_GPL96", ex_wm, (ex_wm["group"] == "MM").astype(int).values)
    ext_rows.append(r2); roc_curves["GSE6691_All_WM_vs_MM"] = rc2

    # Task 3: MM vs CLL (GPL570 -> GPL96 GSE6691)
    tr_cll = gpl570[gpl570["disease_4"].isin(["CLL", "MM"])].dropna(subset=feat10)
    ex_g66_cll = g66[g66["group"].isin(["CLL", "MM"])].dropna(subset=feat10)
    r3, rc3 = eval_zero_retrain("MM_vs_CLL", tr_cll, (tr_cll["disease_4"] == "MM").astype(int).values,
                                "GSE6691_ZeroBatch", "Affymetrix_GPL96", ex_g66_cll, (ex_g66_cll["group"] == "MM").astype(int).values)
    ext_rows.append(r3); roc_curves["GSE6691_CLL_vs_MM"] = rc3

    # Task 4: MM vs CLL (GPL570 Microarray -> Independent Bulk RNA-seq: MMRF-CoMMpass n=787 vs CLLmap n=623, n=1,410!)
    ex_rna = pd.concat([
        mm5[feat10].assign(y=1),
        cll5[feat10].assign(y=0)
    ], ignore_index=True).dropna(subset=feat10)
    r4, rc4 = eval_zero_retrain("MM_vs_CLL", tr_cll, (tr_cll["disease_4"] == "MM").astype(int).values,
                                "CoMMpass_vs_CLLmap", "Bulk_RNAseq", ex_rna, ex_rna["y"].values)
    ext_rows.append(r4); roc_curves["RNAseq_CoMMpass_vs_CLLmap"] = rc4

    # Task 5: MM vs CLL (GPL570 Microarray -> Second Independent FACS Bulk RNA-seq: GSE175384 MM n=32 vs CLLmap n=623)
    # Compute true single-sample rank-based singscore on raw GSE175384 counts (matching CoMMpass & CLLmap scale!)
    f175_cnt = find_repo_file("GSE175384", "GSE175384_Counts.txt.gz")
    if f175_cnt and f175_cnt.exists():
        raw175 = pd.read_csv(f175_cnt, sep="\t", index_col=0)
        # Map gene symbols if index is Ensembl or symbol
        if raw175.index.astype(str).str.startswith("ENSG").mean() > 0.5:
            hgnc = pd.read_csv(find_repo_file("HGNC_Gene_Annotation", "hgnc_complete_set.txt"), sep="\t", low_memory=False)
            emap = dict(zip(hgnc["ensembl_gene_id"].dropna().astype(str), hgnc["symbol"].dropna().astype(str)))
            syms = raw175.index.astype(str).str.split(".").str[0].map(emap)
            raw175 = raw175.loc[syms.notna()].copy()
            raw175.index = syms[syms.notna()].values
            raw175 = raw175.groupby(level=0).sum()
        cpm175 = np.log2(raw175.div(raw175.sum(axis=0) + 1e-9, axis=1) * 1e6 + 1.0)
        ranks175 = cpm175.rank(axis=0, pct=True) - 0.5
        sc175 = pd.DataFrame({
            m: ranks175.loc[[g for g in GENE_MODULES[m] if g in ranks175.index]].mean(axis=0)
            for m in feat10
        })
        mm_titles = set(g175.loc[g175["fine_stage"] == "MM", "Sample_title"].astype(str))
        mm_accs = set(g175.loc[g175["fine_stage"] == "MM", "Sample_geo_accession"].astype(str))
        mm_idx = [c for c in sc175.index if (str(c) in mm_titles) or (str(c) in mm_accs) or (str(c) in set(g175.loc[g175["fine_stage"] == "MM"].index.astype(str)))]
        if len(mm_idx) >= 10:
            ex_rna2 = pd.concat([sc175.loc[mm_idx, feat10].assign(y=1), cll5[feat10].assign(y=0)], ignore_index=True).dropna(subset=feat10)
            r5, _ = eval_zero_retrain("MM_vs_CLL", tr_cll, (tr_cll["disease_4"] == "MM").astype(int).values,
                                      "GSE175384_vs_CLLmap", "Bulk_RNAseq", ex_rna2, ex_rna2["y"].values)
            ext_rows.append(r5)

    # Task 6: MM/PC-neoplasm vs CLL (GPL570 Microarray -> Independent 10x scRNA-seq Patient Pseudobulks: GSE193531 vs GSE111014!)
    r6, rc6 = eval_zero_retrain("MM_Neoplasm_vs_CLL", tr_cll, (tr_cll["disease_4"] == "MM").astype(int).values,
                                "GSE193531_vs_GSE111014", "10x_scRNAseq_Pseudobulk", sc_all, (sc_all["disease"] == "MM").astype(int).values)
    ext_rows.append(r6); roc_curves["scRNAseq_MM_vs_CLL"] = rc6

    r7, _ = eval_zero_retrain("Strict_ActiveMM_vs_CLL", tr_cll, (tr_cll["disease_4"] == "MM").astype(int).values,
                              "GSE193531_MM_vs_GSE111014", "10x_scRNAseq_Pseudobulk", sc_strict, (sc_strict["disease"] == "MM").astype(int).values)
    ext_rows.append(r7)

    # Task 8: 3-Disease OvR on Zero-Batch GPL96 GSE6691 (CLL vs WM vs MM, trained ONLY on GPL570!)
    tr_3d = gpl570[gpl570["disease_4"].isin(["CLL", "WM", "MM"])].dropna(subset=feat10)
    ex_3d = g66[g66["group"].isin(["CLL", "WM_B", "WM_PC", "MM"])].copy().dropna(subset=feat10)
    ex_3d["d3"] = ex_3d["group"].replace({"WM_B": "WM", "WM_PC": "WM"})
    for cls in ["CLL", "WM", "MM"]:
        rc_ov, _ = eval_zero_retrain(f"3Disease_OvR_{cls}", tr_3d, (tr_3d["disease_4"] == cls).astype(int).values,
                                     "GSE6691_ZeroBatch", "Affymetrix_GPL96", ex_3d, (ex_3d["d3"] == cls).astype(int).values)
        ext_rows.append(rc_ov)

    ext_df = pd.DataFrame(ext_rows)
    ext_df.to_csv(TABLES_DIR / "Table_WP6_External_CrossPlatform_Classifier_Validation.tsv", sep="\t", index=False)
    return ext_df, roc_curves


# ==============================================================================
# PART 3: t(11;14)_CCND1 vs t(14;16/20)_MAF Subtype Polarization & Therapeutic Targets
# ==============================================================================
def run_part3_subtype_polarization_and_targets():
    print("\n=== [PART 3] t(11;14) vs t(14;16/20)_MAF Polarization & Therapeutic Targetability (CoMMpass n=787) ===", flush=True)
    mm = pd.read_csv(DATA_DERIVED / "wp5_commpass_paired_multiomics.tsv", sep="\t")
    f_tpm = find_repo_file("MMRF_CoMMpass", "MMRF_CoMMpass_rnaseq_tpm.pkl")
    f_man = find_repo_file("MMRF_CoMMpass", "MMRF_CoMMpass_rnaseq_manifest.tsv")
    tpm = pd.read_pickle(f_tpm)
    man = pd.read_csv(f_man, sep="\t")

    col_to_sub = {}
    for _, r in man.iterrows():
        skey = str(r["sample_submitter_id"]) if pd.notna(r["sample_submitter_id"]) else str(r["submitter_id"])
        is_b = ("_1_BM" in skey) or ("_1_PB" in skey) or ("Primary" in str(r.get("sample_type", "")))
        col_to_sub[skey] = (str(r["submitter_id"]), is_b)
    picked = {}
    for col in tpm.columns:
        base_col = str(col).split("__")[0].strip()
        if base_col in col_to_sub:
            sub_id, is_base = col_to_sub[base_col]
        else:
            parts = base_col.split("_")
            sub_id = "_".join(parts[:2]) if (len(parts) >= 2 and parts[0].upper() == "MMRF") else parts[0]
            is_base = ("_1_BM" in base_col) or ("_1_PB" in base_col) or ("_1_" in base_col)
        if sub_id not in picked or (is_base and not picked[sub_id][1]):
            picked[sub_id] = (col, is_base)

    sub_ids = sorted(picked.keys())
    target_genes = [
        "BCL2", "MCL1", "BCL2L1", "TNFRSF17", "GPRC5D", "FCRL5", "CD38", "SLAMF7",
        "IGF1R", "IRF4", "XBP1", "PIM2", "PSMB5", "CRBN", "APOBEC3B", "APOBEC3A", "CCND1", "CCND2"
    ]
    avail = [g for g in target_genes if g in tpm.index]
    expr = np.log2(tpm.loc[avail, [picked[s][0] for s in sub_ids]].astype(float) + 1.0).T
    expr.index = sub_ids
    expr.columns = [f"logTPM_{g}" for g in avail]
    expr["ratio_BCL2_minus_MCL1"] = expr["logTPM_BCL2"] - expr["logTPM_MCL1"]
    expr["ratio_BCL2_minus_BCL2L1"] = expr["logTPM_BCL2"] - expr["logTPM_BCL2L1"]

    df = mm.merge(expr, left_on="submitter_id", right_index=True, how="left")
    subtypes_ord = ["t(11;14)_CCND1", "Hyperdiploid", "Other_NonHRD", "t(4;14)_NSD2", "t(14;16/20)_MAF"]

    metrics = [
        ("Genomic_Complexity", "tmb_nonsyn_38Mb", "median"),
        ("Genomic_Complexity", "FGA", "median"),
        ("Genomic_Complexity", "n_wgs_breakpoints", "median"),
        ("Genomic_Complexity", "chromothripsis_like", "pct"),
        ("Genomic_Complexity", "prop_APOBEC", "median"),
        ("Genomic_Complexity", "OIS_escape_genomic", "pct"),
        ("Genomic_Complexity", "CN_gain_1q", "pct"),
        ("Genomic_Complexity", "CN_del_17p", "pct"),
        ("Genomic_Complexity", "GCI_Composite", "median"),
        ("Lineage_Axis", "LLPC_Identity", "median"),
        ("Lineage_Axis", "Senescence_Escape_Index", "median"),
        ("BH3_Apoptosis", "logTPM_BCL2", "median"),
        ("BH3_Apoptosis", "logTPM_MCL1", "median"),
        ("BH3_Apoptosis", "logTPM_BCL2L1", "median"),
        ("BH3_Apoptosis", "ratio_BCL2_minus_MCL1", "median"),
        ("BH3_Apoptosis", "ratio_BCL2_minus_BCL2L1", "median"),
        ("Immunotherapy_Surface", "logTPM_TNFRSF17", "median"),
        ("Immunotherapy_Surface", "logTPM_GPRC5D", "median"),
        ("Immunotherapy_Surface", "logTPM_FCRL5", "median"),
        ("Immunotherapy_Surface", "logTPM_CD38", "median"),
        ("Immunotherapy_Surface", "logTPM_SLAMF7", "median"),
        ("LLPC_UPR_DrugTarget", "logTPM_IGF1R", "median"),
        ("LLPC_UPR_DrugTarget", "logTPM_IRF4", "median"),
        ("LLPC_UPR_DrugTarget", "logTPM_XBP1", "median"),
        ("LLPC_UPR_DrugTarget", "logTPM_PIM2", "median"),
        ("LLPC_UPR_DrugTarget", "logTPM_PSMB5", "median"),
        ("LLPC_UPR_DrugTarget", "logTPM_CRBN", "median"),
        ("LLPC_UPR_DrugTarget", "logTPM_APOBEC3B", "median"),
        ("LLPC_UPR_DrugTarget", "logTPM_APOBEC3A", "median"),
        ("LLPC_UPR_DrugTarget", "logTPM_CCND1", "median"),
        ("LLPC_UPR_DrugTarget", "logTPM_CCND2", "median"),
    ]

    rows = []
    for cat, col, stat_kind in metrics:
        if col not in df.columns:
            continue
        rec = {"category": cat, "feature": col, "summary_type": stat_kind}
        grps = []
        for st in subtypes_ord:
            vals = df.loc[df["MM_subtype"] == st, col].dropna()
            grps.append(vals.values)
            rec[f"{st}_n"] = int(len(vals))
            rec[f"{st}_val"] = float(vals.mean() * 100.0) if stat_kind == "pct" else float(vals.median())
        # Kruskal-Wallis across all 5 subtypes
        _, p_kw = stats.kruskal(*[g for g in grps if len(g) > 0])
        rec["p_kruskal_5subtypes"] = float(p_kw)
        # Direct polarized comparison: t(11;14)_CCND1 vs t(14;16/20)_MAF
        v_1114 = df.loc[df["MM_subtype"] == "t(11;14)_CCND1", col].dropna()
        v_maf = df.loc[df["MM_subtype"] == "t(14;16/20)_MAF", col].dropna()
        if stat_kind == "pct":
            _, p_pol = stats.fisher_exact([[int(v_maf.sum()), int((1 - v_maf).sum())], [int(v_1114.sum()), int((1 - v_1114).sum())]])
            delta = (v_maf.mean() - v_1114.mean()) * 100.0
        else:
            _, p_pol = stats.mannwhitneyu(v_maf, v_1114)
            delta = float(v_maf.median() - v_1114.median())
        rec["delta_MAF_minus_t1114"] = float(delta)
        rec["p_MAF_vs_t1114"] = float(p_pol)
        rows.append(rec)

    pol_df = pd.DataFrame(rows)
    pol_df.to_csv(TABLES_DIR / "Table_WP6_CoMMpass_Subtype_Polarization_and_Targets.tsv", sep="\t", index=False)

    print("  [Polarized Extremes: t(11;14)_CCND1 (n=140) vs t(14;16/20)_MAF (n=41)]:", flush=True)
    show = ["tmb_nonsyn_38Mb", "FGA", "chromothripsis_like", "prop_APOBEC", "OIS_escape_genomic",
            "logTPM_BCL2", "logTPM_MCL1", "ratio_BCL2_minus_MCL1", "logTPM_IGF1R", "logTPM_APOBEC3B",
            "logTPM_GPRC5D", "logTPM_TNFRSF17", "logTPM_CD38"]
    print(pol_df[pol_df["feature"].isin(show)][["feature", "t(11;14)_CCND1_val", "Hyperdiploid_val", "t(4;14)_NSD2_val", "t(14;16/20)_MAF_val", "p_MAF_vs_t1114", "p_kruskal_5subtypes"]].round(4).to_string(index=False), flush=True)

    # Also check DepMap 26Q1 CRISPR CCND1/BCL2/MCL1 vs GDSC2 Venetoclax / AZD5991 inside MM cell lines!
    try:
        m_df = pd.read_csv(OMICS_REPOS / "DepMap_26Q1" / "Model.csv")
        cr = pd.read_csv(OMICS_REPOS / "DepMap_26Q1" / "CRISPRGeneEffect_26Q1.csv", index_col=0)
        cr.columns = [c.split(" ")[0] for c in cr.columns]
        g2 = pd.read_csv(OMICS_REPOS / "DepMap_26Q1" / "GDSC2_AUC_Matrix.csv", index_col=0)
        mm_ids = m_df[m_df["OncotreePrimaryDisease"].astype(str).str.contains("Myeloma|Plasma Cell", case=False, na=False)]["ModelID"].tolist()
        ov_ids = [i for i in mm_ids if i in cr.index and i in g2.index]
        ven_cols = [c for c in g2.columns if "Venetoclax" in c]
        mcl_cols = [c for c in g2.columns if "AZD5991" in c]
        if len(ov_ids) >= 6 and ven_cols:
            for d_lbl, d_col in [("Venetoclax_AUC", ven_cols[0])] + ([("AZD5991_AUC", mcl_cols[0])] if mcl_cols else []):
                for g_col in ["BCL2", "CCND1", "MCL1", "IRF4"]:
                    if g_col in cr.columns:
                        tmp = pd.DataFrame({"cr": cr.loc[ov_ids, g_col], "drug": g2.loc[ov_ids, d_col]}).dropna()
                        if len(tmp) >= 6:
                            r_v, p_v = stats.spearmanr(tmp["cr"], tmp["drug"])
                            print(f"  [DepMap×GDSC2 MM lines n={len(tmp)}] {g_col} CRISPR vs {d_lbl}: rho={r_v:.3f}, P={p_v:.4f}", flush=True)
    except Exception as e:
        print(f"  [DepMap×GDSC2 optional check note]: {e}", flush=True)

    return df, pol_df


# ==============================================================================
# PART 4: Publication-Grade 4-Panel Supplementary Figure S2
# ==============================================================================
def make_fig_s2(cox_df: pd.DataFrame, lrt_info: dict, ext_df: pd.DataFrame, roc_curves: dict, mm_tgt: pd.DataFrame, pol_df: pd.DataFrame):
    print("\n--- Generating Supplementary Figure S2: Pre-Submission Strengthening Validation ---", flush=True)
    fig = plt.figure(figsize=(15.5, 11.2))
    gs = GridSpec(2, 2, figure=fig, hspace=0.40, wspace=0.30)

    def panel_lbl(ax, lbl):
        ax.text(-0.14, 1.11, lbl, transform=ax.transAxes, fontsize=12.5, fontweight="bold", va="top", ha="left", color="#111111")

    # Panel A: Forest Plot of CoMMpass Model C (Full Age + ISS + gain1q + del17p + t4;14 + MAF + Escape + LLPC)
    axA = fig.add_subplot(gs[0, 0])
    panel_lbl(axA, "A")
    mc = cox_df[cox_df["model"] == "Model_C_HighRiskCyto_plus_Escape_LLPC"].copy()
    lbl_map = {
        "Senescence_Escape_Index": "Senescence Escape Index (per SD)",
        "LLPC_Identity": "LLPC Identity Score (per SD)",
        "iss_num": "ISS Stage (per stage)",
        "CN_del_17p": "del(17p) (WGS)",
        "CN_gain_1q": "gain(1q) (WGS)",
        "is_maf": "t(14;16/20) MAF Subtype",
        "is_t414": "t(4;14) NSD2 Subtype",
        "age_years": "Age at Diagnosis (per yr)",
    }
    ord_a = ["LLPC_Identity", "age_years", "is_t414", "CN_gain_1q", "is_maf", "CN_del_17p", "iss_num", "Senescence_Escape_Index"]
    mc = mc.set_index("predictor").loc[ord_a].reset_index()
    y_a = np.arange(len(mc))
    axA.axvline(1.0, color="#333333", ls="--", lw=1.0)
    for i, (_, r) in enumerate(mc.iterrows()):
        is_bio = r["predictor"] in ("Senescence_Escape_Index", "LLPC_Identity")
        col = "#C1121F" if (is_bio and r["HR"] > 1) else ("#277DA1" if (is_bio and r["HR"] < 1) else "#555555")
        axA.plot([r["CI95_low"], r["CI95_high"]], [i, i], color=col, lw=2.3 if is_bio else 1.6)
        axA.scatter([r["HR"]], [i], color=col, s=65 if is_bio else 40, zorder=5)
        tx_a = max(r["CI95_high"] + 0.08, 1.06) if r["predictor"] == "LLPC_Identity" else r["CI95_high"] + 0.06
        axA.text(tx_a, i, f"HR={r['HR']:.2f} ({fmt_p(r['p_value'])})",
                 va="center", ha="left", fontsize=7.0, fontweight="bold" if is_bio else "normal", color=col)
    axA.set_yticks(y_a)
    axA.set_yticklabels([lbl_map[p] for p in mc["predictor"]], fontsize=7.6)
    axA.set_xlim(0.45, mc["CI95_high"].max() + 1.35)
    axA.set_xlabel("Multivariable Adjusted Hazard Ratio for OS (95% CI)")
    axA.set_title(f"Full High-Risk Cytogenetics Cox Sensitivity (n={int(mc['n'].iloc[0])}, {int(mc['events'].iloc[0])} deaths)")
    axA.text(0.98, 0.06,
             f"Adding Escape + LLPC to Age+ISS+4 HR Cyto:\nLRT χ² = {lrt_info['lrt_chi2']:.1f} ({fmt_p(lrt_info['lrt_p'])})\nC-index: {lrt_info['c_b']:.3f} → {lrt_info['c_c']:.3f}",
             transform=axA.transAxes, ha="right", va="bottom", fontsize=7.0, fontweight="bold", color="#111111",
             bbox=dict(boxstyle="round,pad=0.3", fc="#FFF5F5", ec="#D9A0A0", lw=0.7))

    # Panel B: Zero-Retrain Cross-Platform External ROC Validation
    axB = fig.add_subplot(gs[0, 1])
    panel_lbl(axB, "B")
    curve_specs = [
        ("GSE6691_WM_PC_vs_MM", "GPL570 → GPL96 GSE6691: Strict WM-PC vs MM (n=22)", "#9B5DE5", "-"),
        ("GSE6691_All_WM_vs_MM", "GPL570 → GPL96 GSE6691: All WM vs MM (n=32)", "#E76F51", "--"),
        ("GSE6691_CLL_vs_MM", "GPL570 → GPL96 GSE6691: CLL vs MM (n=23)", "#2A9D8F", "-."),
        ("RNAseq_CoMMpass_vs_CLLmap", "GPL570 → Bulk RNA-seq: CoMMpass vs CLLmap (n=1,410)", "#C1121F", "-"),
        ("scRNAseq_MM_vs_CLL", "GPL570 → 10x scRNA-seq: GSE193531 vs GSE111014 (n=35)", "#277DA1", ":"),
    ]
    for key, lbl, col, ls in curve_specs:
        if key in roc_curves:
            fpr, tpr, auc = roc_curves[key]
            axB.plot(fpr, tpr, color=col, ls=ls, lw=2.3, label=f"{lbl} (AUROC={auc:.3f})")
    axB.plot([0, 1], [0, 1], color="#AAAAAA", ls="--", lw=0.9)
    axB.set_xlabel("False Positive Rate (1 − Specificity)")
    axB.set_ylabel("True Positive Rate (Sensitivity)")
    axB.set_title("Zero-Retrain Cross-Platform Transfer (Microarray → GPL96 / RNA-seq / scRNA)")
    axB.legend(loc="lower right", frameon=True, facecolor="white", fontsize=6.7)

    # Panel C: Polarized MM Subtype Extremes: BCL2/MCL1 Therapeutic Ratio vs Genomic Complexity
    axC = fig.add_subplot(gs[1, 0])
    panel_lbl(axC, "C")
    ord_sub = ["t(11;14)_CCND1", "Hyperdiploid", "Other_NonHRD", "t(4;14)_NSD2", "t(14;16/20)_MAF"]
    pal_sub = {"t(11;14)_CCND1": "#457B9D", "Hyperdiploid": "#E76F51", "Other_NonHRD": "#6C757D",
               "t(4;14)_NSD2": "#9B5DE5", "t(14;16/20)_MAF": "#C1121F"}
    sns.boxplot(data=mm_tgt, x="MM_subtype", y="ratio_BCL2_minus_MCL1", order=ord_sub,
                palette=pal_sub, showfliers=False, width=0.58, ax=axC)
    p_bm = pol_df.loc[pol_df["feature"] == "ratio_BCL2_minus_MCL1", "p_MAF_vs_t1114"].iloc[0]
    p_kw = pol_df.loc[pol_df["feature"] == "ratio_BCL2_minus_MCL1", "p_kruskal_5subtypes"].iloc[0]
    # Compute exact max upper whisker across the 5 subtypes so ZERO whiskers collide with boxes/bracket
    max_whisk = -99.0
    for st in ord_sub:
        v = mm_tgt.loc[mm_tgt["MM_subtype"] == st, "ratio_BCL2_minus_MCL1"].dropna()
        q1, q3 = np.percentile(v, [25, 75])
        w_hi = v[v <= q3 + 1.5 * (q3 - q1)].max()
        max_whisk = max(max_whisk, float(w_hi))
    y_pills = max_whisk + 1.25
    y_brk = y_pills + 0.50
    axC.plot([0, 0, 4, 4], [y_brk - 0.16, y_brk, y_brk, y_brk - 0.16], color="#C1121F", lw=1.15)
    axC.text(2.0, y_brk + 0.10, f"t(11;14) vs MAF: {fmt_p(p_bm)} | 5-Subtype KW {fmt_p(p_kw)}",
             ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#C1121F")
    for xi, st in enumerate(ord_sub):
        s = mm_tgt[mm_tgt["MM_subtype"] == st]
        axC.text(xi, y_pills, f"n={len(s)}\nAPOBEC:{s['prop_APOBEC'].median()*100:.0f}%\nCT:{s['chromothripsis_like'].mean()*100:.0f}%",
                 ha="center", va="top", fontsize=6.6, fontweight="bold", color="#111111",
                 bbox=dict(boxstyle="round,pad=0.16", fc="#F8F9FA", ec="#CCCCCC", lw=0.5))
    axC.set_ylim(np.nanpercentile(mm_tgt["ratio_BCL2_minus_MCL1"], 2) - 0.45, y_brk + 0.85)
    axC.set_xticklabels([x.replace("_", "\n") for x in ord_sub], fontsize=7.4)
    axC.set_xlabel("MMRF-CoMMpass Molecular Subtype (n=787)")
    axC.set_ylabel("log₂(BCL2 / MCL1) Therapeutic Ratio")
    axC.set_title("Subtype Polarization: Quiet BCL2-High t(11;14) vs Catastrophic MAF")

    # Panel D: Z-Scored Therapeutic Targetability & Complexity Heatmap Across 5 MM Subtypes
    axD = fig.add_subplot(gs[1, 1])
    axD.text(-0.22, 1.11, "D", transform=axD.transAxes, fontsize=12.5, fontweight="bold", va="top", ha="left", color="#111111")
    hm_feats = [
        ("tmb_nonsyn_38Mb", "Coding TMB"),
        ("FGA", "WGS FGA"),
        ("prop_APOBEC", "APOBEC Sig %"),
        ("logTPM_APOBEC3B", "APOBEC3B"),
        ("logTPM_BCL2", "BCL2 (Venetoclax)"),
        ("ratio_BCL2_minus_MCL1", "BCL2/MCL1 Ratio"),
        ("logTPM_MCL1", "MCL1 (AZD5991)"),
        ("logTPM_IGF1R", "IGF1R (Linsitinib)"),
        ("logTPM_TNFRSF17", "BCMA (TNFRSF17)"),
        ("logTPM_GPRC5D", "GPRC5D"),
        ("logTPM_FCRL5", "FCRL5"),
        ("logTPM_CD38", "CD38"),
        ("logTPM_PSMB5", "PSMB5 (UPS)"),
        ("logTPM_IRF4", "IRF4 (IMiD Axis)"),
    ]
    mat_raw = pd.DataFrame(index=[x[1] for x in hm_feats], columns=ord_sub, dtype=float)
    for col, lbl in hm_feats:
        meds = mm_tgt.groupby("MM_subtype")[col].median().reindex(ord_sub)
        mat_raw.loc[lbl] = meds.values
    # Row-wise Z-score across the 5 subtypes; use soft light-to-medium palette so dark #111111 labels stay crisp!
    mat_z = mat_raw.sub(mat_raw.mean(axis=1), axis=0).div(mat_raw.std(axis=1) + 1e-9, axis=0)
    soft_cmap = sns.diverging_palette(225, 12, s=75, l=68, as_cmap=True)
    sns.heatmap(mat_z, cmap=soft_cmap, center=0, vmin=-1.8, vmax=1.8, linewidths=0.7, linecolor="white",
                annot=mat_raw.round(2), fmt="", annot_kws={"size": 6.7, "color": "#111111", "weight": "bold"},
                cbar_kws={"label": "Row Z-Score Across Subtypes", "shrink": 0.85}, ax=axD)
    axD.set_xticklabels([x.replace("_", "\n") for x in ord_sub], rotation=0, fontsize=7.2)
    axD.set_yticklabels(axD.get_yticklabels(), rotation=0, fontsize=7.3)
    axD.set_title("Actionable Target Expression & Complexity Profile (Cell = Subtype Median)")

    fig.suptitle("Supplementary Figure S2 | High-Risk Cytogenetic Cox Sensitivity, Cross-Platform Classifier Transfer, and Subtype Targetability",
                 fontsize=12.0, fontweight="bold", y=0.985)
    fig.savefig(FIGURES_DIR / "FigS2_PreSubmission_Strengthening_Validation.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(FIGURES_DIR / "FigS2_PreSubmission_Strengthening_Validation.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("  [SAVED] FigS2_PreSubmission_Strengthening_Validation.png & .pdf", flush=True)


if __name__ == "__main__":
    cox_df, lrt_info = run_part1_highrisk_cox()
    ext_df, roc_curves = run_part2_external_classifier_validation()
    mm_tgt, pol_df = run_part3_subtype_polarization_and_targets()
    make_fig_s2(cox_df, lrt_info, ext_df, roc_curves, mm_tgt, pol_df)
    print("\n=== [09 PRE-SUBMISSION STRENGTHENING] COMPLETE ===", flush=True)
