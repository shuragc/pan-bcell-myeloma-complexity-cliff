"""
Script 05 (WP5 & WP6-Clinical):
Five-Hypothesis (H1-H5) Exact Shapley/LMG Variance Partitioning (all 6!=720 permutations
+ 1,000 bootstraps), Path / Causal Mediation Structural Equation Modeling (SEM),
MM Molecular Subtype Stratification (HRD, t(11;14), t(4;14), MAF), Parallel CLLmap
Paired Multi-Omic Comparator (n~550 CLL with RNA-seq + Genomics + epiCMIT + IGHV),
and Multivariable Survival Validation (MMRF-CoMMpass, GSE24080, CLLmap).
"""
import os, sys, itertools, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import (
    OMICS_REPOS, DATA_DERIVED, TABLES_DIR, GENE_MODULES,
    find_repo_file
)


def singscore_df(expr_df: pd.DataFrame, modules: dict[str, list[str]]) -> pd.DataFrame:
    ranks = expr_df.rank(axis=0, pct=True) - 0.5
    genes = set(ranks.index)
    out = {}
    for m, gl in modules.items():
        g = [x for x in gl if x in genes]
        out[m] = ranks.loc[g].mean(axis=0) if len(g) >= 3 else pd.Series(np.nan, index=expr_df.columns)
    res = pd.DataFrame(out)
    if "LLPC_Identity" in res and "OIS_Senescence_Barrier" in res:
        valid = res[["LLPC_Identity", "OIS_Senescence_Barrier"]].dropna()
        sl, ic, _, _, _ = stats.linregress(valid["LLPC_Identity"], valid["OIS_Senescence_Barrier"])
        res["OIS_Barrier_Ortho"] = res["OIS_Senescence_Barrier"] - (sl * res["LLPC_Identity"] + ic)
    if {"Proliferation_Escape", "CIN_DDR_Stress", "OIS_Barrier_Ortho"}.issubset(res.columns):
        res["Senescence_Escape_Index"] = res["Proliferation_Escape"] + res["CIN_DDR_Stress"] - res["OIS_Barrier_Ortho"]
    return res


def shapley_lmg_variance_partition(df: pd.DataFrame, y_col: str, blocks: dict[str, list[str]], n_boot: int = 500, seed: int = 42) -> tuple[pd.DataFrame, float]:
    """
    Exact Shapley / LMG (Lindeman-Merenda-Gold) R^2 decomposition across grouped
    hypothesis blocks (averages incremental R^2 over all K! permutations of blocks),
    plus bootstrap 95% confidence intervals.
    """
    all_cols = [y_col] + [c for cols in blocks.values() for c in cols]
    sub = df[all_cols].dropna().copy()
    # Standardize all numeric columns for numerical stability
    X_full = {}
    for bname, cols in blocks.items():
        mat = sub[cols].values.astype(float)
        sd = mat.std(axis=0)
        sd[sd == 0] = 1.0
        X_full[bname] = (mat - mat.mean(axis=0)) / sd
    y = sub[y_col].values.astype(float)
    y = (y - y.mean()) / (y.std() + 1e-12)
    n = len(y)

    block_names = list(blocks.keys())
    K = len(block_names)

    def calc_lmg_once(idx_arr):
        yb = y[idx_arr]
        yb = yb - yb.mean()
        sst = float(np.dot(yb, yb)) + 1e-12
        Xb = {bn: X_full[bn][idx_arr] for bn in block_names}
        # Cache R^2 for every subset bitmask 0..(2^K - 1) -> O(2^K) instead of O(K!) regressions!
        r2_cache = {0: 0.0}
        for mask in range(1, 1 << K):
            mats = [Xb[block_names[j]] for j in range(K) if (mask >> j) & 1]
            Xm = np.hstack(mats)
            Xm = np.column_stack([np.ones(len(yb)), Xm])
            beta, _, _, _ = np.linalg.lstsq(Xm, yb, rcond=None)
            resid = yb - Xm @ beta
            r2_cache[mask] = max(0.0, 1.0 - float(np.dot(resid, resid)) / sst)

        # Exact Shapley value for each block j using subset weights (|S|! (K-|S|-1)! / K!)
        import math
        fact = [math.factorial(i) for i in range(K + 1)]
        contrib = np.zeros(K)
        for j in range(K):
            bit = 1 << j
            for mask in range(1 << K):
                if mask & bit:
                    continue
                s = bin(mask).count("1")
                w = fact[s] * fact[K - s - 1] / fact[K]
                contrib[j] += w * (r2_cache[mask | bit] - r2_cache[mask])
        return contrib, r2_cache[(1 << K) - 1]

    base_idx = np.arange(n)
    point_c, total_r2 = calc_lmg_once(base_idx)

    # Unique (semi-partial) R^2 and marginal R^2 per block
    rng = np.random.default_rng(seed)
    boot_mat = np.zeros((n_boot, K))
    boot_tot = np.zeros(n_boot)
    for b in range(n_boot):
        bi = rng.integers(0, n, size=n)
        bc, bt = calc_lmg_once(bi)
        boot_mat[b] = bc
        boot_tot[b] = bt

    # Compute marginal R^2 (block alone) and unique semi-partial R^2 (drop-one)
    rows = []
    for j, bn in enumerate(block_names):
        # Marginal
        Xm = np.column_stack([np.ones(n), X_full[bn]])
        bm, _, _, _ = np.linalg.lstsq(Xm, y, rcond=None)
        r2_marg = max(0.0, 1.0 - float(np.dot(y - Xm @ bm, y - Xm @ bm)) / (float(np.dot(y, y)) + 1e-12))
        # Drop-one unique
        other_mats = [X_full[block_names[k]] for k in range(K) if k != j]
        Xo = np.column_stack([np.ones(n)] + other_mats)
        bo, _, _, _ = np.linalg.lstsq(Xo, y, rcond=None)
        r2_without = max(0.0, 1.0 - float(np.dot(y - Xo @ bo, y - Xo @ bo)) / (float(np.dot(y, y)) + 1e-12))
        # F-test p-value for adding this block last
        df_num = X_full[bn].shape[1]
        df_den = n - sum(X_full[k].shape[1] for k in block_names) - 1
        r2_uniq = max(0.0, total_r2 - r2_without)
        f_stat = (r2_uniq / df_num) / ((1.0 - total_r2) / max(df_den, 1))
        p_uniq = float(stats.f.sf(f_stat, df_num, max(df_den, 1)))

        rel_share = point_c[j] / (total_r2 + 1e-12) * 100.0
        boot_rel = boot_mat[:, j] / (boot_tot + 1e-12) * 100.0
        rows.append({
            "endpoint": y_col, "n_patients": n, "hypothesis_block": bn,
            "predictors": ",".join(blocks[bn]),
            "total_model_R2": total_r2,
            "lmg_R2": point_c[j],
            "lmg_R2_CI95_low": float(np.percentile(boot_mat[:, j], 2.5)),
            "lmg_R2_CI95_high": float(np.percentile(boot_mat[:, j], 97.5)),
            "relative_share_pct": rel_share,
            "rel_share_CI95_low": float(np.percentile(boot_rel, 2.5)),
            "rel_share_CI95_high": float(np.percentile(boot_rel, 97.5)),
            "marginal_R2": r2_marg,
            "unique_semipartial_R2": r2_uniq,
            "p_unique_Ftest": p_uniq,
        })
    return pd.DataFrame(rows), total_r2


def run_sem_path_mediation(df: pd.DataFrame, outcome_col: str, n_boot: int = 1000, seed: int = 42) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Fit recursive Structural Equation Model (SEM) with standardized path coefficients
    and 1,000-bootstrap indirect mediation effects testing the mechanistic cascade:
      Exogenous origins: Age (H0), LLPC_Armor (H1), Primary_NonHRD_GC (H2)
      Mediators: OIS_Escape (H4), APOBEC_CIN (H3), UPR_ROS (H5)
      Endogenous complexity: outcome_col (GCI / FGA / Breakpoints / TMB)
    """
    vars_needed = ["Age_z", "H1_LLPC_Clock_z", "H2_GC_Origin_z", "H4_OIS_Escape_z", "H3_APOBEC_CIN_z", "H5_UPR_ROS_z", outcome_col]
    sub = df[vars_needed].dropna().copy()
    # Re-standardize on analysis sample
    for c in vars_needed:
        sub[c] = (sub[c] - sub[c].mean()) / (sub[c].std() + 1e-12)

    eqs = [
        ("H4_OIS_Escape_z", ["Age_z", "H1_LLPC_Clock_z", "H2_GC_Origin_z"]),
        ("H3_APOBEC_CIN_z", ["Age_z", "H1_LLPC_Clock_z", "H2_GC_Origin_z", "H4_OIS_Escape_z"]),
        ("H5_UPR_ROS_z", ["Age_z", "H1_LLPC_Clock_z", "H2_GC_Origin_z", "H4_OIS_Escape_z"]),
        (outcome_col, ["Age_z", "H1_LLPC_Clock_z", "H2_GC_Origin_z", "H4_OIS_Escape_z", "H3_APOBEC_CIN_z", "H5_UPR_ROS_z"]),
    ]
    path_rows = []
    betas = {}
    for dep, preds in eqs:
        X = sm.add_constant(sub[preds])
        fit = sm.OLS(sub[dep], X).fit()
        for p in preds:
            betas[(p, dep)] = float(fit.params[p])
            path_rows.append({
                "outcome": outcome_col, "from": p, "to": dep, "n": len(sub),
                "std_beta": float(fit.params[p]), "se": float(fit.bse[p]),
                "t_stat": float(fit.tvalues[p]), "p_value": float(fit.pvalues[p]),
                "eq_R2": float(fit.rsquared),
            })

    # Bootstrap indirect mediation paths (origin -> mediator -> complexity)
    rng = np.random.default_rng(seed)
    arr = sub.values
    col_i = {c: i for i, c in enumerate(vars_needed)}

    def fit_paths_fast(mat):
        res = {}
        for dep, preds in eqs:
            yi = mat[:, col_i[dep]]
            Xi = np.column_stack([np.ones(len(yi))] + [mat[:, col_i[p]] for p in preds])
            b, _, _, _ = np.linalg.lstsq(Xi, yi, rcond=None)
            for k, p in enumerate(preds):
                res[(p, dep)] = float(b[k + 1])
        return res

    med_specs = [
        ("H1_LLPC_Clock_z -> H4_OIS_Escape_z -> Complexity", lambda b: b[("H1_LLPC_Clock_z", "H4_OIS_Escape_z")] * b[("H4_OIS_Escape_z", outcome_col)]),
        ("H1_LLPC_Clock_z -> H3_APOBEC_CIN_z -> Complexity", lambda b: b[("H1_LLPC_Clock_z", "H3_APOBEC_CIN_z")] * b[("H3_APOBEC_CIN_z", outcome_col)]),
        ("H1_LLPC_Clock_z -> H5_UPR_ROS_z -> Complexity", lambda b: b[("H1_LLPC_Clock_z", "H5_UPR_ROS_z")] * b[("H5_UPR_ROS_z", outcome_col)]),
        ("H2_GC_Origin_z -> H3_APOBEC_CIN_z -> Complexity", lambda b: b[("H2_GC_Origin_z", "H3_APOBEC_CIN_z")] * b[("H3_APOBEC_CIN_z", outcome_col)]),
        ("H2_GC_Origin_z -> H4_OIS_Escape_z -> Complexity", lambda b: b[("H2_GC_Origin_z", "H4_OIS_Escape_z")] * b[("H4_OIS_Escape_z", outcome_col)]),
        ("H4_OIS_Escape_z -> H3_APOBEC_CIN_z -> Complexity", lambda b: b[("H4_OIS_Escape_z", "H3_APOBEC_CIN_z")] * b[("H3_APOBEC_CIN_z", outcome_col)]),
        ("Age_z -> H3_APOBEC_CIN_z -> Complexity", lambda b: b[("Age_z", "H3_APOBEC_CIN_z")] * b[("H3_APOBEC_CIN_z", outcome_col)]),
    ]
    boot_meds = {name: np.zeros(n_boot) for name, _ in med_specs}
    for it in range(n_boot):
        idx = rng.integers(0, len(sub), size=len(sub))
        bm = fit_paths_fast(arr[idx])
        for name, fn in med_specs:
            boot_meds[name][it] = fn(bm)

    med_rows = []
    for name, fn in med_specs:
        pt = fn(betas)
        lo, hi = np.percentile(boot_meds[name], [2.5, 97.5])
        p_emp = 2.0 * min(np.mean(boot_meds[name] <= 0), np.mean(boot_meds[name] >= 0))
        med_rows.append({
            "outcome": outcome_col, "mediation_path": name, "n": len(sub),
            "indirect_effect": pt, "CI95_low": float(lo), "CI95_high": float(hi),
            "boot_p": float(max(p_emp, 1.0 / n_boot)),
            "significant_95CI": bool((lo > 0) or (hi < 0)),
        })
    return pd.DataFrame(path_rows), pd.DataFrame(med_rows)


def run_commpass_wp5():
    print("\n=== [WP5-A] MMRF-CoMMpass Paired Multi-Omics: Subtypes, H1-H5 Variance Partitioning & SEM ===", flush=True)
    f_gen = DATA_DERIVED / "wp1_commpass_patient_genomics.tsv"
    f_tpm = find_repo_file("MMRF_CoMMpass", "MMRF_CoMMpass_rnaseq_tpm.pkl")
    f_man = find_repo_file("MMRF_CoMMpass", "MMRF_CoMMpass_rnaseq_manifest.tsv")
    if not f_gen.exists() or not f_tpm:
        print("  [WAIT] CoMMpass paired genomics or RNA-seq TPM not ready yet.", flush=True)
        return None

    gen = pd.read_csv(f_gen, sep="\t")
    tpm = pd.read_pickle(f_tpm)
    man = pd.read_csv(f_man, sep="\t")
    print(f"  Loaded CoMMpass TPM: {tpm.shape}, Genomics: {gen.shape}", flush=True)

    # Map RNA-seq columns to baseline submitter_id (prefer _1_BM primary baseline)
    col_to_sub = {}
    for _, r in man.iterrows():
        skey = str(r["sample_submitter_id"]) if pd.notna(r["sample_submitter_id"]) else str(r["submitter_id"])
        is_b = ("_1_BM" in skey) or ("_1_PB" in skey) or ("Primary" in str(r.get("sample_type", "")))
        col_to_sub[skey] = (str(r["submitter_id"]), is_b)
    # Pick one primary RNA column per submitter_id (handles both direct GDC & Xena GDC Hub sample barcodes)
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
    rna_cols = [picked[s][0] for s in sub_ids]
    log_tpm = np.log2(tpm[rna_cols].astype(float) + 1.0)
    log_tpm.columns = sub_ids

    # Include WP2 pure Normal LLPC reference signature
    mods = dict(GENE_MODULES)
    ref_f = DATA_DERIVED / "wp2_llpc_reference_signature.tsv"
    if ref_f.exists():
        rdf = pd.read_csv(ref_f, sep="\t")
        mods["LLPC_Maturation_Up"] = rdf.loc[rdf["direction"] == "LLPC_Up", "gene"].tolist()
        mods["PB_Early_Up"] = rdf.loc[rdf["direction"] == "PB_Up", "gene"].tolist()

    sc_rna = singscore_df(log_tpm, mods)
    if "LLPC_Maturation_Up" in sc_rna and "PB_Early_Up" in sc_rna:
        sc_rna["LLPC_Maturation_Index"] = sc_rna["LLPC_Maturation_Up"] - sc_rna["PB_Early_Up"]

    # Call canonical RNA-seq Translocation / TC Subtypes (standard MMRF/UAMS outlier spikes!)
    # t(4;14): NSD2/WHSC1 & FGFR3 spike; t(11;14): CCND1 spike; MAF: MAF or MAFB spike
    def get_expr(g):
        return log_tpm.loc[g] if g in log_tpm.index else pd.Series(0.0, index=log_tpm.columns)

    sc_rna["expr_FGFR3"] = get_expr("FGFR3")
    sc_rna["expr_NSD2"] = get_expr("NSD2") if "NSD2" in log_tpm.index else get_expr("WHSC1")
    sc_rna["expr_CCND1"] = get_expr("CCND1")
    sc_rna["expr_MAF"] = get_expr("MAF")
    sc_rna["expr_MAFB"] = get_expr("MAFB")
    sc_rna["expr_MYC"] = get_expr("MYC")
    sc_rna["expr_APOBEC3B"] = get_expr("APOBEC3B")
    sc_rna["expr_APOBEC3A"] = get_expr("APOBEC3A")
    sc_rna["expr_MCL1"] = get_expr("MCL1")
    sc_rna["expr_BCL2"] = get_expr("BCL2")
    sc_rna["expr_TNFRSF17"] = get_expr("TNFRSF17")

    # Merge Genomics + RNA-seq
    mm = gen.merge(sc_rna, left_on="submitter_id", right_index=True, how="inner")
    print(f"  Paired CoMMpass Multi-Omic Cohort (Genomics + RNA-seq): n = {len(mm)}", flush=True)

    # Define canonical MM molecular subtypes (mutually exclusive priority: t(4;14) > MAF > t(11;14) > HRD > Other)
    is_t414 = (mm["expr_FGFR3"] > 4.0) | ((mm["expr_NSD2"] > mm["expr_NSD2"].quantile(0.87)) & (mm["HRD"] == 0))
    is_maf = (mm["expr_MAF"] > 6.5) | (mm["expr_MAFB"] > 6.5)
    is_t1114 = (mm["expr_CCND1"] > 6.5) & (~is_t414) & (~is_maf) & (mm["HRD"] != 1)
    mm["MM_subtype"] = np.where(is_t414, "t(4;14)_NSD2",
                       np.where(is_maf, "t(14;16/20)_MAF",
                       np.where(is_t1114, "t(11;14)_CCND1",
                       np.where(mm["HRD"] == 1, "Hyperdiploid", "Other_NonHRD"))))
    mm["is_primary_IGH_tx"] = mm["MM_subtype"].isin(["t(4;14)_NSD2", "t(14;16/20)_MAF", "t(11;14)_CCND1"]).astype(int)
    print("  MM Molecular Subtype counts:", mm["MM_subtype"].value_counts().to_dict(), flush=True)

    # Construct Complexity Endpoints (Y1-Y4)
    mm["log_TMB"] = np.log1p(mm["n_nonsyn"])
    mm["log_Breakpoints"] = np.log1p(mm["n_wgs_breakpoints"])
    mm["FGA_pct"] = mm["FGA"] * 100.0
    # Composite Genomic Complexity Index (GCI): standardized mean of log_TMB, FGA, log_Breakpoints, n_driver_muts
    gci_parts = ["log_TMB", "FGA", "log_Breakpoints", "n_driver_muts"]
    z_parts = mm[gci_parts].apply(lambda s: (s - s.mean()) / (s.std() + 1e-12))
    mm["GCI_Composite"] = z_parts.mean(axis=1)

    # Construct clean H1-H5 predictor blocks (strictly pre-specified!)
    mm["log_SBS5"] = np.log1p(mm["cnt_SBS5"].fillna(0))
    mm["log_SBS1"] = np.log1p(mm["cnt_SBS1"].fillna(0))
    mm["log_APOBEC"] = np.log1p(mm["cnt_APOBEC"].fillna(0))
    mm["log_GC_AID"] = np.log1p(mm["cnt_GC_AID"].fillna(0))
    mm["log_SBS18"] = np.log1p(mm["cnt_SBS18"].fillna(0))
    mm["prop_SBS5_c"] = mm["prop_SBS5"].fillna(mm["prop_SBS5"].median())
    mm["prop_APOBEC_c"] = mm["prop_APOBEC"].fillna(0.0)
    mm["prop_GC_AID_c"] = mm["prop_GC_AID"].fillna(0.0)
    mm["prop_SBS18_c"] = mm["prop_SBS18"].fillna(0.0)

    # Save full paired multi-omic patient table!
    mm.to_csv(DATA_DERIVED / "wp5_commpass_paired_multiomics.tsv", sep="\t", index=False)

    # Subtype summary table
    sub_cols = ["age_years", "tmb_nonsyn_38Mb", "n_driver_muts", "FGA", "n_wgs_breakpoints",
                "chromothripsis_like", "prop_SBS5", "prop_APOBEC", "prop_GC_AID", "prop_SBS18",
                "LLPC_Identity", "LLPC_Survival", "UPR_ER_Stress", "ROS_Oxidative_Stress",
                "OIS_Barrier_Ortho", "Proliferation_Escape", "CIN_DDR_Stress", "OIS_escape_genomic", "GCI_Composite"]
    sub_sum = mm.groupby("MM_subtype")[sub_cols].agg(["count", "mean", "median"])
    sub_sum.to_csv(TABLES_DIR / "Table_WP5_CoMMpass_MM_Subtypes_Summary.tsv", sep="\t")
    print("\n  [CoMMpass MM Molecular Subtypes] medians:", flush=True)
    print(mm.groupby("MM_subtype")[["tmb_nonsyn_38Mb", "FGA", "n_wgs_breakpoints", "chromothripsis_like", "prop_APOBEC", "LLPC_Identity", "OIS_escape_genomic", "GCI_Composite"]].median().round(3).to_string(), flush=True)

    # --- EXACT SHAPLEY/LMG VARIANCE PARTITIONING (6 hypothesis blocks, all 720 permutations + 500 bootstraps) ---
    # Note: To avoid circularity when predicting TMB/GCI, we use PROPORTIONS (not absolute mutation counts!)
    # and independent transcriptomic/structural predictors!
    blocks_structural = {
        "H0_Host_Age": ["age_years"],
        "H1_LLPC_Longevity": ["LLPC_Identity", "LLPC_Survival", "LLPC_Maturation_Index", "prop_SBS5_c"],
        "H2_GC_Origin_Primary": ["is_primary_IGH_tx", "HRD", "prop_GC_AID_c", "GC_AID_APOBEC"],
        "H3_APOBEC_CIN_Burst": ["prop_APOBEC_c", "expr_APOBEC3B", "CIN_DDR_Stress"],
        "H4_OIS_Senescence_Escape": ["OIS_escape_genomic", "OIS_Barrier_Ortho", "Proliferation_Escape", "TP53_biallelic_or_hit"],
        "H5_UPR_ROS_Secretory": ["UPR_ER_Stress", "ROS_Oxidative_Stress", "prop_SBS18_c"],
    }
    vp_dfs = []
    for ep in ["GCI_Composite", "FGA", "log_Breakpoints", "log_TMB", "chromothripsis_like"]:
        # For FGA/HRD circularity sensitivity: when endpoint is FGA, also run a clean non-HRD-free check;
        # here HRD is explicitly H2 primary chromosomal initiation vs non-HRD IGH translocation!
        vdf, tot_r2 = shapley_lmg_variance_partition(mm, ep, blocks_structural, n_boot=500)
        vp_dfs.append(vdf)
        print(f"\n  [Shapley/LMG Variance Partition -> {ep}] Total R^2 = {tot_r2:.4f} (n={vdf['n_patients'].iloc[0]}):", flush=True)
        print(vdf[["hypothesis_block", "lmg_R2", "relative_share_pct", "rel_share_CI95_low", "rel_share_CI95_high", "p_unique_Ftest"]].round(4).to_string(index=False), flush=True)
    vp_all = pd.concat(vp_dfs, ignore_index=True)
    vp_all.to_csv(TABLES_DIR / "Table_WP5_CoMMpass_H1_H5_Shapley_VariancePartition.tsv", sep="\t", index=False)

    # Sensitivity check: Exclude HRD from H2 when predicting FGA & GCI (purely molecular/transcriptomic + primary Tx + SBS predictors!)
    blocks_no_hrd = dict(blocks_structural)
    blocks_no_hrd["H2_GC_Origin_Primary"] = ["is_primary_IGH_tx", "prop_GC_AID_c", "GC_AID_APOBEC"]
    vp_sens_dfs = []
    for ep in ["GCI_Composite", "FGA", "log_Breakpoints", "log_TMB"]:
        vdf_s, tot_s = shapley_lmg_variance_partition(mm, ep, blocks_no_hrd, n_boot=300)
        vdf_s["model_spec"] = "No_HRD_Sensitivity"
        vp_sens_dfs.append(vdf_s)
    pd.concat(vp_sens_dfs, ignore_index=True).to_csv(TABLES_DIR / "Table_WP5_CoMMpass_Shapley_Sensitivity_NoHRD.tsv", sep="\t", index=False)

    # --- SEM PATH & CAUSAL MEDIATION MODEL ---
    def z(s): return (s - s.mean()) / (s.std() + 1e-12)
    mm["Age_z"] = z(mm["age_years"])
    mm["H1_LLPC_Clock_z"] = (z(mm["LLPC_Identity"]) + z(mm["LLPC_Survival"]) + z(mm["prop_SBS5_c"])) / 3.0
    mm["H2_GC_Origin_z"] = (z(mm["is_primary_IGH_tx"]) + z(mm["prop_GC_AID_c"])) / 2.0
    mm["H3_APOBEC_CIN_z"] = (z(mm["prop_APOBEC_c"]) + z(mm["expr_APOBEC3B"]) + z(mm["CIN_DDR_Stress"])) / 3.0
    mm["H4_OIS_Escape_z"] = (z(mm["OIS_escape_genomic"]) + z(mm["Proliferation_Escape"]) - z(mm["OIS_Barrier_Ortho"])) / 3.0
    mm["H5_UPR_ROS_z"] = (z(mm["UPR_ER_Stress"]) + z(mm["ROS_Oxidative_Stress"]) + z(mm["prop_SBS18_c"])) / 3.0

    sem_paths_all, sem_meds_all = [], []
    for ep in ["GCI_Composite", "log_Breakpoints", "log_TMB", "FGA"]:
        p_df, m_df = run_sem_path_mediation(mm, ep, n_boot=1000)
        sem_paths_all.append(p_df)
        sem_meds_all.append(m_df)
    pd.concat(sem_paths_all, ignore_index=True).to_csv(TABLES_DIR / "Table_WP5_CoMMpass_SEM_Paths.tsv", sep="\t", index=False)
    med_all = pd.concat(sem_meds_all, ignore_index=True)
    med_all.to_csv(TABLES_DIR / "Table_WP5_CoMMpass_SEM_Mediation.tsv", sep="\t", index=False)
    print("\n  [SEM Causal Mediation -> GCI_Composite]:", flush=True)
    print(med_all[med_all["outcome"] == "GCI_Composite"][["mediation_path", "indirect_effect", "CI95_low", "CI95_high", "boot_p", "significant_95CI"]].round(4).to_string(index=False), flush=True)

    # --- MULTIVARIABLE SURVIVAL ANALYSIS IN MMRF-COMMPASS ---
    surv_df = mm[["submitter_id", "os_days", "os_event", "age_years", "iss_stage",
                  "GCI_Composite", "chromothripsis_like", "OIS_escape_genomic",
                  "Senescence_Escape_Index", "LLPC_Identity", "prop_APOBEC_c", "CN_gain_1q", "CN_del_17p"]].copy()
    surv_df["os_months"] = pd.to_numeric(surv_df["os_days"], errors="coerce") / 30.4375
    surv_df["os_event"] = pd.to_numeric(surv_df["os_event"], errors="coerce")
    surv_df["iss_num"] = surv_df["iss_stage"].astype(str).map({"Stage I": 1, "Stage II": 2, "Stage III": 3, "I": 1, "II": 2, "III": 3})
    surv_clean = surv_df.dropna(subset=["os_months", "os_event", "age_years", "GCI_Composite"]).copy()
    surv_clean = surv_clean[surv_clean["os_months"] > 0]
    cox_rows = []
    # Univariate Cox (standardize continuous predictors per 1-SD; keep binary indicators 0/1)
    binary_cols = {"chromothripsis_like", "OIS_escape_genomic"}
    for col in ["GCI_Composite", "chromothripsis_like", "Senescence_Escape_Index", "OIS_escape_genomic", "LLPC_Identity", "prop_APOBEC_c"]:
        s = surv_clean[["os_months", "os_event", col]].dropna().copy()
        unit = "Binary (1 vs 0)"
        if col not in binary_cols:
            s[col] = (s[col] - s[col].mean()) / (s[col].std() + 1e-12)
            unit = "Per 1-SD"
        cph = CoxPHFitter()
        cph.fit(s, duration_col="os_months", event_col="os_event")
        cox_rows.append({
            "model": "Univariate_OS", "predictor": col, "unit": unit, "n": len(s), "events": int(s["os_event"].sum()),
            "HR": float(np.exp(cph.params_[col])),
            "CI95_low": float(np.exp(cph.confidence_intervals_.loc[col].iloc[0])),
            "CI95_high": float(np.exp(cph.confidence_intervals_.loc[col].iloc[1])),
            "p_value": float(cph.summary.loc[col, "p"]),
            "C_index": float(cph.concordance_index_),
        })
    # Multivariable Cox adjusted for Age + ISS
    mv_cols = ["os_months", "os_event", "age_years", "iss_num", "GCI_Composite", "Senescence_Escape_Index", "LLPC_Identity"]
    smv = surv_clean[mv_cols].dropna().copy()
    for c in ["GCI_Composite", "Senescence_Escape_Index", "LLPC_Identity"]:
        smv[c] = (smv[c] - smv[c].mean()) / (smv[c].std() + 1e-12)
    if len(smv) >= 50:
        cph_mv = CoxPHFitter()
        cph_mv.fit(smv, duration_col="os_months", event_col="os_event")
        for col in ["age_years", "iss_num", "GCI_Composite", "Senescence_Escape_Index", "LLPC_Identity"]:
            unit = "Per year" if col == "age_years" else ("Per ISS stage" if col == "iss_num" else "Per 1-SD")
            cox_rows.append({
                "model": "Multivariable_OS_Age_ISS_Adjusted", "predictor": col, "unit": unit, "n": len(smv), "events": int(smv["os_event"].sum()),
                "HR": float(np.exp(cph_mv.params_[col])),
                "CI95_low": float(np.exp(cph_mv.confidence_intervals_.loc[col].iloc[0])),
                "CI95_high": float(np.exp(cph_mv.confidence_intervals_.loc[col].iloc[1])),
                "p_value": float(cph_mv.summary.loc[col, "p"]),
                "C_index": float(cph_mv.concordance_index_),
            })
    cox_df = pd.DataFrame(cox_rows)
    cox_df.to_csv(TABLES_DIR / "Table_WP6_CoMMpass_Cox_Survival.tsv", sep="\t", index=False)
    print("\n  [CoMMpass Cox OS Validation]:", flush=True)
    print(cox_df.round(4).to_string(index=False), flush=True)
    return mm


def run_cllmap_wp5_comparator():
    print("\n=== [WP5-B] Parallel CLLmap Paired Multi-Omic Comparator (RNA-seq + Genomics + epiCMIT + IGHV) ===", flush=True)
    f_cll = DATA_DERIVED / "wp1_cllmap_patient_genomics.tsv"
    f_rna = find_repo_file("CLL-1100 project", "cllmap_rnaseq_tpms_full.tsv.gz")
    if not f_cll.exists() or not f_rna:
        print("  [SKIP] CLLmap files missing.", flush=True)
        return None
    cll = pd.read_csv(f_cll, sep="\t")
    rna = pd.read_csv(f_rna, sep="\t", low_memory=False)
    # Identify gene symbol column
    sym_col = [c for c in rna.columns if c.lower() in ("description", "gene_name", "symbol", "hgnc_symbol")][0]
    id_cols = [c for c in rna.columns[:3] if c in ("Name", "Description", "gene_id", "gene_name")]
    samp_cols = [c for c in rna.columns if c not in id_cols]
    rna_mat = rna.set_index(sym_col)[samp_cols].apply(pd.to_numeric, errors="coerce")
    rna_mat = rna_mat.groupby(level=0).mean()
    log_rna = np.log2(rna_mat.clip(lower=0) + 1.0)
    # Match patient IDs (CLLmap sample IDs often start with patient ID e.g. GCLL-0001-RNA -> GCLL-0001)
    cll_ids = set(cll["Samples"].astype(str))
    col_map = {}
    for c in log_rna.columns:
        cs = str(c)
        if cs in cll_ids:
            col_map[cs] = cs
        else:
            # match prefix matching patient ID
            parts = cs.split("-")
            if len(parts) >= 2 and "-".join(parts[:2]) in cll_ids:
                col_map["-".join(parts[:2])] = cs
    matched_pids = sorted(col_map.keys())
    log_rna_m = log_rna[[col_map[p] for p in matched_pids]].copy()
    log_rna_m.columns = matched_pids

    mods = dict(GENE_MODULES)
    ref_f = DATA_DERIVED / "wp2_llpc_reference_signature.tsv"
    if ref_f.exists():
        rdf = pd.read_csv(ref_f, sep="\t")
        mods["LLPC_Maturation_Up"] = rdf.loc[rdf["direction"] == "LLPC_Up", "gene"].tolist()
        mods["PB_Early_Up"] = rdf.loc[rdf["direction"] == "PB_Up", "gene"].tolist()
    sc_cll = singscore_df(log_rna_m, mods)
    if "LLPC_Maturation_Up" in sc_cll and "PB_Early_Up" in sc_cll:
        sc_cll["LLPC_Maturation_Index"] = sc_cll["LLPC_Maturation_Up"] - sc_cll["PB_Early_Up"]

    cll_m = cll.merge(sc_cll, left_on="Samples", right_index=True, how="inner")
    print(f"  Paired CLLmap Multi-Omic Cohort (Genomics + RNA-seq): n = {len(cll_m)}", flush=True)

    cll_m["log_TMB"] = np.log1p(cll_m["tmb_nonsyn"])
    cll_m["log_CNV"] = np.log1p(cll_m["n_cnv_events"])
    cll_m["GCI_CLL"] = (
        (cll_m["log_TMB"] - cll_m["log_TMB"].mean()) / (cll_m["log_TMB"].std() + 1e-12) +
        (cll_m["log_CNV"] - cll_m["log_CNV"].mean()) / (cll_m["log_CNV"].std() + 1e-12) +
        (cll_m["n_driver_muts"] - cll_m["n_driver_muts"].mean()) / (cll_m["n_driver_muts"].std() + 1e-12)
    ) / 3.0
    cll_m["is_IGHV_mut"] = (cll_m["CLI_ighv_mut"] == "mutated").astype(int)
    cll_m.to_csv(DATA_DERIVED / "wp5_cllmap_paired_multiomics.tsv", sep="\t", index=False)

    # Parallel Shapley/LMG Variance Partitioning inside CLL!
    blocks_cll = {
        "H0_Host_Age": ["age"],
        "H1_Origin_Clock_epiCMIT": ["CLI_epiCMIT", "LLPC_Identity", "LLPC_Survival"],
        "H2_GC_SHM_IGHV": ["SHM_pct", "is_IGHV_mut", "GC_AID_APOBEC"],
        "H3_CIN_DDR": ["CIN_DDR_Stress"],
        "H4_OIS_Senescence_Escape": ["OIS_escape_hit", "OIS_Barrier_Ortho", "Proliferation_Escape"],
        "H5_UPR_ROS_Secretory": ["UPR_ER_Stress", "ROS_Oxidative_Stress"],
    }
    vp_cll_dfs = []
    for ep in ["GCI_CLL", "log_CNV", "log_TMB"]:
        vdf, tot_r2 = shapley_lmg_variance_partition(cll_m, ep, blocks_cll, n_boot=500)
        vp_cll_dfs.append(vdf)
        print(f"\n  [CLLmap Shapley/LMG Variance Partition -> {ep}] Total R^2 = {tot_r2:.4f} (n={vdf['n_patients'].iloc[0]}):", flush=True)
        print(vdf[["hypothesis_block", "lmg_R2", "relative_share_pct", "p_unique_Ftest"]].round(4).to_string(index=False), flush=True)
    pd.concat(vp_cll_dfs, ignore_index=True).to_csv(TABLES_DIR / "Table_WP5_CLLmap_H1_H5_Shapley_VariancePartition.tsv", sep="\t", index=False)
    return cll_m


if __name__ == "__main__":
    run_commpass_wp5()
    run_cllmap_wp5_comparator()
    print("\n=== [WP5] COMPLETE ===", flush=True)
