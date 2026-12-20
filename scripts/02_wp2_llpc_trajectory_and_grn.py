"""
Script 02 (WP2): Unified Normal B -> PB -> SLPC -> CD19- LLPC Maturation & Longevity
Coordinate System, Single-Cell Reference Validation (GSE230705 + GSE193531), and
CollecTRI GRN Decomposition (Inherited LLPC Programs vs Malignant Hijacking).

All outputs saved cleanly under branch1_pan_bcell_complexity/results/tables/ and data_derived/.
"""
import os, sys, gzip, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats, sparse
import scanpy as sc

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import (
    OMICS_REPOS, DATA_DERIVED, TABLES_DIR, GENE_MODULES,
    find_repo_file, find_repo_files
)


def score_modules_matrix(expr_df: pd.DataFrame, modules: dict[str, list[str]]) -> pd.DataFrame:
    """
    Compute Z-scored gene module scores (genes x samples -> samples x modules).
    Each gene is standardized across samples (mean=0, sd=1) before module averaging
    to prevent single ultra-high-expression genes from dominating.
    """
    genes_avail = set(expr_df.index)
    # Standardize each gene across samples
    mu = expr_df.mean(axis=1)
    sd = expr_df.std(axis=1).replace(0, np.nan)
    z_df = expr_df.sub(mu, axis=0).div(sd, axis=0)
    out = {}
    for mname, glist in modules.items():
        g = [x for x in glist if x in genes_avail]
        if len(g) >= 3:
            out[mname] = z_df.loc[g].mean(axis=0)
        else:
            out[mname] = pd.Series(np.nan, index=expr_df.columns)
    res = pd.DataFrame(out)
    # Orthogonalize OIS_Senescence_Barrier against LLPC_Identity (residualization)
    if "OIS_Senescence_Barrier" in res.columns and "LLPC_Identity" in res.columns:
        valid = res[["OIS_Senescence_Barrier", "LLPC_Identity"]].dropna()
        if len(valid) > 5:
            slope, intercept, _, _, _ = stats.linregress(valid["LLPC_Identity"], valid["OIS_Senescence_Barrier"])
            res["OIS_Barrier_Ortho"] = res["OIS_Senescence_Barrier"] - (slope * res["LLPC_Identity"] + intercept)
    return res


def load_collectri() -> pd.DataFrame:
    f = find_repo_file("CollecTRI", "omnipath_collectri.tsv")
    if f is None:
        f = find_repo_file("CollecTRI", "*collectri*.tsv")
    df = pd.read_csv(f, sep="\t", low_memory=False)
    # Derive signed weight: +1 stimulation, -1 inhibition
    df["mor"] = np.where(df["consensus_inhibition"].astype(str).str.lower() == "true", -1.0, 1.0)
    net = df[["source_genesymbol", "target_genesymbol", "mor"]].dropna()
    net = net.groupby(["source_genesymbol", "target_genesymbol"], as_index=False)["mor"].mean()
    return net


def compute_collectri_activities(expr_df: pd.DataFrame, net: pd.DataFrame, min_targets: int = 10) -> pd.DataFrame:
    """
    Compute signed weighted-mean TF regulon activities (samples x TFs) from genes x samples matrix.
    """
    genes = set(expr_df.index)
    sub = net[net["target_genesymbol"].isin(genes)].copy()
    tf_counts = sub.groupby("source_genesymbol").size()
    keep_tfs = tf_counts[tf_counts >= min_targets].index
    sub = sub[sub["source_genesymbol"].isin(keep_tfs)]

    # Z-score genes across samples
    mu = expr_df.mean(axis=1)
    sd = expr_df.std(axis=1).replace(0, np.nan)
    z_df = expr_df.sub(mu, axis=0).div(sd, axis=0).fillna(0.0)

    # Build sparse TF x gene weight matrix normalized by L1 norm
    tfs = sorted(keep_tfs)
    tf_idx = {t: i for i, t in enumerate(tfs)}
    g_list = list(z_df.index)
    g_idx = {g: i for i, g in enumerate(g_list)}

    rows = sub["source_genesymbol"].map(tf_idx).values
    cols = sub["target_genesymbol"].map(g_idx).values
    vals = sub["mor"].values.astype(np.float64)
    W = sparse.csr_matrix((vals, (rows, cols)), shape=(len(tfs), len(g_list)))
    row_norms = np.array(np.abs(W).sum(axis=1)).ravel()
    row_norms[row_norms == 0] = 1.0
    W = sparse.diags(1.0 / row_norms) @ W

    act = W @ z_df.values  # TFs x samples
    return pd.DataFrame(act.T, index=expr_df.columns, columns=tfs)


def parse_gse175384_stage(title: str, diag: str) -> tuple[str, int, str]:
    """Return (fine_stage, normal_order, isotype_group)."""
    t = str(title)
    if diag == "MGUS":
        return "MGUS", 6, "Neoplastic"
    if diag == "AL amyloidosis":
        return "AL", 7, "Neoplastic"
    if diag == "Multiple myeloma":
        return "MM", 8, "Neoplastic"
    # Healthy adult FACS-sorted subpopulations
    if "Plasmablasts" in t:
        iso = "IgM" if "IgM" in t else "Switched_IgG_IgA"
        return "Normal_PB", 1, iso
    if "Circulating_PCs" in t:
        iso = "IgM" if "IgM" in t else "Switched_IgG_IgA"
        return "Normal_CircPC", 2, iso
    if "CD39posCD19pos" in t:
        return "Normal_BM_SLPC_CD39p", 3, "BM_CD19p"
    if "CD39negCD19pos" in t:
        return "Normal_BM_SLPC_CD19p", 4, "BM_CD19p"
    if "CD19negCD81pos" in t:
        return "Normal_BM_IntPC_CD19n", 5, "BM_CD19n"
    if "CD19negCD81neg" in t:
        return "Normal_BM_LLPC_CD19nCD81n", 6, "BM_LLPC"
    return "Other", 99, "Other"


def run_part_a_gse175384(net: pd.DataFrame):
    print("\n=== [WP2-A] FACS-Purified Normal PC Maturation -> MGUS -> AL -> MM (GSE175384, n=111) ===", flush=True)
    f_cnt = find_repo_file("GSE175384", "*Counts*.txt.gz")
    f_clin = find_repo_file("GSE175384", "*clinical_table.tsv")
    cnt = pd.read_csv(f_cnt, sep="\t", index_col=0)
    clin = pd.read_csv(f_clin, sep="\t")
    clin["sample_key"] = clin["Sample_title"].str.split("_").str[0]

    # Map Ensembl IDs to gene symbols if needed
    first_idx = str(cnt.index[0])
    if first_idx.startswith("ENSG"):
        f_gmap = find_repo_file("HGNC_Gene_Annotation", "*") or find_repo_file("Ensembl_GRCh38_96", "*")
        # Try Ensembl GTF or GENCODE or MMRF gene annotation or HGNC
        ens_map = {}
        hgnc_files = find_repo_files("HGNC_Gene_Annotation", "*.tsv") + find_repo_files("HGNC_Gene_Annotation", "*.txt") + find_repo_files("HGNC_Gene_Annotation", "*.csv")
        for hf in hgnc_files:
            try:
                dh = pd.read_csv(hf, sep="\t" if hf.suffix != ".csv" else ",", low_memory=False)
                ec = [c for c in dh.columns if "ensembl" in c.lower()]
                sc_ = [c for c in dh.columns if c.lower() in ["symbol", "hgnc_symbol", "gene_name", "approved_symbol"]]
                if ec and sc_:
                    sub = dh[[ec[0], sc_[0]]].dropna()
                    for e, s in zip(sub[ec[0]], sub[sc_[0]]):
                        ens_map[str(e).split(".")[0]] = str(s)
                    break
            except Exception:
                pass
        if not ens_map:
            # fallback: check Ensembl_GRCh38_96
            for ef in find_repo_files("Ensembl_GRCh38_96", "*"):
                if ef.suffix in [".tsv", ".csv", ".txt"]:
                    try:
                        de = pd.read_csv(ef, sep="\t" if ef.suffix != ".csv" else ",", low_memory=False)
                        ec = [c for c in de.columns if "gene_id" in c.lower() or "ensembl" in c.lower()]
                        sc_ = [c for c in de.columns if "gene_name" in c.lower() or "symbol" in c.lower()]
                        if ec and sc_:
                            for e, s in zip(de[ec[0]], de[sc_[0]]):
                                ens_map[str(e).split(".")[0]] = str(s)
                            break
                    except Exception:
                        pass
        print(f"  Mapped Ensembl IDs using {len(ens_map)} reference pairs", flush=True)
        cnt.index = [ens_map.get(str(x).split(".")[0], str(x)) for x in cnt.index]
        cnt = cnt.groupby(level=0).sum()

    # Align columns
    common = [c for c in clin["sample_key"] if c in cnt.columns]
    clin = clin[clin["sample_key"].isin(common)].copy().set_index("sample_key").loc[common]
    cnt = cnt[common]

    # log2(CPM + 1)
    lib = cnt.sum(axis=0).replace(0, 1)
    cpm = cnt.div(lib, axis=1) * 1e6
    log_cpm = np.log2(cpm + 1.0)
    # Filter expressed genes (>=1 CPM in >=5 samples)
    keep = (cpm >= 1.0).sum(axis=1) >= 5
    log_cpm = log_cpm.loc[keep]
    print(f"  GSE175384 normalized matrix: {log_cpm.shape}", flush=True)

    # Annotate stages
    parsed = [parse_gse175384_stage(t, d) for t, d in zip(clin["Sample_title"], clin["char_diagnosis"])]
    clin["fine_stage"] = [p[0] for p in parsed]
    clin["maturation_rank"] = [p[1] for p in parsed]
    clin["isotype_group"] = [p[2] for p in parsed]
    print("  Stage counts:", clin["fine_stage"].value_counts().to_dict(), flush=True)

    # Derive pure Normal LLPC Maturation Signature strictly from Healthy Adult cells ONLY (n=41)
    ha_mask = clin["char_diagnosis"] == "Healthy adult"
    ha_expr = log_cpm.loc[:, ha_mask]
    ha_ranks = clin.loc[ha_mask, "maturation_rank"].values
    pb_cols = clin.index[clin["fine_stage"] == "Normal_PB"]
    llpc_cols = clin.index[clin["fine_stage"] == "Normal_BM_LLPC_CD19nCD81n"]

    # Exclude cell cycle genes from maturation signature so longevity != anti-proliferation
    cc_genes = set(GENE_MODULES["Proliferation_Escape"] + GENE_MODULES["CIN_DDR_Stress"])
    rows_sig = []
    for g in ha_expr.index:
        vals = ha_expr.loc[g].values
        if np.std(vals) < 0.15:
            continue
        rho, pval = stats.spearmanr(ha_ranks, vals)
        lfc = float(log_cpm.loc[g, llpc_cols].mean() - log_cpm.loc[g, pb_cols].mean())
        _, p_mw = stats.mannwhitneyu(log_cpm.loc[g, llpc_cols], log_cpm.loc[g, pb_cols])
        rows_sig.append({
            "gene": g, "spearman_rho": rho, "spearman_p": pval,
            "lfc_LLPC_vs_PB": lfc, "mw_p_LLPC_vs_PB": p_mw,
            "is_cell_cycle": g in cc_genes,
            "mean_LLPC": float(log_cpm.loc[g, llpc_cols].mean()),
            "mean_PB": float(log_cpm.loc[g, pb_cols].mean()),
            "mean_MGUS": float(log_cpm.loc[g, clin["fine_stage"] == "MGUS"].mean()),
            "mean_MM": float(log_cpm.loc[g, clin["fine_stage"] == "MM"].mean()),
        })
    sig_df = pd.DataFrame(rows_sig)
    # Select clean LLPC-up & PB-up maturation genes (non-cell-cycle)
    llpc_up = sig_df[(~sig_df["is_cell_cycle"]) & (sig_df["spearman_rho"] > 0.65) & (sig_df["lfc_LLPC_vs_PB"] > 1.5)].sort_values("spearman_rho", ascending=False)
    pb_up = sig_df[(~sig_df["is_cell_cycle"]) & (sig_df["spearman_rho"] < -0.65) & (sig_df["lfc_LLPC_vs_PB"] < -1.5)].sort_values("spearman_rho", ascending=True)
    top_llpc_genes = llpc_up["gene"].head(80).tolist()
    top_pb_genes = pb_up["gene"].head(80).tolist()
    print(f"  Derived pure Normal LLPC maturation signature: {len(top_llpc_genes)} LLPC-up, {len(top_pb_genes)} PB-up genes", flush=True)
    sig_df.to_csv(DATA_DERIVED / "wp2_gse175384_normal_maturation_genes.tsv", sep="\t", index=False)

    # Module scoring + derived LLPC_Maturation_Index
    mods = dict(GENE_MODULES)
    mods["LLPC_Maturation_Up"] = top_llpc_genes
    mods["PB_Early_Up"] = top_pb_genes
    mod_scores = score_modules_matrix(log_cpm, mods)
    mod_scores["LLPC_Maturation_Index"] = mod_scores["LLPC_Maturation_Up"] - mod_scores["PB_Early_Up"]

    # CollecTRI TF regulon activities
    tf_act = compute_collectri_activities(log_cpm, net, min_targets=10)
    print(f"  CollecTRI TF regulons scored: {tf_act.shape[1]} TFs", flush=True)

    # Partition TFs: Inherited LLPC vs Malignant Hijacked vs Extinct Mature-B
    tf_rows = []
    mm_cols = clin.index[clin["fine_stage"] == "MM"]
    mgus_cols = clin.index[clin["fine_stage"] == "MGUS"]
    for tf in tf_act.columns:
        m_pb = tf_act.loc[pb_cols, tf].mean()
        m_llpc = tf_act.loc[llpc_cols, tf].mean()
        m_mgus = tf_act.loc[mgus_cols, tf].mean()
        m_mm = tf_act.loc[mm_cols, tf].mean()
        _, p_llpc_pb = stats.mannwhitneyu(tf_act.loc[llpc_cols, tf], tf_act.loc[pb_cols, tf])
        _, p_mm_llpc = stats.mannwhitneyu(tf_act.loc[mm_cols, tf], tf_act.loc[llpc_cols, tf])
        _, p_mm_pb = stats.mannwhitneyu(tf_act.loc[mm_cols, tf], tf_act.loc[pb_cols, tf])
        d_llpc_pb = m_llpc - m_pb
        d_mm_llpc = m_mm - m_llpc
        if d_llpc_pb > 0.35 and m_mm > m_pb + 0.25 and abs(d_mm_llpc) < 0.55:
            cat = "Inherited_LLPC_Program"
        elif d_mm_llpc > 0.35 and p_mm_llpc < 0.05:
            cat = "Malignant_Hijacking_MM"
        elif d_llpc_pb < -0.35 and m_mm < m_pb - 0.25:
            cat = "Extinct_PB_Bcell_Program"
        elif d_mm_llpc < -0.35 and p_mm_llpc < 0.05:
            cat = "Lost_in_MM_vs_LLPC"
        else:
            cat = "Neutral_or_Mixed"
        tf_rows.append({
            "TF": tf, "mean_PB": m_pb, "mean_LLPC": m_llpc, "mean_MGUS": m_mgus, "mean_MM": m_mm,
            "delta_LLPC_vs_PB": d_llpc_pb, "p_LLPC_vs_PB": p_llpc_pb,
            "delta_MM_vs_LLPC": d_mm_llpc, "p_MM_vs_LLPC": p_mm_llpc,
            "category": cat,
        })
    tf_summary = pd.DataFrame(tf_rows).sort_values("delta_MM_vs_LLPC", ascending=False)
    tf_summary.to_csv(TABLES_DIR / "Table_WP2_GSE175384_CollecTRI_TF_Partition.tsv", sep="\t", index=False)
    print("  TF Partition counts:", tf_summary["category"].value_counts().to_dict(), flush=True)

    # Save sample-level summary & stage-level stats
    full_meta = pd.concat([clin[["Sample_geo_accession", "Sample_title", "char_diagnosis", "fine_stage", "maturation_rank", "isotype_group"]], mod_scores], axis=1)
    # Append key TFs
    key_tfs = [t for t in ["PRDM1", "IRF4", "XBP1", "ATF4", "ATF6", "MYC", "E2F1", "E2F4", "FOXM1", "TP53", "RB1", "PAX5", "BCL6", "SPIB", "NFKB1", "RELA", "RELB", "STAT3", "HIF1A"] if t in tf_act.columns]
    for t in key_tfs:
        full_meta[f"TF_{t}"] = tf_act[t]
    full_meta.to_csv(TABLES_DIR / "Table_WP2_GSE175384_Sample_Scores.tsv", sep="\t")

    # Stage summary table
    stage_summary = full_meta.groupby("fine_stage")[list(mod_scores.columns)].agg(["count", "mean", "median", "std"])
    stage_summary.to_csv(TABLES_DIR / "Table_WP2_GSE175384_Stage_Summary.tsv", sep="\t")

    # IgM vs Switched comparison inside Normal PB & CircPC
    norm_iso = full_meta[full_meta["isotype_group"].isin(["IgM", "Switched_IgG_IgA"])]
    iso_rows = []
    for col in mod_scores.columns:
        v_igm = norm_iso[norm_iso["isotype_group"] == "IgM"][col].dropna()
        v_sw = norm_iso[norm_iso["isotype_group"] == "Switched_IgG_IgA"][col].dropna()
        if len(v_igm) >= 3 and len(v_sw) >= 3:
            _, p = stats.mannwhitneyu(v_sw, v_igm)
            iso_rows.append({"module": col, "IgM_mean": v_igm.mean(), "Switched_mean": v_sw.mean(), "delta": v_sw.mean() - v_igm.mean(), "p_mw": p})
    pd.DataFrame(iso_rows).to_csv(TABLES_DIR / "Table_WP2_Normal_IgM_vs_Switched_PC.tsv", sep="\t", index=False)

    # Save reusable reference signature JSON/TSV for WP2/WP4 cross-disease projection
    ref_sig = pd.DataFrame({
        "gene": top_llpc_genes + top_pb_genes,
        "direction": ["LLPC_Up"] * len(top_llpc_genes) + ["PB_Up"] * len(top_pb_genes)
    }).merge(sig_df[["gene", "spearman_rho", "lfc_LLPC_vs_PB"]], on="gene", how="left")
    ref_sig.to_csv(DATA_DERIVED / "wp2_llpc_reference_signature.tsv", sep="\t", index=False)
    return top_llpc_genes, top_pb_genes


def run_part_b_gse230705_sc(top_llpc_genes, top_pb_genes):
    print("\n=== [WP2-B] Single-Cell Normal Human BM LLPC Atlas (GSE230705, Duan Cell Reports 2023) ===", flush=True)
    h5_files = find_repo_files("GSE230705", "*GEX_filtered_feature_bc_matrix.h5")
    if not h5_files:
        print("  [SKIP] No GSE230705 h5 files found.", flush=True)
        return
    adatas = []
    for f in h5_files:
        parts = f.name.split("_")
        donor = parts[1]
        pop = parts[2]  # popA (CD19+CD138- early), popB (CD19+CD138+ SLPC), popD (CD19-CD138+ LLPC)
        ad = sc.read_10x_h5(f)
        ad.var_names_make_unique()
        ad.obs["donor"] = donor
        ad.obs["pop"] = pop
        ad.obs["pop_label"] = {"popA": "PopA_EarlyBM_CD19pCD138n", "popB": "PopB_SLPC_CD19pCD138p", "popD": "PopD_LLPC_CD19nCD138p"}.get(pop, pop)
        # QC filter
        ad.var["mt"] = ad.var_names.str.startswith("MT-")
        sc.pp.calculate_qc_metrics(ad, qc_vars=["mt"], inplace=True)
        ad = ad[(ad.obs["n_genes_by_counts"] >= 300) & (ad.obs["pct_counts_mt"] < 20)].copy()
        # Subsample up to 2,500 cells per donor-pop for balanced representation and fast compute
        if ad.n_obs > 2500:
            sc.pp.subsample(ad, n_obs=2500, random_state=42)
        adatas.append(ad)
    adata = sc.concat(adatas, join="inner", label="file_idx")
    adata.obs_names_make_unique()
    print(f"  GSE230705 combined QC cells: {adata.n_obs} cells x {adata.n_vars} genes across {adata.obs['donor'].nunique()} donors", flush=True)
    print("  Pop counts:", adata.obs["pop_label"].value_counts().to_dict(), flush=True)

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # Score modules at single-cell level
    mods = dict(GENE_MODULES)
    mods["LLPC_Maturation_Up"] = top_llpc_genes
    mods["PB_Early_Up"] = top_pb_genes
    for mname, glist in mods.items():
        g = [x for x in glist if x in adata.var_names]
        if len(g) >= 3:
            sc.tl.score_genes(adata, gene_list=g, score_name=f"sc_{mname}", random_state=42)
    if "sc_LLPC_Maturation_Up" in adata.obs and "sc_PB_Early_Up" in adata.obs:
        adata.obs["sc_LLPC_Maturation_Index"] = adata.obs["sc_LLPC_Maturation_Up"] - adata.obs["sc_PB_Early_Up"]

    # Also compute donor x pop pseudobulk (exact donor-level statistical test without pseudoreplication)
    score_cols = [c for c in adata.obs.columns if c.startswith("sc_")]
    pb_df = adata.obs.groupby(["donor", "pop", "pop_label"], as_index=False)[score_cols].mean()
    pb_counts = adata.obs.groupby(["donor", "pop"], as_index=False).size().rename(columns={"size": "n_cells"})
    pb_df = pb_df.merge(pb_counts, on=["donor", "pop"])
    pb_df.to_csv(TABLES_DIR / "Table_WP2_GSE230705_DonorPop_Pseudobulk.tsv", sep="\t", index=False)

    # Paired PopD (LLPC) vs PopA (Early) & PopB (SLPC) donor-level tests
    stat_rows = []
    for c in score_cols:
        piv = pb_df.pivot(index="donor", columns="pop", values=c).dropna()
        if len(piv) >= 4 and {"popA", "popB", "popD"}.issubset(piv.columns):
            _, p_da = stats.ttest_rel(piv["popD"], piv["popA"])
            _, p_db = stats.ttest_rel(piv["popD"], piv["popB"])
            _, p_cell = stats.mannwhitneyu(adata.obs.loc[adata.obs["pop"]=="popD", c], adata.obs.loc[adata.obs["pop"]=="popA", c])
            stat_rows.append({
                "module": c.replace("sc_", ""),
                "PopA_mean": piv["popA"].mean(), "PopB_mean": piv["popB"].mean(), "PopD_LLPC_mean": piv["popD"].mean(),
                "delta_PopD_vs_PopA": (piv["popD"] - piv["popA"]).mean(),
                "paired_t_p_PopD_vs_PopA": p_da,
                "paired_t_p_PopD_vs_PopB": p_db,
                "cell_mw_p_PopD_vs_PopA": p_cell,
            })
    stat_df = pd.DataFrame(stat_rows)
    stat_df.to_csv(TABLES_DIR / "Table_WP2_GSE230705_PopD_vs_PopAB_Stats.tsv", sep="\t", index=False)
    print(stat_df[["module", "PopA_mean", "PopB_mean", "PopD_LLPC_mean", "paired_t_p_PopD_vs_PopA"]].to_string(index=False), flush=True)

    # Save compact cell-level scores (downsampled to 12k for fast plotting)
    keep_obs = ["donor", "pop", "pop_label", "n_genes_by_counts", "pct_counts_mt"] + score_cols
    adata.obs[keep_obs].to_csv(DATA_DERIVED / "wp2_gse230705_cell_scores.tsv.gz", sep="\t", compression="gzip")


def run_part_c_gse193531_sc(top_llpc_genes, top_pb_genes):
    print("\n=== [WP2-C] Single-Cell NBM -> MGUS -> SMM -> NDMM Progression (GSE193531, Boiarsky Nat Commun 2022) ===", flush=True)
    f_umi = find_repo_file("GSE193531", "*umi-count-matrix.csv.gz")
    f_meta = find_repo_file("GSE193531", "*metadata.csv.gz")
    if not f_umi or not f_meta:
        print("  [SKIP] GSE193531 files missing.", flush=True)
        return
    meta = pd.read_csv(f_meta, index_col=0)
    print(f"  Reading GSE193531 UMI matrix ({f_umi.stat().st_size/1e6:.1f} MB)...", flush=True)
    # Read in chunks / sparse to keep RAM super lean
    df_head = pd.read_csv(f_umi, nrows=2)
    cell_cols = list(df_head.columns[1:])
    genes = []
    chunks_csr = []
    for chunk in pd.read_csv(f_umi, chunksize=2500):
        genes.extend(chunk.iloc[:, 0].astype(str).tolist())
        arr = chunk.iloc[:, 1:].values.astype(np.float32)
        chunks_csr.append(sparse.csr_matrix(arr))
    X_gc = sparse.vstack(chunks_csr, format="csr")  # genes x cells
    X_cg = X_gc.T.tocsr()  # cells x genes
    adata = sc.AnnData(X=X_cg)
    adata.obs_names = cell_cols
    adata.var_names = genes
    adata.var_names_make_unique()
    common = [c for c in adata.obs_names if c in meta.index]
    adata = adata[common].copy()
    adata.obs = meta.loc[common].copy()
    print(f"  GSE193531 loaded: {adata.n_obs} cells x {adata.n_vars} genes, {adata.obs['sample_ID'].nunique()} samples", flush=True)

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    mods = dict(GENE_MODULES)
    mods["LLPC_Maturation_Up"] = top_llpc_genes
    mods["PB_Early_Up"] = top_pb_genes
    for mname, glist in mods.items():
        g = [x for x in glist if x in adata.var_names]
        if len(g) >= 3:
            sc.tl.score_genes(adata, gene_list=g, score_name=f"sc_{mname}", random_state=42)
    adata.obs["sc_LLPC_Maturation_Index"] = adata.obs["sc_LLPC_Maturation_Up"] - adata.obs["sc_PB_Early_Up"]

    # Orthogonalize OIS barrier against LLPC_Identity using normal NBM cells as reference
    nbm_mask = adata.obs["normal_or_neoplastic"] == "normal"
    slope, intercept, _, _, _ = stats.linregress(
        adata.obs.loc[nbm_mask, "sc_LLPC_Identity"],
        adata.obs.loc[nbm_mask, "sc_OIS_Senescence_Barrier"],
    )
    adata.obs["sc_OIS_Barrier_Ortho"] = adata.obs["sc_OIS_Senescence_Barrier"] - (
        slope * adata.obs["sc_LLPC_Identity"] + intercept
    )

    # Combined stage label distinguishing neoplastic vs residual normal plasma cells
    adata.obs["stage_clean"] = np.where(
        adata.obs["normal_or_neoplastic"] == "normal",
        np.where(adata.obs["disease_stage"] == "NBM", "NBM_Normal", "Residual_Normal_in_Disease"),
        adata.obs["disease_stage"].astype(str) + "_Neoplastic"
    )
    score_cols = [c for c in adata.obs.columns if c.startswith("sc_")]

    # Patient-level pseudobulk (strictly avoiding single-cell pseudoreplication)
    pat_pb = adata.obs.groupby(["sample_ID", "disease_stage", "normal_or_neoplastic", "stage_clean"], as_index=False)[score_cols].mean()
    pat_n = adata.obs.groupby(["sample_ID", "stage_clean"], as_index=False).size().rename(columns={"size": "n_cells"})
    pat_pb = pat_pb.merge(pat_n, on=["sample_ID", "stage_clean"])
    pat_pb = pat_pb[pat_pb["n_cells"] >= 20].copy()
    pat_pb.to_csv(TABLES_DIR / "Table_WP2_GSE193531_Patient_Pseudobulk.tsv", sep="\t", index=False)

    # Summary by stage_clean
    stage_stats = pat_pb.groupby("stage_clean")[score_cols].agg(["count", "mean", "median", "std"])
    stage_stats.to_csv(TABLES_DIR / "Table_WP2_GSE193531_Stage_Summary.tsv", sep="\t")

    # Key comparisons at patient level: MGUS/SMM vs NBM, MM vs MGUS/SMM, MM vs NBM
    comp_rows = []
    for c in score_cols:
        v_nbm = pat_pb[pat_pb["stage_clean"] == "NBM_Normal"][c]
        v_pre = pat_pb[pat_pb["stage_clean"].isin(["MGUS_Neoplastic", "SMM_Neoplastic"])][c]
        v_mm = pat_pb[pat_pb["stage_clean"] == "MM_Neoplastic"][c]
        _, p_pre_nbm = stats.mannwhitneyu(v_pre, v_nbm) if len(v_pre) > 1 and len(v_nbm) > 1 else (np.nan, np.nan)
        _, p_mm_pre = stats.mannwhitneyu(v_mm, v_pre) if len(v_mm) > 1 and len(v_pre) > 1 else (np.nan, np.nan)
        _, p_mm_nbm = stats.mannwhitneyu(v_mm, v_nbm) if len(v_mm) > 1 and len(v_nbm) > 1 else (np.nan, np.nan)
        comp_rows.append({
            "module": c.replace("sc_", ""),
            "NBM_pat_mean": v_nbm.mean(), "Precursor_pat_mean": v_pre.mean(), "MM_pat_mean": v_mm.mean(),
            "p_Precursor_vs_NBM": p_pre_nbm, "p_MM_vs_Precursor": p_mm_pre, "p_MM_vs_NBM": p_mm_nbm,
        })
    comp_df = pd.DataFrame(comp_rows)
    comp_df.to_csv(TABLES_DIR / "Table_WP2_GSE193531_PatientLevel_Comparisons.tsv", sep="\t", index=False)
    print(comp_df[["module", "NBM_pat_mean", "Precursor_pat_mean", "MM_pat_mean", "p_MM_vs_NBM"]].to_string(index=False), flush=True)

    # Save cell-level scores
    adata.obs[["sample_ID", "disease_stage", "normal_or_neoplastic", "stage_clean"] + score_cols].to_csv(
        DATA_DERIVED / "wp2_gse193531_cell_scores.tsv.gz", sep="\t", compression="gzip"
    )


if __name__ == "__main__":
    net = load_collectri()
    print(f"Loaded CollecTRI network: {len(net)} TF-target edges across {net['source_genesymbol'].nunique()} TFs", flush=True)
    llpc_up, pb_up = run_part_a_gse175384(net)
    run_part_b_gse230705_sc(llpc_up, pb_up)
    run_part_c_gse193531_sc(llpc_up, pb_up)
    print("\n=== [WP2] COMPLETE ===", flush=True)
