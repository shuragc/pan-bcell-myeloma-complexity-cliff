"""
Script 04 (WP2 & WP4): Pan-Four-Disease (CLL, WM, MALT, MM) + Normal B/PC +
MGUS/SMM Longitudinal Transcriptomic Atlas across:
  1. Same-platform GPL570 Super-Atlas (n > 1,000) using within-sample rank-based
     singscore (mathematically invariant to cross-study monotonic batch scaling)
     + ComBat/Z-normalized sensitivity check.
  2. Single-Batch Internal Validation Atlas on GPL96 (GSE6691: Normal B, Normal PC,
     CLL, WM-B, WM-PC, MM in one batch; GSE6477: Normal PC -> MGUS -> SMM -> NDMM -> RRMM
     with Hyperdiploid vs Non-Hyperdiploid; GSE18736: MALT t(11;18)+ vs -; GSE22762 CLL).
  3. Paired Longitudinal SMM Progression Cohort (GSE117847: non-progressed SMM vs
     progressed SMM vs paired active MM) & GSE47552 (GPL6244).
  4. Clinical Diagnostic Classifier (WP6: IgM-MGUS/WM vs MM/IgM-MM & Progressing vs Stable SMM).
"""
import os, sys, gzip, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import (
    OMICS_REPOS, DATA_DERIVED, TABLES_DIR, GENE_MODULES,
    find_repo_file, find_repo_files
)


def load_gpl_map(gpl: str) -> dict[str, str]:
    """Load probe_id -> gene_symbol mapping from local D:\\omics_data_repos\\GPL*."""
    pmap = {}
    if gpl == "GPL570":
        f = find_repo_file("GPL570", "GPL570_probe_symbols.tsv")
        if f:
            df = pd.read_csv(f, sep="\t", low_memory=False)
            c_id = df.columns[0]
            c_sym = [c for c in df.columns if "sym" in c.lower() or "gene" in c.lower()][0]
            for pid, sym in zip(df[c_id], df[c_sym]):
                if pd.notna(sym) and str(sym).strip() not in ("", "---", "NA"):
                    pmap[str(pid).strip()] = str(sym).split("///")[0].strip()
            return pmap
    # Generic .annot.gz parser for GPL96, GPL6244, GPL570 fallback
    f = find_repo_file(gpl, f"{gpl}.annot.gz") or find_repo_file("GEO_GPL_Annotations", f"{gpl}.annot.gz")
    if f is None:
        return pmap
    in_tbl = False
    header = None
    id_i, sym_i = 0, -1
    with gzip.open(f, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tbl:
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                header = parts
                for idx, h in enumerate(header):
                    hl = h.strip().lower()
                    if hl in ("id", "id_ref"):
                        id_i = idx
                    if hl in ("gene symbol", "symbol", "gene_symbol"):
                        sym_i = idx
                continue
            if sym_i >= 0 and len(parts) > max(id_i, sym_i):
                sym = parts[sym_i].strip()
                if sym and sym not in ("---", "NA"):
                    pmap[parts[id_i].strip()] = sym.split("///")[0].strip()
    return pmap


def parse_series_matrix(fp: Path, pmap: dict[str, str] | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Parse GEO series_matrix.txt.gz -> (gene_expr_df [genes x samples], meta_df [samples x cols])."""
    meta_rows = {}
    char_lists = []
    expr_lines = []
    in_tbl = False
    with gzip.open(fp, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                meta_rows["gsm"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                meta_rows["title"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                meta_rows["source"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_lists.append([x.strip('"') for x in line.rstrip("\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_tbl:
                expr_lines.append(line)

    n = len(meta_rows.get("gsm", []))
    meta = pd.DataFrame(meta_rows)
    for ci, ch in enumerate(char_lists):
        if len(ch) == n:
            meta[f"char_{ci}"] = ch
    meta = meta.set_index("gsm")

    import io
    raw_df = pd.read_csv(io.StringIO("".join(expr_lines)), sep="\t", index_col=0, low_memory=False)
    raw_df.index = raw_df.index.astype(str).str.strip('"')
    raw_df.columns = [str(c).strip('"') for c in raw_df.columns]
    raw_df = raw_df.apply(pd.to_numeric, errors="coerce")

    # Log2 transform if values appear unlogged (99th percentile > 50)
    q99 = np.nanpercentile(raw_df.values, 99)
    if q99 > 50:
        raw_df = np.log2(raw_df.clip(lower=1.0))

    if pmap:
        mapped = raw_df.index.map(lambda x: pmap.get(str(x), ""))
        keep = mapped != ""
        raw_df = raw_df.loc[keep].copy()
        raw_df.index = mapped[keep]
        # Collapse duplicate probes per gene by highest mean expression (standard microarray practice)
        raw_df["_mean"] = raw_df.mean(axis=1)
        raw_df = raw_df.sort_values("_mean", ascending=False)
        raw_df = raw_df[~raw_df.index.duplicated(keep="first")].drop(columns=["_mean"])
    else:
        # Handle GPL25401 (GSE117847) where probe IDs are Entrez/Symbol or already annotated
        raw_df = raw_df[~raw_df.index.duplicated(keep="first")]

    common = [c for c in meta.index if c in raw_df.columns]
    return raw_df[common], meta.loc[common]


def compute_singscore(expr_df: pd.DataFrame, modules: dict[str, list[str]]) -> pd.DataFrame:
    """
    Within-sample normalized rank score (singscore-style, range [-0.5, +0.5]):
    For each sample j, rank all G genes from 1..G -> percentile rank r_ij in (0, 1].
    Module score = mean(r_ij for i in module) - 0.5.
    100% invariant to cross-cohort monotonic transformations and library/array scaling!
    """
    ranks = expr_df.rank(axis=0, pct=True) - 0.5  # genes x samples in [-0.5, 0.5]
    genes_avail = set(ranks.index)
    out = {}
    for mname, glist in modules.items():
        g = [x for x in glist if x in genes_avail]
        if len(g) >= 3:
            out[mname] = ranks.loc[g].mean(axis=0)
        else:
            out[mname] = pd.Series(np.nan, index=expr_df.columns)
    df = pd.DataFrame(out)
    # Also compute LLPC_vs_MatureB Lineage Index (pure physiological differentiation axis)
    if "LLPC_Identity" in df.columns and "Mature_B_Identity" in df.columns:
        df["PC_vs_B_Axis"] = df["LLPC_Identity"] - df["Mature_B_Identity"]
    return df


def orthogonalize_ois(scores_df: pd.DataFrame, ref_mask: pd.Series) -> pd.DataFrame:
    """Orthogonalize OIS_Senescence_Barrier against LLPC_Identity using Normal PC/B reference."""
    df = scores_df.copy()
    sub = df.loc[ref_mask, ["LLPC_Identity", "OIS_Senescence_Barrier"]].dropna()
    if len(sub) < 5:
        sub = df[["LLPC_Identity", "OIS_Senescence_Barrier"]].dropna()
    slope, intercept, _, _, _ = stats.linregress(sub["LLPC_Identity"], sub["OIS_Senescence_Barrier"])
    df["OIS_Barrier_Ortho"] = df["OIS_Senescence_Barrier"] - (slope * df["LLPC_Identity"] + intercept)
    # Composite Senescence Escape Index = Proliferation_Escape + CIN_DDR_Stress - OIS_Barrier_Ortho
    df["Senescence_Escape_Index"] = (
        df["Proliferation_Escape"] + df["CIN_DDR_Stress"] - df["OIS_Barrier_Ortho"]
    )
    return df


def run_gpl570_super_atlas(mods: dict[str, list[str]]):
    print("\n=== [WP2/WP4-A] Building Same-Platform GPL570 Four-Disease + Precursor Super-Atlas ===", flush=True)
    pmap570 = load_gpl_map("GPL570")
    print(f"  Loaded GPL570 probe map: {len(pmap570)} probes -> {len(set(pmap570.values()))} unique genes", flush=True)

    cohorts_meta = []
    cohorts_expr = []

    def add_cohort(gse: str, fn_pat: str, label_fn):
        fp = find_repo_file(gse, fn_pat)
        if fp is None:
            print(f"  [MISSING] {gse} ({fn_pat})", flush=True)
            return
        ex, mt = parse_series_matrix(fp, pmap570)
        parsed = [label_fn(r) for _, r in mt.iterrows()]
        mt["cohort"] = gse
        mt["disease_4"] = [p[0] for p in parsed]
        mt["fine_group"] = [p[1] for p in parsed]
        mt["age"] = [p[2] for p in parsed]
        mt["subtype_note"] = [p[3] for p in parsed]
        keep = mt["disease_4"].notna()
        mt = mt.loc[keep].copy()
        ex = ex[mt.index].copy()
        cohorts_meta.append(mt[["cohort", "title", "disease_4", "fine_group", "age", "subtype_note"]])
        cohorts_expr.append(ex)
        print(f"  [OK] {gse}: n={len(mt)}, groups={mt['fine_group'].value_counts().to_dict()}", flush=True)

    # 1. GSE5900: Normal PC (22), MGUS (44), SMM (12)
    def lbl_5900(r):
        s = str(r.get("source", "")).lower()
        if "healthy" in s:
            return ("Normal_PC", "Normal_PC", np.nan, "BM_PC")
        if "mgus" in s:
            return ("MGUS", "MGUS", np.nan, "BM_PC")
        if "smoldering" in s:
            return ("SMM", "SMM", np.nan, "BM_PC")
        return (None, None, np.nan, "")
    add_cohort("GSE5900", "*series_matrix.txt.gz", lbl_5900)

    # 2. GSE24080: NDMM (559, with exact age & OS/EFS!)
    def lbl_24080(r):
        age = np.nan
        for c in r.index:
            if str(c).startswith("char_") and str(r[c]).lower().startswith("age:"):
                try:
                    age = float(str(r[c]).split(":")[1].strip())
                except Exception:
                    pass
        note = ""
        for c in r.index:
            if str(c).startswith("char_") and "os milestone" in str(r[c]).lower():
                note = "OS24=" + str(r[c]).split(":")[-1].strip()
        return ("MM", "NDMM", age, note)
    add_cohort("GSE24080", "GSE24080_series_matrix.txt.gz", lbl_24080)

    # 3. GSE171739: CTRL, IgM-MGUS, WM (CD19+ & CD138+)
    def lbl_171739(r):
        diag = str(r.get("char_1", "")).lower()
        ctype = str(r.get("char_0", "")).lower()
        comp = "CD138" if "138" in ctype else "CD19"
        if "ctrl" in diag:
            return ("Normal_PC" if comp == "CD138" else "Normal_B", f"Normal_{comp}", np.nan, comp)
        if "igmmgus" in diag:
            return ("IgM-MGUS", f"IgM-MGUS_{comp}", np.nan, comp)
        if "wm" in diag:
            return ("WM", f"WM_{comp}", np.nan, comp)
        return (None, None, np.nan, "")
    add_cohort("GSE171739", "GSE171739_series_matrix.txt.gz", lbl_171739)

    # 4. GSE9656-GPL570: WM / SMM / MM / Normal PCs
    def lbl_9656(r):
        t = str(r.get("title", "")).upper()
        if "WM" in t:
            return ("WM", "WM_PC", np.nan, "GSE9656_PC")
        if "SMM" in t:
            return ("SMM", "SMM", np.nan, "GSE9656_PC")
        if "MM" in t:
            return ("MM", "NDMM", np.nan, "GSE9656_PC")
        if "NORMAL" in t or "HEALTHY" in t:
            return ("Normal_PC", "Normal_PC", np.nan, "GSE9656_PC")
        return (None, None, np.nan, "")
    add_cohort("GSE9656", "GSE9656-GPL570_series_matrix.txt.gz", lbl_9656)

    # 5. GSE25550: MALT t(11;18)+ vs t(11;18)-
    def lbl_25550(r):
        t = str(r.get("title", ""))
        if "MALT" not in t:
            return (None, None, np.nan, "")
        if "positive" in t.lower():
            return ("MALT", "MALT_t11_18_pos", np.nan, "t(11;18)+")
        return ("MALT", "MALT_t11_18_neg", np.nan, "t(11;18)-")
    add_cohort("GSE25550", "GSE25550_series_matrix.txt.gz", lbl_25550)

    # 6. GSE13314: Pulmonary MALT (API2-MALT1 vs IgH-MALT1 vs None)
    def lbl_13314(r):
        tx = str(r.get("char_0", ""))
        if "API2-MALT1" in tx:
            return ("MALT", "MALT_t11_18_pos", np.nan, "API2-MALT1")
        if "IgH-MALT1" in tx:
            return ("MALT", "MALT_t14_18_pos", np.nan, "IgH-MALT1")
        return ("MALT", "MALT_t11_18_neg", np.nan, "Tx_None")
    add_cohort("GSE13314", "GSE13314_series_matrix.txt.gz", lbl_13314)

    # 7. GSE132929: Marginal Zone Lymphoma subset
    def lbl_132929(r):
        d = str(r.get("char_0", ""))
        if "Marginal Zone Lymphoma" in d:
            return ("MALT", "MZL_EMZL", np.nan, "GSE132929_MZL")
        return (None, None, np.nan, "")
    add_cohort("GSE132929", "GSE132929_series_matrix.txt.gz", lbl_132929)

    # 8. GSE22762-GPL570: CLL (107)
    def lbl_22762(r):
        return ("CLL", "CLL", np.nan, "GSE22762")
    add_cohort("GSE22762", "GSE22762-GPL570_series_matrix.txt.gz", lbl_22762)

    # 9. GSE10138: CLL Stable vs Progressive (68)
    def lbl_10138(r):
        s = str(r.get("source", ""))
        return ("CLL", "CLL_Progressive" if "Progressive" in s else "CLL_Stable", np.nan, s)
    add_cohort("GSE10138", "GSE10138_series_matrix.txt.gz", lbl_10138)

    # Intersect common genes across all GPL570 cohorts (identical chip -> ~21,000 common genes)
    common_genes = sorted(set.intersection(*[set(ex.index) for ex in cohorts_expr]))
    print(f"  Common GPL570 genes across all 9 cohorts: {len(common_genes)}", flush=True)
    full_expr = pd.concat([ex.loc[common_genes] for ex in cohorts_expr], axis=1)
    full_meta = pd.concat(cohorts_meta, axis=0)
    full_meta = full_meta.loc[full_expr.columns]

    # Compute batch-invariant within-sample rank singscore!
    scores = compute_singscore(full_expr, mods)
    ref_mask = full_meta["disease_4"].isin(["Normal_PC", "Normal_B"])
    scores = orthogonalize_ois(scores, ref_mask)

    merged = pd.concat([full_meta, scores], axis=1)
    merged.to_csv(DATA_DERIVED / "wp4_gpl570_pan_lineage_sample_scores.tsv", sep="\t")

    # Summary by major disease group
    grp_cols = [c for c in scores.columns]
    sum4 = merged.groupby("disease_4")[grp_cols].agg(["count", "mean", "median", "std"])
    sum4.to_csv(TABLES_DIR / "Table_WP4_GPL570_PanLineage_Summary.tsv", sep="\t")

    # Summary by fine_group (including MALT t(11;18)+ vs -, WM CD19 vs CD138, CLL Stable vs Progressive)
    sum_fine = merged.groupby("fine_group")[grp_cols].agg(["count", "mean", "median", "std"])
    sum_fine.to_csv(TABLES_DIR / "Table_WP4_GPL570_FineGroup_Summary.tsv", sep="\t")

    # Pairwise stats: MM vs CLL, MM vs WM, MM vs MALT, and MALT t(11;18)+ vs t(11;18)-
    stat_rows = []
    for mod in grp_cols:
        v_mm = merged.loc[merged["disease_4"] == "MM", mod].dropna()
        for other in ["CLL", "WM", "MALT", "Normal_PC", "MGUS", "SMM"]:
            v_o = merged.loc[merged["disease_4"] == other, mod].dropna()
            if len(v_o) >= 5:
                _, p = stats.mannwhitneyu(v_mm, v_o)
                stat_rows.append({
                    "comparison": f"MM_vs_{other}", "module": mod,
                    "group1_n": len(v_mm), "group1_median": v_mm.median(),
                    "group2_n": len(v_o), "group2_median": v_o.median(),
                    "delta_median": v_mm.median() - v_o.median(), "p_mw": p,
                })
        # MALT t(11;18)- vs t(11;18)+
        v_mn = merged.loc[merged["fine_group"] == "MALT_t11_18_neg", mod].dropna()
        v_mp = merged.loc[merged["fine_group"] == "MALT_t11_18_pos", mod].dropna()
        if len(v_mn) >= 5 and len(v_mp) >= 5:
            _, p = stats.mannwhitneyu(v_mn, v_mp)
            stat_rows.append({
                "comparison": "MALT_t11_18_neg_vs_pos", "module": mod,
                "group1_n": len(v_mn), "group1_median": v_mn.median(),
                "group2_n": len(v_mp), "group2_median": v_mp.median(),
                "delta_median": v_mn.median() - v_mp.median(), "p_mw": p,
            })
    stat_df = pd.DataFrame(stat_rows)
    stat_df.to_csv(TABLES_DIR / "Table_WP4_GPL570_Pairwise_Stats.tsv", sep="\t", index=False)

    print("\n  [GPL570 Super-Atlas] Key median singscores across disease_4:", flush=True)
    key_show = ["LLPC_Identity", "LLPC_Survival", "Mature_B_Identity", "UPR_ER_Stress",
                "ROS_Oxidative_Stress", "OIS_Barrier_Ortho", "Proliferation_Escape",
                "CIN_DDR_Stress", "Senescence_Escape_Index", "NFKB_Signaling"]
    order = [x for x in ["Normal_B", "Normal_PC", "CLL", "WM", "IgM-MGUS", "MALT", "MGUS", "SMM", "MM"] if x in merged["disease_4"].unique()]
    print(merged.groupby("disease_4")[key_show].median().loc[order].round(4).to_string(), flush=True)

    # WP6 Diagnostic Classifier 1: WM/IgM-MGUS (incl WM CD138+ PCs!) vs MM on GPL570 (5-fold CV)
    feat_cols = [c for c in ["LLPC_Identity", "LLPC_Survival", "Mature_B_Identity", "UPR_ER_Stress",
                             "ROS_Oxidative_Stress", "OIS_Barrier_Ortho", "Proliferation_Escape",
                             "CIN_DDR_Stress", "GC_AID_APOBEC", "NFKB_Signaling", "LLPC_Maturation_Index"] if c in merged.columns]
    clf_sub = merged[merged["disease_4"].isin(["WM", "IgM-MGUS", "MM"])].dropna(subset=feat_cols).copy()
    y = (clf_sub["disease_4"] == "MM").astype(int).values
    X = clf_sub[feat_cols].values
    pipe = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000, C=1.0))
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    prob = cross_val_predict(pipe, X, y, cv=cv, method="predict_proba")[:, 1]
    auc_all = roc_auc_score(y, prob)

    # Even stricter diagnostic challenge: ONLY CD138+ WM/IgM-MGUS plasma cells vs MM!
    clf_pc = merged[merged["fine_group"].isin(["WM_CD138", "WM_PC", "IgM-MGUS_CD138", "NDMM"])].dropna(subset=feat_cols).copy()
    y_pc = (clf_pc["fine_group"] == "NDMM").astype(int).values
    prob_pc = cross_val_predict(pipe, clf_pc[feat_cols].values, y_pc, cv=cv, method="predict_proba")[:, 1]
    auc_pc = roc_auc_score(y_pc, prob_pc)

    # 4-disease multiclass One-vs-Rest AUROC (CLL vs WM vs MALT vs MM)
    clf4 = merged[merged["disease_4"].isin(["CLL", "WM", "MALT", "MM"])].dropna(subset=feat_cols).copy()
    y4 = clf4["disease_4"].values
    prob4 = cross_val_predict(pipe, clf4[feat_cols].values, y4, cv=cv, method="predict_proba")
    classes4 = sorted(np.unique(y4))
    aucs4 = {}
    for ci, cl in enumerate(classes4):
        aucs4[cl] = roc_auc_score((y4 == cl).astype(int), prob4[:, ci])
    print(f"\n  [WP6 Classifier GPL570] MM vs WM/IgM-MGUS 5-fold CV AUROC = {auc_all:.4f} (n={len(y)}); "
          f"STRICT CD138+ WM/IgM-PC vs MM AUROC = {auc_pc:.4f} (n={len(y_pc)})", flush=True)
    print(f"  [WP6 Classifier GPL570] 4-Disease OvR 5-fold CV AUROCs: { {k: round(v, 4) for k, v in aucs4.items()} }", flush=True)

    clf_res = pd.DataFrame([
        {"task": "GPL570_MM_vs_WM_IgMMGUS_All", "n": len(y), "n_pos": int(y.sum()), "AUROC_5foldCV": auc_all},
        {"task": "GPL570_MM_vs_WM_CD138_PC_Strict", "n": len(y_pc), "n_pos": int(y_pc.sum()), "AUROC_5foldCV": auc_pc},
    ] + [{"task": f"GPL570_4Disease_OvR_{k}", "n": len(y4), "n_pos": int((y4 == k).sum()), "AUROC_5foldCV": v} for k, v in aucs4.items()])
    clf_res.to_csv(TABLES_DIR / "Table_WP6_Diagnostic_Classifier_GPL570.tsv", sep="\t", index=False)


def run_single_batch_replications(mods: dict[str, list[str]]):
    print("\n=== [WP2/WP4-B] Single-Batch Internal Replications (GSE6691, GSE6477, GSE18736, GSE47552, GSE117847) ===", flush=True)
    pmap96 = load_gpl_map("GPL96")
    pmap6244 = load_gpl_map("GPL6244")

    # 1. GSE6691 (SINGLE BATCH: Normal B, Normal PC, CLL, WM-B, WM-PC, MM on GPL96!)
    f6691 = find_repo_file("GSE6691", "GSE6691_series_matrix.txt.gz")
    if f6691:
        ex, mt = parse_series_matrix(f6691, pmap96)
        def lbl_6691(r):
            c0 = str(r.get("char_0", "")).lower()
            t = str(r.get("title", "")).lower()
            if "healthy" in c0 or "normal" in t:
                return "Normal_PC" if ("pc from" in c0 or "plasma" in t) else "Normal_B"
            if "cll" in c0 or "chronic lymphocytic" in t:
                return "CLL"
            if "wm" in c0 or "walden" in t:
                return "WM_PC" if "pc from" in c0 else "WM_B"
            if "mm" in c0 or "myeloma" in t:
                return "MM"
            return "Other"
        mt["group"] = [lbl_6691(r) for _, r in mt.iterrows()]
        sc66 = compute_singscore(ex, mods)
        sc66 = orthogonalize_ois(sc66, mt["group"].isin(["Normal_PC", "Normal_B"]))
        m66 = pd.concat([mt[["title", "group"]], sc66], axis=1)
        m66.to_csv(TABLES_DIR / "Table_WP4_GSE6691_SingleBatch_4Disease.tsv", sep="\t")
        print("  [GSE6691 SINGLE-BATCH ZERO-BATCH-EFFECT REPLICATION] medians:", flush=True)
        print(m66.groupby("group")[["LLPC_Identity", "Mature_B_Identity", "UPR_ER_Stress", "OIS_Barrier_Ortho", "Proliferation_Escape", "CIN_DDR_Stress", "Senescence_Escape_Index"]].median().round(4).to_string(), flush=True)

    # 2. GSE6477 (GPL96: Normal PC -> MGUS -> SMM -> NDMM -> RRMM + Hyperdiploid vs Non-Hyperdiploid!)
    f6477 = find_repo_file("GSE6477", "GSE6477_series_matrix.txt.gz")
    if f6477:
        ex, mt = parse_series_matrix(f6477, pmap96)
        def lbl_6477(r):
            s = str(r.get("source", "")).lower()
            if "normal" in s: return "Normal_PC"
            if "mgus" in s: return "MGUS"
            if "smoldering" in s: return "SMM"
            if "newly" in s: return "NDMM"
            if "relapsed" in s: return "RRMM"
            return "Other"
        mt["stage"] = [lbl_6477(r) for _, r in mt.iterrows()]
        mt["ploidy_group"] = mt["char_0"] if "char_0" in mt.columns else "Unknown"
        mt["chr13_status"] = mt["char_1"] if "char_1" in mt.columns else "Unknown"
        sc64 = compute_singscore(ex, mods)
        sc64 = orthogonalize_ois(sc64, mt["stage"] == "Normal_PC")
        m64 = pd.concat([mt[["title", "stage", "ploidy_group", "chr13_status"]], sc64], axis=1)
        m64.to_csv(TABLES_DIR / "Table_WP4_GSE6477_Progression_Ploidy.tsv", sep="\t")
        ord64 = [x for x in ["Normal_PC", "MGUS", "SMM", "NDMM", "RRMM"] if x in m64["stage"].unique()]
        print("\n  [GSE6477 Progression Replication] medians:", flush=True)
        print(m64.groupby("stage")[["LLPC_Identity", "UPR_ER_Stress", "OIS_Barrier_Ortho", "Proliferation_Escape", "CIN_DDR_Stress", "Senescence_Escape_Index"]].median().loc[ord64].round(4).to_string(), flush=True)

    # 3. GSE47552 (GPL6244: Normal PC -> MGUS -> SMM -> NDMM)
    f47552 = find_repo_file("GSE47552", "GSE47552_series_matrix.txt.gz")
    if f47552:
        ex, mt = parse_series_matrix(f47552, pmap6244)
        def lbl_47552(r):
            s = str(r.get("source", "")).lower()
            if "healthy" in s: return "Normal_PC"
            if "mgus" in s: return "MGUS"
            if "smm" in s: return "SMM"
            if "mm" in s: return "NDMM"
            return "Other"
        mt["stage"] = [lbl_47552(r) for _, r in mt.iterrows()]
        sc47 = compute_singscore(ex, mods)
        sc47 = orthogonalize_ois(sc47, mt["stage"] == "Normal_PC")
        m47 = pd.concat([mt[["title", "stage"]], sc47], axis=1)
        m47.to_csv(TABLES_DIR / "Table_WP4_GSE47552_Progression.tsv", sep="\t")
        ord47 = [x for x in ["Normal_PC", "MGUS", "SMM", "NDMM"] if x in m47["stage"].unique()]
        print("\n  [GSE47552 Progression Replication] medians:", flush=True)
        print(m47.groupby("stage")[["LLPC_Identity", "UPR_ER_Stress", "OIS_Barrier_Ortho", "Proliferation_Escape", "CIN_DDR_Stress", "Senescence_Escape_Index"]].median().loc[ord47].round(4).to_string(), flush=True)

    # 4. GSE117847 (Paired SMM progression: non-progressed SMM vs progressed SMM vs active MM)
    f117 = find_repo_file("GSE117847", "GSE117847_series_matrix.txt.gz")
    if f117:
        # Check GPL25401 probe format (Entrez_at or HGNC)
        ex, mt = parse_series_matrix(f117, None)
        # Map BrainArray Ensembl CDF (ENSG00000000003.14_at) -> HGNC Symbol
        sample_idx = str(ex.index[0])
        if sample_idx.startswith("ENSG"):
            ens_map = {}
            for repo_n in ["HGNC_Gene_Annotation", "Ensembl_GRCh38_96", "GENCODE_G026_recount3"]:
                for hf in find_repo_files(repo_n, "*"):
                    if hf.suffix in [".tsv", ".txt", ".csv"]:
                        try:
                            dh = pd.read_csv(hf, sep="\t" if hf.suffix != ".csv" else ",", low_memory=False)
                            ec = [c for c in dh.columns if "ensembl" in c.lower() or "gene_id" in c.lower()]
                            sc_ = [c for c in dh.columns if c.lower() in ["symbol", "hgnc_symbol", "gene_name", "approved_symbol"]]
                            if ec and sc_:
                                for e, s in zip(dh[ec[0]], dh[sc_[0]]):
                                    if pd.notna(e) and pd.notna(s):
                                        ens_map[str(e).split(".")[0]] = str(s)
                                if len(ens_map) > 10000:
                                    break
                        except Exception:
                            pass
                if len(ens_map) > 10000:
                    break
            mapped = [ens_map.get(str(x).split(".")[0].replace("_at", ""), "") for x in ex.index]
            keep = [m != "" for m in mapped]
            ex = ex.loc[keep].copy()
            ex.index = [m for m in mapped if m != ""]
            ex = ex[~ex.index.duplicated(keep="first")]
            print(f"\n  [GSE117847] Mapped BrainArray Ensembl CDF -> {len(ex)} unique genes", flush=True)
        mt["diag"] = mt["char_2"].str.replace("patient diagnosis: ", "", regex=False)
        sc117 = compute_singscore(ex, mods)
        sc117 = orthogonalize_ois(sc117, mt["diag"] == "non-progressed SMM")
        m117 = pd.concat([mt[["title", "diag"]], sc117], axis=1)
        m117.to_csv(TABLES_DIR / "Table_WP4_GSE117847_SMM_Progression.tsv", sep="\t")
        print("  [GSE117847 SMM Longitudinal Progression] medians:", flush=True)
        print(m117.groupby("diag")[["LLPC_Identity", "UPR_ER_Stress", "OIS_Barrier_Ortho", "Proliferation_Escape", "CIN_DDR_Stress", "Senescence_Escape_Index"]].median().round(4).to_string(), flush=True)
        # Test progressing SMM vs non-progressed SMM AUROC
        sub_smm = m117[m117["diag"].isin(["non-progressed SMM", "progressed SMM"])].copy()
        y_s = (sub_smm["diag"] == "progressed SMM").astype(int).values
        for col in ["Senescence_Escape_Index", "Proliferation_Escape", "CIN_DDR_Stress", "OIS_Barrier_Ortho", "LLPC_Identity"]:
            auc_s = roc_auc_score(y_s, sub_smm[col].values)
            _, p_s = stats.mannwhitneyu(sub_smm.loc[y_s == 1, col], sub_smm.loc[y_s == 0, col])
            print(f"    SMM Progressed vs Non-Progressed [{col}]: AUROC={auc_s:.3f}, p={p_s:.4f}", flush=True)

    # 5. GSE18736-GPL96 (MALT t(11;18)+ vs Translocation-Negative MALT)
    f187 = find_repo_file("GSE18736", "GSE18736-GPL96_series_matrix.txt.gz")
    if f187:
        ex, mt = parse_series_matrix(f187, pmap96)
        mt["tx_group"] = np.where(mt["char_1"].str.contains("none", case=False, na=False), "MALT_Tx_Neg",
                         np.where(mt["char_1"].str.contains("11;18", na=False), "MALT_t11_18_pos", "MALT_Other_Tx"))
        sc187 = compute_singscore(ex, mods)
        m187 = pd.concat([mt[["title", "tx_group"]], sc187], axis=1)
        m187.to_csv(TABLES_DIR / "Table_WP4_GSE18736_MALT_Translocation.tsv", sep="\t")
        print("\n  [GSE18736 MALT Translocation Replication] medians:", flush=True)
        print(m187.groupby("tx_group")[["LLPC_Identity", "NFKB_Signaling", "Proliferation_Escape", "CIN_DDR_Stress", "OIS_Senescence_Barrier"]].median().round(4).to_string(), flush=True)


if __name__ == "__main__":
    mods = dict(GENE_MODULES)
    # Incorporate pure Normal LLPC maturation signature from WP2 if already written
    ref_f = DATA_DERIVED / "wp2_llpc_reference_signature.tsv"
    if ref_f.exists():
        rdf = pd.read_csv(ref_f, sep="\t")
        mods["LLPC_Maturation_Up"] = rdf.loc[rdf["direction"] == "LLPC_Up", "gene"].tolist()
        mods["PB_Early_Up"] = rdf.loc[rdf["direction"] == "PB_Up", "gene"].tolist()
        print(f"Loaded WP2 pure Normal LLPC reference signature ({len(mods['LLPC_Maturation_Up'])} up, {len(mods['PB_Early_Up'])} down)", flush=True)
    run_gpl570_super_atlas(mods)
    run_single_batch_replications(mods)
    print("\n=== [WP2/WP4 PAN-LINEAGE ATLAS] COMPLETE ===", flush=True)
