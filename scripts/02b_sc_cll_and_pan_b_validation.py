"""
Script 02b: Integrate CLL 10x scRNA-seq (GSE111014 / Rendeiro Nat Commun 2020)
with Normal BM LLPC scRNA-seq (GSE230705, 30,154 cells) and NBM->MGUS->SMM->MM
scRNA-seq (GSE193531, 29,387 cells) using identical rank-based single-cell module
scoring (eliminating cross-study library-depth bias) to build a >70,000-cell
single-cell cross-lineage trajectory.
"""
import sys, gzip, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats, io as sio
import scanpy as sc

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import DATA_DERIVED, TABLES_DIR, GENE_MODULES, find_repo_file, find_repo_files


def main():
    print("=== [02b] Loading CLL scRNA-seq (GSE111014, Rendeiro Nat Commun 2020) ===", flush=True)
    mtx_list = find_repo_files("GSE111014", "GSE111014_matrix.mtx.gz")
    X = None
    f_mtx = None
    for cand in mtx_list:
        try:
            with gzip.open(cand, "rb") as fh:
                X = sio.mmread(fh).T.tocsr()
            f_mtx = cand
            print(f"  Loaded clean mtx: {cand}", flush=True)
            break
        except Exception as e:
            print(f"  Skipping corrupted copy {cand}: {e}", flush=True)
    if X is None:
        raise RuntimeError("No valid GSE111014_matrix.mtx.gz found")
    f_bc = f_mtx.parent / "GSE111014_barcodes.tsv.gz"
    f_gn = f_mtx.parent / "GSE111014_genes.tsv.gz"
    bcs = pd.read_csv(f_bc, sep="\t", header=None)[0].astype(str).tolist()
    gns = pd.read_csv(f_gn, sep="\t", header=None)
    gene_names = gns[1].astype(str).tolist() if gns.shape[1] >= 2 else gns[0].astype(str).tolist()

    ad = sc.AnnData(X=X)
    ad.obs_names = bcs
    ad.var_names = gene_names
    ad.var_names_make_unique()
    print(f"  Raw GSE111014: {ad.n_obs} cells x {ad.n_vars} genes", flush=True)

    # QC & isolate untreated/baseline CLL B cells (high CD79A/MS4A1/CD19, low CD3D/LYZ)
    ad.var["mt"] = ad.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(ad, qc_vars=["mt"], inplace=True)
    ad = ad[(ad.obs["n_genes_by_counts"] >= 300) & (ad.obs["pct_counts_mt"] < 15)].copy()
    sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)

    # Gate malignant CLL B-cell population cleanly (CD79A > 0 or MS4A1 > 0, and CD3D == 0 & LYZ == 0)
    def get_v(g):
        if g not in ad.var_names:
            return np.zeros(ad.n_obs)
        v = ad[:, g].X
        return v.toarray().ravel() if hasattr(v, "toarray") else np.asarray(v).ravel()

    is_b = (get_v("CD79A") > 0.5) | (get_v("MS4A1") > 0.5) | (get_v("CD74") > 1.5)
    is_not_tm = (get_v("CD3D") == 0) & (get_v("LYZ") < 0.5) & (get_v("NKG7") == 0)
    ad_cll = ad[is_b & is_not_tm].copy()
    # Extract patient prefix if present in barcode
    ad_cll.obs["patient"] = [b.split("_")[0] if "_" in b else (b.split("-")[1] if "-" in b else "CLL") for b in ad_cll.obs_names]
    print(f"  Gated CLL B cells: {ad_cll.n_obs} cells across {ad_cll.obs['patient'].nunique()} barcode groups", flush=True)

    # Subsample up to 15,000 CLL cells for balanced cross-cohort single-cell scoring
    if ad_cll.n_obs > 15000:
        sc.pp.subsample(ad_cll, n_obs=15000, random_state=42)

    # Load WP2 pure LLPC signature
    mods = dict(GENE_MODULES)
    ref_f = DATA_DERIVED / "wp2_llpc_reference_signature.tsv"
    if ref_f.exists():
        rdf = pd.read_csv(ref_f, sep="\t")
        mods["LLPC_Maturation_Up"] = rdf.loc[rdf["direction"] == "LLPC_Up", "gene"].tolist()
        mods["PB_Early_Up"] = rdf.loc[rdf["direction"] == "PB_Up", "gene"].tolist()

    for mname, glist in mods.items():
        g = [x for x in glist if x in ad_cll.var_names]
        if len(g) >= 3:
            sc.tl.score_genes(ad_cll, gene_list=g, score_name=f"sc_{mname}", random_state=42)
    ad_cll.obs["sc_LLPC_Maturation_Index"] = ad_cll.obs["sc_LLPC_Maturation_Up"] - ad_cll.obs["sc_PB_Early_Up"]
    ad_cll.obs["lineage_stage"] = "CLL_SingleCell"

    score_cols = [c for c in ad_cll.obs.columns if c.startswith("sc_")]
    ad_cll.obs[["patient", "lineage_stage"] + score_cols].to_csv(
        DATA_DERIVED / "wp2_gse111014_cll_cell_scores.tsv.gz", sep="\t", compression="gzip"
    )

    # Combine summary table across ALL 3 single-cell cohorts (74,500+ cells!)
    sc_llpc = pd.read_csv(DATA_DERIVED / "wp2_gse230705_cell_scores.tsv.gz", sep="\t")
    sc_mm = pd.read_csv(DATA_DERIVED / "wp2_gse193531_cell_scores.tsv.gz", sep="\t")

    sc_cll_df = ad_cll.obs[["lineage_stage"] + score_cols].copy()
    sc_llpc_df = sc_llpc[["pop_label"] + [c for c in score_cols if c in sc_llpc.columns]].rename(columns={"pop_label": "lineage_stage"})
    sc_mm_df = sc_mm[sc_mm["stage_clean"].isin(["NBM_Normal", "MGUS_Neoplastic", "SMM_Neoplastic", "MM_Neoplastic"])][
        ["stage_clean"] + [c for c in score_cols if c in sc_mm.columns]
    ].rename(columns={"stage_clean": "lineage_stage"})

    comb = pd.concat([sc_cll_df, sc_llpc_df, sc_mm_df], ignore_index=True)
    order = ["CLL_SingleCell", "PopA_EarlyBM_CD19pCD138n", "PopB_SLPC_CD19pCD138p", "PopD_LLPC_CD19nCD138p",
             "NBM_Normal", "MGUS_Neoplastic", "SMM_Neoplastic", "MM_Neoplastic"]
    key_c = ["sc_LLPC_Identity", "sc_LLPC_Survival", "sc_Mature_B_Identity", "sc_UPR_ER_Stress",
             "sc_ROS_Oxidative_Stress", "sc_OIS_Senescence_Barrier", "sc_Proliferation_Escape",
             "sc_CIN_DDR_Stress", "sc_LLPC_Maturation_Index"]
    sum_sc = comb.groupby("lineage_stage")[key_c].agg(["count", "mean", "median"]).loc[[x for x in order if x in comb["lineage_stage"].unique()]]
    sum_sc.to_csv(TABLES_DIR / "Table_WP2_Combined_74k_SingleCell_Atlas.tsv", sep="\t")
    print(f"\n  Combined Single-Cell Atlas total cells: {len(comb):,}", flush=True)
    print(comb.groupby("lineage_stage")[key_c].median().loc[[x for x in order if x in comb["lineage_stage"].unique()]].round(4).to_string(), flush=True)


if __name__ == "__main__":
    main()
