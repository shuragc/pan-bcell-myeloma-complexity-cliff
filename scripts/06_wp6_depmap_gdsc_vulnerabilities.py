"""
Script 06 (WP6 - Functional & Pharmacological Validation):
Cross-lineage CRISPR genetic dependencies (DepMap 26Q1) and drug sensitivity
(GDSC1/GDSC2 Release 8.5) contrasting Plasma Cell Myeloma vs B-Cell NHL/CLL/Lymphoma
and linking genomic complexity (ploidy / mutational burden) to targeted vulnerabilities.
"""
import sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import OMICS_REPOS, DATA_DERIVED, TABLES_DIR, find_repo_file


def main():
    print("=== [WP6-DepMap/GDSC] Loading model metadata ===", flush=True)
    f_mod = find_repo_file("GDSC_Release8.5", "model_list_latest.csv.gz")
    mod = pd.read_csv(f_mod, low_memory=False)
    heme = mod[mod["tissue"] == "Haematopoietic and Lymphoid"].copy()

    def map_lineage(row):
        ct = str(row.get("cancer_type", ""))
        cd = str(row.get("cancer_type_detail", ""))
        if "Plasma Cell Myeloma" in ct or "Plasma Cell Myeloma" in cd:
            return "MM"
        if any(k in cd for k in ["Chronic Lymphocytic", "Mantle Cell", "Marginal Zone", "Follicular Lymphoma", "B-Cell Non-Hodgkin", "Diffuse Large B-Cell", "Burkitt", "Waldenstrom", "Lymphoplasmacytic"]):
            return "Mature_B_Lymphoma_CLL"
        if "B-Cell Non-Hodgkin" in ct or "Burkitt" in ct:
            return "Mature_B_Lymphoma_CLL"
        return "Other_Heme"

    heme["lineage_group"] = heme.apply(map_lineage, axis=1)
    print("  Lineage counts in GDSC model_list:", heme["lineage_group"].value_counts().to_dict(), flush=True)
    heme[["model_id", "model_name", "BROAD_ID", "COSMIC_ID", "cancer_type", "cancer_type_detail",
          "lineage_group", "mutational_burden", "ploidy"]].to_csv(
        DATA_DERIVED / "wp6_heme_cell_lines_meta.tsv", sep="\t", index=False
    )

    # Compare ploidy & mutational_burden between MM vs Mature B-NHL/CLL lines
    mm_l = heme[heme["lineage_group"] == "MM"]
    b_l = heme[heme["lineage_group"] == "Mature_B_Lymphoma_CLL"]
    for col in ["ploidy", "mutational_burden"]:
        v1, v2 = mm_l[col].dropna(), b_l[col].dropna()
        _, p = stats.mannwhitneyu(v1, v2)
        print(f"  Cell-line {col}: MM median={v1.median():.2f} (n={len(v1)}) vs Mature_B median={v2.median():.2f} (n={len(v2)}), p={p:.3e}", flush=True)

    # 1. DepMap 26Q1 CRISPR Gene Effect
    print("\n=== Loading DepMap 26Q1 CRISPRGeneEffect ===", flush=True)
    f_cr = find_repo_file("DepMap_26Q1", "CRISPRGeneEffect_26Q1.csv")
    # Load header first to select only target + key panel + full screen for volcano
    cr_full = pd.read_csv(f_cr, index_col=0)
    # Clean gene symbol names
    gene_map = {c: c.split(" (")[0] for c in cr_full.columns}
    cr_full.columns = [gene_map[c] for c in cr_full.columns]
    cr_full = cr_full.loc[:, ~cr_full.columns.duplicated()]

    mm_ids = [x for x in mm_l["BROAD_ID"].dropna().unique() if x in cr_full.index]
    b_ids = [x for x in b_l["BROAD_ID"].dropna().unique() if x in cr_full.index]
    print(f"  DepMap 26Q1 matched lines: MM={len(mm_ids)}, Mature_B_Lymphoma_CLL={len(b_ids)}", flush=True)

    # Curated biological dependency panel spanning all 5 hypotheses
    dep_panel = {
        "LLPC_Identity": ["IRF4", "PRDM1", "XBP1", "POU2AF1", "ZBTB20", "MEF2C", "IKZF1", "IKZF3"],
        "LLPC_Survival": ["MCL1", "BCL2", "BCL2L1", "TNFRSF17", "BIRC3", "PIM2"],
        "Mature_B_Core": ["PAX5", "EBF1", "SPIB", "BTK", "CD79A", "CD79B", "SYK", "BCL6", "MYD88", "TCF3", "CARD11", "MALT1"],
        "UPR_Proteostasis_H5": ["ERN1", "EIF2AK3", "HSPA5", "VCP", "PSMA1", "PSMB5", "PSMD1", "SEC61A1", "DERL3"],
        "Escape_CIN_DDR_H3H4": ["MYC", "CDK4", "CDK6", "CCND1", "CCND2", "CCND3", "ATR", "CHEK1", "WEE1", "AURKA", "AURKB", "PLK1", "PARP1", "TP53", "RB1", "CDKN2C"],
    }
    rows_dep = []
    for cat, glist in dep_panel.items():
        for g in glist:
            if g not in cr_full.columns:
                continue
            v_mm = cr_full.loc[mm_ids, g].dropna()
            v_b = cr_full.loc[b_ids, g].dropna()
            if len(v_mm) < 5 or len(v_b) < 5:
                continue
            _, p = stats.mannwhitneyu(v_mm, v_b)
            # Also check correlation with ploidy within MM lines
            mm_pl = mm_l.dropna(subset=["BROAD_ID"]).drop_duplicates("BROAD_ID").set_index("BROAD_ID")["ploidy"].reindex(v_mm.index).dropna()
            common_p = v_mm.index.intersection(mm_pl.index)
            if len(common_p) >= 8:
                rho_p, p_rho = stats.spearmanr(mm_pl.loc[common_p], v_mm.loc[common_p])
            else:
                rho_p, p_rho = np.nan, np.nan
            rows_dep.append({
                "category": cat, "gene": g,
                "n_MM": len(v_mm), "MM_median_Chronos": v_mm.median(), "MM_mean_Chronos": v_mm.mean(),
                "n_MatureB": len(v_b), "MatureB_median_Chronos": v_b.median(), "MatureB_mean_Chronos": v_b.mean(),
                "delta_MM_minus_MatureB": v_mm.mean() - v_b.mean(),
                "p_mw_MM_vs_MatureB": p,
                "MM_ploidy_spearman_rho": rho_p, "MM_ploidy_spearman_p": p_rho,
            })
    dep_df = pd.DataFrame(rows_dep).sort_values("delta_MM_minus_MatureB")
    dep_df.to_csv(TABLES_DIR / "Table_WP6_DepMap26Q1_CRISPR_MM_vs_MatureB.tsv", sep="\t", index=False)
    print("  Top MM-selective CRISPR dependencies (most negative delta = stronger MM dependency):", flush=True)
    print(dep_df[["category", "gene", "MM_median_Chronos", "MatureB_median_Chronos", "delta_MM_minus_MatureB", "p_mw_MM_vs_MatureB"]].head(12).to_string(index=False), flush=True)
    print("  Top Mature-B-selective dependencies (lost in MM):", flush=True)
    print(dep_df[["category", "gene", "MM_median_Chronos", "MatureB_median_Chronos", "delta_MM_minus_MatureB", "p_mw_MM_vs_MatureB"]].tail(10).to_string(index=False), flush=True)

    # Save per-line CRISPR matrix for selected genes for plotting
    sel_genes = [g for glist in dep_panel.values() for g in glist if g in cr_full.columns]
    cr_sub = cr_full.loc[mm_ids + b_ids, sel_genes].copy()
    cr_sub["lineage_group"] = ["MM"] * len(mm_ids) + ["Mature_B_Lymphoma_CLL"] * len(b_ids)
    cr_sub.to_csv(DATA_DERIVED / "wp6_depmap_selected_matrix.tsv", sep="\t")

    # 2. GDSC1 + GDSC2 Drug Sensitivity
    print("\n=== Loading GDSC1 & GDSC2 Drug Response ===", flush=True)
    gdsc_dfs = []
    for tag, pat in [("GDSC1", "GDSC1_fitted_dose_response*.xlsx"), ("GDSC2", "GDSC2_fitted_dose_response*.xlsx")]:
        fp = find_repo_file("GDSC_Release8.5", pat)
        if fp:
            d = pd.read_excel(fp, usecols=["SANGER_MODEL_ID", "COSMIC_ID", "CELL_LINE_NAME", "DRUG_NAME", "PUTATIVE_TARGET", "PATHWAY_NAME", "LN_IC50", "AUC"])
            d["dataset"] = tag
            gdsc_dfs.append(d)
    gdsc = pd.concat(gdsc_dfs, ignore_index=True)
    id_to_grp = dict(zip(heme["model_id"], heme["lineage_group"]))
    id_to_ploidy = dict(zip(heme["model_id"], heme["ploidy"]))
    id_to_tmb = dict(zip(heme["model_id"], heme["mutational_burden"]))
    gdsc["lineage_group"] = gdsc["SANGER_MODEL_ID"].map(id_to_grp)
    gdsc["ploidy"] = gdsc["SANGER_MODEL_ID"].map(id_to_ploidy)
    gdsc["mutational_burden"] = gdsc["SANGER_MODEL_ID"].map(id_to_tmb)
    gdsc_sub = gdsc[gdsc["lineage_group"].isin(["MM", "Mature_B_Lymphoma_CLL"])].copy()
    print(f"  GDSC matched drug-line pairs: {len(gdsc_sub)} across {gdsc_sub['DRUG_NAME'].nunique()} unique drugs", flush=True)

    # Compare every drug with >=5 MM lines and >=10 Mature_B lines
    drug_rows = []
    for (ds, dname), grp in gdsc_sub.groupby(["dataset", "DRUG_NAME"]):
        g_mm = grp[grp["lineage_group"] == "MM"]
        g_b = grp[grp["lineage_group"] == "Mature_B_Lymphoma_CLL"]
        if len(g_mm) < 5 or len(g_b) < 10:
            continue
        _, p_ic50 = stats.mannwhitneyu(g_mm["LN_IC50"], g_b["LN_IC50"])
        _, p_auc = stats.mannwhitneyu(g_mm["AUC"], g_b["AUC"])
        # Within MM: correlation with ploidy
        gm_pl = g_mm[["ploidy", "LN_IC50", "AUC"]].dropna()
        if len(gm_pl) >= 8:
            rho_pl, p_pl = stats.spearmanr(gm_pl["ploidy"], gm_pl["LN_IC50"])
        else:
            rho_pl, p_pl = np.nan, np.nan
        drug_rows.append({
            "dataset": ds, "drug_name": dname,
            "putative_target": grp["PUTATIVE_TARGET"].dropna().iloc[0] if grp["PUTATIVE_TARGET"].notna().any() else "",
            "pathway": grp["PATHWAY_NAME"].dropna().iloc[0] if grp["PATHWAY_NAME"].notna().any() else "",
            "n_MM": len(g_mm), "MM_median_LN_IC50": g_mm["LN_IC50"].median(), "MM_median_AUC": g_mm["AUC"].median(),
            "n_MatureB": len(g_b), "MatureB_median_LN_IC50": g_b["LN_IC50"].median(), "MatureB_median_AUC": g_b["AUC"].median(),
            "delta_LN_IC50_MM_minus_B": g_mm["LN_IC50"].median() - g_b["LN_IC50"].median(),
            "delta_AUC_MM_minus_B": g_mm["AUC"].median() - g_b["AUC"].median(),
            "p_mw_LN_IC50": p_ic50, "p_mw_AUC": p_auc,
            "MM_ploidy_vs_IC50_rho": rho_pl, "MM_ploidy_vs_IC50_p": p_pl,
        })
    drug_df = pd.DataFrame(drug_rows).sort_values("delta_LN_IC50_MM_minus_B")
    drug_df.to_csv(TABLES_DIR / "Table_WP6_GDSC_DrugSensitivity_MM_vs_MatureB.tsv", sep="\t", index=False)

    # Print key mechanism-linked drugs
    key_drugs = ["Bortezomib", "MG-132", "Venetoclax", "Navitoclax", "AZD5991", "MIM1",
                 "Ibrutinib", "Idelalisib", "Palbociclib", "Ribociclib", "AZD6738", "VE-822",
                 "MK-1775", "AZD7762", "Alisertib", "Lenalidomide", "Melphalan", "Doxorubicin"]
    kd = drug_df[drug_df["drug_name"].str.lower().isin([x.lower() for x in key_drugs])]
    print("\n  Key mechanism-anchored drug comparisons (negative delta_LN_IC50 = MORE sensitive in MM):", flush=True)
    print(kd[["dataset", "drug_name", "putative_target", "MM_median_LN_IC50", "MatureB_median_LN_IC50", "delta_LN_IC50_MM_minus_B", "p_mw_LN_IC50"]].to_string(index=False), flush=True)
    print("\n  Top 10 MM-selective drugs overall:", flush=True)
    print(drug_df[["dataset", "drug_name", "putative_target", "delta_LN_IC50_MM_minus_B", "p_mw_LN_IC50"]].head(10).to_string(index=False), flush=True)
    print("\n=== [WP6-DepMap/GDSC] COMPLETE ===", flush=True)


if __name__ == "__main__":
    main()
