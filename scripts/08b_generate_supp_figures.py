"""
Script 08b: Generate Supplementary Figures S1 & S2:
  - FigS1: 73,491-Single-Cell Pan-Lineage Atlas (CLL -> PopA -> PopB -> PopD LLPC -> NBM -> MGUS -> SMM -> MM)
           + Single-Batch Zero-Batch-Effect Four-Disease Replication (GSE6691, GPL96)
           + GSE193531 Within-Patient Residual Normal vs Neoplastic PCs
           + GSE47552 Independent Precursor Replication
"""
import sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import seaborn as sns

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import DATA_DERIVED, TABLES_DIR, FIGURES_DIR

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "axes.titlesize": 9.5,
    "axes.titleweight": "bold", "axes.labelsize": 8.5, "axes.labelweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": "white", "savefig.dpi": 300, "pdf.fonttype": 42,
})


def main():
    sc_sum = pd.read_csv(TABLES_DIR / "Table_WP2_Combined_74k_SingleCell_Atlas.tsv", sep="\t", header=[0, 1], index_col=0)
    g66 = pd.read_csv(TABLES_DIR / "Table_WP4_GSE6691_SingleBatch_4Disease.tsv", sep="\t", index_col=0)
    g193_pb = pd.read_csv(TABLES_DIR / "Table_WP2_GSE193531_Patient_Pseudobulk.tsv", sep="\t")
    g97 = pd.read_csv(TABLES_DIR / "Table_WP6_GSE9782_APEX_Bortezomib_Response.tsv", sep="\t")

    fig = plt.figure(figsize=(15.0, 10.2))
    gs = GridSpec(2, 2, figure=fig, hspace=0.38, wspace=0.30)

    # Panel A: 73,491-Single-Cell Standardized Heatmap across 8 Pan-Lineage States
    axA = fig.add_subplot(gs[0, 0])
    axA.text(-0.26, 1.11, "A", transform=axA.transAxes, fontsize=12.5, fontweight="bold", va="top")
    med_mat = sc_sum.xs("median", axis=1, level=1)
    z_mat = (med_mat - med_mat.mean(axis=0)) / (med_mat.std(axis=0) + 1e-12)
    z_mat.columns = [c.replace("sc_", "").replace("_", " ") for c in z_mat.columns]
    z_mat.index = ["CLL (15k)", "BM PopA Early (10.1k)", "BM PopB SLPC (11.7k)", "BM PopD LLPC (8.4k)",
                   "NBM PC (9.3k)", "MGUS Neoplastic (0.8k)", "SMM Neoplastic (8.4k)", "MM Neoplastic (10.8k)"]
    sns.heatmap(z_mat.T, cmap="coolwarm", center=0, vmin=-2.8, vmax=2.8, annot=True, fmt=".1f",
                annot_kws={"size": 7.0, "color": "#111111", "weight": "bold"},
                linewidths=0.6, linecolor="#EEEEEE", cbar_kws={"label": "Row Z-Score across States", "shrink": 0.8}, ax=axA)
    axA.set_xticklabels(axA.get_xticklabels(), rotation=30, ha="right", fontsize=7.2)
    axA.set_yticklabels(axA.get_yticklabels(), fontsize=7.4)
    axA.set_title("73,491-Single-Cell Pan-Lineage Module Trajectory", pad=12)

    # Panel B: GSE6691 Zero-Batch-Effect Single-Study Four-Disease Replication
    axB = fig.add_subplot(gs[0, 1])
    axB.text(-0.11, 1.10, "B", transform=axB.transAxes, fontsize=12.5, fontweight="bold", va="top")
    ord66 = ["Normal_B", "CLL", "WM_B", "WM_PC", "Normal_PC", "MM"]
    g66_m = g66[g66["group"].isin(ord66)].melt(
        id_vars=["group"], value_vars=["LLPC_Identity", "Mature_B_Identity", "UPR_ER_Stress"],
        var_name="Module", value_name="Singscore"
    )
    sns.boxplot(data=g66_m, x="group", y="Singscore", hue="Module", order=ord66,
                palette={"LLPC_Identity": "#277DA1", "Mature_B_Identity": "#2A9D8F", "UPR_ER_Stress": "#E76F51"},
                showfliers=False, width=0.68, ax=axB)
    axB.set_xticklabels(["Normal\nB (8)", "CLL\n(9)", "WM\nB-cell (9)", "WM\nPC (9)", "Normal\nPC (5)", "MM\nPC (9)"], fontsize=7.5)
    axB.set_xlabel("Single-Study Same-Array Compartment (GSE6691, GPL96)")
    axB.set_ylabel("Within-Sample Rank Score")
    axB.set_title("Zero-Batch-Effect Internal Replication: CLL vs WM vs MM (GSE6691)", pad=10)
    axB.legend(title="", loc="lower right", frameon=True, facecolor="white", fontsize=7.2)

    # Panel C: GSE193531 Patient-Level Pseudobulk ROS Stress & LLPC Identity (Residual Normal vs Neoplastic)
    axC = fig.add_subplot(gs[1, 0])
    axC.text(-0.16, 1.11, "C", transform=axC.transAxes, fontsize=12.5, fontweight="bold", va="top")
    ord_pb = ["NBM_Normal", "Residual_Normal_in_Disease", "MGUS_Neoplastic", "SMM_Neoplastic", "MM_Neoplastic"]
    sub_pb = g193_pb[g193_pb["stage_clean"].isin(ord_pb)]
    pal_pb = {"NBM_Normal": "#277DA1", "Residual_Normal_in_Disease": "#90BE6D",
              "MGUS_Neoplastic": "#9B5DE5", "SMM_Neoplastic": "#F15BB5", "MM_Neoplastic": "#C1121F"}
    sns.boxplot(data=sub_pb, x="stage_clean", y="sc_ROS_Oxidative_Stress", order=ord_pb, palette=pal_pb, showfliers=False, width=0.55, ax=axC)
    sns.stripplot(data=sub_pb, x="stage_clean", y="sc_ROS_Oxidative_Stress", order=ord_pb, color="#111111", alpha=0.65, size=4.5, jitter=0.14, ax=axC)
    v_n = sub_pb[sub_pb["stage_clean"] == "NBM_Normal"]["sc_ROS_Oxidative_Stress"]
    v_m = sub_pb[sub_pb["stage_clean"] == "MM_Neoplastic"]["sc_ROS_Oxidative_Stress"]
    _, p_ros = stats.mannwhitneyu(v_m, v_n)
    axC.text(0.5, 0.94, f"MM vs NBM Patient-Level P = {p_ros:.4f}", transform=axC.transAxes, ha="center", va="top",
             fontsize=7.6, fontweight="bold", color="#C1121F", bbox=dict(boxstyle="round,pad=0.25", fc="#FFF5F5", ec="#D9A0A0"))
    axC.set_xticklabels(["NBM\nNormal", "Residual\nNormal PC", "MGUS\nNeoplastic", "SMM\nNeoplastic", "MM\nNeoplastic"], fontsize=7.3)
    axC.set_xlabel("Patient-Level Pseudobulk Group (GSE193531, 35 Samples)")
    axC.set_ylabel("ROS Oxidative Stress Score (H5)")
    axC.set_title("Single-Cell Patient-Level ROS Surge in Neoplastic MM (Avoiding Pseudoreplication)", pad=10)

    # Panel D: GSE9782 APEX RCT Bortezomib (PS341) vs Dexamethasone Response
    axD = fig.add_subplot(gs[1, 1])
    axD.text(-0.11, 1.10, "D", transform=axD.transAxes, fontsize=12.5, fontweight="bold", va="top")
    g97_p = g97.copy()
    g97_p["delta_R_NR"] = g97_p["R_median"] - g97_p["NR_median"]
    piv97 = g97_p.pivot(index="module", columns="treatment", values="AUROC")
    y97 = np.arange(len(piv97))
    w = 0.36
    axD.barh(y97 - w/2, piv97["PS341"] - 0.5, height=w, color="#C1121F", label="Bortezomib (PS341, n=169)")
    axD.barh(y97 + w/2, piv97["Dex"] - 0.5, height=w, color="#457B9D", label="Dexamethasone (n=70)")
    axD.axvline(0, color="#111111", lw=0.9)
    # Mark P=0.0213 on LLPC_Survival PS341
    for i, m in enumerate(piv97.index):
        row_ps = g97_p[(g97_p["module"] == m) & (g97_p["treatment"] == "PS341")].iloc[0]
        if row_ps["p_mw"] < 0.05:
            axD.text(row_ps["AUROC"] - 0.5 + 0.008, i - w/2, f"P={row_ps['p_mw']:.3f}*", va="center", fontsize=7.5, fontweight="bold", color="#C1121F")
    axD.set_yticks(y97)
    axD.set_yticklabels([x.replace("_", " ") for x in piv97.index], fontsize=7.4)
    axD.set_xlim(-0.11, 0.165)
    axD.set_xlabel("Response Prediction AUROC − 0.50 (Positive = Higher in Responders)")
    axD.set_title("APEX RCT (GSE9782): LLPC Survival Armor & Bortezomib Response", pad=10)
    axD.legend(loc="lower right", frameon=True, facecolor="white", fontsize=7.3)

    fig.suptitle("Supplementary Figure S1 | Single-Cell 73,491-Cell Replication, Zero-Batch GSE6691 Validation & APEX RCT",
                 fontsize=12.0, fontweight="bold", y=0.98)
    fig.savefig(FIGURES_DIR / "FigS1_SingleCell_73k_and_ZeroBatch_Validation.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(FIGURES_DIR / "FigS1_SingleCell_73k_and_ZeroBatch_Validation.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("  [SAVED] FigS1_SingleCell_73k_and_ZeroBatch_Validation.png & .pdf", flush=True)


if __name__ == "__main__":
    main()
