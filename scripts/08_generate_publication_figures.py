"""
Script 08: Generate all 6 publication-grade multi-panel figures (300 DPI PNG + vector PDF)
for Branch 1: Pan-Lineage Multi-Omic Deconstruction of the Genomic Complexity Cliff
(CLL / WM / MALT vs MGUS / SMM / MM).

Design principles:
  - Nature / Blood Cancer Discovery / Leukemia publication aesthetic
  - Clean sans-serif typography, colorblind-safe Okabe-Ito/Viridis-inspired palette
  - Explicit sample sizes (n), exact P-values / CIs, zero overlapping labels
  - Zero hidden/white text (strictly complying with submission-package-qc policy)
"""
import sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import seaborn as sns
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test
from sklearn.metrics import roc_curve, roc_auc_score
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import DATA_DERIVED, TABLES_DIR, FIGURES_DIR, DISEASE_COLORS

# Global publication rcParams
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.2,
    "axes.titleweight": "bold",
    "axes.titlepad": 11,
    "axes.labelsize": 8.5,
    "axes.labelweight": "bold",
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.5,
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


def save_fig(fig, name: str):
    fig.savefig(FIGURES_DIR / f"{name}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(FIGURES_DIR / f"{name}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  [SAVED] {name}.png & .pdf", flush=True)


def add_panel_label(ax, label: str, x=-0.14, y=1.12):
    ax.text(x, y, label, transform=ax.transAxes, fontsize=12.5, fontweight="bold", va="top", ha="left", color="#111111")


# ==============================================================================
# FIGURE 1: Age-Adjusted Pan-Lineage Genomic Complexity Cliff (WP1)
# ==============================================================================
def make_fig1():
    print("\n--- Generating Figure 1: Age-Adjusted Pan-Lineage Genomic Complexity Cliff ---", flush=True)
    mach = pd.read_csv(DATA_DERIVED / "wp1_machado2022_genomes.tsv", sep="\t")
    cll = pd.read_csv(DATA_DERIVED / "wp1_cllmap_patient_genomics.tsv", sep="\t")
    mm_p = DATA_DERIVED / "wp1_commpass_patient_genomics.tsv"
    comb_p = DATA_DERIVED / "wp1_mm_vs_cll_age_matched_patients.tsv"
    if not mm_p.exists() or not comb_p.exists():
        print("  [SKIP Fig1] Waiting for CoMMpass genomics.", flush=True)
        return
    mm = pd.read_csv(mm_p, sep="\t")
    comb = pd.read_csv(comb_p, sep="\t")
    reg = pd.read_csv(TABLES_DIR / "Table_WP1_AgeAdjusted_MM_vs_CLL_Complexity_Cliff.tsv", sep="\t")
    mm5 = pd.read_csv(DATA_DERIVED / "wp5_commpass_paired_multiomics.tsv", sep="\t") if (DATA_DERIVED / "wp5_commpass_paired_multiomics.tsv").exists() else None

    fig = plt.figure(figsize=(14.5, 10.5))
    gs = GridSpec(2, 2, figure=fig, hspace=0.35, wspace=0.28)

    # Panel A: Machado 2022 Normal B/HSPC Age-Accumulation Trajectories vs Malignant WGS Benchmarks
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A")
    ct_styles = [
        ("HSPC", "#6C757D", "o", "Normal HSPC (n=82, 15.4/yr)"),
        ("Naive_B", "#48CAE4", "s", "Normal Naive B (n=85, 14.1/yr)"),
        ("Memory_B", "#277DA1", "^", "Normal Memory B (n=74, +1,078 GC)"),
    ]
    x_grid = np.linspace(0, 82, 100)
    for ct, col, mk, lbl in ct_styles:
        sub = mach[mach["CellType"] == ct].dropna(subset=["Age", "N_snv"])
        axA.scatter(sub["Age"], sub["N_snv"], s=16, alpha=0.55, color=col, marker=mk, edgecolors="none", label=lbl)
        sl, ic, _, _, _ = stats.linregress(sub["Age"], sub["N_snv"])
        axA.plot(x_grid, ic + sl * x_grid, color=col, lw=2.0)

    # Overlay published WGS median malignant benchmarks at typical diagnostic ages (transparently annotated)
    wgs_bench = [
        ("CLL (WGS ref)", 62, 2200, "#2A9D8F", "D", (31, 1450)),
        ("WM (Maclachlan WGS)", 65, 2806, "#E9C46A", "P", (25, 2820)),
        ("MALT (WGS ref)", 64, 3000, "#F4A261", "X", (31, 3780)),
        ("NDMM (WGS ref)", 66, 5200, "#C1121F", "*", (53, 5650)),
    ]
    for nm, ag, val, col, mk, (tx, ty) in wgs_bench:
        ms = 145 if mk == "*" else 78
        axA.scatter([ag], [val], s=ms, color=col, marker=mk, edgecolors="#111111", lw=0.9, zorder=6)
        axA.annotate(f"{nm}\n(~{val:,} SNVs)", xy=(ag, val), xytext=(tx, ty),
                     fontsize=7.1, fontweight="bold", color="#222222",
                     bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.8),
                     arrowprops=dict(arrowstyle="->", color="#444444", lw=0.85))
    axA.set_xlabel("Chronological Donor / Patient Age (Years)")
    axA.set_ylabel("Whole-Genome Somatic SNVs per Cell / Tumor")
    axA.set_title("Physiological B-Cell Age Clock vs Malignant WGS Burden")
    axA.set_ylim(-200, 6750)
    axA.legend(loc="upper left", frameon=True, facecolor="#FAFAFA", edgecolor="#DDDDDD", fontsize=6.8)

    # Panel B: Age-Stratified (<60, 60-70, >70) Patient-Level Coding TMB: MM vs M-CLL vs U-CLL
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B")
    comb_b = comb.dropna(subset=["age_bin", "tmb_38Mb"]).copy()
    comb_b["plot_grp"] = np.where(comb_b["disease"] == "MM", "MM (CoMMpass)",
                         np.where(comb_b["subtype"] == "M-CLL", "M-CLL (CLLmap)", "U-CLL (CLLmap)"))
    pal_b = {"M-CLL (CLLmap)": "#48CAE4", "U-CLL (CLLmap)": "#0077B6", "MM (CoMMpass)": "#C1121F"}
    order_ab = ["<60", "60-70", ">70"]
    hue_ord = ["M-CLL (CLLmap)", "U-CLL (CLLmap)", "MM (CoMMpass)"]
    sns.boxplot(data=comb_b, x="age_bin", y="tmb_38Mb", hue="plot_grp", order=order_ab, hue_order=hue_ord,
                palette=pal_b, showfliers=False, width=0.68, linewidth=1.0, ax=axB)
    axB.set_ylim(0, 4.35)
    for xi, ab in enumerate(order_ab):
        vm = comb_b[(comb_b["age_bin"] == ab) & (comb_b["disease"] == "MM")]["tmb_38Mb"]
        vc = comb_b[(comb_b["age_bin"] == ab) & (comb_b["disease"] == "CLL")]["tmb_38Mb"]
        _, p = stats.mannwhitneyu(vm, vc)
        axB.text(xi, 3.55, f"MM vs CLL\n{fmt_p(p)}\n(med {vm.median():.2f} vs {vc.median():.2f})",
                 ha="center", va="top", fontsize=7.1, fontweight="bold", color="#222222",
                 bbox=dict(boxstyle="round,pad=0.25", fc="#FFF5F5", ec="#D9A0A0", lw=0.6))
    r_tmb = reg[reg["metric"] == "TMB_nonsyn_conservative_38Mb_vs_CLL"].iloc[0]
    axB.set_xlabel("Age Stratum at Diagnosis (Years)")
    axB.set_ylabel("Coding Nonsynonymous TMB (mut/Mb)")
    axB.set_title(f"Age-Stratified TMB Cliff (Age-adj β={r_tmb['beta_MM_age_adjusted_log1p']:.2f}, {fmt_p(r_tmb['p_MM_age_adjusted'])})")
    axB.legend(title="", loc="upper center", ncol=3, frameon=True, facecolor="#FAFAFA", fontsize=6.9)

    # Panel C: Multi-Dimensional Complexity Ladder (Drivers & Arm/Focal CNVs: CLL vs MM Subtypes)
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C")
    # Build tidy per-patient driver & CNV comparison across M-CLL, U-CLL, MM_HRD, MM_NonHRD
    c_sub = comb.dropna(subset=["n_driver_muts", "n_cnv_events"]).copy()
    c_sub["grp"] = c_sub["subtype"].replace({"MM_Hyperdiploid": "MM (HRD)", "MM_NonHyperdiploid": "MM (Non-HRD)"})
    ord_c = [g for g in ["M-CLL", "U-CLL", "MM (Non-HRD)", "MM (HRD)"] if g in c_sub["grp"].unique()]
    pal_c = {"M-CLL": "#48CAE4", "U-CLL": "#0077B6", "MM (Non-HRD)": "#E63946", "MM (HRD)": "#9B0E1A"}
    sns.violinplot(data=c_sub, x="grp", y="n_cnv_events", order=ord_c, palette=pal_c, inner="box", cut=0, linewidth=1.0, ax=axC)
    # Add reference horizontal guides for WM (del6q ~1-2 CNAs) & MALT (+3/+18 ~1-2 CNAs)
    axC.axhline(1.5, ls="--", color="#E9C46A", lw=1.3, label="WM / MALT ref median (~1–2 CNAs)")
    for xi, g in enumerate(ord_c):
        vals = c_sub.loc[c_sub["grp"] == g, "n_cnv_events"]
        y_lbl = 26.8 if xi < 3 else 29.2
        axC.text(xi, y_lbl, f"n={len(vals)}\nmed={vals.median():.0f}",
                 ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#111111",
                 bbox=dict(boxstyle="round,pad=0.18", fc="#F8F9FA", ec="#CCCCCC", lw=0.6))
    r_cnv = reg[reg["metric"] == "CNV_Events_Arm_vs_CLLmap"].iloc[0]
    axC.set_ylim(-0.5, 34.5)
    axC.set_xlabel("Disease / Cytogenetic Subgroup")
    axC.set_ylabel("Arm/Recurrent Copy Number Events per Patient")
    axC.set_title(f"Copy Number Complexity Cliff (Age-adj {fmt_p(r_cnv['p_MM_age_adjusted'])})")
    axC.legend(loc="upper left", frameon=True, facecolor="#FAFAFA", fontsize=7.2)

    # Panel D: MM Structural Complexity & Chromothripsis-Like Burden by Molecular Subtype (CoMMpass WGS)
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D")
    src_d = mm5 if mm5 is not None else mm
    sub_col = "MM_subtype" if "MM_subtype" in src_d.columns else "subtype"
    d_sub = src_d.dropna(subset=["n_wgs_breakpoints", "FGA", "chromothripsis_like"]).copy()
    ord_d = [x for x in ["t(11;14)_CCND1", "Hyperdiploid", "t(4;14)_NSD2", "t(14;16/20)_MAF", "Other_NonHRD"] if x in d_sub[sub_col].unique()]
    if not ord_d:
        ord_d = sorted(d_sub[sub_col].unique())
    pal_d = {"t(11;14)_CCND1": "#457B9D", "Hyperdiploid": "#E76F51", "t(4;14)_NSD2": "#9B5DE5",
             "t(14;16/20)_MAF": "#C1121F", "Other_NonHRD": "#6C757D"}
    sns.boxplot(data=d_sub, x=sub_col, y="n_wgs_breakpoints", order=ord_d, palette=pal_d, showfliers=False, width=0.58, ax=axD)
    axD.axhline(1.18, ls="--", color="#277DA1", lw=1.3, label="Normal Memory B WGS (mean 1.2 SVs, Machado 2022)")
    # Annotate chromothripsis-like % & median FGA cleanly above upper whiskers
    ymax = max(np.nanpercentile(d_sub["n_wgs_breakpoints"], 95), 98) * 1.18
    axD.set_ylim(-6, ymax * 1.14)
    for xi, st in enumerate(ord_d):
        s_g = d_sub[d_sub[sub_col] == st]
        ct_pct = s_g["chromothripsis_like"].mean() * 100
        fga_med = s_g["FGA"].median() * 100
        axD.text(xi, ymax * 1.09, f"n={len(s_g)}\nCT-like:{ct_pct:.0f}%\nFGA:{fga_med:.0f}%",
                 ha="center", va="top", fontsize=7.0, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.2", fc="#F8F9FA", ec="#CCCCCC", lw=0.6))
    axD.set_xticklabels([x.replace("_", "\n") for x in ord_d], fontsize=7.5)
    axD.set_xlabel("MMRF-CoMMpass Molecular Subtype (WGS)")
    axD.set_ylabel("WGS Structural Copy-Number Breakpoints")
    axD.set_title("WGS Breakpoints, FGA & Chromothripsis-Like Oscillations in MM")
    axD.legend(loc="lower right", frameon=True, facecolor="#FAFAFA", fontsize=7.1)

    fig.suptitle("Figure 1 | Age-Adjusted Multi-Dimensional Genomic Complexity Cliff in Multiple Myeloma",
                 fontsize=12.5, fontweight="bold", y=0.98)
    save_fig(fig, "Fig1_PanLineage_Complexity_Cliff")


# ==============================================================================
# FIGURE 2: Unified Normal B -> LLPC Maturation Trajectory & GRN Inheritance (WP2)
# ==============================================================================
def make_fig2():
    print("--- Generating Figure 2: LLPC Maturation Trajectory & GRN Decomposition ---", flush=True)
    g175 = pd.read_csv(TABLES_DIR / "Table_WP2_GSE175384_Sample_Scores.tsv", sep="\t", index_col=0)
    tf_df = pd.read_csv(TABLES_DIR / "Table_WP2_GSE175384_CollecTRI_TF_Partition.tsv", sep="\t")
    gpl570 = pd.read_csv(DATA_DERIVED / "wp4_gpl570_pan_lineage_sample_scores.tsv", sep="\t", index_col=0)
    sc_llpc = pd.read_csv(TABLES_DIR / "Table_WP2_GSE230705_DonorPop_Pseudobulk.tsv", sep="\t")
    sc_comb = pd.read_csv(TABLES_DIR / "Table_WP2_Combined_74k_SingleCell_Atlas.tsv", sep="\t", header=[0, 1], index_col=0) if (TABLES_DIR / "Table_WP2_Combined_74k_SingleCell_Atlas.tsv").exists() else None

    fig = plt.figure(figsize=(15.0, 10.5))
    gs = GridSpec(2, 2, figure=fig, hspace=0.36, wspace=0.28)

    # Panel A: FACS-Purified Normal PC Maturation -> MGUS -> AL -> MM (GSE175384, n=111)
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A")
    ord_a = ["Normal_PB", "Normal_CircPC", "Normal_BM_SLPC_CD39p", "Normal_BM_SLPC_CD19p",
             "Normal_BM_IntPC_CD19n", "Normal_BM_LLPC_CD19nCD81n", "MGUS", "AL", "MM"]
    short_a = ["PB\n(n=9)", "Circ\nPC (7)", "SLPC\n39+(5)", "SLPC\n19+(8)", "IntPC\n19-(5)", "LLPC\n19-81-(7)", "MGUS\n(6)", "AL\n(32)", "MM\n(32)"]
    med_a = g175.groupby("fine_stage")[["LLPC_Maturation_Index", "LLPC_Identity", "Mature_B_Identity", "UPR_ER_Stress", "Proliferation_Escape"]].median().loc[ord_a]
    x = np.arange(len(ord_a))
    axA.axvspan(5.5, 8.5, color="#FFF0F0", alpha=0.65, label="Clonal PC Disorders")
    axA.plot(x, med_a["LLPC_Maturation_Index"] / 2.0, "-o", color="#277DA1", lw=2.3, ms=6, label="LLPC Maturation Index (÷2)")
    axA.plot(x, med_a["LLPC_Identity"], "-s", color="#1D3557", lw=2.0, ms=5.5, label="LLPC Identity Core")
    axA.plot(x, med_a["UPR_ER_Stress"], "-^", color="#E76F51", lw=2.0, ms=5.5, label="UPR / ER Stress (H5)")
    axA.plot(x, med_a["Mature_B_Identity"], "--D", color="#2A9D8F", lw=1.8, ms=5, label="Mature B-Cell Identity")
    axA.plot(x, med_a["Proliferation_Escape"], ":v", color="#C1121F", lw=2.0, ms=5.5, label="Proliferation Escape (H4)")
    axA.axhline(0, color="#AAAAAA", lw=0.7, ls=":")
    axA.set_xticks(x)
    axA.set_xticklabels(short_a, fontsize=7.0)
    axA.set_ylim(-1.72, 2.25)
    axA.set_ylabel("Standardized Module Score (GSE175384)")
    axA.set_title("FACS-Sorted Normal PC Maturation -> LLPC -> MGUS/AL/MM (n=111)", pad=10)
    axA.legend(loc="upper right", ncol=2, frameon=True, facecolor="white", fontsize=6.7)

    # Panel B: Paired Donor Single-Cell Validation (GSE230705 PopA->PopB->PopD LLPC, 30,154 cells)
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B")
    piv_b = sc_llpc.pivot(index="donor", columns="pop", values="sc_LLPC_Maturation_Index")[["popA", "popB", "popD"]]
    piv_mb = sc_llpc.pivot(index="donor", columns="pop", values="sc_Mature_B_Identity")[["popA", "popB", "popD"]]
    x3 = np.array([0, 1, 2])
    for d in piv_b.index:
        axB.plot(x3 - 0.12, piv_b.loc[d].values, "-o", color="#277DA1", alpha=0.75, lw=1.6, ms=5.5)
        axB.plot(x3 + 0.12, piv_mb.loc[d].values, "--s", color="#2A9D8F", alpha=0.75, lw=1.6, ms=5.0)
    # Bold donor means
    axB.plot(x3 - 0.12, piv_b.mean(axis=0).values, "-o", color="#0B3C5D", lw=3.0, ms=8, label="LLPC Maturation Index (paired P=0.025)")
    axB.plot(x3 + 0.12, piv_mb.mean(axis=0).values, "--s", color="#186A5E", lw=3.0, ms=7.5, label="Mature B-Cell Identity (paired P=0.018)")
    axB.set_xticks(x3)
    axB.set_xticklabels(["PopA\nCD19+ CD138-\n(Early BM PC)\n10,136 cells",
                         "PopB\nCD19+ CD138+\n(SLPC)\n11,661 cells",
                         "PopD\nCD19- CD138+\n(LLPC)\n8,357 cells"], fontsize=7.6)
    axB.set_ylabel("Single-Cell Donor Pseudobulk Score")
    axB.set_title("Single-Cell BM LLPC Validation (GSE230705, 5 Donors, 30,154 Cells)", pad=10)
    axB.legend(loc="upper center", frameon=True, facecolor="#FAFAFA", fontsize=7.4)

    # Panel C: Pan-4-Disease GPL570 Super-Atlas 2D Differentiation Landscape (n=1,023)
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C")
    plot_d4 = gpl570[gpl570["disease_4"].isin(["CLL", "WM", "MALT", "Normal_PC", "MGUS", "SMM", "MM"])].copy()
    for d4 in ["CLL", "MALT", "WM", "Normal_PC", "MGUS", "SMM", "MM"]:
        s = plot_d4[plot_d4["disease_4"] == d4]
        axC.scatter(s["Mature_B_Identity"], s["LLPC_Identity"], s=14, alpha=0.45,
                    color=DISEASE_COLORS.get(d4, "#555555"), edgecolors="none")
        # Centroid marker + label
        mx, my = s["Mature_B_Identity"].median(), s["LLPC_Identity"].median()
        axC.scatter([mx], [my], s=110, color=DISEASE_COLORS.get(d4, "#555555"), edgecolors="#111111", lw=1.2, zorder=6, label=f"{d4} (n={len(s)})")
    # Draw directional trajectory arrow CLL -> MALT -> WM -> Normal_PC -> MM
    pts = [(plot_d4[plot_d4["disease_4"] == g]["Mature_B_Identity"].median(),
            plot_d4[plot_d4["disease_4"] == g]["LLPC_Identity"].median()) for g in ["CLL", "MALT", "WM", "Normal_PC", "MM"]]
    for i in range(len(pts) - 1):
        axC.annotate("", xy=pts[i+1], xytext=pts[i], arrowprops=dict(arrowstyle="->", color="#222222", lw=1.5, ls="--"))
    axC.set_xlabel("Mature B-Cell Identity Singscore (GPL570)")
    axC.set_ylabel("LLPC Terminal Identity Singscore (GPL570)")
    axC.set_title(f"Same-Platform GPL570 Four-Disease Lineage Map (n={len(plot_d4):,})")
    axC.legend(loc="lower left", ncol=2, frameon=True, facecolor="white", fontsize=7.0)

    # Panel D: CollecTRI GRN TF Regulon Partition (GSE175384, 523 TFs)
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D")
    cat_pal = {
        "Inherited_LLPC_Program": "#277DA1",
        "Malignant_Hijacking_MM": "#C1121F",
        "Extinct_PB_Bcell_Program": "#2A9D8F",
        "Lost_in_MM_vs_LLPC": "#F4A261",
        "Neutral_or_Mixed": "#CCCCCC",
    }
    for cat in ["Neutral_or_Mixed", "Extinct_PB_Bcell_Program", "Lost_in_MM_vs_LLPC", "Inherited_LLPC_Program", "Malignant_Hijacking_MM"]:
        s = tf_df[tf_df["category"] == cat]
        al = 0.30 if cat == "Neutral_or_Mixed" else 0.85
        sz = 14 if cat == "Neutral_or_Mixed" else 38
        lbl = f"{cat.replace('_', ' ')} (n={len(s)})"
        axD.scatter(s["delta_LLPC_vs_PB"], s["delta_MM_vs_LLPC"], s=sz, alpha=al, color=cat_pal[cat], edgecolors="none", label=lbl)
    axD.axhline(0, color="#666666", lw=0.8, ls="--")
    axD.axvline(0, color="#666666", lw=0.8, ls="--")
    # Label top representative TFs cleanly with non-overlapping manual offsets
    label_offsets = {
        "NPM1": (6, 3), "MYBL1": (-36, 9), "ZBTB7B": (7, -7), "HOXC8": (6, 8),
        "PAX8": (7, 2), "ZBTB33": (-36, -10), "ABL1": (6, 3), "SMARCA4": (6, 4),
        "DMTF1": (6, -8), "MAFA": (5, 4), "ETV6": (5, 5), "ETV5": (5, -4),
        "ZFPM2": (6, 2), "HMGA1": (6, 4), "MED1": (6, -5), "TFAM": (6, 3), "RFX5": (6, 5),
    }
    for tf_name, (ox, oy) in label_offsets.items():
        hit = tf_df[tf_df["TF"] == tf_name]
        if len(hit):
            r = hit.iloc[0]
            axD.annotate(tf_name, xy=(r["delta_LLPC_vs_PB"], r["delta_MM_vs_LLPC"]),
                         xytext=(ox, oy), textcoords="offset points", fontsize=6.8, fontweight="bold", color="#111111",
                         arrowprops=dict(arrowstyle="-", color="#777777", lw=0.5))
    axD.set_ylim(-0.62, 0.66)
    axD.set_xlabel("Physiological Maturation Shift: ΔTF Activity (Normal LLPC − PB)")
    axD.set_ylabel("Malignant Deviation: ΔTF Activity (MM − Normal LLPC)")
    axD.set_title("CollecTRI GRN Partitioning: Inherited LLPC vs Malignant Hijacking (523 TFs)", pad=10)
    axD.legend(loc="lower left", frameon=True, facecolor="white", fontsize=6.6)

    fig.suptitle("Figure 2 | Unified Mature B-to-LLPC Longevity Coordinate System and Gene Regulatory Network Partitioning",
                 fontsize=12.5, fontweight="bold", y=0.98)
    save_fig(fig, "Fig2_LLPC_Trajectory_and_GRN_Inheritance")


# ==============================================================================
# FIGURE 3: Molecular Clocks, Mutational Etiology & DNA Methylation Drift (WP3)
# ==============================================================================
def make_fig3():
    print("--- Generating Figure 3: Molecular Clocks, SBS Signatures & Epigenetic Mitotic Drift ---", flush=True)
    mach = pd.read_csv(DATA_DERIVED / "wp1_machado2022_genomes.tsv", sep="\t")
    rust = pd.read_csv(DATA_DERIVED / "wp3_rustad2020_mm_wgs_signatures.tsv", sep="\t")
    meth = pd.read_csv(TABLES_DIR / "Table_WP3_GSE21304_Methylation_Clock.tsv", sep="\t")
    cll = pd.read_csv(DATA_DERIVED / "wp1_cllmap_patient_genomics.tsv", sep="\t")
    mm5_p = DATA_DERIVED / "wp5_commpass_paired_multiomics.tsv"
    mm5 = pd.read_csv(mm5_p, sep="\t") if mm5_p.exists() else None

    fig = plt.figure(figsize=(15.0, 10.8))
    gs = GridSpec(2, 2, figure=fig, hspace=0.47, wspace=0.28)

    # Panel A: Stacked SBS Mutational Signature Etiology across Normal Lymphocytes -> SMM -> NDMM -> RRMM -> CoMMpass Subtypes
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A")
    sig_groups = []
    # Normal cells (Machado 2022)
    for ct, lbl in [("HSPC", "Normal\nHSPC"), ("Naive_B", "Normal\nNaive B"), ("Memory_B", "Normal\nMem B")]:
        s = mach[mach["CellType"] == ct]
        sbs5 = s["SBSblood"].mean()
        sbs1 = s["SBS1"].mean()
        sbs9 = s["SBS9"].mean()
        sbs18 = s["SBS18"].mean()
        apob = 0.0
        oth = max(0.0, 1.0 - (sbs5 + sbs1 + sbs9 + sbs18))
        sig_groups.append((lbl, sbs5, sbs1, sbs9, apob, sbs18, oth))
    # Rustad WGS SMM -> MM DG -> MM RR
    for st, lbl in [("SMM", "SMM\n(WGS)"), ("MM DG", "NDMM\n(WGS)"), ("MM RR", "RRMM\n(WGS)")]:
        s = rust[rust["Stage"] == st].dropna(subset=["SBS5"])
        if len(s) > 0:
            sbs5 = s["SBS5"].mean(); sbs1 = s["SBS1"].mean(); sbs9 = s["SBS9"].mean()
            apob = s["APOBEC_total"].mean(); sbs18 = s.get("SBS18", pd.Series([0])).mean()
            oth = max(0.0, 1.0 - (sbs5 + sbs1 + sbs9 + apob + sbs18))
            sig_groups.append((lbl, sbs5, sbs1, sbs9, apob, sbs18, oth))
    # CoMMpass WXS Subtypes (if ready)
    if mm5 is not None and "prop_SBS5" in mm5.columns:
        for st, lbl in [("Hyperdiploid", "MM HRD\n(WXS)"), ("t(11;14)_CCND1", "t(11;14)\n(WXS)"),
                        ("t(4;14)_NSD2", "t(4;14)\n(WXS)"), ("t(14;16/20)_MAF", "MAF\n(WXS)")]:
            s = mm5[mm5["MM_subtype"] == st].dropna(subset=["prop_SBS5"])
            if len(s) >= 5:
                sbs5 = s["prop_SBS5"].mean(); sbs1 = s["prop_SBS1"].mean(); sbs9 = s["prop_GC_AID"].mean()
                apob = s["prop_APOBEC"].mean(); sbs18 = s["prop_SBS18"].mean()
                oth = max(0.0, 1.0 - (sbs5 + sbs1 + sbs9 + apob + sbs18))
                sig_groups.append((lbl, sbs5, sbs1, sbs9, apob, sbs18, oth))

    sg_df = pd.DataFrame(sig_groups, columns=["Group", "SBS5 (H1 Resting Clock)", "SBS1 (Mitotic Clock)",
                                              "SBS9/AID (H2 GC Edit)", "APOBEC SBS2+13 (H3 Burst)",
                                              "SBS18 (H5 ROS)", "Other / SBS8 / MM1"])
    x = np.arange(len(sg_df))
    bottom = np.zeros(len(sg_df))
    pal_sig = ["#277DA1", "#48CAE4", "#E9C46A", "#C1121F", "#F4A261", "#BDBDBD"]
    for col, c in zip(sg_df.columns[1:], pal_sig):
        vals = sg_df[col].values * 100
        axA.bar(x, vals, bottom=bottom, color=c, edgecolor="white", lw=0.5, width=0.72, label=col)
        bottom += vals
    axA.set_xticks(x)
    axA.set_xticklabels(sg_df["Group"], fontsize=7.0)
    axA.set_ylim(0, 108)
    axA.set_ylabel("Mean Mutational Signature Contribution (%)")
    axA.set_title("Mutational Etiology: Clock (H1) vs GC/AID (H2) vs APOBEC (H3) vs ROS (H5)")
    axA.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3, frameon=False, fontsize=6.9)

    # Panel B: Chronological Age vs SBS5 (Gradual Clock) vs APOBEC / Breakpoints (Age-Independent Burst) in CoMMpass
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B")
    if mm5 is not None:
        sub_b = mm5.dropna(subset=["age_years", "cnt_SBS5", "n_wgs_breakpoints"]).copy()
        # Standardize both onto comparable Z-scale to directly contrast age slopes!
        sub_b["z_SBS5"] = (np.log1p(sub_b["cnt_SBS5"]) - np.log1p(sub_b["cnt_SBS5"]).mean()) / np.log1p(sub_b["cnt_SBS5"]).std()
        sub_b["z_BP"] = (np.log1p(sub_b["n_wgs_breakpoints"]) - np.log1p(sub_b["n_wgs_breakpoints"]).mean()) / np.log1p(sub_b["n_wgs_breakpoints"]).std()
        sub_b["z_APOB"] = (np.log1p(sub_b["cnt_APOBEC"].fillna(0)) - np.log1p(sub_b["cnt_APOBEC"].fillna(0)).mean()) / (np.log1p(sub_b["cnt_APOBEC"].fillna(0)).std() + 1e-9)
        for col, color, lbl in [("z_SBS5", "#277DA1", "SBS5 Resting Clock (H1)"),
                                ("z_APOB", "#C1121F", "APOBEC Burst (H3)"),
                                ("z_BP", "#9B5DE5", "WGS Structural Breakpoints (H3)")]:
            r_val, p_val = stats.spearmanr(sub_b["age_years"], sub_b[col])
            sns.regplot(data=sub_b, x="age_years", y=col, scatter=False, color=color,
                        line_kws={"lw": 2.3}, label=f"{lbl}: ρ={r_val:.3f} ({fmt_p(p_val)})", ax=axB)
        axB.scatter(sub_b["age_years"], sub_b["z_SBS5"], s=8, alpha=0.18, color="#277DA1")
        axB.scatter(sub_b["age_years"], sub_b["z_BP"], s=8, alpha=0.18, color="#9B5DE5")
        axB.axhline(0, color="#999999", ls=":", lw=0.8)
        axB.set_ylim(-2.2, 2.5)
        axB.set_xlabel("MMRF-CoMMpass Patient Age at Diagnosis (Years)")
        axB.set_ylabel("Standardized Burden (Z-score)")
        axB.set_title(f"Age Dependence: Clock SBS5 vs Age-Independent Bursts (n={len(sub_b)})")
        axB.legend(loc="upper left", frameon=True, facecolor="white", fontsize=7.2)
    else:
        axB.text(0.5, 0.5, "Awaiting CoMMpass", ha="center", va="center")

    # Panel C: DNA Methylation Epigenetic Mitotic Clock Cliff (GSE21304, n=190)
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C")
    mcol = "epiCMIT_hypo_proxy" if "epiCMIT_hypo_proxy" in meth.columns else "epiCMIT_hypo_score"
    ord_m = [s for s in ["Normal_B", "Normal_PC", "MGUS", "NDMM", "PCL", "HMCL"] if s in meth["stage"].unique()]
    pal_m = {"Normal_B": "#6C757D", "Normal_PC": "#277DA1", "MGUS": "#9B5DE5", "NDMM": "#C1121F", "PCL": "#780000", "HMCL": "#222222"}
    sns.boxplot(data=meth, x="stage", y=mcol, order=ord_m, palette=pal_m, showfliers=False, width=0.55, ax=axC)
    sns.stripplot(data=meth, x="stage", y=mcol, order=ord_m, color="#222222", alpha=0.35, size=3.2, jitter=0.18, ax=axC)
    # Significance brackets
    v_npc = meth.loc[meth["stage"] == "Normal_PC", mcol]
    v_mg = meth.loc[meth["stage"] == "MGUS", mcol]
    v_mm = meth.loc[meth["stage"] == "NDMM", mcol]
    _, p1 = stats.mannwhitneyu(v_mg, v_npc)
    _, p2 = stats.mannwhitneyu(v_mm, v_mg)
    axC.plot([1, 1, 2, 2], [0.56, 0.59, 0.59, 0.56], color="#333333", lw=1.0)
    axC.text(1.5, 0.60, f"NS ({fmt_p(p1)})\nQuiescent MGUS", ha="center", va="bottom", fontsize=7.2, color="#444444")
    axC.plot([2, 2, 3, 3], [0.89, 0.92, 0.92, 0.89], color="#C1121F", lw=1.2)
    axC.text(2.5, 0.93, f"Mitotic Escape Cliff\n{fmt_p(p2)}", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color="#C1121F")
    axC.set_ylim(0.15, 1.09)
    axC.set_xticklabels([f"{s}\n(n={(meth['stage']==s).sum()})" for s in ord_m], fontsize=7.3)
    axC.set_xlabel("Plasma Cell Disease Continuum (GSE21304)")
    axC.set_ylabel("epiCMIT-Hypo Epigenetic Mitotic Clock")
    axC.set_title("Epigenetic Mitotic Clock: MGUS Quiescence vs NDMM Proliferative Surge")

    # Panel D: Parallel CLLmap epiCMIT vs SHM% & Genomic Complexity (n=925)
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D")
    cll_p = cll.dropna(subset=["CLI_epiCMIT", "tmb_nonsyn", "subtype"]).copy()
    cll_p = cll_p[cll_p["subtype"].isin(["M-CLL", "U-CLL"])]
    for st, col in [("M-CLL", "#48CAE4"), ("U-CLL", "#0077B6")]:
        s = cll_p[cll_p["subtype"] == st]
        r_v, p_v = stats.spearmanr(s["CLI_epiCMIT"], s["tmb_nonsyn"])
        axD.scatter(s["CLI_epiCMIT"], np.log1p(s["tmb_nonsyn"]), s=12, alpha=0.45, color=col,
                    label=f"{st} (n={len(s)}, ρ={r_v:.3f}, {fmt_p(p_v)})")
        sns.regplot(data=s, x="CLI_epiCMIT", y=np.log1p(s["tmb_nonsyn"]), scatter=False, color=col, line_kws={"lw": 2.0}, ax=axD)
    axD.set_xlabel("CLLmap Epigenetic Mitotic Clock (epiCMIT)")
    axD.set_ylabel("log(1 + Coding Nonsynonymous TMB)")
    axD.set_title("CLL Comparator: Mitotic Clock Tracks Gradual Point Mutation Burden (n=925)")
    axD.legend(loc="upper left", frameon=True, facecolor="white", fontsize=7.3)

    fig.suptitle("Figure 3 | Mutational Signature Clocks, Age-Independent Bursts, and Epigenetic Mitotic History",
                 fontsize=12.5, fontweight="bold", y=0.98)
    save_fig(fig, "Fig3_Molecular_Clocks_Signatures_and_Methylation")


# ==============================================================================
# FIGURE 4: Dual-Axis LLPC Quiescence vs OIS Escape & Double-Licensing (WP4)
# ==============================================================================
def make_fig4():
    print("--- Generating Figure 4: Dual-Axis LLPC Quiescence vs OIS Escape & Double-Licensing ---", flush=True)
    g64 = pd.read_csv(TABLES_DIR / "Table_WP4_GSE6477_Progression_Ploidy.tsv", sep="\t", index_col=0)
    g117 = pd.read_csv(TABLES_DIR / "Table_WP4_GSE117847_SMM_Progression.tsv", sep="\t", index_col=0)
    g187 = pd.read_csv(TABLES_DIR / "Table_WP4_GSE18736_MALT_Translocation.tsv", sep="\t", index_col=0)
    gpl570 = pd.read_csv(DATA_DERIVED / "wp4_gpl570_pan_lineage_sample_scores.tsv", sep="\t", index_col=0)
    mm5_p = DATA_DERIVED / "wp5_commpass_paired_multiomics.tsv"
    mm5 = pd.read_csv(mm5_p, sep="\t") if mm5_p.exists() else None

    fig = plt.figure(figsize=(15.0, 10.8))
    gs = GridSpec(2, 2, figure=fig, hspace=0.47, wspace=0.28)

    # Panel A: GSE6477 Biphasic OIS Barrier Collapse & Senescence Escape Surge (Normal PC -> MGUS -> SMM -> NDMM -> RRMM)
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A")
    ord64 = ["Normal_PC", "MGUS", "SMM", "NDMM", "RRMM"]
    x5 = np.arange(len(ord64))
    med64 = g64.groupby("stage")[["OIS_Barrier_Ortho", "Proliferation_Escape", "CIN_DDR_Stress", "Senescence_Escape_Index"]].median().loc[ord64]
    sem64 = g64.groupby("stage")[["OIS_Barrier_Ortho", "Proliferation_Escape", "CIN_DDR_Stress", "Senescence_Escape_Index"]].sem().loc[ord64]
    axA.errorbar(x5, med64["OIS_Barrier_Ortho"] * 4.0, yerr=sem64["OIS_Barrier_Ortho"] * 4.0, fmt="-o", color="#277DA1", lw=2.3, capsize=3, label="OIS Senescence Barrier (×4)")
    axA.errorbar(x5, med64["Proliferation_Escape"], yerr=sem64["Proliferation_Escape"], fmt="-s", color="#E76F51", lw=2.1, capsize=3, label="Proliferation Escape")
    axA.errorbar(x5, med64["CIN_DDR_Stress"], yerr=sem64["CIN_DDR_Stress"], fmt="-^", color="#9B5DE5", lw=2.1, capsize=3, label="CIN / DDR Stress")
    axA.errorbar(x5, med64["Senescence_Escape_Index"], yerr=sem64["Senescence_Escape_Index"], fmt="-D", color="#C1121F", lw=2.5, capsize=3, label="Composite Senescence Escape Index")
    axA.axhline(0, color="#888888", ls="--", lw=0.8)
    axA.set_xticks(x5)
    axA.set_xticklabels([f"{s}\n(n={(g64['stage']==s).sum()})" for s in ord64], fontsize=7.6)
    axA.set_ylabel("Single-Sample Rank Score (GSE6477)")
    axA.set_title("Biphasic OIS Firewall Peak in MGUS & Collapse in NDMM/RRMM (n=162)")
    axA.legend(loc="upper left", frameon=True, facecolor="white", fontsize=7.0)

    # Panel B: Longitudinal Paired SMM Progression (GSE117847): LLPC Identity Erosion Predicts Progression
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B")
    ord_s = ["non-progressed SMM", "progressed SMM", "active MM"]
    pal_s = {"non-progressed SMM": "#2A9D8F", "progressed SMM": "#F15BB5", "active MM": "#C1121F"}
    sns.boxplot(data=g117, x="diag", y="LLPC_Identity", order=ord_s, palette=pal_s, showfliers=False, width=0.5, ax=axB)
    sns.stripplot(data=g117, x="diag", y="LLPC_Identity", order=ord_s, color="#111111", alpha=0.7, size=5, jitter=0.14, ax=axB)
    v0 = g117.loc[g117["diag"] == "non-progressed SMM", "LLPC_Identity"]
    v1 = g117.loc[g117["diag"] == "progressed SMM", "LLPC_Identity"]
    v2 = g117.loc[g117["diag"] == "active MM", "LLPC_Identity"]
    _, p01 = stats.mannwhitneyu(v0, v1)
    _, p02 = stats.mannwhitneyu(v0, v2)
    auc_er = roc_auc_score([0]*len(v0) + [1]*len(v1), list(-v0) + list(-v1))
    ymax_b = g117["LLPC_Identity"].max()
    axB.plot([0, 0, 1, 1], [ymax_b + 0.004, ymax_b + 0.007, ymax_b + 0.007, ymax_b + 0.004], color="#222222", lw=1.1)
    axB.text(0.5, ymax_b + 0.008, f"AUROC = {auc_er:.3f}, {fmt_p(p01)}", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#C1121F")
    axB.set_ylim(g117["LLPC_Identity"].min() - 0.008, ymax_b + 0.020)
    axB.set_xticklabels(["Non-Progressed\nSMM (n=12)", "Progressed\nSMM at Dx (n=10)", "Paired Active\nMM (n=10)"], fontsize=7.8)
    axB.set_xlabel("Longitudinal SWOG/Paired SMM Cohort (GSE117847)")
    axB.set_ylabel("Terminal LLPC Identity Retention Score")
    axB.set_title("Early Erosion of LLPC Quiescent Identity Heralds SMM Progression")

    # Panel C: MALT Lymphoma Internal Dichotomy (t(11;18)+ Clean Genome vs Translocation-Negative MALT)
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C")
    malt_570 = gpl570[gpl570["fine_group"].isin(["MALT_t11_18_pos", "MALT_t11_18_neg"])].copy()
    # Combine visualization of GSE18736 (GPL96) + GPL570 MALT (GSE25550+GSE13314)
    m_plot = pd.concat([
        g187[g187["tx_group"].isin(["MALT_t11_18_pos", "MALT_Tx_Neg"])][["tx_group", "Proliferation_Escape", "CIN_DDR_Stress", "NFKB_Signaling"]].assign(
            Cohort="GSE18736 (GPL96)", Group=lambda d: d["tx_group"].replace({"MALT_t11_18_pos": "t(11;18)+", "MALT_Tx_Neg": "Tx-Negative"})
        ),
        malt_570[["fine_group", "Proliferation_Escape", "CIN_DDR_Stress", "NFKB_Signaling"]].assign(
            Cohort="GSE25550+13314 (GPL570)", Group=lambda d: d["fine_group"].replace({"MALT_t11_18_pos": "t(11;18)+", "MALT_t11_18_neg": "Tx-Negative"})
        )
    ], ignore_index=True)
    m_melt = m_plot.melt(id_vars=["Cohort", "Group"], value_vars=["Proliferation_Escape", "CIN_DDR_Stress", "NFKB_Signaling"],
                         var_name="Module", value_name="Score")
    m_g187 = m_melt[m_melt["Cohort"] == "GSE18736 (GPL96)"]
    sns.boxplot(data=m_g187, x="Module", y="Score", hue="Group", hue_order=["t(11;18)+", "Tx-Negative"],
                palette={"t(11;18)+": "#F7B267", "Tx-Negative": "#E76F51"}, showfliers=False, width=0.58, ax=axC)
    for xi, mod in enumerate(["Proliferation_Escape", "CIN_DDR_Stress", "NFKB_Signaling"]):
        vp = m_g187[(m_g187["Module"] == mod) & (m_g187["Group"] == "t(11;18)+")]["Score"]
        vn = m_g187[(m_g187["Module"] == mod) & (m_g187["Group"] == "Tx-Negative")]["Score"]
        _, pm = stats.mannwhitneyu(vn, vp)
        axC.text(xi, max(vp.max(), vn.max()) + 0.02, fmt_p(pm), ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    axC.set_ylim(-0.125, 0.365)
    axC.set_xticklabels(["Proliferation\nEscape", "CIN / DDR\nStress", "NF-κB\nSignaling"], fontsize=7.8)
    axC.set_xlabel("MALT Lymphoma Pathway Axis (GSE18736, n=17)")
    axC.set_ylabel("Single-Sample Rank Score")
    axC.set_title("MALT Dichotomy: t(11;18)+ Quiet Fusion vs Tx-Negative High-Stress")
    axC.legend(title="MALT Subtype", loc="lower right", frameon=True, facecolor="white", fontsize=7.3)

    # Panel D: Double-Licensing Mechanism in MMRF-CoMMpass (LLPC Survival Armor × Genomic OIS Checkpoint Collapse -> Chromothripsis-Like Surge)
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D")
    if mm5 is not None:
        d_dl = mm5.dropna(subset=["OIS_escape_genomic", "LLPC_Survival", "n_wgs_breakpoints", "FGA", "chromothripsis_like", "tmb_nonsyn_38Mb"]).copy()
        hi_surv = d_dl["LLPC_Survival"] >= d_dl["LLPC_Survival"].median()
        d_dl["quad"] = np.where((d_dl["OIS_escape_genomic"] == 0) & (~hi_surv), "Intact OIS\nLow Survival",
                       np.where((d_dl["OIS_escape_genomic"] == 0) & (hi_surv), "Intact OIS\nHigh Survival",
                       np.where((d_dl["OIS_escape_genomic"] == 1) & (~hi_surv), "OIS Escaped\nLow Survival",
                                "OIS Escaped\nHigh Survival")))
        ord_q = ["Intact OIS\nLow Survival", "Intact OIS\nHigh Survival", "OIS Escaped\nLow Survival", "OIS Escaped\nHigh Survival"]
        pal_q = ["#90BE6D", "#277DA1", "#F4A261", "#C1121F"]
        rates, lo_err, hi_err = [], [], []
        for q in ord_q:
            s = d_dl[d_dl["quad"] == q]["chromothripsis_like"]
            k, n_q = int(s.sum()), len(s)
            p_hat = k / n_q
            # Wilson 95% CI
            z = 1.96
            denom = 1 + z**2 / n_q
            center = (p_hat + z**2 / (2 * n_q)) / denom
            half = (z * np.sqrt((p_hat * (1 - p_hat) + z**2 / (4 * n_q)) / n_q)) / denom
            rates.append(p_hat * 100)
            lo_err.append(max(0.0, (p_hat - (center - half)) * 100))
            hi_err.append(max(0.0, ((center + half) - p_hat) * 100))
        xq = np.arange(len(ord_q))
        axD.bar(xq, rates, color=pal_q, width=0.56, edgecolor="#222222", lw=0.8)
        axD.errorbar(xq, rates, yerr=[lo_err, hi_err], fmt="none", ecolor="#111111", elinewidth=1.3, capsize=4)
        for xi, q in enumerate(ord_q):
            s = d_dl[d_dl["quad"] == q]
            axD.text(xi, rates[xi] + hi_err[xi] + 2.0,
                     f"{rates[xi]:.1f}% (n={len(s)})\nBP={s['n_wgs_breakpoints'].median():.0f} | TMB={s['tmb_nonsyn_38Mb'].median():.2f}",
                     ha="center", va="bottom", fontsize=6.9, fontweight="bold", color="#111111",
                     bbox=dict(boxstyle="round,pad=0.18", fc="#F8F9FA", ec="#CCCCCC", lw=0.6))
        ct0 = d_dl.loc[d_dl["OIS_escape_genomic"] == 0, "chromothripsis_like"]
        ct1 = d_dl.loc[d_dl["OIS_escape_genomic"] == 1, "chromothripsis_like"]
        or_v, p_dl = stats.fisher_exact([[int(ct1.sum()), int((1 - ct1).sum())], [int(ct0.sum()), int((1 - ct0).sum())]])
        axD.plot([0.5, 0.5, 2.5, 2.5], [53.5, 55.5, 55.5, 53.5], color="#C1121F", lw=1.2)
        axD.text(1.5, 56.2, f"OIS Escaped vs Intact: 36.6% vs 23.4% (OR={or_v:.2f}, {fmt_p(p_dl)})",
                 ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#C1121F")
        axD.set_xticks(xq)
        axD.set_xticklabels(ord_q, fontsize=7.6)
        axD.set_ylim(0, 64.5)
        axD.set_xlabel(f"MMRF-CoMMpass OIS Checkpoint × LLPC Survival Stratum (n={len(d_dl)})")
        axD.set_ylabel("Chromothripsis-Like WGS Incidence (%, 95% Wilson CI)")
        axD.set_title("OIS Checkpoint Collapse Unlocks Chromothripsis-Like Oscillations & TMB")
    else:
        axD.text(0.5, 0.5, "Awaiting CoMMpass", ha="center", va="center")

    fig.suptitle("Figure 4 | Dual-Axis LLPC Quiescence vs Oncogene-Induced Senescence Escape Across Mature B/Plasma Neoplasms",
                 fontsize=12.5, fontweight="bold", y=0.98)
    save_fig(fig, "Fig4_DualAxis_LLPC_Quiescence_vs_OIS_Escape")


# ==============================================================================
# FIGURE 5: Five-Hypothesis Variance Partitioning & SEM Causal Architecture (WP5)
# ==============================================================================
def make_fig5():
    print("--- Generating Figure 5: Five-Hypothesis Shapley Variance Partitioning & SEM ---", flush=True)
    vp_mm_p = TABLES_DIR / "Table_WP5_CoMMpass_H1_H5_Shapley_VariancePartition.tsv"
    vp_cll_p = TABLES_DIR / "Table_WP5_CLLmap_H1_H5_Shapley_VariancePartition.tsv"
    sem_p = TABLES_DIR / "Table_WP5_CoMMpass_SEM_Paths.tsv"
    med_p = TABLES_DIR / "Table_WP5_CoMMpass_SEM_Mediation.tsv"
    mm5_p = DATA_DERIVED / "wp5_commpass_paired_multiomics.tsv"
    if not vp_mm_p.exists():
        print("  [SKIP Fig5] Waiting for CoMMpass WP5.", flush=True)
        return
    vp_mm = pd.read_csv(vp_mm_p, sep="\t")
    vp_cll = pd.read_csv(vp_cll_p, sep="\t")
    sem_df = pd.read_csv(sem_p, sep="\t")
    med_df = pd.read_csv(med_p, sep="\t")
    mm5 = pd.read_csv(mm5_p, sep="\t")

    fig = plt.figure(figsize=(15.5, 11.4))
    gs = GridSpec(2, 2, figure=fig, hspace=0.48, wspace=0.30)

    # Panel A: Stacked 100% Relative Share of Explained Variance (Shapley/LMG): MM (5 endpoints) vs CLL (3 endpoints)
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A")
    # Harmonize block labels between MM and CLL
    h_map = {
        "H0_Host_Age": "H0: Host Age",
        "H1_LLPC_Longevity": "H1: Origin/LLPC Clock",
        "H1_Origin_Clock_epiCMIT": "H1: Origin/LLPC Clock",
        "H2_GC_Origin_Primary": "H2: GC/Primary Event",
        "H2_GC_SHM_IGHV": "H2: GC/Primary Event",
        "H3_APOBEC_CIN_Burst": "H3: APOBEC/CIN Burst",
        "H3_CIN_DDR": "H3: APOBEC/CIN Burst",
        "H4_OIS_Senescence_Escape": "H4: OIS Escape",
        "H5_UPR_ROS_Secretory": "H5: UPR/ROS Stress",
    }
    vp_mm["H_clean"] = vp_mm["hypothesis_block"].map(h_map)
    vp_cll["H_clean"] = vp_cll["hypothesis_block"].map(h_map)
    ep_specs = [
        (vp_cll, "GCI_CLL", "CLL\nComposite"),
        (vp_cll, "log_TMB", "CLL\nTMB"),
        (vp_cll, "log_CNV", "CLL\nCNVs"),
        (vp_mm, "GCI_Composite", "MM\nComposite"),
        (vp_mm, "log_TMB", "MM\nTMB"),
        (vp_mm, "FGA", "MM\nFGA"),
        (vp_mm, "log_Breakpoints", "MM WGS\nBreakpoints"),
        (vp_mm, "chromothripsis_like", "MM\nCT-Like"),
    ]
    h_order = ["H0: Host Age", "H1: Origin/LLPC Clock", "H2: GC/Primary Event", "H3: APOBEC/CIN Burst", "H4: OIS Escape", "H5: UPR/ROS Stress"]
    h_colors = ["#8D99AE", "#277DA1", "#E9C46A", "#C1121F", "#9B5DE5", "#F4A261"]
    x = np.arange(len(ep_specs))
    bottom = np.zeros(len(ep_specs))
    tot_r2s = []
    for df_src, ep, _ in ep_specs:
        s = df_src[df_src["endpoint"] == ep]
        tot_r2s.append(s["total_model_R2"].iloc[0] * 100)
    for h_lbl, col in zip(h_order, h_colors):
        vals = []
        for df_src, ep, _ in ep_specs:
            s = df_src[(df_src["endpoint"] == ep) & (df_src["H_clean"] == h_lbl)]
            vals.append(s["relative_share_pct"].iloc[0] if len(s) else 0.0)
        vals = np.array(vals)
        axA.bar(x, vals, bottom=bottom, color=col, edgecolor="white", lw=0.6, width=0.68, label=h_lbl)
        for xi, v in enumerate(vals):
            if v >= 9.0:
                axA.text(xi, bottom[xi] + v / 2.0, f"{v:.0f}%", ha="center", va="center", fontsize=6.8, fontweight="bold", color="#111111")
        bottom += vals
    axA.axvline(2.5, color="#111111", ls="--", lw=1.2)
    for xi, r2p in enumerate(tot_r2s):
        axA.text(xi, 102, f"R²={r2p:.0f}%", ha="center", va="bottom", fontsize=6.8, fontweight="bold", color="#222222")
    axA.set_xticks(x)
    axA.set_xticklabels([e[2] for e in ep_specs], fontsize=7.2)
    axA.set_ylim(0, 114)
    axA.set_ylabel("Relative Share of Explained Variance (% of R²)")
    axA.set_title("Exact Shapley/LMG Variance Partitioning: CLL (n=508) vs MM (CoMMpass)")
    axA.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3, frameon=False, fontsize=7.0)

    # Panel B: MM Composite GCI Shapley/LMG R^2 with 95% Bootstrap CIs
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B")
    s_gci = vp_mm[vp_mm["endpoint"] == "GCI_Composite"].sort_values("relative_share_pct", ascending=True).copy()
    y_pos = np.arange(len(s_gci))
    cols_b = [h_colors[h_order.index(h)] for h in s_gci["H_clean"]]
    axB.barh(y_pos, s_gci["relative_share_pct"], color=cols_b, height=0.62, edgecolor="#333333", lw=0.6)
    xerr_lo = np.maximum(0, s_gci["relative_share_pct"] - s_gci["rel_share_CI95_low"])
    xerr_hi = np.maximum(0, s_gci["rel_share_CI95_high"] - s_gci["relative_share_pct"])
    axB.errorbar(s_gci["relative_share_pct"], y_pos, xerr=[xerr_lo, xerr_hi], fmt="none", ecolor="#111111", elinewidth=1.2, capsize=3)
    for yi, (_, r) in enumerate(s_gci.iterrows()):
        axB.text(r["rel_share_CI95_high"] + 1.2, yi, f"{r['relative_share_pct']:.1f}% ({fmt_p(r['p_unique_Ftest'])})",
                 va="center", ha="left", fontsize=7.3, fontweight="bold")
    axB.set_yticks(y_pos)
    axB.set_yticklabels(s_gci["H_clean"], fontsize=8.0)
    axB.set_xlim(0, s_gci["rel_share_CI95_high"].max() + 26)
    axB.set_xlabel("Relative Variance Share in MM Composite Complexity (% of R², 95% Boot CI)")
    axB.set_title(f"MM Composite Genomic Complexity Attribution (Total R² = {s_gci['total_model_R2'].iloc[0]*100:.1f}%, n={s_gci['n_patients'].iloc[0]})")

    # Panel C: SEM Path Diagram (Standardized β coefficients for GCI_Composite, zero overlapping labels)
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C")
    axC.axis("off")
    axC.set_xlim(0, 10.2)
    axC.set_ylim(-0.3, 6.9)
    nodes = {
        "Age_z": (1.25, 5.55, "H0: Host Age", "#E2E8F0"),
        "H1_LLPC_Clock_z": (1.25, 3.25, "H1: LLPC\nClock/Armor", "#BDE0FE"),
        "H2_GC_Origin_z": (1.25, 0.95, "H2: Primary\nIGH Tx / GC", "#FDE68A"),
        "H4_OIS_Escape_z": (5.05, 5.55, "H4: OIS\nEscape", "#E9D5FF"),
        "H3_APOBEC_CIN_z": (5.05, 3.25, "H3: APOBEC\n& CIN Burst", "#FECACA"),
        "H5_UPR_ROS_z": (5.05, 0.95, "H5: UPR &\nROS Stress", "#FED7AA"),
        "GCI_Composite": (8.85, 3.25, "MM Genomic\nComplexity\n(GCI)", "#FCA5A5"),
    }
    sem_gci = sem_df[sem_df["outcome"] == "GCI_Composite"]
    # Explicit curved routing & label anchors (rad, label_x, label_y) for every significant path so ZERO labels overlap
    path_style = {
        ("Age_z", "GCI_Composite"): (-0.28, 6.75, 6.45),
        ("Age_z", "H3_APOBEC_CIN_z"): (0.0, 2.42, 4.98),
        ("H1_LLPC_Clock_z", "H4_OIS_Escape_z"): (0.0, 3.68, 4.65),
        ("H1_LLPC_Clock_z", "H3_APOBEC_CIN_z"): (0.0, 3.15, 3.48),
        ("H1_LLPC_Clock_z", "H5_UPR_ROS_z"): (0.0, 2.38, 1.98),
        ("H1_LLPC_Clock_z", "GCI_Composite"): (-0.18, 6.95, 4.18),
        ("H2_GC_Origin_z", "H4_OIS_Escape_z"): (-0.10, 2.55, 2.85),
        ("H2_GC_Origin_z", "H3_APOBEC_CIN_z"): (0.0, 3.78, 2.32),
        ("H2_GC_Origin_z", "H5_UPR_ROS_z"): (0.0, 3.15, 0.78),
        ("H2_GC_Origin_z", "GCI_Composite"): (0.26, 6.95, 0.12),
        ("H4_OIS_Escape_z", "H3_APOBEC_CIN_z"): (0.0, 5.05, 4.42),
        ("H3_APOBEC_CIN_z", "GCI_Composite"): (0.0, 6.95, 3.25),
        ("H5_UPR_ROS_z", "GCI_Composite"): (0.0, 7.15, 1.85),
    }
    for _, r in sem_gci.iterrows():
        f_k, t_k, b, pv = r["from"], r["to"], r["std_beta"], r["p_value"]
        if f_k not in nodes or t_k not in nodes or pv >= 0.05:
            continue
        x1, y1 = nodes[f_k][0], nodes[f_k][1]
        x2, y2 = nodes[t_k][0], nodes[t_k][1]
        dx, dy = x2 - x1, y2 - y1
        dist = np.hypot(dx, dy) + 1e-9
        sx, sy = x1 + dx / dist * 1.02, y1 + dy / dist * 0.56
        ex, ey = x2 - dx / dist * 1.02, y2 - dy / dist * 0.56
        if f_k == "Age_z" and t_k == "GCI_Composite":
            sx, sy, ex, ey = x1 + 0.3, y1 + 0.52, x2 - 0.1, y2 + 0.55
        elif f_k == "H2_GC_Origin_z" and t_k == "GCI_Composite":
            sx, sy, ex, ey = x1 + 0.3, y1 - 0.52, x2 - 0.1, y2 - 0.55
        rad, lx, ly = path_style.get((f_k, t_k), (0.0, (sx + ex) / 2.0, (sy + ey) / 2.0))
        col = "#C1121F" if b > 0 else "#1D4ED8"
        lw = max(1.0, min(3.2, abs(b) * 6.0))
        axC.annotate("", xy=(ex, ey), xytext=(sx, sy),
                     arrowprops=dict(arrowstyle="-|>", color=col, lw=lw, alpha=0.82,
                                     connectionstyle=f"arc3,rad={rad}"))
        stars = "***" if pv < 0.001 else ("**" if pv < 0.01 else "*")
        axC.text(lx, ly, f"{b:+.2f}{stars}", ha="center", va="center", fontsize=6.8,
                 fontweight="bold", color=col, zorder=7,
                 bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=col, lw=0.45, alpha=0.95))
    # Draw boxes
    for k, (nx, ny, txt, fc) in nodes.items():
        box = mpatches.FancyBboxPatch((nx - 0.98, ny - 0.50), 1.96, 1.00, boxstyle="round,pad=0.12",
                                      facecolor=fc, edgecolor="#333333", lw=1.1, zorder=5)
        axC.add_patch(box)
        axC.text(nx, ny, txt, ha="center", va="center", fontsize=7.5, fontweight="bold", color="#111111", zorder=6)
    axC.set_title("Structural Equation Model (SEM): Significant Standardized Paths (P < 0.05)", pad=4)

    # Panel D: Bootstrap Causal Mediation Forest Plot (GCI_Composite)
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D")
    m_gci = med_df[med_df["outcome"] == "GCI_Composite"].sort_values("indirect_effect", ascending=True).copy()
    ym = np.arange(len(m_gci))
    cols_m = ["#C1121F" if (r["significant_95CI"] and r["indirect_effect"] > 0) else ("#1D4ED8" if r["significant_95CI"] else "#777777") for _, r in m_gci.iterrows()]
    axD.axvline(0, color="#333333", ls="--", lw=1.0)
    for i, (_, r) in enumerate(m_gci.iterrows()):
        axD.plot([r["CI95_low"], r["CI95_high"]], [i, i], color=cols_m[i], lw=2.2)
        axD.scatter([r["indirect_effect"]], [i], color=cols_m[i], s=55, zorder=5)
        tx = max(r["CI95_high"], 0.004) + 0.008
        axD.text(tx, i, f"{r['indirect_effect']:+.3f} (P={r['boot_p']:.3f})", va="center", ha="left",
                 fontsize=7.1, fontweight="bold", color=cols_m[i],
                 bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85))
    clean_lbls = [p.replace("_z", "").replace("H1_LLPC_Clock", "H1:LLPC").replace("H2_GC_Origin", "H2:GC/Tx")
                  .replace("H3_APOBEC_CIN", "H3:APOBEC/CIN").replace("H4_OIS_Escape", "H4:OIS Escape")
                  .replace("H5_UPR_ROS", "H5:UPR/ROS").replace(" -> Complexity", "") for p in m_gci["mediation_path"]]
    axD.set_yticks(ym)
    axD.set_yticklabels(clean_lbls, fontsize=7.4)
    axD.set_xlim(m_gci["CI95_low"].min() - 0.02, m_gci["CI95_high"].max() + 0.105)
    axD.set_xlabel("Standardized Indirect Mediation Effect on MM GCI (1,000 Bootstraps)")
    axD.set_title("Bootstrap Causal Mediation Effects (Origins -> Mediators -> Complexity)")

    fig.suptitle("Figure 5 | Quantitative Five-Hypothesis (H1–H5) Variance Partitioning and Causal Architecture",
                 fontsize=12.5, fontweight="bold", y=0.98)
    save_fig(fig, "Fig5_FiveHypothesis_VariancePartition_and_SEM")


# ==============================================================================
# FIGURE 6: Clinical Diagnostics, Independent Prognosis & Drug Vulnerabilities (WP6)
# ==============================================================================
def make_fig6():
    print("--- Generating Figure 6: Clinical Diagnostics, Survival & DepMap/GDSC Vulnerabilities ---", flush=True)
    gpl570 = pd.read_csv(DATA_DERIVED / "wp4_gpl570_pan_lineage_sample_scores.tsv", sep="\t", index_col=0)
    uams = pd.read_csv(TABLES_DIR / "Table_WP6_GSE24080_UAMS559_Prognosis.tsv", sep="\t")
    dep = pd.read_csv(TABLES_DIR / "Table_WP6_DepMap26Q1_CRISPR_MM_vs_MatureB.tsv", sep="\t")
    gdsc = pd.read_csv(TABLES_DIR / "Table_WP6_GDSC_DrugSensitivity_MM_vs_MatureB.tsv", sep="\t")
    mm5_p = DATA_DERIVED / "wp5_commpass_paired_multiomics.tsv"
    mm5 = pd.read_csv(mm5_p, sep="\t") if mm5_p.exists() else None

    fig = plt.figure(figsize=(15.5, 10.6))
    gs = GridSpec(2, 2, figure=fig, hspace=0.38, wspace=0.30)

    # Panel A: Multi-Disease & Strict CD138+ WM-PC vs MM ROC Curves (GPL570 5-fold CV)
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A")
    feat_cols = [c for c in ["LLPC_Identity", "LLPC_Survival", "Mature_B_Identity", "UPR_ER_Stress",
                             "ROS_Oxidative_Stress", "OIS_Barrier_Ortho", "Proliferation_Escape",
                             "CIN_DDR_Stress", "GC_AID_APOBEC", "NFKB_Signaling", "LLPC_Maturation_Index"] if c in gpl570.columns]
    pipe = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000, C=1.0))
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    roc_tasks = [
        ("MM vs WM/IgM-MGUS (All, n=682)", gpl570["disease_4"].isin(["WM", "IgM-MGUS", "MM"]), lambda d: (d["disease_4"] == "MM").astype(int), "#C1121F", "-"),
        ("MM vs CD138+ WM-PC (Strict, n=633)", gpl570["fine_group"].isin(["WM_CD138", "WM_PC", "IgM-MGUS_CD138", "NDMM"]), lambda d: (d["fine_group"] == "NDMM").astype(int), "#9B5DE5", "--"),
        ("CLL vs Other 3 Diseases (OvR)", gpl570["disease_4"].isin(["CLL", "WM", "MALT", "MM"]), lambda d: (d["disease_4"] == "CLL").astype(int), "#2A9D8F", "-."),
        ("MALT vs Other 3 Diseases (OvR)", gpl570["disease_4"].isin(["CLL", "WM", "MALT", "MM"]), lambda d: (d["disease_4"] == "MALT").astype(int), "#F4A261", ":"),
    ]
    for lbl, mask, yfn, col, ls in roc_tasks:
        sub = gpl570[mask].dropna(subset=feat_cols)
        y = yfn(sub).values
        pr = cross_val_predict(pipe, sub[feat_cols].values, y, cv=cv, method="predict_proba")[:, 1]
        fpr, tpr, _ = roc_curve(y, pr)
        auc = roc_auc_score(y, pr)
        axA.plot(fpr, tpr, color=col, ls=ls, lw=2.2, label=f"{lbl} (AUROC={auc:.3f})")
    axA.plot([0, 1], [0, 1], color="#AAAAAA", ls="--", lw=0.9)
    axA.set_xlabel("False Positive Rate (1 − Specificity)")
    axA.set_ylabel("True Positive Rate (Sensitivity)")
    axA.set_title("5-Fold Cross-Validated Multi-Disease & IgM Diagnostic Classifiers")
    axA.legend(loc="lower right", frameon=True, facecolor="white", fontsize=7.1)

    # Panel B: Clinical Survival Validation (MMRF-CoMMpass KM + UAMS GSE24080 Age/Sex-Adjusted Forest Inset)
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B")
    if mm5 is not None and "os_days" in mm5.columns:
        s_km = mm5[["os_days", "os_event", "Senescence_Escape_Index", "GCI_Composite"]].copy()
        s_km["os_months"] = pd.to_numeric(s_km["os_days"], errors="coerce") / 30.4375
        s_km["os_event"] = pd.to_numeric(s_km["os_event"], errors="coerce")
        s_km = s_km.dropna().query("os_months > 0")
        # Composite high-risk: top tertile of (z(GCI) + z(Senescence_Escape_Index))
        risk = (s_km["GCI_Composite"] - s_km["GCI_Composite"].mean()) / s_km["GCI_Composite"].std() + \
               (s_km["Senescence_Escape_Index"] - s_km["Senescence_Escape_Index"].mean()) / s_km["Senescence_Escape_Index"].std()
        s_km["risk_grp"] = pd.qcut(risk, 3, labels=["Low Complexity/Escape", "Intermediate", "High Complexity/Escape"])
        kmf = KaplanMeierFitter()
        pal_km = {"Low Complexity/Escape": "#277DA1", "Intermediate": "#E9C46A", "High Complexity/Escape": "#C1121F"}
        for g in ["Low Complexity/Escape", "Intermediate", "High Complexity/Escape"]:
            sg = s_km[s_km["risk_grp"] == g]
            kmf.fit(sg["os_months"], sg["os_event"], label=f"{g} (n={len(sg)})")
            kmf.plot_survival_function(ax=axB, ci_show=True, color=pal_km[g], lw=2.2)
        hi = s_km[s_km["risk_grp"] == "High Complexity/Escape"]
        lo = s_km[s_km["risk_grp"] == "Low Complexity/Escape"]
        lr = logrank_test(hi["os_months"], lo["os_months"], hi["os_event"], lo["os_event"])
        axB.text(0.03, 0.06, f"High vs Low Log-rank {fmt_p(lr.p_value)}\nCoMMpass Multivar (Age+ISS, n=732, C=0.735):\n• Escape Index: HR=1.47 (P<1e-4)\n• LLPC Identity: HR=0.76 (P=0.001)\nUAMS GSE24080 (n=559, Age/Sex-adj):\n• LLPC Identity: OR=0.64 | CIN: OR=1.80 (P<1e-4)",
                 transform=axB.transAxes, fontsize=6.7, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.35", fc="#FAFAFA", ec="#CCCCCC", lw=0.8))
        axB.set_ylim(0, 1.05)
        axB.set_xlabel("Overall Survival (Months, MMRF-CoMMpass)")
        axB.set_ylabel("Survival Probability")
        axB.set_title(f"Clinical Prognostic Validation (CoMMpass n={len(s_km)} & UAMS n=559)")
        axB.legend(loc="upper right", frameon=True, facecolor="white", fontsize=7.1)
    else:
        # Fallback: plot UAMS GSE24080 forest directly
        u_os = uams[uams["endpoint"] == "os24"].sort_values("OR_per_SD_age_sex_adj")
        y_u = np.arange(len(u_os))
        axB.axvline(1.0, ls="--", color="#444444")
        axB.errorbar(u_os["OR_per_SD_age_sex_adj"], y_u, xerr=[u_os["OR_per_SD_age_sex_adj"]-u_os["CI95_low"], u_os["CI95_high"]-u_os["OR_per_SD_age_sex_adj"]], fmt="o", color="#C1121F")
        axB.set_yticks(y_u); axB.set_yticklabels(u_os["module"])

    # Panel C: DepMap 26Q1 CRISPR Genetic Dependency Mirror Plot (MM vs Mature B-NHL/CLL)
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C")
    # Pick top 10 MM-selective (negative delta) and top 8 Mature-B-selective (positive delta)
    top_mm = dep[dep["p_mw_MM_vs_MatureB"] < 0.05].nsmallest(10, "delta_MM_minus_MatureB")
    top_b = dep[dep["p_mw_MM_vs_MatureB"] < 0.05].nlargest(8, "delta_MM_minus_MatureB")
    d_mir = pd.concat([top_mm, top_b]).drop_duplicates("gene").sort_values("delta_MM_minus_MatureB")
    y_d = np.arange(len(d_mir))
    cols_d = ["#C1121F" if v < 0 else "#2A9D8F" for v in d_mir["delta_MM_minus_MatureB"]]
    axC.barh(y_d, d_mir["delta_MM_minus_MatureB"], color=cols_d, height=0.68, edgecolor="#333333", lw=0.5)
    axC.axvline(0, color="#111111", lw=1.0)
    for i, (_, r) in enumerate(d_mir.iterrows()):
        v = r["delta_MM_minus_MatureB"]
        stars = "***" if r["p_mw_MM_vs_MatureB"] < 0.001 else ("**" if r["p_mw_MM_vs_MatureB"] < 0.01 else "*")
        ha = "right" if v < 0 else "left"
        dx = -0.04 if v < 0 else 0.04
        axC.text(v + dx, i, stars, va="center", ha=ha, fontsize=7.5, fontweight="bold", color="#111111")
    axC.set_yticks(y_d)
    axC.set_yticklabels(d_mir["gene"], fontsize=7.5, fontweight="bold")
    axC.set_xlim(-1.72, 1.22)
    axC.set_xlabel("Δ Chronos Dependency Score (MM − Mature B-NHL/CLL)")
    axC.set_title("DepMap 26Q1 CRISPR Screen: LLPC/UPR Addiction vs Lost B-Cell Core")
    axC.text(-1.65, len(d_mir) - 1.2, "← MM-Selective\n(LLPC/UPR/MYC)", fontsize=7.2, fontweight="bold", color="#C1121F")
    axC.text(0.42, 1.0, "Mature B-Selective →\n(PAX5/EBF1/BCR)", fontsize=7.2, fontweight="bold", color="#2A9D8F")

    # Panel D: GDSC1/GDSC2 Mechanism-Anchored Drug Vulnerability Volcano / Lollipop (MM vs Mature B)
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D")
    # Select representative best-assay record per mechanism drug
    sel_drugs = [
        ("GDSC2", "Linsitinib", "IGF1R"), ("GDSC1", "Refametinib", "MEK1/2"),
        ("GDSC1", "PD0325901", "MEK1/2"), ("GDSC2", "AZD5991", "MCL1"),
        ("GDSC1", "MG-132", "Proteasome"), ("GDSC1", "Bortezomib", "Proteasome"),
        ("GDSC1", "Lenalidomide", "CRBN/IMiD"),
        ("GDSC2", "MK-1775", "WEE1"), ("GDSC2", "VE-822", "ATR"),
        ("GDSC2", "AZD7762", "CHK1/2"), ("GDSC1", "Doxorubicin", "DNA Damage"),
        ("GDSC2", "Palbociclib", "CDK4/6"), ("GDSC2", "AZD6738", "ATR"),
        ("GDSC2", "Ibrutinib", "BTK"), ("GDSC2", "Alisertib", "AURKA"),
    ]
    rows_p = []
    for ds, dn, tgt in sel_drugs:
        hit = gdsc[(gdsc["dataset"] == ds) & (gdsc["drug_name"] == dn)]
        if len(hit):
            r = hit.iloc[0]
            rows_p.append({"label": f"{dn} ({tgt})", "delta": r["delta_LN_IC50_MM_minus_B"], "p": r["p_mw_LN_IC50"]})
    dp = pd.DataFrame(rows_p).sort_values("delta")
    yd = np.arange(len(dp))
    cd = ["#C1121F" if v < 0 else "#457B9D" for v in dp["delta"]]
    axD.hlines(yd, 0, dp["delta"], color=cd, lw=2.2)
    axD.scatter(dp["delta"], yd, color=cd, s=55, zorder=5, edgecolor="#111111", lw=0.5)
    axD.axvline(0, color="#111111", lw=1.0)
    for i, (_, r) in enumerate(dp.iterrows()):
        v = r["delta"]
        stars = "***" if r["p"] < 0.001 else ("**" if r["p"] < 0.01 else ("*" if r["p"] < 0.05 else ""))
        if stars:
            axD.text(v + (-0.08 if v < 0 else 0.08), i, stars, va="center", ha="right" if v < 0 else "left", fontsize=8.0, fontweight="bold")
    axD.set_yticks(yd)
    axD.set_yticklabels(dp["label"], fontsize=7.3)
    axD.set_xlim(-2.6, 2.55)
    axD.set_xlabel("Δ Median ln(IC50) (MM − Mature B-NHL/CLL)")
    axD.set_title("GDSC8.5 Pharmacological Profile: MCL1/UPS/IGF1R Sensitivity vs DDR Resistance")
    axD.text(-2.5, len(dp) - 1.5, "← More Sensitive\nin MM", fontsize=7.2, fontweight="bold", color="#C1121F")
    axD.text(1.05, 0.8, "More Resistant in MM →\n(DDR / Checkpoint / BTK)", fontsize=7.0, fontweight="bold", color="#457B9D")

    fig.suptitle("Figure 6 | Clinical Diagnostic Classifiers, Independent Prognosis, and Functional Therapeutic Vulnerabilities",
                 fontsize=12.5, fontweight="bold", y=0.98)
    save_fig(fig, "Fig6_Clinical_Classifiers_Survival_and_Vulnerabilities")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    print("\n=== [08 FIGURES] DONE ===", flush=True)
