"""
Shared configuration and path utilities for Branch 1:
Pan-Lineage Multi-Omic Deconstruction of the Genomic Complexity Cliff
(CLL / WM / MALT vs MGUS / SMM / MM).

All project outputs use paths relative to this script's parent directory
(strictly avoiding hardcoded OneDrive user paths across EVA00-ROG / EVA09 / EVAX).
External datasets live in non-synced C:\\omics_data_repos (override via OMICS_DATA_REPOS).
"""
import os
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPTS_DIR.parent
DATA_DERIVED = PROJECT_ROOT / "data_derived"
RESULTS_DIR = PROJECT_ROOT / "results"
TABLES_DIR = PROJECT_ROOT / "results" / "tables"
FIGURES_DIR = PROJECT_ROOT / "figures"
DOCS_DIR = PROJECT_ROOT / "docs"

_default_repos = r"D:\omics_data_repos" if os.environ.get("COMPUTERNAME", "").upper() == "EVA00-ROG" else r"C:\omics_data_repos"
OMICS_REPOS = Path(os.environ.get("OMICS_DATA_REPOS", _default_repos))
FALLBACK_READ_REPOS = [Path(r"D:\omics_data_repos"), Path(r"C:\omics_data_repos")]


def find_repo_file(dataset_name: str, pattern: str) -> Path | None:
    """Read-only lookup across primary OMICS_REPOS (D: on EVA00-ROG) with fallback to legacy C:."""
    seen = set()
    for base in [OMICS_REPOS] + FALLBACK_READ_REPOS:
        b = base.resolve()
        if b in seen or not b.exists():
            continue
        seen.add(b)
        d = b / dataset_name
        if d.exists():
            matches = [p for p in d.rglob(pattern) if p.is_file() and not p.name.endswith(".part") and p.stat().st_size > 100]
            if matches:
                matches.sort(key=lambda x: -x.stat().st_size)
                return matches[0]
    return None


def find_repo_files(dataset_name: str, pattern: str) -> list[Path]:
    """Return all matching non-partial files from the first repo root that contains them."""
    seen = set()
    for base in [OMICS_REPOS] + FALLBACK_READ_REPOS:
        b = base.resolve()
        if b in seen or not b.exists():
            continue
        seen.add(b)
        d = b / dataset_name
        if d.exists():
            matches = sorted([p for p in d.rglob(pattern) if p.is_file() and not p.name.endswith(".part") and p.stat().st_size > 100])
            if matches:
                return matches
    return []

for d in [DATA_DERIVED, RESULTS_DIR, TABLES_DIR, FIGURES_DIR, DOCS_DIR]:
    d.mkdir(parents=True, exist_ok=True)

# Unified publication colorblind-safe palette across all figures
DISEASE_COLORS = {
    "Normal_B": "#6C757D",
    "Normal_PB": "#90BE6D",
    "Normal_SLPC": "#43AA8B",
    "Normal_LLPC": "#277DA1",
    "Normal_PC": "#277DA1",
    "CLL": "#2A9D8F",
    "M-CLL": "#48CAE4",
    "U-CLL": "#0077B6",
    "WM": "#E9C46A",
    "IgM-MGUS": "#F4D58D",
    "MALT": "#F4A261",
    "MALT_t11_18_pos": "#F7B267",
    "MALT_t11_18_neg": "#E76F51",
    "MGUS": "#9B5DE5",
    "SMM": "#F15BB5",
    "MM": "#C1121F",
    "NDMM": "#C1121F",
    "RRMM": "#780000",
    "pPCL": "#4A0404",
    "AL": "#577590",
}

DISEASE_ORDER_4 = ["CLL", "WM", "MALT", "MM"]
PROGRESSION_ORDER = ["Normal_PC", "MGUS", "SMM", "NDMM", "RRMM"]

# Core biologically curated, non-overlapping gene modules (strictly pre-specified before outcome testing)
GENE_MODULES = {
    # Axis 1: Physiological LLPC Quiescence & Identity (excluding DDR / SASP / cell cycle)
    "LLPC_Identity": [
        "PRDM1", "IRF4", "XBP1", "ZBTB20", "SDC1", "TNFRSF17", "SLAMF7",
        "MZB1", "DERL3", "JCHAIN", "FKBP11", "SSR4", "SEC11C", "POU2AF1",
        "CD38", "CD27", "ITGA4", "CXCR4", "SPCS2", "SPCS3", "TENT5C"
    ],
    # LLPC Anti-apoptotic survival core
    "LLPC_Survival": [
        "MCL1", "BCL2", "BCL2L1", "TNFRSF17", "TNFRSF13B", "TNFRSF13C",
        "BIRC3", "XIAP", "PIM2", "MYD88", "CXCR4", "CD44", "ITGB1"
    ],
    # Mature B-cell lineage (lost during PC/LLPC terminal differentiation)
    "Mature_B_Identity": [
        "MS4A1", "CD19", "CD79A", "CD79B", "PAX5", "BCL6", "BANK1",
        "CD22", "CD37", "SPIB", "TCF3", "EBF1", "HLA-DRA", "HLA-DRB1",
        "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA", "BLK", "FCRL1"
    ],
    # H5: High-secretory ER stress / UPR & Oxidative Stress (ROS)
    "UPR_ER_Stress": [
        "XBP1", "ERN1", "ATF4", "ATF6", "HSPA5", "HSP90B1", "DDIT3",
        "EDEM1", "EDEM2", "HERPUD1", "DNAJB9", "DNAJC3", "PDIA4", "PDIA6",
        "HYOU1", "CALR", "CANX", "MANF", "SDF2L1", "SEC61A1", "ERP44", "SEL1L"
    ],
    "ROS_Oxidative_Stress": [
        "NQO1", "HMOX1", "GCLC", "GCLM", "TXNRD1", "PRDX1", "PRDX4",
        "SOD1", "SOD2", "GPX1", "GPX4", "CAT", "GSR", "SLC7A11",
        "NFE2L2", "SQSTM1", "SRXN1", "TXN", "ERO1A", "ERO1B"
    ],
    # H4: Pathological OIS / Senescence Barrier (consensus SenMayo + p16/p21/RB + DDR, orthogonalized against LLPC)
    "OIS_Senescence_Barrier": [
        "CDKN2A", "CDKN1A", "CDKN2B", "RB1", "TP53", "BTG1", "BTG2",
        "GADD45A", "GADD45B", "SESN1", "SESN2", "GLB1", "MDM2", "BAX",
        "BBC3", "PMAIP1", "CDKN1B", "TP53BP1", "ATM", "CHEK2", "ATR", "CHEK1"
    ],
    "SASP_Inflammatory": [
        "IL6", "IL1B", "IL1A", "TNF", "CXCL8", "CCL2", "CCL3", "CCL4",
        "CCL5", "CXCL1", "CXCL2", "CXCL10", "CSF2", "MMP1", "MMP3",
        "MMP9", "SERPINE1", "IGFBP3", "IGFBP7", "VEGFA", "TGFB1", "GREM1", "ICAM1"
    ],
    # H3/H4: Senescence Escape, Cell Cycle Re-entry & Chromosomal Instability (CIN)
    "Proliferation_Escape": [
        "MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "CCNA2", "CDC20",
        "BUB1", "BUB1B", "AURKA", "AURKB", "PLK1", "CENPF", "MCM2",
        "MCM4", "MCM6", "PCNA", "TYMS", "RRM2", "UBE2C", "NUSAP1", "MYC", "E2F1", "FOXM1"
    ],
    "CIN_DDR_Stress": [
        "TPX2", "PRC1", "FOXM1", "CDK1", "MAD2L1", "TTK", "BUB1", "AURKA",
        "CCNB2", "KIF20A", "NCAPG", "NDC80", "ZWINT", "RAD51", "BRCA1",
        "BRCA2", "FANCD2", "PARP1", "XRCC5", "XRCC6", "CHEK1", "ATR", "APOBEC3B", "APOBEC3A"
    ],
    # H2: Germinal Center / AID / Mutagenic Machinery
    "GC_AID_APOBEC": [
        "AICDA", "APOBEC3A", "APOBEC3B", "APOBEC3C", "APOBEC3G", "APOBEC3H",
        "BCL6", "MEF2B", "POLH", "UNG", "MSH2", "MSH6", "EXO1", "LIG4", "PRKDC", "XRCC4"
    ],
    # NF-kB pathway (central to MALT, WM, and subset of MM)
    "NFKB_Signaling": [
        "NFKB1", "NFKB2", "REL", "RELA", "RELB", "NFKBIA", "NFKBIB",
        "TNFAIP3", "BIRC3", "TRAF3", "MAP3K14", "MYD88", "IRAK1", "IRAK4",
        "MALT1", "BCL10", "CARD11", "BTK", "PIM1", "BCL2A1", "ICAM1"
    ],
}
