"""
Script 03 (WP1 & WP3): Age-Adjusted Pan-Lineage Genomic Complexity Atlas,
96-Trinucleotide SBS Mutational Signature Decomposition (mmsig reference),
WGS CNV/Breakpoint/Chromothripsis Quantification, Normal Lymphocyte WGS Age-Slope
Baseline (Machado Nature 2022), MM WGS Longitudinal Timing (Rustad Nat Commun 2020),
and Epigenetic Mitotic Clock Validation (CLLmap epiCMIT + GSE21304).
"""
import os, sys, gzip, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import nnls
import statsmodels.api as sm
import statsmodels.formula.api as smf

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import OMICS_REPOS, DATA_DERIVED, TABLES_DIR, find_repo_file

# Canonical MM driver genes (Walker et al., Blood 2018 - 63 drivers)
MM_DRIVERS_63 = {
    "KRAS", "NRAS", "DIS3", "TENT5C", "FAM46C", "BRAF", "TP53", "TRAF3", "CYLD",
    "RB1", "PRDM1", "IRF4", "SP140", "EGR1", "LTB", "MAX", "HIST1H1E", "H1-4",
    "ATM", "ATR", "CDKN2C", "FGFR3", "CCND1", "MYC", "NFKB2", "BIRC2", "BIRC3",
    "XBP1", "HUWE1", "KLHL6", "PTPN11", "IDH1", "IDH2", "ACTB", "ACTG1", "ARID1A",
    "ARID2", "BCL7A", "BTG1", "CDKN1B", "CREBBP", "DUSP2", "EP300", "FAT3",
    "FUBP1", "HIST1H1B", "HIST1H1C", "HIST1H1D", "IGLL5", "KMT2B", "KMT2C",
    "MAN2C1", "MAF", "MAFB", "NCOR1", "NFKBIA", "PIM1", "POT1", "PRKD2",
    "RASA2", "RPL10", "RPL5", "SAMHD1", "SETD2", "SF3B1", "TGDS", "TRAF2", "UBR5", "ZFHX4"
}

OIS_ESCAPE_GENES = {"TP53", "RB1", "CDKN2C", "CDKN2A", "CDKN1A", "CDKN1B", "ATM", "ATR", "MYC", "MAX"}
DNA_COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s: str) -> str:
    return s.translate(DNA_COMP)[::-1]


def to_sbs96_channel(ref: str, alt: str, ctx: str) -> str | None:
    """Convert (ref, alt, 11bp CONTEXT centered at index 5) -> standard SBS96 key like 'A[C>T]G'."""
    if not isinstance(ctx, str) or len(ctx) < 3:
        return None
    ref = str(ref).upper()
    alt = str(alt).upper()
    if ref not in "ACGT" or alt not in "ACGT" or ref == alt:
        return None
    mid = len(ctx) // 2
    tri = ctx[mid - 1: mid + 2].upper()
    if len(tri) != 3 or any(b not in "ACGT" for b in tri):
        return None
    if tri[1] != ref:
        # Verify strand alignment
        if revcomp(tri[1]) == ref:
            tri = revcomp(tri)
        else:
            return None
    if ref in ("C", "T"):
        return f"{tri[0]}[{ref}>{alt}]{tri[2]}"
    else:
        rc = revcomp(tri)
        return f"{rc[0]}[{revcomp(ref)}>{revcomp(alt)}]{rc[2]}"


def load_mmsig_ref() -> pd.DataFrame:
    f = OMICS_REPOS / "Branch1_Genomic_Benchmarks" / "mmsig_signature_ref.tsv"
    df = pd.read_csv(f, sep="\t")
    # Standardize index to 96 channel string e.g. A[C>A]A
    if "sub" in df.columns and "tri" in df.columns:
        ch = [f"{t[0]}[{s}]{t[2]}" for s, t in zip(df["sub"], df["tri"])]
        df.index = ch
        sig_cols = [c for c in df.columns if c.startswith("SBS")]
        return df[sig_cols].astype(float)
    # Fallback: COSMIC v3.4 GRCh38
    f2 = OMICS_REPOS / "Branch1_Genomic_Benchmarks" / "COSMIC_v3.4_SBS_GRCh38_spa.txt"
    df2 = pd.read_csv(f2, sep="\t", index_col=0)
    keep = [c for c in ["SBS1", "SBS2", "SBS5", "SBS8", "SBS9", "SBS13", "SBS18", "SBS84", "SBS85"] if c in df2.columns]
    return df2[keep].astype(float)


def run_machado_normal_baseline():
    print("\n=== [WP1-A] Normal Human Lymphocyte & HSPC WGS Baseline (Machado Nature 2022, n=717) ===", flush=True)
    fp = OMICS_REPOS / "Branch1_Genomic_Benchmarks/pmc_supplements/Machado_Nature2022_NormalLymphocyte/41586_2022_5072_MOESM4_ESM.xlsx"
    m3 = pd.read_excel(fp, sheet_name="S3_genome_info", header=3)
    m3 = m3.dropna(subset=["colony", "CellType", "Age", "N_snv"]).copy()
    for c in ["Age", "Telomere", "N_snv", "N_indel", "N_sv", "SBS18", "SBS17b", "SBS9", "SBS8", "SBS7a", "SBS1", "SBSblood"]:
        if c in m3.columns:
            m3[c] = pd.to_numeric(m3[c], errors="coerce")

    # Convert signature proportions to absolute mutation counts
    for s in ["SBS1", "SBSblood", "SBS9", "SBS8", "SBS18", "SBS7a"]:
        if s in m3.columns:
            m3[f"n_{s}"] = m3[s] * m3["N_snv"]

    # Fit age-accumulation slopes per cell type
    slope_rows = []
    for ct, grp in m3.groupby("CellType"):
        res_snv = stats.linregress(grp["Age"], grp["N_snv"])
        pred65 = res_snv.intercept + res_snv.slope * 65.0
        res_sbs5 = stats.linregress(grp["Age"], grp["n_SBSblood"]) if grp["n_SBSblood"].notna().sum() > 5 else None
        slope_rows.append({
            "CellType": ct, "n_genomes": len(grp),
            "median_Age": grp["Age"].median(), "median_N_snv": grp["N_snv"].median(),
            "median_N_indel": grp["N_indel"].median(), "median_N_sv": grp["N_sv"].median(),
            "mean_N_sv": grp["N_sv"].mean(), "pct_SV_ge1": (grp["N_sv"] >= 1).mean() * 100,
            "SNV_per_year_slope": res_snv.slope, "SNV_intercept": res_snv.intercept,
            "SNV_age_R2": res_snv.rvalue ** 2, "SNV_age_p": res_snv.pvalue,
            "Predicted_SNV_at_Age65": pred65,
            "Predicted_Coding_TMB_Age65_approx": pred65 / 3000.0,
            "SBSblood_per_year_slope": res_sbs5.slope if res_sbs5 else np.nan,
            "median_SBS9_prop": grp["SBS9"].median(), "mean_SBS9_count": grp["n_SBS9"].mean(),
            "mean_SBS18_count": grp["n_SBS18"].mean(),
        })
    sl_df = pd.DataFrame(slope_rows)
    sl_df.to_csv(TABLES_DIR / "Table_WP1_Machado2022_NormalLymphocyte_AgeSlopes.tsv", sep="\t", index=False)
    m3.to_csv(DATA_DERIVED / "wp1_machado2022_genomes.tsv", sep="\t", index=False)
    print(sl_df[["CellType", "n_genomes", "median_Age", "SNV_per_year_slope", "Predicted_SNV_at_Age65", "mean_N_sv", "mean_SBS9_count"]].round(2).to_string(index=False), flush=True)
    return m3, sl_df


def run_rustad_mm_wgs():
    print("\n=== [WP1-B] MM & SMM WGS Timing & Mutational Signatures (Rustad Nat Commun 2020, n=88) ===", flush=True)
    base = OMICS_REPOS / "Branch1_Genomic_Benchmarks/pmc_supplements/Rustad_NatCommun2020_MM_Timing"
    r1 = pd.read_excel(base / "41467_2020_15740_MOESM4_ESM.xlsx", sheet_name="Supplementary_Table_1", header=2)
    r1 = r1.dropna(subset=["sample"]).copy()
    r2 = pd.read_excel(base / "41467_2020_15740_MOESM5_ESM.xlsx", sheet_name="Supplementary_Table_3_reb", header=2)
    r2 = r2.dropna(subset=["Sample", "Signature"]).copy()
    r2["Estimate"] = pd.to_numeric(r2["Estimate"], errors="coerce")
    sig_piv = r2.pivot_table(index="Sample", columns="Signature", values="Estimate", aggfunc="mean").fillna(0.0)
    sig_piv["APOBEC_total"] = sig_piv.get("SBS2", 0.0) + sig_piv.get("SBS13", 0.0)
    sig_piv["Clock_total"] = sig_piv.get("SBS1", 0.0) + sig_piv.get("SBS5", 0.0)

    # Merge clinical + cytogenetics + SBS signatures
    r1["Age"] = pd.to_numeric(r1["Age"], errors="coerce")
    r1["Ploidy"] = pd.to_numeric(r1["Ploidy"], errors="coerce")
    # Count recurrent CNAs & drivers
    cna_cols = [c for c in r1.columns if str(c).startswith(("del", "gain"))]
    for c in cna_cols:
        r1[c] = pd.to_numeric(r1[c], errors="coerce").fillna(0)
    r1["n_recurrent_CNAs"] = (r1[cna_cols] > 0).sum(axis=1)
    r1["OIS_escape_CN_hit"] = ((r1.get("delTP53", 0) > 0) | (r1.get("delRB1", 0) > 0) | (r1.get("delCDKN2C", 0) > 0)).astype(int)

    # Match MOESM5 signatures on patient OR sample ID (SMM samples use PD26400a in r1 and PD26400 in r2)
    m_samp = r1.merge(sig_piv, left_on="sample", right_index=True, how="left")
    m_pat = r1.merge(sig_piv, left_on="patient", right_index=True, how="left")
    merged = m_samp.copy()
    for c in sig_piv.columns:
        merged[c] = merged[c].fillna(m_pat[c])
    merged.to_csv(DATA_DERIVED / "wp3_rustad2020_mm_wgs_signatures.tsv", sep="\t", index=False)

    sig_show = [c for c in ["SBS1", "SBS5", "SBS9", "APOBEC_total", "SBS8", "SBS18", "SBS-MM1", "n_recurrent_CNAs", "OIS_escape_CN_hit"] if c in merged.columns]
    st_sum = merged.groupby("Stage")[sig_show].agg(["count", "mean", "median"])
    st_sum.to_csv(TABLES_DIR / "Table_WP3_Rustad2020_SMM_NDMM_RRMM_WGS_Signatures.tsv", sep="\t")
    print("  Rustad 2020 WGS median signature proportions & CNA burden across SMM -> MM DG -> MM RR:", flush=True)
    print(merged.groupby("Stage")[sig_show].median().round(4).to_string(), flush=True)
    return merged


def run_cllmap_genomics():
    print("\n=== [WP1-C] CLL Multi-Omic Genomic Complexity & epiCMIT (CLLmap, n=1,049-1,148) ===", flush=True)
    f_ic = find_repo_file("CLL-1100 project", "icomut_data.20220413.tsv")
    f_cs = find_repo_file("CLLmap", "data_clinical_sample.txt")
    f_cp = find_repo_file("CLLmap", "data_clinical_patient.txt")

    ic = pd.read_csv(f_ic, sep="\t", low_memory=False)
    cs = pd.read_csv(f_cs, sep="\t", comment="#", low_memory=False)
    cp = pd.read_csv(f_cp, sep="\t", comment="#", low_memory=False)

    cn_cols = [c for c in ic.columns if c.startswith("CN_")]
    smg_cols = [c for c in ic.columns if c.startswith("SMG_")]

    def is_present(s):
        return (~s.isna()) & (~s.astype(str).str.strip().isin(["", "0", "0.0", "NA", "nan", "None", "WT", "False", "FALSE"]))

    ic["n_cnv_events"] = sum(is_present(ic[c]).astype(int) for c in cn_cols)
    ic["n_driver_muts"] = sum(is_present(ic[c]).astype(int) for c in smg_cols)
    ic["OIS_escape_hit"] = (
        is_present(ic["SMG_mutsig_TP53"]) | is_present(ic["CN_del_17p"]) |
        is_present(ic["SMG_mutsig_ATM"]) | is_present(ic["CN_del_11q"]) |
        is_present(ic["SMG_mutsig_CDKN1B"])
    ).astype(int)
    ic["del17p_or_TP53"] = (is_present(ic["SMG_mutsig_TP53"]) | is_present(ic["CN_del_17p"])).astype(int)
    ic["CLI_age_dx"] = pd.to_numeric(ic["CLI_age_dx"], errors="coerce")
    ic["CLI_age_samp"] = pd.to_numeric(ic["CLI_age_samp"], errors="coerce")
    ic["CLI_epiCMIT"] = pd.to_numeric(ic["CLI_epiCMIT"], errors="coerce")
    ic["CLI_ighv_identity"] = pd.to_numeric(ic["CLI_ighv_identity"], errors="coerce")
    ic["SHM_pct"] = 100.0 - ic["CLI_ighv_identity"]

    # Remove any non-patient metadata/summary row (e.g. cohort legend row where all CN/SMG columns are non-empty)
    ic = ic[ic["n_driver_muts"] < 50].copy()
    # Join TMB_NONSYNONYMOUS, Ploidy, OS from clinical_sample (on SAMPLE_ID) & clinical_patient (on PATIENT_ID)
    cs_clean = cs.drop_duplicates("SAMPLE_ID")[["PATIENT_ID", "SAMPLE_ID", "TMB_NONSYNONYMOUS", "TUMOR_SAMPLE_PLOIDY", "TUMOR_SAMPLE_PURITY", "CLL_EPITYPE"]].copy()
    cp_clean = cp.drop_duplicates("PATIENT_ID")[["PATIENT_ID", "AGE", "SEX", "OS_STATUS", "OS_MONTHS", "FFS_STATUS", "FFS_MONTHS", "IGHV_MUTATION_STATUS", "TREATMENT_STATUS"]].copy()
    cll = ic.merge(cs_clean, left_on="Samples", right_on="SAMPLE_ID", how="left").merge(cp_clean, on="PATIENT_ID", how="left")
    cll["age"] = cll["CLI_age_dx"].fillna(pd.to_numeric(cll["AGE"], errors="coerce"))
    cll["tmb_nonsyn"] = pd.to_numeric(cll["TMB_NONSYNONYMOUS"], errors="coerce")
    cll["ploidy"] = pd.to_numeric(cll["TUMOR_SAMPLE_PLOIDY"], errors="coerce")
    cll["disease"] = "CLL"
    cll["subtype"] = np.where(cll["CLI_ighv_mut"] == "mutated", "M-CLL",
                     np.where(cll["CLI_ighv_mut"] == "unmutated", "U-CLL", "CLL_Unknown"))

    keep_cols = ["Samples", "disease", "subtype", "age", "CLI_age_samp", "CLI_sex", "CLI_ighv_mut",
                 "SHM_pct", "CLI_epiCMIT", "tmb_nonsyn", "ploidy", "n_driver_muts", "n_cnv_events",
                 "OIS_escape_hit", "del17p_or_TP53", "OS_STATUS", "OS_MONTHS", "FFS_STATUS", "FFS_MONTHS",
                 "TREATMENT_STATUS", "CLI_RNA", "CLI_expression_cluster"]
    cll_out = cll[[c for c in keep_cols if c in cll.columns]].copy()
    cll_out.to_csv(DATA_DERIVED / "wp1_cllmap_patient_genomics.tsv", sep="\t", index=False)

    print(f"  CLLmap harmonized: n={len(cll_out)}, nonnull age={cll_out['age'].notna().sum()}, "
          f"TMB={cll_out['tmb_nonsyn'].notna().sum()}, epiCMIT={cll_out['CLI_epiCMIT'].notna().sum()}", flush=True)
    print(cll_out.groupby("subtype")[["age", "tmb_nonsyn", "n_driver_muts", "n_cnv_events", "CLI_epiCMIT", "SHM_pct", "OIS_escape_hit"]].agg(["count", "median", "mean"]).round(3).to_string(), flush=True)
    return cll_out


def run_commpass_genomics():
    print("\n=== [WP1-D & WP3] MMRF-CoMMpass Multi-Omic Genomics (1,091 WXS MAFs + 1,010 WGS CNVs) ===", flush=True)
    f_clin = find_repo_file("MMRF_CoMMpass", "MMRF_CoMMpass_clinical.tsv")
    f_maf = find_repo_file("MMRF_CoMMpass", "MMRF_CoMMpass_somatic_maf.tsv.gz")
    f_cnv = find_repo_file("MMRF_CoMMpass", "MMRF_CoMMpass_wgs_cnv_segments.tsv.gz")
    if not f_maf or not f_cnv:
        print("  [WAIT] MMRF-CoMMpass MAF or CNV not yet complete on disk.", flush=True)
        return None

    clin = pd.read_csv(f_clin, sep="\t")
    print(f"  Clinical cases: {len(clin)}", flush=True)

    # --- 1. Parse WXS MAF: TMB, drivers, OIS escape, clonal VAF, 96-channel SBS refitting ---
    print("  Reading merged WXS MAF...", flush=True)
    maf = pd.read_csv(f_maf, sep="\t", low_memory=False)
    print(f"  Total somatic variant calls across all MAFs: {len(maf)} across {maf['submitter_id'].nunique()} patients", flush=True)

    # Keep baseline primary samples (_1_BM or earliest sample_submitter_id per patient)
    maf["is_baseline"] = maf["sample_submitter_id"].astype(str).str.contains("_1_BM|_1_PB|Primary", case=False, na=False)
    # Pick one primary baseline sample_submitter_id per submitter_id
    samp_pref = (
        maf[["submitter_id", "sample_submitter_id", "is_baseline"]]
        .drop_duplicates()
        .sort_values(["submitter_id", "is_baseline", "sample_submitter_id"], ascending=[True, False, True])
        .drop_duplicates("submitter_id")
    )
    baseline_samples = set(samp_pref["sample_submitter_id"])
    maf_base = maf[maf["sample_submitter_id"].isin(baseline_samples)].copy()
    print(f"  Deduplicated to {len(baseline_samples)} baseline MM WXS patients ({len(maf_base)} somatic calls)", flush=True)

    nonsyn_classes = {
        "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
        "In_Frame_Del", "In_Frame_Ins", "Splice_Site", "Translation_Start_Site", "Nonstop_Mutation"
    }
    maf_base["is_nonsyn"] = maf_base["Variant_Classification"].isin(nonsyn_classes)
    maf_base["is_snv"] = maf_base["Variant_Type"] == "SNP"
    maf_base["is_driver"] = maf_base["is_nonsyn"] & maf_base["Hugo_Symbol"].isin(MM_DRIVERS_63)
    maf_base["t_alt"] = pd.to_numeric(maf_base["t_alt_count"], errors="coerce")
    maf_base["t_dep"] = pd.to_numeric(maf_base["t_depth"], errors="coerce")
    maf_base["vaf"] = maf_base["t_alt"] / maf_base["t_dep"].replace(0, np.nan)
    maf_base["is_clonal"] = maf_base["vaf"] >= 0.25

    # Per-patient MAF summary
    pat_maf = maf_base.groupby("submitter_id").agg(
        sample_submitter_id=("sample_submitter_id", "first"),
        n_total_coding=("Hugo_Symbol", "size"),
        n_nonsyn=("is_nonsyn", "sum"),
        n_snv=("is_snv", "sum"),
        n_driver_muts=("is_driver", "sum"),
        median_vaf=("vaf", "median"),
        frac_clonal=("is_clonal", "mean"),
    ).reset_index()
    # Coding TMB per Mb (GDC Agilent SureSelect Exome v5/v6 ~38 Mb capture; also report 30 Mb matched to CLLmap!)
    pat_maf["tmb_nonsyn_38Mb"] = pat_maf["n_nonsyn"] / 38.0
    pat_maf["tmb_nonsyn_30Mb"] = pat_maf["n_nonsyn"] / 30.0

    # Binary indicators for key driver & OIS escape mutations
    key_mut_genes = ["KRAS", "NRAS", "DIS3", "TENT5C", "FAM46C", "BRAF", "TP53", "TRAF3", "CYLD",
                     "RB1", "CDKN2C", "PRDM1", "IRF4", "ATM", "ATR", "FGFR3", "CCND1", "MYC", "MAX", "NFKB2", "BIRC3"]
    mut_piv = (
        maf_base[maf_base["is_nonsyn"] & maf_base["Hugo_Symbol"].isin(key_mut_genes)]
        .assign(val=1)
        .pivot_table(index="submitter_id", columns="Hugo_Symbol", values="val", aggfunc="max")
        .fillna(0).astype(int)
    )
    mut_piv.columns = [f"MUT_{c}" for c in mut_piv.columns]
    pat_maf = pat_maf.merge(mut_piv, on="submitter_id", how="left").fillna({c: 0 for c in mut_piv.columns})

    # 96-Trinucleotide SBS Mutational Signature Refitting via NNLS against mmsig reference!
    if "CONTEXT" in maf_base.columns:
        print("  Extracting 96-trinucleotide SBS channels & refitting against mmsig signatures...", flush=True)
        snvs = maf_base[maf_base["is_snv"]].copy()
        snvs["sbs96"] = [to_sbs96_channel(r, a, c) for r, a, c in zip(snvs["Reference_Allele"], snvs["Tumor_Seq_Allele2"], snvs["CONTEXT"])]
        snvs = snvs.dropna(subset=["sbs96"])
        ref_sigs = load_mmsig_ref()
        # Focus on biologically active hematologic/MM signatures from mmsig
        active_sigs = [s for s in ["SBS1", "SBS2", "SBS5", "SBS8", "SBS9", "SBS13", "SBS18", "SBS84", "SBS85", "SBS-MM1"] if s in ref_sigs.columns]
        if not active_sigs:
            active_sigs = list(ref_sigs.columns)
        W = ref_sigs[active_sigs].copy()
        # Normalize each signature column to sum to 1
        W = W.div(W.sum(axis=0), axis=1)
        ch96 = list(W.index)
        mat96 = snvs.groupby(["submitter_id", "sbs96"]).size().unstack(fill_value=0).reindex(columns=ch96, fill_value=0)
        W_arr = W.values  # 96 x K

        sig_rows = []
        for pid, row in mat96.iterrows():
            v = row.values.astype(float)
            tot = v.sum()
            if tot < 15:
                # Below 15 SNVs, proportions are noisy; still store total & NaN proportions
                rec = {"submitter_id": pid, "n_snv_96": tot, "sbs_cosine": np.nan}
                for s in active_sigs:
                    rec[f"cnt_{s}"] = np.nan
                    rec[f"prop_{s}"] = np.nan
                sig_rows.append(rec)
                continue
            coef, _ = nnls(W_arr, v)
            recon = W_arr @ coef
            cos = float(np.dot(v, recon) / (np.linalg.norm(v) * np.linalg.norm(recon) + 1e-12))
            rec = {"submitter_id": pid, "n_snv_96": tot, "sbs_cosine": cos}
            c_sum = coef.sum() + 1e-12
            for s, val in zip(active_sigs, coef):
                rec[f"cnt_{s}"] = float(val)
                rec[f"prop_{s}"] = float(val / c_sum)
            sig_rows.append(rec)
        sig_df = pd.DataFrame(sig_rows)
        def _col(name):
            return sig_df[name].fillna(0.0) if name in sig_df.columns else pd.Series(0.0, index=sig_df.index)
        sig_df["cnt_APOBEC"] = _col("cnt_SBS2") + _col("cnt_SBS13")
        sig_df["prop_APOBEC"] = _col("prop_SBS2") + _col("prop_SBS13")
        sig_df["cnt_Clock"] = _col("cnt_SBS1") + _col("cnt_SBS5")
        sig_df["prop_Clock"] = _col("prop_SBS1") + _col("prop_SBS5")
        sig_df["cnt_GC_AID"] = _col("cnt_SBS9") + _col("cnt_SBS84") + _col("cnt_SBS85")
        sig_df["prop_GC_AID"] = _col("prop_SBS9") + _col("prop_SBS84") + _col("prop_SBS85")
        pat_maf = pat_maf.merge(sig_df, on="submitter_id", how="left")
        print(f"  SBS96 refit complete (n={sig_df['sbs_cosine'].notna().sum()} with >=15 SNVs, median cosine={sig_df['sbs_cosine'].median():.3f})", flush=True)

    # --- 2. Parse WGS CNV Segments (Strict Euchromatic QC + Diploid Mode Centering) ---
    print("  Reading merged WGS CNV segments...", flush=True)
    cnv = pd.read_csv(f_cnv, sep="\t", low_memory=False)
    cnv["is_baseline"] = cnv["sample_submitter_id"].astype(str).str.contains("_1_BM|_1_PB|Primary", case=False, na=False)
    cnv_pref = (
        cnv[["submitter_id", "sample_submitter_id", "is_baseline"]]
        .drop_duplicates()
        .sort_values(["submitter_id", "is_baseline", "sample_submitter_id"], ascending=[True, False, True])
        .drop_duplicates("submitter_id")
    )
    cnv_base = cnv[cnv["sample_submitter_id"].isin(set(cnv_pref["sample_submitter_id"]))].copy()
    for col in ["Start", "End", "Num_Probes", "Segment_Mean"]:
        cnv_base[col] = pd.to_numeric(cnv_base[col], errors="coerce")
    cnv_base["seg_len"] = (cnv_base["End"] - cnv_base["Start"]).clip(lower=1)
    cnv_base["chr_clean"] = cnv_base["Chromosome"].astype(str).str.replace("^chr", "", regex=True)
    autosomes = {str(i) for i in range(1, 23)}
    cnv_auto = cnv_base[cnv_base["chr_clean"].isin(autosomes)].copy()
    cnv_auto["probe_dens"] = cnv_auto["Num_Probes"] / (cnv_auto["seg_len"] / 1e6)
    # Standard GATK4 WGS euchromatic QC filter: excludes centromeric/telomeric dark gaps (e.g., 9 probes/18Mb)
    cnv_qc = cnv_auto[
        (cnv_auto["Num_Probes"] >= 200) &
        (cnv_auto["probe_dens"] >= 250) &
        (cnv_auto["Segment_Mean"] > -3.5)
    ].copy()
    print(f"  WGS CNV euchromatic QC: retained {len(cnv_qc):,}/{len(cnv_auto):,} segments across {cnv_qc['submitter_id'].nunique()} patients", flush=True)

    # GRCh38 centromere positions (Mb * 1e6) for p/q arm calls
    centromeres = {
        "1": 123.4e6, "2": 93.9e6, "3": 90.9e6, "4": 50.0e6, "5": 48.8e6, "6": 59.8e6,
        "7": 60.1e6, "8": 45.2e6, "9": 43.0e6, "10": 39.8e6, "11": 53.4e6, "12": 35.5e6,
        "13": 17.7e6, "14": 17.2e6, "15": 19.0e6, "16": 36.8e6, "17": 25.1e6, "18": 18.5e6,
        "19": 26.2e6, "20": 28.1e6, "21": 12.0e6, "22": 15.0e6
    }
    hrd_chrs = {"3", "5", "7", "9", "11", "15", "19", "21"}
    even_ref_chrs = {"2", "4", "6", "8", "10", "12"}

    cnv_rows = []
    for pid, grp in cnv_qc.groupby("submitter_id"):
        tot_p = grp["Num_Probes"].sum()
        if tot_p <= 0:
            continue
        # Diploid baseline centering using weighted median of non-HRD even reference chromosomes
        ev = grp[grp["chr_clean"].isin(even_ref_chrs)]
        if len(ev) > 0:
            w = ev["Num_Probes"].values
            v = ev["Segment_Mean"].values
            order = np.argsort(v)
            cw = np.cumsum(w[order])
            baseline = float(v[order][np.searchsorted(cw, 0.5 * cw[-1])])
        else:
            baseline = 0.0

        grp_s = grp.assign(sm=grp["Segment_Mean"] - baseline).sort_values(["chr_clean", "Start"])
        fga = float(grp_s.loc[grp_s["sm"].abs() > 0.22, "Num_Probes"].sum() / tot_p)
        fga_gain = float(grp_s.loc[grp_s["sm"] > 0.22, "Num_Probes"].sum() / tot_p)
        fga_loss = float(grp_s.loc[grp_s["sm"] < -0.22, "Num_Probes"].sum() / tot_p)

        n_bp = 0
        n_macro_bp = 0
        chromothripsis_chrs = 0
        max_chr_macro_switches = 0
        n_arm_events = 0
        hrd_trisomies = 0
        arm_calls = {}

        for ch, cg in grp_s.groupby("chr_clean"):
            vals = cg["sm"].values
            sw = int((np.abs(np.diff(vals)) >= 0.30).sum())
            n_bp += sw
            # Macro-segment (>=500 kb / >=500 probes) sharp oscillation check (chromothripsis-like clustering)
            macro = cg[cg["Num_Probes"] >= 500]
            if len(macro) >= 2:
                m_diffs = np.abs(np.diff(macro["sm"].values))
                msw = int((m_diffs >= 0.40).sum())
                n_macro_bp += msw
                if msw > max_chr_macro_switches:
                    max_chr_macro_switches = msw
                # Oscillating catastrophe: >=5 sharp >=0.40 log2CN jumps on >=500kb segments within one chromosome
                if msw >= 5:
                    chromothripsis_chrs += 1

            ch_p = cg["Num_Probes"].sum()
            if ch_p > 0:
                wmean = float((cg["sm"] * cg["Num_Probes"]).sum() / ch_p)
                if ch in hrd_chrs and wmean > 0.22:
                    hrd_trisomies += 1
                cen = centromeres[ch]
                for arm_lbl, sub_a in [("p", cg[cg["End"] <= cen + 5e6]), ("q", cg[cg["Start"] >= cen - 5e6])]:
                    ap = sub_a["Num_Probes"].sum()
                    if ap >= 3000:
                        am = float((sub_a["sm"] * sub_a["Num_Probes"]).sum() / ap)
                        arm_calls[f"{ch}{arm_lbl}"] = am
                        if abs(am) > 0.22:
                            n_arm_events += 1

        def focal_mean(ch, s_mb, e_mb):
            sub = grp_s[(grp_s["chr_clean"] == ch) & (grp_s["End"] >= s_mb * 1e6) & (grp_s["Start"] <= e_mb * 1e6)]
            if sub["Num_Probes"].sum() < 200:
                return 0.0
            return float((sub["sm"] * sub["Num_Probes"]).sum() / sub["Num_Probes"].sum())

        cnv_rows.append({
            "submitter_id": pid,
            "FGA": fga, "FGA_gain": fga_gain, "FGA_loss": fga_loss,
            "n_wgs_segments": len(grp_s), "n_wgs_breakpoints": n_bp,
            "n_macro_breakpoints": n_macro_bp,
            "max_chr_switches": max_chr_macro_switches,
            "chromothripsis_like_chrs": chromothripsis_chrs,
            "chromothripsis_like": int(chromothripsis_chrs >= 1),
            "n_arm_cnv_events": n_arm_events,
            "hrd_trisomy_count": hrd_trisomies,
            "HRD": int(hrd_trisomies >= 2),
            "CN_gain_1q": int(arm_calls.get("1q", 0) > 0.22),
            "CN_amp_1q_4plus": int(arm_calls.get("1q", 0) > 0.58),
            "CN_del_1p": int(arm_calls.get("1p", 0) < -0.22 or focal_mean("1", 50.5, 51.8) < -0.35),
            "CN_del_CDKN2C_1p32": int(focal_mean("1", 50.8, 51.3) < -0.35),
            "CN_del_13q": int(arm_calls.get("13q", 0) < -0.22),
            "CN_del_17p": int(arm_calls.get("17p", 0) < -0.22 or focal_mean("17", 7.4, 7.8) < -0.35),
            "CN_del_6q": int(arm_calls.get("6q", 0) < -0.22),
            "CN_amp_8q24_MYC": int(focal_mean("8", 127.5, 128.5) > 0.35),
            "CN_del_14q": int(arm_calls.get("14q", 0) < -0.22),
        })
    pat_cnv = pd.DataFrame(cnv_rows)

    # Merge Clinical + MAF + CNV
    mm = clin.merge(pat_maf, on="submitter_id", how="outer").merge(pat_cnv, on="submitter_id", how="outer")
    mm["OIS_escape_genomic"] = (
        (mm.get("MUT_TP53", 0).fillna(0) > 0) | (mm.get("CN_del_17p", 0).fillna(0) > 0) |
        (mm.get("MUT_RB1", 0).fillna(0) > 0) | (mm.get("CN_del_13q", 0).fillna(0) > 0) |
        (mm.get("MUT_CDKN2C", 0).fillna(0) > 0) | (mm.get("CN_del_CDKN2C_1p32", 0).fillna(0) > 0) |
        (mm.get("CN_amp_8q24_MYC", 0).fillna(0) > 0)
    ).astype(int)
    mm["TP53_biallelic_or_hit"] = (
        ((mm.get("MUT_TP53", 0).fillna(0) > 0).astype(int) + (mm.get("CN_del_17p", 0).fillna(0) > 0).astype(int))
    )
    mm["disease"] = "MM"
    mm["subtype"] = np.where(mm["HRD"] == 1, "MM_Hyperdiploid", np.where(mm["HRD"] == 0, "MM_NonHyperdiploid", "MM_Unknown"))
    mm.to_csv(DATA_DERIVED / "wp1_commpass_patient_genomics.tsv", sep="\t", index=False)

    print(f"  MMRF-CoMMpass harmonized: total={len(mm)}, MAF={mm['n_nonsyn'].notna().sum()}, "
          f"WGS_CNV={mm['FGA'].notna().sum()}, paired MAF+CNV={(mm['n_nonsyn'].notna() & mm['FGA'].notna()).sum()}", flush=True)
    print(f"  MM Medians: Age={mm['age_years'].median():.1f}, Nonsyn_SNVs={mm['n_nonsyn'].median():.0f}, "
          f"TMB(38Mb)={mm['tmb_nonsyn_38Mb'].median():.2f}, TMB(30Mb)={mm['tmb_nonsyn_30Mb'].median():.2f}, "
          f"Drivers={mm['n_driver_muts'].median():.1f}, FGA={mm['FGA'].median():.3f}, "
          f"WGS_Breakpoints={mm['n_wgs_breakpoints'].median():.0f}, "
          f"Chromothripsis-like={mm['chromothripsis_like'].mean()*100:.1f}%, HRD={mm['HRD'].mean()*100:.1f}%, "
          f"+1q={mm['CN_gain_1q'].mean()*100:.1f}%, del13q={mm['CN_del_13q'].mean()*100:.1f}%, del17p={mm['CN_del_17p'].mean()*100:.1f}%", flush=True)
    return mm


def run_age_adjusted_comparison(mm: pd.DataFrame, cll: pd.DataFrame, machado: pd.DataFrame):
    print("\n=== [WP1-E] Age-Adjusted Statistical Test of the MM Complexity Cliff (MM vs CLL vs Normal B) ===", flush=True)
    # Build harmonized patient-level table for MM (CoMMpass) + CLL (CLLmap)
    mm_s = mm[["submitter_id", "age_years", "tmb_nonsyn_30Mb", "tmb_nonsyn_38Mb", "n_driver_muts", "n_arm_cnv_events", "FGA", "n_wgs_breakpoints", "chromothripsis_like", "OIS_escape_genomic", "subtype"]].copy()
    mm_s.columns = ["patient_id", "age", "tmb_30Mb", "tmb_38Mb", "n_driver_muts", "n_cnv_events", "FGA", "n_wgs_breakpoints", "chromothripsis_like", "OIS_escape_hit", "subtype"]
    mm_s["disease"] = "MM"

    cll_s = cll[["Samples", "age", "tmb_nonsyn", "n_driver_muts", "n_cnv_events", "OIS_escape_hit", "subtype"]].copy()
    cll_s.columns = ["patient_id", "age", "tmb_30Mb", "n_driver_muts", "n_cnv_events", "OIS_escape_hit", "subtype"]
    cll_s["tmb_38Mb"] = cll_s["tmb_30Mb"]
    cll_s["FGA"] = np.nan
    cll_s["n_wgs_breakpoints"] = np.nan
    cll_s["chromothripsis_like"] = np.nan
    cll_s["disease"] = "CLL"

    comb = pd.concat([mm_s, cll_s], ignore_index=True)
    comb["is_MM"] = (comb["disease"] == "MM").astype(int)
    comb["age_bin"] = pd.cut(comb["age"], bins=[0, 60, 70, 120], labels=["<60", "60-70", ">70"])
    comb.to_csv(DATA_DERIVED / "wp1_mm_vs_cll_age_matched_patients.tsv", sep="\t", index=False)

    # 1. Age-adjusted OLS/GLM on log1p(TMB), n_driver_muts, n_cnv_events
    reg_rows = []
    for metric, col in [("TMB_nonsyn_conservative_38Mb_vs_CLL", "tmb_38Mb"),
                        ("TMB_nonsyn_matched_30Mb_vs_CLL", "tmb_30Mb"),
                        ("Driver_Mutations_per_Patient", "n_driver_muts"),
                        ("CNV_Events_Arm_vs_CLLmap", "n_cnv_events")]:
        sub = comb[["is_MM", "age", col]].dropna().copy()
        sub["log_y"] = np.log1p(sub[col])
        m_ols = smf.ols("log_y ~ is_MM + age", data=sub).fit()
        m_int = smf.ols("log_y ~ is_MM * age", data=sub).fit()
        v_mm = sub.loc[sub["is_MM"] == 1, col]
        v_cll = sub.loc[sub["is_MM"] == 0, col]
        _, p_mw = stats.mannwhitneyu(v_mm, v_cll)
        reg_rows.append({
            "metric": metric,
            "MM_n": len(v_mm), "MM_median": v_mm.median(), "MM_mean": v_mm.mean(),
            "CLL_n": len(v_cll), "CLL_median": v_cll.median(), "CLL_mean": v_cll.mean(),
            "fold_median_MM_over_CLL": v_mm.median() / (v_cll.median() + 1e-9),
            "p_mw_unadjusted": p_mw,
            "beta_MM_age_adjusted_log1p": m_ols.params["is_MM"],
            "p_MM_age_adjusted": m_ols.pvalues["is_MM"],
            "beta_age_per_year_log1p": m_ols.params["age"],
            "p_age": m_ols.pvalues["age"],
            "p_interaction_MM_x_Age": m_int.pvalues["is_MM:age"],
        })
    reg_df = pd.DataFrame(reg_rows)
    reg_df.to_csv(TABLES_DIR / "Table_WP1_AgeAdjusted_MM_vs_CLL_Complexity_Cliff.tsv", sep="\t", index=False)
    print(reg_df[["metric", "MM_median", "CLL_median", "fold_median_MM_over_CLL", "beta_MM_age_adjusted_log1p", "p_MM_age_adjusted"]].to_string(index=False), flush=True)

    # 2. Age-stratified (<60, 60-70, >70) validation table
    strat_rows = []
    for ab in ["<60", "60-70", ">70"]:
        s = comb[comb["age_bin"] == ab]
        for col in ["tmb_38Mb", "tmb_30Mb", "n_driver_muts", "n_cnv_events"]:
            vm = s.loc[s["disease"] == "MM", col].dropna()
            vc = s.loc[s["disease"] == "CLL", col].dropna()
            _, p = stats.mannwhitneyu(vm, vc) if len(vm) > 5 and len(vc) > 5 else (np.nan, np.nan)
            strat_rows.append({
                "age_bin": ab, "metric": col,
                "MM_n": len(vm), "MM_median": vm.median(), "MM_IQR": vm.quantile(0.75) - vm.quantile(0.25),
                "CLL_n": len(vc), "CLL_median": vc.median(), "CLL_IQR": vc.quantile(0.75) - vc.quantile(0.25),
                "p_mw": p,
            })
    pd.DataFrame(strat_rows).to_csv(TABLES_DIR / "Table_WP1_AgeStratified_Complexity_MM_vs_CLL.tsv", sep="\t", index=False)


def run_methylation_clock_gse21304():
    print("\n=== [WP3-C] DNA Methylation Clock Drift Across Normal B -> Normal PC -> MGUS -> MM -> PCL (GSE21304) ===", flush=True)
    fp = find_repo_file("GSE21304", "GSE21304_series_matrix.txt.gz")
    if fp is None:
        print("  [SKIP] GSE21304 missing.", flush=True)
        return
    # Load EpiCMIT CpGs
    f_epi = OMICS_REPOS / "Branch1_Genomic_Benchmarks" / "EpiCMIT_epiCMIT.df.tsv"
    epi_df = pd.read_csv(f_epi, sep="\t") if f_epi.exists() else None
    t_cpg_f = find_repo_file("Epigenetic_Clocks_Ref", "target_clock_cpgs.txt")
    clock_cpgs = set(t_cpg_f.read_text().splitlines()) if t_cpg_f else set()

    titles, sources, chars, lines = [], [], [], []
    in_tbl = False
    with gzip.open(fp, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                sources = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip('"') for x in line.rstrip("\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_tbl = True; continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_tbl:
                lines.append(line)
    import io
    meth = pd.read_csv(io.StringIO("".join(lines)), sep="\t", index_col=0, low_memory=False)
    meth.index = meth.index.astype(str).str.strip('"')
    meth.columns = [str(c).strip('"') for c in meth.columns]
    meth = meth.apply(pd.to_numeric, errors="coerce")

    def map_stage(t, s):
        txt = (str(t) + " " + str(s)).lower()
        if "leukaemia" in txt or "leukemia" in txt or "pcl" in txt: return "PCL"
        if "cell line" in txt or "hmcl" in txt: return "HMCL"
        if "mgus" in txt: return "MGUS"
        if "bcell" in txt or ("b cell" in txt and "cd19" in txt): return "Normal_B"
        if "plasma cell-" in txt or ("normal" in txt and "plasma" in txt): return "Normal_PC"
        if "myeloma" in txt or "mm" in txt or "presentation" in txt or "relapse" in txt:
            return "RRMM" if "relapse" in txt else "NDMM"
        return "Other"

    stages = [map_stage(t, s) for t, s in zip(titles, sources)]
    meta = pd.DataFrame({"sample": meth.columns, "title": titles, "source": sources, "stage": stages}).set_index("sample")
    # Global methylation mean, hyper/hypo epiCMIT overlap
    meta["global_meth_mean"] = meth.mean(axis=0)
    meta["global_meth_median"] = meth.median(axis=0)
    meta["hypo_frac_lt02"] = (meth < 0.2).mean(axis=0)
    meta["hyper_frac_gt08"] = (meth > 0.8).mean(axis=0)
    ov_clock = sorted(set(meth.index) & clock_cpgs)
    if ov_clock:
        meta["clock_cpgs_mean"] = meth.loc[ov_clock].mean(axis=0)
    if epi_df is not None:
        cpg_col = [c for c in epi_df.columns if c.lower() in ("name", "cpg", "probe", "id") or "cpg" in c.lower()][0]
        type_col = [c for c in epi_df.columns if "class" in c.lower() or "type" in c.lower() or "dir" in c.lower()]
        ov_all = sorted(set(meth.index) & set(epi_df[cpg_col].astype(str)))
        print(f"  GSE21304 ({meth.shape}): overlap with target_clock_cpgs={len(ov_clock)}, overlap with epiCMIT={len(ov_all)}", flush=True)
        if type_col and len(ov_all) >= 5:
            hypo_cpgs = set(epi_df[epi_df[type_col[0]].astype(str).str.contains("hypo", case=False, na=False)][cpg_col].astype(str))
            hyper_cpgs = set(epi_df[epi_df[type_col[0]].astype(str).str.contains("hyper", case=False, na=False)][cpg_col].astype(str))
            ov_hypo = sorted(set(meth.index) & hypo_cpgs)
            ov_hyper = sorted(set(meth.index) & hyper_cpgs)
            if ov_hypo:
                meta["epiCMIT_hypo_proxy"] = 1.0 - meth.loc[ov_hypo].mean(axis=0)
            if ov_hyper:
                meta["epiCMIT_hyper_proxy"] = meth.loc[ov_hyper].mean(axis=0)
    meta.to_csv(TABLES_DIR / "Table_WP3_GSE21304_Methylation_Clock.tsv", sep="\t")
    print("  GSE21304 Stage counts & global/clock methylation medians:", flush=True)
    cols_show = [c for c in ["global_meth_mean", "hypo_frac_lt02", "clock_cpgs_mean", "epiCMIT_hypo_proxy", "epiCMIT_hyper_proxy"] if c in meta.columns]
    print(meta.groupby("stage")[cols_show].agg(["count", "median"]).round(4).to_string(), flush=True)


if __name__ == "__main__":
    m3, _ = run_machado_normal_baseline()
    run_rustad_mm_wgs()
    cll = run_cllmap_genomics()
    mm = run_commpass_genomics()
    if mm is not None:
        run_age_adjusted_comparison(mm, cll, m3)
    run_methylation_clock_gse21304()
    print("\n=== [WP1 & WP3] COMPLETE ===", flush=True)
