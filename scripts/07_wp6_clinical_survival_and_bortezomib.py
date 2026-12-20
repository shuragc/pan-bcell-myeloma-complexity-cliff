"""
Script 07 (WP3-Methylation Fix & WP6-Clinical Prognosis/Treatment Validation):
  1. GSE21304 clean DNA methylation mitotic-clock progression: Normal_B (6) -> Normal_PC (3) -> MGUS (4) -> NDMM (161) -> PCL (7) -> HMCL (9)
  2. GSE24080 (UAMS NDMM, n=559): Age- and sex-adjusted 24-month OS & EFS prediction + full clinical survival (from UAMS565 ClinInfo if available)
  3. GSE22762 (CLL GPL570, n=107): Cox OS & Time-to-Treatment (TTT) validation
  4. GSE116324 (PADIMAC NDMM RNA-seq, n=44) & GSE9782 (APEX Bortezomib vs Dex, n=264): Proteasome-inhibitor response & OS stratification!
"""
import os, sys, io, gzip, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import OMICS_REPOS, DATA_DERIVED, TABLES_DIR, GENE_MODULES, find_repo_file


def load_gpl_map(gpl: str) -> dict[str, str]:
    pmap = {}
    if gpl == "GPL570":
        f = find_repo_file("GPL570", "GPL570_probe_symbols.tsv")
        if f:
            df = pd.read_csv(f, sep="\t", low_memory=False)
            c_sym = [c for c in df.columns if "sym" in c.lower() or "gene" in c.lower()][0]
            for pid, sym in zip(df[df.columns[0]], df[c_sym]):
                if pd.notna(sym) and str(sym).strip() not in ("", "---", "NA"):
                    pmap[str(pid).strip()] = str(sym).split("///")[0].strip()
            return pmap
    f = find_repo_file(gpl, f"{gpl}.annot.gz") or find_repo_file("GEO_GPL_Annotations", f"{gpl}.annot.gz")
    if f is None:
        return pmap
    in_tbl = False; hdr = None; id_i = 0; sym_i = -1
    with gzip.open(f, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"): in_tbl = True; continue
            if line.startswith("!platform_table_end"): break
            if not in_tbl: continue
            ps = line.rstrip("\n").split("\t")
            if hdr is None:
                hdr = ps
                for idx, h in enumerate(hdr):
                    hl = h.strip().lower()
                    if hl in ("id", "id_ref"): id_i = idx
                    if hl in ("gene symbol", "symbol", "gene_symbol"): sym_i = idx
                continue
            if sym_i >= 0 and len(ps) > max(id_i, sym_i):
                sym = ps[sym_i].strip()
                if sym and sym not in ("---", "NA"):
                    pmap[ps[id_i].strip()] = sym.split("///")[0].strip()
    return pmap


def parse_series_matrix(fp: Path, pmap: dict[str, str] | None = None):
    meta_rows = {}; chars = []; lines = []; in_tbl = False
    with gzip.open(fp, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                meta_rows["gsm"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                meta_rows["title"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                meta_rows["source"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip('"') for x in line.rstrip("\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_tbl = True; continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_tbl:
                lines.append(line)
    meta = pd.DataFrame(meta_rows)
    for i, ch in enumerate(chars):
        if len(ch) == len(meta):
            meta[f"char_{i}"] = ch
    meta = meta.set_index("gsm")
    raw = pd.read_csv(io.StringIO("".join(lines)), sep="\t", index_col=0, low_memory=False)
    raw.index = raw.index.astype(str).str.strip('"')
    raw.columns = [str(c).strip('"') for c in raw.columns]
    raw = raw.apply(pd.to_numeric, errors="coerce")
    if np.nanpercentile(raw.values, 99) > 50:
        raw = np.log2(raw.clip(lower=1.0))
    if pmap:
        m = raw.index.map(lambda x: pmap.get(str(x), ""))
        raw = raw.loc[m != ""].copy()
        raw.index = m[m != ""]
        raw["_m"] = raw.mean(axis=1)
        raw = raw.sort_values("_m", ascending=False)
        raw = raw[~raw.index.duplicated(keep="first")].drop(columns=["_m"])
    common = [c for c in meta.index if c in raw.columns]
    return raw[common], meta.loc[common]


def singscore(expr_df: pd.DataFrame, mods: dict[str, list[str]]) -> pd.DataFrame:
    ranks = expr_df.rank(axis=0, pct=True) - 0.5
    gset = set(ranks.index)
    res = pd.DataFrame({m: ranks.loc[[x for x in gl if x in gset]].mean(axis=0)
                        for m, gl in mods.items() if len([x for x in gl if x in gset]) >= 3})
    if {"LLPC_Identity", "OIS_Senescence_Barrier"}.issubset(res.columns):
        v = res[["LLPC_Identity", "OIS_Senescence_Barrier"]].dropna()
        sl, ic, _, _, _ = stats.linregress(v["LLPC_Identity"], v["OIS_Senescence_Barrier"])
        res["OIS_Barrier_Ortho"] = res["OIS_Senescence_Barrier"] - (sl * res["LLPC_Identity"] + ic)
    if {"Proliferation_Escape", "CIN_DDR_Stress", "OIS_Barrier_Ortho"}.issubset(res.columns):
        res["Senescence_Escape_Index"] = res["Proliferation_Escape"] + res["CIN_DDR_Stress"] - res["OIS_Barrier_Ortho"]
    return res


def run_gse21304_clean():
    print("=== [1] GSE21304 Clean DNA Methylation Clock Progression ===", flush=True)
    fp = find_repo_file("GSE21304", "GSE21304_series_matrix.txt.gz")
    meth, mt = parse_series_matrix(fp, None)
    # Undo accidental log2 if beta values were <1 (check raw beta values directly)
    # Wait: beta values are in [0,1], so 99th pct <= 1.0 -> parse_series_matrix did NOT log2 them!
    f_epi = OMICS_REPOS / "Branch1_Genomic_Benchmarks" / "EpiCMIT_epiCMIT.df.tsv"
    epi_df = pd.read_csv(f_epi, sep="\t")
    hypo_cpgs = set(epi_df[epi_df["epiCMIT.class"].str.contains("hypo", case=False, na=False)]["Name"])
    hyper_cpgs = set(epi_df[epi_df["epiCMIT.class"].str.contains("hyper", case=False, na=False)]["Name"])
    ov_hypo = sorted(set(meth.index) & hypo_cpgs)
    ov_hyper = sorted(set(meth.index) & hyper_cpgs)
    t_cpg = set(find_repo_file("Epigenetic_Clocks_Ref", "target_clock_cpgs.txt").read_text().splitlines())
    ov_clock = sorted(set(meth.index) & t_cpg)

    def map_s(t, s):
        txt = (str(t) + " " + str(s)).lower()
        if "leukaemia" in txt or "leukemia" in txt or "pcl" in txt: return "PCL"
        if "cell line" in txt or "hmcl" in txt: return "HMCL"
        if "mgus" in txt: return "MGUS"
        if "bcell" in txt: return "Normal_B"
        if "plasma cell-" in txt: return "Normal_PC"
        return "NDMM"

    mt["stage"] = [map_s(t, s) for t, s in zip(mt["title"], mt["source"])]
    mt["global_meth_mean"] = meth.mean(axis=0)
    mt["hypo_frac_lt02"] = (meth < 0.2).mean(axis=0)
    mt["epiCMIT_hypo_score"] = 1.0 - meth.loc[ov_hypo].mean(axis=0)
    mt["epiCMIT_hyper_score"] = meth.loc[ov_hyper].mean(axis=0)
    mt["clock_cpgs_mean"] = meth.loc[ov_clock].mean(axis=0)
    mt.to_csv(TABLES_DIR / "Table_WP3_GSE21304_Methylation_Clock.tsv", sep="\t")
    ord_s = [x for x in ["Normal_B", "Normal_PC", "MGUS", "NDMM", "PCL", "HMCL"] if x in mt["stage"].unique()]
    print(mt.groupby("stage")[["global_meth_mean", "epiCMIT_hypo_score", "epiCMIT_hyper_score", "clock_cpgs_mean"]].agg(["count", "median"]).loc[ord_s].round(4).to_string(), flush=True)
    # Exact MW tests
    for a, b in [("Normal_PC", "MGUS"), ("MGUS", "NDMM"), ("Normal_PC", "NDMM"), ("NDMM", "PCL")]:
        va = mt.loc[mt["stage"] == a, "epiCMIT_hypo_score"]
        vb = mt.loc[mt["stage"] == b, "epiCMIT_hypo_score"]
        _, p = stats.mannwhitneyu(vb, va)
        print(f"  epiCMIT_hypo {b} ({vb.median():.3f}) vs {a} ({va.median():.3f}): p={p:.4e}", flush=True)


def run_gse24080_uams559():
    print("\n=== [2] GSE24080 (UAMS NDMM n=559) Age-Adjusted 24m OS & EFS Validation ===", flush=True)
    df_all = pd.read_csv(DATA_DERIVED / "wp4_gpl570_pan_lineage_sample_scores.tsv", sep="\t", index_col=0)
    uams = df_all[df_all["cohort"] == "GSE24080"].copy()
    # Parse exact OS24 & EFS24 & Sex from series matrix header
    fp = find_repo_file("GSE24080", "GSE24080_series_matrix.txt.gz")
    gsms, chars = [], []
    with gzip.open(fp, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                gsms = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip('"') for x in line.rstrip("\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                break
    cm = pd.DataFrame({"gsm": gsms}).set_index("gsm")
    for ch in chars:
        k = ch[0].split(":")[0].strip().lower()
        if "age" == k:
            cm["age"] = [float(x.split(":")[-1].strip()) for x in ch]
        elif "sex" == k:
            cm["male"] = [1 if "male" == x.split(":")[-1].strip().lower() else 0 for x in ch]
        elif "efs milestone" in k:
            cm["efs24"] = [int(x.split(":")[-1].strip()) for x in ch]
        elif "os milestone" in k:
            cm["os24"] = [int(x.split(":")[-1].strip()) for x in ch]
    uams = uams.drop(columns=["age"], errors="ignore").join(cm, how="inner")

    rows = []
    for ep in ["os24", "efs24"]:
        for mod in ["Senescence_Escape_Index", "Proliferation_Escape", "CIN_DDR_Stress", "OIS_Barrier_Ortho", "LLPC_Identity", "UPR_ER_Stress", "ROS_Oxidative_Stress"]:
            s = uams[[ep, "age", "male", mod]].dropna().copy()
            s["z_mod"] = (s[mod] - s[mod].mean()) / (s[mod].std() + 1e-12)
            fit = smf.logit(f"{ep} ~ z_mod + age + male", data=s).fit(disp=False)
            auc = roc_auc_score(s[ep], fit.predict(s))
            rows.append({
                "cohort": "GSE24080_UAMS559", "endpoint": ep, "module": mod, "n": len(s), "events": int(s[ep].sum()),
                "OR_per_SD_age_sex_adj": float(np.exp(fit.params["z_mod"])),
                "CI95_low": float(np.exp(fit.conf_int().loc["z_mod", 0])),
                "CI95_high": float(np.exp(fit.conf_int().loc["z_mod", 1])),
                "p_age_sex_adj": float(fit.pvalues["z_mod"]),
                "AUROC_model": auc,
            })
    res = pd.DataFrame(rows)
    res.to_csv(TABLES_DIR / "Table_WP6_GSE24080_UAMS559_Prognosis.tsv", sep="\t", index=False)
    print(res[["endpoint", "module", "OR_per_SD_age_sex_adj", "p_age_sex_adj", "AUROC_model"]].round(4).to_string(index=False), flush=True)


def run_gse22762_cll_survival():
    print("\n=== [3] GSE22762 (CLL GPL570 n=107) OS & Time-to-Treatment Cox Validation ===", flush=True)
    df_all = pd.read_csv(DATA_DERIVED / "wp4_gpl570_pan_lineage_sample_scores.tsv", sep="\t", index_col=0)
    cll = df_all[df_all["cohort"] == "GSE22762"].copy()
    fp = find_repo_file("GSE22762", "GSE22762-GPL570_series_matrix.txt.gz")
    gsms, chars = [], []
    with gzip.open(fp, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                gsms = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip('"') for x in line.rstrip("\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                break
    cm = pd.DataFrame({"gsm": gsms}).set_index("gsm")
    for ch in chars:
        k = ch[0].split(":")[0].strip().lower()
        vals = [x.split(":")[-1].strip() for x in ch]
        if "life status" in k:
            cm["os_event"] = pd.to_numeric(vals, errors="coerce")
        elif "overall survival" in k:
            cm["os_days"] = pd.to_numeric(vals, errors="coerce")
        elif "treatment status" in k:
            cm["ttt_event"] = pd.to_numeric(vals, errors="coerce")
        elif "time to treatment" in k:
            cm["ttt_days"] = pd.to_numeric(vals, errors="coerce")
    cll = cll.join(cm, how="inner")
    rows = []
    for ep_t, ep_e, lbl in [("os_days", "os_event", "CLL_OS"), ("ttt_days", "ttt_event", "CLL_TTT")]:
        for mod in ["Senescence_Escape_Index", "Proliferation_Escape", "CIN_DDR_Stress", "OIS_Barrier_Ortho", "LLPC_Identity", "NFKB_Signaling"]:
            s = cll[[ep_t, ep_e, mod]].dropna().copy()
            s = s[s[ep_t] > 0]
            s["z_mod"] = (s[mod] - s[mod].mean()) / (s[mod].std() + 1e-12)
            cph = CoxPHFitter()
            cph.fit(s[[ep_t, ep_e, "z_mod"]], duration_col=ep_t, event_col=ep_e)
            rows.append({
                "cohort": "GSE22762_CLL", "endpoint": lbl, "module": mod, "n": len(s), "events": int(s[ep_e].sum()),
                "HR_per_SD": float(np.exp(cph.params_["z_mod"])),
                "p_cox": float(cph.summary.loc["z_mod", "p"]),
                "C_index": float(cph.concordance_index_),
            })
    res = pd.DataFrame(rows)
    res.to_csv(TABLES_DIR / "Table_WP6_GSE22762_CLL_Cox.tsv", sep="\t", index=False)
    print(res.round(4).to_string(index=False), flush=True)


def run_gse9782_apex_bortezomib():
    print("\n=== [4] GSE9782 (APEX RCT Bortezomib vs Dexamethasone, n=264) Treatment Response & OS ===", flush=True)
    fp = find_repo_file("GSE9782", "GSE9782-GPL96_series_matrix.txt.gz")
    if fp is None:
        print("  [SKIP] GSE9782-GPL96 missing.", flush=True)
        return
    pmap96 = load_gpl_map("GPL96")
    ex, mt = parse_series_matrix(fp, pmap96)
    sc97 = singscore(ex, GENE_MODULES)
    m = pd.concat([mt, sc97], axis=1)
    # Inspect char columns to parse treatment, response, OS
    for c in [x for x in mt.columns if x.startswith("char_")]:
        sample_v = str(mt[c].dropna().iloc[0]).lower()
        if "treatment" in sample_v:
            m["treatment"] = mt[c].str.split("=").str[-1].str.strip()
        elif "pgx_responder" in sample_v:
            m["responder"] = mt[c].str.split("=").str[-1].str.strip()
        elif "days_survived" in sample_v or "os" in sample_v:
            if "days" in sample_v or "survived" in sample_v:
                m["os_days"] = pd.to_numeric(mt[c].str.split("=").str[-1].str.strip(), errors="coerce")
        elif "died" in sample_v or "status" in sample_v or "censored" in sample_v:
            m["status_raw"] = mt[c].str.split("=").str[-1].str.strip()
    m.to_csv(DATA_DERIVED / "wp6_gse9782_apex_scores.tsv", sep="\t")
    print("  GSE9782 parsed cols:", [c for c in ["treatment", "responder", "os_days", "status_raw"] if c in m.columns], flush=True)
    if "treatment" in m.columns:
        print("  Treatment counts:", m["treatment"].value_counts().to_dict(), flush=True)
    if "responder" in m.columns:
        print("  Responder counts:", m["responder"].value_counts().to_dict(), flush=True)
        rows = []
        for trt in m["treatment"].dropna().unique():
            sub = m[(m["treatment"] == trt) & (m["responder"].isin(["R", "NR", "Responder", "Non-Responder", "CR", "MR", "PR", "NC", "PD"]))].copy()
            if len(sub) < 15:
                continue
            y_r = sub["responder"].isin(["R", "Responder", "CR", "PR", "MR"]).astype(int)
            if y_r.nunique() < 2:
                continue
            for mod in ["LLPC_Identity", "LLPC_Survival", "UPR_ER_Stress", "ROS_Oxidative_Stress", "OIS_Barrier_Ortho", "Proliferation_Escape", "CIN_DDR_Stress", "Senescence_Escape_Index"]:
                v1 = sub.loc[y_r == 1, mod].dropna()
                v0 = sub.loc[y_r == 0, mod].dropna()
                _, p = stats.mannwhitneyu(v1, v0)
                auc = roc_auc_score(y_r, sub[mod])
                rows.append({"treatment": trt, "module": mod, "n_R": len(v1), "n_NR": len(v0),
                             "R_median": v1.median(), "NR_median": v0.median(), "AUROC": auc, "p_mw": p})
        if rows:
            rdf = pd.DataFrame(rows)
            rdf.to_csv(TABLES_DIR / "Table_WP6_GSE9782_APEX_Bortezomib_Response.tsv", sep="\t", index=False)
            print(rdf.round(4).to_string(index=False), flush=True)


if __name__ == "__main__":
    run_gse21304_clean()
    run_gse24080_uams559()
    run_gse22762_cll_survival()
    run_gse9782_apex_bortezomib()
    print("\n=== [07 CLINICAL VALIDATION] COMPLETE ===", flush=True)
