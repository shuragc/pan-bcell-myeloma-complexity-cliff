"""
Script 01b: Download open-access MMRF-COMMPASS multi-omic dataset from NCI GDC
into non-synced C:\\omics_data_repos\\MMRF_CoMMpass:
  1. Clinical & biospecimen metadata (all cases)
  2. Masked Somatic Mutations (1,091 WXS MAF files -> merged parquet)
  3. WGS Copy Number Segments (1,010 WGS seg files -> merged parquet)
  4. Gene Expression Quantification (859 STAR TSV files -> merged TPM & counts parquet)
"""
import os, sys, io, json, time, tarfile, gzip
from pathlib import Path
import requests
import pandas as pd
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import OMICS_REPOS

OUT_DIR = OMICS_REPOS / "MMRF_CoMMpass"
OUT_DIR.mkdir(parents=True, exist_ok=True)
SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "Antigravity-Science-Pipeline/1.0"})


def fetch_gdc_file_manifest(data_type: str) -> list[dict]:
    filt = {
        "op": "and",
        "content": [
            {"op": "in", "content": {"field": "cases.project.project_id", "value": ["MMRF-COMMPASS"]}},
            {"op": "in", "content": {"field": "access", "value": ["open"]}},
            {"op": "in", "content": {"field": "data_type", "value": [data_type]}},
        ],
    }
    fields = ",".join([
        "file_id", "file_name", "file_size", "data_type", "experimental_strategy",
        "cases.case_id", "cases.submitter_id",
        "cases.samples.sample_id", "cases.samples.submitter_id", "cases.samples.sample_type",
        "cases.samples.portions.analytes.aliquots.submitter_id",
    ])
    r = SESSION.get(
        "https://api.gdc.cancer.gov/files",
        params={"filters": json.dumps(filt), "fields": fields, "size": 3000},
        timeout=60,
    )
    r.raise_for_status()
    return r.json()["data"]["hits"]


def extract_case_map(hits: list[dict]) -> dict[str, dict]:
    cmap = {}
    for h in hits:
        fid = h["file_id"]
        fname = h["file_name"]
        case_sub, case_id, sample_sub, sample_type = "", "", "", ""
        if h.get("cases"):
            c = h["cases"][0]
            case_id = c.get("case_id", "")
            case_sub = c.get("submitter_id", "")
            if c.get("samples"):
                s = c["samples"][0]
                sample_sub = s.get("submitter_id", "")
                sample_type = s.get("sample_type", "")
        cmap[fid] = {
            "file_id": fid, "file_name": fname,
            "case_id": case_id, "submitter_id": case_sub,
            "sample_submitter_id": sample_sub, "sample_type": sample_type,
        }
        cmap[fname] = cmap[fid]
    return cmap


def download_clinical():
    out_p = OUT_DIR / "MMRF_CoMMpass_clinical.tsv"
    if out_p.exists() and out_p.stat().st_size > 1000:
        print(f"  [CACHED] {out_p.name}")
        return
    print("  Fetching GDC MMRF-COMMPASS clinical metadata...")
    filt = {"op": "in", "content": {"field": "project.project_id", "value": ["MMRF-COMMPASS"]}}
    fields = ",".join([
        "case_id", "submitter_id",
        "demographic.gender", "demographic.race", "demographic.vital_status",
        "demographic.days_to_death", "demographic.age_at_index", "demographic.year_of_birth",
        "diagnoses.age_at_diagnosis", "diagnoses.days_to_last_follow_up",
        "diagnoses.iss_stage", "diagnoses.primary_diagnosis",
        "diagnoses.days_to_recurrence", "diagnoses.progression_or_recurrence",
        "diagnoses.treatments.therapeutic_agents", "diagnoses.treatments.treatment_type",
        "diagnoses.treatments.regimen_or_line_of_therapy",
    ])
    r = SESSION.get(
        "https://api.gdc.cancer.gov/cases",
        params={"filters": json.dumps(filt), "fields": fields, "size": 2000},
        timeout=60,
    )
    r.raise_for_status()
    hits = r.json()["data"]["hits"]
    rows = []
    for h in hits:
        demo = h.get("demographic") or {}
        diags = h.get("diagnoses") or [{}]
        d0 = diags[0] if diags else {}
        age_days = d0.get("age_at_diagnosis")
        age_years = age_days / 365.25 if age_days is not None else demo.get("age_at_index")
        treats = []
        for d in diags:
            for tr in (d.get("treatments") or []):
                if tr.get("therapeutic_agents"):
                    treats.append(str(tr["therapeutic_agents"]))
        days_death = demo.get("days_to_death")
        days_fu = d0.get("days_to_last_follow_up")
        vital = demo.get("vital_status", "")
        os_event = 1 if str(vital).lower() == "dead" else (0 if str(vital).lower() == "alive" else np.nan)
        os_days = days_death if os_event == 1 and days_death is not None else days_fu
        rows.append({
            "case_id": h.get("case_id"),
            "submitter_id": h.get("submitter_id"),
            "gender": demo.get("gender"),
            "race": demo.get("race"),
            "age_years": age_years,
            "iss_stage": d0.get("iss_stage"),
            "primary_diagnosis": d0.get("primary_diagnosis"),
            "vital_status": vital,
            "os_event": os_event,
            "os_days": os_days,
            "days_to_death": days_death,
            "days_to_last_follow_up": days_fu,
            "days_to_recurrence": d0.get("days_to_recurrence"),
            "treatments": ";".join(sorted(set(treats))),
        })
    df = pd.DataFrame(rows)
    df.to_csv(out_p, sep="\t", index=False)
    print(f"  [OK] Clinical saved: {df.shape}, non-null age={df['age_years'].notna().sum()}, ISS={df['iss_stage'].notna().sum()}, OS={df['os_days'].notna().sum()}")


def stream_gdc_batch(file_ids: list[str], retries: int = 3) -> bytes:
    for attempt in range(1, retries + 1):
        try:
            r = SESSION.post(
                "https://api.gdc.cancer.gov/data",
                json={"ids": file_ids},
                timeout=300,
            )
            if r.ok and len(r.content) > 100:
                return r.content
            print(f"    Retry {attempt}: HTTP {r.status_code}")
        except Exception as e:
            print(f"    Retry {attempt} err: {e}")
        time.sleep(3 * attempt)
    raise RuntimeError(f"Failed GDC batch of {len(file_ids)} files")


def download_and_merge_mafs():
    out_pq = OUT_DIR / "MMRF_CoMMpass_somatic_maf.parquet"
    out_man = OUT_DIR / "MMRF_CoMMpass_maf_manifest.tsv"
    if out_pq.exists() and out_pq.stat().st_size > 1_000_000:
        print(f"  [CACHED] {out_pq.name} ({out_pq.stat().st_size/1e6:.1f} MB)")
        return
    hits = fetch_gdc_file_manifest("Masked Somatic Mutation")
    cmap = extract_case_map(hits)
    pd.DataFrame([cmap[h["file_id"]] for h in hits]).to_csv(out_man, sep="\t", index=False)
    print(f"  Downloading {len(hits)} open WXS MAF files in batches...")

    keep_cols = [
        "Hugo_Symbol", "Chromosome", "Start_Position", "End_Position",
        "Variant_Classification", "Variant_Type", "Reference_Allele",
        "Tumor_Seq_Allele2", "HGVSp_Short", "t_depth", "t_ref_count",
        "t_alt_count", "n_depth", "CONTEXT", "FILTER", "IMPACT", "COSMIC",
    ]
    all_dfs = []
    fids = [h["file_id"] for h in hits]
    batch_size = 200
    for i in range(0, len(fids), batch_size):
        batch = fids[i:i + batch_size]
        raw = stream_gdc_batch(batch)
        with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tf:
            for m in tf.getmembers():
                if not m.isfile() or not m.name.endswith(".maf.gz"):
                    continue
                fname = Path(m.name).name
                fid = Path(m.name).parts[0] if len(Path(m.name).parts) > 1 else fname
                meta = cmap.get(fid) or cmap.get(fname) or {}
                fobj = tf.extractfile(m)
                if fobj is None:
                    continue
                with gzip.open(fobj, "rt", encoding="utf-8", errors="replace") as gz:
                    try:
                        df = pd.read_csv(gz, sep="\t", comment="#", low_memory=False)
                    except Exception:
                        continue
                avail = [c for c in keep_cols if c in df.columns]
                sub = df[avail].copy()
                sub["file_id"] = meta.get("file_id", fid)
                sub["submitter_id"] = meta.get("submitter_id", "")
                sub["sample_submitter_id"] = meta.get("sample_submitter_id", "")
                sub["sample_type"] = meta.get("sample_type", "")
                all_dfs.append(sub)
        print(f"    MAF progress: {min(i+batch_size, len(fids))}/{len(fids)} files ({len(all_dfs)} parsed)")

    merged = pd.concat(all_dfs, ignore_index=True)
    for col in merged.select_dtypes(include=["object"]).columns:
        merged[col] = merged[col].astype(str)
    merged.to_parquet(out_pq, index=False)
    print(f"  [OK] Merged MAF saved: {merged.shape} ({out_pq.stat().st_size/1e6:.1f} MB), cols={list(merged.columns)}")


def download_and_merge_cnv():
    out_pq = OUT_DIR / "MMRF_CoMMpass_wgs_cnv_segments.parquet"
    out_man = OUT_DIR / "MMRF_CoMMpass_cnv_manifest.tsv"
    if out_pq.exists() and out_pq.stat().st_size > 1_000_000:
        print(f"  [CACHED] {out_pq.name} ({out_pq.stat().st_size/1e6:.1f} MB)")
        return
    hits = fetch_gdc_file_manifest("Copy Number Segment")
    cmap = extract_case_map(hits)
    pd.DataFrame([cmap[h["file_id"]] for h in hits]).to_csv(out_man, sep="\t", index=False)
    print(f"  Downloading {len(hits)} open WGS CNV segment files in batches...")

    all_dfs = []
    fids = [h["file_id"] for h in hits]
    batch_size = 200
    for i in range(0, len(fids), batch_size):
        batch = fids[i:i + batch_size]
        raw = stream_gdc_batch(batch)
        with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tf:
            for m in tf.getmembers():
                if not m.isfile() or not m.name.endswith(".txt"):
                    continue
                fname = Path(m.name).name
                fid = Path(m.name).parts[0] if len(Path(m.name).parts) > 1 else fname
                meta = cmap.get(fid) or cmap.get(fname) or {}
                fobj = tf.extractfile(m)
                if fobj is None:
                    continue
                try:
                    df = pd.read_csv(fobj, sep="\t", low_memory=False)
                except Exception:
                    continue
                df["file_id"] = meta.get("file_id", fid)
                df["submitter_id"] = meta.get("submitter_id", "")
                df["sample_submitter_id"] = meta.get("sample_submitter_id", "")
                df["sample_type"] = meta.get("sample_type", "")
                all_dfs.append(df)
        print(f"    CNV progress: {min(i+batch_size, len(fids))}/{len(fids)} files ({len(all_dfs)} parsed)")

    merged = pd.concat(all_dfs, ignore_index=True)
    for col in merged.select_dtypes(include=["object"]).columns:
        merged[col] = merged[col].astype(str)
    merged.to_parquet(out_pq, index=False)
    print(f"  [OK] Merged WGS CNV saved: {merged.shape} ({out_pq.stat().st_size/1e6:.1f} MB), cols={list(merged.columns)}")


def download_and_merge_rnaseq():
    out_tpm = OUT_DIR / "MMRF_CoMMpass_rnaseq_tpm.parquet"
    out_cnt = OUT_DIR / "MMRF_CoMMpass_rnaseq_counts.parquet"
    out_man = OUT_DIR / "MMRF_CoMMpass_rnaseq_manifest.tsv"
    if out_tpm.exists() and out_tpm.stat().st_size > 5_000_000:
        print(f"  [CACHED] {out_tpm.name} ({out_tpm.stat().st_size/1e6:.1f} MB)")
        return
    hits = fetch_gdc_file_manifest("Gene Expression Quantification")
    cmap = extract_case_map(hits)
    pd.DataFrame([cmap[h["file_id"]] for h in hits]).to_csv(out_man, sep="\t", index=False)
    print(f"  Downloading {len(hits)} open STAR RNA-seq files in batches (streaming to TPM/counts matrices)...")

    fids = [h["file_id"] for h in hits]
    batch_size = 60
    gene_info = None
    tpm_dict = {}
    cnt_dict = {}

    for i in range(0, len(fids), batch_size):
        batch = fids[i:i + batch_size]
        raw = stream_gdc_batch(batch)
        with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tf:
            for m in tf.getmembers():
                if not m.isfile() or not m.name.endswith(".tsv"):
                    continue
                fname = Path(m.name).name
                fid = Path(m.name).parts[0] if len(Path(m.name).parts) > 1 else fname
                meta = cmap.get(fid) or cmap.get(fname) or {}
                fobj = tf.extractfile(m)
                if fobj is None:
                    continue
                df = pd.read_csv(fobj, sep="\t", comment="#", usecols=["gene_id", "gene_name", "gene_type", "unstranded", "tpm_unstranded"])
                df = df[~df["gene_id"].str.startswith("N_")]
                if gene_info is None:
                    gene_info = df[["gene_id", "gene_name", "gene_type"]].reset_index(drop=True)
                sample_key = meta.get("sample_submitter_id") or meta.get("submitter_id") or fid
                if sample_key in tpm_dict:
                    sample_key = f"{sample_key}__{fid[:8]}"
                tpm_dict[sample_key] = df["tpm_unstranded"].values.astype(np.float32)
                cnt_dict[sample_key] = df["unstranded"].values.astype(np.int32)
        print(f"    RNA-seq progress: {min(i+batch_size, len(fids))}/{len(fids)} files ({len(tpm_dict)} parsed)")

    # Aggregate protein-coding & expressed genes by unique gene_name (sum duplicate Ensembl IDs if rare)
    tpm_df = pd.DataFrame(tpm_dict, index=gene_info["gene_name"].values)
    tpm_df = tpm_df.groupby(level=0).mean()
    tpm_df.index.name = "gene_name"
    tpm_df.to_parquet(out_tpm)

    cnt_df = pd.DataFrame(cnt_dict, index=gene_info["gene_name"].values)
    cnt_df = cnt_df.groupby(level=0).sum()
    cnt_df.index.name = "gene_name"
    cnt_df.to_parquet(out_cnt)
    gene_info.to_csv(OUT_DIR / "MMRF_CoMMpass_gene_annotation.tsv", sep="\t", index=False)
    print(f"  [OK] RNA-seq saved: TPM={tpm_df.shape} ({out_tpm.stat().st_size/1e6:.1f} MB), counts={cnt_df.shape}")


if __name__ == "__main__":
    print("=== [01b] ACQUIRING OPEN-ACCESS MMRF-COMMPASS FROM NCI GDC ===")
    download_clinical()
    download_and_merge_mafs()
    download_and_merge_cnv()
    download_and_merge_rnaseq()
    print("=== [01b] DONE ===")
