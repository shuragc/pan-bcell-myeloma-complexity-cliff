"""
Script 01e (v3 - 4-thread parallel resilient GDC downloader into D:\\omics_data_repos\\MMRF_CoMMpass):
Preserves ALL existing shards on disk and downloads remaining:
  1. WXS MAF files -> MMRF_CoMMpass_somatic_maf.tsv.gz (1,091 files)
  2. WGS CNV segment files -> MMRF_CoMMpass_wgs_cnv_segments.tsv.gz (1,010 files)
  3. STAR RNA-seq files -> MMRF_CoMMpass_rnaseq_tpm.pkl & counts.pkl (859 files)
"""
import os, sys, io, json, time, tarfile, gzip
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import requests
import pandas as pd
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import OMICS_REPOS

OUT_DIR = OMICS_REPOS / "MMRF_CoMMpass"
OUT_DIR.mkdir(parents=True, exist_ok=True)
SHARDS_DIR = OUT_DIR / "_shards"
SHARDS_DIR.mkdir(parents=True, exist_ok=True)


def make_session():
    s = requests.Session()
    s.headers.update({"User-Agent": "Antigravity-Science-Pipeline/3.0"})
    return s


def fetch_manifest(data_type: str) -> list[dict]:
    s = make_session()
    filt = {
        "op": "and",
        "content": [
            {"op": "in", "content": {"field": "cases.project.project_id", "value": ["MMRF-COMMPASS"]}},
            {"op": "in", "content": {"field": "access", "value": ["open"]}},
            {"op": "in", "content": {"field": "data_type", "value": [data_type]}},
        ],
    }
    fields = ",".join([
        "file_id", "file_name", "file_size", "data_type",
        "cases.case_id", "cases.submitter_id",
        "cases.samples.submitter_id", "cases.samples.sample_type",
    ])
    r = s.get("https://api.gdc.cancer.gov/files",
              params={"filters": json.dumps(filt), "fields": fields, "size": 3000}, timeout=(15, 45))
    r.raise_for_status()
    return r.json()["data"]["hits"]


def build_cmap(hits):
    cmap = {}
    for h in hits:
        fid, fn = h["file_id"], h["file_name"]
        cid = csub = ssub = stype = ""
        if h.get("cases"):
            c = h["cases"][0]
            cid, csub = c.get("case_id", ""), c.get("submitter_id", "")
            if c.get("samples"):
                s = c["samples"][0]
                ssub, stype = s.get("submitter_id", ""), s.get("sample_type", "")
        meta = {"file_id": fid, "file_name": fn, "case_id": cid, "submitter_id": csub,
                "sample_submitter_id": ssub, "sample_type": stype}
        cmap[fid] = meta
        cmap[fn] = meta
    return cmap


def post_gdc_resilient(fids: list[str], timeout_read: int = 60) -> list[tuple[list[str], bytes]]:
    s = make_session()
    for att in range(1, 3):
        try:
            r = s.post("https://api.gdc.cancer.gov/data", json={"ids": fids}, timeout=(15, timeout_read))
            if r.ok and len(r.content) > 100:
                return [(fids, r.content)]
            print(f"    [GDC HTTP {r.status_code}] n={len(fids)} att={att}", flush=True)
        except Exception as e:
            print(f"    [GDC ERR] n={len(fids)} att={att}: {str(e)[:80]}", flush=True)
        time.sleep(1.5 * att)
    if len(fids) > 1:
        mid = len(fids) // 2
        return post_gdc_resilient(fids[:mid], timeout_read) + post_gdc_resilient(fids[mid:], timeout_read)
    print(f"    [SKIP SINGLE FAILED FILE] {fids[0]}", flush=True)
    return []


def iter_gdc_members(fids: list[str], raw: bytes, suffix: str):
    if len(fids) == 1:
        yield fids[0], fids[0], io.BytesIO(raw)
        return
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tf:
        for m in tf.getmembers():
            if not m.isfile() or not m.name.endswith(suffix):
                continue
            fn = Path(m.name).name
            fid = Path(m.name).parts[0] if len(Path(m.name).parts) > 1 else fn
            fobj = tf.extractfile(m)
            if fobj:
                yield fid, fn, io.BytesIO(fobj.read())


def download_mafs():
    out_gz = OUT_DIR / "MMRF_CoMMpass_somatic_maf.tsv.gz"
    if out_gz.exists() and out_gz.stat().st_size > 2_000_000:
        print(f"[CACHED] {out_gz.name}", flush=True)
        return
    hits = fetch_manifest("Masked Somatic Mutation")
    cmap = build_cmap(hits)
    pd.DataFrame([cmap[h["file_id"]] for h in hits]).to_csv(OUT_DIR / "MMRF_CoMMpass_maf_manifest.tsv", sep="\t", index=False)
    keep_cols = [
        "Hugo_Symbol", "Chromosome", "Start_Position", "End_Position",
        "Variant_Classification", "Variant_Type", "Reference_Allele",
        "Tumor_Seq_Allele2", "HGVSp_Short", "t_depth", "t_ref_count",
        "t_alt_count", "n_depth", "CONTEXT", "FILTER", "IMPACT",
    ]
    done_fids = set()
    existing_shards = sorted(SHARDS_DIR.glob("maf_shard_*.tsv.gz"))
    for sp in existing_shards:
        try:
            d = pd.read_csv(sp, sep="\t", usecols=["file_id"])
            done_fids.update(d["file_id"].dropna().unique())
        except Exception:
            pass
    rem_fids = [h["file_id"] for h in hits if h["file_id"] not in done_fids]
    print(f"[MAF] Total={len(hits)}, cached={len(done_fids)}, remaining={len(rem_fids)}", flush=True)

    bs = 35
    batches = [(len(existing_shards) + k, rem_fids[i:i+bs]) for k, i in enumerate(range(0, len(rem_fids), bs))]

    def work_maf(idx, batch):
        sp = SHARDS_DIR / f"maf_shard_{idx:03d}.tsv.gz"
        t0 = time.time()
        dfs = []
        for sub_fids, raw in post_gdc_resilient(batch, timeout_read=60):
            for fid, fn, bio in iter_gdc_members(sub_fids, raw, ".maf.gz"):
                meta = cmap.get(fid) or cmap.get(fn) or {}
                try:
                    with gzip.open(bio, "rt", encoding="utf-8", errors="replace") as gz:
                        df = pd.read_csv(gz, sep="\t", comment="#", low_memory=False)
                except Exception:
                    continue
                avail = [c for c in keep_cols if c in df.columns]
                sub = df[avail].copy()
                sub["file_id"] = meta.get("file_id", fid)
                sub["submitter_id"] = meta.get("submitter_id", "")
                sub["sample_submitter_id"] = meta.get("sample_submitter_id", "")
                sub["sample_type"] = meta.get("sample_type", "")
                dfs.append(sub)
        if dfs:
            cat = pd.concat(dfs, ignore_index=True)
            cat.to_csv(sp, sep="\t", index=False, compression="gzip")
            return f"  MAF {sp.name}: {len(dfs)} files, {len(cat)} rows in {time.time()-t0:.1f}s"
        return f"  MAF {sp.name}: EMPTY"

    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(work_maf, idx, b) for idx, b in batches]
        for f in as_completed(futs):
            print(f.result(), flush=True)

    all_shards = sorted(SHARDS_DIR.glob("maf_shard_*.tsv.gz"))
    full = pd.concat([pd.read_csv(p, sep="\t", low_memory=False) for p in all_shards], ignore_index=True)
    full.to_csv(out_gz, sep="\t", index=False, compression="gzip")
    print(f"[OK] Saved {out_gz.name}: {full.shape} ({out_gz.stat().st_size/1e6:.1f} MB)", flush=True)


def download_cnv():
    out_gz = OUT_DIR / "MMRF_CoMMpass_wgs_cnv_segments.tsv.gz"
    if out_gz.exists() and out_gz.stat().st_size > 2_000_000:
        print(f"[CACHED] {out_gz.name}", flush=True)
        return
    hits = fetch_manifest("Copy Number Segment")
    cmap = build_cmap(hits)
    pd.DataFrame([cmap[h["file_id"]] for h in hits]).to_csv(OUT_DIR / "MMRF_CoMMpass_cnv_manifest.tsv", sep="\t", index=False)

    done_fids = set()
    existing_shards = sorted(SHARDS_DIR.glob("cnv_shard_*.tsv.gz"))
    for sp in existing_shards:
        try:
            d = pd.read_csv(sp, sep="\t", usecols=["file_id"])
            done_fids.update(d["file_id"].dropna().unique())
        except Exception:
            pass
    rem_fids = [h["file_id"] for h in hits if h["file_id"] not in done_fids]
    print(f"[CNV] Total={len(hits)}, cached={len(done_fids)}, remaining={len(rem_fids)}", flush=True)

    bs = 40
    batches = [(len(existing_shards) + k, rem_fids[i:i+bs]) for k, i in enumerate(range(0, len(rem_fids), bs))]

    def work_cnv(idx, batch):
        sp = SHARDS_DIR / f"cnv_shard_{idx:03d}.tsv.gz"
        t0 = time.time()
        dfs = []
        for sub_fids, raw in post_gdc_resilient(batch, timeout_read=60):
            for fid, fn, bio in iter_gdc_members(sub_fids, raw, ".txt"):
                meta = cmap.get(fid) or cmap.get(fn) or {}
                try:
                    df = pd.read_csv(bio, sep="\t", low_memory=False)
                except Exception:
                    continue
                df["file_id"] = meta.get("file_id", fid)
                df["submitter_id"] = meta.get("submitter_id", "")
                df["sample_submitter_id"] = meta.get("sample_submitter_id", "")
                df["sample_type"] = meta.get("sample_type", "")
                dfs.append(df)
        if dfs:
            cat = pd.concat(dfs, ignore_index=True)
            cat.to_csv(sp, sep="\t", index=False, compression="gzip")
            return f"  CNV {sp.name}: {len(dfs)} files, {len(cat)} rows in {time.time()-t0:.1f}s"
        return f"  CNV {sp.name}: EMPTY"

    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(work_cnv, idx, b) for idx, b in batches]
        for f in as_completed(futs):
            print(f.result(), flush=True)

    all_shards = sorted(SHARDS_DIR.glob("cnv_shard_*.tsv.gz"))
    full = pd.concat([pd.read_csv(p, sep="\t", low_memory=False) for p in all_shards], ignore_index=True)
    full.to_csv(out_gz, sep="\t", index=False, compression="gzip")
    print(f"[OK] Saved {out_gz.name}: {full.shape} ({out_gz.stat().st_size/1e6:.1f} MB)", flush=True)


def download_rnaseq():
    out_tpm = OUT_DIR / "MMRF_CoMMpass_rnaseq_tpm.pkl"
    out_cnt = OUT_DIR / "MMRF_CoMMpass_rnaseq_counts.pkl"
    if out_tpm.exists() and out_tpm.stat().st_size > 10_000_000:
        print(f"[CACHED] {out_tpm.name}", flush=True)
        return
    hits = fetch_manifest("Gene Expression Quantification")
    cmap = build_cmap(hits)
    pd.DataFrame([cmap[h["file_id"]] for h in hits]).to_csv(OUT_DIR / "MMRF_CoMMpass_rnaseq_manifest.tsv", sep="\t", index=False)

    fids = [h["file_id"] for h in hits]
    bs = 25
    batches = [(bi, fids[i:i+bs]) for bi, i in enumerate(range(0, len(fids), bs))]
    print(f"[RNA] Fetching {len(fids)} STAR RNA-seq files in {len(batches)} batches (4 threads)...", flush=True)

    def work_rna(bi, batch):
        sp_t = SHARDS_DIR / f"rna_tpm_{bi:03d}.pkl"
        sp_c = SHARDS_DIR / f"rna_cnt_{bi:03d}.pkl"
        if sp_t.exists() and sp_c.exists() and sp_t.stat().st_size > 10000:
            return f"  RNA shard {bi:03d} cached"
        t0 = time.time()
        td, cd = {}, {}
        gnames = None
        for sub_fids, raw in post_gdc_resilient(batch, timeout_read=90):
            for fid, fn, bio in iter_gdc_members(sub_fids, raw, ".tsv"):
                meta = cmap.get(fid) or cmap.get(fn) or {}
                try:
                    df = pd.read_csv(bio, sep="\t", comment="#", usecols=["gene_id", "gene_name", "unstranded", "tpm_unstranded"])
                except Exception:
                    continue
                df = df[~df["gene_id"].str.startswith("N_")]
                if gnames is None:
                    gnames = df["gene_name"].values
                skey = meta.get("sample_submitter_id") or meta.get("submitter_id") or fid
                if skey in td:
                    skey = f"{skey}__{fid[:8]}"
                td[skey] = df["tpm_unstranded"].values.astype(np.float32)
                cd[skey] = df["unstranded"].values.astype(np.int32)
        if td:
            pd.DataFrame(td, index=gnames).groupby(level=0).mean().to_pickle(sp_t)
            pd.DataFrame(cd, index=gnames).groupby(level=0).sum().to_pickle(sp_c)
            return f"  RNA shard {bi:03d} done: {len(td)} samples in {time.time()-t0:.1f}s"
        return f"  RNA shard {bi:03d}: EMPTY"

    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(work_rna, bi, b) for bi, b in batches]
        for f in as_completed(futs):
            print(f.result(), flush=True)

    tpm_shards = sorted(SHARDS_DIR.glob("rna_tpm_*.pkl"))
    cnt_shards = sorted(SHARDS_DIR.glob("rna_cnt_*.pkl"))
    full_t = pd.concat([pd.read_pickle(p) for p in tpm_shards], axis=1)
    full_c = pd.concat([pd.read_pickle(p) for p in cnt_shards], axis=1)
    full_t.to_pickle(out_tpm)
    full_c.to_pickle(out_cnt)
    print(f"[OK] Saved RNA-seq: TPM={full_t.shape}, counts={full_c.shape}", flush=True)


if __name__ == "__main__":
    print(f"Target OMICS_REPOS = {OMICS_REPOS}", flush=True)
    download_mafs()
    download_cnv()
    download_rnaseq()
    print("=== [01e-v3] GDC MMRF-COMMPASS COMPLETE ===", flush=True)
