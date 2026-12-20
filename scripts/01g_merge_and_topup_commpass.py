"""
Script 01g: Zero-redundancy merger & polite 2-thread top-up for MMRF-CoMMpass on D:\\omics_data_repos:
  1. Merges existing _shards/cnv_shard_*.tsv.gz + 测序数据/wgs_cnv/* (zero re-download!)
     and fetches ONLY any missing WGS CNV files -> MMRF_CoMMpass_wgs_cnv_segments.tsv.gz.
  2. Ingests existing 测序数据/rnaseq/*.tsv first and politely downloads ONLY missing
     unique baseline primary RNA-seq files -> MMRF_CoMMpass_rnaseq_tpm.pkl & counts.pkl.
"""
import os, sys, io, json, time, tarfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import requests
import pandas as pd
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import OMICS_REPOS

OUT_DIR = OMICS_REPOS / "MMRF_CoMMpass"
SHARDS_DIR = OUT_DIR / "_shards"
SHARDS_DIR.mkdir(parents=True, exist_ok=True)


def make_session():
    s = requests.Session()
    s.headers.update({"User-Agent": "Antigravity-Science-Pipeline/3.1"})
    return s


def post_gdc_polite(fids: list[str], timeout_read: int = 75) -> list[tuple[list[str], bytes]]:
    s = make_session()
    for att in range(1, 3):
        try:
            r = s.post("https://api.gdc.cancer.gov/data", json={"ids": fids}, timeout=(15, timeout_read))
            if r.ok and len(r.content) > 100:
                return [(fids, r.content)]
            print(f"    [GDC HTTP {r.status_code}] n={len(fids)} att={att}", flush=True)
        except Exception as e:
            print(f"    [GDC ERR] n={len(fids)} att={att}: {str(e)[:80]}", flush=True)
        time.sleep(2 * att)
    if len(fids) > 1:
        mid = len(fids) // 2
        return post_gdc_polite(fids[:mid], timeout_read) + post_gdc_polite(fids[mid:], timeout_read)
    print(f"    [SKIP FAILED] {fids[0]}", flush=True)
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


def finish_cnv():
    out_gz = OUT_DIR / "MMRF_CoMMpass_wgs_cnv_segments.tsv.gz"
    if out_gz.exists() and out_gz.stat().st_size > 2_000_000:
        print(f"[CACHED] {out_gz.name}", flush=True)
        return
    man = pd.read_csv(OUT_DIR / "MMRF_CoMMpass_cnv_manifest.tsv", sep="\t")
    cmap = {r["file_id"]: r.to_dict() for _, r in man.iterrows()}
    cmap.update({r["file_name"]: r.to_dict() for _, r in man.iterrows()})

    dfs_by_fid = {}
    # 1. Read existing _shards/cnv_shard_*.tsv.gz
    for sp in sorted(SHARDS_DIR.glob("cnv_shard_*.tsv.gz")):
        try:
            d = pd.read_csv(sp, sep="\t", low_memory=False)
            for fid, g in d.groupby("file_id"):
                if fid not in dfs_by_fid:
                    dfs_by_fid[fid] = g
        except Exception:
            pass
    print(f"[CNV] Loaded from _shards: {len(dfs_by_fid)} unique files", flush=True)

    # 2. Read existing 测序数据/wgs_cnv/* (sibling downloaded!)
    sib_dir = OUT_DIR / "测序数据" / "wgs_cnv"
    if sib_dir.exists():
        added_sib = 0
        for fp in sib_dir.iterdir():
            if not fp.is_file() or fp.name.endswith(".part") or fp.stat().st_size < 100:
                continue
            fid = fp.stem.split(".")[0]
            meta = cmap.get(fid) or cmap.get(fp.name)
            if not meta:
                continue
            rfid = meta["file_id"]
            if rfid in dfs_by_fid:
                continue
            try:
                d = pd.read_csv(fp, sep="\t", low_memory=False)
                d["file_id"] = rfid
                d["submitter_id"] = meta["submitter_id"]
                d["sample_submitter_id"] = meta["sample_submitter_id"]
                d["sample_type"] = meta["sample_type"]
                dfs_by_fid[rfid] = d
                added_sib += 1
            except Exception:
                pass
        print(f"[CNV] Added from local 测序数据/wgs_cnv: +{added_sib} -> total {len(dfs_by_fid)} / {len(man)}", flush=True)

    # 3. Fetch ONLY any remaining missing WGS CNV files (2 polite threads)
    rem = [fid for fid in man["file_id"] if fid not in dfs_by_fid]
    print(f"[CNV] Remaining missing to download: {len(rem)}", flush=True)
    if rem:
        bs = 35
        batches = [rem[i:i+bs] for i in range(0, len(rem), bs)]
        def work(b):
            out = {}
            for sfids, raw in post_gdc_polite(b, timeout_read=60):
                for fid, fn, bio in iter_gdc_members(sfids, raw, ".txt"):
                    meta = cmap.get(fid) or cmap.get(fn)
                    if not meta:
                        continue
                    try:
                        d = pd.read_csv(bio, sep="\t", low_memory=False)
                        d["file_id"] = meta["file_id"]
                        d["submitter_id"] = meta["submitter_id"]
                        d["sample_submitter_id"] = meta["sample_submitter_id"]
                        d["sample_type"] = meta["sample_type"]
                        out[meta["file_id"]] = d
                    except Exception:
                        pass
            return out
        with ThreadPoolExecutor(max_workers=2) as ex:
            for fut in as_completed([ex.submit(work, b) for b in batches]):
                res = fut.result()
                dfs_by_fid.update(res)
                print(f"  [CNV top-up] +{len(res)} -> total {len(dfs_by_fid)}/{len(man)}", flush=True)

    full = pd.concat(list(dfs_by_fid.values()), ignore_index=True)
    full.to_csv(out_gz, sep="\t", index=False, compression="gzip")
    print(f"[OK] Saved {out_gz.name}: {full.shape} across {len(dfs_by_fid)} files ({out_gz.stat().st_size/1e6:.1f} MB)", flush=True)


def finish_rnaseq():
    out_tpm = OUT_DIR / "MMRF_CoMMpass_rnaseq_tpm.pkl"
    out_cnt = OUT_DIR / "MMRF_CoMMpass_rnaseq_counts.pkl"
    if out_tpm.exists() and out_tpm.stat().st_size > 10_000_000:
        print(f"[CACHED] {out_tpm.name}", flush=True)
        return

    # Fetch / load RNA-seq manifest
    man_p = OUT_DIR / "MMRF_CoMMpass_rnaseq_manifest.tsv"
    if not man_p.exists():
        s = make_session()
        filt = {
            "op": "and",
            "content": [
                {"op": "in", "content": {"field": "cases.project.project_id", "value": ["MMRF-COMMPASS"]}},
                {"op": "in", "content": {"field": "access", "value": ["open"]}},
                {"op": "in", "content": {"field": "data_type", "value": ["Gene Expression Quantification"]}},
            ],
        }
        fields = "file_id,file_name,file_size,cases.case_id,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type"
        r = s.get("https://api.gdc.cancer.gov/files", params={"filters": json.dumps(filt), "fields": fields, "size": 2000}, timeout=(15, 45))
        r.raise_for_status()
        rows = []
        for h in r.json()["data"]["hits"]:
            c = (h.get("cases") or [{}])[0]
            sm = (c.get("samples") or [{}])[0]
            rows.append({
                "file_id": h["file_id"], "file_name": h["file_name"],
                "case_id": c.get("case_id", ""), "submitter_id": c.get("submitter_id", ""),
                "sample_submitter_id": sm.get("submitter_id", ""), "sample_type": sm.get("sample_type", ""),
            })
        man = pd.DataFrame(rows)
        man.to_csv(man_p, sep="\t", index=False)
    else:
        man = pd.read_csv(man_p, sep="\t")

    # Deduplicate manifest to 1 PRIMARY BASELINE RNA-seq file per unique patient! (~760 patients instead of 859)
    man["is_base"] = man["sample_submitter_id"].astype(str).str.contains("_1_BM|_1_PB|Primary", case=False, na=False)
    man_base = (
        man.sort_values(["submitter_id", "is_base", "sample_submitter_id"], ascending=[True, False, True])
        .drop_duplicates("submitter_id")
        .copy()
    )
    print(f"[RNA] Unique baseline patients in CoMMpass RNA-seq: {len(man_base)} (from {len(man)} total files)", flush=True)
    cmap = {r["file_id"]: r.to_dict() for _, r in man_base.iterrows()}
    cmap.update({r["file_name"]: r.to_dict() for _, r in man_base.iterrows()})

    tpm_dict, cnt_dict = {}, {}
    done_fids = set()
    gnames = None

    # 1. Load any already-saved rna_tpm shards
    for sp_t in sorted(SHARDS_DIR.glob("rna_base_tpm_*.pkl")):
        sp_c = SHARDS_DIR / sp_t.name.replace("tpm", "cnt")
        if sp_c.exists():
            dt = pd.read_pickle(sp_t); dc = pd.read_pickle(sp_c)
            if gnames is None: gnames = dt.index.values
            for c in dt.columns:
                tpm_dict[c] = dt[c].values
                cnt_dict[c] = dc[c].values
    # 2. Ingest ALL already-downloaded local 测序数据/rnaseq/*.tsv!
    sib_rna = OUT_DIR / "测序数据" / "rnaseq"
    if sib_rna.exists():
        n_sib = 0
        for fp in sib_rna.glob("*.tsv"):
            if fp.stat().st_size < 100_000:
                continue
            fid = fp.stem
            meta = cmap.get(fid)
            if not meta:
                continue
            skey = meta["sample_submitter_id"] or meta["submitter_id"]
            if skey in tpm_dict:
                done_fids.add(fid)
                continue
            try:
                df = pd.read_csv(fp, sep="\t", comment="#", usecols=["gene_id", "gene_name", "unstranded", "tpm_unstranded"])
                df = df[~df["gene_id"].str.startswith("N_")]
                df_g = df.groupby("gene_name", as_index=True).agg({"tpm_unstranded": "mean", "unstranded": "sum"})
                if gnames is None:
                    gnames = df_g.index.values
                else:
                    df_g = df_g.reindex(gnames)
                tpm_dict[skey] = df_g["tpm_unstranded"].values.astype(np.float32)
                cnt_dict[skey] = df_g["unstranded"].values.astype(np.int32)
                done_fids.add(fid)
                n_sib += 1
            except Exception:
                pass
        print(f"[RNA] Ingested from local 测序数据/rnaseq: {n_sib} baseline samples", flush=True)

    # Mark already-covered sample keys from shards
    covered_skeys = set(tpm_dict.keys())
    rem_rows = man_base[(~man_base["file_id"].isin(done_fids)) & (~man_base["sample_submitter_id"].isin(covered_skeys))]
    rem_fids = rem_rows["file_id"].tolist()
    print(f"[RNA] Remaining unique baseline RNA-seq to download: {len(rem_fids)} / {len(man_base)}", flush=True)

    bs = 20
    batches = [(k, rem_fids[i:i+bs]) for k, i in enumerate(range(0, len(rem_fids), bs))]

    def work_rna(k, b):
        t0 = time.time()
        td, cd = {}, {}
        local_g = None
        for sfids, raw in post_gdc_polite(b, timeout_read=90):
            for fid, fn, bio in iter_gdc_members(sfids, raw, ".tsv"):
                meta = cmap.get(fid) or cmap.get(fn)
                if not meta:
                    continue
                try:
                    df = pd.read_csv(bio, sep="\t", comment="#", usecols=["gene_id", "gene_name", "unstranded", "tpm_unstranded"])
                    df = df[~df["gene_id"].str.startswith("N_")]
                    df_g = df.groupby("gene_name", as_index=True).agg({"tpm_unstranded": "mean", "unstranded": "sum"})
                    if local_g is None:
                        local_g = df_g.index.values
                    else:
                        df_g = df_g.reindex(local_g)
                    skey = meta["sample_submitter_id"] or meta["submitter_id"]
                    td[skey] = df_g["tpm_unstranded"].values.astype(np.float32)
                    cd[skey] = df_g["unstranded"].values.astype(np.int32)
                except Exception:
                    pass
        if td:
            sp_t = SHARDS_DIR / f"rna_base_tpm_{k:03d}.pkl"
            sp_c = SHARDS_DIR / f"rna_base_cnt_{k:03d}.pkl"
            pd.DataFrame(td, index=local_g).to_pickle(sp_t)
            pd.DataFrame(cd, index=local_g).to_pickle(sp_c)
        return k, len(td), time.time() - t0, local_g, td, cd

    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(work_rna, k, b) for k, b in batches]
        for fut in as_completed(futs):
            k, n_ok, dt_s, lg, td, cd = fut.result()
            if gnames is None and lg is not None:
                gnames = lg
            if td:
                for sk, arr in td.items():
                    tpm_dict[sk] = arr
                    cnt_dict[sk] = cd[sk]
            print(f"  [RNA batch {k:02d}] +{n_ok} in {dt_s:.1f}s -> total {len(tpm_dict)}/{len(man_base)}", flush=True)

    # Save final merged matrices!
    full_t = pd.DataFrame(tpm_dict, index=gnames)
    full_c = pd.DataFrame(cnt_dict, index=gnames)
    full_t.to_pickle(out_tpm)
    full_c.to_pickle(out_cnt)
    print(f"[OK] Saved RNA-seq: TPM={full_t.shape} ({out_tpm.stat().st_size/1e6:.1f} MB), counts={full_c.shape}", flush=True)


if __name__ == "__main__":
    finish_cnv()
    finish_rnaseq()
    print("=== [01g] COMPLETE ===", flush=True)
