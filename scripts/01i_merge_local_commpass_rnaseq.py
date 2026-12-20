"""
Script 01i: Local-first zero-redundancy merger for MMRF-CoMMpass baseline STAR RNA-seq.
Combines:
  1. Existing _shards/rna_base_tpm_*.pkl & cnt_*.pkl
  2. All complete *.tsv files in D:\\omics_data_repos\\MMRF_CoMMpass\\测序数据\\rnaseq
  3. Optionally tops up any still-missing baseline patients via polite single-thread GDC API.
Saves MMRF_CoMMpass_rnaseq_tpm.pkl and MMRF_CoMMpass_rnaseq_counts.pkl.
"""
import os, sys, io, time, tarfile, argparse
from pathlib import Path
import requests
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import OMICS_REPOS

OUT_DIR = OMICS_REPOS / "MMRF_CoMMpass"
SHARDS_DIR = OUT_DIR / "_shards"


def post_gdc_single(fids: list[str], timeout_read: int = 90) -> list[tuple[list[str], bytes]]:
    s = requests.Session()
    s.headers.update({"User-Agent": "Antigravity-Science-Pipeline/3.2"})
    for att in range(1, 3):
        try:
            r = s.post("https://api.gdc.cancer.gov/data", json={"ids": fids}, timeout=(20, timeout_read))
            if r.ok and len(r.content) > 100:
                return [(fids, r.content)]
        except Exception as e:
            print(f"    [GDC ERR] n={len(fids)} att={att}: {str(e)[:75]}", flush=True)
        time.sleep(2 * att)
    if len(fids) > 1:
        mid = len(fids) // 2
        return post_gdc_single(fids[:mid], timeout_read) + post_gdc_single(fids[mid:], timeout_read)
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


def main(topup: bool = True):
    out_tpm = OUT_DIR / "MMRF_CoMMpass_rnaseq_tpm.pkl"
    out_cnt = OUT_DIR / "MMRF_CoMMpass_rnaseq_counts.pkl"
    man = pd.read_csv(OUT_DIR / "MMRF_CoMMpass_rnaseq_manifest.tsv", sep="\t")
    man["is_base"] = man["sample_submitter_id"].astype(str).str.contains("_1_BM|_1_PB|Primary", case=False, na=False)
    man_base = (
        man.sort_values(["submitter_id", "is_base", "sample_submitter_id"], ascending=[True, False, True])
        .drop_duplicates("submitter_id")
        .copy()
    )
    print(f"[RNA] Target unique baseline CoMMpass patients: {len(man_base)}", flush=True)
    cmap_all = {r["file_id"]: r.to_dict() for _, r in man.iterrows()}
    cmap_all.update({r["file_name"]: r.to_dict() for _, r in man.iterrows()})

    tpm_dict, cnt_dict = {}, {}
    sub_covered = {}  # submitter_id -> (skey, is_base)
    gnames = None

    def register(sub_id, skey, is_base, t_arr, c_arr):
        prev = sub_covered.get(sub_id)
        if prev is not None and (prev[1] or not is_base):
            return False
        if prev is not None and prev[0] in tpm_dict:
            del tpm_dict[prev[0]]
            del cnt_dict[prev[0]]
        tpm_dict[skey] = t_arr
        cnt_dict[skey] = c_arr
        sub_covered[sub_id] = (skey, is_base)
        return True

    # 1. Load existing _shards/rna_base_tpm_*.pkl
    n_sh = 0
    for sp_t in sorted(SHARDS_DIR.glob("rna_base_tpm_*.pkl")):
        sp_c = SHARDS_DIR / sp_t.name.replace("tpm", "cnt")
        if not sp_c.exists():
            continue
        dt = pd.read_pickle(sp_t)
        dc = pd.read_pickle(sp_c)
        if gnames is None:
            gnames = dt.index.values
        else:
            dt = dt.reindex(gnames)
            dc = dc.reindex(gnames)
        for col in dt.columns:
            parts = str(col).split("_")
            sub_id = "_".join(parts[:2]) if parts[0] == "MMRF" else str(col)
            is_b = ("_1_BM" in str(col)) or ("_1_PB" in str(col))
            if register(sub_id, str(col), is_b, dt[col].values.astype(np.float32), dc[col].values.astype(np.int32)):
                n_sh += 1
    print(f"[RNA] Loaded from _shards: {n_sh} unique patients", flush=True)

    # 2. Ingest all complete local *.tsv in 测序数据/rnaseq (ignore .part!)
    rna_dir = OUT_DIR / "测序数据" / "rnaseq"
    n_loc = 0
    if rna_dir.exists():
        tsvs = sorted(rna_dir.glob("*.tsv"))
        print(f"[RNA] Scanning {len(tsvs)} complete local TSV files...", flush=True)
        for fp in tsvs:
            if fp.stat().st_size < 100_000:
                continue
            meta = cmap_all.get(fp.stem) or cmap_all.get(fp.name)
            if not meta:
                continue
            sub_id = str(meta["submitter_id"])
            skey = str(meta["sample_submitter_id"]) if pd.notna(meta["sample_submitter_id"]) else sub_id
            is_b = ("_1_BM" in skey) or ("_1_PB" in skey) or ("Primary" in str(meta.get("sample_type", "")))
            prev = sub_covered.get(sub_id)
            if prev is not None and (prev[1] or not is_b):
                continue
            try:
                df = pd.read_csv(fp, sep="\t", comment="#", usecols=["gene_id", "gene_name", "unstranded", "tpm_unstranded"])
                df = df[~df["gene_id"].str.startswith("N_")]
                df_g = df.groupby("gene_name", as_index=True).agg({"tpm_unstranded": "mean", "unstranded": "sum"})
                if gnames is None:
                    gnames = df_g.index.values
                else:
                    df_g = df_g.reindex(gnames)
                if register(sub_id, skey, is_b, df_g["tpm_unstranded"].values.astype(np.float32), df_g["unstranded"].values.astype(np.int32)):
                    n_loc += 1
            except Exception:
                pass
    print(f"[RNA] Added from local 测序数据/rnaseq: +{n_loc} -> total {len(sub_covered)} / {len(man_base)} unique patients", flush=True)

    # 3. Optional polite top-up for any remaining missing baseline patients
    rem = man_base[~man_base["submitter_id"].isin(sub_covered.keys())]
    print(f"[RNA] Remaining missing baseline patients: {len(rem)}", flush=True)
    if topup and len(rem) > 0:
        fids = rem["file_id"].tolist()
        bs = 20
        for k, i in enumerate(range(0, len(fids), bs)):
            b = fids[i:i+bs]
            t0 = time.time()
            n_ok = 0
            for sfids, raw in post_gdc_single(b, timeout_read=90):
                for fid, fn, bio in iter_gdc_members(sfids, raw, ".tsv"):
                    meta = cmap_all.get(fid) or cmap_all.get(fn)
                    if not meta:
                        continue
                    try:
                        df = pd.read_csv(bio, sep="\t", comment="#", usecols=["gene_id", "gene_name", "unstranded", "tpm_unstranded"])
                        df = df[~df["gene_id"].str.startswith("N_")]
                        df_g = df.groupby("gene_name", as_index=True).agg({"tpm_unstranded": "mean", "unstranded": "sum"})
                        if gnames is None:
                            gnames = df_g.index.values
                        else:
                            df_g = df_g.reindex(gnames)
                        sub_id = str(meta["submitter_id"])
                        skey = str(meta["sample_submitter_id"]) if pd.notna(meta["sample_submitter_id"]) else sub_id
                        if register(sub_id, skey, True, df_g["tpm_unstranded"].values.astype(np.float32), df_g["unstranded"].values.astype(np.int32)):
                            n_ok += 1
                    except Exception:
                        pass
            print(f"  [Top-up {k:02d}] +{n_ok} in {time.time()-t0:.1f}s -> total {len(sub_covered)}/{len(man_base)}", flush=True)

    full_t = pd.DataFrame(tpm_dict, index=gnames)
    full_c = pd.DataFrame(cnt_dict, index=gnames)
    full_t.to_pickle(out_tpm)
    full_c.to_pickle(out_cnt)
    print(f"[OK] Saved {out_tpm.name}: {full_t.shape} ({out_tpm.stat().st_size/1e6:.1f} MB), counts={full_c.shape}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-topup", action="store_true")
    args = ap.parse_args()
    main(topup=not args.no_topup)
    print("=== [01i] COMPLETE ===", flush=True)
