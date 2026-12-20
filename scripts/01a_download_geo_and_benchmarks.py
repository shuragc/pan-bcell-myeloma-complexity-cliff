"""
Script 01a: Download open-access GEO cohorts (GPL570 pan-B/PC atlas,
MGUS-SMM-MM progression, WM, MALT, Normal LLPC scRNA+scBCR GSE230705,
MGUS-SMM-MM scRNA GSE193531) and open GitHub/Nature genomic benchmark tables
into non-synced C:\\omics_data_repos.
"""
import os, sys, json, time, tarfile, gzip, shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import OMICS_REPOS, RESULTS_DIR

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "Mozilla/5.0 (Antigravity-Science-Pipeline/1.0)"})


def download_file(url: str, dest: Path, timeout: int = 120, retries: int = 3) -> tuple[bool, str]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 100:
        return True, f"CACHED ({dest.stat().st_size/1e6:.2f} MB)"
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(1, retries + 1):
        try:
            with SESSION.get(url, stream=True, timeout=timeout) as r:
                if r.status_code != 200:
                    if attempt == retries:
                        return False, f"HTTP {r.status_code}"
                    time.sleep(2 * attempt)
                    continue
                with open(tmp, "wb") as fh:
                    for chunk in r.iter_content(chunk_size=1024 * 256):
                        if chunk:
                            fh.write(chunk)
            tmp.replace(dest)
            return True, f"OK ({dest.stat().st_size/1e6:.2f} MB)"
        except Exception as e:
            if tmp.exists():
                tmp.unlink(missing_ok=True)
            if attempt == retries:
                return False, f"ERR: {e}"
            time.sleep(2 * attempt)
    return False, "FAILED"


def fetch_geo_series_matrices(gse: str) -> list[tuple[str, bool, str]]:
    prefix = gse[:-3] + "nnn"
    base_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/matrix/"
    out_dir = OMICS_REPOS / gse / "测序数据"
    results = []
    try:
        r = SESSION.get(base_url, timeout=30)
        if not r.ok:
            return [(gse, False, f"Matrix dir HTTP {r.status_code}")]
        import re
        files = sorted(set(re.findall(r'href="([^"]+_series_matrix\.txt\.gz)"', r.text)))
        if not files:
            return [(gse, False, "No series_matrix found")]
        for fn in files:
            ok, msg = download_file(base_url + fn, out_dir / fn, timeout=180)
            results.append((f"{gse}/{fn}", ok, msg))
    except Exception as e:
        results.append((gse, False, str(e)))
    return results


def main():
    print("=== [01a] DOWNLOADING GEO BULK COHORTS TO C:\\omics_data_repos ===")
    geo_bulk = [
        "GSE5900",   # Normal PC (22) + MGUS (44) + SMM (12), GPL570
        "GSE24080",  # NDMM (559), GPL570
        "GSE6477",   # Normal PC + MGUS + SMM + NDMM + RRMM (162), GPL96
        "GSE47552",  # Normal PC + MGUS + SMM + NDMM (99), GPL6244
        "GSE171739", # IgM-MGUS + WM (105), GPL570
        "GSE9656",   # WM + CLL + MM + Normal (102), GPL570/GPL8300
        "GSE6691",   # Normal B + Normal PC + CLL + WM + MM (56), GPL96
        "GSE25550",  # MALT t(11;18)+ vs - (20), GPL570
        "GSE18736",  # MALT +/- translocation (33), GPL570/GPL96
        "GSE13314",  # Pulmonary MALT (35), GPL570
        "GSE16024",  # MALT lymphoma (62), GPL570/96/97
        "GSE132929", # B-NHL incl EMZL/MALT + matched NGS (290), GPL570
        "GSE22762",  # CLL (151), GPL570
        "GSE21304",  # Normal B/PC + MGUS + MM + PCL methylation (190)
    ]
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(fetch_geo_series_matrices, g): g for g in geo_bulk}
        for fut in as_completed(futs):
            for name, ok, msg in fut.result():
                print(f"  [{'OK' if ok else 'FAIL'}] {name}: {msg}")

    print("\n=== [01a] DOWNLOADING GEO SINGLE-CELL COHORTS (GSE230705, GSE193531) ===")
    sc_targets = [
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE230nnn/GSE230705/suppl/GSE230705_RAW.tar",
         OMICS_REPOS / "GSE230705" / "测序数据" / "GSE230705_RAW.tar"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE230nnn/GSE230705/matrix/GSE230705_series_matrix.txt.gz",
         OMICS_REPOS / "GSE230705" / "非测序数据" / "GSE230705_series_matrix.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE193nnn/GSE193531/suppl/GSE193531_umi-count-matrix.csv.gz",
         OMICS_REPOS / "GSE193531" / "测序数据" / "GSE193531_umi-count-matrix.csv.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE193nnn/GSE193531/suppl/GSE193531_cell-level-metadata.csv.gz",
         OMICS_REPOS / "GSE193531" / "非测序数据" / "GSE193531_cell-level-metadata.csv.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE193nnn/GSE193531/matrix/GSE193531_series_matrix.txt.gz",
         OMICS_REPOS / "GSE193531" / "非测序数据" / "GSE193531_series_matrix.txt.gz"),
    ]
    for url, dest in sc_targets:
        ok, msg = download_file(url, dest, timeout=300)
        print(f"  [{'OK' if ok else 'FAIL'}] {dest.name}: {msg}")

    # Extract GSE230705_RAW.tar cleanly if downloaded
    tar_path = OMICS_REPOS / "GSE230705" / "测序数据" / "GSE230705_RAW.tar"
    ext_dir = OMICS_REPOS / "GSE230705" / "测序数据" / "extracted"
    if tar_path.exists() and not ext_dir.exists():
        ext_dir.mkdir(parents=True, exist_ok=True)
        with tarfile.open(tar_path, "r") as tf:
            tf.extractall(ext_dir)
        print(f"  Extracted GSE230705_RAW.tar -> {len(list(ext_dir.iterdir()))} files")

    print("\n=== [01a] PROBING GITHUB & ZENODO BENCHMARKS (mmsig, Machado 2022, Rustad 2020, WM Zenodo) ===")
    bench_dir = OMICS_REPOS / "Branch1_Genomic_Benchmarks"
    bench_dir.mkdir(parents=True, exist_ok=True)

    # Check GitHub repos via API
    gh_repos = [
        ("UM-Myeloma-Genomics/mmsig", "mmsig"),
        ("UM-Myeloma-Genomics/mol_time", "mol_time"),
        ("machadoheather/lymphocyte_somatic_mutation", "machado2022"),
    ]
    for repo, label in gh_repos:
        try:
            r = SESSION.get(f"https://api.github.com/repos/{repo}/git/trees/HEAD?recursive=1", timeout=20)
            if r.ok:
                tree = r.json().get("tree", [])
                data_files = [t["path"] for t in tree if t["type"] == "blob" and any(
                    t["path"].lower().endswith(ext) for ext in [".csv", ".tsv", ".txt", ".rda", ".rdata", ".rds", ".xlsx", ".gz"]
                )]
                print(f"  GitHub {repo}: {len(data_files)} data files -> {data_files[:10]}")
                with open(bench_dir / f"{label}_tree.json", "w", encoding="utf-8") as fh:
                    json.dump(data_files, fh, indent=2)
                # Fetch key COSMIC signature ref from mmsig and key summary tables from machado2022
                for dfp in data_files:
                    low = dfp.lower()
                    if (label == "mmsig" and ("sig" in low or "ref" in low or "cosmic" in low)) or \
                       (label == "machado2022" and any(k in low for k in ["meta", "summary", "burden", "sv", "sig", "table", "colony", "sample"])):
                        raw_url = f"https://raw.githubusercontent.com/{repo}/HEAD/{dfp}"
                        out_p = bench_dir / label / Path(dfp).name
                        ok, msg = download_file(raw_url, out_p, timeout=60)
                        print(f"    -> {label}/{Path(dfp).name}: {msg}")
            else:
                print(f"  GitHub {repo}: HTTP {r.status_code}")
        except Exception as e:
            print(f"  GitHub {repo} ERR: {e}")

    # Check Zenodo 14925828 (Sklavenitis-Pistofidis 2025 WM scRNA-seq)
    try:
        r = SESSION.get("https://zenodo.org/api/records/14925828", timeout=20)
        if r.ok:
            rec = r.json()
            files = rec.get("files", [])
            print(f"  Zenodo 14925828 (WM 2025): {len(files)} files")
            for f in files[:10]:
                print(f"    - {f['key']} ({f['size']/1e6:.1f} MB)")
        else:
            print(f"  Zenodo 14925828: HTTP {r.status_code}")
    except Exception as e:
        print(f"  Zenodo 14925828 ERR: {e}")

    # Check GPL570 & GPL96 & GPL6244 platform annotations locally
    print("\n=== [01a] LOCAL GPL ANNOTATIONS CHECK ===")
    for gpl in ["GPL570", "GPL96", "GPL6244", "GPL8300", "GPL8490"]:
        p = OMICS_REPOS / gpl
        print(f"  {gpl}: {'EXISTS -> ' + str([x.name for x in p.rglob('*') if x.is_file()][:3]) if p.exists() else 'ABSENT'}")


if __name__ == "__main__":
    main()
