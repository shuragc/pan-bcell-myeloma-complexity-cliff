"""
Script 01f: Sequential, low-concurrency GEO downloader for small WM & MALT
GPL570/GPL96 cohorts + COSMIC SBS v3.4 reference signatures into D:\\omics_data_repos.
"""
import os, sys, re, time
from pathlib import Path
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import OMICS_REPOS, find_repo_file

S = requests.Session()
S.headers.update({"User-Agent": "Mozilla/5.0 (Antigravity-Science-Pipeline/2.0)"})


def dl(url: str, dest: Path, timeout_read: int = 120) -> bool:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 1000:
        print(f"  [CACHED] {dest.name} ({dest.stat().st_size/1e6:.2f} MB)", flush=True)
        return True
    tmp = dest.with_suffix(dest.suffix + ".b1part")
    for att in range(1, 4):
        try:
            t0 = time.time()
            with S.get(url, stream=True, timeout=(20, timeout_read)) as r:
                if r.status_code != 200:
                    print(f"  [HTTP {r.status_code}] {dest.name}", flush=True)
                    time.sleep(2 * att)
                    continue
                with open(tmp, "wb") as f:
                    for ch in r.iter_content(chunk_size=131072):
                        if ch:
                            f.write(ch)
            tmp.replace(dest)
            print(f"  [OK] {dest.name} ({dest.stat().st_size/1e6:.2f} MB in {time.time()-t0:.1f}s)", flush=True)
            return True
        except Exception as e:
            tmp.unlink(missing_ok=True)
            print(f"  [RETRY {att}] {dest.name}: {e}", flush=True)
            time.sleep(3 * att)
    return False


def fetch_geo(gse: str):
    existing = find_repo_file(gse, "*series_matrix*.txt.gz")
    if existing and existing.stat().st_size > 100_000:
        print(f"  [EXISTS] {gse} -> {existing} ({existing.stat().st_size/1e6:.2f} MB)", flush=True)
        return
    prefix = gse[:-3] + "nnn"
    base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/matrix/"
    try:
        r = S.get(base, timeout=(15, 30))
        if not r.ok:
            print(f"  [DIR ERR {r.status_code}] {gse}", flush=True)
            return
        files = sorted(set(re.findall(r'href="([^"]+_series_matrix\.txt\.gz)"', r.text)))
        for fn in files:
            dl(base + fn, OMICS_REPOS / gse / "测序数据" / fn, timeout_read=180)
    except Exception as e:
        print(f"  [ERR] {gse}: {e}", flush=True)


def fetch_cosmic_and_mmsig():
    bdir = OMICS_REPOS / "Branch1_Genomic_Benchmarks"
    bdir.mkdir(parents=True, exist_ok=True)
    urls = [
        # COSMIC v3.4 GRCh38 SBS96 official reference (via Sanger / SigProfiler / GitHub mirror)
        ("https://raw.githubusercontent.com/UM-Myeloma-Genomics/mmsig/master/data/signature_ref.rda",
         bdir / "mmsig_signature_ref.rda"),
        ("https://cancer.sanger.ac.uk/signatures/documents/2123/COSMIC_v3.4_SBS_GRCh38.txt",
         bdir / "COSMIC_v3.4_SBS_GRCh38.txt"),
        ("https://raw.githubusercontent.com/AlexandrovLab/SigProfilerAssignment/main/SigProfilerAssignment/data/Reference_Signatures/GRCh38/COSMIC_v3.4_SBS_GRCh38.txt",
         bdir / "COSMIC_v3.4_SBS_GRCh38_spa.txt"),
    ]
    for url, dest in urls:
        dl(url, dest, timeout_read=60)


if __name__ == "__main__":
    print(f"Target OMICS_REPOS = {OMICS_REPOS}", flush=True)
    fetch_cosmic_and_mmsig()
    # Priority small MALT / WM / CLL GPL570 & GPL96 series matrices
    for gse in ["GSE6691", "GSE25550", "GSE13314", "GSE18736", "GSE171739", "GSE22762", "GSE132929"]:
        fetch_geo(gse)
    print("=== [01f] DONE ===", flush=True)
