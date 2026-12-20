"""
Script 01d: Fetch open-access Nature/PMC supplementary tables directly from
Nature article HTML (Rustad Nat Commun 2020, Machado Nature 2022) and PMC/Journal pages
(Maclachlan Blood Adv 2023 PMC10027506, Cascione Haematologica 2019 PMC6886676, Rustad BCD 2020 PMC7774871).
"""
import os, sys, re
from pathlib import Path
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import OMICS_REPOS

OUT = OMICS_REPOS / "Branch1_Genomic_Benchmarks" / "pmc_supplements"
S = requests.Session()
S.headers.update({"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 Chrome/120.0.0.0 Safari/537.36"})

def fetch_nature_esm(doi_suffix: str, label: str):
    sub = OUT / label
    sub.mkdir(parents=True, exist_ok=True)
    url = f"https://www.nature.com/articles/{doi_suffix}"
    r = S.get(url, timeout=30)
    print(f"  Nature {label}: HTTP {r.status_code}")
    if not r.ok:
        return
    links = sorted(set(re.findall(r'https://static-content\.springer\.com/esm/[^\s"\'<>]+\.(?:xlsx|xls|csv|tsv|zip|txt)', r.text, re.I)))
    print(f"    Found {len(links)} ESM data links")
    for lk in links:
        fn = Path(lk.split("?")[0]).name
        dest = sub / fn
        if dest.exists() and dest.stat().st_size > 200:
            print(f"      [CACHED] {fn}")
            continue
        rf = S.get(lk, timeout=60)
        if rf.ok and len(rf.content) > 200:
            dest.write_bytes(rf.content)
            print(f"      [OK] {fn} ({len(rf.content)/1024:.1f} KB)")

def fetch_pmc_oa_ftp(pmcid: str, label: str):
    """Query NCBI PMC OA webservice for direct FTP/HTTPS tar.gz or supp files."""
    sub = OUT / label
    sub.mkdir(parents=True, exist_ok=True)
    r = S.get("https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi", params={"id": pmcid}, timeout=30)
    print(f"  PMC OA {label} ({pmcid}): HTTP {r.status_code}")
    if r.ok:
        ftps = re.findall(r'href="(ftp://[^"]+)"', r.text)
        print(f"    OA links: {ftps}")
        for f in ftps:
            if f.endswith(".tar.gz"):
                https_url = f.replace("ftp://ftp.ncbi.nlm.nih.gov/", "https://ftp.ncbi.nlm.nih.gov/")
                dest = sub / f"{pmcid}_oa.tar.gz"
                if not dest.exists():
                    rf = S.get(https_url, timeout=120)
                    if rf.ok and len(rf.content) > 1000:
                        dest.write_bytes(rf.content)
                        import tarfile
                        with tarfile.open(dest, "r:gz") as tf:
                            for m in tf.getmembers():
                                if any(m.name.lower().endswith(ext) for ext in [".xlsx", ".xls", ".csv", ".tsv", ".txt", ".zip"]):
                                    tf.extract(m, sub)
                                    print(f"      [EXTRACTED] {m.name} ({m.size/1024:.1f} KB)")
                        dest.unlink(missing_ok=True)

if __name__ == "__main__":
    fetch_nature_esm("s41467-020-15740-9", "Rustad_NatCommun2020_MM_Timing")
    fetch_nature_esm("s41586-022-05072-7", "Machado_Nature2022_NormalLymphocyte")
    fetch_pmc_oa_ftp("PMC10027506", "Maclachlan_BloodAdv2023_WM_WGS")
    fetch_pmc_oa_ftp("PMC6886676", "Cascione_Haematologica2019_MALT")
    fetch_pmc_oa_ftp("PMC7774871", "Rustad_BCD2020_MM_752SV")
