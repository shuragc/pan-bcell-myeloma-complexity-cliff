"""
Script 01c: Download open-access peer-reviewed genomic benchmark supplementary tables
(Rustad Nat Commun 2020 PMC7176587, Rustad Blood Cancer Discov 2020, Maclachlan Blood Adv 2023 PMC10027506,
Cascione Haematologica 2019 PMC6886676, Machado Nature 2022) via Europe PMC / PMC OA / Springer static CDN
into non-synced C:\\omics_data_repos\\Branch1_Genomic_Benchmarks\\.
"""
import os, sys, re, json, time, zipfile, io
from pathlib import Path
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import OMICS_REPOS

OUT = OMICS_REPOS / "Branch1_Genomic_Benchmarks" / "pmc_supplements"
OUT.mkdir(parents=True, exist_ok=True)
S = requests.Session()
S.headers.update({"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36"})


def fetch_epmc_supp(pmcid: str, label: str):
    """Use Europe PMC supplementary files API (official open access zip)."""
    sub = OUT / label
    sub.mkdir(parents=True, exist_ok=True)
    if any(sub.iterdir()):
        print(f"  [CACHED] {label}: {[x.name for x in sub.iterdir()][:5]}")
        return
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles"
    try:
        r = S.get(url, timeout=90)
        if r.ok and len(r.content) > 500:
            try:
                with zipfile.ZipFile(io.BytesIO(r.content)) as zf:
                    zf.extractall(sub)
                    names = zf.namelist()
                    print(f"  [OK EPMC] {label} ({pmcid}): extracted {len(names)} files -> {names[:6]}")
                    return
            except zipfile.BadZipFile:
                print(f"  [EPMC non-zip] {label}: {r.headers.get('Content-Type')} ({len(r.content)} B)")
        else:
            print(f"  [EPMC {r.status_code}] {label} ({pmcid})")
    except Exception as e:
        print(f"  [EPMC ERR] {label}: {e}")

    # Fallback: parse PMC article HTML for bin/ links or Springer MOESM links
    try:
        r2 = S.get(f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/", timeout=30)
        if r2.ok:
            links = set(re.findall(r'https?://[^\s"\'<>]+\.(?:xlsx|xls|csv|tsv|txt|zip)', r2.text, re.I))
            rel = set(re.findall(r'href="([^"]*bin/[^"]+\.(?:xlsx|xls|csv|tsv|zip))"', r2.text, re.I))
            for rl in rel:
                if rl.startswith("/"):
                    links.add("https://pmc.ncbi.nlm.nih.gov" + rl)
                elif rl.startswith("bin/"):
                    links.add(f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/{rl}")
            print(f"    PMC page links ({label}): {len(links)}")
            for lk in sorted(links)[:8]:
                fn = Path(lk.split("?")[0]).name
                try:
                    rf = S.get(lk, timeout=60)
                    if rf.ok and len(rf.content) > 200:
                        (sub / fn).write_bytes(rf.content)
                        print(f"      -> saved {fn} ({len(rf.content)/1024:.1f} KB)")
                except Exception as e2:
                    print(f"      -> fail {fn}: {e2}")
    except Exception as e:
        print(f"    PMC HTML fallback err ({label}): {e}")


def lookup_pmcid(query: str) -> str | None:
    try:
        r = S.get("https://www.ebi.ac.uk/europepmc/webservices/rest/search",
                  params={"query": query, "format": "json", "pageSize": 3}, timeout=20)
        if r.ok:
            res = r.json().get("resultList", {}).get("result", [])
            for it in res:
                if it.get("pmcid"):
                    return it["pmcid"]
    except Exception:
        pass
    return None


def main():
    papers = [
        ("PMC7176587", "Rustad_NatCommun2020_MM_Timing"),
        ("PMC10027506", "Maclachlan_BloodAdv2023_WM_WGS"),
        ("PMC6886676", "Cascione_Haematologica2019_MALT"),
    ]
    # Look up PMCIDs for Rustad BCD 2020, Machado Nature 2022, Vela Blood 2022 / Moody Blood 2018
    extra = [
        ('DOI:"10.1158/2643-3230.BCD-20-0132"', "Rustad_BCD2020_MM_752SV"),
        ('DOI:"10.1038/s41586-022-05072-7"', "Machado_Nature2022_NormalLymphocyte"),
        ('TITLE:"Mutational landscape of marginal zone B-cell lymphomas"', "Vela_MALT_MZL"),
        ('TITLE:"Whole-genome sequencing of multiple myeloma" AND AUTH:"Maura"', "Maura_MM_WGS"),
    ]
    for q, lbl in extra:
        pmcid = lookup_pmcid(q)
        print(f"  Lookup {lbl}: {pmcid}")
        if pmcid:
            papers.append((pmcid, lbl))

    print("\n=== FETCHING OPEN-ACCESS SUPPLEMENTARY TABLES ===")
    for pmcid, lbl in papers:
        fetch_epmc_supp(pmcid, lbl)


if __name__ == "__main__":
    main()
