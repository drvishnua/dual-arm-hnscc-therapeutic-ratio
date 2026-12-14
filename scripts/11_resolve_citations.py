"""Resolve [CITE: ...] placeholders in outputs/manuscript_draft.qmd via PubMed E-utilities + Crossref API."""

from pathlib import Path
import csv
import re
import time
import requests

PUBMED_ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
PUBMED_ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
CROSSREF_WORKS = "https://api.crossref.org/works"
HEADERS = {"User-Agent": "DualArmScreen/1.0 (mailto:research@example.org)"}

QUERY_MAP = {
    "HNSCC radiotherapy outcomes and oral mucositis burden": '("head and neck" AND radiotherapy AND "oral mucositis" AND review[pt])',
    "standard of care HNSCC chemoradiotherapy": '("head and neck squamous cell carcinoma" AND chemoradiotherapy AND cisplatin AND survival)',
    "HPV-negative HNSCC radioresistance biology": '("HPV-negative" AND "head and neck" AND radioresistance)',
    "radiation-induced oral mucositis clinical impact": '("oral mucositis" AND radiotherapy AND "head and neck" AND ("treatment interruption" OR burden))',
    "radiosensitizer mucosal toxicity exacerbation": '("cetuximab" OR "EGFR") AND "head and neck" AND radiotherapy AND "mucositis"',
    "tumor shielding concern with radioprotectors": '("amifostine" OR "radioprotector") AND "tumor protection" AND radiotherapy',
    "LMIC head and neck cancer burden and drug access": '("head and neck" AND ("low- and middle-income" OR "LMIC" OR "global") AND radiotherapy)',
    "UCSC Xena TCGA-HNSC dataset": '("Cancer Genome Atlas" AND "head and neck squamous cell" AND 2015[dp])',
    "DepMap PRISM repurposing screen": '("Corsello" AND "PRISM" AND repurposing)',
    "MASCC/ISOO benzydamine oral mucositis guideline": '("MASCC/ISOO" AND "benzydamine" AND "oral mucositis")',
    "melatonin and pentoxifylline in radiation mucositis and fibrosis": '("melatonin" AND "oral mucositis" AND radiotherapy) OR ("pentoxifylline" AND "radiation" AND "fibrosis")',
    "palifermin safety in head and neck cancer": '("palifermin" AND "head and neck" AND chemoradiotherapy)',
    "carbonic anhydrase IX inhibition and radiosensitization": '("CA9" OR "carbonic anhydrase IX") AND radiosensitization AND hypoxia',
}


def clean_citekey(author: str, year: str, used_keys: set[str]) -> str:
    base_author = re.sub(r"[^a-zA-Z]", "", author.split()[0] if author else "Unknown") or "Unknown"
    base_year = re.sub(r"[^0-9]", "", str(year))[:4] or "0000"
    key = f"{base_author}{base_year}"
    if key not in used_keys:
        used_keys.add(key)
        return key
    suffix = "b"
    while f"{key}{suffix}" in used_keys:
        suffix = chr(ord(suffix) + 1)
    final_key = f"{key}{suffix}"
    used_keys.add(final_key)
    return final_key


def search_pubmed(term: str) -> dict | None:
    resp = requests.get(
        PUBMED_ESEARCH,
        params={"db": "pubmed", "term": term, "retmax": 3, "retmode": "json", "sort": "relevance"},
        headers=HEADERS,
        timeout=20,
    )
    resp.raise_for_status()
    ids = (resp.json().get("esearchresult") or {}).get("idlist") or []
    time.sleep(0.35)
    if not ids:
        return None

    sum_resp = requests.get(
        PUBMED_ESUMMARY,
        params={"db": "pubmed", "id": ",".join(ids), "retmode": "json"},
        headers=HEADERS,
        timeout=20,
    )
    sum_resp.raise_for_status()
    result = sum_resp.json().get("result") or {}
    time.sleep(0.35)

    for pmid in ids:
        rec = result.get(str(pmid))
        if not rec:
            continue
        doi = ""
        for aid in rec.get("articleids") or []:
            if aid.get("idtype") == "doi":
                doi = str(aid.get("value") or "").strip()
                break
        if doi:
            authors = rec.get("authors") or []
            first_author = authors[0].get("name", "Unknown") if authors else "Unknown"
            year = str(rec.get("pubdate") or "")[:4]
            return {
                "pmid": str(pmid),
                "doi": doi,
                "title": str(rec.get("title") or "").rstrip("."),
                "first_author": first_author,
                "year": year,
                "journal": str(rec.get("fulljournalname") or rec.get("source") or ""),
            }
    return None


def search_crossref(query: str) -> dict | None:
    resp = requests.get(
        CROSSREF_WORKS,
        params={"query": query, "rows": 1},
        headers=HEADERS,
        timeout=20,
    )
    resp.raise_for_status()
    items = (resp.json().get("message") or {}).get("items") or []
    time.sleep(0.35)
    if not items:
        return None
    w = items[0]
    doi = str(w.get("DOI") or "").strip()
    if not doi:
        return None
    authors = w.get("author") or []
    first_author = authors[0].get("family", "Unknown") if authors else "Unknown"
    date_parts = ((w.get("published-print") or w.get("published-online") or w.get("created") or {}).get("date-parts") or [[""]])[0]
    year = str(date_parts[0]) if date_parts else ""
    titles = w.get("title") or [""]
    journals = w.get("container-title") or [""]
    return {
        "pmid": "",
        "doi": doi,
        "title": str(titles[0]),
        "first_author": first_author,
        "year": year,
        "journal": str(journals[0]),
    }


def fetch_bibtex(doi: str, citekey: str) -> str:
    urls = [
        f"https://doi.org/{doi}",
        f"{CROSSREF_WORKS}/{doi}/transform/application/x-bibtex",
    ]
    for attempt in range(3):
        for url in urls:
            resp = requests.get(url, headers={**HEADERS, "Accept": "application/x-bibtex"}, timeout=20)
            if resp.status_code == 429:
                time.sleep(2.0 * (attempt + 1))
                continue
            if resp.ok and resp.text.strip().startswith("@"):
                time.sleep(1.0)
                bib = resp.text.strip()
                bib = re.sub(r"^(@\w+\{)[^,]+,", rf"\1{citekey},", bib, count=1)
                return bib
    raise RuntimeError(f"Failed to fetch BibTeX for {doi} after retries")


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    qmd_path = root / "outputs" / "manuscript_draft.qmd"
    bib_path = root / "outputs" / "references.bib"
    map_path = root / "processed" / "citation_resolution_map.csv"

    text = qmd_path.read_text(encoding="utf-8")
    tags = list(dict.fromkeys(re.findall(r"\[CITE: ([^\]]+)\]", text)))
    if not tags:
        print("No [CITE: ...] tags found; preserving existing outputs/references.bib")
        return
    print(f"Found {len(tags)} unique [CITE: ...] tags in {qmd_path.name}.")

    used_keys: set[str] = set()
    doi_to_key: dict[str, str] = {}
    bib_entries: list[str] = []
    rows = []

    for tag in tags:
        query = QUERY_MAP.get(tag, tag)
        meta = search_pubmed(query)
        if not meta:
            meta = search_crossref(tag)

        if not meta or not meta.get("doi"):
            rows.append({
                "cite_tag": f"[CITE: {tag}]",
                "citekey": f"[VERIFY_MANUAL: {tag}]",
                "title": "",
                "first_author": "",
                "year": "",
                "journal": "",
                "doi": "",
                "pmid": "",
                "status": "VERIFY_MANUAL",
            })
            continue

        doi = meta["doi"].lower()
        if doi in doi_to_key:
            citekey = doi_to_key[doi]
        else:
            citekey = clean_citekey(meta["first_author"], meta["year"], used_keys)
            try:
                bib = fetch_bibtex(meta["doi"], citekey)
                doi_to_key[doi] = citekey
                bib_entries.append(bib)
            except Exception as exc:
                print(f"BibTeX fetch failed for {meta['doi']}: {exc}")
                rows.append({
                    "cite_tag": f"[CITE: {tag}]",
                    "citekey": f"[VERIFY_MANUAL: {tag}]",
                    "title": meta["title"],
                    "first_author": meta["first_author"],
                    "year": meta["year"],
                    "journal": meta["journal"],
                    "doi": meta["doi"],
                    "pmid": meta["pmid"],
                    "status": "VERIFY_MANUAL",
                })
                continue

        rows.append({
            "cite_tag": f"[CITE: {tag}]",
            "citekey": f"@{citekey}",
            "title": meta["title"],
            "first_author": meta["first_author"],
            "year": meta["year"],
            "journal": meta["journal"],
            "doi": meta["doi"],
            "pmid": meta["pmid"],
            "status": "RESOLVED",
        })

    bib_path.write_text("\n\n".join(bib_entries) + "\n", encoding="utf-8")
    with open(map_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["cite_tag", "citekey", "title", "first_author", "year", "journal", "doi", "pmid", "status"],
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nSaved {len(bib_entries)} verified BibTeX entries to {bib_path}")
    print(f"Saved mapping table to {map_path}\n")
    for r in rows:
        print(f"{r['status']} | {r['cite_tag']} -> {r['citekey']} | {r['first_author']} ({r['year']}) | {r['journal']} | DOI: {r['doi']} | PMID: {r['pmid']} | {r['title'][:80]}")


if __name__ == "__main__":
    main()
