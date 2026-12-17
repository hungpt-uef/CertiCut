"""Live verification audit of all BibTeX entries in paper/references.bib via Crossref and arXiv APIs.

Checks every entry for:
- Existence and HTTP resolution of DOI (Crossref / DataCite / Zenodo) and arXiv eprint
- Title similarity, author list consistency, year/version consistency, and retraction notices
- Flags specifically suspected entries (e.g., cutreg2025 DOI, shotqc2024 year/version, frohler2026 proceedings).

Output: results/audits/references_live_audit.json & results/audits/REFERENCES_LIVE_AUDIT.md
"""

from __future__ import annotations

import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
BIB_PATH = ROOT / "paper" / "references.bib"
OUT_JSON = ROOT / "results" / "audits" / "references_live_audit.json"
OUT_MD = ROOT / "results" / "audits" / "REFERENCES_LIVE_AUDIT.md"
# Crossref's polite pool wants a contact address; set CROSSREF_MAILTO to use it.
_MAILTO = os.environ.get("CROSSREF_MAILTO", "")
UA = "CertiCut-RefCheck/1.0" + (f" (mailto:{_MAILTO})" if _MAILTO else "")


def parse_bib(text: str) -> list[dict[str, str]]:
    entries: list[dict[str, str]] = []
    # Match @type{key, ...}
    pattern = re.compile(r"@(\w+)\s*\{\s*([^,\s]+)\s*,", re.S)
    matches = list(pattern.finditer(text))
    for i, m in enumerate(matches):
        start = m.end()
        end = matches[i + 1].start() if i + 1 < len(matches) else len(text)
        body = text[start:end]
        entry: dict[str, str] = {"entry_type": m.group(1).lower(), "key": m.group(2).strip()}
        for field in ("author", "title", "journal", "booktitle", "year", "doi", "eprint", "note", "version"):
            # Match field = { ... } supporting one nested brace level
            fm = re.search(
                rf"\b{field}\s*=\s*\{{((?:[^{{}}]|\{{[^{{}}]*\}})*)\}}",
                body,
                re.I | re.S,
            )
            if fm:
                val = re.sub(r"\s+", " ", fm.group(1)).strip()
                entry[field] = val
        entries.append(entry)
    return entries


def _norm(s: str) -> str:
    s = re.sub(r"[{}]", "", s).lower()
    s = re.sub(r"[^a-z0-9]+", " ", s).strip()
    return s


def query_crossref(doi: str) -> dict[str, Any]:
    url = f"https://api.crossref.org/works/{urllib.parse.quote(doi, safe='')}"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    try:
        with urllib.request.urlopen(req, timeout=15) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            msg = data.get("message", {})
            titles = msg.get("title", [])
            pub_parts = (
                msg.get("published-print", {}).get("date-parts")
                or msg.get("published-online", {}).get("date-parts")
                or msg.get("issued", {}).get("date-parts")
                or [[None]]
            )
            authors = [
                f"{a.get('family', '')}, {a.get('given', '')}".strip(", ")
                for a in msg.get("author", [])
            ]
            update_to = msg.get("update-to", [])
            retracted = any("retract" in str(u).lower() for u in update_to) or (
                "retract" in " ".join(titles).lower()
            )
            return {
                "found": True,
                "source": "crossref",
                "title": titles[0] if titles else "",
                "year": pub_parts[0][0] if pub_parts and pub_parts[0] else None,
                "author_count": len(authors),
                "first_author": authors[0] if authors else "",
                "container": (msg.get("container-title") or [""])[0],
                "retracted": retracted,
            }
    except urllib.error.HTTPError as e:
        return {"found": False, "source": "crossref", "http_error": e.code}
    except Exception as e:
        return {"found": False, "source": "crossref", "error": str(e)}


def query_datacite(doi: str) -> dict[str, Any]:
    url = f"https://api.datacite.org/dois/{urllib.parse.quote(doi, safe='')}"
    req = urllib.request.Request(url, headers={"User-Agent": "CertiCut-Audit/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=15) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            attrs = data.get("data", {}).get("attributes", {})
            titles = attrs.get("titles", [])
            creators = attrs.get("creators", [])
            return {
                "found": True,
                "source": "datacite",
                "title": titles[0].get("title", "") if titles else "",
                "year": attrs.get("publicationYear"),
                "author_count": len(creators),
                "first_author": creators[0].get("name", "") if creators else "",
                "retracted": False,
            }
    except urllib.error.HTTPError as e:
        return {"found": False, "source": "datacite", "http_error": e.code}
    except Exception as e:
        return {"found": False, "source": "datacite", "error": str(e)}


def query_arxiv_batch(eprints: list[str]) -> dict[str, dict[str, Any]]:
    if not eprints:
        return {}
    url = f"https://export.arxiv.org/api/query?id_list={','.join(eprints)}&max_results={len(eprints)+5}"
    req = urllib.request.Request(url, headers={"User-Agent": "CertiCut-Audit/1.0"})
    out: dict[str, dict[str, Any]] = {}
    try:
        with urllib.request.urlopen(req, timeout=25) as resp:
            xml_text = resp.read().decode("utf-8", "ignore")
        root = ET.fromstring(xml_text)
        ns = {"a": "http://www.w3.org/2005/Atom", "arxiv": "http://arxiv.org/schemas/atom"}
        for entry in root.findall("a:entry", ns):
            raw_id = (entry.findtext("a:id", "", ns) or "").split("/abs/")[-1]
            base_id = re.sub(r"v\d+$", "", raw_id)
            ver_m = re.search(r"(v\d+)$", raw_id)
            title = re.sub(r"\s+", " ", (entry.findtext("a:title", "", ns) or "")).strip()
            published = entry.findtext("a:published", "", ns) or ""
            updated = entry.findtext("a:updated", "", ns) or ""
            authors = [a.findtext("a:name", "", ns) or "" for a in entry.findall("a:author", ns)]
            doi_el = entry.findtext("arxiv:doi", "", ns) or ""
            jref = entry.findtext("arxiv:journal_ref", "", ns) or ""
            comment = entry.findtext("arxiv:comment", "", ns) or ""
            out[base_id] = {
                "found": bool(title) and "Error" not in title,
                "raw_id": raw_id,
                "version": ver_m.group(1) if ver_m else "",
                "title": title,
                "published_year": int(published[:4]) if len(published) >= 4 else None,
                "updated_year": int(updated[:4]) if len(updated) >= 4 else None,
                "author_count": len(authors),
                "first_author": authors[0] if authors else "",
                "arxiv_doi": doi_el,
                "journal_ref": jref,
                "comment": comment,
                "withdrawn": "withdrawn" in (comment + " " + title).lower(),
            }
    except Exception as exc:
        out["_error"] = {"error": str(exc)}
    return out


def title_match_score(t1: str, t2: str) -> float:
    w1 = set(_norm(t1).split())
    w2 = set(_norm(t2).split())
    if not w1 or not w2:
        return 0.0
    return len(w1 & w2) / max(len(w1), len(w2))


def main() -> None:
    entries = parse_bib(BIB_PATH.read_text(encoding="utf-8"))
    print(f"Parsed {len(entries)} BibTeX entries from {BIB_PATH.name}")

    eprints = [e["eprint"] for e in entries if "eprint" in e]
    arxiv_map = query_arxiv_batch(eprints)
    print(f"Fetched arXiv metadata for {len(arxiv_map)} eprints")

    report_rows: list[dict[str, Any]] = []
    issues: list[str] = []

    for idx, e in enumerate(entries, start=1):
        key = e["key"]
        doi = e.get("doi", "")
        eprint = e.get("eprint", "")
        bib_title = e.get("title", "")
        bib_year = int(e["year"]) if e.get("year", "").isdigit() else None

        doi_info: dict[str, Any] = {}
        if doi:
            if doi.startswith("10.5281/zenodo") or doi.startswith("10.48550/arXiv"):
                doi_info = query_datacite(doi)
            else:
                doi_info = query_crossref(doi)
                if not doi_info.get("found"):
                    dc = query_datacite(doi)
                    if dc.get("found"):
                        doi_info = dc
            time.sleep(0.08)

        arx_info = arxiv_map.get(eprint, {}) if eprint else {}

        flags: list[str] = []
        verified_title = doi_info.get("title") or arx_info.get("title") or ""
        t_score = title_match_score(bib_title, verified_title) if verified_title else 0.0

        if doi and not doi_info.get("found"):
            flags.append(f"DOI_NOT_FOUND({doi}, err={doi_info.get('http_error') or doi_info.get('error')})")
        if eprint and not arx_info.get("found"):
            flags.append(f"ARXIV_NOT_FOUND({eprint})")
        if not verified_title:
            flags.append("UNVERIFIED_EXISTENCE")
        elif t_score < 0.70:
            flags.append(f"TITLE_MISMATCH(score={t_score:.2f}, remote='{verified_title[:70]}')")

        if doi_info.get("retracted") or arx_info.get("withdrawn"):
            flags.append("RETRACTED_OR_WITHDRAWN")

        # Year consistency check
        remote_year = doi_info.get("year")
        if remote_year and bib_year and remote_year != bib_year:
            flags.append(f"YEAR_DIFF(bib={bib_year}, doi={remote_year})")
        elif arx_info.get("found") and bib_year:
            py = arx_info.get("published_year")
            uy = arx_info.get("updated_year")
            if py and bib_year != py:
                if uy and bib_year == uy:
                    flags.append(f"ARXIV_YEAR_IS_UPDATED_VERSION(bib={bib_year}, pub={py}, latest={arx_info.get('version')})")
                else:
                    flags.append(f"ARXIV_YEAR_DIFF(bib={bib_year}, pub={py}, upd={uy})")

        # Check if arXiv-only misc entry now has a published journal/proceedings DOI!
        if e["entry_type"] == "misc" and arx_info.get("arxiv_doi"):
            flags.append(f"PUBLISHED_DOI_AVAILABLE({arx_info['arxiv_doi']})")
        if e["entry_type"] == "misc" and arx_info.get("journal_ref"):
            flags.append(f"JOURNAL_REF_AVAILABLE({arx_info['journal_ref']})")

        status = "OK" if not flags else "FLAG"
        if flags:
            issues.append(f"- `{key}` ({bib_year}): " + "; ".join(flags))

        report_rows.append({
            "index": idx,
            "key": key,
            "entry_type": e["entry_type"],
            "bib_year": bib_year,
            "doi": doi,
            "eprint": eprint,
            "title_score": round(t_score, 3),
            "status": status,
            "flags": flags,
            "doi_info": doi_info,
            "arxiv_info": arx_info,
        })
        if flags:
            print(f"  [FLAG] {idx:2d}. {key:22s}: {'; '.join(flags)}")

    ok_count = sum(1 for r in report_rows if r["status"] == "OK")
    print(f"\nSummary: {ok_count}/{len(report_rows)} clean OK, {len(report_rows) - ok_count} flagged.")

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps({"total": len(report_rows), "ok": ok_count, "entries": report_rows}, indent=2), encoding="utf-8")

    md = [
        "# Live Reference Audit (50/50 BibTeX Entries)",
        "",
        f"Total entries audited: **{len(report_rows)}** | Clean OK: **{ok_count}** | Flagged for action/review: **{len(report_rows) - ok_count}**",
        "",
        "## Flagged Entries",
        "",
        *(issues if issues else ["None."]),
        "",
        "## Full Verification Table",
        "",
        "| # | Key | Year | DOI / arXiv | Title Score | Status | Flags |",
        "|---:|---|---:|---|---:|---|---|",
    ]
    for r in report_rows:
        ident = r["doi"] or (f"arXiv:{r['eprint']}" if r["eprint"] else "—")
        md.append(
            f"| {r['index']} | `{r['key']}` | {r['bib_year']} | `{ident}` | {r['title_score']:.2f} | {r['status']} | {'; '.join(r['flags']) if r['flags'] else '—'} |"
        )
    OUT_MD.write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"Saved audit to {OUT_JSON} and {OUT_MD}")


if __name__ == "__main__":
    main()
