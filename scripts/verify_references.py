"""Check every entry of paper/references.bib against Crossref and arXiv.

For each entry the script checks that
  * the DOI resolves in Crossref (or, for 10.48550/arXiv.* DOIs, that the arXiv ID exists),
  * the registered title matches the bib title (token overlap >= 0.6),
  * the first author's family name appears in the registered author list,
  * the registered year is within one year of the bib year,
  * Crossref lists no retraction, withdrawal, or expression of concern.

Usage:  python scripts/verify_references.py [--bib paper/references.bib] [--out results/reference_check.json]
Needs network access. The User-Agent is generic and carries no personal data.
"""

from __future__ import annotations

import argparse
import json
import re
import time
import unicodedata
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
UA = "certicut-reference-check/1.0 (python urllib)"
BAD_UPDATES = {"retraction", "withdrawal", "expression_of_concern", "removal"}


def parse_bib(text: str) -> list[dict]:
    entries = []
    for m in re.finditer(r"@(\w+)\s*\{\s*([^,\s]+)\s*,", text):
        start = m.end()
        depth, i = 1, start
        while depth and i < len(text):
            depth += {"{": 1, "}": -1}.get(text[i], 0)
            i += 1
        body = text[start : i - 1]
        fields = {}
        for f in re.finditer(r"(\w+)\s*=\s*", body):
            j = f.end()
            if j < len(body) and body[j] == "{":
                d, k = 1, j + 1
                while d and k < len(body):
                    d += {"{": 1, "}": -1}.get(body[k], 0)
                    k += 1
                val = body[j + 1 : k - 1]
            else:
                val = re.match(r"[^,]*", body[j:]).group(0)
            fields.setdefault(f.group(1).lower(), val.strip())
        entries.append({"type": m.group(1).lower(), "key": m.group(2), **fields})
    return entries


def norm_tokens(s: str) -> set[str]:
    s = re.sub(r"\\[a-zA-Z]+|[{}$\\^_]", " ", s or "").lower()
    return {t for t in re.findall(r"[a-z0-9]+", s) if len(t) > 2}


def title_score(a: str, b: str) -> float:
    ta, tb = norm_tokens(a), norm_tokens(b)
    return len(ta & tb) / max(1, min(len(ta), len(tb)))


def fold(s: str) -> str:
    """Lower-case ASCII fold: 'Fröhler' -> 'frohler'."""
    return unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode().lower()


def first_family(author_field: str) -> str:
    first = re.split(r"\s+and\s+", author_field or "")[0]
    fam = first.split(",")[0] if "," in first else first.split()[-1] if first.split() else ""
    fam = re.sub(r"\\[a-zA-Z]+|[{}\\'\"`^~]", "", fam)
    return fold(fam.strip())


def get(url: str) -> bytes | None:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=30) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            time.sleep(2 + 3 * attempt)
        except Exception:
            time.sleep(2 + 3 * attempt)
    return None


def check_crossref(doi: str) -> dict:
    raw = get("https://api.crossref.org/works/" + urllib.parse.quote(doi))
    if raw is None:
        return {"found": False}
    msg = json.loads(raw)["message"]
    year = None
    for k in ("published-print", "published-online", "issued", "created"):
        if msg.get(k, {}).get("date-parts"):
            year = msg[k]["date-parts"][0][0]
            break
    updates = [u.get("type", "") for u in msg.get("updated-by", []) or []]
    rel = msg.get("relation", {}) or {}
    return {
        "found": True,
        "title": (msg.get("title") or [""])[0],
        "families": [a.get("family", "").lower() for a in msg.get("author", []) or []],
        "year": year,
        "flags": sorted({u for u in updates if u in BAD_UPDATES} | ({"retraction"} if "is-retracted-by" in rel else set())),
        "container": (msg.get("container-title") or [""])[0],
    }


def check_datacite(doi: str) -> dict:
    """Zenodo and other non-Crossref DOIs are registered with DataCite."""
    raw = get("https://api.datacite.org/dois/" + urllib.parse.quote(doi))
    if raw is None:
        return {"found": False}
    at = json.loads(raw)["data"]["attributes"]
    return {
        "found": True,
        "title": (at.get("titles") or [{}])[0].get("title", ""),
        "families": [(c.get("familyName") or c.get("name", "").split(",")[0]).lower() for c in at.get("creators", [])],
        "year": at.get("publicationYear"),
        "flags": [],
        "container": at.get("publisher", ""),
    }


def check_arxiv(aid: str) -> dict:
    raw = get("https://export.arxiv.org/api/query?id_list=" + urllib.parse.quote(aid))
    if raw is None:
        return {"found": False}
    ns = {"a": "http://www.w3.org/2005/Atom"}
    root = ET.fromstring(raw)
    e = root.find("a:entry", ns)
    if e is None or e.find("a:title", ns) is None or "Error" in (e.findtext("a:title", "", ns) or ""):
        return {"found": False}
    names = [a.findtext("a:name", "", ns) for a in e.findall("a:author", ns)]
    pub = e.findtext("a:published", "", ns)
    comment = e.findtext("{http://arxiv.org/schemas/atom}comment", "", ns) or ""
    return {
        "found": True,
        "title": " ".join((e.findtext("a:title", "", ns) or "").split()),
        "families": [n.split()[-1].lower() for n in names if n],
        "year": int(pub[:4]) if pub[:4].isdigit() else None,
        "flags": ["withdrawn"] if "withdrawn" in comment.lower() else [],
        "versions": e.findtext("a:id", "", ns),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bib", default=str(ROOT / "paper" / "references.bib"))
    ap.add_argument("--out", default=str(ROOT / "results" / "reference_check.json"))
    a = ap.parse_args()
    entries = parse_bib(Path(a.bib).read_text(encoding="utf-8"))
    report, problems = [], 0
    for en in entries:
        doi = en.get("doi", "")
        aid = en.get("eprint", "")
        m = re.match(r"10\.48550/arxiv\.(.+)", doi, flags=re.I)
        if m:
            aid = aid or m.group(1)
        res: dict = {"key": en["key"], "doi": doi, "eprint": aid}
        if doi and not m:
            res["crossref"] = check_crossref(doi)
            if not res["crossref"]["found"]:
                res["crossref"] = check_datacite(doi)
                res["registry"] = "datacite" if res["crossref"]["found"] else None
            time.sleep(0.3)
        if aid:
            res["arxiv"] = check_arxiv(aid)
            time.sleep(3.1)  # arXiv API etiquette
        src = res.get("crossref") if res.get("crossref", {}).get("found") else res.get("arxiv")
        issues = []
        if not doi and not aid:
            issues.append("no DOI or arXiv ID")
        if doi and not m and not res.get("crossref", {}).get("found"):
            issues.append("DOI not found in Crossref or DataCite")
        if aid and not res.get("arxiv", {}).get("found"):
            issues.append("arXiv ID not found")
        if src and src.get("found"):
            ts = title_score(en.get("title", ""), src.get("title", ""))
            res["title_score"] = round(ts, 2)
            if ts < 0.6:
                issues.append(f"title mismatch ({ts:.2f}): {src.get('title')!r}")
            fam = first_family(en.get("author", ""))
            if fam and src.get("families") and not any(fam in f or f in fam for f in map(fold, src["families"]) if f):
                issues.append(f"first author {fam!r} not in {src['families'][:4]}")
            try:
                by = int(en.get("year", "0")[:4])
                if src.get("year") and abs(src["year"] - by) > 1:
                    issues.append(f"year {by} vs registered {src['year']}")
            except ValueError:
                pass
            if src.get("flags"):
                issues.append("FLAGGED: " + ", ".join(src["flags"]))
        res["issues"] = issues
        problems += bool(issues)
        report.append(res)
        status = "OK " if not issues else "!! "
        print(f"{status}{en['key']:<22} {'; '.join(issues)}", flush=True)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps({"entries": report, "num_entries": len(report), "num_with_issues": problems},
                                      indent=2), encoding="utf-8")
    print(f"\n{len(report)} entries, {problems} with issues -> {a.out}")


if __name__ == "__main__":
    main()
