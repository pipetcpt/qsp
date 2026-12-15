#!/usr/bin/env python3
"""Verify PubMed links in a QSP model reference file against PubMed E-utilities.

For every numbered reference that carries a pubmed.ncbi.nlm.nih.gov/<PMID> link
the script fetches the PubMed record and compares its title with the cited title.
When they disagree (or a reference has no PMID) it searches PubMed by title and
proposes the PMID whose title matches best.

Usage:
    python3 scripts/validate_refs.py <disease-dir>/<abbr>_references.md [--json out.json]

Exit status is 0 when every linked PMID matches its cited title, 1 otherwise.
The script only reports; corrections are applied by hand after review.
"""
import difflib
import json
import re
import sys
import time
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
PMID_RE = re.compile(r"pubmed\.ncbi\.nlm\.nih\.gov/(\d+)")


def _get(url, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                return r.read().decode()
        except Exception:  # network hiccup / 429
            time.sleep(1.5 * (i + 1))
    raise RuntimeError("E-utilities request failed: " + url)


def esummary(pmids):
    out = {}
    pmids = list(pmids)
    for i in range(0, len(pmids), 150):
        chunk = ",".join(pmids[i:i + 150])
        d = json.loads(_get(EUTILS + "esummary.fcgi?db=pubmed&retmode=json&id=" + chunk))["result"]
        for u in d.get("uids", []):
            out[u] = d[u]
        time.sleep(0.4)
    return out


def esearch(term, n=5):
    q = urllib.parse.quote(term)
    d = json.loads(_get(EUTILS + f"esearch.fcgi?db=pubmed&retmode=json&retmax={n}&term={q}"))
    time.sleep(0.4)
    return d["esearchresult"].get("idlist", [])


def norm(s):
    s = re.sub(r"<[^>]+>", "", s or "").lower()
    s = re.sub(r"[^a-z0-9 ]+", " ", s)
    return re.sub(r"\s+", " ", s).strip()


def sim(a, b):
    """Max of sequence ratio and word containment (handles 'Clinical practice.' prefixes
    and abbreviated subtitles)."""
    na, nb = norm(a), norm(b)
    if not na or not nb:
        return 0.0
    ratio = difflib.SequenceMatcher(None, na, nb).ratio()
    wa, wb = set(na.split()), set(nb.split())
    cont = len(wa & wb) / max(1, min(len(wa), len(wb)))
    return max(ratio, cont if min(len(wa), len(wb)) >= 3 else 0.0)


def _is_author_list(s):
    """True when a bolded citation chunk is an author list rather than a title."""
    s = re.sub(r"<[^>]+>", "", s or "").strip().rstrip(".")
    if not s:
        return False
    if re.search(r"\bet\s+al\b", s):
        return True
    # Collective/group authorship ("EVAR Trial Participants.", "... Study Group")
    if re.search(r"\b(Investigators|Participants|Collaborators|Collaboration|Group|Consortium|Committee|Network|Trialists)$", s):
        return True
    chunks = [c.strip() for c in s.split(",") if c.strip()]
    if len(chunks) < 1:
        return False
    # "Surname AB" / "Surname van der AB" / "Surname A-B"
    pat = re.compile(r"^[A-Z][\w'\-\u00C0-\u024F]+(?:\s+[a-z]{2,4})*\s+[A-Z][A-Za-z\-]{0,3}$")
    hits = sum(1 for c in chunks if pat.match(c))
    return hits >= max(1, int(0.6 * len(chunks)))


def parse_refs(text):
    """Split the markdown into reference blocks that start with 'N. '."""
    blocks, cur = [], None
    for line in text.splitlines():
        m = re.match(r"^\s*(\d+)\.\s+(.*)", line)
        if m:
            if cur:
                blocks.append(cur)
            cur = {"num": int(m.group(1)), "text": m.group(2)}
        elif cur is not None:
            if line.startswith("#") or line.startswith("---") or line.startswith("|"):
                blocks.append(cur)
                cur = None
            else:
                cur["text"] += " " + line.strip()
    if cur:
        blocks.append(cur)
    refs = []
    for b in blocks:
        t = b["text"]
        pm = PMID_RE.search(t)
        nolink = re.sub(r"\[[^\]]*\]\([^)]*\)", "", t)
        # The library writes the title inside **bold** markers.  When that is
        # present it is far more reliable than splitting the citation on
        # sentence boundaries, which trips over "Clinical practice.", "[The ...]"
        # and abbreviated journal names.
        bold = re.search(r"\*\*(.+?)\*\*", nolink, re.S)
        # Two conventions live side by side in this library: some files bold the
        # TITLE, others bold the AUTHOR LIST ("**Kent KC.** Abdominal aortic
        # aneurysms. *N Engl J Med*. 2014;...").  Taking the bold group blindly
        # made the author list the "cited title", so every reference in an
        # author-bold file was reported as a mismatch (0/55 on the already
        # verified abdominal-aortic-aneurysm file).  (Found during the
        # 2026-12-15 chronic-urticaria validation.)  When the bold group looks
        # like an author list, the title is the text between it and the
        # italicised journal name.
        if bold and _is_author_list(bold.group(1)):
            after = nolink[bold.end():]
            jm = re.search(r"\*[^*]+\*", after)
            cand = (after[:jm.start()] if jm else after).replace("**", "").strip()
            cand = cand.strip(" .;,")
            bold = None if not cand else re.match(r"(?s)(.+)", cand)
        plain = nolink.replace("**", "").replace("*", "")
        # Collapse "et al." before the sentence split below: the period in "al."
        # creates a spurious chunk, so the title is read as "(2012)" and every
        # multi-author citation is reported as a mismatch even when its PMID is
        # correct.  (Found during the 2026-12-15 chronic-pyelonephritis
        # validation, where 27 of 60 correct references were flagged this way.)
        # It must become a period, not nothing: "Humbert M, et al. Title." would
        # otherwise collapse to "Humbert M Title." and the *journal* would be
        # read as the title.  (Found during the 2026-12-15 CTEPH validation,
        # where this flagged 20 of 60 correct references.)
        plain = re.sub(r",?\s+et\s+al\.", ".", plain)
        # "Authors. Title. Journal. Year;..." -> title is the 2nd sentence-ish chunk
        parts = [p.strip() for p in re.split(r"\.\s+", plain) if p.strip()]
        title = bold.group(1).strip() if bold else (parts[1] if len(parts) > 1 else plain)
        first_author = re.split(r"[ ,]", parts[0].strip())[0] if parts else ""
        year = re.search(r"\b(19|20)\d{2}\b", plain)
        refs.append({"num": b["num"], "pmid": pm.group(1) if pm else None, "title": title,
                     "author": first_author, "year": year.group(0) if year else None,
                     "raw": plain[:200]})
    return refs


def find_pmid(ref):
    words = re.findall(r"[A-Za-z0-9\-]+", ref["title"])
    words = [w for w in words if len(w) > 3][:9]
    cands = []
    if words:
        cands += esearch(" AND ".join(f"{w}[ti]" for w in words))
    if not cands and words:
        cands += esearch(" ".join(words[:6]) + (f" AND {ref['author']}[au]" if ref["author"] else ""))
    if not cands:
        return None, 0.0, None
    summ = esummary(cands)
    best = max(cands, key=lambda c: sim(ref["title"], summ.get(c, {}).get("title", "")))
    return best, sim(ref["title"], summ[best]["title"]), summ[best]


def main():
    path = sys.argv[1]
    refs = parse_refs(open(path, encoding="utf-8").read())
    summ = esummary([r["pmid"] for r in refs if r["pmid"]])
    report, bad = [], 0
    for r in refs:
        rec = summ.get(r["pmid"], {}) if r["pmid"] else {}
        s = sim(r["title"], rec.get("title", "")) if rec else 0.0
        status = "OK" if s >= 0.75 else ("NO_PMID" if not r["pmid"] else "MISMATCH")
        entry = dict(r, status=status, score=round(s, 2), pubmed_title=rec.get("title"))
        if status != "OK":
            bad += 1
            best, bs, brec = find_pmid(r)
            entry.update(suggest=best, suggest_score=round(bs, 2),
                         suggest_title=(brec or {}).get("title"),
                         suggest_cite=(f"{(brec or {}).get('sortfirstauthor')} {(brec or {}).get('pubdate','')[:4]} "
                                       f"{(brec or {}).get('source')}" if brec else None))
        report.append(entry)
        flag = "  " if status == "OK" else "!!"
        print(f"{flag} [{r['num']:>3}] {status:<8} pmid={r['pmid']} score={entry['score']}")
        if status != "OK":
            print(f"       cited : {r['title'][:100]}")
            print(f"       pubmed: {(entry['pubmed_title'] or '')[:100]}")
            print(f"       best  : {entry.get('suggest')} ({entry.get('suggest_score')}) "
                  f"{(entry.get('suggest_title') or '')[:90]} | {entry.get('suggest_cite')}")
    n = len(refs)
    print(f"\n{n - bad}/{n} references verified; {bad} need attention")
    if "--json" in sys.argv:
        json.dump(report, open(sys.argv[sys.argv.index("--json") + 1], "w"), indent=1)
    sys.exit(0 if bad == 0 else 1)


if __name__ == "__main__":
    main()
