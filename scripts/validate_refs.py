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


# "Smith J", "González Fernández L" - a surname of up to three capitalised
# words followed by initials.
AUTHOR_RE = re.compile(r"^(?:(?:van|der|den|de|von|la|le|du|da|di)\s+)*[A-ZÀ-Ý][\w'’\-]+(?:\s+(?:[A-ZÀ-Ý][\w'’\-]+|van|der|den|de|von|la|le|du|da|di)){0,3}\s+[A-ZÀ-Ý]{1,3}$")


def _looks_like_authors(s):
    """True when a bolded chunk is an author list rather than a title."""
    s = s.strip().rstrip(".")
    # "Anon" (LiverTox / drug monographs) and lower-case surname particles
    # ("van der Graaf PH") are authors too.  (2026-12-16 CTCL validation.)
    if s in ("Anon", "Anonymous"):
        return True
    if re.search(r"\bet\s+al\.?$", s):
        return True
    names = [n.strip() for n in re.split(r",|&", s) if n.strip()]
    if len(names) < 2:
        # A single bolded "Surname AB" is an author, not a title.  (Found
        # during the 2026-12-16 Cushing's-syndrome validation, where
        # single-author citations were all reported as mismatches.)
        return bool(AUTHOR_RE.match(s))
    # A real author list carries initials ("Kopetz S"); a title that starts
    # with comma-separated drug names ("Encorafenib, Binimetinib, and ...")
    # does not.  (Found during the 2026-12-16 colorectal-cancer validation.)
    if not any(re.search(r"\s[A-ZÀ-Ý]{1,3}$", n) for n in names):
        return False
    return sum(bool(AUTHOR_RE.match(n)) for n in names) >= max(2, len(names) - 1)


def _pick_title(parts, plain):
    """Choose the sentence-chunk that is the title.

    "Authors. Title. Journal. Year;vol:pages" normally puts the title second,
    but a citation written as "Authors (Year). Title." or one whose author
    chunk splits oddly leaves parts[1] as "(1990)" or a bare journal name,
    which is a useless search key.  Prefer the first chunk that is not an
    author list, not a bare year or volume string, and long enough to be a
    title; fall back to the old behaviour.
    """
    short = None
    for p in parts[1:]:
        if _looks_like_authors(p):
            continue
        words = re.findall(r"[A-Za-z]{3,}", p)
        if len(words) < 2:
            continue           # "(1990)", "92:34-48", "Allergy"
        if len(words) == 2:
            # A two-word chunk can be a real title ("Cushing's syndrome.",
            # the 2015 Lancet seminar) but is more often a journal name, so
            # keep it only as a fallback.  (2026-12-16 Cushing's validation.)
            if short is None:
                short = p
            continue
        return p
    return short or (parts[1] if len(parts) > 1 else plain)


def parse_refs(text):
    """Split the markdown into reference blocks.

    Most files number their references ("1. Author ..."), but about twenty
    write them as markdown bullets ("- Author ...") grouped under headings.
    Before 2026-12-17 the bullet files parsed to zero references and the
    script reported "0 verified" without ever contacting PubMed, so none of
    their PMIDs were ever checked.  (Found during the dravet-syndrome
    validation, where a 154-reference bullet file yielded three blocks, all
    of them stray prose.)  Bullets that carry a PubMed link are therefore
    parsed as references too, numbered in file order.
    """
    numbered = len(re.findall(r"(?m)^\s*\d+\.\s+\S", text))
    bulleted = len(re.findall(r"(?m)^\s*[-*]\s+.*pubmed\.ncbi\.nlm\.nih\.gov/\d+",
                              text))
    if bulleted > numbered:
        return _parse_bullets(text)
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
    return _blocks_to_refs(blocks)


def _parse_bullets(text):
    """Split a bullet-style reference file into blocks.

    A bullet runs until a blank line, a heading, a rule or a table row, so a
    citation wrapped over two lines is kept together.  Only bullets that
    carry a PubMed link are returned: these files also use bullets for prose
    notes ("There is no clobazam-free stiripentol trial."), which are not
    references and must not be reported as missing PMIDs.
    """
    blocks, cur = [], None
    for line in text.splitlines():
        m = re.match(r"^\s*[-*]\s+(.*)", line)
        if m:
            if cur:
                blocks.append(cur)
            cur = {"num": 0, "text": m.group(1), "bullet": True}
        elif cur is not None:
            if (not line.strip() or line.startswith("#")
                    or line.startswith("---") or line.startswith("|")):
                blocks.append(cur)
                cur = None
            else:
                cur["text"] += " " + line.strip()
    if cur:
        blocks.append(cur)
    keep = [b for b in blocks if PMID_RE.search(b["text"])]
    for i, b in enumerate(keep, 1):
        b["num"] = i
    return _blocks_to_refs(keep)


def _unlink(m):
    """Replace a markdown link with its anchor text when that text is the citation.

    Most files write "Author. Title. *Journal*. PMID: N" as plain text next to a
    bare or short link, so dropping the link entirely was safe.  About a dozen
    files instead wrap the *whole citation* in the link text
    ("[Goldstein JL, Brown MS. 1990. Regulation of the mevalonate pathway.
    *Nature*. PMID: 1969820](https://pubmed...)"), leaving only the indented
    italic annotation behind once the link was deleted.  The annotation was then
    compared with the PubMed title and every reference in the file was reported
    as a mismatch -- including the correct ones -- so the genuinely wrong PMIDs
    were invisible among them.  (Found during the 2026-12-18 dyslipidemia
    validation, where the file's 60 references scored 0/60 although many were
    right.)  Anchor text short enough to be a label ("PMID 12345", "link",
    "Sabatine 2017") is still dropped; only a run of words long enough to carry
    a title is kept.
    """
    anchor = m.group(0)[1:m.group(0).rindex("](")]
    if len(re.findall(r"[A-Za-z]{3,}", anchor)) >= 5:
        return " " + anchor + " "
    return ""


def _blocks_to_refs(blocks):
    refs = []
    for b in blocks:
        t = b["text"]
        pm = PMID_RE.search(t)
        nolink = re.sub(r"\[[^\]]*\]\([^)]*\)", _unlink, t)
        # Some files write the link bare rather than as [text](url); left in,
        # the URL survives the sentence split and is picked as the title.
        nolink = re.sub(r"<?https?://\S+", "", nolink)
        # The library writes the title inside **bold** markers.  When that is
        # present it is far more reliable than splitting the citation on
        # sentence boundaries, which trips over "Clinical practice.", "[The ...]"
        # and abbreviated journal names.
        bold = re.search(r"\*\*(.+?)\*\*", nolink, re.S)
        # ...but a few files bold the *author list* instead of the title
        # ("**Zuberbier T, Abuzakouk M, et al.** The international ...").
        # Taking that as the title compares an author list with a PubMed
        # title and flags every reference in the file.  (Found during the
        # 2026-12-15 chronic-urticaria validation, where all 45 correct
        # references were reported as mismatches.)  An author list is
        # recognised by ending in "et al." or by being a run of
        # "Surname AB" initial-groups.
        if bold and _looks_like_authors(bold.group(1).strip()):
            bold = None
        # ...and a few files bold the *journal* instead of the title
        # ("Riordan JR et al. Identification of the cystic fibrosis gene.
        # **Science** 1989;245:1066-1073.").  Taking that as the title
        # compares a journal name with a PubMed title and flags every
        # reference in the file.  (Found during the 2026-12-17 cystic-fibrosis
        # validation, where all 53 references were reported as mismatches.)
        # The signature is a bold chunk followed directly by the
        # "Year;volume:pages" tail; a bolded *title* is followed by the
        # journal name or by a period first.
        if bold and re.match(r"\s*\(?(?:19|20)\d{2}[a-z]?\)?\s*[;:,]",
                             nolink[bold.end():]):
            bold = None
        # When the bold chunk is the author list, several files put the title
        # in single-asterisk italics right after the year ("**Lowe MN &
        # Plosker GL** (2000).
        # *Bexarotene*. Am J Clin Dermatol ...").  A one-word title like that
        # is otherwise skipped by _pick_title and the journal is compared
        # instead.  (Found during the 2026-12-16 cutaneous-T-cell-lymphoma
        # validation, where 15 correct single-word-title PMIDs were flagged.)
        ital = None
        if bold is None:
            # only an italic chunk that directly follows "(Year)." is a title;
            # elsewhere the library italicises the journal.
            ital = re.search(r"\((?:19|20)\d{2}[a-z]?\)\.?\s*\*(?!\*)([^*]+?)\*(?!\*)", nolink)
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
        # Everything from the "PMID" marker onwards is the identifier plus, in
        # the files that carry one, the indented annotation; and the chunk
        # directly before it is the journal name.  Both are poor title
        # candidates, and the journal wins outright whenever the real title is
        # only two words ("Familial hypercholesterolaemia." compared against
        # "Nat Rev Dis Primers").  (Found during the 2026-12-18 dyslipidemia
        # validation.)  Trim them before the sentence split; keep the full text
        # when trimming would leave too little to work with.
        title_src = plain
        _mp = re.search(r"\bPMID\b", plain)
        if _mp:
            _head = [p.strip() for p in re.split(r"\.\s+", plain[:_mp.start()])
                     if p.strip()]
            if len(_head) >= 4:
                title_src = ". ".join(_head[:-1]) + "."
        parts = [p.strip() for p in re.split(r"\.\s+", title_src) if p.strip()]
        # The bullet files put the title in single-asterisk italics
        # ("Author X et al. *Title.* Journal Year. [PMID n](...)").  Using it
        # directly beats the sentence split, which breaks any title that
        # contains ". " -- a colon-and-period subtitle, "Fig. 2", "i.v." and
        # so on.
        bull = None
        if b.get("bullet") and not bold:
            cand = re.search(r"\*(?!\*)([^*]{10,})\*(?!\*)", nolink)
            if (cand and len(re.findall(r"[A-Za-z]{3,}", cand.group(1))) >= 3
                    and not _looks_like_authors(cand.group(1))):
                bull = cand.group(1).strip()
        if bold:
            title = bold.group(1).strip()
        elif bull:
            title = bull
        elif ital and re.search(r"[A-Za-z]{3,}", ital.group(1)):
            title = ital.group(1).strip()
        else:
            title = _pick_title(parts, plain)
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
