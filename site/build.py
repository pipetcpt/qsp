#!/usr/bin/env python3
"""Build the public website of the QSP Disease Model Library.

    python3 site/build.py                  # writes _site/
    python3 site/build.py --out /tmp/www   # somewhere else
    python3 site/build.py --skip-images    # HTML only, for quick copy edits

The result is published on GitHub Pages from the gh-pages branch, either by
GitHub Actions (.github/workflows/pages.yml) or by hand with site/deploy.sh.

Everything is read from the repository itself: the model folders, git history
(dates), the rendered maps (statistics and thumbnails), the model code
(the drugs each model names) and validation.md (which models have been
re-validated). Drugs are matched against site/drugs.json, a lexicon of drug
names with their WHO ATC codes made by site/make_drugs.py. Two inputs are
hand-written: site/taxonomy.json, the therapeutic
areas, groups and disease types, and site/models_en.json, which gives each
model its English name, abbreviation, one-sentence summary and place in that
taxonomy. A model missing from models_en.json is still published, with a
fallback name, no summary and an area taken from the README gallery table;
the build prints a warning.

Needs Python 3.9+ and Pillow (pip install pillow).
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import html
import json
import os
import re
import shutil
import subprocess
import sys
import unicodedata
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SITE_SRC = ROOT / "site"
REPO = "pipetcpt/qsp"
REPO_URL = f"https://github.com/{REPO}"
RAW_URL = f"https://raw.githubusercontent.com/{REPO}/main"
SITE_URL = os.environ.get("SITE_URL", "https://qsp.pipetmps.com").rstrip("/")
PIPETMPS_URL = "https://pipetmps.com/"
VALIDATION_LOG = ROOT / "validation.md"

NOT_MODELS = {"site", "docs", "scripts", "talks", "presentation", "_site", "node_modules"}

# Classification: therapeutic areas and their groups, disease types and drug
# classes. Each model's area, group, types and rare flag are set in models_en.json.
TAXONOMY = json.loads((SITE_SRC / "taxonomy.json").read_text(encoding="utf-8"))
AREAS = {a["slug"]: a for a in TAXONOMY["areas"]}
AREA_ORDER = list(AREAS)
GROUPS = {(a["slug"], g["slug"]): g for a in TAXONOMY["areas"] for g in a["groups"]}
GROUP_ORDER = {key: i for i, key in enumerate(GROUPS)}
TYPES = {t["slug"]: t for t in TAXONOMY["types"]}
THERAPIES = {t["slug"]: t for t in TAXONOMY["therapies"]}
RARE = TAXONOMY["rare"]

# Drugs: a lexicon of drug names with their WHO ATC codes (site/drugs.json, made by site/make_drugs.py).
DRUGS_FILE = SITE_SRC / "drugs.json"
DRUGS_DATA = json.loads(DRUGS_FILE.read_text(encoding="utf-8")) if DRUGS_FILE.exists() else {"atc": {}, "drugs": {}}
DRUGS: dict[str, dict] = DRUGS_DATA["drugs"]
ATC: dict[str, str] = DRUGS_DATA["atc"]
NOT_ATC = "-"  # group of drugs that have no ATC code yet
# A term that names a body substance as well as a drug (insulin, norepinephrine ...) counts only when a dose sits
# within DOSE_SPAN words of it: a dosing word, or an amount unit that is not part of a concentration (mg/dL, ng/mL).
DOSE_SPAN = 3
DOSE_WORDS = {"dose", "doses", "dosed", "dosing", "infusion", "infusions", "infused", "inf", "bolus", "regimen", "drip",
              "replacement", "exogenous", "depot", "administered", "administration", "injection", "injections",
              "injected", "patch", "gel", "tablet", "tablets", "iv", "sc", "im", "oral", "inhaled", "supplement",
              "supplementation", "therapy", "treatment", "amt"}
DOSE_UNITS = {"mg", "mcg", "ug", "iu", "g"}
CONCENTRATION = {"l", "dl", "ml"}
PER = {"kg", "min", "h", "hr", "hour", "day", "d", "wk", "week", "m2", "dose"}  # mg/kg, ug/min, mg/day ...
NOT_A_DOSE = {"response", "responses", "dependent", "dependence", "effect", "finding"}  # dose-response ...

# Used only when a model has no area in models_en.json: README gallery category -> area.
FALLBACK_AREA = {
    "감염": "infect", "근골격·신경근육": "msk", "기타": "critical", "내분비·대사": "endo",
    "면역결핍": "immuno", "부인·생식": "women", "소화기·간담도": "gi", "신경": "neuro",
    "신생아·소아": "neo", "신장·비뇨": "kidney", "심혈관": "cardio", "안과": "eye",
    "알레르기": "immuno", "자가면역·류마티스": "immuno", "정신·신경": "psych", "종양": "onc",
    "중독·환경": "critical", "피부": "derm", "혈관염": "immuno", "혈액": "heme",
    "호흡기": "resp", "희귀·유전": "inborn",
}

# Drug classes recognised in the model code by their INN stem.
THERAPY_RX = {k: re.compile(v) for k, v in {
    "mab": r"\b[a-z]{3,}mab\b",
    "fusion": r"\b[a-z]{3,}cept\b",
    "inhibitor": r"\b[a-z]{3,}(?:nib|zomib|parib|ciclib|lisib|sertib|coxib|rasib|resib|glusib|spladib|trapib|degib|tegib)\b",
    "peptide": (r"\b[a-z]{3,}(?:tide|relin|relix|tocin|pressin)\b"
                r"|\binsulin (?:glargine|degludec|lispro|aspart|detemir|icodec|glulisine|efsitora)\b"),
    "oligo": r"\b[a-z]{3,}(?:siran|rsen)\b",
    "enzyme": (r"\b[a-z]{4,}ase (?:alfa|beta)\b|\b(?:rasburicase|pegloticase|asparaginase|pegaspargase|alteplase|"
               r"tenecteplase|reteplase|urokinase|imiglucerase|velaglucerase|taliglucerase|laronidase|idursulfase|"
               r"elosulfase|galsulfase|vestronidase|olipudase|pegvaliase|imlifidase|glucarpidase|pegargiminase|"
               r"sebelipase|cerliponase|avalglucosidase|alglucosidase|cipaglucosidase|agalsidase|pegunigalsidase|"
               r"asfotase|dornase)\b"),
    "genecell": (r"\b[a-z]{4,}gene [a-z]{4,}(?:vec|cel)\b|\b[a-z]{4,}(?:leucel|temcel|parvovec|repvec|denovec)\b"
                 r"|\b[a-z]{5,}gene\b"),
}.items()}
NOT_DRUGS = {
    "concept", "intercept", "yintercept", "xintercept", "accept", "except", "percept", "precept", "recept",
    "oxytocin", "vasopressin", "streptozotocin", "petersen", "pedersen", "andersen", "jespersen", "iversen",
    "halvorsen", "gundersen", "pettersen", "sandersen", "transgene", "oncogene", "protooncogene", "atrogene",
    "glucogene", "benegene", "antigene", "pathogene",
}

e = html.escape
WARNINGS: list[str] = []
VALIDATION: dict[str, str] = {}  # start date and next folder in the queue, from validation.md


def warn(msg: str) -> None:
    WARNINGS.append(msg)
    print(f"WARN {msg}", file=sys.stderr)


# --------------------------------------------------------------------------
# Reading the repository
# --------------------------------------------------------------------------

def first(folder: Path, patterns: list[str]) -> Path | None:
    for pat in patterns:
        hits = sorted(folder.glob(pat))
        if hits:
            return hits[0]
    return None


def find_files(folder: Path) -> dict[str, Path | None]:
    return {
        "dot": first(folder, ["*_qsp_model.dot", "*_qsp.dot", "*.dot"]),
        "svg": first(folder, ["*_qsp_model.svg", "*_qsp.svg", "*.svg"]),
        "png": first(folder, ["*_qsp_model.png", "*_qsp.png", "*.png"]),
        "model": first(folder, ["*_mrgsolve_model.R", "*mrgsolve*.R", "*_model.R"]),
        "shiny": first(folder, ["*_shiny_app.R", "shiny_app/app.R", "app.R", "*shiny*.R"]),
        "refs": first(folder, ["*_references.md", "*reference*.md"]),
        "readme": first(folder, ["README.md"]),
        "vreport": first(folder, ["*_validation_report.md"]),
        "vscript": first(folder, ["*_validation.R"]),
        "voutput": first(folder, ["*_validation_output.txt"]),
        "calib": first(folder, ["*_calibration.csv"]),
    }


def model_folders() -> list[Path]:
    out = []
    for p in sorted(ROOT.iterdir()):
        if not p.is_dir() or p.name.startswith((".", "_")) or p.name in NOT_MODELS:
            continue
        f = find_files(p)
        if f["dot"] or f["model"]:
            out.append(p)
    return out


def readme_rows() -> dict[str, dict]:
    """Category, Korean name, subtitle and file abbreviation from the README gallery table."""
    rows = {}
    text = (ROOT / "README.md").read_text(encoding="utf-8")
    for line in text.splitlines():
        if not re.match(r"^\|\s*\d+\s*\|", line):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) < 5:
            continue
        m = re.search(r"\]\(([^)/]+)/?\)", cells[2])
        if not m:
            continue
        ko = re.search(r"\[\*\*(.+?)\*\*", cells[2])
        sub = re.search(r"<sub>(.*?)</sub>", cells[2])
        alt = re.search(r'alt="([^"]*)"', cells[3])
        rows[m.group(1)] = {
            "category_ko": cells[1],
            "name_ko": ko.group(1) if ko else "",
            "subtitle": sub.group(1) if sub else "",
            "abbr": alt.group(1) if alt else "",
        }
    return rows


def md_cells(line: str) -> list[str]:
    """Cells of one markdown table row; an escaped pipe (\\|) stays inside its cell."""
    return [c.strip().replace("\\|", "|") for c in re.split(r"(?<!\\)\|", line.strip().strip("|"))]


def md_inline(text: str, code: bool = True) -> str:
    """A markdown table cell as HTML (or plain text): `code` kept, emphasis and links reduced to their text."""
    text = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", text)
    out = []
    for part in re.split(r"(`[^`]+`)", text):
        if len(part) > 1 and part[0] == part[-1] == "`":
            out.append(f"<code>{e(part[1:-1])}</code>" if code else part[1:-1])
            continue
        part = re.sub(r"\*\*(.+?)\*\*", r"\1", part)
        part = re.sub(r"(?<![\w*])\*(?=\S)(.+?)(?<=\S)\*(?![\w*])", r"\1", part)
        out.append(e(part) if code else part)
    return "".join(out)


VERDICT_RX = re.compile(r"^\s*([A-Za-z]+)\s*(?:→|->)\s*([A-Za-z]+)\s*(?:\((v\d+)\))?")


def read_validation(slugs: set[str]) -> tuple[dict[str, dict], dict]:
    """Records of validation.md by model folder, and the log's start date and next folder in the queue.

    The "Validated by" column is read only to tell whether two sessions checked the model; it is not published.
    """
    text = read(VALIDATION_LOG) if VALIDATION_LOG.exists() else ""
    meta = {"start": "", "next": ""}
    m = re.search(r"From (\d{4}-\d{2}-\d{2})", text)
    if m:
        meta["start"] = m.group(1)
    m = re.search(r"Next in queue[^`\n]*`([^`/]+)/?`", text)
    if m and m.group(1) in slugs:
        meta["next"] = m.group(1)
    records: dict[str, dict] = {}
    for line in text.splitlines():
        if not re.match(r"^\|\s*\d+\s*\|", line):
            continue
        cells = md_cells(line)
        if len(cells) < 7:
            warn(f"validation.md: row '{cells[0]}' has {len(cells)} cells, expected 7")
            continue
        num, date, model, by, verdict, findings, report = cells[:7]
        sm = re.search(r"`([^`/]+)/?`", model)
        if not sm or sm.group(1) not in slugs:
            warn(f"validation.md: row {num} names no model folder ({model})")
            continue
        vm = VERDICT_RX.match(verdict)
        if not vm or not re.fullmatch(r"\d{4}-\d{2}-\d{2}", date):
            warn(f"validation.md: row {num} has an unreadable date or verdict ({date} / {verdict})")
            continue
        rm = re.search(r"\]\(([^)\s]+)\)", report)
        rpath = rm.group(1) if rm and (ROOT / rm.group(1)).is_file() else None
        if rm and not rpath:
            warn(f"validation.md: row {num} links a report that does not exist ({rm.group(1)})")
        records[sm.group(1)] = {  # a later row for the same model replaces an earlier one
            "n": int(num), "date": date, "before": vm.group(1).title(), "after": vm.group(2).title(),
            "version": vm.group(3) or "", "findings": findings, "report": rpath,
            "sessions": 2 if re.search(r"two (?:independent )?sessions", by, re.I) else 1,
        }
    return records, meta


def git(*args: str) -> str:
    try:
        return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=True).stdout
    except (subprocess.CalledProcessError, FileNotFoundError):
        return ""


def git_dates() -> tuple[dict[str, int], dict[str, int]]:
    """Unix time each model folder was first added, and last changed."""
    added: dict[str, int] = {}
    out = git("log", "--diff-filter=A", "--format=@%at", "--name-only", "--", ":(glob)*/README.md")
    ts = 0
    for line in out.splitlines():
        if line.startswith("@"):
            ts = int(line[1:])
        elif line.strip():
            added[line.split("/")[0]] = ts  # log runs newest first: the last write is the first add
    updated: dict[str, int] = {}
    out = git("log", "--format=@%at", "--name-only")
    for line in out.splitlines():
        if line.startswith("@"):
            ts = int(line[1:])
        elif "/" in line:
            updated.setdefault(line.split("/")[0], ts)
    return added, updated


def blob_ids() -> dict[str, str]:
    ids = {}
    for line in git("ls-files", "-s").splitlines():
        meta, _, path = line.partition("\t")
        parts = meta.split()
        if len(parts) >= 2:
            ids[path] = parts[1]
    return ids


def read(path: Path | None) -> str:
    if not path:
        return ""
    return path.read_text(encoding="utf-8", errors="ignore")


def count_refs(text: str) -> int:
    pmids = set(re.findall(r"pubmed\.ncbi\.nlm\.nih\.gov/(\d+)", text)) | set(re.findall(r"PMID[:\s]*(\d{6,9})", text))
    searches = set(re.findall(r"pubmed\.ncbi\.nlm\.nih\.gov/\?term=([^)\s>\"]+)", text))
    dois = set(re.findall(r"doi\.org/(10\.[^\s)>\"]+)", text, flags=re.I))
    numbered = sum(1 for l in text.splitlines() if re.match(r"^\s*\d+[.)]\s+\S", l))
    return max(len(pmids | searches), len(dois), numbered)


def model_stats(files: dict[str, Path | None]) -> dict[str, int]:
    svg = read(files["svg"])
    code = read(files["model"])
    return {
        "nodes": svg.count('class="node"'),
        "edges": svg.count('class="edge"'),
        "clusters": svg.count('class="cluster"'),
        "states": len(set(re.findall(r"dxdt_([A-Za-z0-9_.]+)", code))),
        "refs": count_refs(read(files["refs"])),
    }


def slug_of(text: str) -> str:
    s = unicodedata.normalize("NFKD", text).encode("ascii", "ignore").decode().lower()
    return re.sub(r"[^a-z0-9]+", "-", s).strip("-")


def search_key(*parts: str) -> str:
    s = " ".join(p for p in parts if p)
    s = unicodedata.normalize("NFKD", s)
    s = "".join(ch for ch in s if not unicodedata.combining(ch))
    return re.sub(r"\s+", " ", s.lower()).strip()


def fmt_date(ts: int | None) -> str:
    if not ts:
        return ""
    d = dt.datetime.fromtimestamp(ts, dt.timezone.utc)
    return f"{d.day} {d.strftime('%B %Y')}"


def day(iso: str) -> str:
    """2026-12-09 -> 9 December 2026."""
    if not iso:
        return ""
    d = dt.date.fromisoformat(iso)
    return f"{d.day} {d.strftime('%B %Y')}"


def iso_date(ts: int | None) -> str:
    return dt.datetime.fromtimestamp(ts, dt.timezone.utc).strftime("%Y-%m-%d") if ts else ""


def therapies(code: str) -> dict[str, list[str]]:
    """Targeted drugs named in a model's code, by class (INN stem: -mab, -cept, -ib, -tide, -siran ...)."""
    text = re.sub(r"\\[ntr]", " ", code.lower())  # "\nrituximab" inside an R string
    out = {}
    for cls, rx in THERAPY_RX.items():
        names = {m.group(0) for m in rx.finditer(text)}
        names = {n for n in names if n not in NOT_DRUGS and not n.endswith(("peptide", "nucleotide", "ghrelin"))}
        multi = [n for n in names if " " in n]  # "voretigene neparvovec" covers "voretigene"
        names = {n for n in names if " " in n or not any(n in x.split() for x in multi)}
        if names:
            out[cls] = sorted(names)
    return out


def words_of(text: str) -> list[str]:
    text = re.sub(r"\\[ntr]", " ", text.lower()).replace("µ", "u").replace("μ", "u")
    return re.sub(r"[^a-z0-9]+", " ", text).split()


def drug_terms() -> tuple[dict[str, list[tuple[str, bool]]], set[str], int]:
    """Term (lower-case words) -> [(drug key, needs a dose nearby)], first words of terms, longest term."""
    index: dict[str, list[tuple[str, bool]]] = {}
    for key, d in DRUGS.items():
        ctx = set(d.get("context", []))
        for t in d["terms"]:
            index.setdefault(t, []).append((key, t in ctx))
    for t in DRUGS_DATA.get("block", []):  # phrases such as "insulin resistance" that only look like a drug
        index.setdefault(t, [])
    return index, {t.split()[0] for t in index}, max((len(t.split()) for t in index), default=1)


TERM_INDEX, TERM_FIRST, TERM_LEN = drug_terms()


def scan_terms(words: list[str]):
    """Longest-match scan: yields (term, start, end) for each term found, so "insulin glargine" is not also "insulin"."""
    i, n = 0, len(words)
    while i < n:
        if words[i] in TERM_FIRST:
            for k in range(min(TERM_LEN, n - i), 0, -1):
                t = " ".join(words[i:i + k])
                if t in TERM_INDEX:
                    yield t, i, i + k
                    i += k
                    break
            else:
                i += 1
        else:
            i += 1


def is_dose(words: list[str], j: int) -> bool:
    """A dosing word, or an amount that is not a concentration: a unit with a number before it or a rate after it
    (mg/kg, ug/min). Before the name only the word right next to it counts ("ug noradrenaline"), since an amount
    further back belongs to another drug ("HCQ 400 mg/d reduces calcitriol")."""
    w, nxt = words[j], words[j + 1] if j + 1 < len(words) else ""
    if w in DOSE_WORDS:
        return not (w.startswith("dos") and nxt in NOT_A_DOSE)
    if w not in DOSE_UNITS or nxt in CONCENTRATION:
        return False
    number = j > 0 and words[j - 1].isdigit()
    return number or (w != "g" and nxt in PER)


def dosed_near(words: list[str], start: int, end: int) -> bool:
    before = range(max(0, start - DOSE_SPAN), start)
    after = range(end, min(len(words), end + DOSE_SPAN))
    return (any(is_dose(words, j) and (words[j] in DOSE_WORDS or j == start - 1) for j in before)
            or any(is_dose(words, j) for j in after))


def find_drugs(code: str) -> dict[str, int]:
    """Drugs named in a model's code, with the number of mentions."""
    out: dict[str, int] = {}
    for line in code.splitlines():
        words = words_of(line)
        for t, start, end in scan_terms(words):
            for key, ctx in TERM_INDEX[t]:
                if ctx and not dosed_near(words, start, end):
                    continue
                out[key] = out.get(key, 0) + 1
    return out


def classify(slug: str, en: dict, cat_ko: str) -> dict:
    """Area, group, types and rare flag from models_en.json, checked against taxonomy.json."""
    area = en.get("area", "")
    if area not in AREAS:
        fallback = FALLBACK_AREA.get(cat_ko, AREA_ORDER[0])
        warn(f"{slug}: area '{area}' is not in site/taxonomy.json; using '{fallback}'")
        area = fallback
    group = en.get("group", "")
    if (area, group) not in GROUPS:
        warn(f"{slug}: group '{group}' is not a group of area '{area}'; listed as not yet grouped")
        group = ""
    types = []
    for t in en.get("types", []):
        if t in TYPES:
            types.append(t)
        else:
            warn(f"{slug}: disease type '{t}' is not in site/taxonomy.json; ignored")
    return {
        "area": area, "area_name": AREAS[area]["name"],
        "group": group, "group_name": GROUPS[(area, group)]["name"] if group else "Not yet grouped",
        "types": types, "rare": bool(en.get("rare")),
    }


def collect() -> list[dict]:
    english = json.loads((SITE_SRC / "models_en.json").read_text(encoding="utf-8"))
    table = readme_rows()
    added, updated = git_dates()
    now = int(dt.datetime.now(dt.timezone.utc).timestamp())
    folders = model_folders()
    records, meta = read_validation({f.name for f in folders})
    VALIDATION.update(meta)
    models = []
    for folder in folders:
        slug = folder.name
        files = find_files(folder)
        row = table.get(slug, {})
        en = english.get(slug)
        if not en:
            warn(f"{slug}: no entry in site/models_en.json; using a fallback name and no summary")
            sub = row.get("subtitle", "").split(" · ")[0].strip()
            en = {"name": sub or slug.replace("-", " ").title(), "abbr": row.get("abbr", "").upper(), "summary": ""}
        rx = therapies(read(files["model"]))
        found = find_drugs(read(files["model"]) + "\n" + read(files["shiny"]))
        valid = records.get(slug)
        if valid and valid["report"]:
            files["vreport"] = ROOT / valid["report"]
        models.append({
            "slug": slug,
            "name": en["name"],
            "abbr": en.get("abbr", ""),
            "summary": en.get("summary", ""),
            "name_ko": row.get("name_ko", ""),
            **classify(slug, en, row.get("category_ko", "")),
            "rx": rx,
            "drugs": sorted(found, key=lambda k: (-found[k], DRUGS[k]["name"].lower())),
            "drug_n": found,
            "valid": valid,
            "files": {k: (v.relative_to(ROOT).as_posix() if v else None) for k, v in files.items()},
            "stats": model_stats(files),
            "added": added.get(slug, now),
            "updated": updated.get(slug, added.get(slug, now)),
        })
    models.sort(key=lambda m: m["name"].lower())
    return models


def by_area(m: dict) -> tuple:
    """Sort key: area, then group, in taxonomy order, then name."""
    return (AREA_ORDER.index(m["area"]), GROUP_ORDER.get((m["area"], m["group"]), 10_000), m["name"].lower())


# --------------------------------------------------------------------------
# Images
# --------------------------------------------------------------------------

THUMB_BOX = (640, 400)
TILE_SIZE = 320
# Bump a version to regenerate that kind of image for every model.
IMAGE_KINDS = {"thumb": "1", "tile": "3"}


def _flatten(im):
    if im.mode in ("RGBA", "LA") or (im.mode == "P" and "transparency" in im.info):
        im = im.convert("RGBA")
        from PIL import Image
        flat = Image.new("RGB", im.size, (255, 255, 255))
        flat.paste(im, mask=im.getchannel("A"))
        return flat
    return im.convert("RGB")


def _densest_square(im, side: int) -> tuple[int, int]:
    """Top-left corner of the side x side window holding the most ink and colour."""
    w, h = im.size
    f = max(1, max(w, h) // 360)
    small = im.reduce(f) if f > 1 else im
    sw, sh = small.size
    ink = [255 - v for v in small.convert("L").getdata()]
    sat = list(small.convert("HSV").getchannel("S").getdata())
    score = [a + b for a, b in zip(ink, sat)]
    # Summed-area table.
    sat_tab = [[0] * (sw + 1) for _ in range(sh + 1)]
    for y in range(sh):
        run = 0
        row, prev = sat_tab[y + 1], sat_tab[y]
        base = y * sw
        for x in range(sw):
            run += score[base + x]
            row[x + 1] = prev[x + 1] + run
    k = max(1, side // f)
    k = min(k, sw, sh)
    step = max(1, k // 10)
    best, bx, by = -1, 0, 0
    for y in range(0, sh - k + 1, step):
        for x in range(0, sw - k + 1, step):
            t = sat_tab[y + k][x + k] - sat_tab[y][x + k] - sat_tab[y + k][x] + sat_tab[y][x]
            if t > best:
                best, bx, by = t, x, y
    return min(bx * f, w - side), min(by * f, h - side)


def _render_images(job: tuple[str, dict]) -> str:
    src, targets = job
    from PIL import Image

    Image.MAX_IMAGE_PIXELS = None
    with Image.open(src) as im:
        im.load()
        im = _flatten(im)
    w, h = im.size
    if "thumb" in targets:  # the whole map, letterboxed by CSS
        factor = max(1, min(w // (THUMB_BOX[0] * 2), h // (THUMB_BOX[1] * 2)))
        t = im.reduce(factor) if factor > 1 else im.copy()
        t.thumbnail(THUMB_BOX, Image.LANCZOS)
        t.save(targets["thumb"], "WEBP", quality=80, method=5)
    if "tile" in targets:  # a dense square of the map, close enough to see nodes and edges
        side = min(w, h, 1000)
        left, top = _densest_square(im, side)
        c = im.crop((left, top, left + side, top + side)).resize((TILE_SIZE, TILE_SIZE), Image.LANCZOS)
        c.save(targets["tile"], "WEBP", quality=80, method=5)
    return src


def build_images(models: list[dict], out: Path, cache: Path, jobs: int) -> None:
    from PIL import Image

    cache.mkdir(parents=True, exist_ok=True)
    ids = blob_ids()
    todo = []
    for m in models:
        png = m["files"]["png"]
        m["thumb"] = None
        if not png:
            continue
        src = ROOT / png
        key = ids.get(png) or hashlib.sha1(src.read_bytes()).hexdigest()
        paths = {kind: cache / f"{key}.{kind}-v{v}.webp" for kind, v in IMAGE_KINDS.items()}
        m["_img"] = paths
        missing = {kind: str(p) for kind, p in paths.items() if not p.exists()}
        if missing:
            todo.append((str(src), missing))
    if todo:
        print(f"rendering images for {len(todo)} maps with {jobs} workers ...", file=sys.stderr)
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            for i, _ in enumerate(pool.map(_render_images, todo, chunksize=2), 1):
                if i % 50 == 0:
                    print(f"  {i}/{len(todo)}", file=sys.stderr)
    for m in models:
        paths = m.pop("_img", None)
        if not paths:
            continue
        dest = out / "models" / m["slug"]
        dest.mkdir(parents=True, exist_ok=True)
        for kind, p in paths.items():
            shutil.copyfile(p, dest / f"{kind}.webp")
        with Image.open(paths["thumb"]) as im:
            m["thumb"] = im.size


# --------------------------------------------------------------------------
# HTML
# --------------------------------------------------------------------------

def gh_blob(path: str) -> str:
    return f"{REPO_URL}/blob/main/{path}"


def gh_tree(slug: str) -> str:
    return f"{REPO_URL}/tree/main/{slug}"


MARK = (".n.c"  # the 4 x 4 checker of the PIPET MPS favicon: n navy, c cyan, t tile grey
        "n.c."
        ".n.c"
        "..t.")


def mark(cls: str = "mark") -> str:
    """The PIPET MPS tile mark, drawn small."""
    spans = "".join(f'<i class="{"o" if ch == "." else ch}"></i>' for ch in MARK)
    return f'<span class="{cls}" aria-hidden="true">{spans}</span>'


def page(*, title: str, description: str, body: str, depth: int, path: str, version: str,
         scripts: tuple[str, ...] = (), og_image: str | None = None, section: str = "",
         head_extra: str = "") -> str:
    p = "../" * depth
    home = p or "./"
    canonical = f"{SITE_URL}/{path}"
    og = og_image or f"{SITE_URL}/assets/og.png"
    script_tags = "".join(f'\n<script src="{p}assets/{s}?v={version}" defer></script>' for s in scripts)
    nav = []
    for key, label in (("models/", "Browse"), ("drugs/", "Drugs"), ("areas/", "Areas"), ("a-z/", "A–Z"),
                       ("validation/", "Validation"), ("about/", "About")):
        current = ' aria-current="page"' if section == key else ""
        nav.append(f'<a href="{p}{key}"{current}>{label}</a>')
    nav.append(f'<a href="{REPO_URL}">GitHub</a>')
    nav_html = "\n      ".join(nav)
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{e(title)}</title>
<meta name="description" content="{e(description)}">
<link rel="canonical" href="{e(canonical)}">
<meta property="og:type" content="website">
<meta property="og:site_name" content="QSP Disease Model Library — PIPET MPS">
<meta property="og:title" content="{e(title)}">
<meta property="og:description" content="{e(description)}">
<meta property="og:url" content="{e(canonical)}">
<meta property="og:image" content="{e(og)}">
<meta name="twitter:card" content="summary_large_image">
<meta name="theme-color" content="#223F79">
<script>document.documentElement.classList.add("js")</script>{head_extra}
<link rel="icon" href="{p}assets/favicon.svg" type="image/svg+xml">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;500&family=IBM+Plex+Sans+Condensed:wght@500;600&family=IBM+Plex+Sans:ital,wght@0,400;0,500;0,600;1,400&display=swap">
<link rel="stylesheet" href="{p}assets/style.css?v={version}">{script_tags}
</head>
<body>
<a class="skip" href="#main">Skip to content</a>
<header class="top">
  <div class="wrap top-in">
    <a class="brand" href="{home}" aria-label="QSP Disease Model Library, home">
      <picture>
        <source srcset="{p}assets/pipetmps-logo-dark.png" media="(prefers-color-scheme: dark)">
        <img src="{p}assets/pipetmps-logo.png" alt="PIPET MPS" width="134" height="30">
      </picture>
      <span class="brand-lib">QSP Disease Model Library</span>
    </a>
    <nav class="top-nav" aria-label="Site">
      {nav_html}
    </nav>
  </div>
</header>
<main id="main">
{body}
</main>
<footer class="foot">
  <div class="wrap foot-in">
    <div class="foot-id">
      <a href="{PIPETMPS_URL}" class="foot-logo">
        <picture>
          <source srcset="{p}assets/pipetmps-logo-dark.png" media="(prefers-color-scheme: dark)">
          <img src="{p}assets/pipetmps-logo.png" alt="PIPET MPS" width="152" height="34">
        </picture>
      </a>
      <p>The QSP Disease Model Library is an open resource of PIPET MPS, the
      microphysiological-systems group of the Pharmacometrics Institute for Practical
      Education and Training (PIPET), The Catholic University of Korea.</p>
    </div>
    <div class="foot-note">
      <h2>Use with care</h2>
      <p>These are educational and research models, written by an AI agent from published
      literature and trial data. They are being re-checked one by one by the same kind of agent,
      not by independent experts, and must not be used for clinical decisions, prescribing or
      regulatory submissions.</p>
    </div>
    <ul class="foot-links">
      <li><a href="{p}models/">All models</a></li>
      <li><a href="{p}drugs/">Drugs by ATC class</a></li>
      <li><a href="{p}areas/">Therapeutic areas</a></li>
      <li><a href="{p}a-z/">A–Z index</a></li>
      <li><a href="{p}validation/">Validation log</a></li>
      <li><a href="{p}about/">About PIPET MPS</a></li>
      <li><a href="{PIPETMPS_URL}">pipetmps.com</a></li>
      <li><a href="{REPO_URL}">Source on GitHub</a></li>
      <li><a href="{p}models.json">Catalogue as JSON</a></li>
      <li><a href="{REPO_URL}/blob/main/LICENSE">MIT License</a></li>
    </ul>
  </div>
</footer>
</body>
</html>
"""


def abbr_html(m: dict) -> str:
    a = m["abbr"].strip()
    if not a or a.lower() == m["name"].lower():
        return ""
    return f' <span class="abbr">{e(a)}</span>'


def n_models(k: int) -> str:
    return f"{k} model" if k == 1 else f"{k} models"


def thumb(m: dict, base: str, cls: str = "card-map") -> str:
    if m.get("thumb"):
        w, h = m["thumb"]
        return (f'<span class="{cls}"><img src="{base}{m["slug"]}/thumb.webp" width="{w}" height="{h}" '
                f'loading="lazy" decoding="async" alt=""></span>')
    return f'<span class="{cls} {cls}-none"></span>'


def drug_names(m: dict) -> list[str]:
    return [n for names in m["rx"].values() for n in names]


def card_drugs(m: dict, k: int = 3) -> str:
    ds = m["drugs"]
    if not ds:
        return ""
    more = f'<span class="card-rx-more">+{len(ds) - k}<span class="sr"> more</span></span>' if len(ds) > k else ""
    return (f'<span class="card-rx"><span class="sr">Drugs: </span>'
            f'<span class="card-rx-t">{e(", ".join(drug_short(d) for d in ds[:k]))}</span>{more}</span>')


def card(m: dict, base: str) -> str:
    """A model card. base is the path from the page to the models/ folder."""
    s = m["stats"]
    badges = ('<span class="vbadge">Validated</span>' if m["valid"] else "") + \
             ('<span class="rare">Rare</span>' if m["rare"] else "")
    if badges:
        badges = f'<span class="badges">{badges}</span>'
    key = search_key(m["name"], m["abbr"], m["summary"], m["area_name"], m["group_name"],
                     " ".join(TYPES[t]["name"] for t in m["types"]), "rare disease" if m["rare"] else "",
                     m["name_ko"], m["slug"], " ".join(drug_names(m)), " ".join(drug_search(d) for d in m["drugs"]))
    return (
        f'<li class="card" data-area="{m["area"]}" data-group="{m["group"]}" data-types="{" ".join(m["types"])}" '
        f'data-rare="{int(m["rare"])}" data-valid="{int(bool(m["valid"]))}" data-rx="{" ".join(m["rx"])}" data-atc="{" ".join(atc_slug(g) for g in model_atc(m))}" data-drugs="{" ".join(m["drugs"])}" data-name="{e(m["name"].lower())}" '
        f'data-added="{m["added"]}" data-vdate="{m["valid"]["n"] if m["valid"] else 0}" data-nodes="{s["nodes"]}" data-states="{s["states"]}" data-search="{e(key)}">'
        f'<a href="{base}{m["slug"]}/">{thumb(m, base)}'
        f'<span class="card-text"><span class="card-cat">{e(m["group_name"])}{badges}</span>'
        f'<span class="card-name">{e(m["name"])}{abbr_html(m)}</span>'
        f'<span class="card-sum">{e(m["summary"])}</span>{card_drugs(m)}</span></a></li>'
    )


def mini_card(m: dict, base: str) -> str:
    return (f'<li class="mini"><a href="{base}{m["slug"]}/">{thumb(m, base, "mini-map")}'
            f'<span class="mini-name">{e(m["name"])}{abbr_html(m)}</span>'
            f'<span class="mini-cat">{e(m["group_name"])}</span></a></li>')


def area_index(models: list[dict]) -> dict[str, dict[str, list[dict]]]:
    """area -> group -> models, all in taxonomy order; groups with no model are left out."""
    out: dict[str, dict[str, list[dict]]] = {a: {} for a in AREA_ORDER}
    for m in sorted(models, key=by_area):
        out[m["area"]].setdefault(m["group"], []).append(m)
    return out


def group_anchor(g: str) -> str:
    return g or "ungrouped"


def group_label(a: str, g: str) -> str:
    return GROUPS[(a, g)]["name"] if g else "Not yet grouped"


def count_html(k: int, cls: str = "n") -> str:
    return f'<span class="{cls}">{k}<span class="sr"> {"model" if k == 1 else "models"}</span></span>'


def waffle(ms: list[dict]) -> str:
    return "".join('<i class="r"></i>' if m["rare"] else "<i></i>" for m in ms)


def area_directory(models: list[dict], base: str, h: str = "h3", descriptions: bool = False) -> str:
    """Every area with its groups: one square per model, cyan for a rare disease."""
    blocks = []
    for a, groups in area_index(models).items():
        if not groups:
            continue
        ms = [m for gm in groups.values() for m in gm]
        items = "".join(
            f'<li><a href="{base}areas/{a}/#{group_anchor(g)}">{e(group_label(a, g))}</a>{count_html(len(gm), "gn")}</li>'
            for g, gm in groups.items())
        desc = f'<p class="area-desc">{e(AREAS[a]["description"])}</p>' if descriptions else ""
        blocks.append(
            f'<section class="area"><{h} class="area-h"><a href="{base}areas/{a}/">{e(AREAS[a]["name"])}</a>'
            f'{count_html(len(ms))}</{h}>{desc}'
            f'<span class="waffle" aria-hidden="true">{waffle(ms)}</span>'
            f'<ul class="area-groups">{items}</ul></section>')
    return f'<div class="areas">{"".join(blocks)}</div>'


def type_counts(models: list[dict]) -> dict[str, int]:
    return {t: sum(t in m["types"] for m in models) for t in TYPES}


def rx_counts(models: list[dict]) -> dict[str, int]:
    return {c: sum(c in m["rx"] for m in models) for c in THERAPIES}


# --------------------------------------------------------------------------
# Drugs, by WHO ATC class
# --------------------------------------------------------------------------

LOCAL_ATC = ("A01", "C05", "D", "G01", "M02", "R01", "R02", "S01", "S02", "S03")  # mouth, skin, eye, ear, nose ...
SECONDARY_ATC = LOCAL_ATC + ("A07A", "A07E")  # gut-acting forms of drugs that are mainly systemic
ATC_GROUPS = sorted(c for c in ATC if len(c) == 1) + [NOT_ATC]


def drug_codes(key: str) -> list[str]:
    """ATC codes of a drug, main code first. Local forms (eye drops, skin, mouth, nose) are left out when the drug
    also has a systemic code, so prednisolone is H02AB06 and A07EA01, not S01BA04."""
    codes = DRUGS[key].get("atc", [])
    keep = [c for c in codes if not c.startswith(LOCAL_ATC)] or codes
    return sorted(keep, key=lambda c: (c.startswith(SECONDARY_ATC), c))


def drug_group(key: str) -> str:
    codes = drug_codes(key)
    return codes[0][0] if codes else NOT_ATC


def drug_class(key: str) -> str:
    """The chemical or pharmacological class: ATC level 4, or the library's own class for a drug not in ATC."""
    codes = drug_codes(key)
    return ATC.get(codes[0][:5], "") if codes else DRUGS[key].get("class", "")


def drug_short(key: str) -> str:
    """The name for running text: rituximab, IVIG, aspirin, coagulation factor VIII."""
    name = DRUGS[key]["name"]
    paren = re.match(r"(.+?) \(([^)]*)\)$", name)
    if paren:
        name = paren.group(2) if paren.group(2).isupper() else paren.group(1)
    return name[0].lower() + name[1:] if len(name) > 1 and name[1].islower() else name


def atc_slug(g: str) -> str:
    return "none" if g == NOT_ATC else g.lower()


def atc_name(g: str) -> str:
    return "Not in the ATC index" if g == NOT_ATC else ATC.get(g, g)


def atc_tile(g: str, cls: str = "atc-l") -> str:
    """The letter of an ATC main group in a small navy square, the way the library marks drugs."""
    letter = "–" if g == NOT_ATC else g
    return f'<span class="{cls}{" atc-none" if g == NOT_ATC else ""}" aria-hidden="true">{letter}</span>'


def model_atc(m: dict) -> list[str]:
    return sorted({drug_group(d) for d in m["drugs"]}, key=ATC_GROUPS.index)


def drug_models(models: list[dict]) -> dict[str, list[dict]]:
    """Drug -> the models that name it, the model that names it most often first."""
    out: dict[str, list[dict]] = {}
    for m in models:
        for d in m["drugs"]:
            out.setdefault(d, []).append(m)
    for d, ms in out.items():
        ms.sort(key=lambda m: (-m["drug_n"][d], m["name"].lower()))
    return dict(sorted(out.items(), key=lambda kv: DRUGS[kv[0]]["name"].lower()))


def top_drugs(used: dict[str, list[dict]], k: int) -> list[str]:
    return sorted(used, key=lambda d: (-len(used[d]), DRUGS[d]["name"].lower()))[:k]


def drug_search(key: str) -> str:
    d = DRUGS[key]
    return search_key(d["name"], " ".join(d["terms"]), drug_class(key))


def atc_tiles(used: dict[str, list[dict]], total: int, base: str) -> str:
    """One tile per ATC main group: its letter, name, how many drugs and how many models."""
    drugs_in: dict[str, int] = {}
    models_in: dict[str, set] = {}
    for d, ms in used.items():
        g = drug_group(d)
        drugs_in[g] = drugs_in.get(g, 0) + 1
        models_in.setdefault(g, set()).update(m["slug"] for m in ms)
    tiles = []
    for g in ATC_GROUPS:
        if g not in drugs_in:
            continue
        k, n = drugs_in[g], len(models_in[g])
        tiles.append(
            f'<li><a class="atc-tile" href="{base}#atc-{atc_slug(g)}">{atc_tile(g, "atc-l atc-l-tile")}'
            f'<span class="atc-tile-name">{e(atc_name(g))}</span>'
            f'<span class="atc-tile-n">{k} {"drug" if k == 1 else "drugs"} in {n_models(n)}</span>'
            f'<span class="atc-tile-bar" aria-hidden="true"><i style="width:{100 * n / total:.1f}%"></i></span></a></li>')
    return f'<ul class="atc-tiles">{"".join(tiles)}</ul>'


MOSAIC = [  # 6 x 5 cells; m = map tile, n/c/t = brand colour, o = empty
    "omtmcm",
    "mmnmmt",
    "cmmtmm",
    "mtmmnm",
    "omcmmo",
]


def mosaic(latest: list[dict]) -> str:
    cells, k, i = [], 0, 0
    for row in MOSAIC:
        for ch in row:
            i += 1
            if ch == "m" and k < len(latest):
                m = latest[k]
                k += 1
                cells.append(
                    f'<a class="tile tile-map" style="--i:{i}" href="models/{m["slug"]}/" '
                    f'aria-label="{e(m["name"])} model">'
                    f'<img src="models/{m["slug"]}/tile.webp" width="{TILE_SIZE}" height="{TILE_SIZE}" alt="">'
                    f'<span>{e(m["name"])}</span></a>')
            elif ch in "nct":
                cells.append(f'<i class="tile tile-{ch}" style="--i:{i}"></i>')
            else:
                cells.append('<i class="tile tile-o"></i>')
    return "".join(cells)


def median(xs: list[int]) -> int:
    xs = sorted(x for x in xs if x)
    if not xs:
        return 0
    n = len(xs)
    return xs[n // 2] if n % 2 else round((xs[n // 2 - 1] + xs[n // 2]) / 2)


# Old addresses of the gallery (/?q=…, /?cat=…, /#library) now open the browser.
LEGACY_REDIRECT = """
<script>(function () {
  var s = location.search;
  if (!/[?&](q|cat|sort)=/.test(s) && location.hash !== "#library") return;
  var p = new URLSearchParams(s), o = new URLSearchParams();
  if (p.get("q")) o.set("q", p.get("q"));
  if (p.get("sort")) o.set("sort", p.get("sort"));
  location.replace("models/" + (o.toString() ? "?" + o : ""));
})();</script>"""


def index_page(models: list[dict], version: str) -> str:
    n = len(models)
    latest = sorted(models, key=lambda m: (-m["added"], m["name"]))
    newest = latest[0]
    tiles = sum(ch == "m" for row in MOSAIC for ch in row)
    shown = [m for m in latest if m.get("thumb")][:tiles]
    med = {k: median([m["stats"][k] for m in models]) for k in ("nodes", "clusters", "states", "refs")}
    n_areas = sum(1 for gs in area_index(models).values() if gs)
    n_groups = sum(len(gs) for gs in area_index(models).values())
    tc, rc = type_counts(models), rx_counts(models)
    n_rare = sum(m["rare"] for m in models)
    type_links = "".join(
        f'<li><a class="chip" href="models/?type={t}">{e(TYPES[t]["name"])} <span>{tc[t]}</span></a></li>'
        for t in TYPES if tc[t])
    type_links += (f'<li><a class="chip chip-rare" href="models/?rare=1">{e(RARE["name"])} '
                   f'<span>{n_rare}</span></a></li>')
    rx_links = "".join(
        f'<li><a class="chip" href="models/?rx={c}">{e(THERAPIES[c]["name"])} <span>{rc[c]}</span></a></li>'
        for c in THERAPIES if rc[c])
    recent = "".join(
        f'<li><a href="models/{m["slug"]}/">{e(m["name"])}</a><span>{fmt_date(m["added"])}</span></li>'
        for m in latest[:6])
    done = [m for m in models if m["valid"]]
    k_valid = len(done)
    before = verdict_counts(done, "before")
    start = day(VALIDATION.get("start", ""))
    first_added = fmt_date(min(m["added"] for m in models)).split(" ", 1)[-1]
    example = next((m for m in models if m["slug"] == "heat-stroke"), newest)
    ex_files = example["files"]
    ex_model = ex_files["model"] or f"{example['slug']}/…_mrgsolve_model.R"
    ex_shiny = ex_files["shiny"] or f"{example['slug']}/…_shiny_app.R"
    used = drug_models(models)
    n_drugs = len(used)
    n_new = sum(1 for d in used if drug_group(d) == NOT_ATC)
    top_chips = "".join(f'<li><a class="chip" href="drugs/{d}/">{e(DRUGS[d]["name"])} <span>{len(used[d])}</span></a></li>'
                        for d in top_drugs(used, 18))

    body = f"""
<section class="hero">
  <div class="wrap hero-in">
    <div class="hero-copy">
      <h1>Mechanistic models of {n} diseases, open to run, check and correct</h1>
      <p class="lead">Each model links a drug’s pharmacokinetics to the biology of the disease it treats,
      and comes as four parts: a mechanistic map, an mrgsolve ODE model, a Shiny dashboard and the
      literature behind every assumption.</p>
      <div class="cta">
        <a class="btn" href="models/">Browse all {n} models</a>
        <a class="btn btn-quiet" href="drugs/">Browse {n_drugs} drugs by ATC class</a>
      </div>
      <a class="hero-val" href="validation/">
        <span class="hero-val-bar" aria-hidden="true"><i style="width:{100 * k_valid / n:.1f}%"></i></span>
        <span><b>{k_valid} of {n} models validated so far.</b> Since {e(start)} each model is being
        re-checked against the literature and rebuilt where it fails.</span>
      </a>
      <a class="hero-by" href="{PIPETMPS_URL}">
        {mark("mark mark-lg")}
        <span><b>An open resource from PIPET MPS</b>
        Pharmacometrics Institute for Practical Education and Training, The Catholic University of Korea.
        Funded by the Ministry of Food and Drug Safety, grant RS-2024-00396711.
        <u>pipetmps.com</u></span>
      </a>
    </div>
    <figure class="hero-art">
      <div class="mosaic">{mosaic(shown)}</div>
      <figcaption>The {len(shown)} most recent additions, each cut from its own mechanistic map.
      Latest: <a href="models/{newest['slug']}/">{e(newest['name'])}</a>, {fmt_date(newest['added'])}.</figcaption>
    </figure>
  </div>
</section>

<section class="parts" aria-labelledby="parts-h">
  <div class="wrap">
    <h2 id="parts-h" class="sr">What every model contains</h2>
    <ul class="parts-list">
      <li>
        <code>*_qsp_model.dot</code>
        <h3>Mechanistic map</h3>
        <p>A Graphviz network of the pathophysiology and of where each drug acts. The median map has
        {med['nodes']} nodes in {med['clusters']} clusters.</p>
      </li>
      <li>
        <code>*_mrgsolve_model.R</code>
        <h3>ODE model</h3>
        <p>An mrgsolve model that joins drug PK to disease PD, with treatment scenarios and notes on
        calibration against clinical trials. The median model has {med['states']} state variables.</p>
      </li>
      <li>
        <code>*_shiny_app.R</code>
        <h3>Shiny dashboard</h3>
        <p>An interactive app with tabs for the patient profile, PK, PD markers, clinical endpoints,
        scenario comparison and biomarkers.</p>
      </li>
      <li>
        <code>*_references.md</code>
        <h3>Evidence base</h3>
        <p>The literature behind each parameter and assumption, grouped by topic. The median model
        cites {med['refs']} sources.</p>
      </li>
    </ul>
  </div>
</section>

<section class="browse" id="browse" aria-labelledby="browse-h">
  <div class="wrap">
    <div class="browse-head">
      <div class="sec-head">
        <h2 id="browse-h">Find a model</h2>
        <p class="sec-lead">The library is sorted into {n_areas} therapeutic areas and {n_groups} groups.
        Each square is one model; cyan squares are rare diseases.</p>
      </div>
      <form class="quick" action="models/" method="get" role="search">
        <label for="hq">Search all {n} models</label>
        <div class="quick-row">
          <input id="hq" name="q" type="search" placeholder="Disease, drug or pathway" autocomplete="off" spellcheck="false">
          <button class="btn" type="submit">Search</button>
        </div>
      </form>
    </div>
    {area_directory(models, "")}
    <div class="more-ways">
      <div>
        <h3>By disease type</h3>
        <ul class="chiplist">{type_links}</ul>
      </div>
      <div>
        <h3>By drug modality</h3>
        <ul class="chiplist">{rx_links}</ul>
      </div>
      <div>
        <h3>Latest additions</h3>
        <ol class="recent">{recent}</ol>
        <p class="recent-all"><a href="models/?sort=added">All models, newest first</a></p>
      </div>
    </div>
  </div>
</section>

<section class="rxhome" id="drugs" aria-labelledby="rxhome-h">
  <div class="wrap">
    <div class="rxhome-head">
      <div class="sec-head">
        <h2 id="rxhome-h">Find a model by drug</h2>
        <p class="sec-lead">{n_drugs} drugs are named in the models, each classified by the WHO Anatomical
        Therapeutic Chemical (ATC) system; {n_new} are investigational agents with no ATC code yet. Pick a main group,
        or open a drug to see its ATC path and every model that uses it.</p>
      </div>
      <a class="btn btn-quiet" href="drugs/">All {n_drugs} drugs</a>
    </div>
    <nav aria-label="Drugs by ATC main group">{atc_tiles(used, n, "drugs/")}</nav>
    <div class="rxhome-top">
      <h3>Most modelled drugs</h3>
      <ul class="chiplist">{top_chips}</ul>
    </div>
  </div>
</section>

<section class="method" id="method" aria-labelledby="method-h">
  <div class="wrap method-in">
    <div class="sec-head">
      <h2 id="method-h">How the library is built</h2>
      <p class="sec-lead">The models are written by an AI agent, Claude Code, running as a scheduled
      routine that PIPET MPS configures and maintains. From {e(first_added)} each run added one disease,
      following the same steps. Since {e(start)} the routine adds no new diseases and
      <a href="validation/">validates the existing ones</a> instead.</p>
    </div>
    <ol class="steps">
      <li><h3>Choose a disease</h3><p>Pick one not yet in the library, rotating across therapeutic areas.</p></li>
      <li><h3>Map the mechanism</h3><p>Draw the pathophysiology and drug actions from current literature and trial data.</p></li>
      <li><h3>Write the ODE model</h3><p>Join drug PK to disease PD in mrgsolve and calibrate it against pivotal trials.</p></li>
      <li><h3>Build the dashboard</h3><p>Expose patients, doses and scenarios in a Shiny app.</p></li>
      <li><h3>Cite the evidence</h3><p>List the sources behind every parameter, grouped by topic.</p></li>
      <li><h3>Publish</h3><p>Commit to the public repository. This website is rebuilt from it.</p></li>
    </ol>
    <div class="floor">
      <h3>The minimum for every model</h3>
      <ul>
        <li>A map of at least 100 nodes in 8 or more clusters, including drug PK/PD</li>
        <li>At least 15 ODE compartments and 5 treatment scenarios</li>
        <li>A dashboard with at least 6 tabs</li>
        <li>At least 30 references, grouped by section</li>
      </ul>
      <p>Meeting this minimum did not make a model right. Of the first {k_valid} models validated,
      {before.get("Fail", 0)} failed their first check and {before.get("Partial", 0)} passed only in part,
      most often because the code did not compile or had never been run. Treat a model that is not yet validated as a
      well-referenced first draft to check. <a href="validation/">See what the validation found</a></p>
    </div>
  </div>
</section>

<section class="run" id="run" aria-labelledby="run-h">
  <div class="wrap run-in">
    <div class="sec-head">
      <h2 id="run-h">Run a model on your machine</h2>
      <p class="sec-lead">You need R with mrgsolve and Shiny. The repository is large, so fetch only the
      model you want. This example uses {e(example['name'])}; every model page shows its own file names.</p>
    </div>
    <div class="code-pair">
      <figure class="code">
        <figcaption>Terminal</figcaption>
<pre><code>git clone --depth 1 --filter=blob:none --sparse {REPO_URL}.git
cd qsp
git sparse-checkout set {e(example['slug'])}</code></pre>
      </figure>
      <figure class="code">
        <figcaption>R</figcaption>
<pre><code>install.packages(c("mrgsolve", "shiny", "dplyr", "ggplot2"))
setwd("{e(example['slug'])}")
source("{e(Path(ex_model).name)}")   # builds the model and its scenarios
shiny::runApp("{e(Path(ex_shiny).name) if ex_shiny.endswith('.R') else '.'}")</code></pre>
      </figure>
    </div>
  </div>
</section>

<section class="pipet" id="pipetmps" aria-labelledby="pipet-h">
  <div class="wrap pipet-in">
    <div class="pipet-copy">
      <img class="pipet-logo" src="assets/pipetmps-logo-dark.png" alt="PIPET MPS" width="214" height="48">
      <h2 id="pipet-h">From organ-on-chip data to clinical trial design</h2>
      <p>PIPET MPS develops methods that turn measurements from human 3D microphysiological systems
      (organs-on-chips) into PBPK and QSP models, and uses those models to design clinical trials and
      support regulatory decisions. The program also trains the regulatory scientists who will use them.</p>
      <p>Disease models are the layer that connects a chip readout to a predicted clinical outcome. This
      library is where PIPET MPS builds that layer in the open, so others can inspect, reuse and correct it.</p>
      <a class="btn btn-light" href="{PIPETMPS_URL}">Visit pipetmps.com</a>
      <a class="pipet-pi" href="about/">
        <img src="assets/sungpil-han-320.webp" width="64" height="80" alt="">
        <span><b>Sungpil Han, MD, PhD</b> Principal investigator. Meet the team behind the library</span>
      </a>
    </div>
    <dl class="pipet-facts">
      {program_facts()}
    </dl>
  </div>
</section>

<section class="cite" aria-labelledby="cite-h">
  <div class="wrap">
    <h2 id="cite-h">Cite the library</h2>
    <p class="cite-text">PIPET MPS. QSP Disease Model Library ({n} models). The Catholic University of Korea; {dt.date.today().year}.
    Available from {REPO_URL}</p>
  </div>
</section>
"""
    desc = (f"Open quantitative systems pharmacology (QSP) models of {n} diseases from PIPET MPS: "
            "mechanistic maps, mrgsolve ODE models, Shiny dashboards and references.")
    return page(title=f"QSP Disease Model Library — {n} open disease models | PIPET MPS",
                description=desc, body=body, depth=0, path="", version=version, head_extra=LEGACY_REDIRECT)


def opt(name: str, value: str, label: str, count: int, *, kind: str = "radio", checked: bool = False,
        facet: str = "", pre: str = "") -> str:
    return (f'<label class="opt"><input type="{kind}" name="{name}" value="{e(value)}" data-facet="{facet or name}"'
            f'{" checked" if checked else ""}>{pre}<span class="opt-l">{e(label)}</span>'
            f'<span class="n" data-n>{count}</span></label>')


def browse_page(models: list[dict], version: str) -> str:
    n = len(models)
    idx = area_index(models)
    tc, rc = type_counts(models), rx_counts(models)
    n_rare = sum(m["rare"] for m in models)

    area_opts = [opt("area", "", "All areas", n, checked=True)]
    sections = []
    for a, groups in idx.items():
        if not groups:
            continue
        ms = [m for gm in groups.values() for m in gm]
        sub = [opt(f"group-{a}", "", f"All of {AREAS[a]['name']}", len(ms), checked=True, facet="group")]
        sub += [opt(f"group-{a}", g, group_label(a, g), len(gm), facet="group") for g, gm in groups.items()]
        area_opts.append(opt("area", a, AREAS[a]["name"], len(ms))
                         + f'<div class="subopts" data-area="{a}" hidden>{"".join(sub)}</div>')
        sections.append(
            f'<section class="res-sec" data-area="{a}" aria-labelledby="s-{a}">'
            f'<h2 id="s-{a}"><a href="../areas/{a}/">{e(AREAS[a]["name"])}</a>'
            f'<span class="n" data-sec-n>{len(ms)}</span></h2>'
            f'<ul class="grid">{"".join(card(m, "") for m in ms)}</ul></section>')
    type_opts = "".join(opt("type", t, TYPES[t]["name"], tc[t], kind="checkbox") for t in TYPES if tc[t])
    rx_opts = "".join(opt("rx", c, THERAPIES[c]["name"], rc[c], kind="checkbox") for c in THERAPIES if rc[c])
    rare_opt = opt("rare", "1", "Rare diseases only", n_rare, kind="checkbox")
    atc_n = {g: sum(g in model_atc(m) for m in models) for g in ATC_GROUPS}
    atc_opts = "".join(opt("atc", atc_slug(g), atc_name(g), atc_n[g], kind="checkbox", pre=atc_tile(g))
                       for g in ATC_GROUPS if atc_n[g])
    used = drug_models(models)
    drug_list = "".join(f'<option value="{e(DRUGS[d]["name"])}" data-key="{d}"></option>' for d in used)
    n_valid = sum(bool(m["valid"]) for m in models)
    valid_opt = opt("valid", "1", "Validated models only", n_valid, kind="checkbox")

    body = f"""
<section class="browser" id="browser">
  <div class="wrap">
    <header class="page-head">
      <h1>All {n} models</h1>
      <p class="sec-lead">Narrow the library by therapeutic area, by a drug or its ATC group, or by disease type.
      Different filters combine; several ticks in one list widen the results.</p>
    </header>
    <div class="browser-in">
      <aside class="rail" aria-label="Filters">
        <details class="rail-box" id="rail" open>
          <summary>Filters <span id="rail-n"></span></summary>
          <div class="facet">
            <label class="facet-h" for="q">Search</label>
            <input id="q" type="search" placeholder="Disease, drug or pathway" autocomplete="off" spellcheck="false">
          </div>
          <fieldset class="facet">
            <legend class="facet-h">Validation</legend>
            {valid_opt}
            <p class="facet-note">Re-checked and, where needed, rebuilt since {e(day(VALIDATION.get("start", "")))}.
            <a href="../validation/">How models are validated</a></p>
          </fieldset>
          <fieldset class="facet facet-area">
            <legend class="facet-h">Therapeutic area</legend>
            {"".join(area_opts)}
          </fieldset>
          <div class="facet facet-drug">
            <label class="facet-h" for="drug">Drug</label>
            <input id="drug" type="search" list="drug-list" placeholder="Type a drug name" autocomplete="off" spellcheck="false">
            <datalist id="drug-list">{drug_list}</datalist>
            <p class="facet-note"><a href="../drugs/">All {len(used)} drugs by ATC class</a></p>
          </div>
          <fieldset class="facet facet-atc">
            <legend class="facet-h">Drug group (ATC)</legend>
            {atc_opts}
          </fieldset>
          <fieldset class="facet">
            <legend class="facet-h">Disease type</legend>
            {type_opts}
          </fieldset>
          <fieldset class="facet">
            <legend class="facet-h">{e(RARE["name"])}</legend>
            {rare_opt}
            <p class="facet-note">{e(RARE["description"])}</p>
          </fieldset>
          <fieldset class="facet">
            <legend class="facet-h">Drug modality</legend>
            {rx_opts}
            <p class="facet-note">From the drug-name stem, such as -mab or -tinib.</p>
          </fieldset>
        </details>
      </aside>
      <div class="results">
        <div class="results-bar">
          <p class="count" id="count" aria-live="polite">{n} models</p>
          <div class="results-tools">
            <label for="sort">Sort</label>
            <select id="sort">
              <option value="area">By therapeutic area</option>
              <option value="name">Name, A to Z</option>
              <option value="added">Recently added</option>
              <option value="validated">Recently validated</option>
              <option value="nodes">Largest map</option>
              <option value="states">Most ODE states</option>
            </select>
            <div class="seg" role="group" aria-label="Layout">
              <button type="button" data-view="cards" aria-pressed="true">Cards</button>
              <button type="button" data-view="list" aria-pressed="false">List</button>
            </div>
          </div>
        </div>
        <div class="active" id="active" hidden></div>
        <div id="sections">{"".join(sections)}</div>
        <ul class="grid" id="flat" hidden></ul>
        <div class="empty" id="empty" hidden>
          <p>No model matches these filters. Remove one of them, or search for a drug or pathway instead.</p>
          <button type="button" class="btn btn-quiet" id="clear">Clear all filters</button>
        </div>
      </div>
    </div>
  </div>
</section>
"""
    return page(title=f"Browse all {n} models | QSP Disease Model Library", body=body, depth=1,
                description=f"Browse {n} open QSP disease models by therapeutic area, drug, ATC drug group and disease type.",
                path="models/", version=version, scripts=("browse.js",), section="models/")


def areas_page(models: list[dict], version: str) -> str:
    idx = area_index(models)
    n_areas = sum(1 for gs in idx.values() if gs)
    body = f"""
<section class="areas-page">
  <div class="wrap">
    <header class="page-head">
      <h1>Therapeutic areas</h1>
      <p class="sec-lead">{len(models)} models in {n_areas} areas. Each model sits in one area, by the organ or
      specialty that manages the disease; complications of cancer treatment sit under oncology, and conditions
      of pregnancy and the newborn have areas of their own. Each square is one model; cyan squares are rare
      diseases.</p>
    </header>
    {area_directory(models, "../", h="h2", descriptions=True)}
  </div>
</section>
"""
    return page(title="Therapeutic areas | QSP Disease Model Library", body=body, depth=1, path="areas/",
                description=f"The {n_areas} therapeutic areas of the QSP Disease Model Library and their groups.",
                version=version, section="areas/")


def area_page(a: str, groups: dict[str, list[dict]], prev: str, nxt: str, version: str) -> str:
    area = AREAS[a]
    ms = [m for gm in groups.values() for m in gm]
    n_rare = sum(m["rare"] for m in ms)
    jump = "".join(f'<li><a href="#{group_anchor(g)}">{e(group_label(a, g))}</a>{count_html(len(gm), "gn")}</li>'
                   for g, gm in groups.items())
    secs = "".join(
        f'<section class="area-group" id="{group_anchor(g)}" aria-labelledby="g-{group_anchor(g)}">'
        f'<h2 id="g-{group_anchor(g)}">{e(group_label(a, g))}{count_html(len(gm))}</h2>'
        f'<ul class="grid">{"".join(card(m, "../../models/") for m in gm)}</ul></section>'
        for g, gm in groups.items())
    rare_txt = f", {n_rare} of them rare diseases" if n_rare else ""
    body = f"""
<article class="area-page">
  <div class="wrap">
    <nav class="crumbs" aria-label="Breadcrumb">
      <a href="../../models/">All models</a><span aria-hidden="true">/</span><a href="../">Therapeutic areas</a>
    </nav>
    <header class="area-head">
      <h1>{e(area['name'])}</h1>
      <p class="sec-lead">{e(area['description'])}</p>
      <p class="area-count">{n_models(len(ms))} in {len(groups)} {"group" if len(groups) == 1 else "groups"}{rare_txt}.</p>
      <a class="btn btn-quiet" href="../../models/?area={a}">Filter and sort these models</a>
    </header>
    <nav class="jump" aria-label="Groups in {e(area['name'])}"><ul>{jump}</ul></nav>
    {secs}
    <nav class="pager" aria-label="Other areas">
      <a href="../{prev}/" rel="prev"><span>Previous area</span>{e(AREAS[prev]['name'])}</a>
      <a href="../{nxt}/" rel="next"><span>Next area</span>{e(AREAS[nxt]['name'])}</a>
    </nav>
  </div>
</article>
"""
    return page(title=f"{area['name']} — {n_models(len(ms))} | QSP Disease Model Library", body=body, depth=2,
                description=f"{n_models(len(ms))} of {area['name'].lower()} disease: {area['description']}",
                path=f"areas/{a}/", version=version, section="areas/")


def first_letter(name: str) -> str:
    ch = search_key(name)[:1].upper()
    return ch if ch.isalpha() else "#"


def az_page(models: list[dict], version: str) -> str:
    letters: dict[str, list[dict]] = {}
    for m in sorted(models, key=lambda m: search_key(m["name"])):
        letters.setdefault(first_letter(m["name"]), []).append(m)
    bar = []
    for ch in "ABCDEFGHIJKLMNOPQRSTUVWXYZ":
        bar.append(f'<a href="#l-{ch.lower()}">{ch}</a>' if ch in letters else f'<span aria-hidden="true">{ch}</span>')
    secs = []
    for ch, ms in letters.items():
        items = "".join(
            f'<li><a href="../models/{m["slug"]}/">{e(m["name"])}</a>{abbr_html(m)}'
            f'<span class="az-area">{e(m["area_name"])}</span></li>' for m in ms)
        secs.append(f'<section class="az-letter" id="l-{ch.lower()}" aria-labelledby="h-{ch.lower()}">'
                    f'<h2 id="h-{ch.lower()}">{ch}</h2><ul class="az-list">{items}</ul></section>')
    body = f"""
<section class="az">
  <div class="wrap">
    <header class="page-head">
      <h1>A–Z index</h1>
      <p class="sec-lead">All {len(models)} models by disease name, with the common abbreviation and the
      therapeutic area. To find a model by drug, use the <a href="../drugs/">drug index</a>; for a pathway, use
      the search on the <a href="../models/">browse page</a>.</p>
    </header>
    <nav class="letters" aria-label="Jump to letter">{"".join(bar)}</nav>
    {"".join(secs)}
  </div>
</section>
"""
    return page(title="A–Z index | QSP Disease Model Library", body=body, depth=1, path="a-z/",
                description=f"Alphabetical index of the {len(models)} models in the QSP Disease Model Library.",
                version=version, section="a-z/")


DRUG_METHOD = ("Drugs are found by name in each model’s mrgsolve and Shiny code, including common synonyms and "
               "abbreviations, and classified with the WHO ATC index. A substance the body also makes, such as "
               "insulin, noradrenaline or albumin, counts only where a dose is written next to it.")


def atc_credit() -> str:
    return (f'ATC codes and names: {e(DRUGS_DATA.get("atc_version", "WHO ATC index"))}, WHO Collaborating Centre for '
            'Drug Statistics Methodology, Oslo (<a href="https://atcddd.fhi.no/">atcddd.fhi.no</a>), used for '
            'non-commercial purposes. Classes of drugs that are not in the ATC index are the library’s own.')


def atc_credit_text() -> str:
    return re.sub(r"<[^>]+>", "", atc_credit()).replace("&amp;", "&")


def drugs_page(used: dict[str, list[dict]], models: list[dict], version: str) -> str:
    n, total = len(used), len(models)
    with_drugs = sum(1 for m in models if m["drugs"])
    top = "".join(f'<li><a class="chip" href="{d}/">{e(DRUGS[d]["name"])} <span>{len(used[d])}</span></a></li>'
                  for d in top_drugs(used, 24))

    def item(d: str) -> str:
        return (f'<li data-s="{e(drug_search(d))}"><a href="{d}/">{e(DRUGS[d]["name"])}</a>'
                f'<span class="n">{len(used[d])}<span class="sr"> {"model" if len(used[d]) == 1 else "models"}</span></span></li>')

    secs = []
    for g in ATC_GROUPS:
        ds = [d for d in used if drug_group(d) == g]
        if not ds:
            continue
        blocks = []
        if g == NOT_ATC:
            classes: dict[str, list[str]] = {}
            for d in ds:
                classes.setdefault(drug_class(d) or "Other", []).append(d)
            rows = "".join(f'<div data-atc4><dt>{e(c)}</dt><dd><ul class="dlist">{"".join(item(d) for d in classes[c])}</ul></dd></div>'
                           for c in sorted(classes, key=str.lower))
            blocks.append(f'<div class="atc2" data-atc2><h3>Investigational and other drugs'
                          f'<span>No ATC code yet</span></h3><dl class="atc4">{rows}</dl></div>')
        else:
            level2: dict[str, dict[str, list[str]]] = {}
            for d in sorted(ds, key=lambda d: (drug_codes(d)[0], DRUGS[d]["name"].lower())):
                c = drug_codes(d)[0]
                level2.setdefault(c[:3], {}).setdefault(c[:5], []).append(d)
            for c2, level4 in level2.items():
                rows = "".join(
                    f'<div data-atc4><dt><code>{c4}</code> {e(ATC.get(c4, ""))}</dt>'
                    f'<dd><ul class="dlist">{"".join(item(d) for d in level4[c4])}</ul></dd></div>' for c4 in level4)
                blocks.append(f'<div class="atc2" id="atc-{c2.lower()}" data-atc2><h3><code>{c2}</code>'
                              f'{e(ATC.get(c2, ""))}</h3><dl class="atc4">{rows}</dl></div>')
        secs.append(
            f'<section class="atc-sec" id="atc-{atc_slug(g)}" data-atc-sec aria-labelledby="h-atc-{atc_slug(g)}">'
            f'<h2 class="atc-h" id="h-atc-{atc_slug(g)}">{atc_tile(g)}<span>{e(atc_name(g))}</span>'
            f'<span class="n">{len(ds)} {"drug" if len(ds) == 1 else "drugs"}</span></h2>{"".join(blocks)}</section>')
    body = f"""
<section class="drugs-page" id="drugs">
  <div class="wrap">
    <header class="page-head">
      <h1>Drugs in the models</h1>
      <p class="sec-lead">{n} drugs are named in the code of {with_drugs} of the {total} models. They are sorted by the
      WHO Anatomical Therapeutic Chemical (ATC) classification: main anatomical group, therapeutic subgroup, then
      chemical or pharmacological class. The number after a drug is how many models use it; each drug has a page with
      its ATC codes and those models.</p>
    </header>
    <nav aria-label="ATC main groups">{atc_tiles(used, total, "")}</nav>
    <div class="drug-tools">
      <div>
        <label for="dq">Find a drug or class</label>
        <input id="dq" type="search" placeholder="Name, synonym or class, e.g. SGLT2" autocomplete="off" spellcheck="false">
      </div>
      <p class="drug-count" id="dq-n" aria-live="polite">{n} drugs</p>
    </div>
    <section class="top-drugs" aria-labelledby="top-h">
      <h2 id="top-h">Most modelled</h2>
      <ul class="chiplist">{top}</ul>
    </section>
    {"".join(secs)}
    <p class="drug-empty" id="dq-empty" hidden>No drug matches. Try the generic name, or a class such as
    “kinase inhibitors”.</p>
    <aside class="drug-method">
      <h2>How drugs are found</h2>
      <p>{DRUG_METHOD} A drug named only in a comment still counts, so a model can list a drug it discusses but does
      not simulate. Check the model file before relying on a listing.</p>
      <p>{atc_credit()}</p>
    </aside>
  </div>
</section>
"""
    return page(title=f"{n} drugs by ATC class | QSP Disease Model Library", body=body, depth=1, path="drugs/",
                description=f"The {n} drugs named in the QSP Disease Model Library, by WHO ATC class, with the models that use each.",
                version=version, scripts=("drugs.js",), section="drugs/")


def atc_ladder(code: str) -> str:
    steps = [c for c in (code[:1], code[:3], code[:4], code[:5], code) if c in ATC]
    steps = list(dict.fromkeys(steps))
    return '<ol class="ladder">' + "".join(
        f'<li style="--d:{i}"><code>{c}</code><span>{e(ATC[c])}</span></li>' for i, c in enumerate(steps)) + "</ol>"


def drug_page(d: str, used: dict[str, list[dict]], version: str) -> str:
    info, ms = DRUGS[d], used[d]
    codes, g, cls = drug_codes(d), drug_group(d), drug_class(d)
    name = info["name"]
    crumbs = f'<a href="../">All drugs</a><span aria-hidden="true">/</span><a href="../#atc-{atc_slug(g)}">{e(atc_name(g))}</a>'
    if codes:
        crumbs += (f'<span aria-hidden="true">/</span><a href="../#atc-{codes[0][:3].lower()}">'
                   f'{e(ATC.get(codes[0][:3], ""))}</a>')
    shown = {name.lower(), drug_short(d).lower()}
    also = [t for t in info["terms"] if t not in shown]
    also_html = (f'<p class="drug-also">Also found in the code as {", ".join(f"<i>{e(t)}</i>" for t in also)}.</p>'
                 if also else "")
    if codes:
        cards = [f'<div class="atc-code"><h3>Main code <code>{codes[0]}</code></h3>{atc_ladder(codes[0])}</div>']
        if len(codes) > 1:
            rows = "".join(
                f'<li><code>{c}</code><span>{e(ATC.get(c[:5], ""))}'
                f'{f" <i>{e(ATC.get(c[0], ''))}</i>" if c[0] != codes[0][0] else ""}</span></li>' for c in codes[1:])
            cards.append(f'<div class="atc-code"><h3>{"Other ATC code" if len(codes) == 2 else "Other ATC codes"}</h3>'
                         f'<ul class="atc-other">{rows}</ul></div>')
        atc_html = (f'<section class="drug-atc" aria-labelledby="atc-h"><h2 id="atc-h">ATC classification</h2>'
                    f'<div class="atc-codes">{"".join(cards)}</div></section>')
        siblings = [x for x in used if x != d and drug_codes(x) and drug_codes(x)[0][:5] == codes[0][:5]]
        sib_class = f'<code>{codes[0][:5]}</code> {e(ATC.get(codes[0][:5], ""))}'
    else:
        atc_html = (f'<section class="drug-atc" aria-labelledby="atc-h"><h2 id="atc-h">ATC classification</h2>'
                    f'<p class="drug-noatc">Not in the ATC index yet; most such drugs are investigational. The class shown '
                    f'is the library’s own.</p></section>')
        siblings = [x for x in used if x != d and not drug_codes(x) and drug_class(x) == cls]
        sib_class = e(cls)
    sib_html = ""
    if siblings:
        chips = "".join(f'<li><a class="chip" href="../{x}/">{e(DRUGS[x]["name"])} <span>{len(used[x])}</span></a></li>'
                        for x in sorted(siblings, key=lambda x: (-len(used[x]), DRUGS[x]["name"].lower())))
        sib_html = (f'<section class="drug-sib" aria-labelledby="sib-h"><h2 id="sib-h">Other drugs of the same class</h2>'
                    f'<p class="drug-note">{sib_class}</p><ul class="chiplist">{chips}</ul></section>')
    body = f"""
<article class="drug">
  <div class="wrap">
    <nav class="crumbs" aria-label="Breadcrumb">{crumbs}</nav>
    <header class="drug-head">
      {atc_tile(g, "atc-l atc-l-big")}
      <div class="drug-id">
        <h1>{e(name)}</h1>
        <p class="drug-class">{e(cls)}</p>
        <p class="drug-meta">Named in the code of {n_models(len(ms))}{f", main ATC code <code>{codes[0]}</code>" if codes else ""}.</p>
        {also_html}
        <div class="cta"><a class="btn" href="../../models/?drug={d}">Filter the model browser by {e(drug_short(d))}</a></div>
      </div>
    </header>
    {atc_html}
    <section class="drug-models" aria-labelledby="dm-h">
      <h2 id="dm-h">{n_models(len(ms)).capitalize()} that use {e(drug_short(d))}</h2>
      <p class="drug-note">The model that names it most often comes first.</p>
      <ul class="minis">{"".join(mini_card(m, "../../models/") for m in ms)}</ul>
    </section>
    {sib_html}
    <p class="drug-credit">{DRUG_METHOD} {atc_credit()}</p>
  </div>
</article>
"""
    desc = f"{name} ({cls}) in the QSP Disease Model Library: ATC classification and the {n_models(len(ms))} that use it."
    return page(title=f"{name} — {n_models(len(ms))} | QSP Disease Model Library", body=body, depth=2,
                path=f"drugs/{d}/", description=desc, version=version, section="drugs/")


def files_table(m: dict) -> str:
    f = m["files"]
    rows = [
        ("Mechanistic map, Graphviz source", f["dot"]),
        ("Mechanistic map, SVG", f["svg"]),
        ("Mechanistic map, PNG (150 dpi)", f["png"]),
        ("ODE model (mrgsolve)", f["model"]),
        ("Shiny dashboard", f["shiny"]),
        ("References", f["refs"]),
        ("Model notes (in Korean)", f["readme"]),
        ("Validation report", f.get("vreport")),
        ("Validation script (R)", f.get("vscript")),
        ("Validation run output", f.get("voutput")),
        ("Calibration targets (CSV)", f.get("calib")),
    ]
    out = []
    for label, path in rows:
        if not path:
            continue
        rel = path.split("/", 1)[1]
        out.append(f'<tr><th scope="row">{e(label)}</th><td><code>{e(rel)}</code></td>'
                   f'<td class="links"><a href="{gh_blob(path)}">View<span class="sr"> {e(rel)}</span></a>'
                   f'<a href="{RAW_URL}/{path}">Raw<span class="sr"> {e(rel)}</span></a></td></tr>')
    return "".join(out)


def drugs_section(m: dict) -> str:
    ds = m["drugs"]
    if not ds:
        return ""
    groups: dict[str, list[str]] = {}
    for d in ds:
        groups.setdefault(drug_group(d), []).append(d)
    bodies = []
    for g in ATC_GROUPS:
        if g not in groups:
            continue
        rows = "".join(
            f'<tr><th scope="row"><a href="../../drugs/{d}/">{e(DRUGS[d]["name"])}</a></th>'
            f'<td class="rx-class">{e(drug_class(d))}</td>'
            f'<td class="rx-code">{", ".join(f"<code>{c}</code>" for c in drug_codes(d)) or "–"}</td>'
            f'<td class="rx-n">{m["drug_n"][d]}</td></tr>'
            for d in sorted(groups[g], key=lambda d: (drug_codes(d)[:1], DRUGS[d]["name"].lower())))
        bodies.append(f'<tbody><tr class="rx-g"><th colspan="4" scope="rowgroup"><a href="../../drugs/#atc-{atc_slug(g)}">'
                      f'{atc_tile(g)}{e(atc_name(g))}</a></th></tr>{rows}</tbody>')
    mods = "".join(f'<li><a class="tag" href="../?rx={c}">{e(THERAPIES[c]["name"])}</a></li>' for c in THERAPIES if c in m["rx"])
    mods_html = f'<p class="rx-mod-h">Modalities, by drug-name stem</p><ul class="tags rx-mods">{mods}</ul>' if mods else ""
    return f"""
    <section class="rx" id="drugs" aria-labelledby="rx-h">
      <div class="rx-head">
        <h2 id="rx-h">Drugs in the model</h2>
        <p class="rx-note">{len(ds)} {"drug" if len(ds) == 1 else "drugs"} by ATC main group. {DRUG_METHOD}
        <a href="../../drugs/">All drugs in the library</a></p>
        {mods_html}
      </div>
      <table class="rx-table">
        <thead><tr><th scope="col">Drug</th><th scope="col">Class</th><th scope="col">ATC code</th>
        <th scope="col" class="rx-n">Times named</th></tr></thead>
        {"".join(bodies)}
      </table>
    </section>"""


def related_models(m: dict, in_area: list[dict], k: int = 8) -> list[dict]:
    same = [x for x in in_area if x["group"] == m["group"] and x is not m]
    rest = [x for x in in_area if x["group"] != m["group"]]
    return (same + rest)[:k]


def verdict_html(word: str) -> str:
    cls = {"Pass": "pass", "Fail": "fail", "Partial": "part"}.get(word, "other")
    return f'<span class="vd vd-{cls}">{e(word)}</span>'


def now_note(v: dict) -> str:
    if v["version"] and v["version"] != "v1":
        return f"rebuilt as {v['version']}"
    return "after repairs" if v["after"] != v["before"] else ""


def validation_section(m: dict, total: int, done: int) -> str:
    v = m["valid"]
    if not v:
        nxt = " This one is next in the queue." if VALIDATION.get("next") == m["slug"] else ""
        return f"""
    <p class="vqueue"><span class="vqueue-mark" aria-hidden="true"></span><span><b>Not yet validated.</b>
    The models are being re-checked one at a time, in alphabetical order; {done} of {total} are done.{nxt}
    Until then, treat this model as an unchecked first draft. <a href="../../validation/">About the validation</a></span></p>"""
    two = ('<p class="vcheck-two">Two sessions validated this model independently; their results were merged.</p>'
           if v["sessions"] == 2 else "")
    report = f'<a href="{gh_blob(v["report"])}">Read the full validation report</a>' if v["report"] else ""
    return f"""
    <section class="vcheck" aria-labelledby="vcheck-h">
      <div class="vcheck-side">
        <h2 id="vcheck-h">Validated</h2>
        <p class="vcheck-date">{day(v['date'])}</p>
        <dl class="vcheck-verdict">
          <div><dt>Original model</dt><dd>{verdict_html(v['before'])}</dd></div>
          <div><dt>Now</dt><dd>{verdict_html(v['after'])} <span>{e(now_note(v))}</span></dd></div>
        </dl>
      </div>
      <div class="vcheck-main">
        <h3>What the validation found</h3>
        <p class="vcheck-find">{md_inline(v['findings'])}</p>
        {two}
        <p class="vcheck-links">{report}<a href="../../validation/">What each validation checks</a></p>
      </div>
    </section>"""


def model_page(m: dict, prev: dict, nxt: dict, in_area: list[dict], version: str, total: int, done: int) -> str:
    s, f, slug = m["stats"], m["files"], m["slug"]
    figures = []
    if s["nodes"]:
        figures.append(("Map nodes", s["nodes"]))
    if s["edges"]:
        figures.append(("Map edges", s["edges"]))
    if s["clusters"]:
        figures.append(("Clusters", s["clusters"]))
    if s["states"]:
        figures.append(("ODE states", s["states"]))
    if s["refs"]:
        figures.append(("References", s["refs"]))
    figs = "".join(f"<div><dt>{e(k)}</dt><dd>{v:,}</dd></div>" for k, v in figures)
    if m["drugs"]:
        figs += f'<div><dt>Drugs</dt><dd><a href="#drugs">{len(m["drugs"])}</a></dd></div>'

    dates = f"Added {fmt_date(m['added'])}."
    if iso_date(m["updated"]) != iso_date(m["added"]):
        dates += f" Last changed {fmt_date(m['updated'])}."
    tags = ['<li><a class="tag tag-valid" href="../?valid=1">Validated</a></li>'] if m["valid"] else []
    tags += [f'<li><a class="tag" href="../?type={t}">{e(TYPES[t]["name"])}</a></li>' for t in m["types"]]
    if m["rare"]:
        tags.append(f'<li><a class="tag tag-rare" href="../?rare=1">{e(RARE["name"])}</a></li>')
    tags_html = f'<ul class="tags" aria-label="Tags">{"".join(tags)}</ul>' if tags else ""
    model_file = Path(f["model"]).name if f["model"] else None
    shiny = f["shiny"]
    shiny_arg = (shiny.split("/", 1)[1] if shiny else "")
    if shiny_arg.endswith("/app.R"):
        shiny_arg = shiny_arg.rsplit("/", 1)[0]
    run_lines = ['install.packages(c("mrgsolve", "shiny", "dplyr", "ggplot2"))', f'setwd("{slug}")']
    if model_file:
        run_lines.append(f'source("{model_file}")   # builds the model and its scenarios')
    if shiny_arg:
        run_lines.append(f'shiny::runApp("{shiny_arg}")')
    viewer = ""
    if f["svg"]:
        alt = f"Mechanistic map of {m['name']}"
        if s["nodes"]:
            alt += f": {s['nodes']} nodes" + (f" in {s['clusters']} clusters" if s["clusters"] else "")
        viewer = f"""
  <section class="viewer" aria-label="Mechanistic map">
    <div class="viewer-bar">
      <h2>Mechanistic map</h2>
      <p class="viewer-hint">Drag to move. Pinch, or hold Ctrl and scroll, to zoom.</p>
      <div class="viewer-btns">
        <button type="button" data-zoom="out" aria-label="Zoom out">−</button>
        <button type="button" data-zoom="in" aria-label="Zoom in">+</button>
        <button type="button" data-zoom="fit">Fit</button>
        <button type="button" data-zoom="full">Full screen</button>
      </div>
    </div>
    <div class="viewer-stage" tabindex="0" aria-label="Map canvas. Use arrow keys to move, plus and minus to zoom, 0 to fit.">
      <img src="map.svg" alt="{e(alt)}" draggable="false">
    </div>
  </section>"""
    area_url = f"../../areas/{m['area']}/"
    group_crumb = (f'<span aria-hidden="true">/</span><a href="{area_url}#{group_anchor(m["group"])}">'
                   f'{e(m["group_name"])}</a>')
    related = related_models(m, in_area)
    related_html = ""
    if related:
        related_html = f"""
  <div class="wrap">
    <section class="related" aria-labelledby="related-h">
      <div class="related-head">
        <h2 id="related-h">More in {e(m['area_name'])}</h2>
        <a href="{area_url}">All {n_models(len(in_area))} in this area</a>
      </div>
      <ul class="minis">{"".join(mini_card(x, "../") for x in related)}</ul>
    </section>
  </div>"""
    body = f"""
<article class="model">
  <div class="wrap">
    <nav class="crumbs" aria-label="Breadcrumb">
      <a href="../">All models</a>
      <span aria-hidden="true">/</span>
      <a href="{area_url}">{e(m['area_name'])}</a>
      {group_crumb}
    </nav>
    <header class="model-head">
      <h1>{e(m['name'])}{abbr_html(m)}</h1>
      <p class="model-sum">{e(m['summary'])}</p>
      {tags_html}
      <dl class="figures">{figs}</dl>
      <p class="dates">{dates}</p>
      <div class="cta">
        {'<a class="btn" href="map.svg">Open the full-size map</a>' if f['svg'] else ''}
        <a class="btn btn-quiet" href="{gh_tree(slug)}">All files on GitHub</a>
      </div>
    </header>{validation_section(m, total, done)}
  </div>
  <div class="wrap wrap-wide">{viewer}
  </div>
  <div class="wrap">{drugs_section(m)}
  </div>
  <div class="wrap model-cols">
    <section class="model-files" aria-labelledby="files-h">
      <h2 id="files-h">Files</h2>
      <table class="files"><tbody>{files_table(m)}</tbody></table>
    </section>
    <section class="model-run" aria-labelledby="run-h">
      <h2 id="run-h">Run it</h2>
      <figure class="code">
        <figcaption>Terminal</figcaption>
<pre><code>git clone --depth 1 --filter=blob:none --sparse {REPO_URL}.git
cd qsp
git sparse-checkout set {slug}</code></pre>
      </figure>
      <figure class="code">
        <figcaption>R</figcaption>
<pre><code>{e(chr(10).join(run_lines))}</code></pre>
      </figure>
    </section>
  </div>{related_html}
  <div class="wrap">
    <nav class="pager" aria-label="Other models in {e(m['area_name'])}">
      <a href="../{prev['slug']}/" rel="prev"><span>Previous in {e(m['area_name'])}</span>{e(prev['name'])}</a>
      <a href="../{nxt['slug']}/" rel="next"><span>Next in {e(m['area_name'])}</span>{e(nxt['name'])}</a>
    </nav>
  </div>
</article>
"""
    summary = m["summary"] or f"Quantitative systems pharmacology model of {m['name']}."
    return page(title=f"{m['name']} QSP model | PIPET MPS QSP Disease Model Library",
                description=summary, body=body, depth=2, path=f"models/{slug}/", version=version,
                scripts=("map.js",), section="models/",
                og_image=f"{SITE_URL}/models/{slug}/thumb.webp" if m.get("thumb") else None)


CHECKS = [  # what each validation covers, after the table at the top of validation.md
    ("References", "Every PubMed ID is fetched and its title compared with the citation. Wrong IDs are corrected, "
                   "fabricated or off-topic entries are replaced, and the sources used for calibration are added."),
    ("Equations", "Units are consistent, the untreated patient is a genuine steady state, mass balance holds, and "
                  "each parameter is traced to a source or flagged as an assumption."),
    ("Code", "The mrgsolve model compiles and runs from start to finish in R."),
    ("Calibration", "Model outputs are compared with the key clinical trials and natural-history data. Any target "
                    "the model misses is recorded, not hidden."),
    ("Dashboard", "Every output of the Shiny app renders in a test server, and the app is opened and looked at in "
                  "a headless browser."),
    ("Map", "The Graphviz map is checked for arrow direction, inhibition and agreement with the ODE model, and "
            "redrawn when it changes."),
]


def verdict_counts(done: list[dict], key: str) -> dict[str, int]:
    out: dict[str, int] = {}
    for m in done:
        out[m["valid"][key]] = out.get(m["valid"][key], 0) + 1
    return out


def outcome_sentence(done: list[dict]) -> str:
    """Of the 43 models checked so far, 37 failed their first check and 6 passed only in part; ..."""
    k = len(done)
    if not k:
        return ""
    before = verdict_counts(done, "before")
    words = {"Fail": "failed their first check", "Partial": "passed it only in part", "Pass": "passed it as written"}
    parts = [f"{before[w]} {words[w]}" for w in ("Fail", "Partial", "Pass") if before.get(w)]
    parts += [f"{c} were rated {w.lower()}" for w, c in before.items() if w not in words]
    if len(parts) > 1:
        lead = ", ".join(parts[:-1]) + " and " + parts[-1]
    else:
        lead = parts[0]
    after = verdict_counts(done, "after")
    tail = (f"; all {k} pass now, most of them after a rebuild." if after.get("Pass") == k
            else f"; {after.get('Pass', 0)} of the {k} pass now.")
    return f"Of the {k} models validated so far, {lead}{tail}"


def validation_page(models: list[dict], version: str) -> str:
    n = len(models)
    done = sorted((m for m in models if m["valid"]), key=lambda m: -m["valid"]["n"])
    k = len(done)
    nxt = next((m for m in models if m["slug"] == VALIDATION.get("next")), None)
    squares = "".join('<i class="v"></i>' if m["valid"] else ('<i class="q"></i>' if m is nxt else "<i></i>")
                      for m in sorted(models, key=lambda m: m["slug"]))
    checks = "".join(f"<div><dt>{e(a)}</dt><dd>{e(b)}</dd></div>" for a, b in CHECKS)
    rows = []
    for m in done:
        v = m["valid"]
        report = f'<a href="{gh_blob(v["report"])}">Report<span class="sr"> for {e(m["name"])}</span></a>' if v["report"] else ""
        rows.append(
            f'<tr><td class="vlog-date">{e(day(v["date"]))}</td>'
            f'<th scope="row"><a href="../models/{m["slug"]}/">{e(m["name"])}</a>{abbr_html(m)}</th>'
            f'<td>{verdict_html(v["before"])}</td>'
            f'<td>{verdict_html(v["after"])} <span class="vlog-note">{e(now_note(v))}</span></td>'
            f'<td class="vlog-rep">{report}</td></tr>')
    next_html = (f'<p class="vnext">Next in the queue: <a href="../models/{nxt["slug"]}/">{e(nxt["name"])}</a>.</p>'
                 if nxt else "")
    start = day(VALIDATION.get("start", ""))
    pct = round(100 * k / n) if n else 0
    body = f"""
<article class="vpage">
  <div class="wrap">
    <header class="page-head">
      <h1>Validation</h1>
      <p class="sec-lead">Since {e(start)} the library has stopped adding diseases. A scheduled routine now
      re-checks the existing models one at a time, in alphabetical order of folder name, with the latest Claude
      model, and rebuilds any model that fails.</p>
    </header>
    <section class="vprogress" aria-labelledby="vprog-h">
      <h2 id="vprog-h"><span class="vbig">{k}</span> of {n} models validated <span class="vpct">{pct}%</span></h2>
      <div class="vgrid" aria-hidden="true">{squares}</div>
      <p class="vkey"><span><i class="v"></i>Validated</span><span><i class="q"></i>Next in the queue</span><span><i></i>Not yet validated</span></p>
      <p class="voutcome">{e(outcome_sentence(done))}</p>
      {next_html}
    </section>
    <div class="vcols">
      <section aria-labelledby="checks-h">
        <h2 id="checks-h">What each validation checks</h2>
        <dl class="vchecks">{checks}</dl>
      </section>
      <aside class="vmeans" aria-labelledby="means-h">
        <h2 id="means-h">What a pass means</h2>
        <p>The code runs, the equations hold together and the outputs land near the trials named in the report,
        within the limits the report lists. Each report says which targets the model still misses.</p>
        <p>The validation is done by an AI agent working from the literature, not by independent human reviewers.
        A validated model is a better-tested draft, not a qualified tool: it is still for research and teaching,
        not for clinical or regulatory decisions.</p>
        <p><a href="{gh_blob("validation.md")}">The full validation log on GitHub</a></p>
      </aside>
    </div>
    <section class="vlog-sec" aria-labelledby="vlog-h">
      <h2 id="vlog-h">Validated models, newest first</h2>
      <div class="vlog-wrap">
        <table class="vlog">
          <thead><tr><th scope="col">Date</th><th scope="col">Model</th><th scope="col">Original</th><th scope="col">Now</th><th scope="col"><span class="sr">Report</span></th></tr></thead>
          <tbody>{"".join(rows)}</tbody>
        </table>
      </div>
      <p class="vlog-more">Each model page has the full findings. <a href="../models/?valid=1">Browse the validated models</a></p>
    </section>
  </div>
</article>
"""
    return page(title=f"Validation — {k} of {n} models | QSP Disease Model Library", body=body, depth=1,
                description=f"{k} of {n} QSP disease models re-checked and rebuilt where needed since {start}: "
                            "references, equations, code, calibration, dashboard and map.",
                path="validation/", version=version, section="validation/")


PI_BIO = [
    "Clinical pharmacologist and pharmacometrician. Designs, runs and analyses more than 20 early-phase clinical "
    "trials a year, and leads the PIPET MPS program funded by the Ministry of Food and Drug Safety.",
    "Visiting fellow at the US National Institutes of Health (NINDS), 2010–2013; resident in clinical pharmacology "
    "at Asan Medical Center, 2016–2019; head of clinical pharmacology at AIMS BioScience since 2019. Adjunct "
    "professor of regulatory science at the College of Pharmacy, Kyung Hee University, and director of general "
    "affairs of the Cheongram Bio Academy.",
    "Author of about 40 papers in SCI journals, including Science Translational Medicine and Nature Medicine, and of "
    "textbooks on pharmacokinetics and pharmacometrics. Has released more than 100 open tools for pharmacometric "
    "modeling, simulation and data science on GitHub.",
    "Awards include the Grand Prize (Minister of Science and ICT Award) and the Top Excellence Award (President of "
    "the National Research Foundation of Korea Award) of the EDISON computational medicine competition, and the "
    "MSD Young Schweitzer Award.",
]
PI_KEYWORDS = ["Pharmacometrics", "QSP", "PBPK", "Microphysiological systems", "Regulatory science",
               "Model-informed drug development"]


def program_facts() -> str:
    return """<div><dt>Program</dt><dd>Development of clinical trial design methods and regulatory science training
      through 3D microphysiological system–quantitative systems pharmacology modeling</dd></div>
      <div><dt>Funder</dt><dd>Ministry of Food and Drug Safety (MFDS), Republic of Korea, grant RS-2024-00396711</dd></div>
      <div><dt>Period</dt><dd>April 2024 to December 2028</dd></div>
      <div><dt>Host</dt><dd>Pharmacometrics Institute for Practical Education and Training (PIPET),
      College of Medicine, The Catholic University of Korea, Seoul</dd></div>"""


def about_page(models: list[dict], version: str) -> str:
    bio = "".join(f"<p>{e(t)}</p>" for t in PI_BIO)
    keys = "".join(f"<li>{e(k)}</li>" for k in PI_KEYWORDS)
    body = f"""
<article class="about">
  <div class="wrap">
    <header class="page-head">
      <h1>About the library</h1>
      <p class="sec-lead">The QSP Disease Model Library is an open project of PIPET MPS at The Catholic University
      of Korea, part of a government-funded program that connects organ-on-chip experiments to clinical trial
      design.</p>
    </header>
  </div>
  <figure class="team-photo">
    <img src="../assets/pipet-team-2026.webp" srcset="../assets/pipet-team-2026-900.webp 900w, ../assets/pipet-team-2026.webp 1600w"
      sizes="(max-width: 1440px) 100vw, 1440px" width="1600" height="935"
      alt="About sixty people standing in rows on a stage under a large screen announcing the symposium.">
    <figcaption class="wrap">The PIPET team with colleagues and guests at the AI × Regulatory Science symposium
    marking the 20th anniversary of the Department of Clinical Pharmacology, Seoul St. Mary’s Hospital,
    30 September 2026.</figcaption>
  </figure>
  <div class="wrap">
    <section class="pi" aria-labelledby="pi-h">
      <div class="pi-photo">
        <img src="../assets/sungpil-han.webp" srcset="../assets/sungpil-han-320.webp 320w, ../assets/sungpil-han.webp 640w"
          sizes="(max-width: 700px) 60vw, 320px" width="640" height="800" alt="Portrait of Sungpil Han.">
      </div>
      <div class="pi-text">
        <h2 id="pi-h">Sungpil Han, MD, PhD <span lang="ko">한성필</span></h2>
        <p class="pi-pos">Principal investigator of PIPET MPS. Associate Professor, Department of Pharmacology,
        College of Medicine, The Catholic University of Korea, and Department of Clinical Pharmacology,
        Seoul St. Mary’s Hospital.</p>
        {bio}
        <ul class="pi-keys" aria-label="Research areas">{keys}</ul>
        <p class="pi-links"><a href="https://github.com/shanmdphd">GitHub</a><a href="{PIPETMPS_URL}#team">PIPET MPS team</a></p>
      </div>
    </section>
    <div class="about-cols">
      <section aria-labelledby="team-h">
        <h2 id="team-h">The team</h2>
        <p>PIPET MPS brings together the innovation research team of the Pharmacometrics Institute for Practical
        Education and Training (PIPET), the PIPET MPS team and the Department of Clinical Pharmacology at
        Seoul St. Mary’s Hospital: a clinical research team of about ten physicians and research coordinators, and
        an innovation team of about ten statisticians, computer scientists and biologists.</p>
        <p>The program develops methods that turn measurements from human 3D microphysiological systems
        (organs-on-chips) into PBPK and QSP models, uses those models to design clinical trials and support
        regulatory decisions, and trains the regulatory scientists who will use them.</p>
        <a class="btn btn-quiet" href="{PIPETMPS_URL}">Visit pipetmps.com</a>
      </section>
      <section aria-labelledby="run-lib-h">
        <h2 id="run-lib-h">How the library is run</h2>
        <p>The models are written, and now re-validated, by Claude Code, an AI agent, running as a scheduled
        routine. PIPET MPS sets the standards each model must meet, configures the routine and publishes the
        results in the open, so that others can inspect, reuse and correct them.</p>
        <p>Found an error in a model? <a href="{REPO_URL}/issues">Open an issue on GitHub</a>, or read
        <a href="../validation/">how models are validated</a>.</p>
        <dl class="facts">{program_facts()}</dl>
      </section>
    </div>
  </div>
</article>
"""
    return page(title="About | QSP Disease Model Library — PIPET MPS", body=body, depth=1, path="about/",
                description="Who builds the QSP Disease Model Library: PIPET MPS at The Catholic University of Korea, "
                            "led by Sungpil Han, MD, PhD.",
                version=version, section="about/", og_image=f"{SITE_URL}/assets/pipet-team-2026-900.webp")


def not_found_page(version: str) -> str:
    base = SITE_URL.split("://", 1)[-1].split("/", 1)
    base_path = "/" + (base[1] + "/" if len(base) > 1 and base[1] else "")
    body = """
<section class="lost"><div class="wrap">
  <h1>This page does not exist</h1>
  <p>The address may be mistyped, or the model folder may have been renamed.</p>
  <div class="cta">
    <a class="btn" href="models/">Browse all models</a>
    <a class="btn btn-quiet" href="a-z/">Open the A–Z index</a>
  </div>
</div></section>"""
    html_ = page(title="Page not found | QSP Disease Model Library", description="Page not found.",
                 body=body, depth=0, path="404.html", version=version)
    return html_.replace("<head>\n", f'<head>\n<base href="{base_path}">\n', 1)


def catalogue(models: list[dict]) -> str:
    items = []
    for m in sorted(models, key=by_area):
        items.append({
            "slug": m["slug"], "name": m["name"], "abbreviation": m["abbr"],
            "area": m["area_name"], "group": m["group_name"],
            "types": [TYPES[t]["name"] for t in m["types"]], "rare": m["rare"],
            "drugs": [{"name": DRUGS[d]["name"], "atc": drug_codes(d) or None, "class": drug_class(d),
                       "mentions": m["drug_n"][d], "page": f"{SITE_URL}/drugs/{d}/"} for d in m["drugs"]],
            "drug_modalities": {THERAPIES[c]["name"]: names for c, names in m["rx"].items()},
            "summary": m["summary"], "page": f"{SITE_URL}/models/{m['slug']}/",
            "added": iso_date(m["added"]), "updated": iso_date(m["updated"]),
            "validation": ({"date": m["valid"]["date"], "original": m["valid"]["before"], "now": m["valid"]["after"],
                            "version": m["valid"]["version"] or None,
                            "findings": md_inline(m["valid"]["findings"], code=False),
                            "report": gh_blob(m["valid"]["report"]) if m["valid"]["report"] else None}
                           if m["valid"] else None),
            "statistics": {"map_nodes": m["stats"]["nodes"], "map_edges": m["stats"]["edges"],
                           "map_clusters": m["stats"]["clusters"], "ode_states": m["stats"]["states"],
                           "references": m["stats"]["refs"]},
            "files": {k: (gh_blob(v) if v else None) for k, v in m["files"].items()},
        })
    doc = {"name": "QSP Disease Model Library", "publisher": "PIPET MPS, The Catholic University of Korea",
           "homepage": SITE_URL + "/", "source": REPO_URL, "license": "MIT",
           "generated": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
           "count": len(items), "validated": sum(1 for i in items if i["validation"]),
           "validation_log": gh_blob("validation.md"), "drug_classification": atc_credit_text(), "models": items}
    return json.dumps(doc, ensure_ascii=False, indent=1)


def sitemap(models: list[dict], areas: list[str], drugs: list[str]) -> str:
    urls = [f"<url><loc>{SITE_URL}/{p}</loc></url>"
            for p in ("", "models/", "drugs/", "areas/", "a-z/", "validation/", "about/")]
    urls += [f"<url><loc>{SITE_URL}/drugs/{d}/</loc></url>" for d in drugs]
    urls += [f"<url><loc>{SITE_URL}/areas/{a}/</loc></url>" for a in areas]
    urls += [f"<url><loc>{SITE_URL}/models/{m['slug']}/</loc><lastmod>{iso_date(m['updated'])}</lastmod></url>"
             for m in models]
    return ('<?xml version="1.0" encoding="UTF-8"?>\n'
            '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n' + "\n".join(urls) + "\n</urlset>\n")


# --------------------------------------------------------------------------

def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(ROOT / "_site"))
    ap.add_argument("--cache", default=os.environ.get("SITE_CACHE", str(ROOT / ".site-cache")))
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 2)
    ap.add_argument("--skip-images", action="store_true", help="reuse images already in --out")
    ap.add_argument("--check", action="store_true",
                    help="only check that every model has a complete, valid entry in models_en.json")
    args = ap.parse_args()

    models = collect()
    for m in models:
        if not m["summary"]:
            warn(f"{m['slug']}: no English summary")
        if not m["types"]:
            warn(f"{m['slug']}: no disease type")
    if args.check:
        print(f"{len(models)} models: " + ("PASS" if not WARNINGS else f"FAIL ({len(WARNINGS)} warnings above)"))
        sys.exit(1 if WARNINGS else 0)
    print(f"{len(models)} models, {len(drug_models(models))} drugs", file=sys.stderr)
    out = Path(args.out).resolve()

    keep_images = args.skip_images and (out / "models").exists()
    if out.exists() and not keep_images:
        shutil.rmtree(out)
    out.mkdir(parents=True, exist_ok=True)

    if keep_images:
        for m in models:
            t = out / "models" / m["slug"] / "thumb.webp"
            if t.exists():
                from PIL import Image
                with Image.open(t) as im:
                    m["thumb"] = im.size
    else:
        build_images(models, out, Path(args.cache), args.jobs)

    assets = out / "assets"
    if assets.exists():
        shutil.rmtree(assets)
    shutil.copytree(SITE_SRC / "static", assets)
    version = hashlib.sha1(b"".join(p.read_bytes() for p in sorted((SITE_SRC / "static").iterdir())
                                    if p.is_file())).hexdigest()[:10]

    idx = area_index(models)
    areas = [a for a, groups in idx.items() if groups]
    for a in ("areas",):
        if (out / a).exists():
            shutil.rmtree(out / a)
    for i, a in enumerate(areas):
        d = out / "areas" / a
        d.mkdir(parents=True, exist_ok=True)
        prev, nxt = areas[i - 1], areas[(i + 1) % len(areas)]
        (d / "index.html").write_text(area_page(a, idx[a], prev, nxt, version), encoding="utf-8")

    n_valid = sum(bool(m["valid"]) for m in models)
    for a in areas:
        in_area = [m for gm in idx[a].values() for m in gm]
        for i, m in enumerate(in_area):
            d = out / "models" / m["slug"]
            d.mkdir(parents=True, exist_ok=True)
            if m["files"]["svg"]:
                shutil.copyfile(ROOT / m["files"]["svg"], d / "map.svg")
            prev, nxt = in_area[i - 1], in_area[(i + 1) % len(in_area)]
            (d / "index.html").write_text(model_page(m, prev, nxt, in_area, version, len(models), n_valid),
                                          encoding="utf-8")

    used = drug_models(models)
    if (out / "drugs").exists():
        shutil.rmtree(out / "drugs")
    for d in used:
        (out / "drugs" / d).mkdir(parents=True, exist_ok=True)
        (out / "drugs" / d / "index.html").write_text(drug_page(d, used, version), encoding="utf-8")
    (out / "drugs" / "index.html").write_text(drugs_page(used, models, version), encoding="utf-8")

    (out / "index.html").write_text(index_page(models, version), encoding="utf-8")
    (out / "models" / "index.html").write_text(browse_page(models, version), encoding="utf-8")
    (out / "areas" / "index.html").write_text(areas_page(models, version), encoding="utf-8")
    (out / "a-z").mkdir(exist_ok=True)
    (out / "a-z" / "index.html").write_text(az_page(models, version), encoding="utf-8")
    for name, fn in (("validation", validation_page), ("about", about_page)):
        (out / name).mkdir(exist_ok=True)
        (out / name / "index.html").write_text(fn(models, version), encoding="utf-8")
    (out / "404.html").write_text(not_found_page(version), encoding="utf-8")
    (out / "models.json").write_text(catalogue(models), encoding="utf-8")
    (out / "sitemap.xml").write_text(sitemap(models, areas, list(used)), encoding="utf-8")
    (out / "robots.txt").write_text(f"User-agent: *\nAllow: /\nSitemap: {SITE_URL}/sitemap.xml\n", encoding="utf-8")
    (out / ".nojekyll").write_text("", encoding="utf-8")
    host = SITE_URL.split("://", 1)[-1].split("/", 1)[0]
    if not host.endswith(".github.io"):
        (out / "CNAME").write_text(host + "\n", encoding="utf-8")  # custom domain for GitHub Pages

    print(f"site written to {out}", file=sys.stderr)


if __name__ == "__main__":
    main()
