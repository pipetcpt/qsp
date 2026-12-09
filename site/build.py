#!/usr/bin/env python3
"""Build the public website of the QSP Disease Model Library.

    python3 site/build.py                  # writes _site/
    python3 site/build.py --out /tmp/www   # somewhere else
    python3 site/build.py --skip-images    # HTML only, for quick copy edits

GitHub Actions (.github/workflows/pages.yml) runs this on every push to main
and deploys the result to GitHub Pages, so a model added to the repository
shows up on the site with no manual step.

Everything is read from the repository itself: the model folders, the gallery
table in README.md (category), git history (dates) and the rendered maps
(statistics and thumbnails). The one hand-written input is site/models_en.json,
which holds the English name, abbreviation and one-sentence summary of each
model. A model missing from that file is still published, with a fallback
name and no summary, and the build prints a warning.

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
SITE_URL = os.environ.get("SITE_URL", "https://pipetcpt.github.io/qsp").rstrip("/")
PIPETMPS_URL = "https://pipetmps.com/"

NOT_MODELS = {"site", "docs", "scripts", "talks", "presentation", "_site", "node_modules"}

# Gallery categories in README.md -> English label shown on the site.
CATEGORIES = {
    "감염": "Infectious disease",
    "근골격·신경근육": "Musculoskeletal & neuromuscular",
    "기타": "Other",
    "내분비·대사": "Endocrine & metabolic",
    "면역결핍": "Immunodeficiency",
    "부인·생식": "Women's health & reproduction",
    "소화기·간담도": "Gastroenterology & hepatology",
    "신경": "Neurology",
    "신생아·소아": "Neonatal & pediatric",
    "신장·비뇨": "Nephrology & urology",
    "심혈관": "Cardiovascular",
    "안과": "Ophthalmology",
    "알레르기": "Allergy",
    "자가면역·류마티스": "Autoimmune & rheumatic",
    "정신·신경": "Psychiatry",
    "종양": "Oncology",
    "중독·환경": "Toxicology & environment",
    "피부": "Dermatology",
    "혈관염": "Vasculitis",
    "혈액": "Hematology",
    "호흡기": "Respiratory",
    "희귀·유전": "Rare & genetic",
}

TALKS = [
    ("kbcs2026", "Advancing drug discovery and development through clinical pharmacological approaches on organs-on-chips",
     "Invited lecture, Korean BioChip Society annual conference 2026"),
    ("ksmb2026", "An LLM-augmented R/Shiny platform for quantitative systems pharmacology",
     "Korean Society for Mathematical Biology annual conference 2026"),
]

e = html.escape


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


def iso_date(ts: int | None) -> str:
    return dt.datetime.fromtimestamp(ts, dt.timezone.utc).strftime("%Y-%m-%d") if ts else ""


def collect() -> list[dict]:
    english = json.loads((SITE_SRC / "models_en.json").read_text(encoding="utf-8"))
    table = readme_rows()
    added, updated = git_dates()
    now = int(dt.datetime.now(dt.timezone.utc).timestamp())
    models = []
    for folder in model_folders():
        slug = folder.name
        files = find_files(folder)
        row = table.get(slug, {})
        en = english.get(slug)
        if not en:
            print(f"WARN {slug}: no entry in site/models_en.json; using a fallback name and no summary", file=sys.stderr)
            sub = row.get("subtitle", "").split(" · ")[0].strip()
            en = {"name": sub or slug.replace("-", " ").title(), "abbr": row.get("abbr", "").upper(), "summary": ""}
        cat_ko = row.get("category_ko", "")
        category = CATEGORIES.get(cat_ko, "Other")
        if cat_ko and cat_ko not in CATEGORIES:
            print(f"WARN {slug}: README category '{cat_ko}' has no English label; shown as Other", file=sys.stderr)
        models.append({
            "slug": slug,
            "name": en["name"],
            "abbr": en.get("abbr", ""),
            "summary": en.get("summary", ""),
            "name_ko": row.get("name_ko", ""),
            "category": category,
            "category_slug": slug_of(category),
            "files": {k: (v.relative_to(ROOT).as_posix() if v else None) for k, v in files.items()},
            "stats": model_stats(files),
            "added": added.get(slug, now),
            "updated": updated.get(slug, added.get(slug, now)),
        })
    models.sort(key=lambda m: m["name"].lower())
    return models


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
         scripts: tuple[str, ...] = (), og_image: str | None = None) -> str:
    p = "../" * depth
    home = p or "./"
    canonical = f"{SITE_URL}/{path}"
    og = og_image or f"{SITE_URL}/assets/og.png"
    script_tags = "".join(f'\n<script src="{p}assets/{s}?v={version}" defer></script>' for s in scripts)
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
      <a href="{home}#library">Models</a>
      <a href="{home}#method">How it is built</a>
      <a href="{home}#run">Run a model</a>
      <a href="{home}#pipetmps">PIPET MPS</a>
      <a href="{REPO_URL}">GitHub</a>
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
      <p>These are educational and research models. They are built from published literature
      and trial data but have not been independently validated, and must not be used for
      clinical decisions, prescribing or regulatory submissions.</p>
    </div>
    <ul class="foot-links">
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


def card(m: dict) -> str:
    s = m["stats"]
    if m.get("thumb"):
        w, h = m["thumb"]
        img = (f'<span class="card-map"><img src="models/{m["slug"]}/thumb.webp" width="{w}" height="{h}" '
               f'loading="lazy" decoding="async" alt=""></span>')
    else:
        img = '<span class="card-map card-map-none"></span>'
    key = search_key(m["name"], m["abbr"], m["summary"], m["category"], m["name_ko"], m["slug"])
    return (
        f'<li class="card" data-cat="{m["category_slug"]}" data-name="{e(m["name"].lower())}" '
        f'data-added="{m["added"]}" data-nodes="{s["nodes"]}" data-states="{s["states"]}" data-search="{e(key)}">'
        f'<a href="models/{m["slug"]}/">{img}'
        f'<span class="card-text"><span class="card-cat">{e(m["category"])}</span>'
        f'<span class="card-name">{e(m["name"])}{abbr_html(m)}</span>'
        f'<span class="card-sum">{e(m["summary"])}</span></span></a></li>'
    )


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


def index_page(models: list[dict], version: str) -> str:
    n = len(models)
    latest = sorted(models, key=lambda m: (-m["added"], m["name"]))
    newest = latest[0]
    tiles = sum(ch == "m" for row in MOSAIC for ch in row)
    shown = [m for m in latest if m.get("thumb")][:tiles]
    med = {k: median([m["stats"][k] for m in models]) for k in ("nodes", "clusters", "states", "refs")}
    cats: dict[str, list] = {}
    for m in models:
        cats.setdefault(m["category_slug"], [m["category"], 0])[1] += 1
    chips = [f'<button type="button" class="chip" data-filter="all" aria-pressed="true">All <span>{n}</span></button>']
    for cslug, (label, cnt) in sorted(cats.items(), key=lambda kv: (-kv[1][1], kv[1][0])):
        chips.append(f'<button type="button" class="chip" data-filter="{cslug}" aria-pressed="false">'
                     f'{e(label)} <span>{cnt}</span></button>')
    example = next((m for m in models if m["slug"] == "heat-stroke"), newest)
    ex_files = example["files"]
    ex_model = ex_files["model"] or f"{example['slug']}/…_mrgsolve_model.R"
    ex_shiny = ex_files["shiny"] or f"{example['slug']}/…_shiny_app.R"

    body = f"""
<section class="hero">
  <div class="wrap hero-in">
    <div class="hero-copy">
      <h1>Mechanistic models of {n} diseases, open and ready to run</h1>
      <p class="lead">Each model links a drug’s pharmacokinetics to the biology of the disease it treats,
      and comes as four parts: a mechanistic map, an mrgsolve ODE model, a Shiny dashboard and the
      literature behind every assumption.</p>
      <div class="cta">
        <a class="btn" href="#library">Browse the models</a>
        <a class="btn btn-quiet" href="{REPO_URL}">Get the code on GitHub</a>
      </div>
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

<section class="library" id="library" aria-labelledby="library-h">
  <div class="wrap">
    <div class="sec-head">
      <h2 id="library-h">Browse the library</h2>
      <p class="sec-lead">Search by disease, abbreviation, mechanism or drug, or narrow the list to one
      therapeutic area. Each model opens with its full map.</p>
    </div>
    <div class="tools">
      <div class="search">
        <label for="q">Search models</label>
        <input id="q" type="search" placeholder="Try “IL-6”, “SGLT2” or “fibrosis”" autocomplete="off" spellcheck="false">
      </div>
      <div class="sort">
        <label for="sort">Sort</label>
        <select id="sort">
          <option value="name">Name, A to Z</option>
          <option value="added">Recently added</option>
          <option value="nodes">Largest map</option>
          <option value="states">Most ODE states</option>
        </select>
      </div>
    </div>
    <div class="chips" role="group" aria-label="Therapeutic area">{''.join(chips)}</div>
    <p class="count" id="count" aria-live="polite">{n} models</p>
    <ul class="grid" id="grid">{''.join(card(m) for m in models)}</ul>
    <div class="empty" id="empty" hidden>
      <p>No model matches this search. Check the spelling, search for a drug or pathway instead,
      or clear the filters to see all {n} models.</p>
      <button type="button" class="btn btn-quiet" id="clear">Clear filters</button>
    </div>
  </div>
</section>

<section class="method" id="method" aria-labelledby="method-h">
  <div class="wrap method-in">
    <div class="sec-head">
      <h2 id="method-h">How the library is built</h2>
      <p class="sec-lead">The models are written by an AI agent, Claude Code, running as a scheduled
      routine that PIPET MPS configures and maintains. Each run adds one disease and follows the same
      steps.</p>
    </div>
    <ol class="steps">
      <li><h3>Choose a disease</h3><p>Pick one not yet in the library, rotating across therapeutic areas.</p></li>
      <li><h3>Map the mechanism</h3><p>Draw the pathophysiology and drug actions from current literature and trial data.</p></li>
      <li><h3>Write the ODE model</h3><p>Join drug PK to disease PD in mrgsolve and calibrate it against pivotal trials.</p></li>
      <li><h3>Build the dashboard</h3><p>Expose patients, doses and scenarios in a Shiny app.</p></li>
      <li><h3>Cite the evidence</h3><p>List the sources behind every parameter, grouped by topic.</p></li>
      <li><h3>Publish</h3><p>Commit to the public repository. This website rebuilds itself from it.</p></li>
    </ol>
    <div class="floor">
      <h3>The minimum for every model</h3>
      <ul>
        <li>A map of at least 100 nodes in 8 or more clusters, including drug PK/PD</li>
        <li>At least 15 ODE compartments and 5 treatment scenarios</li>
        <li>A dashboard with at least 6 tabs</li>
        <li>At least 30 references, grouped by section</li>
      </ul>
      <p>Machine-written models can be wrong in ways that read convincingly. Treat each one as a
      well-referenced first draft to check, not as a validated tool.</p>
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
    </div>
    <dl class="pipet-facts">
      <div><dt>Program</dt><dd>Development of clinical trial design methods and regulatory science training
      through 3D microphysiological system–quantitative systems pharmacology modeling</dd></div>
      <div><dt>Funder</dt><dd>Ministry of Food and Drug Safety (MFDS), Republic of Korea, grant RS-2024-00396711</dd></div>
      <div><dt>Period</dt><dd>April 2024 to December 2028</dd></div>
      <div><dt>Host</dt><dd>Pharmacometrics Institute for Practical Education and Training (PIPET),
      College of Medicine, The Catholic University of Korea, Seoul</dd></div>
      <div><dt>Talks</dt><dd><ul class="talks">{''.join(
          f'<li><a href="{slug}/">{e(title)}</a><span>{e(where)}</span></li>' for slug, title, where in TALKS)}</ul></dd></div>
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
                description=desc, body=body, depth=0, path="", version=version, scripts=("library.js",))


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


def model_page(m: dict, prev: dict, nxt: dict, version: str) -> str:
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
    dates = f"Added {fmt_date(m['added'])}."
    if iso_date(m["updated"]) != iso_date(m["added"]):
        dates += f" Last changed {fmt_date(m['updated'])}."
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
    body = f"""
<article class="model">
  <div class="wrap">
    <nav class="crumbs" aria-label="Breadcrumb">
      <a href="../../#library">All models</a>
      <span aria-hidden="true">/</span>
      <a href="../../?cat={m['category_slug']}#library">{e(m['category'])}</a>
    </nav>
    <header class="model-head">
      <h1>{e(m['name'])}{abbr_html(m)}</h1>
      <p class="model-sum">{e(m['summary'])}</p>
      <dl class="figures">{figs}</dl>
      <p class="dates">{dates}</p>
      <div class="cta">
        {'<a class="btn" href="map.svg">Open the full-size map</a>' if f['svg'] else ''}
        <a class="btn btn-quiet" href="{gh_tree(slug)}">All files on GitHub</a>
      </div>
    </header>
  </div>
  <div class="wrap wrap-wide">{viewer}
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
  </div>
  <div class="wrap">
    <nav class="pager" aria-label="Other models">
      <a href="../{prev['slug']}/" rel="prev"><span>Previous</span>{e(prev['name'])}</a>
      <a href="../{nxt['slug']}/" rel="next"><span>Next</span>{e(nxt['name'])}</a>
    </nav>
  </div>
</article>
"""
    summary = m["summary"] or f"Quantitative systems pharmacology model of {m['name']}."
    return page(title=f"{m['name']} QSP model | PIPET MPS QSP Disease Model Library",
                description=summary, body=body, depth=2, path=f"models/{slug}/", version=version,
                scripts=("map.js",),
                og_image=f"{SITE_URL}/models/{slug}/thumb.webp" if m.get("thumb") else None)


def not_found_page(version: str) -> str:
    base = SITE_URL.split("://", 1)[-1].split("/", 1)
    base_path = "/" + (base[1] + "/" if len(base) > 1 and base[1] else "")
    body = """
<section class="lost"><div class="wrap">
  <h1>This page does not exist</h1>
  <p>The address may be mistyped, or the model folder may have been renamed.</p>
  <a class="btn" href="./#library">Browse all models</a>
</div></section>"""
    html_ = page(title="Page not found | QSP Disease Model Library", description="Page not found.",
                 body=body, depth=0, path="404.html", version=version)
    return html_.replace("<head>\n", f'<head>\n<base href="{base_path}">\n', 1)


def catalogue(models: list[dict]) -> str:
    items = []
    for m in models:
        items.append({
            "slug": m["slug"], "name": m["name"], "abbreviation": m["abbr"], "category": m["category"],
            "summary": m["summary"], "page": f"{SITE_URL}/models/{m['slug']}/",
            "added": iso_date(m["added"]), "updated": iso_date(m["updated"]),
            "statistics": {"map_nodes": m["stats"]["nodes"], "map_edges": m["stats"]["edges"],
                           "map_clusters": m["stats"]["clusters"], "ode_states": m["stats"]["states"],
                           "references": m["stats"]["refs"]},
            "files": {k: (gh_blob(v) if v else None) for k, v in m["files"].items()},
        })
    doc = {"name": "QSP Disease Model Library", "publisher": "PIPET MPS, The Catholic University of Korea",
           "homepage": SITE_URL + "/", "source": REPO_URL, "license": "MIT",
           "generated": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
           "count": len(items), "models": items}
    return json.dumps(doc, ensure_ascii=False, indent=1)


def sitemap(models: list[dict]) -> str:
    urls = [f"<url><loc>{SITE_URL}/</loc></url>"]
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
    args = ap.parse_args()

    out = Path(args.out).resolve()
    models = collect()
    print(f"{len(models)} models", file=sys.stderr)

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

    # Talks and anything else already published from docs/ keep their addresses.
    docs = ROOT / "docs"
    if docs.is_dir():
        for sub in docs.iterdir():
            if sub.is_dir() and not (out / sub.name).exists():
                shutil.copytree(sub, out / sub.name)

    for i, m in enumerate(models):
        d = out / "models" / m["slug"]
        d.mkdir(parents=True, exist_ok=True)
        if m["files"]["svg"]:
            shutil.copyfile(ROOT / m["files"]["svg"], d / "map.svg")
        prev, nxt = models[i - 1], models[(i + 1) % len(models)]
        (d / "index.html").write_text(model_page(m, prev, nxt, version), encoding="utf-8")

    (out / "index.html").write_text(index_page(models, version), encoding="utf-8")
    (out / "404.html").write_text(not_found_page(version), encoding="utf-8")
    (out / "models.json").write_text(catalogue(models), encoding="utf-8")
    (out / "sitemap.xml").write_text(sitemap(models), encoding="utf-8")
    (out / "robots.txt").write_text(f"User-agent: *\nAllow: /\nSitemap: {SITE_URL}/sitemap.xml\n", encoding="utf-8")
    (out / ".nojekyll").write_text("", encoding="utf-8")

    missing = [m["slug"] for m in models if not m["summary"]]
    if missing:
        print(f"WARN {len(missing)} model(s) without an English summary: {', '.join(missing)}", file=sys.stderr)
    print(f"site written to {out}", file=sys.stderr)


if __name__ == "__main__":
    main()
