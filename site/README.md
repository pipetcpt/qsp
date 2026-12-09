# Website

Source of the library's public website, https://pipetcpt.github.io/qsp/ — English,
branded for PIPET MPS (https://pipetmps.com/).

GitHub Actions (`.github/workflows/pages.yml`) runs `site/build.py` on every push to
`main` and deploys the result to GitHub Pages. Nothing in this folder needs editing
when a model is added, except one entry in `models_en.json`.

## Pages

| Address | Page |
|---|---|
| `/` | Home: what a model contains, the area directory, browsing by disease type and drug class, latest additions |
| `/models/` | The browser: search, filters (area and group, disease type, rare disease, drug class), sort, card or list layout. Filters live in the URL, e.g. `/models/?area=immuno&type=autoimmune` |
| `/areas/`, `/areas/<area>/` | Every therapeutic area, and one page per area with a section per group |
| `/a-z/` | Alphabetical index |
| `/models/<folder>/` | One model: map viewer, disease type, targeted drugs found in the code, files, run instructions, related models |
| `/models.json` | The whole catalogue, classification included, as JSON |

## What the build reads

| Input | Used for |
|------|---------|
| Model folders (`<disease>/`) | file links, the copied SVG map, thumbnails |
| `*_qsp_model.svg` | map node, edge and cluster counts |
| `*_mrgsolve_model.R` | ODE state count (unique `dxdt_` names) |
| `*_references.md` | reference count |
| `*_mrgsolve_model.R` | targeted drugs, recognised by INN stem (-mab, -cept, -ib, -tide, -siran, -rsen, enzymes, gene and cell therapies) |
| git history | date each model was added |
| `site/taxonomy.json` | therapeutic areas and their groups, disease types, drug classes, the rare-disease definition |
| `site/models_en.json` | each model's English name, abbreviation, summary, area, group, disease types and rare flag |
| README.md gallery table | Korean name (searchable), and a fallback area for a model with no entry |

## Adding a model

Add an entry to `models_en.json`, keyed by the folder name:

```json
"heat-stroke": {
  "name": "Heat Stroke",
  "abbr": "HS",
  "summary": "One plain-text sentence, about 120–240 characters, no citations.",
  "area": "critical",
  "group": "environment",
  "types": ["injury"]
}
```

`area` and `group` are slugs from `taxonomy.json`; `types` holds one or two type
slugs; add `"rare": true` for a rare disease. Then check it:

```bash
python3 site/build.py --check   # PASS, or a list of what is missing or unknown
```

A model is placed in the one area whose specialty manages it, with these
exceptions: complications of cancer treatment go to Oncology › Supportive care,
conditions found only in pregnancy or after birth to Women's health › Pregnancy,
conditions of the newborn to Neonatal, and enzyme-defect metabolic diseases to
Inherited metabolic disorders.

A model without an entry is still published, with a name taken from the README
subtitle, no summary and an area from the README category; the build warns.

## Building locally

```bash
python3 -m pip install pillow
python3 site/build.py                 # writes _site/ (first run renders ~420 thumbnails)
python3 -m http.server -d _site 8000  # open http://localhost:8000
python3 site/build.py --skip-images   # later runs: HTML only, reuses images in _site/
```

Rendered thumbnails are cached in `.site-cache/` (keyed by git blob id). Both
`_site/` and `.site-cache/` are git-ignored.

## Files

- `build.py` — the generator (Python 3.9+, Pillow)
- `models_en.json` — English catalogue text and each model's classification
- `taxonomy.json` — areas, groups, disease types and drug classes
- `static/` — stylesheet, scripts, PIPET MPS logos, favicon, social preview image
