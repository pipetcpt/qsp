# Website

Source of the library's public website, https://qsp.pipetmps.com/ — English,
branded for PIPET MPS (https://pipetmps.com/).

GitHub Pages serves the `gh-pages` branch. GitHub Actions
(`.github/workflows/pages.yml`) can build and deploy it on every push to `main`; while
Actions is off, publish by hand with `site/deploy.sh` (see below). Nothing in this
folder needs editing when a model is added, except one entry in `models_en.json`.

## Pages

| Address | Page |
|---|---|
| `/` | Home: what a model contains, the area directory, drugs by ATC main group, browsing by disease type and drug modality, latest additions |
| `/models/` | The browser: search, filters (validation, area and group, drug, ATC drug group, disease type, rare disease, drug modality), sort, card or list layout. Filters live in the URL, e.g. `/models/?area=immuno&type=autoimmune&valid=1` |
| `/areas/`, `/areas/<area>/` | Every therapeutic area, and one page per area with a section per group |
| `/a-z/` | Alphabetical index |
| `/drugs/`, `/drugs/<drug>/` | Every drug named in the models, by WHO ATC class, with a filter box; one page per drug with its ATC codes, the models that use it and the other drugs of its class |
| `/models/<folder>/` | One model: validation result (or its place in the queue), map viewer, disease type, the drugs in the model by ATC group, files, run instructions, related models |
| `/validation/` | Validation progress, what each validation checks, and every validated model with its report |
| `/about/` | PIPET MPS, the principal investigator and the team photo |
| `/models.json` | The whole catalogue, classification included, as JSON |

## What the build reads

| Input | Used for |
|------|---------|
| Model folders (`<disease>/`) | file links, the copied SVG map, thumbnails |
| `*_qsp_model.svg` | map node, edge and cluster counts |
| `*_mrgsolve_model.R` | ODE state count (unique `dxdt_` names) |
| `*_references.md` | reference count |
| `*_mrgsolve_model.R`, `*_shiny_app.R` | the drugs each model names, matched against `site/drugs.json` (a substance the body also makes, such as insulin, counts only next to a dose) |
| `*_mrgsolve_model.R` | drug modality, recognised by INN stem (-mab, -cept, -ib, -tide, -siran, -rsen, enzymes, gene and cell therapies) |
| `site/drugs.json` | drug names, synonyms and WHO ATC codes and names (made by `make_drugs.py`) |
| git history | date each model was added |
| `site/taxonomy.json` | therapeutic areas and their groups, disease types, drug classes, the rare-disease definition |
| `site/models_en.json` | each model's English name, abbreviation, summary, area, group, disease types and rare flag |
| README.md gallery table | Korean name (searchable), and a fallback area for a model with no entry |
| `validation.md` | which models are validated: date, verdict before and after, findings, report link, next in the queue (the "Validated by" column is not published) |
| `*_validation_report.md`, `*_validation.R`, `*_validation_output.txt`, `*_calibration.csv` | extra rows in a model's file table |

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

## The drug lexicon

`drugs.json` lists the drugs the models name, each with its search terms and WHO ATC
codes, plus the names of every ATC level used. It is made by `make_drugs.py` from the
WHO ATC index (a community CSV of the 2026 index, downloaded once into `.site-cache/`;
the CSV itself is not committed) and the lists at the top of that script: synonyms and
abbreviations, display names, body substances that need a dose nearby, phrases that only
look like a drug ("insulin resistance"), and drugs not yet in ATC with their class.
Regenerate it after models are added or the lists change:

```bash
python3 site/make_drugs.py   # keeps only drugs that some model names
```

ATC codes and names belong to the WHO Collaborating Centre for Drug Statistics
Methodology, Oslo, and are used here for non-commercial purposes; the site credits them on
every drug page.

## Building locally

```bash
python3 -m pip install pillow
python3 site/build.py                 # writes _site/ (first run renders ~420 thumbnails)
python3 -m http.server -d _site 8000  # open http://localhost:8000
python3 site/build.py --skip-images   # later runs: HTML only, reuses images in _site/
```

Rendered thumbnails are cached in `.site-cache/` (keyed by git blob id). Both
`_site/` and `.site-cache/` are git-ignored.

## Publishing by hand

```bash
git pull                                  # the site shows what is in this checkout
PYTHON=/path/to/python site/deploy.sh     # a Python with Pillow
```

`deploy.sh` runs the check, builds `_site/`, copies it over a fresh clone of the
`gh-pages` branch, commits, pushes and asks GitHub Pages to rebuild. The custom
domain is kept by the `CNAME` file the build writes.

## Files

- `build.py` — the generator (Python 3.9+, Pillow)
- `models_en.json` — English catalogue text and each model's classification
- `taxonomy.json` — areas, groups, disease types and drug modalities
- `drugs.json` — drug names and ATC codes, generated by `make_drugs.py`
- `make_drugs.py` — builds `drugs.json` from the WHO ATC index
- `static/` — stylesheet, scripts, PIPET MPS logos, favicon, social preview image, About-page photos
- `deploy.sh` — build and publish to `gh-pages` by hand
