# Website

Source of the library's public website, https://pipetcpt.github.io/qsp/ — English,
branded for PIPET MPS (https://pipetmps.com/).

GitHub Actions (`.github/workflows/pages.yml`) runs `site/build.py` on every push to
`main` and deploys the result to GitHub Pages. Nothing in this folder needs editing
when a model is added, except one line in `models_en.json`.

## What the build reads

| Input | Used for |
|------|---------|
| Model folders (`<disease>/`) | file links, the copied SVG map, thumbnails |
| `*_qsp_model.svg` | map node, edge and cluster counts |
| `*_mrgsolve_model.R` | ODE state count (unique `dxdt_` names) |
| `*_references.md` | reference count |
| README.md gallery table | therapeutic area of each model |
| git history | date each model was added |
| `site/models_en.json` | English name, abbreviation and one-sentence summary |
| `docs/*/` | talk decks, republished at the same addresses |

## Adding a model

Add an entry to `models_en.json`, keyed by the folder name:

```json
"heat-stroke": {
  "name": "Heat Stroke",
  "abbr": "HS",
  "summary": "One plain-text sentence, about 120–240 characters, no citations."
}
```

A model without an entry is still published, with a name taken from the README
subtitle and no summary; the build prints a warning.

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
- `models_en.json` — English catalogue text
- `static/` — stylesheet, scripts, PIPET MPS logos, favicon, social preview image
