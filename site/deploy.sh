#!/usr/bin/env bash
# Build the website and publish it to the gh-pages branch, which GitHub Pages serves.
# Use this while GitHub Actions is off:
#
#   site/deploy.sh                      # build from this checkout and publish
#   PYTHON=/path/to/python site/deploy.sh   # a Python that has Pillow
#
# The site is built from the files in this checkout, so pull main first.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="${PYTHON:-python3}"
OUT="${OUT:-$ROOT/_site}"
REPO="pipetcpt/qsp"

git -C "$ROOT" fetch --quiet origin main || true
if [ "$(git -C "$ROOT" rev-parse HEAD)" != "$(git -C "$ROOT" rev-parse origin/main 2>/dev/null || echo none)" ]; then
  echo "note: this checkout is not at origin/main; the site will show what is here" >&2
fi

"$PY" "$ROOT/site/build.py" --check
"$PY" "$ROOT/site/build.py" --out "$OUT"

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
git clone --quiet --depth 1 --branch gh-pages "$(git -C "$ROOT" remote get-url origin)" "$WORK/www"
rsync -a --delete --exclude .git "$OUT"/ "$WORK/www"/

cd "$WORK/www"
git add -A
if git diff --cached --quiet; then
  echo "gh-pages is already up to date"
  exit 0
fi
SRC="$(git -C "$ROOT" rev-parse --short HEAD)"
git commit --quiet -m "Deploy website from $SRC"
git push --quiet origin gh-pages
if command -v gh >/dev/null 2>&1; then
  gh api -X POST "repos/$REPO/pages/builds" >/dev/null 2>&1 || true
fi
echo "Published $SRC to gh-pages; https://qsp.pipetmps.com/ updates within a few minutes."
