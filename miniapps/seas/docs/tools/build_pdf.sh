#!/usr/bin/env bash
# Build a PDF from one docs/ Markdown file, in the project's report style.
#
#   docs/tools/build_pdf.sh docs/features/ucerf-3d/implementation/qd-stage-solve.md [out.pdf]
#
# Needs: pandoc (>= 2.11), node, and the report-pdf template folder
# (build.js + style.css + node_modules with katex and playwright-core).
# REPORT_PDF points at that folder; default: docs/tools/report-pdf.
# CHROME: a Chrome/Chromium binary (the Mac: the Google Chrome app binary).
# Code links are relative in the Markdown; the PDF pins them to CODE_SHA
# (default: HEAD of the repo holding the file; refused if that file or the
# code is uncommitted, unless CODE_SHA is given). DOC_PATH: the file's path in
# the repo (default: from git; for a draft outside the repo, set it).
# The PDF is a build product: it is not committed (docs/.gitignore).
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
src="${1:?usage: build_pdf.sh FILE.md [OUT.pdf]}"
out="${2:-${src%.md}.pdf}"
tpl="${REPORT_PDF:-$here/report-pdf}"
[ -f "$tpl/build.js" ] || { echo "build_pdf.sh: no build.js in $tpl (set REPORT_PDF)" >&2; exit 1; }
[ -d "$tpl/node_modules/katex" ] || (cd "$tpl" && npm install --silent)
srcdir="$(cd "$(dirname "$src")" && pwd)"
if [ -z "${DOC_PATH:-}" ]; then
  DOC_PATH="$(git -C "$srcdir" ls-files --full-name "$(basename "$src")" 2>/dev/null || true)"
  [ -n "$DOC_PATH" ] || { echo "build_pdf.sh: $src is not tracked in a git repo; set DOC_PATH and CODE_SHA" >&2; exit 1; }
fi
if [ -z "${CODE_SHA:-}" ]; then
  [ -z "$(git -C "$srcdir" status --porcelain)" ] || { echo "build_pdf.sh: uncommitted changes; commit first or set CODE_SHA" >&2; exit 1; }
  CODE_SHA="$(git -C "$srcdir" rev-parse HEAD)"
fi
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
body="$tmp/$(basename "${src%.md}").html"
# gfm-style Markdown with $...$ math; the filter hands math to KaTeX (build.js)
pandoc "$src" -f markdown+tex_math_dollars+pipe_tables+yaml_metadata_block \
       -t html5 --lua-filter "$here/md2body.lua" -M code_sha="$CODE_SHA" -M doc_path="$DOC_PATH" -o "$body"
out_abs="$(cd "$(dirname "$out")" && pwd)/$(basename "$out")"
chrome=()
if [ -n "${CHROME:-}" ]; then chrome=(--chrome "$CHROME")
elif [ -x /opt/pw-browsers/chromium ]; then chrome=(--chrome /opt/pw-browsers/chromium)   # cloud container
fi
(cd "$tpl" && node build.js "$body" "$out_abs" "${chrome[@]}")
