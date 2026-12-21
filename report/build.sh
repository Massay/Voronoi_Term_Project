#!/bin/sh
# Build report.pdf and slides.pdf from their Markdown sources.
# Needs pandoc and Google Chrome (no LaTeX): Markdown -> HTML with MathML -> PDF.
# The figures are read from ../code/results/ (make bench, benchmarks.draw_diagram).
set -e
cd "$(dirname "$0")"
CHROME="${CHROME:-/Applications/Google Chrome.app/Contents/MacOS/Google Chrome}"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

build() {   # build <name> <page title> [extra pandoc options]
    name="$1"; title="$2"; shift 2
    pandoc "$name.md" -f markdown -t html5 -s --mathml --embed-resources \
        --metadata pagetitle="$title" -c "$name.css" "$@" -o "$TMP/$name.html"
    [ -n "$KEEP_HTML" ] && cp "$TMP/$name.html" "$KEEP_HTML/$name.html"
    "$CHROME" --headless=new --disable-gpu --no-pdf-header-footer \
        --print-to-pdf="$PWD/$name.pdf" "file://$TMP/$name.html" 2>/dev/null
    echo "Wrote $PWD/$name.pdf"
}

build report "Voronoi Diagrams via Divide-and-Conquer: Report"
build slides "Voronoi Diagrams via Divide-and-Conquer: Slides" --section-divs
