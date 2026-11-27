#!/bin/sh
# Regenerate Term_Project_Solutions.pdf from the Markdown source.
# Needs pandoc and Google Chrome (no LaTeX): Markdown -> HTML with MathML -> PDF.
set -e
cd "$(dirname "$0")"
CHROME="${CHROME:-/Applications/Google Chrome.app/Contents/MacOS/Google Chrome}"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

cat > "$TMP/banner.html" <<'HTML'
<div class="banner">
<h1>Term Project Solutions &amp; Mathematical Proofs</h1>
<p>Constructing and Applying Voronoi Diagrams via Divide-and-Conquer &amp; Euclidean Minimum Spanning Trees (Pages 1–6)</p>
</div>
HTML

# The PDF uses its own title banner and section numbering. Each Markdown
# heading is mapped to its PDF heading; an unmapped or missing heading aborts
# the build, so a heading edited in the Markdown cannot slip through unnoticed.
python3 - Term_Project_Solutions.md > "$TMP/solutions.md" <<'PY'
import sys

HEADINGS = {
    "# Term Project Solutions: Constructing and Applying Voronoi Diagrams via Divide-and-Conquer":
        None,  # replaced by the banner
    "## Page 1 & Page 2: Theoretical Foundations (Sections 3.1 – 3.4)":
        "## 1. Theoretical Foundations (Pages 1 & 2 — Sections 3.1–3.4)",
    "### 1. Voronoi Cell Convexity & Planar Complexity (Section 3.1)":
        "### 1.1 Voronoi Cell Convexity & Planar Graph Complexity",
    "### 2. Divide-and-Conquer Recurrence & Master Theorem (Section 3.2)":
        "### 1.2 Divide-and-Conquer Recurrence & Master Theorem Proof",
    "### 3. Proof of Optimality via Reduction from Closest-Pair (Section 3.3)":
        "### 1.3 Formal Proof of Optimality via Reduction (Section 3.3)",
    "## Page 3: Tasks 1 & 2 (Implementation & Complexity Verification)":
        "## 2. Implementation & Empirical Verification (Page 3 — Tasks 1 & 2)",
    "## Page 4: Tasks 3 & 4 (Euclidean MST & Critical Reflection)":
        None,  # the old PDF made Task 3 and Task 4 sections of their own
    "### Task 3: Proof that $\\text{EMST}(S) \\subseteq DT(S)$ & Greedy Interaction":
        "## 3. Euclidean MST via Delaunay Triangulation (Page 4 — Task 3)",
    "### Task 4: Critical Reflection":
        "## 4. Critical Reflection & Submission Guide (Pages 4–6 — Task 4 & Sections 6–7)",
    "## Pages 5 & 6: Rubric Checklist & Submission Deliverables":
        "### Rubric Checklist & Submission Deliverables",
}

seen = set()
for line in open(sys.argv[1], encoding="utf-8").read().split("\n"):
    if line.startswith("#"):
        if line not in HEADINGS:
            sys.exit(f"build_pdf.sh: no PDF heading mapped for: {line}")
        seen.add(line)
        line = HEADINGS[line]
        if line is None:
            continue
    print(line)
missing = set(HEADINGS) - seen
if missing:
    sys.exit("build_pdf.sh: headings not found in the Markdown: " + "; ".join(sorted(missing)))
PY

pandoc "$TMP/solutions.md" -f markdown -t html5 -s --mathml --embed-resources \
  --metadata pagetitle="Term Project Solutions" \
  -c pdf_style.css -B "$TMP/banner.html" -o "$TMP/solutions.html"
cp "$TMP/solutions.html" "${KEEP_HTML:-/dev/null}"

"$CHROME" --headless=new --disable-gpu --no-pdf-header-footer \
  --print-to-pdf="$PWD/Term_Project_Solutions.pdf" "file://$TMP/solutions.html" 2>/dev/null
echo "Wrote $PWD/Term_Project_Solutions.pdf"
