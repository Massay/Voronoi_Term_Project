# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A term-project bundle: a pure-Python (stdlib only) divide-and-conquer Delaunay/Voronoi constructor with a Euclidean MST application in `code/`, plus the written proofs and reflection in `solutions/`. The code follows a lab sheet whose module names, function signatures and checkpoint tests are kept on purpose (`base_case`, `merge(dl, l_left, l_right, dr, r_left, r_right)`, `neighbors_ccw`, `emst_from_dcel`, …) — don't rename them.

`solutions/Term_Project_Solutions.md` is the source of the PDF and quotes file names and benchmark figures from the code, so behaviour changes in `code/` may need matching edits there. After editing the Markdown, regenerate the PDF with `solutions/build_pdf.sh` (pandoc → HTML with MathML → headless Chrome; there is no LaTeX engine on this machine). The PDF's look lives in `solutions/pdf_style.css`, and the PDF's title banner and section headings ("1.", "1.1", …) are set in the script, not taken from the Markdown: every Markdown heading is mapped to a PDF heading there, and the build aborts if a heading is added or reworded without updating the map.

## Commands

The Python modules import each other as `src.*`, so Python commands must run from `code/`. `code/run_tests.sh` and the root `Makefile` (`make test`, `make bench`, `make pdf`) handle that themselves. No build or lint step. CI (`.github/workflows/tests.yml`) runs the test script on Python 3.9 and 3.13, so keep the code 3.9-compatible.

```bash
# All checkpoint tests: pytest if installed, otherwise the built-in runner
# (pytest is not installed in this machine's default python3)
code/run_tests.sh

# A single test
code/run_tests.sh -k primitives                         # needs pytest
cd code && python3 -c "from tests.test_checkpoints import test_dc_matches_bowyer_watson as t; t()"

# Scaling benchmark (about 3 minutes; sizes and trial count are fixed by the assignment brief); rewrites code/results/timings.csv and the two SVG plots
cd code && python3 -m benchmarks.run_experiments

# Correctness log (about 25 s); rewrites code/results/correctness_log.txt
cd code && python3 -m benchmarks.correctness_log
```

`report/` holds the final report and slides (`report.md`, `slides.md` → PDFs via `report/build.sh` or `make report`, same pandoc + Chrome pipeline as the solutions). Slides are one `#` heading per slide, laid out by `slides.css`; check the rendered PDF for overflow after editing, since overflowing text is clipped silently. The report must stay within 8–10 pages.

`code/results/` is committed on purpose (course deliverables). Timings differ on every run, and the README, the solutions Markdown, `report/report.md` and `report/slides.md` all quote the figures of the committed run, so after re-running the benchmark update those numbers too (and rebuild the PDFs). The plots come from `benchmarks/svg_plot.py`, a small stdlib-only SVG writer — matplotlib is deliberately not a dependency.

## Architecture

The Voronoi diagram is never built directly. `divide_conquer.py` builds the Delaunay triangulation, and everything else reads that DCEL: `voronoi.py` dualizes it (lists of cells/edges, and `voronoi_dcel()` for a proper Voronoi half-edge structure), `emst.py` runs Kruskal on its edges. Two independent oracles validate it: `bowyer_watson.py` (O(n²) Delaunay, ghost triangles instead of a super-triangle) and `bruteforce.py` (O(n³) Voronoi cells by half-plane clipping).

Dependency order: `primitives` → `dcel` → `divide_conquer` → `voronoi`, `emst`.

### The DCEL has two views of the same edges

- **Rotational rings** (`onext` / `oprev`: next half-edge out of the same origin, CCW / CW). These are the source of truth and the only thing the merge maintains. `DCEL.connect` and `DCEL.delete_edge` are the O(1) Guibas–Stolfi operations on them; `DCEL.half_edge(u, v)` instead finds the ring position by angle in O(degree) and is meant for building small structures and oracles' output, not for the merge.
- **Face pointers** (`nxt` / `prev`). Derived from the rings by `DCEL.rebuild_faces()`, which `divide_and_conquer` calls once at the end. After `merge` alone they are stale. A half-edge whose left face is the unbounded face has `nxt is None`; that is how hull edges are recognised everywhere (`triangles()`, `voronoi.py`, the tests).

Translating from the Guibas–Stolfi paper: `Sym` = `twin`, `Onext` = `onext`, `Oprev` = `oprev`, `Lnext` = `twin.oprev`, `Rprev` = `twin.onext`.

### Conventions that are easy to get wrong

- "Leftmost/rightmost" means lexicographic `(x, y)` order throughout. `divide_and_conquer` sorts its input; `merge` requires every vertex of `dl` to be lexicographically below every vertex of `dr`, and fuses `dr` into `dl` in place.
- `hull_edge_ccw(v)` / `hull_edge_cw(v)` are only valid for the lexicographically smallest / largest vertex of a connected component.
- Vertex ids are `Point.id`, chosen by the caller, and must be distinct; input points must be distinct too. `delaunay(coords)` is the convenience wrapper that drops duplicates and uses input indices as ids.
- `incircle(a, b, c, d)` requires `(a, b, c)` CCW. `orient` and `incircle` return an exact *sign* (float filter with a `Fraction` fallback) but not an exact magnitude near zero, so compare them with 0, never with an epsilon. The merge relies on this to terminate on cocircular and collinear input.
- The collinear 3-point base case returns the path a–b–c. The lab sheet suggests connecting only the endpoints; that orphans the middle vertex.
- `emst_from_dcel` has no fallback on purpose: fewer than n−1 edges means the triangulation is broken, and the tests assert the count.
- `voronoi_from_delaunay` returns closed polygons for interior sites and open chains of finite vertices for hull sites; unbounded edges come from `voronoi_edges` as rays.

### Testing changes to the merge

`test_dc_matches_bowyer_watson` and `test_dc_larger_inputs` compare triangle sets with the oracle, which is only meaningful for inputs in general position. For degenerate inputs (lattices, cocircular points) the triangulation is not unique, so use `_assert_delaunay` in the test file, which checks empty circumcircles, the Euler counts (2n−2−h triangles, 3n−3−h edges) and pointer consistency.
