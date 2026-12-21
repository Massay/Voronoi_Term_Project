# GROUP MEMBERS

1. SALIEU SALLAH - 22716171
2. MASSAY BAH - 22616119

# UNIVERSITY OF THE GAMBIA

# SCHOOL OF INFORMATION AND COMMUNICATIONS TECHNOLOGY (ITC)

# Voronoi Diagrams via Divide-and-Conquer, with a Euclidean MST

Term project: construct the Voronoi diagram of _n_ planar sites in O(n log n) time by divide-and-conquer, verify it against brute-force baselines, and use it to compute the Euclidean minimum spanning tree.

The diagram is built in the dual. A divide-and-conquer Delaunay triangulation (Guibas & Stolfi, 1985) is dualized to the Voronoi diagram, and the same triangulation feeds Kruskal's algorithm for the EMST. The final report and presentation slides are in [`report/`](report/), and the worked solutions to the theory questions in [`solutions/`](solutions/).

![Delaunay triangulation, Voronoi diagram and EMST of 36 random sites](code/results/diagram.svg)

The figure is drawn by `cd code && python3 -m benchmarks.draw_diagram`.

## Repository layout

```text
├── README.md
├── Makefile                         # setup / test / verify / bench / stress / pdf / report
├── code/
│   ├── requirements.txt             # pytest only; the code itself is standard-library Python
│   ├── run_tests.sh                 # test script
│   ├── src/
│   │   ├── primitives.py            # Point, orient, incircle (exact signs), circumcenter
│   │   ├── dcel.py                  # half-edge structure with rotational rings
│   │   ├── divide_conquer.py        # O(n log n) divide-and-conquer Delaunay (zipper merge)
│   │   ├── voronoi.py               # Delaunay → Voronoi dualization
│   │   ├── emst.py                  # Kruskal EMST on Delaunay edges, O(n²) Prim reference
│   │   ├── bruteforce.py            # oracle 1: O(n³) half-plane-clipping Voronoi cells
│   │   └── bowyer_watson.py         # oracle 2: O(n²) incremental Delaunay
│   ├── tests/test_checkpoints.py    # 14 checkpoint tests, primitives → EMST
│   ├── benchmarks/
│   │   ├── run_experiments.py       # timing experiments, writes the plots
│   │   ├── correctness_log.py       # 175-trial validation, writes the log
│   │   ├── stress.py                # time and peak memory for large n
│   │   ├── draw_diagram.py          # sample Voronoi/Delaunay/EMST figure
│   │   └── svg_plot.py              # dependency-free SVG charts
│   └── results/                     # timings.csv, SVG figures, correctness_log.txt
├── report/
│   ├── report.md, report.pdf        # final report
│   ├── slides.md, slides.pdf        # presentation (8 slides)
│   └── build.sh, report.css, slides.css
├── docs/proposal.md                 # one-page plan: data structures, merge, test plan
├── solutions/
│   ├── Term_Project_Solutions.md    # source of the written solutions
│   ├── Term_Project_Solutions.pdf   # printable version
│   └── build_pdf.sh, pdf_style.css  # rebuild the PDF from the Markdown
└── .github/workflows/tests.yml      # runs the tests on every push
```

## Data structures and merge procedure

**Half-edge structure (`code/src/dcel.py`).** The Delaunay triangulation is stored as a DCEL. Every undirected edge is a pair of twin half-edges; a half-edge `u→v` stores

| Field            | Meaning                                                                                 |
| ---------------- | --------------------------------------------------------------------------------------- |
| `origin`, `dest` | ids of its endpoints                                                                    |
| `twin`           | the opposite half-edge `v→u`                                                            |
| `onext`, `oprev` | next half-edge leaving `origin`, counter-clockwise / clockwise (the rotational ring)    |
| `nxt`, `prev`    | next / previous half-edge around the triangle on its left; `None` on the unbounded face |

The rings are what the merge edits, each insertion and deletion in O(1). Face pointers are rebuilt from the rings once at the end. `DCEL.edge` maps `(u, v)` to its half-edge.

**Voronoi DCEL (`code/src/voronoi.py`).** `voronoi_dcel()` dualizes the triangulation in O(n) into a half-edge structure of the Voronoi diagram: vertices are circumcenters, each half-edge bounds one site's cell and has a twin in the neighbouring cell, and `nxt` walks a cell boundary counter-clockwise. Unbounded edges have an end at infinity and store their ray direction.

**Divide (`code/src/divide_conquer.py`).** Sort the sites lexicographically by (x, y), split at the median and recurse. Base cases are 1, 2 or 3 sites: no edge, one edge, and a triangle (or a two-edge path when collinear).

**Merge.** `merge()` joins the triangulations of the left half L and the right half R in time linear in |L| + |R|:

1. Walk along the two convex hulls to the lower common tangent. It is the first _bridge_ edge between L and R.
2. At the current bridge (ℓ, r), take the next edge counter-clockwise around ℓ and the next edge clockwise around r as candidates.
3. Delete a candidate while the edge after it ends inside the circle through ℓ, r and the candidate's endpoint (`incircle` test); it cannot be in the merged triangulation.
4. Connect the bridge to the candidate whose circle is empty, which adds one triangle and a new bridge. Stop when no candidate lies above the bridge: that bridge is the upper common tangent.

Each bridge edge is the dual of one edge of the separating chain between Vor(L) and Vor(R) in the classical formulation, so the upward "zipper" traces that chain in the dual. Every step deletes an edge or adds a bridge, and both happen fewer than 3n times, which gives the linear bound.

## Requirements

- Python 3.9 or newer (tested on 3.9 and 3.13). No third-party packages are needed to run the code.
- Optional: `pytest`, for per-test output and test selection.
- Optional: `make`, for the shortcuts below. Every `make` target is a one-line command you can also run by hand.

## Build and setup

There is nothing to compile. Clone the repository and, if you want pytest, install it:

```bash
git clone <repository-url>
cd <repository-folder>

python3 -m venv .venv && source .venv/bin/activate   # optional
make setup                                           # = pip install -r code/requirements.txt
```

## Running the tests

```bash
make test            # or: code/run_tests.sh
```

The script uses pytest when it is installed and otherwise falls back to a built-in runner with no dependencies. Both run the same 14 tests and take about a second.

To run a single test (needs pytest):

```bash
code/run_tests.sh -k primitives
```

Without the script, from inside `code/`:

```bash
cd code
pytest tests/test_checkpoints.py -v      # with pytest
python3 -m tests.test_checkpoints        # without
```

What the tests check:

| Test                                                               | Checks                                                                                                                                        |
| ------------------------------------------------------------------ | --------------------------------------------------------------------------------------------------------------------------------------------- |
| `test_primitives`, `test_dcel`, `test_base_cases`, `test_rotation` | Sign conventions, half-edge wiring, the 1–3 site base cases, rotational order                                                                 |
| `test_bruteforce`, `test_bowyer_watson`                            | The two oracles themselves                                                                                                                    |
| `test_worked_example`                                              | The hand-traced merge of two vertical triples                                                                                                 |
| `test_dc_matches_bowyer_watson`, `test_dc_larger_inputs`           | Divide-and-conquer triangulation equals Bowyer–Watson on 200 small random inputs and on 50, 200 and 500 sites                                 |
| `test_dc_degenerate_inputs`                                        | Collinear, cocircular and lattice inputs: empty circumcircles and Euler counts                                                                |
| `test_voronoi_matches_bruteforce`                                  | Voronoi vertices equal the brute-force cell vertices                                                                                          |
| `test_voronoi_dcel`                                                | Voronoi half-edge structure: each vertex equidistant from three sites with none closer, cells are closed cycles, unbounded cells = hull sites |
| `test_emst_matches_bruteforce`, `test_emst_from_divide_conquer`    | Delaunay EMST equals Prim on the complete graph                                                                                               |

## Correctness log

```bash
make verify          # or: cd code && python3 -m benchmarks.correctness_log
```

This takes about 25 seconds and writes [`code/results/correctness_log.txt`](code/results/correctness_log.txt). It runs 175 trials over six input families (uniform, clustered, shared x-coordinates, integer lattice, points on a circle, collinear) and four checks per trial:

| Check      | Meaning                                                                                                                                                                                    | Result  |
| ---------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | ------- |
| `delaunay` | Every triangle has an empty circumcircle (exact predicates), i.e. every Voronoi vertex is equidistant from three sites with no site closer; triangle and edge counts match Euler's formula | 175/175 |
| `voronoi`  | Voronoi vertices equal the O(n³) brute-force half-plane-clipping vertices (up to 200 sites)                                                                                                | 155/155 |
| `oracle`   | Triangle set equals Bowyer–Watson's (general-position inputs up to 400 sites)                                                                                                              | 90/90   |
| `emst`     | Kruskal on Delaunay edges gives n − 1 edges with Prim's total weight (up to 1,000 sites)                                                                                                   | 175/175 |

The seeds are fixed, so the log is reproducible. The script exits with an error if any check fails.

## Timing experiments

```bash
make bench           # or: cd code && python3 -m benchmarks.run_experiments
```

This takes about three minutes. It times the divide-and-conquer construction (sort, triangulation and dualization; no I/O) for n = 10², 3·10², 10³, 3·10³, 10⁴, 3·10⁴ and 10⁵ with 5 trials each, fits T(n) = c · n log₂ n + b, times the O(n²) Bowyer–Watson oracle for contrast, and cross-checks the EMST weight against Prim. It writes `timings.csv` and two plots to `code/results/`. The figures below are from one run on CPython 3.13; timings vary by machine and run.

![Divide-and-conquer time against n log2 n with least-squares fit](code/results/nlogn_fit.svg)

Against n log₂ n the times fall on a line: c = 6.5 µs and R² = 0.9999, with T(n) / (n log₂ n) between 5.2 and 6.5 µs over three orders of magnitude. 100,000 sites take 10.8 s.

![Runtime of both algorithms on log-log axes](code/results/runtime_scaling.svg)

On log–log axes the slope is the empirical exponent: 1.14 for divide-and-conquer and 1.99 for Bowyer–Watson. The excess over 1 is largely Python's garbage collector, which accounts for about a quarter of the time at n = 10⁵. At n = 1,000 divide-and-conquer took 0.064 s against 0.74 s.

For larger inputs, `make stress` (or `cd code && python3 -m benchmarks.stress 100000 1000000`) reports time and peak memory for one run per size.

## How degenerate inputs are handled

- **Exact predicate signs.** `orient` and `incircle` are computed in floating point with a forward error bound; when the result is within the bound they are recomputed exactly with rational arithmetic. The merge therefore never acts on a wrong sign, which is what makes it terminate and stay correct on nearly collinear or cocircular sites.
- **Cocircular sites** (four or more on one circle) have several valid Delaunay triangulations. The algorithm returns one of them; its Voronoi dual has coincident vertices joined by a zero-length edge. No input perturbation is used.
- **Collinear sites.** The three-site base case returns a two-edge path, and an entirely collinear input yields a path with no triangles and no Voronoi vertices.
- **Equal x-coordinates.** Sites are ordered lexicographically by (x, y), so the two halves of every split are still separated.
- **Duplicate sites** are dropped by `delaunay()`; `divide_and_conquer()` itself requires distinct points.

Limitation: circumcenter _coordinates_ are ordinary floating point, so Voronoi vertices of very thin triangles are less accurate than the combinatorial structure, which is exact.

## Using the code

Run from inside `code/`:

```python
from src.divide_conquer import delaunay
from src.voronoi import voronoi_dcel, voronoi_from_delaunay, voronoi_edges
from src.emst import emst_from_dcel

dcel = delaunay([(0, 0), (4, 0), (0, 3), (5, 5), (2, 1)])   # ids = input indices
vor = voronoi_dcel(dcel)                 # Voronoi diagram as a half-edge structure
cells = voronoi_from_delaunay(dcel)      # {site id: Voronoi cell vertices, CCW}
segments, rays = voronoi_edges(dcel)     # finite and unbounded Voronoi edges
tree = emst_from_dcel(dcel)              # [(u, v, length), ...]
```

Input points must be distinct; `delaunay` drops exact duplicates. Cells of sites on the convex hull are unbounded, so `voronoi_from_delaunay` returns their finite vertices as an open chain and `voronoi_edges` returns the unbounded edges as rays.

## Rebuilding the PDFs

```bash
make pdf             # solutions/Term_Project_Solutions.pdf
make report          # report/report.pdf and report/slides.pdf
```

Both need [pandoc](https://pandoc.org) and Google Chrome (set `CHROME` to the browser binary if it is not in the default macOS location). No LaTeX installation is required.

# Voronoi_Term_Project
