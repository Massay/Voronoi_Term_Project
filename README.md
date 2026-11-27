# Voronoi Diagrams via Divide-and-Conquer, with a Euclidean MST

Term project: construct the Voronoi diagram of *n* planar sites in O(n log n) time by divide-and-conquer, verify it against brute-force baselines, and use it to compute the Euclidean minimum spanning tree.

The diagram is built in the dual. A divide-and-conquer Delaunay triangulation (Guibas & Stolfi, 1985) is dualized to the Voronoi diagram, and the same triangulation feeds Kruskal's algorithm for the EMST. The written proofs, complexity analysis and reflection are in [`solutions/`](solutions/).

## Repository layout

```text
├── README.md
├── Makefile                         # setup / test / verify / bench / pdf shortcuts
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
│   ├── tests/test_checkpoints.py    # 13 checkpoint tests, primitives → EMST
│   ├── benchmarks/
│   │   ├── run_experiments.py       # timing experiments, writes the plots
│   │   ├── correctness_log.py       # 160-trial validation, writes the log
│   │   └── svg_plot.py              # dependency-free SVG charts
│   └── results/                     # timings.csv, two SVG plots, correctness_log.txt
├── docs/proposal.md                 # one-page plan: data structures, merge, test plan
├── solutions/
│   ├── Term_Project_Solutions.md    # source of the written solutions
│   ├── Term_Project_Solutions.pdf   # printable version
│   └── build_pdf.sh, pdf_style.css  # rebuild the PDF from the Markdown
└── .github/workflows/tests.yml      # runs the tests on every push
```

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

The script uses pytest when it is installed and otherwise falls back to a built-in runner with no dependencies. Both run the same 13 tests and take about a second.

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

| Test | Checks |
|---|---|
| `test_primitives`, `test_dcel`, `test_base_cases`, `test_rotation` | Sign conventions, half-edge wiring, the 1–3 site base cases, rotational order |
| `test_bruteforce`, `test_bowyer_watson` | The two oracles themselves |
| `test_worked_example` | The hand-traced merge of two vertical triples |
| `test_dc_matches_bowyer_watson`, `test_dc_larger_inputs` | Divide-and-conquer triangulation equals Bowyer–Watson on 200 small random inputs and on 50, 200 and 500 sites |
| `test_dc_degenerate_inputs` | Collinear, cocircular and lattice inputs: empty circumcircles and Euler counts |
| `test_voronoi_matches_bruteforce` | Voronoi vertices equal the brute-force cell vertices |
| `test_emst_matches_bruteforce`, `test_emst_from_divide_conquer` | Delaunay EMST equals Prim on the complete graph |

## Correctness log

```bash
make verify          # or: cd code && python3 -m benchmarks.correctness_log
```

This takes about 20 seconds and writes [`code/results/correctness_log.txt`](code/results/correctness_log.txt). It runs 160 trials over six input families (uniform, clustered, shared x-coordinates, integer lattice, points on a circle, collinear) and four checks per trial:

| Check | Meaning | Result |
|---|---|---|
| `delaunay` | Every triangle has an empty circumcircle (exact predicates); triangle and edge counts match Euler's formula | 160/160 |
| `oracle` | Triangle set equals Bowyer–Watson's (general-position inputs up to 400 sites) | 90/90 |
| `voronoi` | Voronoi vertices equal the brute-force half-plane-clipping vertices (up to 60 sites) | 120/120 |
| `emst` | Kruskal on Delaunay edges gives n − 1 edges with Prim's total weight | 160/160 |

The seeds are fixed, so the log is reproducible. The script exits with an error if any check fails.

## Timing experiments

```bash
make bench           # or: cd code && python3 -m benchmarks.run_experiments
```

This takes about a minute. It times the divide-and-conquer construction (sort, triangulation and dualization) for n from 250 to 20,000, fits T(n) = c · n log₂ n + b, times the O(n²) Bowyer–Watson oracle for contrast, and cross-checks the EMST weight against Prim. It writes `timings.csv` and two plots to `code/results/`. The figures below are from one run on CPython 3.13; timings vary by machine and run.

![Runtime of both algorithms on log-log axes](code/results/runtime_scaling.svg)

On log–log axes the slope is the empirical exponent: 1.06 for divide-and-conquer, 2.01 for Bowyer–Watson. At n = 1,000 divide-and-conquer took 0.067 s against 0.72 s.

![Divide-and-conquer time against n log2 n with least-squares fit](code/results/nlogn_fit.svg)

Against n log₂ n the times fall on a line (R² = 0.9996), with T(n) / (n log₂ n) between 5.5 and 7.7 µs over the whole range.

## How degenerate inputs are handled

- **Exact predicate signs.** `orient` and `incircle` are computed in floating point with a forward error bound; when the result is within the bound they are recomputed exactly with rational arithmetic. The merge therefore never acts on a wrong sign, which is what makes it terminate and stay correct on nearly collinear or cocircular sites.
- **Cocircular sites** (four or more on one circle) have several valid Delaunay triangulations. The algorithm returns one of them; its Voronoi dual has coincident vertices joined by a zero-length edge. No input perturbation is used.
- **Collinear sites.** The three-site base case returns a two-edge path, and an entirely collinear input yields a path with no triangles and no Voronoi vertices.
- **Equal x-coordinates.** Sites are ordered lexicographically by (x, y), so the two halves of every split are still separated.
- **Duplicate sites** are dropped by `delaunay()`; `divide_and_conquer()` itself requires distinct points.

Limitation: circumcenter *coordinates* are ordinary floating point, so Voronoi vertices of very thin triangles are less accurate than the combinatorial structure, which is exact.

## Using the code

Run from inside `code/`:

```python
from src.divide_conquer import delaunay
from src.voronoi import voronoi_from_delaunay, voronoi_edges
from src.emst import emst_from_dcel

dcel = delaunay([(0, 0), (4, 0), (0, 3), (5, 5), (2, 1)])   # ids = input indices
cells = voronoi_from_delaunay(dcel)      # {site id: Voronoi cell vertices, CCW}
segments, rays = voronoi_edges(dcel)     # finite and unbounded Voronoi edges
tree = emst_from_dcel(dcel)              # [(u, v, length), ...]
```

Input points must be distinct; `delaunay` drops exact duplicates. Cells of sites on the convex hull are unbounded, so `voronoi_from_delaunay` returns their finite vertices as an open chain and `voronoi_edges` returns the unbounded edges as rays.

## Rebuilding the solutions PDF

```bash
make pdf             # or: solutions/build_pdf.sh
```

This needs [pandoc](https://pandoc.org) and Google Chrome (set `CHROME` to the browser binary if it is not in the default macOS location). No LaTeX installation is required.
