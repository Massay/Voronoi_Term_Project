# Voronoi Diagrams via Divide-and-Conquer, with a Euclidean MST

Term project: construct the Voronoi diagram of *n* planar sites in O(n log n) time by divide-and-conquer, verify it against brute-force baselines, and use it to compute the Euclidean minimum spanning tree.

The diagram is built in the dual. A divide-and-conquer Delaunay triangulation (Guibas & Stolfi, 1985) is dualized to the Voronoi diagram, and the same triangulation feeds Kruskal's algorithm for the EMST. The written proofs, complexity analysis and reflection are in [`solutions/`](solutions/).

## Repository layout

```text
├── README.md
├── Makefile                         # setup / test / bench / pdf shortcuts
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
│   └── benchmarks/run_experiments.py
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

## Running the benchmark

```bash
make bench           # or: cd code && python3 -m benchmarks.run_experiments
```

This takes about a minute. It times the divide-and-conquer construction for n from 250 to 20,000, fits T(n) = c · n log₂ n + b, times the O(n²) Bowyer–Watson oracle for comparison, and cross-checks the EMST weight against Prim. One run on CPython 3.13 gave R² = 0.9998 for the n log n fit and a log–log slope of 1.07, against 2.04 for Bowyer–Watson.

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
