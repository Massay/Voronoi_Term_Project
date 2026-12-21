# Proposal and Algorithm Design (Week 4)

**Project:** Constructing and applying Voronoi diagrams via divide-and-conquer, with a Euclidean minimum spanning tree as the application.

## Approach

Build the Voronoi diagram through its dual. The Delaunay triangulation DT(S) is constructed by divide-and-conquer (Guibas & Stolfi, 1985) and then dualized: each triangle gives a Voronoi vertex (its circumcenter) and each Delaunay edge gives a Voronoi edge. Working in the dual keeps every object finite — no unbounded edges during the merge — and the same triangulation is the input to the EMST.

## Data structures

- **Point**: immutable `(x, y, id)`.
- **Half-edge structure (DCEL)**: each directed edge stores `origin`, `dest`, `twin`, the face pointers `nxt`/`prev`, and its neighbours in the rotational ring around its origin (`onext`/`oprev`). The ring gives "next edge counter-clockwise around a vertex" in O(1), which is the only query the merge needs, and lets a bridge edge be inserted or an edge deleted in O(1).
- **Union–find** with path compression and union by rank, for Kruskal.

## Divide and merge strategy

1. Sort the sites lexicographically by (x, y) once; split at the median. Lexicographic order keeps the halves separated even when x-coordinates tie.
2. Base cases for 1, 2 and 3 sites: nothing, one edge, and one triangle (or a two-edge path if the three sites are collinear).
3. Merge by the "zipper": find the lower common tangent of the two hulls, then walk upward. At each step, delete the left and right candidate edges that fail the empty-circle test against the current bridge, and connect the bridge to whichever surviving candidate's circle is empty. Stop at the upper common tangent.

Each edge is created or deleted at most once per merge, so the merge is O(n) and T(n) = 2T(n/2) + Θ(n) = Θ(n log n).

## Degeneracies

The merge is only safe if `orient` and `incircle` never return a wrong sign. Both will be evaluated in floating point with an error bound and re-evaluated in exact rational arithmetic when the result is too close to zero. With exact signs, collinear and cocircular sites need no perturbation: ties resolve to one of the valid triangulations. Duplicate sites are removed before construction.

## Test plan

| Stage | Check |
|---|---|
| Primitives, DCEL, base cases, rotation helpers | Hand-computed unit checks |
| Merge | Hand trace of two vertical triples; triangle set equal to an independent O(n²) Bowyer–Watson triangulation on random inputs |
| Voronoi dual | Vertices equal those of an O(n³) brute-force construction (each cell clipped by all n − 1 bisector half-planes) |
| Degenerate inputs | Collinear, cocircular, lattice and shared-x sites: empty-circumcircle property and Euler counts (2n − 2 − h triangles, 3n − 3 − h edges) |
| EMST | Kruskal on DT(S) has n − 1 edges and the same weight as Prim on the complete graph |
| Complexity | Time for n = 10² to 10⁵ (5 trials each), fit against n log₂ n, log–log slope; Bowyer–Watson timed for contrast |

## Timeline

Week 5: constructor and brute-force validator. Week 6: experiments, timing plots, correctness log, EMST. Week 7: report and presentation.
