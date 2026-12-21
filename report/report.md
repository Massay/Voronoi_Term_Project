# Constructing and Applying Voronoi Diagrams via Divide-and-Conquer {.title}

Massay Bah - 22616119\
Salieu Sallah - 22716171

**Abstract.** This report describes an $O(n \log n)$ divide-and-conquer construction of the Voronoi diagram of $n$ sites in the plane, and its use to compute the Euclidean minimum spanning tree (EMST). The diagram is built through its dual, the Delaunay triangulation, using the merge of Guibas and Stolfi. I derive the recurrence and its solution, prove that $\Omega(n \log n)$ is a lower bound, and prove that the EMST is a subgraph of the Delaunay triangulation. The implementation is checked against two independent brute-force constructions on 175 inputs, including collinear, cocircular and lattice configurations, with no failures. Measured running time grows as $n \log_2 n$ ($R^2 = 0.9999$) for up to 100,000 sites.

## 1. Introduction and problem statement

Given a set $S = \{p_1, \dots, p_n\}$ of distinct points in the plane, called _sites_, the Voronoi diagram $\text{Vor}(S)$ divides the plane into $n$ cells, one per site, where the cell of $p_i$ is the set of points at least as close to $p_i$ as to any other site. It answers "which site is nearest?" for every point of the plane at once, and many proximity problems reduce to it: nearest neighbours, closest pair, largest empty circle and, in this project, the Euclidean minimum spanning tree.

The project has four tasks: implement a divide-and-conquer Voronoi constructor on a half-edge data structure; verify its correctness and its complexity experimentally; use it to compute the EMST with a greedy algorithm and prove why that works; and reflect critically on the result.

The main design decision was to construct the diagram through its dual. The Delaunay triangulation $DT(S)$ connects two sites whenever their Voronoi cells share an edge. It carries exactly the same information as $\text{Vor}(S)$, but all of its vertices are input points and all of its edges are finite, which removes the unbounded edges that make a direct Voronoi merge awkward. Figure 1 shows both structures and the EMST for a small input.

![Figure 1. Voronoi diagram, Delaunay triangulation and EMST of 36 random sites, drawn from the program's output. Each Voronoi edge is the perpendicular bisector of the Delaunay edge it crosses, and every EMST edge is a Delaunay edge.](../code/results/diagram.svg){width=54%}

### 1.1 Background and key facts

**Voronoi cells are convex.** The cell of $p_i$ is

$$V(p_i) = \{x \in \mathbb{R}^2 : \|x - p_i\| \le \|x - p_j\| \text{ for all } j \ne i\}.$$

For a fixed $j$, the condition $\|x - p_i\| \le \|x - p_j\|$ describes the closed half-plane bounded by the perpendicular bisector of $p_i p_j$ that contains $p_i$. So $V(p_i)$ is the intersection of $n - 1$ half-planes, and an intersection of convex sets is convex. A cell is unbounded exactly when its site lies on the convex hull of $S$.

**The diagram has linear size.** If no four sites are cocircular, $DT(S)$ is a planar triangulation of the convex hull of $S$. Euler's formula $V - E + F = 2$ then gives, for $h$ sites on the hull, exactly $2n - 2 - h$ triangles and $3n - 3 - h$ edges, so at most $2n - 5$ triangles and $3n - 6$ edges for $n \ge 3$. By duality, $\text{Vor}(S)$ has at most $2n - 5$ vertices and $3n - 6$ edges. The whole structure therefore takes $O(n)$ space, even though it is defined by $\Theta(n^2)$ bisectors. The implementation uses the two exact counts as a test.

**Duality and the empty-circle property.** A triangle $p_i p_j p_k$ belongs to $DT(S)$ if and only if its circumcircle contains no site in its interior; its circumcenter is then the Voronoi vertex where the three cells meet. An edge $p_i p_j$ belongs to $DT(S)$ if some circle through $p_i$ and $p_j$ contains no other site. Dualizing a triangulation is therefore mechanical: each triangle gives a Voronoi vertex, each interior Delaunay edge gives a Voronoi segment between the circumcenters on its two sides, and each hull edge gives an unbounded ray.

**Two predicates.** The whole algorithm is driven by two sign tests. $\text{orient}(a, b, c)$ is positive when $c$ lies to the left of the directed line $a \to b$. $\text{incircle}(a, b, c, d)$ is positive when $d$ lies strictly inside the circle through the counter-clockwise triangle $a, b, c$. Both are signs of small determinants of the coordinates.

## 2. Algorithm design

### 2.1 Data structure

The triangulation is stored as a doubly connected edge list (DCEL) of half-edges. Each undirected edge $\{u, v\}$ is a pair of _twin_ half-edges $u \to v$ and $v \to u$. A half-edge stores its `origin`, `dest` and `twin`, plus two kinds of neighbour pointers:

- `onext` and `oprev`, the next half-edge leaving the same origin in counter-clockwise and clockwise order. These form a circular list, the _rotational ring_, around every vertex.
- `nxt` and `prev`, the next and previous half-edge around the triangle on its left.

The ring is the primary structure. The merge only ever asks "which edge comes next around this vertex?", and with the ring it can answer that, insert a new edge and delete an edge in $O(1)$. The face pointers are derived from the rings in a single linear pass after the construction; half-edges that face the unbounded region get `nxt = None`, which is how the hull is recognised during dualization. A dictionary from $(u, v)$ to its half-edge gives direct access for the tests and for Kruskal's algorithm.

### 2.2 Divide

The sites are sorted once, lexicographically by $(x, y)$, and split at the median. Using $y$ to break ties in $x$ guarantees that the two halves can always be separated, even when many sites share an $x$-coordinate. The recursion stops at three or fewer sites: one site has no edges, two sites have one edge, and three sites form one counter-clockwise triangle, or a two-edge path if they are collinear.

### 2.3 Merge

Let $L$ and $R$ be the left and right halves with their triangulations already built. Because the halves are separated, the convex hulls of $L$ and $R$ have a lower and an upper common tangent. The merge is a single upward sweep, often called the zipper:

1. **Find the lower common tangent.** Start with the rightmost site of $L$ and the leftmost site of $R$. While either hull has a neighbour below the current line, move that endpoint along its hull. The final segment is the first _bridge_ edge.
2. **Pick candidates.** Let the bridge connect $\ell \in L$ and $r \in R$. The left candidate is the first edge counter-clockwise from the bridge around $\ell$; the right candidate is the first edge clockwise from the bridge around $r$. A candidate is valid only if its far endpoint is above the bridge.
3. **Delete edges that are no longer Delaunay.** While the _next_ edge around $\ell$ ends inside the circle through $\ell$, $r$ and the left candidate's endpoint, the left candidate cannot survive in the merged triangulation: delete it and take the next one. Do the same on the right.
4. **Advance the bridge.** If neither candidate is valid, the bridge is the upper common tangent and the merge is finished. Otherwise connect the bridge to the candidate whose circle through $\ell$ and $r$ does not contain the other candidate's endpoint. This creates one new triangle and one new bridge edge. Return to step 2.

Correctness follows from the empty-circle property and is proved in full by Guibas and Stolfi (1985). In outline: every edge between $L$ and $R$ in the merged triangulation crosses the separating line, these cross edges are met in order from bottom to top, and the next cross edge above a given bridge must complete an empty circle with it, which is exactly what steps 3 and 4 select. An old edge of $L$ or $R$ disappears only if some site of the other half lies inside the circle of one of its triangles, and such an edge is always encountered as a candidate.

This is the same merge as the classical one of Shamos and Hoey (1975), which works on the Voronoi diagrams directly and traces a $y$-monotone _dividing chain_ between $\text{Vor}(L)$ and $\text{Vor}(R)$. Each bridge edge is dual to one edge of that chain, and each deleted edge is dual to a Voronoi edge cut off by the chain. Working in the dual means the algorithm never represents a point at infinity.

### 2.4 Degenerate inputs

A wrong sign from `orient` or `incircle` can make the merge delete an edge it needs, or loop for ever. Floating-point evaluation of the determinants does return wrong signs for nearly collinear or nearly cocircular sites. The implementation therefore makes the _signs_ exact. Each determinant is first computed in floating point together with a bound on its rounding error (Shewchuk, 1997). If the magnitude exceeds the bound, the sign is certain. Otherwise the determinant is recomputed with Python's exact rational arithmetic; this is always possible because every floating-point number is a rational number.

With exact signs no perturbation of the input is needed, and the remaining degeneracies are handled as follows.

| Degeneracy                    | Handling                                                                                                                                    |
| ----------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------- |
| Four or more cocircular sites | Several triangulations are valid; the algorithm returns one of them. Its dual has coincident Voronoi vertices joined by a zero-length edge. |
| Collinear sites               | The three-site base case returns a path. A fully collinear input gives a path, no triangles and no Voronoi vertices.                        |
| Equal $x$-coordinates         | The lexicographic sort still separates the two halves.                                                                                      |
| Duplicate sites               | Removed before construction.                                                                                                                |

### 2.5 From the triangulation to the Voronoi DCEL

The required output is the Voronoi diagram itself as a half-edge structure, and it is obtained from the triangulation in one $O(n)$ pass. The Delaunay half-edge $u \to v$ becomes the Voronoi half-edge that bounds the cell of $u$ against the cell of $v$. It runs from the circumcenter of the triangle on the right of $u \to v$ to the circumcenter of the triangle on its left, which is counter-clockwise around $u$. The rotational ring around $u$ therefore becomes, edge for edge, the boundary cycle of the cell of $u$: `twin` maps to `twin`, and `onext` maps to the next edge of the cell. Where a triangle is missing because the Delaunay edge lies on the hull, the Voronoi half-edge has an end at infinity and stores the direction of its ray instead.

## 3. Complexity analysis

### 3.1 Running time

Sorting costs $O(n \log n)$ and is done once. Let $T(n)$ be the time to triangulate $n$ sorted sites. Splitting is $O(n)$, and there are two subproblems of size $n/2$. It remains to bound the merge.

**Claim.** Merging two triangulations with $n$ sites in total takes $O(n)$ time.

_Proof._ Finding the starting hull edges inspects the rings of two vertices, at most $O(n)$ edges. The tangent walk moves each endpoint monotonically along its hull, so it takes $O(n)$ steps. In the zipper, every `incircle` test in step 3 either deletes an edge or ends its loop, and every pass through steps 2–4 either adds one bridge edge or stops. An edge is deleted at most once, and the two input triangulations have fewer than $3n$ edges between them. Every bridge edge is an edge of the merged triangulation, which also has fewer than $3n$ edges. Each individual operation is $O(1)$ because of the rotational rings. So the zipper performs $O(n)$ constant-time steps. $\blacksquare$

The recurrence is therefore

$$T(n) = 2\,T\!\left(\frac{n}{2}\right) + \Theta(n), \qquad T(n) = \Theta(1) \text{ for } n \le 3.$$

In the Master Theorem, $a = 2$ and $b = 2$, so $n^{\log_b a} = n$. The driving function $f(n) = \Theta(n)$ matches $n^{\log_b a}$ exactly, which is Case 2, and

$$T(n) = \Theta(n \log n).$$

The same result can be read off the recursion tree: there are $\log_2 n$ levels and the merges on each level handle $n$ sites in total. Rebuilding the face pointers and dualizing (Section 2.5) are single $O(n)$ passes, so the whole construction of $\text{Vor}(S)$ is $O(n \log n)$ time and $O(n)$ space.

### 3.2 Optimality

**Theorem.** In the algebraic decision tree model, any algorithm that constructs $\text{Vor}(S)$ for $n$ sites needs $\Omega(n \log n)$ time in the worst case.

_Proof._ By reduction from the closest-pair problem. Suppose an algorithm $\mathcal{A}$ builds $\text{Vor}(S)$ in time $T_{\mathcal{A}}(n)$.

First, a closest pair of sites always shares a Voronoi edge. Let $(p_i, p_j)$ be a closest pair with midpoint $m$. If some third site $p_k$ were strictly closer to $m$ than $p_i$ is, then by the triangle inequality

$$\|p_i - p_k\| \le \|p_i - m\| + \|m - p_k\| < 2\,\|p_i - m\| = \|p_i - p_j\|,$$

contradicting the choice of $(p_i, p_j)$. So $m$ lies in both $V(p_i)$ and $V(p_j)$, on their common boundary.

Therefore the closest pair can be found by running $\mathcal{A}$ and scanning the $O(n)$ pairs of neighbouring cells for the smallest distance, in total time $T_{\mathcal{A}}(n) + O(n)$. Closest pair in turn solves element uniqueness — $n$ numbers placed on a line are all distinct exactly when the closest pair is at positive distance — and element uniqueness requires $\Omega(n \log n)$ operations in this model (Ben-Or, 1983). Hence $T_{\mathcal{A}}(n) + O(n) = \Omega(n \log n)$, so $T_{\mathcal{A}}(n) = \Omega(n \log n)$. $\blacksquare$

The divide-and-conquer algorithm matches this bound and is asymptotically optimal.

## 4. Greedy EMST via Delaunay

The EMST of $S$ is a minimum spanning tree of the complete graph on $S$ with Euclidean edge weights. That graph has $\binom{n}{2}$ edges, so Kruskal's algorithm on it costs $O(n^2 \log n)$ and Prim's algorithm $O(n^2)$. The Delaunay triangulation reduces this to $O(n \log n)$.

**Theorem.** Every edge of every EMST of $S$ is an edge of every Delaunay triangulation of $S$.

_Proof._ Let $(u, v)$ be an edge of an EMST $T$, and let $D$ be the closed disk with diameter $uv$.

_Step 1: $D$ contains no site other than $u$ and $v$._ Suppose a site $w \ne u, v$ lies in $D$. By Thales's theorem the angle $\angle uwv$ is at least $90^\circ$, so by the law of cosines

$$\|u - v\|^2 \ge \|u - w\|^2 + \|v - w\|^2.$$

Both terms on the right are positive, so $\|u - w\| < \|u - v\|$ and $\|v - w\| < \|u - v\|$. Removing $(u, v)$ from $T$ splits it into a component containing $u$ and one containing $v$. If $w$ is in $u$'s component, adding $(w, v)$ reconnects the tree; otherwise adding $(u, w)$ does. Either way the new spanning tree is strictly lighter than $T$, a contradiction.

_Step 2: $(u, v)$ is a Delaunay edge._ By Step 1 the circle bounding $D$ passes through $u$ and $v$ and has no other site inside it or on it. By the empty-circle property $(u, v)$ is an edge of $DT(S)$. Because no other site is even on the circle, this holds for every Delaunay triangulation when cocircular sites make the triangulation non-unique. $\blacksquare$

The second point matters in practice: with degenerate input the algorithm returns one of several valid triangulations, and the theorem guarantees that whichever one it returns still contains an EMST.

**The cut property behind the proof.** Step 1 is an exchange argument: removing $(u, v)$ defines a cut of the tree into two components, and the cut property says that the lightest edge crossing a cut is always safe. The proof shows that if the disk were not empty, a strictly lighter edge would cross the same cut, so $(u, v)$ could not have been chosen. In other words, for every cut the lightest crossing edge is a Delaunay edge, which is why discarding all other edges loses nothing.

**Interaction with the greedy algorithm.** Kruskal's algorithm sorts the edges by weight and adds each edge that joins two different components. Step 1 shows why it never needs a non-Delaunay edge: such an edge $(u, v)$ is the heaviest side of a triangle $u, w, v$ whose other two sides are processed first, so by the time $(u, v)$ is considered, $u$ and $v$ are already connected and the edge is rejected by the cycle property. Restricting Kruskal to the at most $3n - 6$ Delaunay edges therefore changes nothing in the outcome. Sorting them costs $O(n \log n)$ and the union–find operations are near-linear, so the EMST costs $O(n \log n)$ in total, including the triangulation.

The experimental check of this result against Prim's algorithm is reported in Section 5.1.

## 5. Experimental results

The implementation is about 700 lines of standard-library Python in seven modules: the predicates, the DCEL, the divide-and-conquer construction, the dualization, the EMST, and the two validators. It has no third-party dependencies. The repository includes 14 unit tests and scripts for the correctness log, the timing experiments and a stress test; the results below are reproducible with `make test`, `make verify` and `make bench`.

### 5.1 Correctness

The output is compared with two validators that share no code with the main algorithm and are simple enough to trust by inspection.

- **Brute-force Voronoi, $O(n^3)$.** For each site, start from a large box and clip it by the bisector half-plane of every other site (Sutherland–Hodgman clipping). This follows the definition of a Voronoi cell directly.
- **Bowyer–Watson Delaunay, $O(n^2)$.** Insert sites one at a time; remove every triangle whose circumcircle contains the new site and re-triangulate the hole.

The correctness log runs 175 trials: six families of input, several sizes each, five random seeds per size. Four properties are checked per trial.

| Check               | What is compared                                                                                                                                                                                 | Passed    |
| ------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | --------- |
| Delaunay property   | Every triangle has an empty circumcircle (exact test), so every Voronoi vertex is equidistant from three sites with no site closer; triangle and edge counts equal $2n - 2 - h$ and $3n - 3 - h$ | 175 / 175 |
| Brute-force Voronoi | The diagram's vertices coincide with the vertices of the clipped cells ($n \le 200$)                                                                                                             | 155 / 155 |
| Bowyer–Watson       | The two triangle sets are identical (general-position inputs, $n \le 400$)                                                                                                                       | 90 / 90   |
| EMST                | Kruskal on $DT(S)$ gives $n - 1$ edges with the total weight of Prim on the complete graph ($n \le 1{,}000$)                                                                                     | 175 / 175 |

The EMST check uses Prim's $O(n^2)$ algorithm on the complete graph, which does not use the triangulation at all. For 1,000 sites the two total weights were identical to ten decimal places; the Delaunay route took 0.06 s including the triangulation, and Prim 0.15 s.

One class of error deserves mention because it shaped the test design. An earlier version of this project computed the EMST with a silent fallback to Prim's algorithm whenever the Delaunay edges did not form a spanning tree. That fallback hid a broken merge: the tests passed while the triangulation had only a fraction of its edges. The current EMST routine has no fallback, and the tests assert that the tree has exactly $n - 1$ edges.

### 5.2 Degeneracy handling

Three of the six input families are deliberately degenerate: integer lattices (many cocircular quadruples and collinear triples), sites on a circle together with its centre, and fully collinear sites. A fourth places all sites on five vertical lines to stress the lexicographic split. For degenerate inputs the triangulation is not unique, so the comparison with Bowyer–Watson is skipped and correctness rests on the exact empty-circle test, the Euler counts and the brute-force Voronoi vertices. All of these trials passed, and none crashed or failed to terminate.

The cost of exactness depends on how degenerate the input is. On 20,000 uniformly random sites the exact fallback was used in fewer than 1% of about 1.1 million predicate calls. On lattice sites it was used in about 10%.

### 5.3 Running time

Sites were drawn uniformly from the unit square, for $n = 10^2$ to $10^5$. Each time is the mean of five trials and covers sorting, triangulation and dualization, with no input or output. The measurements are from one run on CPython 3.13; absolute times vary between machines and runs.

|     $n$ | $n \log_2 n$ | Time (s) | Time / $n \log_2 n$ (µs) |
| ------: | -----------: | -------: | -----------------------: |
|     100 |          664 |   0.0036 |                     5.45 |
|     300 |        2,469 |   0.0159 |                     6.44 |
|   1,000 |        9,966 |   0.0643 |                     6.45 |
|   3,000 |       34,652 |   0.1803 |                     5.20 |
|  10,000 |      132,877 |   0.7418 |                     5.58 |
|  30,000 |      446,180 |   2.9106 |                     6.52 |
| 100,000 |    1,660,964 |  10.8253 |                     6.52 |

A least-squares fit of time against $n \log_2 n$ gives $T(n) \approx 6.53 \times 10^{-6}\, n \log_2 n$ seconds with $R^2 = 0.9999$ (Figure 2). If $T(n) = \Theta(n \log n)$ the last column should be roughly constant, and across three orders of magnitude it stays between 5.2 and 6.5 µs.

![Figure 2. Divide-and-conquer running time against n log₂ n, with the least-squares line.](../code/results/nlogn_fit.svg){width=70%}

The column is not perfectly flat: it is about 15% higher at 30,000 sites and above than at 10,000, and the slope on log–log axes is 1.14 instead of a value just above 1. A stress run at $n = 10^5$ points to the interpreter and not the algorithm. With Python's cyclic garbage collector switched off, the triangulation took 6.0 s instead of 8.1 s. The collector repeatedly scans a growing set of live objects, which adds a cost that grows faster than the algorithm's own work, and the structure no longer fits in the processor cache at this size.

Two further checks show that the experiment can tell $n \log n$ from quadratic growth. Bowyer–Watson, timed on the same kind of input, has log–log slope 1.99 (Figure 3). At $n = 1{,}000$ the divide-and-conquer construction took 0.064 s and Bowyer–Watson 0.74 s; Bowyer–Watson needed 2.9 s for 2,000 sites, the time divide-and-conquer needs for 30,000.

![Figure 3. Running time of both algorithms on log–log axes. The slope is the empirical exponent.](../code/results/runtime_scaling.svg){width=70%}

## 6. Critical reflection

**Divide-and-conquer or sweep line?** Fortune's sweep-line algorithm (1987) also runs in $O(n \log n)$ and builds the Voronoi diagram directly, maintaining a "beach line" of parabolic arcs in a balanced tree and processing site and circle events from a priority queue. It never deletes an edge it has created, whereas the divide-and-conquer merge builds and then destroys edges inside each half, so the sweep line tends to have smaller constants and a smaller memory footprint. Its difficulties are the event handling, which is delicate when several events coincide, and predicates on parabolic arcs that are harder to make exact. Divide-and-conquer needs only `orient` and `incircle`, has a worst-case guarantee with a short analysis, and its two halves can be built in parallel.

For a production system the answer depends on the setting. For a single-threaded service I would use an existing, well-tested sweep-line or incremental library, because robustness bugs in geometric code are expensive and those libraries have had years of degenerate input thrown at them. If I had to write it myself, or needed to use many cores, I would choose divide-and-conquer on the Delaunay triangulation as done here: the exact-predicate strategy is simple, and the correctness evidence in Section 5 was obtainable with modest effort.

**Robustness and general position.** The theory in Sections 1 and 3 assumes general position: no three sites collinear and no four cocircular. Under that assumption every Voronoi vertex has degree three, the Delaunay triangulation is unique, and the merge never meets a tie. When the assumption fails, a Voronoi vertex can have degree four or more, the dual is no longer a triangulation until such faces are split arbitrarily, and the predicates return zero. The recurrence is unaffected, since the counts of edges only decrease, but an implementation that mishandles a zero or computes a wrong sign can delete a needed edge or loop for ever. I met all of these during development: collinear triples in the base case, lattice inputs, equal $x$-coordinates, and nearly cocircular points on a circle, which broke the merge until the predicates were made exact. The strategy described in Section 2.4 handles them without perturbing the input. Its remaining weakness is that only the combinatorial structure is exact: circumcenters are computed in floating point, so the Voronoi vertex of a very thin triangle can be inaccurate.

**Scalability.** The implementation is limited by time before memory. In a stress run with $10^6$ sites the triangulation took 125 s and the process peaked at 2.6 GB, about 2.6 kB per site, so a 16 GB machine becomes memory-bound at roughly six million sites. At the measured rate that input would already take about a quarter of an hour. For interactive use it is time-bound from about $10^5$ sites, where a run takes ten seconds.

For $n > 10^6$ I would change the data structures before the algorithm:

- Store half-edges in flat integer arrays (origin, twin, next, previous as 32-bit indices) instead of one Python object and one dictionary entry per half-edge. This cuts memory several-fold, removes the garbage-collector overhead seen in Section 5.3, and keeps neighbouring edges close together in memory.
- Replace the dictionary keyed by $(u, v)$ with index arithmetic; twins can sit at adjacent indices.
- Sort the sites along a space-filling curve within each sub-problem so that the merge touches memory in a cache-friendly order.
- Alternate the cut direction. Splitting by $x$ alone produces long thin sub-problems; Dwyer (1987) showed that alternating reduces the expected time on uniform input to $O(n \log \log n)$.
- Use adaptive-precision predicates (Shewchuk, 1997) in place of the rational fallback, which is slow on highly degenerate input.

**Other limitations.** The brute-force Voronoi comparison stops at 200 sites and the Bowyer–Watson comparison at 400 because of their cost. Larger inputs are covered only by the exact empty-circle test and the Euler counts, which are strong checks but use the same predicates as the algorithm. The merge works on the dual, so the separating chain of the classical algorithm is never materialised; it can be read off as the duals of the bridge edges.

**What I would do differently.** The most important lesson was about testing rather than geometry. A validator is only useful if a wrong answer cannot pass it, and the earlier fallback to Prim made the EMST test unable to fail. Building the two brute-force validators before the merge, and comparing complete outputs rather than a derived quantity, is what finally exposed and fixed the errors. I would start with that the next time.

## 7. References

- Ben-Or, M. (1983). Lower bounds for algebraic computation trees. _Proc. 15th ACM Symposium on Theory of Computing_, 80–86.
- Bowyer, A. (1981). Computing Dirichlet tessellations. _The Computer Journal_, 24(2), 162–166.
- de Berg, M., Cheong, O., van Kreveld, M., & Overmars, M. (2008). _Computational Geometry: Algorithms and Applications_ (3rd ed.). Springer.
- Dwyer, R. A. (1987). A faster divide-and-conquer algorithm for constructing Delaunay triangulations. _Algorithmica_, 2, 137–151.
- Fortune, S. (1987). A sweepline algorithm for Voronoi diagrams. _Algorithmica_, 2, 153–174.
- Guibas, L., & Stolfi, J. (1985). Primitives for the manipulation of general subdivisions and the computation of Voronoi diagrams. _ACM Transactions on Graphics_, 4(2), 74–123.
- Shamos, M. I., & Hoey, D. (1975). Closest-point problems. _Proc. 16th IEEE Symposium on Foundations of Computer Science_, 151–162.
- Shewchuk, J. R. (1997). Adaptive precision floating-point arithmetic and fast robust geometric predicates. _Discrete & Computational Geometry_, 18, 305–363.
- Watson, D. F. (1981). Computing the n-dimensional Delaunay tessellation with application to Voronoi polytopes. _The Computer Journal_, 24(2), 167–172.
