# Voronoi Diagrams via Divide-and-Conquer {.title}

Construction in $O(n \log n)$, and an application to the Euclidean minimum spanning tree

Massay Bah - 22616119\
Salieu Sallah - 22716171

# The problem and the approach

:::: columns
::: col
- **Voronoi diagram:** each site owns the region closest to it.
- **Delaunay triangulation:** join two sites when their cells share an edge. Same information, all edges finite.
- **Approach:** build Delaunay by divide-and-conquer, then dualize: triangle → Voronoi vertex, edge → Voronoi edge.
- The same triangulation gives the **EMST**.
:::
::: {.col .wide}
![](../code/results/diagram.svg)
:::
::::

# The merge: a zipper from the lower tangent to the upper

:::: columns
::: col
1. Sort sites by $(x, y)$, split at the median, recurse. Base cases: 1, 2 or 3 sites.
2. Find the **lower common tangent** of the two hulls: the first *bridge*.
3. At each bridge $(\ell, r)$, look at the next edge around $\ell$ and around $r$.
4. **Delete** a candidate if the edge after it ends inside its circle with the bridge.
5. **Connect** the bridge to the candidate whose circle is empty. Repeat until no candidate is above the bridge.
:::
::: col
**Why the merge is $O(n)$**

- Every step either deletes an edge or adds a bridge edge.
- An edge is deleted at most once: fewer than $3n$ deletions.
- Every bridge is an edge of the result: fewer than $3n$ additions.
- Each step is $O(1)$: half-edges keep their neighbours around each vertex.

Each bridge edge is dual to one edge of the classical dividing chain $\sigma$ between $\text{Vor}(L)$ and $\text{Vor}(R)$.
:::
::::

# Complexity: the recurrence and the lower bound

:::: columns
::: col
**Upper bound**

$$T(n) = 2\,T\!\left(\frac{n}{2}\right) + \Theta(n)$$

Master Theorem with $a = 2$, $b = 2$: $n^{\log_b a} = n$ matches $f(n) = \Theta(n)$, so Case 2 applies and

$$T(n) = \Theta(n \log n)$$

Sorting once, rebuilding faces and dualizing do not change this. Space is $O(n)$: at most $3n - 6$ edges.
:::
::: col
**Lower bound: $\Omega(n \log n)$**

- A closest pair of sites always shares a Voronoi edge.
- So Voronoi + an $O(n)$ scan solves closest pair.
- Closest pair solves element uniqueness, which needs $\Omega(n \log n)$ in the algebraic decision tree model.

The algorithm is asymptotically **optimal**.
:::
::::

# Correctness: checked against two brute-force constructions

:::: columns
::: col
| Check | Passed |
|---|---:|
| Empty circles, Euler counts | 175 / 175 |
| Matches Bowyer–Watson | 90 / 90 |
| Matches brute-force Voronoi | 155 / 155 |
| EMST weight = Prim's | 175 / 175 |

175 trials, six input families. Brute force: $O(n^3)$ cell clipping for $n \le 200$, and $O(n^2)$ Bowyer–Watson.
:::
::: col
**Degenerate inputs**

- The merge fails if a predicate returns a wrong sign.
- `orient` and `incircle` are computed in floating point with an error bound, and recomputed in exact rational arithmetic when too close to zero.
- Cocircular sites: one of the valid triangulations.
- Collinear sites: a path, no triangles.
- Equal $x$: lexicographic split.
- No perturbation of the input.
:::
::::

# Measured running time grows as $n \log n$

:::: columns
::: {.col .wide}
![](../code/results/runtime_scaling.svg)
:::
::: col
- $n = 10^2$ to $10^5$, 5 trials each.
- Fit against $n \log_2 n$: $R^2 = 0.9999$.
- Time / $n \log_2 n$ stays within 5.2–6.5 µs.
- Log–log slope **1.14** for divide-and-conquer, **1.99** for the quadratic Bowyer–Watson.
- $n = 10^5$: 10.8 s. About a quarter of that is Python's garbage collector.

Uniform random sites, CPython 3.13.
:::
::::

# EMST: every tree edge is a Delaunay edge

:::: columns
::: col
**Claim.** $\text{EMST}(S) \subseteq DT(S)$.

1. Take an EMST edge $(u, v)$ and the disk with diameter $uv$.
2. If a site $w$ were in the disk, the angle at $w$ would be at least $90^\circ$, so $(u, w)$ and $(w, v)$ are both shorter than $(u, v)$.
3. Swapping $(u, v)$ for one of them gives a lighter spanning tree. Contradiction.
4. So the disk is empty, and an empty circle through $u$ and $v$ means $(u, v)$ is Delaunay.
:::
::: col
**Consequence for Kruskal**

- A non-Delaunay edge is the heaviest side of a triangle, so the cycle property rejects it anyway.
- Run Kruskal on at most $3n - 6$ Delaunay edges instead of $\binom{n}{2}$.
- Total: $O(n \log n)$ instead of $O(n^2)$.

**Verified** against Prim on the complete graph: equal weight and $n - 1$ edges in 175 / 175 trials.
:::
::::

# Reflection

:::: columns
::: col
**Compared with alternatives**

- *Fortune's sweep line:* also $O(n \log n)$, smaller constants, but delicate events and harder predicates.
- *Randomized incremental:* simpler, expected $O(n \log n)$ only with point location.
- *Divide-and-conquer:* worst-case guarantee, two predicates, naturally parallel.
:::
::: col
**Limitations**

- Voronoi vertex coordinates are floating point; only the structure is exact.
- Exact fallback is slow on lattice input (about 1 call in 10).
- $10^6$ sites: 125 s and 2.6 GB. Time-bound long before memory-bound (about 6 million sites on 16 GB).
- Vertical splits only.

**Lesson:** a test must be able to fail. A fallback to Prim once hid a broken merge.
:::
::::
