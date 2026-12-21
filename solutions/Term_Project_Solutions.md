# Term Project Solutions: Constructing and Applying Voronoi Diagrams via Divide-and-Conquer

---

## Page 1 & Page 2: Theoretical Foundations (Sections 3.1 – 3.4)

### 1. Voronoi Cell Convexity & Planar Complexity (Section 3.1)
* **Formal Definition:** Given a finite set of distinct planar sites $S = \{p_1, \dots, p_n\} \subset \mathbb{R}^2$, the Voronoi cell $V(p_i)$ is:
  $$V(p_i) = \{x \in \mathbb{R}^2 : \|x - p_i\| \le \|x - p_j\| \text{ for all } j \ne i\}$$
* **Convexity Proof:** For each $j \ne i$, the inequality $\|x - p_i\| \le \|x - p_j\|$ defines a closed half-plane $H(p_i, p_j)$ bounded by the perpendicular bisector of $\overline{p_i p_j}$. Since $V(p_i) = \bigcap_{j \ne i} H(p_i, p_j)$ is the finite intersection of $n - 1$ closed half-planes, and the intersection of convex sets is always convex, every Voronoi cell $V(p_i)$ is a convex polygon (bounded or unbounded).
* **Euler's Formula Complexity:** The dual graph—the Delaunay triangulation $DT(S)$—is a simple planar graph on $n$ vertices. By Euler's formula ($V - E + F = 2$), $DT(S)$ has at most $3n - 6$ edges and $2n - 4$ triangles. By planar duality, $\text{Vor}(S)$ has at most $3n - 6$ edges and at most $2n - 5$ Voronoi vertices.

### 2. Divide-and-Conquer Recurrence & Master Theorem (Section 3.2)
* **Algorithm Outline:**
  1. Presort $S$ lexicographically by $(x, y)$ in $O(n \log n)$ time.
  2. Split $S$ at the median into left half $L$ and right half $R$ of size $n/2$ in $O(1)$ time.
  3. Recursively construct $\text{Vor}(L)$ and $\text{Vor}(R)$.
  4. Merge $\text{Vor}(L)$ and $\text{Vor}(R)$ along the $y$-monotone separating polygonal chain $\sigma$ in $O(n)$ time.
* **Linear Merge Justification:** Finding the upper and lower common tangents of $\text{CH}(L)$ and $\text{CH}(R)$ takes $O(n)$ time via two-pointer walking. Tracing $\sigma$ downward from the upper tangent to the lower tangent never backtracks in $y$; because each sub-diagram has at most $3n - 6$ edges and no edge is traversed or pruned more than once, total merge work is $\Theta(n)$.
* **Master Theorem Solution:**
  $$T(n) = 2T\left(\frac{n}{2}\right) + \Theta(n)$$
  Here $a = 2, b = 2$, so $n^{\log_b a} = n^{\log_2 2} = n^1$. Since $f(n) = \Theta(n^{\log_2 2})$, **Case 2 of the Master Theorem** applies:
  $$T(n) = \Theta(n \log n)$$

### 3. Proof of Optimality via Reduction from Closest-Pair (Section 3.3)
> **Theorem:** In the algebraic decision tree model, constructing $\text{Vor}(S)$ for $n$ planar sites requires $\Omega(n \log n)$ worst-case time.
>
> **Proof:** Suppose an algorithm $\mathcal{A}$ constructs $\text{Vor}(S)$ in $T_{\mathcal{A}}(n)$ time. Given an instance $S$ of **Closest-Pair**:
>
> 1. Run $\mathcal{A}(S)$ to obtain $\text{Vor}(S)$ in $T_{\mathcal{A}}(n)$ time.
> 2. Let $(p_i, p_j)$ be a closest pair of distinct points in $S$, and let $m = \frac{p_i + p_j}{2}$ be their midpoint. If $m \notin V(p_i) \cap V(p_j)$, some third site $p_k$ satisfies $\|m - p_k\| < \|m - p_i\| = \frac{1}{2}\|p_i - p_j\|$. By the triangle inequality, $\|p_i - p_k\| \le \|p_i - m\| + \|m - p_k\| < \|p_i - p_j\|$, contradicting that $(p_i, p_j)$ is the closest pair. Hence every closest pair shares a Voronoi edge.
> 3. Scan all $O(n)$ edges of $\text{Vor}(S)$ and return the minimum distance $\|p_i - p_j\|$ across adjacent sites in $O(n)$ time.
>
> Thus $T_{\text{Closest-Pair}}(n) \le T_{\mathcal{A}}(n) + O(n)$. Since Closest-Pair has a known $\Omega(n \log n)$ lower bound, $T_{\mathcal{A}}(n) = \Omega(n \log n)$. $\blacksquare$

---

## Page 3: Tasks 1 & 2 (Implementation & Complexity Verification)

* **Task 1 (DCEL + Divide-and-Conquer Implementation):** Implemented in `code/src/primitives.py`, `code/src/dcel.py`, `code/src/divide_conquer.py`, and `code/src/voronoi.py` (which also builds the Voronoi diagram itself as a half-edge structure, `voronoi_dcel`). The construction follows Guibas & Stolfi (1985, §4) and works in the dual: it builds the Delaunay triangulation $DT(S)$ by divide-and-conquer and then dualizes it to $\text{Vor}(S)$ (triangle $\to$ circumcenter, Delaunay edge $\to$ Voronoi edge). The merge is the same $O(n)$ zipper as the dividing-chain trace of Section 3.2 — each bridge edge added between $L$ and $R$ is dual to one edge of the chain $\sigma$, and each deleted $L$–$L$ or $R$–$R$ edge is dual to a Voronoi edge cut off by $\sigma$. The half-edge structure stores `twin`, face pointers (`nxt`/`prev`), and the rotational ring around each origin (`onext`/`oprev`), so every bridge insertion and edge deletion is $O(1)$. Base cases handle $n \in \{1, 2, 3\}$ exactly, including collinear triples.
* **Task 2 (Complexity & Correctness Verification):**
  * Two independent oracles: `code/src/bruteforce.py` (the $O(n^3)$ Sutherland–Hodgman half-plane intersection of Voronoi cells) and `code/src/bowyer_watson.py` (an $O(n^2)$ incremental Delaunay triangulation). `code/tests/test_checkpoints.py` checks that the divide-and-conquer triangulation equals Bowyer–Watson's on 200 random inputs of 3–20 sites and on inputs of 50, 200 and 500 sites, that its circumcenters equal the brute-force cell vertices, and that the empty-circumcircle property and Euler counts ($2n - 2 - h$ triangles, $3n - 3 - h$ edges for $h$ hull sites) hold on collinear, cocircular and lattice inputs.
  * `code/benchmarks/correctness_log.py` records 175 trials over six input families (uniform, clustered, shared $x$-coordinates, integer lattice, points on a circle, collinear) in `code/results/correctness_log.txt`: the empty-circumcircle and Euler checks pass on 175/175, agreement with the brute-force Voronoi vertices (for $n \le 200$) on 155/155, agreement with Bowyer–Watson on 90/90, and the EMST check on 175/175.
  * `code/benchmarks/run_experiments.py` measures runtime (sort + triangulation + dualization, mean of 5 trials) across $n \in \{10^2, 3 \cdot 10^2, 10^3, 3 \cdot 10^3, 10^4, 3 \cdot 10^4, 10^5\}$, fits $T(n) = c\,(n \log_2 n) + b$, and writes the timing plots `runtime_scaling.svg` and `nlogn_fit.svg` to `code/results/`. One run on CPython 3.13 gave $c \approx 6.5 \times 10^{-6}$ s and **$R^2 \approx 0.9999$**; $T(n)/(n \log_2 n)$ stayed within $5.2$–$6.5 \times 10^{-6}$ over the whole range. The log–log slope was $1.14$; the excess over 1 comes largely from Python's garbage collector, which accounts for about a quarter of the time at $n = 10^5$. Bowyer–Watson on $n \in \{250, \dots, 2000\}$ gave a log–log slope of $1.99$, and was already $\sim 10\times$ slower at $n = 1000$ (0.74 s vs 0.064 s).

---

## Page 4: Tasks 3 & 4 (Euclidean MST & Critical Reflection)

### Task 3: Proof that $\text{EMST}(S) \subseteq DT(S)$ & Greedy Interaction
1. **Empty Circle & Thales's Theorem:** Suppose for contradiction that an edge $e = (u, v) \in \text{EMST}(S)$ is not in $DT(S)$. By the Empty Circle Property, the open disk $D_{uv}$ with diameter $\overline{uv}$ must contain at least one site $w \in S \setminus \{u, v\}$. Since $w$ lies strictly inside the circle with diameter $\overline{uv}$, $\angle uwv > 90^\circ$. By the Law of Cosines:
   $$\|u - v\|^2 = \|u - w\|^2 + \|v - w\|^2 - 2\|u - w\|\|v - w\|\cos(\angle uwv) > \|u - w\|^2 + \|v - w\|^2$$
   implying both $\|u - w\| < \|u - v\|$ and $\|v - w\| < \|u - v\|$.
2. **Cut / Cycle Property Contradiction:** Removing $(u, v)$ from $\text{EMST}(S)$ splits $S$ into components $C_u$ and $C_v$. Whether $w \in C_u$ or $w \in C_v$, one of $(w, v)$ or $(u, w)$ crosses the cut $(C_u, C_v)$ with strictly smaller weight than $(u, v)$, contradicting the minimality of $\text{EMST}(S)$.
3. **Interaction with Kruskal's Algorithm:** Every non-Delaunay edge $(u, v)$ is the strictly heaviest edge in triangle $\triangle uwv$, so Kruskal's algorithm would always reject $(u, v)$ via the Cycle Property after uniting $u, w, v$ through the two shorter edges. Restricting Kruskal to the $m \le 3n - 6$ edges of $DT(S)$ reduces sorting cost from $O(n^2 \log n)$ to $O(n \log n)$ while guaranteeing the exact same optimal tree.

### Task 4: Critical Reflection
1. **Divide-and-Conquer vs. Fortune's Sweep-Line:** Both run in $\Theta(n \log n)$ worst-case time. Fortune's sweep-line (balanced BST beach line + priority queue) has smaller constant factors and lower memory churn because vertices are finalized once on circle events without deleting intermediate edges, making it ideal for single-threaded 2D production code. Divide-and-Conquer incurs higher pointer-surgery overhead during merges, but parallelizes naturally across multi-core CPUs.
2. **Degeneracies:** Collinear triples (zero circumcenter denominator), duplicate $x$-coordinates, and 4+ cocircular points violate general-position assumptions, and a floating-point predicate that returns the wrong sign near such configurations can make the merge delete a needed edge or loop. The implementation therefore makes the *signs* of `orient` and `incircle` exact: each is evaluated in floating point with a forward error bound (Shewchuk, 1997) and re-evaluated in exact rational arithmetic only when the result is within that bound. Ties are then handled by the algorithm itself rather than by perturbing the input: sites are split in lexicographic $(x, y)$ order so equal $x$-coordinates are still separated, collinear base cases produce a path, and cocircular quadruples resolve to one of the valid Delaunay triangulations (whose dual has a zero-length Voronoi edge).
3. **Scalability ($n > 10^6$):** Object-oriented pointer-heavy DCELs consume $\sim 250\text{–}400\text{ bytes}$ per half-edge, causing L3 cache thrashing around $n \approx 5 \times 10^4$ and multi-GB RAM usage at $n > 10^6$. Scaling past $10^6$ sites requires replacing pointer objects with flat **Structure-of-Arrays (SoA)** 32-bit integer index arenas and spatial **Z-order (Morton)** curve sorting.

---

## Pages 5 & 6: Rubric Checklist & Submission Deliverables
* **Code Repository:** Located in `code/` with `README.md`, `tests/`, and `benchmarks/`.
* **Report (8–10 pages):** Follow the 7-section structure in Section 7 using the proofs and benchmark tables above.
* **Presentation Slides (6–8 slides, 10 min):** Focus on (1) $T(n) = 2T(n/2) + \Theta(n)$ & Master Theorem, (2) why the monotone dividing chain $\sigma$ merges in $O(n)$ time, and (3) why $\text{EMST}(S) \subseteq DT(S)$.
