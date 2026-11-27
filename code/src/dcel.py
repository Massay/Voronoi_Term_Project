"""Half-edge (DCEL) representation for triangulations.

Besides the face pointers (nxt / prev) every half-edge carries its position
in the rotational ring around its origin (onext / oprev). The ring is what
the divide-and-conquer merge manipulates; face pointers are derived from it
by `rebuild_faces()`.

    e.onext  next half-edge out of e.origin, counter-clockwise
    e.oprev  next half-edge out of e.origin, clockwise
    e.nxt    next half-edge around the triangle to the LEFT of e
             (None if the face to the left of e is the unbounded face)
"""
import math
from typing import Dict, Iterator, List, Optional, Tuple

from .primitives import Point


class HalfEdge:
    __slots__ = ('origin', 'dest', 'twin', 'nxt', 'prev', 'onext', 'oprev')

    def __init__(self, origin: int, dest: int):
        self.origin = origin
        self.dest = dest
        self.twin: Optional['HalfEdge'] = None
        self.nxt: Optional['HalfEdge'] = None
        self.prev: Optional['HalfEdge'] = None
        self.onext: 'HalfEdge' = self
        self.oprev: 'HalfEdge' = self

    def __repr__(self):
        return f"HE({self.origin}->{self.dest})"


class DCEL:
    def __init__(self):
        self.points: Dict[int, Point] = {}
        self.edge: Dict[Tuple[int, int], HalfEdge] = {}  # (u,v) -> u→v
        self.out: Dict[int, HalfEdge] = {}               # v -> some half-edge leaving v

    # ------------------------------------------------------------------ build
    def add_vertex(self, p: Point):
        self.points[p.id] = p

    def _new_pair(self, u: int, v: int) -> HalfEdge:
        e = HalfEdge(u, v)
        te = HalfEdge(v, u)
        e.twin, te.twin = te, e
        self.edge[(u, v)] = e
        self.edge[(v, u)] = te
        return e

    @staticmethod
    def _insert_after(x: HalfEdge, e: HalfEdge) -> None:
        """Put e into x's ring, immediately counter-clockwise of x."""
        y = x.onext
        x.onext, e.oprev = e, x
        e.onext, y.oprev = y, e

    def _angle(self, e: HalfEdge) -> float:
        p, q = self.points[e.origin], self.points[e.dest]
        return math.atan2(q.y - p.y, q.x - p.x)

    def _insert_by_angle(self, e: HalfEdge) -> None:
        """Put e into the ring of its origin at its angular position. O(degree)."""
        first = self.out.get(e.origin)
        if first is None:
            self.out[e.origin] = e
            return
        a = self._angle(e)
        below = None    # ring edge with the greatest angle <= a
        top = None      # ring edge with the greatest angle overall
        for x in self.ring(e.origin):
            ax = self._angle(x)
            if top is None or ax > top[0]:
                top = (ax, x)
            if ax <= a and (below is None or ax > below[0]):
                below = (ax, x)
        self._insert_after((below or top)[1], e)

    def half_edge(self, u: int, v: int) -> HalfEdge:
        """Return (or create) the half-edge u→v, always with its twin.

        Both endpoints must already have been added with add_vertex.
        """
        if (u, v) in self.edge:
            return self.edge[(u, v)]
        e = self._new_pair(u, v)
        self._insert_by_angle(e)
        self._insert_by_angle(e.twin)
        return e

    def add_triangle(self, a: int, b: int, c: int):
        """Add CCW triangle a→b→c, wiring nxt/prev and twins."""
        e1 = self.half_edge(a, b)
        e2 = self.half_edge(b, c)
        e3 = self.half_edge(c, a)
        e1.nxt, e1.prev = e2, e3
        e2.nxt, e2.prev = e3, e1
        e3.nxt, e3.prev = e1, e2

    # --------------------------------------------- O(1) surgery for the merge
    def connect(self, a: HalfEdge, b: HalfEdge) -> HalfEdge:
        """Add the edge a.dest → b.origin so that a, the new edge and b share
        the face on their left (Guibas–Stolfi `Connect`). O(1)."""
        e = self._new_pair(a.dest, b.origin)
        self._insert_after(a.twin.oprev, e)
        self._insert_after(b, e.twin)
        return e

    def delete_edge(self, e: HalfEdge) -> None:
        """Remove e and its twin. O(1)."""
        for h in (e, e.twin):
            if h.onext is h:
                del self.out[h.origin]
            else:
                h.oprev.onext = h.onext
                h.onext.oprev = h.oprev
                if self.out[h.origin] is h:
                    self.out[h.origin] = h.onext
            del self.edge[(h.origin, h.dest)]

    # ---------------------------------------------------------------- queries
    def ring(self, v: int) -> Iterator[HalfEdge]:
        """Half-edges leaving v in counter-clockwise order."""
        start = self.out.get(v)
        if start is None:
            return
        e = start
        while True:
            yield e
            e = e.onext
            if e is start:
                return

    def hull_edge_ccw(self, v: int) -> HalfEdge:
        """Hull edge leaving v with the hull interior on its LEFT.
        Only valid when v is the lexicographically smallest vertex of its
        connected component (all its neighbors then lie in (-90°, 90°])."""
        p = self.points[v]
        return min(self.ring(v), key=lambda e: math.atan2(
            self.points[e.dest].y - p.y, self.points[e.dest].x - p.x))

    def hull_edge_cw(self, v: int) -> HalfEdge:
        """Hull edge leaving v with the hull interior on its RIGHT.
        Only valid when v is the lexicographically largest vertex of its
        connected component."""
        p = self.points[v]
        return max(self.ring(v), key=lambda e: math.atan2(
            p.y - self.points[e.dest].y, p.x - self.points[e.dest].x))

    def rebuild_faces(self) -> None:
        """Recompute nxt/prev for every half-edge from the rotational rings.

        Assumes the edges form one connected triangulation of a convex
        region: every face is a triangle except the unbounded one, whose
        half-edges get nxt = prev = None.
        """
        for e in self.edge.values():
            e.nxt = e.prev = None
        if not self.edge:
            return
        leftmost = min(self.out, key=lambda v: (self.points[v].x, self.points[v].y))
        outer = set()
        start = self.hull_edge_ccw(leftmost).twin   # unbounded face on its left
        e = start
        while True:
            outer.add(e)
            e = e.twin.oprev
            if e is start:
                break
        for e in self.edge.values():
            if e in outer or e.nxt is not None:
                continue
            f = e.twin.oprev
            g = f.twin.oprev
            assert g.twin.oprev is e, f"non-triangular bounded face at {e}"
            e.nxt, f.nxt, g.nxt = f, g, e
            e.prev, f.prev, g.prev = g, e, f

    def directed_edges(self) -> List[HalfEdge]:
        return list(self.edge.values())

    def undirected_edges(self) -> List[Tuple[int, int]]:
        return [(u, v) for (u, v) in self.edge if u < v]

    def triangles(self) -> List[Tuple[int, int, int]]:
        """CCW triangles (a, b, c), each listed once starting at its smallest id."""
        out = []
        for e in self.edge.values():
            if e.nxt is None:
                continue
            a, b, c = e.origin, e.dest, e.nxt.dest
            if a < b and a < c:
                out.append((a, b, c))
        return out
