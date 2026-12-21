"""Delaunay → Voronoi dualization.

Delaunay vertex   → Voronoi cell
Delaunay triangle → Voronoi vertex (its circumcenter)
Delaunay edge     → Voronoi edge (between the circumcenters of the two
                    adjacent triangles; a ray if the edge is on the hull)
"""
from typing import Dict, List, Tuple

from .dcel import DCEL, HalfEdge
from .primitives import circumcenter

XY = Tuple[float, float]


def _left_circumcenter(dcel: DCEL, e: HalfEdge) -> XY:
    P = dcel.points
    cc = circumcenter(P[e.origin], P[e.dest], P[e.nxt.dest])
    if cc is None:
        raise ValueError(f"degenerate triangle at {e}")
    return (cc.x, cc.y)


def voronoi_vertices(dcel: DCEL) -> Dict[Tuple[int, int, int], XY]:
    """Return {CCW Delaunay triangle: its circumcenter}."""
    return {
        (a, b, c): _left_circumcenter(dcel, dcel.edge[(a, b)])
        for a, b, c in dcel.triangles()
    }


def voronoi_from_delaunay(dcel: DCEL) -> Dict[int, List[XY]]:
    """Return {site_id: [cell vertices in CCW order]}.

    For an interior site the list is the closed cell polygon. For a site on
    the convex hull the cell is unbounded and the list is the open chain of
    its finite vertices, from the first to the last incident triangle; the
    two unbounded edges are available from `voronoi_edges`.
    """
    cells: Dict[int, List[XY]] = {}
    for v in dcel.points:
        ring = list(dcel.ring(v))
        # For a hull site, start right after the gap that faces outward.
        start = next((i for i, e in enumerate(ring) if e.oprev.nxt is None), 0)
        ring = ring[start:] + ring[:start]
        cells[v] = [_left_circumcenter(dcel, e) for e in ring if e.nxt is not None]
    return cells


def voronoi_edges(dcel: DCEL):
    """Return (segments, rays).

    segments: [((u, v), (x1, y1), (x2, y2))]  finite Voronoi edges
    rays:     [((u, v), (x, y), (dx, dy))]    unbounded edges, unit direction

    (u, v) is the pair of sites the edge separates. Hull edges of a point
    set with no triangle at all (all sites collinear) are not reported.
    """
    P = dcel.points
    segments, rays = [], []
    for (u, v), e in dcel.edge.items():
        t = e.twin
        if e.nxt is not None and t.nxt is not None:
            if u < v:
                segments.append(((u, v), _left_circumcenter(dcel, e), _left_circumcenter(dcel, t)))
        elif e.nxt is not None:
            # Hull edge u→v with the triangulation on its left: the ray leaves
            # along the outward normal, i.e. the right-hand normal of u→v.
            dx, dy = P[v].x - P[u].x, P[v].y - P[u].y
            norm = (dx * dx + dy * dy) ** 0.5
            rays.append(((min(u, v), max(u, v)), _left_circumcenter(dcel, e), (dy / norm, -dx / norm)))
    return segments, rays


# --------------------------------------------------------- Voronoi as a DCEL
class VoronoiHalfEdge:
    """Half-edge of the Voronoi diagram.

    It bounds the cell of `site` on its left, running counter-clockwise
    around that site, and separates it from the cell of `twin.site`.
    `origin` and `dest` are keys into VoronoiDCEL.vertices, or None for an
    end at infinity; `direction` is then the unit vector pointing from the
    finite end towards infinity.
    """
    __slots__ = ('site', 'origin', 'dest', 'twin', 'nxt', 'prev', 'direction')

    def __init__(self, site: int):
        self.site = site
        self.origin = None
        self.dest = None
        self.twin = None
        self.nxt = None
        self.prev = None
        self.direction = None

    def __repr__(self):
        return f"VHE(cell {self.site} | {self.twin.site}: {self.origin} -> {self.dest})"


class VoronoiDCEL:
    """Doubly connected edge list of the Voronoi diagram.

    vertices    {vertex id: (x, y)}; a vertex id is its CCW Delaunay triangle
    half_edges  {(u, v): half-edge bounding cell u against cell v}
    faces       {site id: one half-edge on the boundary of its cell}

    Following `nxt` from a face's half-edge walks the cell boundary
    counter-clockwise. For an unbounded cell the walk passes "through
    infinity": the half-edge whose `dest` is None is followed by the one
    whose `origin` is None.
    """

    def __init__(self):
        self.vertices: Dict[Tuple[int, int, int], XY] = {}
        self.half_edges: Dict[Tuple[int, int], VoronoiHalfEdge] = {}
        self.faces: Dict[int, VoronoiHalfEdge] = {}

    def cell(self, site: int) -> List[VoronoiHalfEdge]:
        """Boundary half-edges of a site's cell in counter-clockwise order."""
        start = self.faces.get(site)
        out = []
        e = start
        while e is not None:
            out.append(e)
            e = e.nxt
            if e is start:
                break
        return out


def voronoi_dcel(dcel: DCEL) -> VoronoiDCEL:
    """Dualize a Delaunay DCEL into a Voronoi DCEL in O(n).

    The Delaunay half-edge u→v becomes the Voronoi half-edge that bounds
    cell(u) against cell(v): it runs from the circumcenter of the triangle on
    the right of u→v to the circumcenter of the triangle on its left, which
    is counter-clockwise around u. The rotational ring around u therefore
    becomes the boundary cycle of cell(u).
    """
    P = dcel.points
    vor = VoronoiDCEL()

    def triangle(e: HalfEdge):
        """Canonical id of the triangle on the left of e, or None."""
        if e.nxt is None:
            return None
        a, b, c = e.origin, e.dest, e.nxt.dest
        tri = (a, b, c) if a < b and a < c else (b, c, a) if b < c else (c, a, b)
        if tri not in vor.vertices:
            vor.vertices[tri] = _left_circumcenter(dcel, e)
        return tri

    for (u, v), e in dcel.edge.items():
        h = VoronoiHalfEdge(u)
        h.origin, h.dest = triangle(e.twin), triangle(e)
        if h.origin is None or h.dest is None:
            # Unbounded edge: it leaves along the outward normal of the hull edge.
            dx, dy = P[v].x - P[u].x, P[v].y - P[u].y
            norm = (dx * dx + dy * dy) ** 0.5
            # Triangulation on the left of u→v: infinity is to the right.
            h.direction = (dy / norm, -dx / norm) if h.origin is None else (-dy / norm, dx / norm)
        vor.half_edges[(u, v)] = h
    for (u, v), e in dcel.edge.items():
        h = vor.half_edges[(u, v)]
        h.twin = vor.half_edges[(v, u)]
        h.nxt = vor.half_edges[(u, e.onext.dest)]
        h.prev = vor.half_edges[(u, e.oprev.dest)]
        vor.faces.setdefault(u, h)
    return vor
