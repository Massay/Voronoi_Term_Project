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
