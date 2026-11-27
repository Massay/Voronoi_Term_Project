"""Brute-force Voronoi: cell-per-site by half-plane clipping.

Complexity: O(n^2) bisectors × O(n) polygon vertices = O(n^3) worst case.
Used only as a validation oracle for the divide-and-conquer output.
"""
from typing import Dict, List, Tuple

from .primitives import Point


def clip_polygon(poly, p_keep, p_other):
    """Keep the half-plane of points closer to p_keep than to p_other.

    Bisector: the set {x : |x - p_keep| <= |x - p_other|}.
    This is the half-plane {x : (x - mid)·(p_other - p_keep) <= 0}.
    """
    mid = Point((p_keep.x + p_other.x) / 2, (p_keep.y + p_other.y) / 2)
    nx, ny = p_other.x - p_keep.x, p_other.y - p_keep.y  # bisector normal

    def inside(p):
        return (p[0] - mid.x) * nx + (p[1] - mid.y) * ny <= 1e-12

    out = []
    n = len(poly)
    for i in range(n):
        cur, nxt = poly[i], poly[(i + 1) % n]
        cin, nin = inside(cur), inside(nxt)
        if cin:
            out.append(cur)
        if cin != nin:
            # intersection of segment with bisector line
            dx, dy = nxt[0] - cur[0], nxt[1] - cur[1]
            denom = dx * nx + dy * ny
            if abs(denom) > 1e-15:
                t = -((cur[0] - mid.x) * nx + (cur[1] - mid.y) * ny) / denom
                out.append((cur[0] + t * dx, cur[1] + t * dy))
    return out


def bounding_box(points: List[Point], bbox_pad: float = 10.0) -> Tuple[float, float, float, float]:
    """Return (xmin, xmax, ymin, ymax) of the clipping box used by brute_force_voronoi."""
    xs = [p.x for p in points]
    ys = [p.y for p in points]
    pad = bbox_pad * max(max(xs) - min(xs), max(ys) - min(ys), 1.0)
    return min(xs) - pad, max(xs) + pad, min(ys) - pad, max(ys) + pad


def brute_force_voronoi(points: List[Point], bbox_pad: float = 10.0) -> Dict[int, List[Tuple[float, float]]]:
    """Return dict {index in `points`: list of (x,y) polygon vertices} for each site.

    Cells are clipped to a box padded by `bbox_pad` × the extent of the input,
    so unbounded cells come back as polygons that touch the box.
    """
    xmin, xmax, ymin, ymax = bounding_box(points, bbox_pad)
    box = [(xmin, ymin), (xmax, ymin), (xmax, ymax), (xmin, ymax)]
    cells = {}
    for i, pi in enumerate(points):
        poly = box[:]
        for j, pj in enumerate(points):
            if i == j:
                continue
            poly = clip_polygon(poly, pi, pj)
            if not poly:
                break
        cells[i] = poly
    return cells
