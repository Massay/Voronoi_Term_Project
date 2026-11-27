"""Geometric primitives. Sign conventions matter — read the docstrings."""
import math
from dataclasses import dataclass
from fractions import Fraction
from typing import Optional

# Forward error bounds for the floating-point determinants below (Shewchuk
# 1997). If a result is larger than its bound, its sign is certainly right;
# otherwise the determinant is re-evaluated exactly in rational arithmetic.
_U = 2.0 ** -53
_ORIENT_BOUND = (3.0 + 16.0 * _U) * _U
_INCIRCLE_BOUND = (10.0 + 96.0 * _U) * _U


def _exact_sign(value: Fraction) -> float:
    return float((value > 0) - (value < 0))


@dataclass(frozen=True)
class Point:
    x: float
    y: float
    id: int = -1

    def __sub__(self, o: "Point") -> "Point":
        return Point(self.x - o.x, self.y - o.y)

    def norm2(self) -> float:
        return self.x * self.x + self.y * self.y

    def norm(self) -> float:
        return math.sqrt(self.norm2())


def orient(a: Point, b: Point, c: Point) -> float:
    """Signed area of triangle (a,b,c) × 2.

    Returns
    -------
    > 0 if c lies strictly to the LEFT of directed line a→b (CCW order)
    < 0 if c lies strictly to the RIGHT (CW order)
    = 0 if collinear

    The sign is exact for any float inputs (only the sign is, near zero).
    """
    left = (b.x - a.x) * (c.y - a.y)
    right = (b.y - a.y) * (c.x - a.x)
    det = left - right
    if abs(det) > _ORIENT_BOUND * (abs(left) + abs(right)):
        return det
    F = Fraction
    return _exact_sign((F(b.x) - F(a.x)) * (F(c.y) - F(a.y))
                       - (F(b.y) - F(a.y)) * (F(c.x) - F(a.x)))


def incircle(a: Point, b: Point, c: Point, d: Point) -> float:
    """In-circle test. Requires (a, b, c) in CCW order.

    Returns
    -------
    > 0 if d lies strictly INSIDE the circumcircle of triangle (a,b,c)
    < 0 if d lies strictly OUTSIDE
    = 0 if d is ON the circumcircle

    The sign is exact for any float inputs (only the sign is, near zero).
    """
    ax, ay = a.x - d.x, a.y - d.y
    bx, by = b.x - d.x, b.y - d.y
    cx, cy = c.x - d.x, c.y - d.y
    a2, b2, c2 = ax * ax + ay * ay, bx * bx + by * by, cx * cx + cy * cy
    det = (a2 * (bx * cy - by * cx)
           - b2 * (ax * cy - ay * cx)
           + c2 * (ax * by - ay * bx))
    permanent = (a2 * (abs(bx * cy) + abs(by * cx))
                 + b2 * (abs(ax * cy) + abs(ay * cx))
                 + c2 * (abs(ax * by) + abs(ay * bx)))
    if abs(det) > _INCIRCLE_BOUND * permanent:
        return det
    F = Fraction
    ax, ay = F(a.x) - F(d.x), F(a.y) - F(d.y)
    bx, by = F(b.x) - F(d.x), F(b.y) - F(d.y)
    cx, cy = F(c.x) - F(d.x), F(c.y) - F(d.y)
    return _exact_sign((ax * ax + ay * ay) * (bx * cy - by * cx)
                       - (bx * bx + by * by) * (ax * cy - ay * cx)
                       + (cx * cx + cy * cy) * (ax * by - ay * bx))


def circumcenter(a: Point, b: Point, c: Point) -> Optional[Point]:
    """Circumcenter of triangle (a,b,c). Returns None if collinear.

    Computed relative to `a`, which keeps thin triangles far from the origin
    accurate; only an exactly zero denominator is reported as collinear.
    """
    bx, by = b.x - a.x, b.y - a.y
    cx, cy = c.x - a.x, c.y - a.y
    d = 2.0 * (bx * cy - by * cx)
    if d == 0.0:
        return None
    b2, c2 = bx * bx + by * by, cx * cx + cy * cy
    return Point(a.x + (cy * b2 - by * c2) / d, a.y + (bx * c2 - cx * b2) / d)
