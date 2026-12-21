"""Draw a sample Delaunay triangulation, its Voronoi dual and the EMST.

Writes code/results/diagram.svg.   Run from code/:  python3 -m benchmarks.draw_diagram
"""
import os
import random

from benchmarks.svg_plot import AXIS, FONT, SERIES_COLORS, SURFACE, TEXT
from src.divide_conquer import divide_and_conquer
from src.emst import emst_from_dcel
from src.primitives import Point
from src.voronoi import voronoi_edges

RESULTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
N, SEED = 36, 12
SIZE, PAD, LEGEND_W = 440, 14, 190
VORONOI, MST = SERIES_COLORS
DELAUNAY = AXIS


def draw(path: str) -> None:
    rng = random.Random(SEED)
    pts = [Point(rng.random(), rng.random(), i) for i in range(N)]
    dcel, _, _ = divide_and_conquer(pts)
    segments, rays = voronoi_edges(dcel)
    tree = emst_from_dcel(dcel)

    def xy(x, y):
        return PAD + x * (SIZE - 2 * PAD), SIZE - PAD - y * (SIZE - 2 * PAD)

    def line(a, b, color, width, extra=""):
        (x1, y1), (x2, y2) = xy(*a), xy(*b)
        return (f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
                f'stroke="{color}" stroke-width="{width}" stroke-linecap="round"{extra}/>')

    w = SIZE + LEGEND_W
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {SIZE}" width="{w}" height="{SIZE}" '
         f'font-family="{FONT}" role="img" aria-label="Delaunay triangulation, Voronoi diagram and EMST of {N} sites">',
         f'<rect width="{w}" height="{SIZE}" fill="{SURFACE}"/>',
         f'<clipPath id="frame"><rect x="1" y="1" width="{SIZE - 2}" height="{SIZE - 2}"/></clipPath>',
         '<g clip-path="url(#frame)">']
    P = dcel.points
    for u, v in dcel.undirected_edges():
        o.append(line((P[u].x, P[u].y), (P[v].x, P[v].y), DELAUNAY, 1))
    for _, a, b in segments:
        o.append(line(a, b, VORONOI, 1.5))
    for _, a, (dx, dy) in rays:
        o.append(line(a, (a[0] + 10 * dx, a[1] + 10 * dy), VORONOI, 1.5))
    for u, v, _ in tree:
        o.append(line((P[u].x, P[u].y), (P[v].x, P[v].y), MST, 3))
    for p in pts:
        x, y = xy(p.x, p.y)
        o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.5" fill="{TEXT}" stroke="{SURFACE}" stroke-width="1.5"/>')
    o.append('</g>')
    o.append(f'<rect x="1" y="1" width="{SIZE - 2}" height="{SIZE - 2}" fill="none" stroke="{AXIS}"/>')

    legend = [("Voronoi edges", VORONOI, 1.5), ("Delaunay edges", DELAUNAY, 1),
              ("EMST edges", MST, 3)]
    lx = SIZE + 18
    for i, (label, color, width) in enumerate(legend):
        y = 24 + 24 * i
        o.append(f'<line x1="{lx}" x2="{lx + 22}" y1="{y}" y2="{y}" stroke="{color}" stroke-width="{width}"/>')
        o.append(f'<text x="{lx + 30}" y="{y + 4}" font-size="12" fill="{TEXT}">{label}</text>')
    y = 24 + 24 * len(legend)
    o.append(f'<circle cx="{lx + 11}" cy="{y}" r="3.5" fill="{TEXT}"/>')
    o.append(f'<text x="{lx + 30}" y="{y + 4}" font-size="12" fill="{TEXT}">Sites (n = {N})</text>')
    o.append('</svg>')
    os.makedirs(RESULTS, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(o) + "\n")
    print(f"Wrote {path}")


if __name__ == "__main__":
    draw(os.path.join(RESULTS, "diagram.svg"))
