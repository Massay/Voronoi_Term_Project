"""Minimal dependency-free SVG line/scatter charts for the benchmark figures."""
import math
from typing import List, Optional, Sequence, Tuple

SURFACE = "#ffffff"
TEXT = "#191919"
TEXT_SECONDARY = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"
SERIES_COLORS = ["#257de0", "#f47230"]      # categorical slots 1 and 2, fixed order
FONT = "Helvetica, Arial, sans-serif"

W, H = 720, 440
LEFT, RIGHT, TOP, BOTTOM = 76, 190, 64, 58


class Series:
    def __init__(self, name: str, points: Sequence[Tuple[float, float]],
                 label: Optional[str] = None, markers: bool = True,
                 dashed: bool = False, color: Optional[str] = None, line: bool = True):
        self.name = name
        self.points = list(points)
        self.label = label or name       # direct label at the line's end
        self.markers = markers
        self.dashed = dashed
        self.color = color
        self.line = line


def _fmt(v: float) -> str:
    if v == 0:
        return "0"
    if abs(v) >= 1000:
        return f"{v:,.0f}"
    if abs(v) >= 1:
        return f"{v:g}"
    return f"{v:.3g}"


def _linear_ticks(lo: float, hi: float, target: int = 5) -> List[float]:
    raw = (hi - lo) / target
    mag = 10 ** math.floor(math.log10(raw))
    step = next(m * mag for m in (1, 2, 5, 10) if m * mag >= raw)
    first = math.ceil(lo / step) * step
    return [round(first + i * step, 12) for i in range(int((hi - first) / step + 1e-9) + 1)]


def line_chart(path: str, title: str, subtitle: str, x_label: str, y_label: str,
               series: Sequence[Series], log: bool = False, legend: bool = False) -> None:
    """Write an SVG chart. With log=True both axes are logarithmic.

    Series are labeled at the end of their line, or, with legend=True, in a
    legend at the top-left of the plot (for series that end at the same point).
    """
    xs = [x for s in series for x, _ in s.points]
    ys = [y for s in series for _, y in s.points]
    if log:
        tx = ty = math.log10
        x0, x1 = math.floor(tx(min(xs))), math.ceil(tx(max(xs)))
        y0, y1 = math.floor(ty(min(ys))), math.ceil(ty(max(ys)))
        x_ticks = [10.0 ** k for k in range(x0, x1 + 1)]
        y_ticks = [10.0 ** k for k in range(y0, y1 + 1)]
    else:
        tx = ty = float
        x_ticks, y_ticks = _linear_ticks(0, max(xs)), _linear_ticks(0, max(ys))
        x0, y0 = 0.0, 0.0
        x1 = max(max(xs), x_ticks[-1])
        y1 = max(max(ys), y_ticks[-1])

    pw, ph = W - LEFT - RIGHT, H - TOP - BOTTOM

    def px(x: float) -> float:
        return LEFT + (tx(x) - x0) / (x1 - x0) * pw

    def py(y: float) -> float:
        return TOP + ph - (ty(y) - y0) / (y1 - y0) * ph

    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
         f'font-family="{FONT}" role="img" aria-label="{title}">',
         f'<rect width="{W}" height="{H}" fill="{SURFACE}"/>',
         f'<text x="{LEFT}" y="26" font-size="15" font-weight="600" fill="{TEXT}">{title}</text>',
         f'<text x="{LEFT}" y="45" font-size="12" fill="{TEXT_SECONDARY}">{subtitle}</text>']

    for v in y_ticks:
        y = py(v)
        o.append(f'<line x1="{LEFT}" x2="{LEFT + pw}" y1="{y:.1f}" y2="{y:.1f}" stroke="{GRID}"/>')
        o.append(f'<text x="{LEFT - 8}" y="{y + 4:.1f}" font-size="11" text-anchor="end" '
                 f'fill="{TEXT_SECONDARY}">{_fmt(v)}</text>')
    for v in x_ticks:
        x = px(v)
        o.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{TOP + ph}" y2="{TOP + ph + 5}" stroke="{AXIS}"/>')
        o.append(f'<text x="{x:.1f}" y="{TOP + ph + 19}" font-size="11" text-anchor="middle" '
                 f'fill="{TEXT_SECONDARY}">{_fmt(v)}</text>')
    o.append(f'<line x1="{LEFT}" x2="{LEFT + pw}" y1="{TOP + ph}" y2="{TOP + ph}" stroke="{AXIS}"/>')
    o.append(f'<text x="{LEFT + pw / 2}" y="{H - 14}" font-size="12" text-anchor="middle" '
             f'fill="{TEXT_SECONDARY}">{x_label}</text>')
    o.append(f'<text transform="translate(18 {TOP + ph / 2}) rotate(-90)" font-size="12" '
             f'text-anchor="middle" fill="{TEXT_SECONDARY}">{y_label}</text>')

    palette = iter(SERIES_COLORS)
    for i, s in enumerate(series):
        color = s.color or next(palette)
        dash = ' stroke-dasharray="5 4"' if s.dashed else ""
        if s.line:
            pts = " ".join(f"{px(x):.1f},{py(y):.1f}" for x, y in s.points)
            o.append(f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="2" '
                     f'stroke-linejoin="round" stroke-linecap="round"{dash}/>')
        if s.markers:
            for x, y in s.points:
                o.append(f'<circle cx="{px(x):.1f}" cy="{py(y):.1f}" r="4.5" fill="{color}" '
                         f'stroke="{SURFACE}" stroke-width="2">'
                         f'<title>{s.name}: {x_label} = {_fmt(x)}, {y_label} = {y:.4g}</title></circle>')
        # Label: a colored key beside text in text ink.
        if legend:
            kx, ky = LEFT + 16, TOP + 16 + 22 * i
        else:
            kx, ky = px(s.points[-1][0]) + 10, py(s.points[-1][1])
        if s.line:
            o.append(f'<line x1="{kx:.1f}" x2="{kx + 14:.1f}" y1="{ky:.1f}" y2="{ky:.1f}" '
                     f'stroke="{color}" stroke-width="2"{dash}/>')
        else:
            o.append(f'<circle cx="{kx + 7:.1f}" cy="{ky:.1f}" r="4.5" fill="{color}"/>')
        for j, text in enumerate(s.label.split("\n")):
            o.append(f'<text x="{kx + 20:.1f}" y="{ky + 4 + 14 * j:.1f}" font-size="12" '
                     f'fill="{TEXT if j == 0 else TEXT_SECONDARY}">{text}</text>')
    o.append("</svg>")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(o) + "\n")
