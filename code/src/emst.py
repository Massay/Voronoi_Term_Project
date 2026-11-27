"""Euclidean MST via Kruskal on the Delaunay edge set."""
import math
from typing import List, Sequence, Tuple

from .dcel import DCEL
from .primitives import Point


class UnionFind:
    def __init__(self, n):
        self.parent = list(range(n))
        self.rank = [0] * n

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, x, y) -> bool:
        rx, ry = self.find(x), self.find(y)
        if rx == ry:
            return False
        if self.rank[rx] < self.rank[ry]:
            rx, ry = ry, rx
        self.parent[ry] = rx
        if self.rank[rx] == self.rank[ry]:
            self.rank[rx] += 1
        return True


def emst_from_dcel(dcel: DCEL) -> List[Tuple[int, int, float]]:
    """Kruskal on Delaunay edges. Returns list of (u, v, length).

    The result has exactly len(dcel.points) - 1 edges iff the DCEL's edge
    set is connected, which a correct Delaunay triangulation always is.
    There is deliberately no fallback: a short result means a broken DCEL.
    """
    edges = []
    for u, v in dcel.undirected_edges():
        pu, pv = dcel.points[u], dcel.points[v]
        edges.append((math.hypot(pu.x - pv.x, pu.y - pv.y), u, v))
    edges.sort()
    index = {v: i for i, v in enumerate(dcel.points)}
    uf = UnionFind(len(index))
    emst = []
    for w, u, v in edges:
        if uf.union(index[u], index[v]):
            emst.append((u, v, w))
    return emst


def emst_prim(points: Sequence[Point]) -> List[Tuple[int, int, float]]:
    """O(n^2) Prim on the complete graph. Reference implementation."""
    n = len(points)
    if n == 0:
        return []
    in_tree = [False] * n
    best = [math.inf] * n
    parent = [-1] * n
    best[0] = 0.0
    tree = []
    for _ in range(n):
        u = min((i for i in range(n) if not in_tree[i]), key=best.__getitem__)
        in_tree[u] = True
        if parent[u] >= 0:
            tree.append((points[parent[u]].id, points[u].id, best[u]))
        pu = points[u]
        for v in range(n):
            if not in_tree[v]:
                dist = math.hypot(pu.x - points[v].x, pu.y - points[v].y)
                if dist < best[v]:
                    best[v] = dist
                    parent[v] = u
    return tree
