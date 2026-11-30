#!/usr/bin/env python3
"""Evidence for the PHYS-0001 dead end "cube-complex codes at check weight <= 7 get no rate from the Euler characteristic".

Setting: a cube complex X; qubits on squares, X-checks on edges (weight = number of squares containing the edge),
Z-checks on 3-cubes (weight 6). Gauss-Bonnet for cube complexes: chi(X) = sum over vertices v of kappa(lk v),
kappa(L) = sum over simplices s of L, including the empty one, of (-1/2)^|s|. Splitting every simplex of L among
its vertices: kappa(L) = 1 + sum over w in L of kappa_w,
    kappa_w = sum over simplices t of lk_L(w), including the empty one, of (-1/2)^(|t|+1) / (|t|+1).
For a flag link, lk_L(w) is the clique complex of the graph induced on w's neighbours. deg(w) is the weight of the
X-check on the corresponding edge, and the square for an edge {w,u} of L lies in as many 3-cubes as u has
neighbours in lk_L(w). So "X-weight <= W and every square in >= t cubes" means: lk_L(w) is a graph on <= W vertices
with minimum degree >= t. This script maximises kappa_w exhaustively over all such graphs (exact fractions)."""
import itertools, sys
from fractions import Fraction as F

def clique_counts(n, edges):
    adj = [set() for _ in range(n)]
    for a, b in edges: adj[a].add(b); adj[b].add(a)
    c = [0] * (n + 2); c[0] = 1
    def rec(cand, size):
        for i, v in enumerate(cand):
            c[size + 1] += 1
            rec([w for w in cand[i + 1:] if w in adj[v]], size + 1)
    rec(list(range(n)), 0)
    return c, [len(a) for a in adj]

def kappa_w(n, edges):
    c, deg = clique_counts(n, edges)
    return sum(F((-1) ** (j + 1), 2 ** (j + 1) * (j + 1)) * c[j] for j in range(n + 1)), deg

def table(wmax):
    best = {}
    for d in range(1, wmax + 1):
        pairs = list(itertools.combinations(range(d), 2))
        for mask in range(1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if mask >> i & 1]
            k, deg = kappa_w(d, edges)
            for t in (1, 2, 3):
                if min(deg) >= t:
                    if k > best.get((t, d), F(-10)): best[(t, d)] = k
                    r = 8 * k / d                     # Euler rate density: chi per square at this vertex
                    if r > best.get(('rate', t), F(-10)): best[('rate', t)] = r
    return best

if __name__ == '__main__':
    wmax = int(sys.argv[1]) if len(sys.argv) > 1 else 6     # 6 takes well under a minute; 7 takes much longer
    best = table(wmax)
    for t in (1, 2, 3):
        m = max(v for (tt, d), v in best.items() if tt == t)
        r = best[('rate', t)]
        print(f"every square in >= {t} cubes, X-weight <= {wmax}: max kappa_w = {m} ({float(m):+.4f}); "
              f"max Euler rate density 8*kappa_w/deg = {r} ({float(r):+.4f})")
    # Global bound on the Euler rate chi/#squares = 8(1 + sum_w kappa_w) / sum_w deg(w) over every nerve whose squares
    # all lie in >= 3 cubes (so every non-isolated vertex has degree >= 4), using the per-degree maxima c(d):
    c = {d: best[(3, d)] for d in range(4, wmax + 1) if (3, d) in best}
    print("per-degree max kappa_w (every square in >= 3 cubes):", {d: str(v) for d, v in c.items()})
    top = F(-10)
    for f0 in range(5, 31):                         # f0 > 30: rate <= 8 / (4 f0) < 0.067 because every kappa_w < 0
        degs = [d for d in c if d <= f0 - 1]
        def rec(i, left, num, den):
            global top
            if i == len(degs):
                if left == 0 and den > 0: top = max(top, 8 * (1 + num) / den)
                return
            for m in range(left + 1): rec(i + 1, left - m, num + m * c[degs[i]], den + m * degs[i])
        rec(0, f0, F(0), 0)
    print(f"max Euler rate over all nerves with every square in >= 3 cubes, X-weight <= {wmax}: {top} ({float(top):.4f})")
    two_k4 = [(a, b) for blk in (range(4), range(4, 8)) for a, b in itertools.combinations(blk, 2)]
    k, deg = kappa_w(8, two_k4)
    print(f"X-weight 8, link = two disjoint K4 (every square in 3 cubes): kappa_w = {k} ({float(k):+.4f}) > 0")
