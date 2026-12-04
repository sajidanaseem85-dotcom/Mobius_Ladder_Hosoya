"""
Checks the Hosoya polynomial formulas for the generalized Mobius ladder M(mu, nu)
(Theorems 4.2.1-4.2.8) by brute force.

How it works:
  1. Build M(mu, nu) from the grid Q_mu x Q_nu, gluing column mu to column 1
     with a 180-degree twist (row j  <->  row nu+1-j).
  2. Run BFS from every vertex to get all distances.
  3. Count unordered pairs at each distance -> Hosoya polynomial coefficients.
  4. Compare with the thesis formulas.

No libraries needed. Run:  python3 mobius_check.py
"""
from collections import deque, Counter
from fractions import Fraction


def build_mobius(mu, nu):
    """Adjacency dict of M(mu, nu). Vertices are (column, row)."""
    def node(i, j):
        if i == mu:                      # column mu is column 1, flipped
            return (1, nu + 1 - j)
        return (i, j)

    adj = {}
    def add(a, b):
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)

    for i in range(1, mu + 1):
        for j in range(1, nu + 1):
            if j < nu:
                add(node(i, j), node(i, j + 1))   # vertical edge
            if i < mu:
                add(node(i, j), node(i + 1, j))   # horizontal edge
    return adj


def hosoya_bruteforce(mu, nu):
    """{distance t: number of unordered pairs at distance t}."""
    adj = build_mobius(mu, nu)
    order = {v: k for k, v in enumerate(adj)}
    counts = Counter()
    for s in adj:
        dist = {s: 0}
        q = deque([s])
        while q:
            u = q.popleft()
            for w in adj[u]:
                if w not in dist:
                    dist[w] = dist[u] + 1
                    q.append(w)
        for v, d in dist.items():
            if order[s] < order[v]:
                counts[d] += 1
    return dict(counts)


def hosoya_thesis(mu, nu):
    """Thesis formulas. Returns None if (mu, nu) is outside the covered range."""
    c = Counter()
    m1 = mu - 1

    # first block, same in every theorem: c_t = (2 t nu - t^2)(mu-1), t = 1..nu-1
    def first_block():
        for t in range(1, nu):
            c[t] += (2 * t * nu - t * t) * m1

    if mu % 2 == 0 and mu >= 2 * nu and nu >= 3:          # Thm 4.2.1 - 4.2.4
        first_block()
        h = mu // 2
        if nu % 2 == 0:                                   # nu even (nu >= 4)
            for t in range(0, h - nu):                    # plateau (empty if mu = 2nu)
                c[nu + t] += nu * nu * m1
            for t in range(0, nu // 2):
                c[h + t] += (nu * nu - 4 * t * t - 4 * t - 2) * m1
        else:                                             # nu odd (nu >= 3)
            for t in range(0, h - nu):
                c[nu + t] += nu * nu * m1
            for t in range((nu - 1) // 2):
                c[h + t] += (nu * nu - 4 * t * t - 4 * t - 1) * m1
        return dict(c)

    if mu % 2 == 1 and nu >= 3:
        k = (mu - 1) // 2
        if nu % 2 == 0 and nu >= 4 and mu >= 2 * nu - 1:  # Thm 4.2.5 / 4.2.6
            first_block()
            for t in range(0, k - nu + 1):
                c[nu + t] += nu * nu * m1
            for t in range(1, nu // 2):
                c[k + t] += (nu * nu - 4 * t * t) * m1
            return dict(c)
        if nu % 2 == 1 and mu >= 2 * nu + 1:              # Thm 4.2.7 / 4.2.8
            first_block()
            for t in range(0, k - nu):
                c[nu + t] += nu * nu * m1
            c[k] += Fraction(2 * nu * nu - 1, 2) * m1
            for t in range(1, (nu - 1) // 2 + 1):
                c[k + t] += (nu * nu - 4 * t * t - 1) * m1
            return dict(c)
    return None


def indices_from_polynomial(poly):
    """Wiener, hyper-Wiener, TSZ and Harary indices from the coefficients."""
    W = sum(t * a for t, a in poly.items())
    WW = sum(Fraction(t * (t + 1), 2) * a for t, a in poly.items())
    TSZ = sum(Fraction(t * (t + 1) * (t + 2), 6) * a for t, a in poly.items())
    Ha = sum(Fraction(a, t) for t, a in poly.items())     # 1/d, not 1/d^2
    return W, WW, TSZ, Ha


if __name__ == "__main__":
    ok = bad = 0
    uncovered = []
    for mu in range(3, 21):
        for nu in range(2, 9):
            actual = hosoya_bruteforce(mu, nu)
            formula = hosoya_thesis(mu, nu)
            if formula is None:
                uncovered.append((mu, nu))
                continue
            keys = set(actual) | set(formula)
            if all(actual.get(t, 0) == formula.get(t, 0) for t in keys):
                ok += 1
            else:
                bad += 1
                print(f"MISMATCH at mu={mu}, nu={nu}")

    print(f"Formula matches brute force: {ok} cases, mismatches: {bad}")
    print(f"Not covered by any theorem ({len(uncovered)} cases), e.g. {uncovered[:8]}")

    # sanity check by hand-friendly numbers: M(10,4)
    p = hosoya_bruteforce(10, 4)
    print("\nM(10,4):", dict(sorted(p.items())), " total pairs =", sum(p.values()),
          "= C(36,2) =", 36 * 35 // 2)
    W, WW, TSZ, Ha = indices_from_polynomial(p)
    print("W =", W, " WW =", WW, " TSZ =", TSZ, " Ha =", float(Ha))