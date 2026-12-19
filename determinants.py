"""Determinant formulas used for the Temperley-Lieb algebras and for NC(k).

1. The cell Gram determinants of TL_n(delta), against the product formula
   with the ratios [m+j+1]/[j], where [j] = U_{j-1}(delta), for n <= 8.
2. The fattening identity M_k(d)(fat pi, fat sigma) = d^(k-|pi|-|sigma|) N^|pi v sigma|
   with d^2 = N, for k <= 5.
3. In degree 5, the 42 noncrossing vectors on 4 letters restrict to a space
   of dimension 41 on 3 letters.
In 1 both sides are compared exactly at the 70 integer values 3 <= delta <= 72.
"""

from itertools import product
from fractions import Fraction
from cells import link_states, rank_mod_p
from positive import partitions, crossing, blocks_in_join

def bracket(j, x):
    # [j] = U_{j-1}(x)
    a, b = 0, 1
    for _ in range(j - 1):
        a, b = b, x*b - a
    return b if j >= 1 else 0


def gram_loops(x, y, n):
    # Number of loops when gluing 2 link states, or None if 2 defects of one state meet.
    parent = list(range(n))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for a, b in x + y:
        parent[find(a)] = find(b)
    dx = set(range(n)) - {i for a in x for i in a}
    dy = set(range(n)) - {i for a in y for i in a}
    comps = {}
    for i in range(n):
        comps.setdefault(find(i), []).append(i)
    loops = 0
    for c in comps.values():
        ex = [i for i in c if i in dx]
        ey = [i for i in c if i in dy]
        if not ex and not ey:
            loops += 1
        elif not (len(ex) == 1 and len(ey) == 1):
            return None
    return loops


def determinant(G):
    # Exact Bareiss elimination over the integers.
    G = [row[:] for row in G]
    n, sign, prev = len(G), 1, 1
    for c in range(n - 1):
        if G[c][c] == 0:
            r = next((r for r in range(c + 1, n) if G[r][c]), None)
            if r is None:
                return 0
            G[c], G[r] = G[r], G[c]
            sign = -sign
        for r in range(c + 1, n):
            for t in range(c + 1, n):
                G[r][t] = (G[r][t]*G[c][c] - G[r][c]*G[c][t]) // prev
        prev = G[c][c]
    return sign * G[n-1][n-1]


def cell_determinant(n, m, x):
    L = link_states(n, m)
    G = [[0]*len(L) for _ in L]
    for r, a in enumerate(L):
        for c, b in enumerate(L):
            e = gram_loops(list(a), list(b), n)
            G[r][c] = 0 if e is None else x**e
    return determinant(G)


def product_formula(n, m, x):
    val = Fraction(1)
    for j in range(1, (n - m)//2 + 1):
        val *= Fraction(bracket(m + j + 1, x), bracket(j, x)) ** len(link_states(n, m + 2*j))
    return val


def fattening(blocks):
    # pi in NC(k) -> pairing of 2k points 2j (=j') and 2j+1 (=j''): j'' joined to l' for l after j
    k = len(blocks)
    pairs = []
    for b in set(blocks):
        pos = [j for j in range(k) if blocks[j] == b]
        for t, j in enumerate(pos):
            l = pos[(t + 1) % len(pos)]
            pairs.append((2*j + 1, 2*l))
    return pairs


def loops_of(pa, pb, n):
    parent = list(range(n))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for a, b in pa + pb:
        parent[find(a)] = find(b)
    return len({find(i) for i in range(n)})


def restriction_rank(k, N, p):
    nc = [x for x in partitions(k) if not crossing(x)]
    strings = list(product(range(N), repeat=k))
    M = [[1 if all(s[r] == s[x.index(x[r])] for r in range(k)) else 0 for s in strings] for x in nc]
    return rank_mod_p(M, p)


if __name__ == "__main__":
    count = 0
    for n in range(1, 9):
        for m in range(n % 2, n + 1, 2):
            for x in range(3, 73):
                assert cell_determinant(n, m, x) == product_formula(n, m, x), (n, m, x)
            count += 1
    print(f"cell Gram determinants of TL_n agree with the product formula: {count} cases, n <= 8")
    for k in range(1, 6):
        nc = [x for x in partitions(k) if not crossing(x)]
        for x in nc:
            for y in nc:
                lo = loops_of(fattening(x), fattening(y), 2*k)
                assert lo == k - len(set(x)) - len(set(y)) + 2*blocks_in_join(x, y)
        print(f"k={k}: fattening identity holds on NC({k}) x NC({k})")
    for p in (3, 5, 7):
        r4, r3 = restriction_rank(5, 4, p), restriction_rank(5, 3, p)
        assert (r4, r3) == (42, 41)
        print(f"p={p}: degree 5 noncrossing vectors have rank {r4} on 4 letters, {r3} on 3 letters")
