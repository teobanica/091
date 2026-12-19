"""Quantum permutations: crossing elimination and the first singular Gram form."""

from itertools import combinations, product
from math import comb
from cells import rank_mod_p


def partitions(k, w=()):
    """Restricted growth words for all set partitions of k positions."""
    if len(w) == k:
        yield w
        return
    for a in range(max(w, default=-1) + 2):
        yield from partitions(k, w + (a,))


def crossing(w):
    for i, j, h, l in combinations(range(len(w)), 4):
        if w[i] == w[h] and w[j] == w[l] and w[i] != w[j]:
            return w[i], w[j]
    return None


def refines(w, v):
    # Every block of w lies in a block of v.
    labels = {}
    return all(labels.setdefault(a, b) == b for a, b in zip(w, v))


def crossing_row(w, a, b, words):
    # Rotate to the start of an a-run in the cyclic a,b subword.
    sites = [i for i, x in enumerate(w) if x in (a, b)]
    first = next(i for j, i in enumerate(sites) if w[i] == a and w[sites[j-1]] == b)
    sites.sort(key=lambda i: (i - first) % len(w))

    # Use one extra label for each of the two distinguished blocks.
    spare = {a: max(w)+1, b: max(w)+2}
    assert spare[b] < len(w)
    # P, I-P and Q, I-Q. Only the first row of each product is needed.
    choices = {a: ((1,0,0,0), (0,0,0,1)), b: ((1,1,0,0), (0,-1,0,1))}
    row = [0] * len(words)
    for bits in product(range(2), repeat=len(sites)):
        j = list(w)
        x, y = 1, 0
        for i, bit in zip(sites, bits):
            if bit:
                j[i] = spare[w[i]]
            A, B, C, D = choices[w[i]][bit]
            x, y = x*A+y*C, x*B+y*D
        # The right side of the fixed-vector equation has (1,2)-entry zero.
        if y:
            for h, v in enumerate(words):
                if refines(v, j):
                    row[h] += y
    return row


def test_crossings(k):
    words = sorted(partitions(k), key=max)
    nc = [w for w in words if not crossing(w)]
    assert len(nc) == comb(2*k, k) // (k+1)
    for i, w in enumerate(words):
        pair = crossing(w)
        if pair:
            row = crossing_row(w, *pair, words)
            assert row[i] == 1
            for j, c in enumerate(row):
                if c and j != i:
                    assert j > i and refines(words[j], w) and crossing(words[j])
    print(f"k={k}: {len(words)} partitions, {len(nc)} noncrossing, "
          f"{len(words)-len(nc)} unit pivots over Z")
    return nc


def first_zero(N, p):
    # U_k(sqrt(N)) = (sqrt(N))^(k mod 2) times the polynomial updated here.
    if N % p == 0:
        return 1
    a, b = 1, 1
    for k in range(2, p+1):
        a, b = b, ((N if k % 2 == 0 else 1)*b - a) % p
        if b == 0:
            return k
    raise AssertionError((N, p))


def blocks_in_join(v, w):
    # Merge labels at each equality in the second word.
    labels = list(v)
    for i, a in enumerate(w):
        x, y = labels[i], labels[w.index(a)]
        if x != y:
            labels = [y if z == x else z for z in labels]
    return len(set(labels))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the checks are enabled.")
    # No determinant formula is used to compute these Gram ranks.
    joins = {}
    for k in range(1, 7):
        nc = test_crossings(k)
        joins[k] = [[blocks_in_join(v, w) for w in nc] for v in nc]
    for N, p in ((4,2), (4,3), (4,5), (4,7), (5,11), (5,29), (6,19), (6,71)):
        r = first_zero(N, p)
        ranks = []
        for k in range(1, min(N+1, r, 6)+1):
            G = [[pow(N, x, p) for x in row] for row in joins[k]]
            rank = rank_mod_p(G, p)
            ranks.append(rank)
            assert (rank < len(G)) == (k == r)
        if (N, p) == (6, 71):
            assert r == 6 and ranks[-1] == 131
        print(f"N={N}, p={p}, r={r}, Gram ranks through min(N+1,r,6)={ranks}")
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71):
        assert all(first_zero(N, p) <= p for N in range(p))
