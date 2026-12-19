# Direct checks of the ranks of the partition vectors, including cases with k>N.
import itertools
from cells import rank_mod_p

def nc_pairings(n):
    if n == 0: return [[]]
    out = []
    for j in range(1, n, 2):
        for a in nc_pairings(j - 1):
            for b in nc_pairings(n - j - 1):
                out.append([(0, j)] + [(x + 1, y + 1) for x, y in a] + [(x + j + 1, y + j + 1) for x, y in b])
    return out

def nc_partitions(n):
    # all set partitions, keep noncrossing ones
    def parts(s):
        if not s: yield []; return
        first, rest = s[0], s[1:]
        for p in parts(rest):
            yield [[first]] + p
            for i in range(len(p)):
                yield p[:i] + [[first] + p[i]] + p[i + 1:]
    out = []
    for p in parts(list(range(n))):
        lab = {x: i for i, b in enumerate(p) for x in b}
        ok = all(not (a < b < c < d and lab[a] == lab[c] and lab[b] == lab[d] and lab[a] != lab[b])
                 for a, b, c, d in itertools.combinations(range(n), 4))
        if ok: out.append(p)
    return out

def orbit_reps(n, N, w=()):
    # One string per relabeling orbit. Others give duplicate columns.
    if len(w) == n:
        yield w
        return
    for a in range(min(N, max(w, default=-1) + 2)):
        yield from orbit_reps(n, N, w + (a,))


def vector(blocks, n, N):
    v = []
    for idx in orbit_reps(n, N):
        v.append(1 if all(len({idx[x] for x in b}) == 1 for b in blocks) else 0)
    return v

def check(V, name):
    ranks = [rank_mod_p(V, p) for p in (2, 3, 5, 7)]
    assert ranks == [len(V)] * 4
    print(name, "ranks mod 2,3,5,7:", ranks)


if __name__ == '__main__':
    for N, k in [(2, 2), (2, 3), (2, 4), (2, 5), (3, 2), (3, 3), (3, 4), (4, 3)]:
        V = [vector(pr, 2*k, N) for pr in nc_pairings(2*k)]
        check(V, f"O_N^+  N={N} 2k={2*k} #NC_2={len(V)}")
    for N, k in [(4, 3), (4, 4), (4, 5), (5, 4), (4, 6)]:
        V = [vector(b, k, N) for b in nc_partitions(k)]
        check(V, f"S_N^+  N={N} k={k} #NC={len(V)}")
