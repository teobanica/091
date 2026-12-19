# Semidirect products in positive characteristic: for R = W''(W')^3 and R = W (that is S_N),
# the span over F_p of the maps T_pi, pi in P_R(k,k), has the same dimension as the space of
# S_N-equivariant grade-preserving matrices, for every p. Also the corner of Section 3 at p=3.
import itertools
from gammamodel import word
from cells import rank_mod_p

def set_partitions(n):
    def parts(s):
        if not s: yield []; return
        first, rest = s[0], s[1:]
        for p in parts(rest):
            yield [[first]] + p
            for i in range(len(p)):
                yield p[:i] + [[first] + p[i]] + p[i + 1:]
    return list(parts(list(range(n))))

def in_PR(blocks, n, kind):
    if kind == 'S': return True
    lab = {x: b for b, blk in enumerate(blocks) for x in blk}
    w = [lab[x] for x in range(n)]
    return word(w, len(blocks)) == word([], len(blocks))

def check(N, k, kind, primes):
    strings = list(itertools.product(range(N), repeat=k))
    grade = {s: (word(s, N) if kind != 'S' else 0) for s in strings}
    # equivariant grade-preserving matrices: S_N-orbits of pairs (i,j) with equal grades
    orbits = set()
    for i in strings:
        for j in strings:
            if grade[i] == grade[j]:
                seen = {}; key = tuple(seen.setdefault(x, len(seen)) for x in tuple(reversed(j)) + i)
                orbits.add(key)
    # partition maps: row on j reversed followed by i, of length 2k
    mats = []
    for blocks in set_partitions(2 * k):
        if not in_PR(blocks, 2 * k, kind): continue
        M = []
        for i in strings:
            for j in strings:
                row = tuple(reversed(j)) + i
                ok = all(len({row[x] for x in blk}) == 1 for blk in blocks)
                M.append(1 if ok else 0)
        mats.append(M)
    return len(orbits), [rank_mod_p(mats, p) for p in primes], len(mats)

for (N, k, kind) in [(3, 2, 'S'), (3, 3, 'S'), (3, 2, 'R'), (3, 3, 'R'), (4, 2, 'R')]:
    dim, ranks, npart = check(N, k, kind, [2, 3, 5, 7])
    assert ranks == [dim] * 4
    name = "S_N" if kind == 'S' else "R=W''(W')^3"
    print("%s N=%d k=%d: %d partitions, equivariant dimension %d, spans mod 2,3,5,7: %s"
          % (name, N, k, npart, dim, ranks))

# The six directed triangles split into two grades by cyclic orientation.
triangles = {}
for i, j, k in itertools.permutations(range(3)):
    z = word((i, j, i, k, j, i, k, i), 3)
    triangles.setdefault(z, set()).add((i,j,k))
assert len(triangles) == 2
for triples in triangles.values():
    i,j,k = next(iter(triples))
    assert triples == {(i,j,k), (j,k,i), (k,i,j)}
print("Directed triangles: two grades, each with a regular cyclic orbit of size 3")

# the corner at p=3: F_3[C_3], with t-1 nilpotent of order exactly 3
p = 3
t = [[0, 1, 0], [0, 0, 1], [1, 0, 0]]
x = [[(t[i][j] - (i == j)) % p for j in range(3)] for i in range(3)]
mul = lambda A, B: [[sum(A[i][k] * B[k][j] for k in range(3)) % p for j in range(3)] for i in range(3)]
x2 = mul(x, x); x3 = mul(x2, x)
print("p=3 corner: (t-1)^2 nonzero:", any(any(r) for r in x2), " (t-1)^3 zero:", not any(any(r) for r in x3))
assert any(any(r) for r in x2) and not any(any(r) for r in x3)
