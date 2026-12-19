# Quantum permutations in degree 4 over F_p.
# (1) The Gram matrix of the partition vectors of NC(4), with entries N^{|pi v sigma|},
#     has determinant N^14 (N-1)^13 (N-2)^6 (N^2-3N+1).
# (2) A magic matrix with entries 2x2 idempotents over F_p fixes exactly the span of NC(4)
#     inside the span of P(4), so Fix(u^{otimes 4}) = span NC(4) for S_N^+, N >= 4.
# (3) The primes p > N dividing N^2-3N+1, for which S_N^+ is not cosemisimple.
import itertools
import sympy
from independence import nc_partitions
from cells import rank_mod_p

def all_partitions(n):
    def parts(s):
        if not s: yield []; return
        first, rest = s[0], s[1:]
        for p in parts(rest):
            yield [[first]] + p
            for i in range(len(p)):
                yield p[:i] + [[first] + p[i]] + p[i + 1:]
    return list(parts(list(range(n))))

def join_blocks(p, q, n):
    parent = list(range(n))
    def find(a):
        while parent[a] != a: a = parent[a]
        return a
    for b in p + q:
        for x in b[1:]:
            parent[find(x)] = find(b[0])
    return len({find(i) for i in range(n)})

N = sympy.symbols('N')
NC4 = nc_partitions(4)
G = sympy.Matrix([[N ** join_blocks(p, q, 4) for q in NC4] for p in NC4])
det = sympy.factor(G.det(method="domain-ge"))
assert det == N**14 * (N-1)**13 * (N-2)**6 * (N**2 - 3*N + 1)
print("NC(4) Gram determinant:", det)

def mat_mul(A, B, p):
    return [[sum(A[i][k] * B[k][j] for k in range(2)) % p for j in range(2)] for i in range(2)]

def model(p, N):
    I = [[1, 0], [0, 1]]; Z = [[0, 0], [0, 0]]
    P = [[1, 0], [0, 0]]; Q = [[1, 1], [0, 0]]
    comp = lambda X: [[(I[i][j] - X[i][j]) % p for j in range(2)] for i in range(2)]
    u = [[Z] * N for _ in range(N)]
    u[0][0], u[0][1], u[1][0], u[1][1] = P, comp(P), comp(P), P
    u[2][2], u[2][3], u[3][2], u[3][3] = Q, comp(Q), comp(Q), Q
    for i in range(4, N): u[i][i] = I
    return u

def fixed_combinations(p, N):
    u = model(p, N)
    P4 = all_partitions(4)
    idx = list(itertools.product(range(N), repeat=4))
    vec = {b: [1 if all(len({s[x] for x in blk}) == 1 for blk in b) else 0 for s in idx] for b in map(lambda q: tuple(map(tuple, q)), P4)}
    keys = list(vec)
    # equations: for each output string i and matrix entry (r,c): sum_j U_{ij} x_j - x_i delta = 0
    rows = []
    pos = {s: n for n, s in enumerate(idx)}
    # Only two possible input indices per nontrivial row of the model.
    support = [[j for j in range(N) if any(map(any, row[j]))] for row in u]
    for i in idx:
        R = [[-vec[k][pos[i]] * int(r == c) for k in keys]
             for r in range(2) for c in range(2)]
        for j in itertools.product(*(support[h] for h in i)):
            M = [[1, 0], [0, 1]]
            for a, b in zip(i, j):
                M = mat_mul(M, u[a][b], p)
            for s, k in enumerate(keys):
                if vec[k][pos[j]]:
                    for r in range(2):
                        for c in range(2):
                            R[2*r+c][s] += M[r][c]
        rows.extend(R)
    rk = rank_mod_p(rows, p)
    return len(keys) - rk, len(keys)

for p in [2, 3, 5, 7]:
    f, tot = fixed_combinations(p, 4)
    assert (f, tot) == (14, 15)
    print("N=4, p=%d: fixed combinations of the %d vectors of P(4): dimension %d" % (p, tot, f))

print("pairs (N,p) with p > N and p | N^2-3N+1:")
for n in range(4, 16):
    print(" N=%d:" % n, [q for q in sympy.primefactors(n * n - 3 * n + 1) if q > n])
