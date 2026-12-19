# Indecomposable summands of u^{otimes n} for O_N^+ over F_p, via tilting modules of SL_q(2).
# The quantum characteristic l is the least n with U_{n-1}(N) = 0 in F_p. Mixed base:
# p0 = 1, p1 = l, p_i = l p^{i-1}. The Weyl factors of T(v-1) are the Delta(w-1), w in supp(v).
# Check: the multiplicity of T(m) in V^{otimes n} equals the rank of the cell Gram form of
# TL_n(N) over F_p on link states with m defects (simple modules of the cellular algebra).
from math import comb
from cells import link_states, gram_matrix, rank_mod_p, predicted

def mixed_digits(v, l, p):
    bases = [1, l]
    while bases[-1] * p <= v: bases.append(bases[-1] * p)
    while bases[-1] > v and len(bases) > 1: bases.pop()
    digits = []
    for b in reversed(bases):
        digits.append(v // b); v %= b
    return list(reversed(digits)), bases

def support(v, l, p):
    d, b = mixed_digits(v, l, p)
    top = len(d) - 1
    out = {d[top] * b[top]}
    for i in range(top - 1, -1, -1):
        if d[i]:
            out = {x + s * d[i] * b[i] for x in out for s in (1, -1)}
    return sorted(out)

def ballot(n, m):
    if (n - m) % 2 or m < 0 or m > n: return 0
    j = (n - m) // 2
    return comb(n, j) - (comb(n, j - 1) if j else 0)

def tilting_multiplicities(n, l, p):
    c = {m: ballot(n, m) for m in range(n + 1)}
    t = {}
    for m in range(n, -1, -1):
        if c[m] > 0:
            t[m] = c[m]
            for w in support(m + 1, l, p):
                c[w - 1] -= t[m]
    assert all(v == 0 for v in c.values())
    return t

def U(m, N):
    a, b = 0, 1
    for _ in range(m): a, b = b, N * b - a
    return b if m >= 0 else 0

def cell_ranks(n, N, p):
    out = {}
    for m in range(n % 2, n + 1, 2):
        L = link_states(n, m)
        G = gram_matrix(L, n, N % p, p)
        out[m] = rank_mod_p(G, p)
    return out

if __name__ == "__main__":
    bad = 0; tests = 0
    for N in range(2, 7):
        for p in [2, 3, 5, 7]:
            l = predicted(N, p)
            for n in range(1, 10):
                t = tilting_multiplicities(n, l, p)
                r = cell_ranks(n, N, p)
                tests += 1
                if {m: v for m, v in r.items() if v} != t: bad += 1
    print("tilting multiplicities versus cell ranks: %d cases, %d mismatches" % (tests, bad))
    assert bad == 0
    N, p = 3, 5
    l = predicted(N, p)
    print("O_3^+ over F_5, quantum characteristic", l)
    for n in range(1, 9):
        t = tilting_multiplicities(n, l, p)
        dims = {m: sum(U(w - 1, N) for w in support(m + 1, l, p)) for m in t}
        tot = sum(t[m] * dims[m] for m in t)
        assert tot == N ** n
        print(" n=%d:" % n, " + ".join("%d T(%d)[dim %d]" % (t[m], m, dims[m]) for m in sorted(t, reverse=True)),
              " total", tot, "=", N ** n)
