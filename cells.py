# Semisimplicity of the Temperley-Lieb algebra TL_n(N) over F_p, which is End(u^{otimes n})
# for O_N^+ over F_p. Cellular criterion: semisimple iff all cell Gram forms are nondegenerate.

from functools import lru_cache


@lru_cache(None)
def link_states(n, t):
    # noncrossing partial matchings of n points with t defects, no arc enclosing a defect
    out = []
    def rec(i, stack, arcs, defects):
        if defects > t or len(stack) + t - defects > n - i: return
        if i == n:
            if not stack and defects == t: out.append((tuple(arcs), defects))
            return
        # open an arc
        rec(i + 1, stack + [i], arcs, defects)
        # close an arc
        if stack:
            j = stack[-1]
            rec(i + 1, stack[:-1], arcs + [(j, i)], defects)
        # defect (only if no open arc)
        if not stack:
            rec(i + 1, stack, arcs, defects + 1)
    rec(0, [], [], 0)
    return [a for a, d in out]

def gram_entry(x, y, n, delta, p):
    parent = list(range(n))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for (a, b) in x + y:
        parent[find(a)] = find(b)
    dx = {i for i in range(n)} - {i for a in x for i in a}
    dy = {i for i in range(n)} - {i for a in y for i in a}
    comps = {}
    for i in range(n): comps.setdefault(find(i), []).append(i)
    loops = 0
    for c in comps.values():
        ex = [i for i in c if i in dx]; ey = [i for i in c if i in dy]
        if not ex and not ey: loops += 1
        elif not (len(ex) == 1 and len(ey) == 1): return 0
    return pow(delta, loops, p)

def rank_mod_p(M, p):
    M = [row[:] for row in M]; r = 0
    rows, cols = len(M), len(M[0]) if M else 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i][c] % p), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [v * inv % p for v in M[r]]
        for i in range(rows):
            if i != r and M[i][c] % p:
                f = M[i][c]; M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        r += 1
    return r

def gram_matrix(L, n, delta, p):
    G = [[0] * len(L) for _ in L]
    for i, x in enumerate(L):
        for j in range(i + 1):
            G[i][j] = G[j][i] = gram_entry(x, L[j], n, delta, p)
    return G


def semisimple(n, N, p):
    delta = N % p
    for t in range(n - 2, -1, -2):
        L = link_states(n, t)
        G = gram_matrix(L, n, delta, p)
        if rank_mod_p(G, p) < len(L): return False
    return True

def one_arc_failure(N, p):
    # The first singular form on W(n,n-2). The bound includes p+1.
    for n in range(2, p + 2):
        L = link_states(n, n - 2)
        assert len(L) == n - 1
        if rank_mod_p(gram_matrix(L, n, N % p, p), p) < n - 1:
            return n
    raise AssertionError((N, p))

def predicted(N, p):
    # U_0=1, U_1=N, U_{j+1}=N U_j - U_{j-1} mod p; first n with U_{n-1}=0
    a, b, j = 1, N % p, 1
    while j <= p:
        if b % p == 0: return j + 1
        a, b, j = b, (N * b - a) % p, j + 1
    raise AssertionError((N, p))

def rule(n, N, p):
    # semisimplicity range of the paper: n < l, or N = 0 in F_p with n odd and n < 2p
    l = predicted(N, p)
    return n < l or (N % p == 0 and n % 2 == 1 and n < 2 * p)

if __name__ == "__main__":
    print("quantum characteristic l (least n with U_{n-1}(N)=0 mod p), one arc / recurrence")
    for N in range(2, 9):
        row = []
        for p in [2, 3, 5, 7, 11, 13]:
            actual = one_arc_failure(N, p)
            expected = predicted(N, p)
            assert actual == expected
            row.append("%s/%s" % (actual, expected))
        print("N=%d:" % N, "  ".join("p=%d:%s" % (p, s) for p, s in zip([2, 3, 5, 7, 11, 13], row)))
    bad = 0; tests = 0
    for N in range(2, 9):
        for p in [2, 3, 5, 7, 11]:
            for n in range(1, 11):
                tests += 1
                if semisimple(n, N, p) != rule(n, N, p): bad += 1
    print("semisimplicity range: %d cases, %d mismatches" % (tests, bad))
    assert bad == 0
