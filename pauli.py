"""Quantum permutations on 4 points: the Pauli change of basis.

Points are labeled by Z_2^2 = {0,a,b,c} = {0,1,2,3} with addition by xor.
Characters chi_s(x) = (-1)^{popcount(s & x)}. The map Psi_k sends
chi_{s_1} x ... x chi_{s_k} to lambda(s) w_{s_1} x ... x w_{s_k}, where
w_{s_1}...w_{s_k} = lambda(s) w_{s_1+...+s_k}. We work over F_p with
p = 1 modulo 4, so that i = sqrt(-1) lies in F_p.
"""

import random
from itertools import product
from math import comb
from positive import partitions, crossing
from cells import rank_mod_p


def setup(p):
    i = next(x for x in range(p) if x * x % p == p - 1)
    w = {0: (1, 0, 0, 1), 1: (1, 0, 0, p - 1), 2: (0, 1, 1, 0), 3: (0, p - i, i, 0)}
    return i, w


def mul(U, V, p):
    a, b, c, d = U
    x, y, z, t = V
    return ((a*x + b*z) % p, (a*y + b*t) % p, (c*x + d*z) % p, (c*y + d*t) % p)


def scalar(s, w, p):
    # lambda(s), from the product of the Pauli matrices
    M = (1, 0, 0, 1)
    for x in s:
        M = mul(M, w[x], p)
    t = 0
    for x in s:
        t ^= x
    W = w[t]
    j = next(r for r in range(4) if W[r])
    lam = M[j] * pow(W[j], p - 2, p) % p
    assert all((lam * W[r] - M[r]) % p == 0 for r in range(4))
    return lam


def chi(s, x):
    return -1 if bin(s & x).count("1") % 2 else 1


def xi_in_characters(w_part, p):
    # Coefficients of xi_pi in the character basis, by expanding point masses.
    k = len(w_part)
    inv4 = pow(4, p - 2, p)
    coeff = {}
    for x in product(range(4), repeat=k):
        if any(x[r] != x[w_part.index(w_part[r])] for r in range(k)):
            continue
        for s in product(range(4), repeat=k):
            c = 1
            for r in range(k):
                c *= chi(s[r], x[r])
            coeff[s] = (coeff.get(s, 0) + c * pow(inv4, k, p)) % p
    return {s: c for s, c in coeff.items() if c}


def predicted_characters(w_part, p):
    k, nb = len(w_part), len(set(w_part))
    val = pow(pow(4, p - 2, p), k - nb, p)
    out = {}
    for s in product(range(4), repeat=k):
        sums = {}
        for r in range(k):
            sums[w_part[r]] = sums.get(w_part[r], 0) ^ s[r]
        if all(v == 0 for v in sums.values()):
            out[s] = val
    return out


def tensor(s, w, p):
    # w_{s_1} x ... x w_{s_k} as a vector indexed by (row, column) pairs
    vec = {(): 1}
    for x in s:
        vec = {key + (r,): v * w[x][r] % p for key, v in vec.items() for r in range(4) if w[x][r]}
    return vec


def psi(char_coeffs, w, p):
    out = {}
    for s, c in char_coeffs.items():
        lam = scalar(s, w, p)
        for key, v in tensor(s, w, p).items():
            out[key] = (out.get(key, 0) + c * lam * v) % p
    return {key: v for key, v in out.items() if v}


def conjugate(vec, g, p):
    # Simultaneous conjugation M -> g M g^{-1} on every tensor factor.
    a, b, c, d = g
    det = (a*d - b*c) % p
    di = pow(det, p - 2, p)
    gi = (d*di % p, (-b)*di % p, (-c)*di % p, a*di % p)
    C = [[0]*4 for _ in range(4)]
    for r in range(4):
        E = [0]*4
        E[r] = 1
        M = mul(mul(g, tuple(E), p), gi, p)
        for t in range(4):
            C[t][r] = M[t]
    k = len(next(iter(vec))) if vec else 0
    for axis in range(k):
        new = {}
        for key, v in vec.items():
            for t in range(4):
                if C[t][key[axis]]:
                    nk = key[:axis] + (t,) + key[axis+1:]
                    new[nk] = (new.get(nk, 0) + C[t][key[axis]] * v) % p
        vec = {key: v for key, v in new.items() if v}
    return vec


def word_check(p, trials=200):
    # Lemma: image of a grade 1 word for the splitting by chi_a.
    i, w = setup(p)
    rng = random.Random(1)
    done = 0
    while done < trials:
        k = rng.randint(1, 7)
        letters = [rng.choice("0a+-") for _ in range(k)]
        stack = []
        for x in letters:
            if x in "+-":
                if stack and stack[-1] == x:
                    stack.pop()
                else:
                    stack.append(x)
        if stack:
            continue
        coeffs = {(): 1}
        for x in letters:
            if x == "0":
                terms = ((0, 1),)
            elif x == "a":
                terms = ((1, 1),)
            else:
                terms = ((2, 1), (3, 1 if x == "+" else p - 1))
            coeffs = {key + (s,): c * e % p for key, c in coeffs.items() for s, e in terms}
        image = psi(coeffs, w, p)
        # predicted tensor: 1, w_a, or w_b + i(-1)^j eps_j w_c at the j-th letter of type +,-
        factors, j = [], 0
        for x in letters:
            if x == "0":
                factors.append(w[0])
            elif x == "a":
                factors.append(w[1])
            else:
                j += 1
                sg = (1 if x == "+" else -1) * (-1) ** j
                factors.append(tuple((w[2][r] + sg * i * w[3][r]) % p for r in range(4)))
        pred = {(): 1}
        for M in factors:
            pred = {key + (r,): v * M[r] % p for key, v in pred.items() for r in range(4) if M[r]}
        pred = {key: v for key, v in pred.items() if v}
        neg = {key: (-v) % p for key, v in pred.items()}
        assert image == pred or image == neg, letters
        done += 1
    print(f"p={p}: {trials} random grade 1 words have the predicted image up to sign")


def basis_check(p, kmax):
    i, w = setup(p)
    rng = random.Random(2)
    for k in range(1, kmax + 1):
        nc = [x for x in partitions(k) if not crossing(x)]
        rows, keys = [], {}
        for x in nc:
            ch = xi_in_characters(x, p)
            assert ch == predicted_characters(x, p)
            v = psi(ch, w, p)
            for _ in range(3):
                g = tuple(rng.randrange(p) for _ in range(4))
                if (g[0]*g[3] - g[1]*g[2]) % p:
                    assert conjugate(v, g, p) == v
            rows.append(v)
            for key in v:
                keys.setdefault(key, len(keys))
        M = [[0]*len(keys) for _ in rows]
        for r, v in enumerate(rows):
            for key, c in v.items():
                M[r][keys[key]] = c
        rank = rank_mod_p(M, p)
        assert rank == len(nc) == comb(2*k, k) // (k+1)
        print(f"p={p}, k={k}: {len(nc)} noncrossing images, conjugation invariant, rank {rank}")


def invariant_dimension(p, k, gens=3):
    # Dimension of the simultaneous conjugation invariants, by brute force.
    i, w = setup(p)
    rng = random.Random(3)
    basis = list(product(range(4), repeat=k))
    index = {key: r for r, key in enumerate(basis)}
    rows = []
    for _ in range(gens):
        while True:
            g = tuple(rng.randrange(p) for _ in range(4))
            if (g[0]*g[3] - g[1]*g[2]) % p:
                break
        cols = [conjugate({key: 1}, g, p) for key in basis]
        for t, key_t in enumerate(basis):
            row = [0]*len(basis)
            for r, img in enumerate(cols):
                row[r] = img.get(key_t, 0)
            row[t] = (row[t] - 1) % p
            rows.append(row)
    return len(basis) - rank_mod_p(rows, p)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the checks are enabled.")
    for p in (5, 13):
        i, w = setup(p)
        for s in range(4):
            assert mul(w[s], w[s], p) == w[0]
        assert mul(w[2], w[3], p) == tuple(i * x % p for x in w[1])
        word_check(p)
        basis_check(p, 5)
    for k in range(1, 5):
        d = invariant_dimension(13, k)
        assert d == comb(2*k, k) // (k+1)
        print(f"p=13, k={k}: conjugation invariants in M_2^(x{k}) have dimension {d}")
