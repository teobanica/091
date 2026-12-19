"""Checks for the extra degree in Section 8 and the three tests in Section 9."""

from itertools import product
from math import comb
from positive import partitions, crossing, refines


def multiply(U, V):
    a, b, c, d = U
    x, y, z, t = V
    return (a*x + b*z, a*y + b*t, c*x + d*z, c*y + d*t)


def boundary(k):
    # The five distinguished outputs have labels 0,2,0,2,3.
    # In a cyclic rotation their four possible active rows are unchanged.
    P, P1 = (1,0,0,0), (0,0,0,1)
    Q, Q1 = (1,1,0,0), (0,-1,0,1)
    choices = ((P,P1), (Q,Q1), (Q1,Q))
    inputs = []
    for bits in product(range(2), repeat=5):
        M = (1,0,0,1)
        for i, b in zip((0,1,0,1,2), bits):
            M = multiply(M, choices[i][b])
        row = tuple(a+b for a,b in zip((0,2,0,2,2), bits)) + tuple(range(4,k-1))
        if M[1]:
            inputs.append((row, M[1]))
    defects = {}
    for w in partitions(k):
        a = sum(v for row, v in inputs if refines(w, row))
        if a:
            assert crossing(w)
            defects[w] = a
    extra = tuple(range(3,k-2))
    assert defects == {(0,1,0,1,2)+extra: 1, (0,1,0,2,1)+extra: -1}
    print(f"N={k-1}, k={k}: two opposite unit coefficients over Z")


def grade_trivial(signs):
    stack = []
    for sign in signs:
        if stack and stack[-1] == sign:
            stack.pop()
        else:
            stack.append(sign)
    return not stack


def equations(k):
    # Coordinates are words in 0,a,b,c. The switch from b,c to b+c,b-c
    # is its own inverse up to 2. Denominators are omitted for odd primes.
    for a,b,c in ((1,2,3), (2,3,1), (3,1,2)):
        for w in product(range(4), repeat=k):
            signs = tuple(1 if i == b else -1 for i in w if i in (b,c))
            if grade_trivial(signs):
                assert sum((-1)**j*s for j,s in enumerate(signs)) == 0
                continue
            row = {0: 1}
            for letter in w:
                terms = ((letter,1),) if letter in (0,a) else ((b,1),(c,1 if letter == b else -1))
                row = {4*i+j: x*y for i,x in row.items() for j,y in terms}
            yield row


def common_dimension(k, p):
    pivots = {}
    for row in equations(k):
        while row:
            j = min(row)
            c = row[j] % p
            if j not in pivots:
                inv = pow(c, -1, p)
                pivots[j] = {i: x*inv % p for i,x in row.items()}
                break
            for i, v in pivots[j].items():
                a = (row.get(i, 0) - c*v) % p
                if a:
                    row[i] = a
                else:
                    row.pop(i, None)
    return 4**k - len(pivots)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the checks are enabled.")
    for k in range(5,9):
        boundary(k)
    for k in range(1,7):
        dims = [common_dimension(k,p) for p in (3,5,7)]
        assert dims == [comb(2*k,k)//(k+1)]*3
        print(f"N=4, k={k}: common fixed dimensions mod 3, 5, 7: {dims}")
