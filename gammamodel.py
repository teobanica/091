# Exact model of Gamma_N = W_N/R for R = W''(W')^3, used by grades.py.
# Model of Gamma_N = W_N/R: an element w is encoded by (endpoint, chain), where the
# endpoint is the image of w in Z_2^N and the chain is the 1-chain mod 3 of the path
# of w in the quotient graph W'\T of the Bass-Serre tree T. Two words are equal in
# Gamma_N iff they have the same endpoint and the same chain (H_1 of a graph = cycles).

def letter(state, i, N):
    eps, ch = state
    ch = list(ch)
    g = eps
    e1 = g * N + i                  # edge [g, i]
    g2 = g ^ (1 << i)
    e2 = g2 * N + i                 # edge [g + e_i, i], traversed backwards
    ch[e1] = (ch[e1] + 1) % 3
    ch[e2] = (ch[e2] - 1) % 3
    return (g2, tuple(ch))

def word(w, N):
    s = (0, tuple([0] * (N * (1 << N))))
    for i in w:
        s = letter(s, i, N)
    return s

def group(N):
    start = word([], N)
    seen = {start}; todo = [start]
    while todo:
        s = todo.pop()
        for i in range(N):
            t = letter(s, i, N)
            if t not in seen:
                seen.add(t); todo.append(t)
    return seen

