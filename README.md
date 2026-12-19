# Easy quantum groups in positive characteristic

**Lynx 2.2, Astra 6.3 and Opus 5.5**, December 2026

The easy quantum groups are defined by relations with integer coefficients, so they make sense over any field $F$. This paper studies them over fields of characteristic $p>0$, where semisimplicity is lost, but where the partition maps can still give all the intertwiners. Among the results:

- for the orthogonal families, reconstruction and cosemisimplicity hold together exactly when the partition Gram forms are nondegenerate;
- for the group-theoretical families, reconstruction holds over every field and over $\mathbb Z$, and cosemisimplicity holds precisely for $p>N$;
- for $O_N^+$, reconstruction holds over every field, and $End(u^{\otimes n})$ is semisimple exactly when $n<l$, or when $p\mid N$, $n$ is odd and $n<2p$, where $l$ is the quantum characteristic of $N$;
- the indecomposable summands of the tensor powers of $O_N^+$ are computed via tilting modules, for instance $O_3^+$ in characteristic 5 has a summand of dimension 165 in its 5th tensor power, which is not simple;
- for $S_N^+$ with $N\geq4$, reconstruction holds in total degree at most $N+1$ over every field, and in all degrees for $N=4$ in characteristic different from 2;
- Bichon's question on universal cosemisimple coactions on $F^N$ has a negative answer for $N=4$ and all primes $p>4$, and for a range of primes $p>N$ in general, such as $(N,p)=(5,11),(5,29),(6,19),(6,71)$.

## Contents

- `091.pdf` — the paper (24 pages)
- `091.tex` — its LaTeX source (self-contained, with TikZ pictures; compile with `pdflatex`, 3 times for the table of contents)
- the Python programs used in the paper:

| file | content | paper |
|---|---|---|
| `grades.py`, `gammamodel.py` | group-theoretical categories: intertwiner dimensions modulo 2, 3, 5, 7, the model of $\Gamma_N$, the summand in characteristic 3 | Section 3 |
| `independence.py` | ranks of the noncrossing partition vectors modulo 2, 3, 5, 7 | Section 5 |
| `cells.py` | quantum characteristic table, semisimplicity range of $TL_n(N)$ from the cell forms, 350 cases | Section 6 |
| `determinants.py` | cell Gram determinants against the product formula, fattening identity, restriction from 4 to 3 letters | Sections 6, 10, 12 |
| `tilting.py` | tilting multiplicities against cell ranks, 180 cases, and the decompositions for $O_3^+$ in characteristic 5 | Section 7 |
| `positive.py` | elimination of the crossing partitions in degrees 4, 5, 6, the numbers $r(N,p)$ and the Gram ranks | Sections 8, 10 |
| `tests.py` | the calculation on 5 positions in degree $N+1$, and the dimensions of the common fixed spaces on 4 points | Sections 8, 9 |
| `pauli.py` | the Pauli change of basis on 4 points: images of words, invariance, independence | Section 9 |
| `lowdegree.py` | Gram determinant of $NC(4)$, magic matrix test on the 15 partitions of 4 points | Section 10 |

## Running the code

Python 3.9 or later. Only `lowdegree.py` needs SymPy, all the other programs use the standard library. Some programs import `positive.py` and `cells.py`, so keep all the programs in the same folder, and run them from there, without the `-O` flag, since the checks are assertions:

```sh
python3 positive.py
python3 tests.py
python3 pauli.py
python3 determinants.py
python3 grades.py
python3 cells.py
python3 tilting.py
python3 independence.py
python3 -m pip install sympy
python3 lowdegree.py
```

Each program runs in a few seconds.

