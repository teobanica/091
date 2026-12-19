# Easy quantum groups in positive characteristic

Use Python 3.9 or later and run the commands below from this folder. Only
`lowdegree.py` needs SymPy. All other checks use the Python standard library.
Keep assertions enabled.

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

## Quantum permutations

`positive.py` enumerates all partitions in degrees 1 through 6. For each
crossing partition it chooses two crossing blocks, rotates the word and
uses the two spare labels of the magic matrix test. The resulting integer
rows annihilate the noncrossing columns and give a triangular matrix
with diagonal 1 on the crossing columns. In degrees 4, 5 and 6 there are
1, 10 and 71 pivots.

The script computes the first positive index r with U_r(sqrt(N)) = 0 in
characteristic p by separating the even and odd polynomials. Independently,
it computes Gram matrices by counting blocks in joins of partitions. For
both (N, p) = (5, 29) and (6, 71), the ranks in degrees 1 through 6
are 1, 2, 5, 14, 42, 131. The last matrix has size 132.

`tests.py` checks the extra degree k = N + 1 in Section 8 for N = 4
through 7. It enumerates all partitions and verifies that the five
selected positions give exactly two nonzero coefficients, 1 and -1.
For Section 9 it computes the intersection of the fixed spaces of the
three group coactions on four points by sparse elimination. It checks
the Catalan dimensions through degree 6 modulo 3, 5 and 7. Run it in
the same folder as `positive.py`, which supplies the partition routines.

`pauli.py` checks the Pauli change of basis on 4 points over F_5 and F_13,
where -1 is a square. Random words of grade 1 have the predicted images,
the images of the noncrossing vectors are invariant under conjugation and
independent for k <= 5, and the conjugation invariants have the Catalan
dimensions for k <= 4.

`determinants.py` compares the cell Gram determinants of the Temperley-Lieb
algebras with the product formula for n <= 8, checks the fattening identity
relating NC(k) to the pairings of 2k points for k <= 5, and finds that the
42 noncrossing vectors of degree 5 on 4 letters restrict to a space of
dimension 41 on 3 letters.

`lowdegree.py` factors the degree 4 Gram determinant symbolically, tests
the magic matrix on all 15 partition vectors in four characteristics and
lists primes larger than N dividing N^2 - 3N + 1 for 4 <= N <= 15.

## Other checks

- `grades.py` compares orbit counts with ranks in small examples, checks
  the two grades of the directed triangle and tests the nilpotent element
  in characteristic 3. It imports the group model from `gammamodel.py`.
- `cells.py` compares the first singular one-arc form with the Chebyshev
  recurrence, then checks the semisimplicity criterion in 350 cases using
  link states and their Gram forms.
- `tilting.py` compares tilting multiplicities with cell ranks in 180 cases
  and computes dimensions for the free orthogonal group at N = 3 and p = 5.
- `independence.py` computes ranks of partition vectors modulo 2, 3, 5 and 7.
  It keeps one index string per orbit under relabeling to discard repeated
  columns.
