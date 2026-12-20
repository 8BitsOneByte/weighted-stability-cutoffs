# Two sharp cutoffs for weighted Jacobi–Stirling stability

[Read the manuscript](weighted-cutoffs.pdf) · [LaTeX source](weighted.tex)

For the exponential polynomial displayed in [Xie, Conjecture 6.4](https://doi.org/10.5281/zenodo.24698277), Theorem 1 proves real stability exactly for orders one through four. Proposition 2 on page 2 gives a short rational counterexample. Proposition 4 gives the entire exceptional interval at order five. Theorem 7 proves a linear lower bound for the number of distinct conjugate pairs at one explicit parameter per order. The trivariate binomial formulation mentioned there is separate from our explicitly defined bivariate reweighting. The fixed-length question is studied elsewhere.

## Reproducing the computations

The primary verification requires only the Python standard library. No floating-point root counts enter the proof.

```sh
python -B obstruction.py
python -B discriminant.py
python -B many.py
```

The first check uses the differential recurrence, exact evaluations at orders 5 to 63, and rational polynomial enclosures for all larger orders. The second reconstructs discriminants by integer determinants and Newton interpolation, then certifies signs and real zero counts. The third checks the numerical inequalities and sample identities in the complex-analytic proof.

[Derivative bounds](runs/obstruction1.txt) · [Discriminants](runs/disc1.txt) · [Constants](runs/many2.txt)

The independent calculation was tested with SymPy 1.14.0. It starts with the multichain recurrence and uses symbolic discriminants and rational intervals. It compares exact derivative data and uses a second interpolation to check the large-order estimate. Leave the supplied record in place.

```sh
python -B independent.py
```

[Independent record](runs/independent1.txt)

## Positive weights and the binomial cutoff

Theorem 9 gives a necessary inequality on every interval of positive column weights. Corollary 10 treats the bivariate polynomial with weights equal to the ordinary binomial coefficients. Its last stable order is nine. The first interval of failure is at order ten. These are additional results for a specified normalization.

The Python standard library suffices for the following two commands. They take several minutes, mainly for the Sylvester determinants.

```sh
python -B binomial.py
python -B bin_first.py
```

The same checks are also available with an integer pseudo-division algorithm for the resultants. The second command below is a further independent calculation using SymPy 1.14.0 and python-flint 0.9.0. It uses the signatures of symmetric matrices to count the real zeros of the sections. Keep the supplied transcripts in place. The first nine positive cases are checked against the digests in the reference transcript. The order-ten digest should agree in both outputs.

```sh
python -B bin_quick.py
python -B bin_matrix.py
```

[Orders 1 to 23](runs/binomial2.txt) · [First failure](runs/binfirst1.txt) · [Pseudo-division](runs/binquick1.txt) · [Independent reconstruction](runs/bin-matrix1.txt)

## Integrity and typesetting

The file `SHA256SUMS` lists the SHA-256 digest of every other file as distributed. Check it before generating new outputs. On systems with GNU coreutils run `sha256sum -c SHA256SUMS`. Work in the extracted directory. All commands use Python 3 with assertions enabled. The recorded runs used Python 3.13.7. Timings and parallel completion order can vary.

For a new PDF, create an empty build directory and run the two passes below. The supplied PDF is in the top directory.

```sh
mkdir build
pdflatex -interaction=nonstopmode -halt-on-error -no-shell-escape -output-directory=build weighted.tex
pdflatex -interaction=nonstopmode -halt-on-error -no-shell-escape -output-directory=build weighted.tex
```
