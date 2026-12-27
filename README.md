# Explicit Polylogarithmic-Seed Pseudorandom Generators for Real Polynomial Phases and Unrestricted Polynomial Threshold Functions on the Boolean Cube

Qian Peng and Peiwei Wu · December 27, 2026  
Corresponding author: [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Python implementation](verify.py) · [Citation](CITATION.cff)

## Results

Fix an integer $d\ge1$ and a tolerance $0<\varepsilon<1$. Set $h=\lceil\log_2 n\rceil$ for $n\ge2$ and $a=\lceil\log_2(1/\varepsilon)\rceil$. For $n=1$ the evaluators use one uniform bit and set $h=1$.

| Test on the uniform Boolean cube, with $\deg P\le d$ | Seed length at most | Exact length in the paper |
| --- | --- | --- |
| Theorem 1, real polynomial phase $e^{iP}$ | $\min\{n,O_d(h^d(h+a))\}$ | Equation (8) with $p=a$ |
| Theorem 2, unrestricted real polynomial threshold $\operatorname{sgn} P$ | $\min\{n,O_d(h+a^{d+1})\}$ | Equation (15) |

Each generator uses a uniform binary seed and runs in polynomial time in $n+a$ for fixed $d$. The error in expectation is at most $2^{-a}$, in complex modulus for phases. Either convention at a threshold tie gives acceptance probability error at most $2^{-a-1}$. No polynomial, bound on its coefficients, or margin is supplied to the generator.

The threshold bound is $O(h+a^3)$ for quadratics and $O(h+a^4)$ for cubics. The [earlier quadratic paper](https://doi.org/10.5281/zenodo.25690605) gives $O(h+a^{10})$ for quadratic thresholds. The additive logarithmic dimension cost here applies to thresholds. Achieving $O_d(h+a)$ for unrestricted thresholds in every fixed degree remains open.

## Running the checks

Use Python 3.8 or later with assertions enabled. The program uses only the standard library and requires no external inputs.

~~~sh
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The last line should be `PASS`. The checks include exact finite-field and rational computations, symbolic parameter inequalities, and numerical tests of complex matrices and Fourier inversion. Appendix B describes which parts use tolerances. The estimates for arbitrary polynomials, dimensions, and seed averages are proved analytically.

## Evaluating a seed

Run the following example in this directory. The seed is a nonnegative integer less than $2^r$. Seed position zero and output position zero are the least significant bits. The two convenience functions return tuples of signs. To get bits, use the packed output of the corresponding evaluator.

~~~python
from fractions import Fraction
from verify import Phase, Threshold, generate, phase_generate, seed_length

eps = Fraction(1, 4)
assert generate(4, 3, eps, 5) == (1, -1, 1, -1)
assert phase_generate(4, 3, eps, 5) == (1, -1, 1, -1)
assert Threshold(4, 3, 2).bits(5) == 5

n, d, a = 1 << 24, 3, 2
phase = Phase(n, d, a)
threshold = Threshold(n, d, a)
assert phase.length == 3_384_976
assert threshold.length == seed_length(n, d, eps) == 15_998_140
assert threshold.inner.p == a + 8*d*24 == 578
~~~

Use an exact fraction for a decimal tolerance. For example, `Fraction('0.49999999999999999')` gives $a=2$, while the corresponding binary float rounds to $1/2$ and gives $a=1$. The constructors accept positive integer precision parameters directly.

Small cubes use the identity whenever the seed length reaches the output length. The tests also compute prescribed compressed outputs in degrees 1, 2 and 3. At the actual signed-hash cutoff the program checks lengths only. The smallest such cutoff is $2^{10400}$, so the hash implementation is tested separately on smaller instances. Ordinary memory and recursion limits apply to the reference implementation.

## Building and checking the files

The bibliography is included in the source. With pdfLaTeX and the standard AMS, Latin Modern, geometry, microtype and hyperref packages installed, run the following from a clean copy.

~~~sh
pdflatex -halt-on-error -interaction=nonstopmode main.tex
pdflatex -halt-on-error -interaction=nonstopmode main.tex
pdflatex -halt-on-error -interaction=nonstopmode main.tex
~~~

To check the original files before rebuilding, run `shasum -a 256 -c SHA256SUMS.txt`. A local rebuild may change PDF metadata and the resulting checksum.
