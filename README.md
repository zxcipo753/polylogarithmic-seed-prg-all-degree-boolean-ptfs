# Explicit Polylogarithmic-Seed Pseudorandom Generators for Joint Laws of Unrestricted Polynomial Thresholds and for Real Polynomial Phases on the Boolean Cube

Qian Peng and Peiwei Wu · December 27, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Reference evaluators and checks](verify.py) · [Citation](CITATION.cff)

This directory stages **v2.0.1**. The [published joint-threshold manuscript](https://doi.org/10.5281/zenodo.25693382) is v2.0.0. The top-level DOI in the citation file identifies the original deposit. No version DOI has been assigned here for v2.0.1.

The separate release asset `PTF-lean4-e2e-v201.tar.gz` contains Lean 4 proofs of all eleven numbered results. Start with `SCOPE.md` for the theorem correspondence and `WORK.md` for the cost of evaluating a seed. For each fixed degree, `clockPoly d` bounds construction and evaluation under explicit charges for word operations, loops and arrays. The bound does not count hardware instructions. The proof of Lemma 10 uses finite bucket switches and a common Gaussian product. The manuscript gives a covariance interpolation proof.

## What the generators preserve

Let $d\ge1$ be fixed, let $U_n$ be uniform on the sign cube, and put $h(k)=\lceil\log_2(k+1)\rceil$. Both algorithms use a uniform binary seed. Their input consists of integer parameters and the seed. They do not read polynomial coefficients, thresholds, or the event to be tested.

**Joint thresholds, Theorem 1.** For $k$ arbitrary real polynomials of degree at most $d$, the vector of labels $S(x)=(\mathbf{1}[P_j(x)\ge0])_{j=1}^k$ has total variation error at most $2^{-a}$ under the generator compared with $S(U_n)$. This covers every Boolean function of the labels. In particular, the probability of any intersection changes by at most $2^{-a}$. To distinguish positive, negative and zero values, use the generator for $2k$ gates and read both $P_j$ and $-P_j$.

The seed length is at most $n$ and is

$$
O_d\big(\log(n+1)+k(a+h(k)+1)^{d+1}\big).
$$

Equation (19) gives the exact size. The dimension term is additive for the whole tuple. The same signed hash is used for all gates, and the guarantee averages over the random hash and the bucket seed. The proof controls the effect of conditioning on a common decision tree before it applies the smooth comparison.

**Real polynomial phases, Theorem 2.** The second generator approximates the complex expectation of $e^{iP}$ to absolute error $2^{-p}$ for every real polynomial $P$ of degree at most $d$ on $m$ signs. With $H=\lceil\log_2 m\rceil$, it uses at most $m$ bits and $O_d((p+H+1)(H+1)^d)$ bits. Equation (6) gives the recurrence. The proof uses two independent lower-degree masks. Proposition 11 shows how a shared mask can fail even when its two conditional marginals are uniform.

For a requested error $0<\varepsilon<1$, choose $a$ or $p$ equal to $\lceil\log_2(1/\varepsilon)\rceil$ for the respective theorem.

## Using the reference implementation

Python 3.8 or later suffices. The program uses only the standard library. All parameters are positive integers. For a seed length $r$, the seed is an integer from $0$ through $2^r-1$, with leading zeros implicit. The first coordinate is the low bit of the returned integer. A zero bit represents $+1$ and a one bit represents $-1$.

~~~python
from verify import plan, generate, phase_length, generate_phase

# A deterministic example of the packing convention.
r = plan(3, 5, 2, 10)[0]
assert r == 5
x = generate(3, 5, 2, 10, 0b01001)
assert [1 - 2*((x >> i) & 1) for i in range(5)] == [-1, 1, 1, -1, 1]

# Separate lengths for the two guarantees on 32,768 signs.
assert plan(1, 32768, 1, 1)[0] == 24576
assert phase_length(1, 32768, 1) == 10240
assert generate_phase(1, 32768, 1, 0) == 0
~~~

For joint thresholds, `plan(d, n, k, a)` returns the seed length, hash prefix length, bucket count, recursive length table and field dimensions. Pass the same parameters and the seed to `generate(d, n, k, a, seed)`. For phases, call `phase_length(d, m, p)` and `generate_phase(d, m, p, seed)`. The examples use fixed seeds to check reproducibility. The theorems concern uniform seeds.

## Reproducing the checks

Run from the directory containing these files with assertions enabled.

~~~sh
OMP_NUM_THREADS=1 python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS.txt
~~~

The verifier checks exact finite cases using integers and rational arithmetic. It tests field arithmetic and seed mixing, all 64 conditional mask pairs of a small spectral example, strict integer margins, all 256 events on three labels at period nine, 48 decision-tree comparisons, adaptive overwrites, Gaussian pairings and the shared-mask example. These finite checks run independently of the Lean proofs.

The full-precision uncapped linear evaluation produces 32,768 signs. The cubic recursion replay uses deliberately reduced precision for 3,981 calls to check the seed splits. The large examples below compute lengths at full precision with $k=3$ and $a=10$. They do not allocate the outputs.

| Degree | Input dimension | Seed bits |
| ---: | ---: | ---: |
| 3 | $2^{40}$ | 270,792,982,528 |
| 4 | $2^{52}$ | 714,908,698,935,296 |
| 6 | $2^{72}$ | 1,155,056,622,972,096,217,088 |

The explicit constants in the compression cutoff are large. No full-size compressed cubic output was generated. The checks do not establish optimal seed length.

## Building the manuscript

The bibliography is embedded in the source. To rebuild with Tectonic, run the following command after checking the supplied files.

~~~sh
tectonic main.tex
~~~

`SHA256SUMS.txt` covers the other five release files in this directory, namely `main.tex`, `main.pdf`, `verify.py`, `README.md` and `CITATION.cff`. The deposit metadata `.zenodo.json` is excluded. The separate Lean archive has its own `SHA256SUMS` inside. A rebuild can change the PDF timestamp and its checksum.
