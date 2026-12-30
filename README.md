# Explicit Polylogarithmic-Seed Pseudorandom Generators for Joint Laws of Unrestricted Polynomial Thresholds and for Real Polynomial Phases on the Boolean Cube

Qian Peng and Peiwei Wu · December 27, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript source](main.tex) · [Reference evaluators](verify.py) · [Citation](CITATION.cff)

[Published joint-threshold paper and Lean 4 formalization, v2.0.1](https://doi.org/10.5281/zenodo.25749113) · [All published versions (Concept DOI)](https://doi.org/10.5281/zenodo.25692290) · [GitHub Releases](https://github.com/zxcipo753/polylogarithmic-seed-prg-all-degree-boolean-ptfs/releases)

This revision (v2.0.3, original release date December 27, 2026) preserves all eleven numbered results, exact seed formulas, and proof specifications while improving exposition, motivation, and literature comparisons for Section 1, Section 2, Section 6, and Section 11. Relative to v2.0.1 it also includes the two seed-shortening refinements (Section 9.1), the arbitrary-table seed-length benchmarks (Section 9.2), and the matching tail upper bound following Proposition 11.

The verified companion Lean 4 archive `PTF-lean4-e2e-v201.tar.gz` (SHA-256 `20a6810863165f6a9a38d9dfe4214f9fcb8eb5f0f2f8a36e097f317d90d9aae5`, available on [Zenodo 25749113](https://doi.org/10.5281/zenodo.25749113) and the [GitHub Release assets](https://github.com/zxcipo753/polylogarithmic-seed-prg-all-degree-boolean-ptfs/releases/tag/v2.0.1)) proves all eleven numbered mathematical results carried over in this revision. See `SCOPE.md` inside that archive for the statement correspondence and `WORK.md` for the charge assigned to each operation. The analytic refinements in Sections 9.1 and 9.2 and the upper bound following Proposition 11 are analytic arguments outside the Lean archive.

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

### Benchmarks with arbitrary output tables

Write $N_j$ for the number of squarefree monomials of degree at most $d$ on $j$ signs, including the constant. If the evaluator can store an arbitrary table of outputs, the optimal orders are $\Theta(\min\{n,k+a+\log_2 N_n\})$ for joint labels at $a\ge2$ and $\Theta(\min\{m,p+\log_2 N_m\})$ for phases at $p\ge1$. These comparisons in Section 9.2 leave open the cost of efficient evaluation.

## What changes with the base generator

Put $u=a+h(k)+5$ and $T=p+H+1$. Starting the recursion at degree one with the [Fourier-shape generator of Gopalan, Kane and Meka](https://doi.org/10.1137/16M1062132) gives alternative seed lengths

$$
O_d\big(T(H+1)^{d-1}\log^2(2+T)\big)
\quad\text{and}\quad
O_d\big(\log(n+1)+ku^d\log^2(2+ku)\big)
$$

for phases and thresholds, respectively. The original bound remains useful when the extra logarithms are large. The code below uses only the elementary field construction. It does not implement the external Fourier-shape generator.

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
OMP_NUM_THREADS=1 python3 -B -W error verify.py
shasum -a 256 -c SHA256SUMS.txt
~~~

The verifier checks exact finite cases using integers and rational arithmetic. It tests field arithmetic and seed mixing, all 64 conditional mask pairs of a small spectral example, strict integer margins, all 256 events on three labels at period nine, 48 decision-tree comparisons, adaptive overwrites, Gaussian pairings and the shared-mask example. These finite checks run independently of the Lean proofs.

The full-precision uncapped linear evaluation produces 32,768 signs. The cubic recursion replay uses deliberately reduced precision for 3,981 calls to check the seed splits. The large examples below compute lengths at full precision with $k=3$ and $a=10$. They do not allocate the outputs.

| Degree | Input dimension | Seed bits |
| ---: | ---: | ---: |
| 3 | $2^{40}$ | 270,792,982,528 |
| 4 | $2^{52}$ | 714,908,698,935,296 |
| 6 | $2^{72}$ | 1,155,056,622,972,096,217,088 |

The original cubic traversal test reduces precision to force a split. The threshold hash cutoff is a separate limitation. No test reaches the automatic hash branch. The script checks the signed map directly with a small bucket count.

## A shorter elementary schedule

The second argument in Section 9.1 changes the shift precision and mask precision while retaining the same field and seed-splitting routines. The following complete example runs from this directory. It uses the improved precision at every node. The default functions in verify.py continue to implement the numbered theorems.

~~~python
from verify import phase_bits, w

def tighter_table(d, m, p):
    H = (m - 1).bit_length()
    R = [[0] * (H + 1) for _ in range(d + 1)]
    dims = [[0] * (H + 1) for _ in range(d + 1)]
    for e in range(1, d + 1):
        b = (1 << (d - e)) * (p + 2 * H + 7) - H - 3
        R[e][0] = 1
        for j in range(1, H + 1):
            dims[e][j] = w(b + j)
            R[e][j] = min(1 << j, R[e][j-1] +
                          2 * (dims[e][j] + R[e-1][j-1]))
    return R, dims

def tighter_phase(d, m, p, seed):
    assert min(d, m, p) >= 1
    R, dims = tighter_table(d, m, p)
    r = min(m, R[d][-1])
    assert 0 <= seed < 1 << r
    if r == m:
        return seed
    return phase_bits(seed, d, (m-1).bit_length(), R, dims) % (1 << m)

assert tighter_table(3, 1 << 40, 767)[0][3][-1] == 107339776
assert tighter_table(3, 1 << 17, 1)[0][3][-1] == 120448

from hashlib import sha256
seed = 1337 | (2 << 65536) | (3 << 65600) | (17 << 65664) | (91 << 93056)
word = tighter_phase(3, 1 << 17, 1, seed)
digest = sha256(word.to_bytes(1 << 14, "little")).hexdigest()
assert digest == "5055211347a3c95636e0d67da7e56839348cba3e979f4aabcd765eae6c3952f5"
~~~

The dimension $2^{40}$ example only constructs a length table. The smaller example evaluates one fixed seed. Its digest tests packing, recursive calls and masking. The distributional guarantee follows from the proof for a uniform seed. For joint thresholds the same schedule applies at the bucket dimension and the phase precision in Equation (8), keeping the signed prefix and the final cap as in Equation (19).

## Formalization and work

The counted evaluator includes construction, word operations, seed reads, copying, every child invocation and the evaluation of each row of the projection. For fixed degree, the polynomial clockPoly d bounds the total on every seed. These are charges in a specified work model. They do not predict hardware instruction counts or elapsed time. The proof of Lemma 3 uses a finite operator iteration. The proof of Lemma 10 switches individual buckets and then uses a common Gaussian product.

Extract `PTF-lean4-e2e-v201.tar.gz` in an empty directory. The bundled validator reads the stored proof stream, inventory, and two sets of historical kernel reports without replaying the kernel; its source-digest check expects `PAPER` to point to the [v2.0.1 source directory](https://github.com/zxcipo753/polylogarithmic-seed-prg-all-degree-boolean-ptfs/tree/v2.0.1) containing `main.tex`, `verify.py`, and `README.md`. From the extracted directory, run

~~~sh
shasum -a 256 -c SHA256SUMS
OMP_NUM_THREADS=1 python3 -B -W error validate.py "$PAPER"
~~~

## Building the manuscript

The bibliography is embedded in the source. To rebuild with Tectonic, run the following command after checking the supplied files.

~~~sh
tectonic main.tex
~~~

`SHA256SUMS.txt` covers the five tracked files (`CITATION.cff`, `README.md`, `main.pdf`, `main.tex`, and `verify.py`); the digest of the companion Lean 4 archive `PTF-lean4-e2e-v201.tar.gz` is listed above and checked internally by its own `SHA256SUMS` file. A rebuilt PDF can have a different timestamp and digest.
