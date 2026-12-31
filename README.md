# Explicit Polylogarithmic-Seed Pseudorandom Generators for Joint Laws of Unrestricted Polynomial Thresholds and for Real Polynomial Phases on the Boolean Cube

Qian Peng and Peiwei Wu · December 27, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript source](main.tex) · [Reference evaluators](verify.py) · [Citation](CITATION.cff)

[All published versions](https://doi.org/10.5281/zenodo.25692290) · [Previous manuscript (v2.0.4)](https://doi.org/10.5281/zenodo.25816527) · [GitHub releases](https://github.com/zxcipo753/polylogarithmic-seed-prg-all-degree-boolean-ptfs/releases)

The v2.0.5 companion archive `PTF-lean4-e2e-v205.tar.gz` pairs the eleven numbered results with their Lean 4 statements. The eleven numbered statements and references are byte-identical to v2.0.4, while v2.0.5 refines exposition and synchronizes source line ranges and manuscript checksums. The archive describes the cost of planning and running each generator and includes an offline check of the source and proof records.

Archive SHA-256 is `27c13128c75bd89c32d4199922e4b9e7d41025158d97a470754b09dab358cf23`.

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

The two main theorems use the same generator for every admissible test at fixed integer parameters. In the abstract word machine, `clockPoly d` bounds planning plus one execution on every seed. The bill includes the shift, field products, all four child calls at each split, packed storage, the signed projection and input and output. The proofs give no timing bound for compiled Lean or Python code.

The proof of Lemma 3 uses finite operator iteration. The proof of Lemma 10 switches individual buckets and uses one product of independent standard normals for both comparisons. The formalization excludes the alternative seed bounds in Section 9.1, the benchmarks in Section 9.2 and the upper bound after Proposition 11.

Check the archive digest above before extraction. Run these commands in a directory containing the archive and this manuscript's source, with no existing PTF directory.

~~~sh
shasum -a 256 PTF-lean4-e2e-v205.tar.gz
tar -xzf PTF-lean4-e2e-v205.tar.gz
(
  cd PTF
  shasum -a 256 -c SHA256SUMS
  python3 -IB -W error report.py ../main.tex --show
)
~~~

Inside the archive, `SCOPE.md` maps each result to its proof, and `COST.md` describes the operation counts. The report checks the two archived kernel runs and the exported declarations. It accepts the exact v2.0.3, v2.0.4, and v2.0.5 TeX files. Without an argument it looks for `../upstream/main.tex` and otherwise checks the bundle alone. This offline check does not rerun a proof kernel.

## Building the manuscript

The bibliography is embedded in the source. With the same cached resources and Tectonic installation, rebuild from this directory using

~~~sh
SOURCE_DATE_EPOCH=0 tectonic --only-cached -Z deterministic-mode main.tex
shasum -a 256 -c SHA256SUMS.txt
~~~

The five checksums cover the citation file, this README, the PDF, its source and the finite verifier. The archive digest appears separately above.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, formulated the algorithmic framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.
