#!/usr/bin/env python3
"""Exact finite checks and reference evaluators for the accompanying paper.

All computations use integers and fractions. No files, packages, network,
floating point or external sources of randomness are required. The manuscript proves the universal error and seed bounds.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Verification requires assertions enabled")


def w(x):
    return 1 << (max(1, x) - 1).bit_length()


def cut(x, width):
    return x & ((1 << width) - 1), x >> width


def sign(x):
    return 1 - 2 * (x & 1)


def walsh(a, x):
    return sign(bin(a & x).count("1"))


def cube(n):
    return product((1, -1), repeat=n)


# Binary tower. The distinguished trace-one c is always the highest basis bit.
@lru_cache(maxsize=32768)
def mul(x, y, r):
    if not x or not y:
        return 0
    if x == 1 or y == 1:
        return y if x == 1 else x
    q = r // 2
    assert q > 0
    a, b = cut(x, q)
    c, e = cut(y, q)
    ac, be = mul(a, c, q), mul(b, e, q)
    low = ac ^ mul(be, 1 << (q - 1), q)
    high = mul(a ^ b, c ^ e, q) ^ ac
    return low | (high << q)


def poly(coeff, x, r):
    s = 0
    for a in reversed(coeff):
        s = mul(s, x, r) ^ a
    return s


def bias(seed, v, r):
    alpha, beta = cut(seed, r)
    assert 0 <= beta < (1 << r)
    # beta starts as beta*alpha^0, including for alpha=0.
    bits = 0
    for i in range(v):
        bits |= (beta & 1) << i
        beta = mul(beta, alpha, r)
    return bits


def hashed(n, log_m, d, seed, buckets):
    r = w(n.bit_length())
    assert log_m <= r
    coeff = []
    for _ in range(2 + 4*d):
        c, seed = cut(seed, r)
        coeff.append(c)
    assert seed == 0
    result = 0
    for i in range(n):
        label = poly(coeff[:2], i, r) & ((1 << log_m) - 1)
        mask = poly(coeff[2:], i, r) & 1
        result |= (((buckets >> label) & 1) ^ mask) << i
    return result


def phase_table(d, m, p, *, reduced=False):
    H = (m - 1).bit_length()
    R = [[0]*(H+1) for _ in range(d+1)]
    dims = [[0]*(H+1) for _ in range(d+1)]
    for e in range(1, d+1):
        R[e][0] = 1
        t = 1 if reduced else 40 * 64**(d-e) * (p+H+4)
        for j in range(1, H+1):
            dims[e][j] = w(t+j)
            R[e][j] = min(1 << j, R[e][j-1]+2*dims[e][j]+2*R[e-1][j-1])
    return R, dims


def phase_bits(seed, e, j, R, dims, calls=None):
    if calls is not None:
        calls[e, j] += 1
    assert 0 <= seed and seed.bit_length() <= R[e][j]
    if e == 0:
        return 0
    if R[e][j] == 1 << j:
        return seed
    v, r = R[e][j-1], dims[e][j]
    V, seed = cut(seed, v)
    zseed, seed = cut(seed, 2*r)
    m1, m2 = cut(seed, R[e-1][j-1])
    W = V ^ bias(zseed, v, r)
    def child(base, mask):
        return (phase_bits(base, e, j-1, R, dims, calls) ^
                phase_bits(mask, e-1, j-1, R, dims, calls))
    return child(V, m1) | (child(W, m2) << (1 << (j-1)))


def phase_length(d, m, p):
    """Seed bits for degree d on m signs at phase error 2**(-p)."""
    assert min(d, m, p) >= 1
    R, _ = phase_table(d, m, p)
    return min(m, R[d][-1])


def generate_phase(d, m, p, seed):
    """Standalone phase sampler, including the final m-bit uniform cap."""
    assert min(d, m, p) >= 1
    R, dims = phase_table(d, m, p)
    r = min(m, R[d][-1])
    assert 0 <= seed and seed.bit_length() <= r
    if r == m:
        return seed
    return phase_bits(seed, d, (m-1).bit_length(), R, dims) & ((1 << m)-1)


def log_buckets(d, k, a):
    A0 = 64*(d+1)**2
    L = 4*A0*(1 << (4*d+6))
    return 64*L*(a+k.bit_length()+5)


def plan(d, n, k, a):
    """Return seed length, hash prefix length, bucket count, lengths and field sizes."""
    assert min(d, n, k, a) >= 1
    hM = log_buckets(d, k, a)
    # Never allocate a huge cutoff if n is smaller.
    m = n if (n-1).bit_length() <= hM else 1 << hM
    prefix = (2+4*d)*w(n.bit_length()) if m < n else 0
    p = a+1+k*(6+2*d*m.bit_length())
    R, dims = phase_table(d, m, p)
    return min(n, prefix+R[d][-1]), prefix, m, R, dims


def generate(d, n, k, a, seed):
    """Return n bits packed from the low end, bit b encoding sign (-1)^b."""
    r, prefix, m, R, dims = plan(d, n, k, a)
    assert seed >= 0 and seed.bit_length() <= r
    if r == n:
        return seed
    front, back = cut(seed, prefix)
    j = (m-1).bit_length()
    buckets = phase_bits(back, d, j, R, dims) & ((1 << m)-1)
    return hashed(n, j, d, front, buckets) if prefix else buckets


def check_fields():
    for r in (1, 2, 4, 8):
        q = 1 << r
        c = 1 << (r-1)
        tr = 0
        for _ in range(r):
            tr ^= c
            c = mul(c, c, r)
        assert tr == 1 and c == 1 << (r-1)
        for x in range(1, q):
            assert len({mul(x, y, r) for y in range(q)}) == q
        if r > 1:
            z = 1 << (r//2)
            assert mul(z, z, r) == z ^ (z >> 1)
    for s in (2, 3, 4):
        # Projected masks from every degree < s polynomial in GF(4).
        laws = [tuple(poly(c, x, 2) & 1 for x in range(4))
                for c in product(range(4), repeat=s)]
        for idx in combinations(range(4), s):
            hist = Counter(tuple(row[i] for i in idx) for row in laws)
            assert len(hist) == 2**s and len(set(hist.values())) == 1
    v, j, t = 4, 2, 2
    r = w(t+j)
    zlaw = Counter(bias(s, v, r) for s in range(1 << (2*r)))
    total = sum(zlaw.values())
    biases = [F(sum(walsh(a, z)*c for z, c in zlaw.items()), total)
              for a in range(1 << v)]
    for a in range(1, 1 << v):
        roots = sum(poly([(a >> i) & 1 for i in range(v)], x, r) == 0
                    for x in range(1 << r))
        assert biases[a] == F(roots, 1 << r) <= F(1, 1 << t)
    # All Walsh basis pairs in (2), including the diagonal and constant.
    for a, b in product(range(1 << v), repeat=2):
        score = sum(walsh(a, x)*walsh(b, x ^ z)*c
                    for x in range(1 << v) for z, c in zlaw.items())
        assert F(score, total << v) == (biases[a] if a == b else 0)
    print("Field tower, independence, exact parity biases and mixing OK; max =", max(biases[1:]))


def check_lengths_and_map():
    for d in (1, 2, 3, 4, 7, 13):
        for m in (1, 2, 3, 7, 31, 257, 2**35, 2**100+7, 2**300):
            for p in (1, 23, 400):
                H = (m-1).bit_length()
                R, dims = phase_table(d, m, p)
                for e in range(1, d+1):
                    b = 64**(d-e)*(p+H+4)
                    assert 5*(1 << H) <= 1 << (H+4)
                    if e > 1:
                        assert H+3-64*b <= -40*b
                    for j, r in enumerate(R[e]):
                        assert 1 <= r <= 2**j
                        assert r <= 165*3**(e-1)*64**(d-1)*(p+H+4)*(j+1)**e
                        if j:
                            assert 40*b+j <= dims[e][j] <= 82*b
                            assert r == min(2**j, R[e][j-1]+2*(dims[e][j]+R[e-1][j-1]))
    for m in range(1, 9):
        assert phase_length(3, m, 2) == m
        for seed in range(1 << m):
            assert generate_phase(3, m, 2, seed) == seed
    for d in (3, 4, 6):
        assert [generate(d, 7, 2, 1, i) for i in range(128)] == list(range(128))
    # Non-capped at the actual parameters for d=1. alpha=1 gives Z all ones.
    n = 1 << 15
    r, prefix, m, R, dims = plan(1, n, 1, 1)
    v, field = R[1][-2], dims[1][-1]
    assert prefix == 0 and r < n and v == n//2 and r == v + 2*field
    base = (1 << (v-1)) | 1337
    out = generate(1, n, 1, 1, base | (1 << v) | (1 << (v+field)))
    assert cut(out, v) == (base, base ^ ((1 << v)-1))
    p = 2+6+2*n.bit_length()
    assert phase_length(1, n, p) == r
    assert generate_phase(1, n, p, base | (1 << v) | (1 << (v+field))) == out
    # Truncation at a non-power of two uses the same top-level field here.
    assert phase_length(1, n-1, p) == r
    assert generate_phase(1, n-1, p, base | (1 << v) | (1 << (v+field))) == out % (1 << (n-1))
    # Small, deliberately reduced precision to exercise nested calls and
    # compare a recursive evaluation with a breadth-first expansion.
    H = 13
    R, dims = phase_table(3, 1 << H, 1, reduced=True)
    length = R[3][H]
    assert length < 1 << H
    seed = sum(1 << i for i in range(length) if (i*i + i*3 + i//11) % 17 < 8)
    calls = Counter()
    out = phase_bits(seed, 3, H, R, dims, calls)
    todo, replay = [(3, H, seed, 0)], 0
    for j in range(H, -1, -1):
        nxt = []
        for e, lev, s, off in todo:
            assert lev == j
            if not e:
                continue
            if R[e][j] == 2**j:
                replay ^= s << off
                continue
            v, t, l = R[e][j-1], dims[e][j], R[e-1][j-1]
            z = bias((s >> v) % (1 << (2*t)), v, t)
            for side in (0, 1):
                offset = off+side*(1 << (j-1))
                child = (s % (1 << v)) ^ (z if side else 0)
                nxt.append((e, j-1, child, offset))
                nxt.append((e-1, j-1, (s >> (v+2*t+l*side)) % (1 << l), offset))
        todo = nxt
    assert out == replay and any(e == 0 for e, j in calls)
    # Independent replay of the hash wrapper using direct sums of powers.
    n, d, log_m = 13, 3, 2
    seed, buckets = 0xA2E4713B53F278, 0b1010
    result = hashed(n, log_m, d, seed, buckets)
    for i in range(n):
        def evaluate(start, count):
            acc, power = 0, 1
            for b in range(start, start+count):
                acc ^= mul((seed >> (4*b)) & 15, power, 4)
                power = mul(i, power, 4)
            return acc
        assert ((result >> i) & 1) == (((buckets >> (evaluate(0, 2) % 4)) ^ evaluate(2, 12)) & 1)
    full = [(d, h, plan(d, 1 << h, 1, 1)[0]) for d, h in ((3, 35), (4, 46), (6, 66))]
    assert all(0 < r < 2**h for d, h, r in full)
    print("Map and length checks OK; full (d, log2 n, r), k=a=1:", full)
    joint = [(d, h, plan(d, 1 << h, 3, 10)[0]) for d, h in ((3, 40), (4, 52), (6, 72))]
    assert all(0 < r < 2**h for d, h, r in joint)
    assert [r for _, _, r in joint] == [270792982528, 714908698935296, 1155056622972096217088]
    assert sum(calls.values()) == 3981
    print("Full (d, log2 n, r), k=3, a=10:", joint)
    print("Reduced-precision cubic recursion replay OK;", sum(calls.values()), "calls")


# Exact Gaussian integers. Matrices below have one common denominator, 65.
class Z:
    __slots__ = ("r", "i")

    def __init__(self, r=0, i=0):
        self.r, self.i = r, i

    def __eq__(self, b):
        return isinstance(b, Z) and (self.r, self.i) == (b.r, b.i)

    def __add__(self, b):
        if isinstance(b, int):
            return Z(self.r+b, self.i)
        return Z(self.r+b.r, self.i+b.i)

    __radd__ = __add__

    def __mul__(self, b):
        if isinstance(b, int):
            return Z(self.r*b, self.i*b)
        return Z(self.r*b.r - self.i*b.i, self.r*b.i + self.i*b.r)

    __rmul__ = __mul__

    def conj(self):
        return Z(self.r, -self.i)

    def sq(self):
        return self.r*self.r + self.i*self.i


def phase_i(n):
    return (Z(1), Z(0, 1), Z(-1), Z(0, -1))[n % 4]


def check_spectrum():
    # Rational complex phase of a cubic plus quadratic on two 3-bit blocks.
    # exp(i theta*x0*x1*y0 + i phi*x2*y1) on signs. The third y is unused.
    I = range(8)
    left = lambda x: ((x ^ (x >> 1)) & 1) | ((x >> 1) & 2)
    right = lambda y: y & 3
    A = {(x, y): Z(3, 4*walsh(3, x)*walsh(1, y)) *
                 Z(5, 12*walsh(4, x)*walsh(2, y)) for x in I for y in I}
    coeff = (Z(15), Z(0, 20), Z(0, 36), Z(-48))
    assert sum(c.sq() for c in coeff) == 65**2
    assert all(a.sq() == 65**2 for a in A.values())
    for l, m in product(range(4), repeat=2):
        for side in (left, right):
            assert sum(walsh(l ^ m, side(x)) for x in I) == 8*(l == m)
    for l, c in enumerate(coeff):
        for x in I:
            assert sum(A[x, y]*walsh(l, right(y)) for y in I) == c*(8*walsh(l, left(x)))
        for y in I:
            assert sum(A[x, y].conj()*walsh(l, left(x)) for x in I) == c.conj()*(8*walsh(l, right(y)))
    # H contains exactly two modes above gamma=1/2; R has two discarded.
    def part(modes):
        return {(x, y): sum(coeff[l]*walsh(l, left(x) ^ right(y)) for l in modes)
                for x, y in A}
    H, R = part([2, 3]), part([0, 1])
    assert all(R[p]+H[p] == A[p] for p in A)
    uniform = (1,)*8
    scale = 1 << 36
    masks = [tuple(scale-1+8*(i == a) for i in I) for a in I]
    # mu_a=(1-1/scale)*U + point_mass(a)/scale. Error <= 2/scale.
    err = F(2, scale)

    def box(matrix, a, b, c, d):
        # Independent x,x',y,y' with possibly different laws.
        value = Z()
        for x, xx in product(I, repeat=2):
            row = [matrix[x, y]*matrix[xx, y].conj() for y in I]
            value += (a[x]*b[xx]*sum(row[y]*c[y] for y in I) *
                      sum(row[y]*d[y] for y in I).conj())
        return value, 65**4*prod(map(sum, (a, b, c, d)))

    for mat, indices in ((A, range(4)), (H, [2, 3]), (R, [0, 1])):
        z, den = box(mat, *([uniform]*4))
        assert z.i == 0 and F(z.r, den) == F(sum(coeff[l].sq()**2 for l in indices), 65**4)
    tail = F(15**4+20**4, 65**4)
    assert tail < F(1, 4)
    # Include arbitrary pure polynomial phases of full degree.
    f = [phase_i((x & 1) + 2*(x == 7)) for x in I]
    g = [phase_i((x >> 2) + (x % 3 == 0) - 2*(x == 7)) for x in I]

    def integral(mat, mu, nu):
        return sum(f[x]*g[y]*mat[x, y]*(mu[x]*nu[y]) for x, y in A)

    den_mean = 65*(8*scale)**2
    means = {}
    changing = False
    for i, j in product(I, repeat=2):
        mu, nu = masks[i], masks[j]
        prev, prev_den = box(R, mu, mu, nu, nu)
        assert prev.i == 0
        actual = F(prev.r, prev_den)
        rho = F(1, scale)
        assert actual-tail == 2*F(15*20, 65**2)**2*(2*rho**2-rho**4)
        changing |= actual != tail
        assert abs(actual-tail) <= 4*err*9**4
        assert F(integral(R, mu, nu).sq()**2, den_mean**4) <= actual
        laws = [mu, mu, nu, nu]
        for slot in range(4):
            laws[slot] = uniform
            now, den = box(R, *laws)
            change = now*prev_den+prev*(-den)
            assert F(change.sq(), (prev_den*den)**2) <= (err*9**4)**2
            prev, prev_den = now, den
        assert F(prev.r, prev_den) == tail
        means[i, j] = integral(H, mu, nu)
    assert changing and tail == F(337, 28561)
    # Couple seed indices by precisely the bias source, then decouple.
    zl = Counter(bias(s, 3, 4) for s in range(256))
    lam = max(abs(F(sum(walsh(a, z)*c for z, c in zl.items()), 256)) for a in range(1, 8))
    difference = sum(means[i, j]*(8*zl[i ^ j]-256) for i, j in means)
    assert F(difference.sq(), (64*256*den_mean)**2) <= (lam*F(36+48, 65))**2
    # An unmasked point pair can concentrate on a flat-spectrum residual.
    n = 16
    rows = [[walsh(x, y) for y in range(n)] for x in range(n)]
    gram = [[sum(a*b for a, b in zip(r, s)) for s in rows] for r in rows]
    assert gram == [[n*(i == j) for j in range(n)] for i in range(n)]
    assert F(sum(v*v for r in gram for v in r), n**4) == F(1, n) < rows[0][0]**4
    print("Spectral and conditional box checks OK; uniform residual box =", tail,
          "on 64 conditional pairs")


def check_phase_costs():
    for b in range(1, 90):
        gamma, delta = F(1, 2**(2*b)), F(1, 2**(40*b))
        rhs = gamma**2 + 4*delta*(1+gamma**-3)**4
        assert rhs <= 2*gamma**2
        assert 16*rhs <= (F(5, 2**b)-delta*gamma**-3)**4
    for m in range(1, 41):
        for d in range(1, 10):
            N = sum(comb(m, j) for j in range(min(m, d)+1))
            assert N <= (m+1)**d
            assert 10*(N+1)**2 <= 2**(6+2*d*m.bit_length())
    # Sum a cyclic Fourier expansion exactly in the group algebra:
    # coefficient histograms for all j, using the roots-of-unity sum by j.
    for W in range(1, 16):
        L = 2*W+1
        for pattern in (range(W+1), range(W+1, L)):
            for score in range(-W, W+1):
                # For frequency j, each term is zeta^(j*(score-v)).
                # Sum a full geometric progression, including composite L.
                total = 0
                for v in pattern:
                    powers = Counter((j*(score-v)) % L for j in range(L))
                    order = len(powers)
                    assert set(powers.values()) == {L//order}
                    assert set(powers) == set(range(0, L, L//order))
                    if order == 1:
                        total += L
                assert total == L*((score >= 0) == (0 in pattern))
    print("Phase precision and threshold mass budgets, cyclic interval checks OK")


def check_joint_events():
    # The powers of a primitive ninth root satisfy z^6 = -1-z^3.
    # Work in Z[z]/(z^6+z^3+1) with the factor 9^3 kept outside.
    L = 9
    basis = [tuple(int(i == j) for j in range(6)) for i in range(6)]
    basis += [tuple(-a-b for a, b in zip(basis[j], basis[j+3])) for j in range(3)]
    def multiply(u, v):
        result = [0]*6
        for i, a in enumerate(u):
            for j, b in enumerate(v):
                if a*b:
                    for k, c in enumerate(basis[(i+j) % L]):
                        result[k] += a*b*c
        return tuple(result)
    intervals = (range(5, 9), range(5))
    weights = {(bit, j): tuple(sum(basis[-j*y % L][i] for y in intervals[bit])
                               for i in range(6))
               for bit, j in product(range(2), range(L))}
    rows = list(product(range(L), repeat=3))
    coeff = {}
    for pattern in range(8):
        for freq in rows:
            z = basis[0]
            for i, j in enumerate(freq):
                z = multiply(z, weights[(pattern >> i) & 1, j])
            coeff[pattern, freq] = z
    for x, y, z in cube(3):
        # Correlated degree-at-most-three tests with ties and opposite labels.
        scores = (x-y, y-x, 2*x*y*z+x-z)
        index = sum(1 << i for i, q in enumerate(scores) if q >= 0)
        phases = {f: basis[dot(f, scores) % L] for f in rows}
        answers = []
        for b in range(8):
            terms = [multiply(coeff[b, f], phases[f]) for f in rows]
            answers.append(tuple(map(sum, zip(*terms))))
        for event in range(256):
            recovered = tuple(sum(a[i] for b, a in enumerate(answers) if (event >> b) & 1)
                              for i in range(6))
            assert recovered == (L**3*((event >> index) & 1), 0, 0, 0, 0, 0)
    print("Joint Fourier inversion OK for all 256 events on three labels, period 9")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def echelon(rows, size):
    rows = [list(map(F, row)) for row in rows]
    pivots, det = [], F(1)
    for j in range(size):
        i = len(pivots)
        k = next((k for k in range(i, len(rows)) if rows[k][j]), None)
        if k is None:
            continue
        if i != k:
            rows[k], rows[i] = rows[i], rows[k]
            det = -det
        p = rows[i][j]
        det *= p
        rows[i] = [x/p for x in rows[i]]
        for k, row in enumerate(rows):
            if k != i and row[j]:
                rows[k] = [x-row[j]*y for x, y in zip(row, rows[i])]
        pivots.append(j)
    return rows[:len(pivots)], pivots, det


def check_margin():
    n, d = 4, 3
    subsets = [s for j in range(d+1) for s in combinations(range(n), j)]
    N = len(subsets)
    xrows = [tuple(prod(x[i] for i in s) for s in subsets) for x in cube(n)]
    tests = [{}, {(): -1}, {(0,): 1, (1,): -1},
             {(0, 1, 2): 2, (1, 2, 3): -2, (0, 3): 1, (): -1},
             {(1, 3): -7, (0, 2, 3): 5, (2,): 2, (1,): -2}]
    moved, ties = 0, 0
    for test in tests:
        start = [test.get(s, 0) for s in subsets]
        scores = [dot(row, start) for row in xrows]
        ties += scores.count(0)
        signed = [tuple(a*(1 if t >= 0 else -1) for a in row)
                  for row, t in zip(xrows, scores)]
        c = [F(2*x) for x in start]
        c[0] += 1
        for _ in range(N+1):
            assert all(dot(row, c) >= 1 for row in signed)
            tight = [row for row in signed if dot(row, c) == 1]
            E, pivots, det = echelon(tight, N)
            if len(pivots) == N:
                assert det and det.denominator == 1
                coeff = [x*abs(det) for x in c]
                assert all(x.denominator == 1 and abs(x) <= factorial(N) for x in coeff)
                assert all(dot(a, coeff) >= 1 for a in signed)
                break
            j = next(j for j in range(N) if j not in pivots)
            direction = [F(i == j) for i in range(N)]
            for row, col in zip(E, pivots):
                direction[col] = -row[j]
            if min(dot(v, direction) for v in signed) >= 0:
                direction = [-x for x in direction]
            step = min((1-dot(v, c))/dot(v, direction)
                       for v in signed if dot(v, direction) < 0)
            assert step > 0
            c = [x+step*y for x, y in zip(c, direction)]
            moved += 1
        else:
            raise AssertionError("tight-row traversal did not terminate")
    assert (moved, ties) == (16, 32)
    print("Strict integer margin checks OK;", moved, "pivots and", ties, "initial ties")


def stats(P):
    W = sum(x*x for x in P.values())
    I = Counter()
    for s, c in P.items():
        for i in s:
            I[i] += c*c
    return W, I, sum(I.values())


def restrict(P, i, x):
    out = Counter()
    for s, c in P.items():
        out[tuple(j for j in s if j != i)] += c*(x if i in s else 1)
    return {s: c for s, c in out.items() if c}


def check_tree():
    gates = ({(): 1, (0,): 1, (1,): 1, (2,): 1}, {(0,): 2},
             {(1, 3, 4): 4, (1, 2): -3, (0, 3): 1, (4,): 2, (): -2},
             {(1, 2, 3): 2, (3,): -2, (0, 4): 1})
    def choose(gs, tau):
        for g, P in enumerate(gs):
            W, I, _ = stats(P)
            for j in sorted(I):
                if I[j] > W*tau:
                    return g, j
        return None
    assert choose(gates, F(1, 3)) == (1, 0)
    assert choose([restrict(P, 0, -1) for P in gates], F(1, 3)) == (0, 1)
    histories = 0
    for target, tau, quota in product(range(4), (F(1, 3), F(1, 6), F(1, 10)), (1, 2, 3, 4)):
        origin = stats(gates[target])[0]
        def walk(gs, count, predictable):
            W, I, V = stats(gs[target])
            trigger = choose(gs, tau)
            if trigger is None or count == quota:
                return (W, W**2, W*count, predictable, W*(count == quota))
            who, i = trigger
            branches = [tuple(restrict(P, i, x) for P in gs) for x in (1, -1)]
            for g in range(len(gs)):
                w0, infl, v0 = stats(gs[g])
                left, right = [stats(child[g]) for child in branches]
                assert left[0]+right[0] == 2*w0
                assert left[2]+right[2] == 2*(v0-infl[i])
            charge = int(who == target)
            answers = [walk(child, count+charge, predictable+W*charge) for child in branches]
            return tuple(F(x+y, 2) for x, y in zip(*answers))
        terminal, square, weighted, pre, reached = walk(gates, 0, 0)
        assert terminal == origin and square <= 9**3*origin**2
        assert weighted == pre and quota*reached <= pre <= 3*origin/tau
        histories += 1
    assert histories == 48
    print("Stopped charge and potential checks OK;", histories, "tree comparisons")


def check_paths():
    # The chosen paths have lengths 1,2,3. Four pairwise uniform bucket labels
    # on six positions come from an affine GF(16) map projected to two bits.
    n, m = 6, 4
    def path(x):
        indices = [0]
        if x[0] == 1:
            indices.append(1)
            if x[1] == -1:
                indices.append(2)
        return tuple((i, x[i]) for i in indices)

    weights = Counter(path(x) for x in cube(n))
    for p, cnt in weights.items():
        assert cnt == 2**(n-len(p))
    law = Counter(tuple(poly([b, a], x, 4) & 3 for x in range(n))
                  for a, b in product(range(16), repeat=2))
    assert sum(law.values()) == 256
    for i, j in combinations(range(n), 2):
        assert sum(c for lab, c in law.items() if lab[i] == lab[j]) == 256//m
    assert all((h[0] == h[1]) == (h[2] == h[3]) for h in law)
    maskset, ys = list(cube(n)), list(cube(m))
    bad_changes = 0
    differences = Counter()
    for h, multiplicity in law.items():
        good = {p for p in weights if len({h[i] for i, x in p}) == len(p)}
        for sigma in maskset:
            def mapped(y):
                return tuple(sigma[i]*y[h[i]] for i in range(n))
            xs = [mapped(y) for y in ys]
            actual = Counter(path(x) for x in xs)
            assert sum(actual[p] for p in weights if p not in good)*2**n == (
                sum(weights[p] for p in weights if p not in good)*len(ys))
            bad_changes += any(actual[p]*2**n != weights[p]*len(ys) for p in weights)
            for p in good:
                assert actual[p]*2**len(p) == len(ys)
                overwritten = Counter()
                for y, x in zip(ys, xs):
                    yp = list(y)
                    for i, answer in p:
                        yp[h[i]] = sigma[i]*answer
                    xp = mapped(yp)
                    overwritten[xp] += 1
                    assert path(xp) == p
                    def tail(z):
                        return 2*z[3]*z[4]*z[5] - 3*z[4]*z[5] + z[3] + 2
                    differences[p] += multiplicity*(tail(xp)-tail(x))**2
                expected = Counter(x for x in xs if path(x) == p)
                assert overwritten == Counter({x: c*2**len(p) for x, c in expected.items()})
    assert bad_changes and len(law) == 64
    for p in weights:
        cost = F(differences[p], 256*len(maskset)*len(ys))
        assert 0 < cost <= F(4*3*len(p)*(4+9+1+4), m)
    # A degree-3 cross term can really see 12 signs. Reuse head labels
    # 0,...,5 for tail 6,...,11 and set all forced answers to +1.
    vals = Counter()
    for sigma in cube(12):
        # For independent bucket products A,B each with mean zero, integrate
        # (head1-A)(head2-B) exactly to obtain head1*head2.
        vals[prod(sigma)] += prod(sigma[6:9])*prod(sigma[9:])*prod(sigma[:3])*prod(sigma[3:6])
    assert vals[1] == 2048 and vals[-1] == -2048
    print("Adaptive overwrite distributions and collision controls OK;",
          len(law), "distinct label vectors")


def contractions(P, Q, h):
    # Keys: surviving mask character and tuple of normal factors in (16).
    terms = Counter()
    for S, c in P.items():
        if Q is None:
            for i, j in permutations(S, 2):
                if h[i] == h[j]:
                    terms[S, tuple(a for a in S if a not in (i, j))] += c
            continue
        for T, e in Q.items():
            mask = tuple(sorted(set(S) ^ set(T)))
            for i, j in product(S, T):
                if i != j and h[i] == h[j]:
                    z = tuple(sorted([a for a in S if a != i]+[a for a in T if a != j]))
                    terms[mask, z] += c*e
    return terms


def gaussian_square(terms, h, t):
    @lru_cache(None)
    def moment(z):
        if not z:
            return 1
        # Pair the first normal factor, using covariance 1, t, or 0.
        return sum((1 if z[0] == z[j] else t)*moment(z[1:j]+z[j+1:])
                   for j in range(1, len(z)) if h[z[0]] == h[z[j]])
    return sum(a*b*moment(tuple(sorted(u+v))) for (s, u), a in terms.items()
               for (r, v), b in terms.items() if r == s)


def check_contractions():
    P, Q = {(0, 1, 2): 1}, {(1, 2, 3): 1}
    values = [(2, F(1521, 2), 972), (3, F(2363, 9), 444),
              (4, F(255, 2), F(513, 2)), (8, F(819, 32), F(567, 8))]
    for m, cross, diag in values:
        for Q1, goal in ((Q, cross), (P, diag)):
            total = sum(gaussian_square(contractions(P, Q1, h), h, 1)
                        for h in product(range(m), repeat=4))
            assert F(total, m**4) == goal
    P.update({(): -1, (1,): 2, (0, 3): -2, (0, 1, 3): 3})
    Q.update({(2,): -1, (0, 3): 4, (0, 1, 2): -2})
    def derivative(P1, x, indices):
        return sum(c*prod(x[j] for j in S if j not in indices)
                   for S, c in P1.items() if all(j in S for j in indices))
    moments = Counter()
    for h in product(range(2), repeat=4):
        cross, trace = contractions(P, Q, h), contractions(P, None, h)
        for sigma in cube(4):
            wv = (2, -3, 5, -1)
            x = tuple(a*b for a, b in zip(sigma, wv))
            first, second = 0, 0
            for i, j in permutations(range(4), 2):
                if h[i] == h[j]:
                    Dij = sigma[i]*sigma[j]
                    first += Dij * derivative(P, x, [i])*derivative(Q, x, [j])
                    second += Dij * derivative(P, x, [i, j])
            for terms, target in ((cross, first), (trace, second)):
                assert sum(c*prod(sigma[i] for i in S)*prod(wv[i] for i in u)
                           for (S, u), c in terms.items()) == target
        for name, terms in (("cross", cross), ("trace", trace)):
            for t in (0, F(1, 2), 1):
                moments[name, t] += F(gaussian_square(terms, h, t), 16)
    for (name, t), value in moments.items():
        cap = F(3**4 * 12**6 * stats(P)[0], 2)
        if name == "cross":
            cap *= 9**3 * stats(Q)[0]
        assert 0 < value <= cap
    assert [moments["cross", t] for t in (0, F(1, 2), 1)] == [F(3715, 2), F(87159, 8), F(104677, 2)]
    assert [moments["trace", t] for t in (0, F(1, 2), 1)] == [68, 98, 128]
    print("Gaussian pairings OK; mixed, trace at t=0,1/2,1:",
          [tuple(str(moments[name, t]) for name in ("cross", "trace"))
           for t in (0, F(1, 2), 1)])


def check_smoothing_and_slacks():
    # Exact polynomial form of 140 integral from 0 to x of t^3(1-t)^3.
    coeff = [0]*4+[35, -84, 70, -20]
    def step(x):
        if x <= 0:
            return 0
        if x >= 1:
            return 1
        return sum(c*x**i for i, c in enumerate(coeff))
    derivative = coeff
    for _ in range(3):
        derivative = [i*c for i, c in enumerate(derivative)][1:]
        assert sum(map(abs, derivative)) <= 2**16
        assert derivative[0] == sum(derivative) == 0
    for v in product((-1, -F(1, 2), 0, F(1, 3), 1), repeat=3):
        index = sum(2**i for i, x in enumerate(v) if x >= 0)
        weights = [prod(step(sign(~(j >> i))*x) for i, x in enumerate(v))
                   for j in range(8)]
        for event in range(256):
            low = sum(c for i, c in enumerate(weights) if (event >> i) & 1)
            high = 1+low-sum(weights)
            assert 0 <= low <= ((event >> index) & 1) <= high <= 1
            if min(map(abs, v)) >= 1:
                assert high == low
    for d in range(1, 201):
        A = 64*(d+1)**2
        inv = 2**(4*d+6)
        L = 4*A*inv
        assert inv >= 8*9**d
        # Exponent slack at j=1. The left grows with j.
        assert 2*(F(A, 4*d)-F(1, inv)) >= 4*d+4*d+7
        assert 2*d+1 <= 2**(2*d)
        rootK = (4*d)**d
        C = 2**52*(2*d*rootK+3**(3*d)*(2*d+d*d)+d*d*rootK*(3**d+1))
        assert C <= 1 << (60+d*d+10*d) and 60+d*d+10*d <= A < L
        assert (8*d*9**d).bit_length() < L
        for a, k in ((1, 1), (2, 3), (17, 37), (203, 10**19)):
            u = a+k.bit_length()+5
            j = (2*u*inv-1).bit_length()
            assert 2*u*inv <= 2**j < 4*u*inv
            assert A*2**j <= u*L
            assert log_buckets(d, k, a) == 64*L*u
            # Exponents of B only, with no astronomical power allocation.
            head = 18*L
            assert 16*L+L+2 <= head
            terms = (2*head-64*L, L+1+3*L+(head-64*L)//2,
                     L+3+3*L-8*L, L+3+3*L-32*L)
            assert terms[0] == -28*L and terms[1] == 1-19*L
            assert max(terms[2:]) == 3-4*L and max(terms) <= -5
            assert 3*k*2**(a+1) <= 2**u
    print("Smooth brackets, small-window recurrence and hash budgets OK")


def check_shared_mask_barrier():
    # The exact phase relation and all upper tails are checked on the
    # independent cube. Conditioning on even parity is the shared-mask law.
    for d, m in ((2, 2), (3, 2), (4, 1)):
        n = (d+1)*m
        L = 2+2**d
        def q(z):
            return sum(((z >> b) & 1) + int(((z >> (b+1)) & ((1 << d)-1)) == (1 << d)-1)
                       for b in range(0, n, d+1))
        even = [z for z in range(1 << n) if q(z) % 2 == 0]
        assert len(even) == 1 << (n-1)
        maxbias = F(0)
        controls = sum(1 << b for b in range(0, n, d+1))
        for mask in range(1, 1 << n):
            bias_z = abs(F(sum(walsh(mask, z) for z in even), len(even)))
            if bias_z:
                assert mask & controls == controls
                maxbias = max(maxbias, bias_z)
        assert maxbias == (1-F(2, 2**d))**m
        unif, coupled = Counter(), Counter()
        for x, y in product(range(1 << n), repeat=2):
            digits = [((x >> i) & 1)+((y >> i) & 1) for i in range(n)]
            t = sum(digits[b]+prod(digits[b+1:b+1+d]) for b in range(0, n, d+1))
            assert sign(t) == sign(q(x ^ y))
            unif[t] += 1
            if q(x ^ y) % 2 == 0:
                coupled[t] += 2
        total = 1 << (2*n)
        diff = [coupled[t]-unif[t] for t in range(m*L+1)]
        assert sum(diff) == 0 and sum(sign(t)*a for t, a in enumerate(diff)) == total
        best = max(abs(F(sum(diff[j:]), total)) for j in range(len(diff)+1))
        assert best == {(2, 2): F(465, 4096), (3, 2): F(6835, 65536), (4, 1): F(191, 1024)}[d, m]
        # Square away the radical in 8*best*(4L sqrt(m)+1) >= 3.
        assert 8*best >= 3 or (32*L*best)**2*m >= (3-8*best)**2
        print("Shared mask barrier OK; (d,m), bias, threshold error:",
              (d, m), maxbias, best)


def main():
    check_fields()
    check_lengths_and_map()
    check_spectrum()
    check_phase_costs()
    check_margin()
    check_joint_events()
    check_tree()
    check_paths()
    check_contractions()
    check_smoothing_and_slacks()
    check_shared_mask_barrier()
    print("PASS: exact finite diagnostics. See the paper for the universal bounds.")


if __name__ == "__main__":
    main()
