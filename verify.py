#!/usr/bin/env python3
"""Reference evaluator and deterministic finite checks for the accompanying paper.

Python 3.8+, no external data. Seed and output bit zero come first.
The analytic all-input estimates are proved in the manuscript.
"""
import cmath
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import gcd, comb, factorial, prod, pi, sin, cos, exp, log, sqrt
from random import Random

if not __debug__:
    raise RuntimeError("Run without -O so all verification assertions execute.")


def height(n):
    assert n >= 1
    return max(1, (n - 1).bit_length())


def width(b):
    m = 2
    while m < b:
        m *= 3
    return m


def mask(b):
    return (1 << b) - 1


def mul(x, y, m):
    """Carryless product modulo z^(2s) + z^s + 1, with m = 2s."""
    if x.bit_length() < y.bit_length():
        x, y = y, x
    v = 0
    while y:
        i = y & -y
        v ^= x << (i.bit_length() - 1)
        y ^= i
    s = m // 2
    # z^(3s) = 1. The unreduced degree is at most 4s - 2.
    v = (v & mask(3*s)) ^ (v >> (3*s))
    c = v >> m
    return (v & mask(m)) ^ c ^ (c << s)


def evaluate(coeff, x, m):
    z = 0
    for c in reversed(coeff):
        z = mul(x, z, m) ^ c
    return z


def blocks(x, n, m):
    return [(x >> (m*i)) & mask(m) for i in range(n)]


def pack(seq, m):
    """Pack a sequence of m-bit words by a balanced concatenation."""
    row = list(seq)
    if not row:
        return 0
    while len(row) > 1:
        if len(row) % 2:
            row.append(0)
        row = [row[j] | (row[j+1] << m) for j in range(0, len(row), 2)]
        m *= 2
    return row[0]


def bias(r, alpha, beta, m):
    out = []
    for _ in range(0, r, m):
        out.append(beta)
        beta = mul(beta, alpha, m)
    return pack(out, m) & mask(r)


def cap_pow(j, x):
    return 1 << j if x.bit_length() > j else x


class Phase:
    """Equations (6)-(10). p is the number of bits of phase accuracy."""
    def __init__(self, n, d, p):
        assert n >= 1 and d >= 1 and p >= 1
        h = self.h = height(n)
        self.n, self.d, self.p = n, d, p
        b = self.b = [0]*(d+1)
        b[d] = p + h + 3
        for q in range(d-1, 0, -1):
            b[q] = 4*b[q+1] + h + 3
        self.m = [0]+[width(2*bq+h) for bq in b[1:]]
        r = self.r = [[0]*(h+1)]
        for q in range(1, d+1):
            row = [1]
            for j in range(1, h+1):
                row.append(cap_pow(j, row[-1]+2*self.m[q]+2*r[-1][j-1]))
            r.append(row)
        self.length = min(n, r[d][h])

    def node(self, q, j, seed):
        if q == 0:
            return 0
        if self.r[q][j] == 1 << j:
            return seed
        k = self.r[q][j-1]
        l = self.r[q-1][j-1]
        m = self.m[q]
        s, seed = seed & mask(k), seed >> k
        alpha, beta = blocks(seed, 2, m)
        seed >>= 2*m
        t = s ^ bias(k, alpha, beta, m)
        left = self.node(q, j-1, s) ^ self.node(q-1, j-1, seed & mask(l))
        right = self.node(q, j-1, t) ^ self.node(q-1, j-1, seed >> l)
        return left | (right << (1 << (j-1)))

    def bits(self, seed):
        if not isinstance(seed, int) or seed < 0 or seed.bit_length() > self.length:
            raise ValueError("seed outside the specified seed cube")
        if self.length == self.n:
            return seed
        return self.node(self.d, self.h, seed) & mask(self.n)


def core(n, d, a):
    return Phase(n, d, a+8*d*height(n))


def accuracy(eps):
    """Use a Fraction for an exact tolerance. A float specifies its binary value."""
    f = F(eps)
    if not 0 < f < 1:
        raise ValueError("need 0 < eps < 1")
    return ((f.denominator - 1)//f.numerator).bit_length()


def hash_output(n, d, b, field_bits, coeff, y):
    """Equation (15) in bit encoding."""
    a, c = coeff[:2]
    seq = []
    for i in range(n):
        j = (mul(a, i, field_bits) ^ c) & mask(b)
        sign_bit = evaluate(coeff[2:], i, field_bits) & 1
        # enc(+1)=1, so multiplication corresponds to XNOR
        seq.append(1 ^ sign_bit ^ ((y >> j) & 1))
    return pack(seq, 1)


class Threshold:
    def __init__(self, n, d, a):
        assert n >= 1 and d >= 1 and a >= 1
        self.n, self.d, self.a = n, d, a
        h = height(n)
        self.b = b = 160*d*(a+64*d*d)
        self.w = width(h)
        self.hashing = h > b
        if self.hashing:
            self.inner = core(1 << b, d, a+1)
            self.length = min(n, (4*d+2)*self.w+self.inner.length)
        else:
            self.inner = core(n, d, a)
            self.length = self.inner.length

    def bits(self, seed):
        if not isinstance(seed, int) or seed < 0 or seed.bit_length() > self.length:
            raise ValueError("seed outside the specified seed cube")
        if self.length == self.n:
            return seed
        if not self.hashing:
            return self.inner.bits(seed)
        w, k = self.w, 4*self.d+2
        return hash_output(self.n, self.d, self.b, w, blocks(seed, k, w),
                           self.inner.bits(seed >> (k*w)))


def signs(bits, n):
    buf = bits.to_bytes((n+7)//8, 'little')
    return tuple(2*((buf[i//8] >> (i % 8)) & 1)-1 for i in range(n))


def seed_length(n, d, eps):
    return Threshold(n, d, accuracy(eps)).length


def generate(n, d, eps, seed):
    return signs(Threshold(n, d, accuracy(eps)).bits(seed), n)


def phase_generate(n, d, eps, seed):
    return signs(Phase(n, d, accuracy(eps)).bits(seed), n)


# ---------------------------- Finite checks ----------------------------

def close(x, y, tol=1.e-9):
    assert abs(x-y) <= tol*(1+abs(x)+abs(y)), (x, y)


if hasattr(int, "bit_count"):
    popcount = int.bit_count
else:
    def popcount(value):
        return bin(value).count("1")


def parity(x):
    return 1 - 2*(popcount(x) % 2)


def check_parameters():
    for a in range(1, 200):
        assert accuracy(F(1, 1 << a)) == a
        assert accuracy(F(2, (2 << a)+1)) == a+1
    assert accuracy(F(3, 10)) == 2
    # This exact decimal lies below 1/2, but its nearest binary float equals 1/2.
    assert accuracy(F("0.49999999999999999")) == 2
    assert accuracy(float("0.49999999999999999")) == 1
    assert Phase(1 << 24, 3, 2).length == 3384976
    assert seed_length(1 << 24, 3, F(1, 4)) == 15998140
    for d in (1, 2, 3, 4, 5, 6, 8, 11, 16, 31):
        for h in (1, 2, 3, 4, 6, 9, 16, 18, 23, 24, 32, 53, 101, 256):
            n = 1 << h
            k = d*h
            assert 3+4*k*((1 << (2*k))+1) <= 1 << (8*k)    # (12)
            assert sum(comb(n, j) for j in range(d+1)) <= (n+1)**d <= 1 << (2*k)
            for p in (1, 2, 9, 137, 2+8*k):
                z = Phase(n, d, p)
                H = 1+2*max(z.m)
                assert z.b[d] == p+h+3
                assert z.length <= n
                for q in range(1, d+1):
                    b, m = z.b[q], z.m[q]
                    assert b == 4**(d-q)*(p+h+3)+(4**(d-q)-1)//3*(h+3)
                    assert 2*b+h <= m <= 3*(2*b+h)
                    assert 7*(n-1) < 1 << (b-(p if q == d else 4*z.b[q+1]))
                    for j in range(1, h+1):
                        c = z.r[q][j-1]+2*m+2*z.r[q-1][j-1]
                        assert z.r[q][j] == min(1 << j, c)
                        assert z.r[q][j] <= 1+2*m*j+2*sum(z.r[q-1][:j])
                        assert z.r[q][j] <= H*sum((1 << (l-1))*comb(j+1, l)
                                                   for l in range(1, q+1))
                        assert 7*((1 << j)-1) == 7+14*((1 << (j-1))-1)
                if p == 2+8*k:
                    assert z.length == core(n, d, 2).length
        for a in (1, 2, 9, 64, 999):
            u = a + 64*d*d
            assert 8*d*9**d*u <= 1 << (3+5*d+u)
            assert 3+5*d+u <= 4*d*u                 # (17)
            assert 8*(2*d+1)**2*9**d <= 1 << (12*d)
            assert 12*d-4*u <= -u                   # (18)
            assert 1-24*d*u <= -u
            assert 17+d-22*d*u <= -u
            assert 16*d*d+18-8*d*u <= -u           # (25)
            assert 10 <= 1 << (u-a-1)
    # Check the power-of-two cutoff w/o generating enormous outputs.
    for d, a in ((1, 2), (2, 4), (3, 2)):
        b = 160*d*(a+64*d*d)
        at = Threshold(1 << b, d, a)
        assert not at.hashing and at.length == at.inner.length
        del at
        over = Threshold((1 << b)+1, d, a)
        assert over.hashing and over.inner.n == 1 << b and over.inner.h == b
        assert over.inner.p == a+1+8*d*b
        assert over.length == (4*d+2)*width(b+1)+over.inner.length
        del over
    for d in range(1, 129):
        M = (24*d)**d
        assert M <= 1 << (5*d*d)
        assert 1+prod(range(1, 4*d, 2)) <= (4*d)**(2*d)
        assert (2*d*(2*d)**d + 9**d*d*(1+d) + 2*M*d*d) <= 1 << (16*d*d)
    for j in range(1, 125):
        t = F(1, 1 << j)
        assert t*t+2*t**4*(1+1/t)**2 <= 9*t*t
        assert t*t/t + 2*3*t == 7*t
    # L1 bound on coefficients of H0^(r) on [0,1].
    deriv = [0, 0, 0, 140, -420, 420, -140]
    assert sum(F(c, i+1) for i, c in enumerate(deriv)) == 1
    for _ in range(3):
        assert deriv[0] == sum(deriv) == 0 and sum(map(abs, deriv)) <= 1 << 16
        deriv = [j*c for j, c in enumerate(deriv) if j]
    print("Parameters, length recurrences, cutoff branches and error budgets PASS")


def slow_mul(x, y, m):
    z = 0
    while x:
        if x & 1:
            z ^= y
        x >>= 1
        y <<= 1
    modulus = (1 << m) | (1 << (m//2)) | 1
    while z.bit_length() > m:
        z ^= modulus << (z.bit_length()-1-m)
    return z


def fwht(values):
    a = list(values)
    step = 1
    while step < len(a):
        for k in range(0, len(a), 2*step):
            for i in range(k, k+step):
                a[i], a[i+step] = a[i]+a[i+step], a[i]-a[i+step]
        step *= 2
    return a


def check_field():
    rng = Random(171)
    for k in range(12):
        s, m = 3**k, 2*3**k
        assert pow(2, m, 3*s) == 1 and pow(2, m//2, 3*s) != 1
        if k:
            assert pow(2, m//3, 3*s) != 1
        assert (pow(4, s, 9*s)-1)//(3*s) in (1, 2)
    for m in (2, 6, 18, 54, 162, 486):
        for _ in range(40):
            x, y, z = (rng.getrandbits(m) for j in range(3))
            assert mul(x, y, m) == slow_mul(x, y, m)
            assert mul(x, y ^ z, m) == mul(x, y, m) ^ mul(x, z, m)
            assert mul(mul(x, y, m), z, m) == mul(x, mul(y, z, m), m)
        if m <= 6:
            for x in range(1, 1 << m):
                assert len({mul(x, y, m) for y in range(1 << m)}) == 1 << m
    for m, r in ((2, 6), (6, 5), (6, 10), (6, 15)):
        count = [0]*(1 << r)
        for alpha, beta in product(range(1 << m), repeat=2):
            val = bias(r, alpha, beta, m)
            count[val] += 1
            cur, raw = beta, 0
            for i in range(0, r, m):
                raw |= cur << i
                cur = slow_mul(cur, alpha, m)
            assert val == raw & mask(r)
        spectrum = fwht(count)
        assert spectrum[0] == 1 << (2*m)
        assert max(map(abs, spectrum[1:])) <= ((r-1)//m)*(1 << m)
        if r <= 6:
            f = [complex(i%3, i%2) for i in range(1 << r)]
            g = [complex((i*7)%11-5, -i%7) for i in range(1 << r)]
            delta = sum(f[i].conjugate()*g[i^j]*count[j] for i in range(len(f))
                        for j in range(len(g)))/(len(f)*sum(count))
            delta -= sum(f).conjugate()*sum(g)/len(f)**2
            norm = sqrt(sum(abs(v)**2 for v in f)*sum(abs(v)**2 for v in g))/len(f)
            assert abs(delta) <= max(map(abs, spectrum[1:]))/spectrum[0]*norm+1.e-12
    # All pairs of distinct field inputs and all four interpolation values.
    vals = range(4)
    for i, j in combinations(vals, 2):
        assert len({(mul(a, i, 2)^b, mul(a, j, 2)^b)
                    for a, b in product(vals, repeat=2)}) == 16
    assert len({tuple(evaluate(c, i, 2) for i in vals)
                for c in product(vals, repeat=4)}) == 256
    # Use the same signed-hash output function as the full generator.
    for _ in range(40):
        cc = [rng.getrandbits(6) for i in range(14)]
        y = rng.getrandbits(8)
        out = signs(hash_output(16, 3, 3, 6, cc, y), 16)
        expected = []
        for i in range(16):
            idx = (slow_mul(cc[0], i, 6)^cc[1]) & 7
            val = 0
            for c in cc[:1:-1]:
                val = slow_mul(val, i, 6)^c
            expected.append((2*(val & 1)-1)*signs(y, 8)[idx])
        assert out == tuple(expected)
    print("Fields, block small bias, Walsh mixing, interpolation and signed hash PASS")


def structured_seed(z, q, j, rng, stats):
    """An actual seed of the prescribed length. Pick small multipliers for speed."""
    if not q:
        return 0
    size = z.r[q][j]
    if size == 1 << j:
        return rng.getrandbits(size)
    stats[q] = stats.get(q, 0)+1
    a = structured_seed(z, q-1, j-1, rng, stats)
    c = structured_seed(z, q-1, j-1, rng, stats)
    k, m, l = z.r[q][j-1], z.m[q], z.r[q-1][j-1]
    s = structured_seed(z, q, j-1, rng, stats)
    alpha, beta = (3 if k == 1 << (j-1) else 0), rng.getrandbits(m)
    return s | (alpha << k) | (beta << (k+m)) | ((a | c << l) << (k+2*m))


def bit_at(z, q, j, seed, index):
    """Independent path evaluator using ordinary division for field reduction."""
    if not q:
        return 0
    if z.r[q][j] == 1 << j:
        return (seed >> index) & 1
    k, m, l = z.r[q][j-1], z.m[q], z.r[q-1][j-1]
    right = index >> (j-1)
    y = (seed >> (k+2*m+right*l)) & mask(l)
    u = seed & mask(k)
    if right:
        alpha = (seed >> k) & mask(m)
        beta = (seed >> (k+m)) & mask(m)
        words = []
        for _ in range(0, k, m):
            words.append(beta)
            beta = slow_mul(alpha, beta, m)
        u ^= pack(words, m) & mask(k)
    i = index & mask(j-1)
    return bit_at(z, q, j-1, u, i) ^ bit_at(z, q-1, j-1, y, i)


def check_evaluator():
    rng = Random(423)
    for n in range(1, 10):
        t = Threshold(n, 3, 4)
        assert t.length == seed_length(n, 3, F(1, 16)) == n
        assert all(t.bits(seed) == seed for seed in range(1 << n))
        assert generate(n, 3, F(1, 16), 1) == signs(1, n)
        assert phase_generate(n, 3, F(1, 16), 0) == (-1,)*n
    for d, h in ((1, 13), (2, 18), (3, 24)):
        n = 1 << h
        t = Threshold(n, d, 2)
        z = t.inner
        assert t.length < n and not t.hashing
        stats = {}
        seed = structured_seed(z, d, h, rng, stats)
        assert set(stats) == set(range(1, d+1))
        out = t.bits(seed)
        assert n//4 < popcount(out) < 3*n//4
        positions = [0, n//4-1, n//2, n-1, rng.randrange(n)]
        if d < 3:
            positions += [rng.randrange(n) for i in range(5)]
        for i in positions:
            assert (out >> i) & 1 == bit_at(z, d, h, seed, i)
        print(f"Prescribed evaluator d={d}, n={n}, seed={t.length}, checked {len(positions)} paths PASS")
    # Non-power-of-two truncation and unrestricted multipliers.
    z = Phase(4100, 1, 2)
    assert z.length < z.n
    seed = rng.getrandbits(z.length)
    out = z.bits(seed)
    for i in (0, 10, 115, 2301, 4099):
        assert (out >> i) & 1 == bit_at(z, z.d, z.h, seed, i)
    try:
        z.bits(1 << z.length)
        assert False
    except ValueError:
        pass


def check_psd(a):
    """Exact symmetric PSD test by Schur complements, including singular cases."""
    n = len(a)
    assert all(a[i][j] == a[j][i] for i in range(n) for j in range(i))
    for k in range(n):
        pivot = a[k][k]
        assert pivot >= 0
        if not pivot:
            assert all(x == 0 for x in a[k][k:])
        else:
            for i in range(k+1, n):
                z = a[i][k]/pivot
                for j in range(k+1, n):
                    a[i][j] -= z*a[k][j]


def gram(tab, law):
    # Columns of a real rational matrix.
    cols = list(zip(*tab))
    return [[sum((u*v*w for u, v, w in zip(col1, col2, law)), F(0))
             for col2 in cols] for col1 in cols]


def distance(a, b):
    return max(abs(x-y) for r, s in zip(a, b) for x, y in zip(r, s))


def op_below(g, nu, bound):
    check_psd([[bound*w*(i == j)-w*z*g[i][j] for j, z in enumerate(nu)]
               for i, w in enumerate(nu)])


def perturbed(n, shift, prob):
    return [(1-prob)/n+prob*(i == shift) for i in range(n)]


def check_spectral():
    # K(x,y) = (-1)^<a(x),y>. For the first family each coordinate
    # of a is quadratic. In the second a rare all-ones event gives
    # a residual of small but nonzero norm even at cutoff 1/8.
    labels = [((x & 3) == 3) + 2*((x & 5) == 5) + 4*((x & 8) != 0)
              for x in range(16)]
    for aa, m, cutoffs in ((labels, 8, (F(1, 4), F(1, 3), F(1, 2), F(3, 4))),
                           ([0]*127+[1], 2, (F(1, 8),))):
        n = len(aa)
        X, Y = range(n), range(m)
        U, V = [F(1, n)]*n, [F(1, m)]*m
        mass = [F(aa.count(i), n) for i in Y]
        k = [[parity(a & y) for y in Y] for a in aa]
        row_dot = [[sum(k[x][y]*k[z][y] for y in Y)//m for z in X] for x in X]
        assert all(row_dot[x][z] == (aa[x] == aa[z]) for x in X for z in X)
        # The normalized Gram eigenvectors are the characters, with
        # squared singular values given by the exact fiber probabilities.
        g0 = gram(k, U)
        for i in Y:
            for y in Y:
                assert sum(g0[y][z]*parity(i & z) for z in Y)/m == mass[i]*parity(i & y)
        assert sum(mass) == 1
        for t in cutoffs:
            chosen = [i for i in Y if mass[i] >= t*t]
            assert len(chosen)*t*t <= 1
            big = [[k[x][y]*(aa[x] in chosen) for y in Y] for x in X]
            rem = [[k[x][y]-big[x][y] for y in Y] for x in X]
            for y in Y:
                # Exact signed column weights V(z) g_y(z) of Lemma 3.
                coeff = [F(sum(parity(i & (y ^ z)) for i in chosen), m) for z in Y]
                assert t*sum(map(abs, coeff)) <= 1
                for x in X:
                    assert sum(c*v for c, v in zip(coeff, k[x])) == big[x][y]
            # Row projection uses uniform weights on the corresponding fiber.
            for x in X:
                idx = [z for z in X if aa[z] == aa[x] and aa[x] in chosen]
                assert not idx or F(n, len(idx))*t*t <= 1
                assert all(sum(k[z][y] for z in idx) == len(idx)*big[x][y] for y in Y)
            D, eta, lam = 1+1/t, t**4, t**2
            gr = gram(rem, U)
            op_below(gr, V, t*t)
            laws_x = [perturbed(n, (s*5) % n, eta/2) for s in range(4)]
            laws_y = [perturbed(m, s % m, eta/2) for s in range(4)]
            for mu in laws_x:
                assert distance(gram(k, mu), g0) <= eta
                gx = gram(rem, mu)
                assert distance(gx, gr) <= eta*D*D
                for nu in laws_y:
                    op_below(gr, nu, t*t+eta*D*D)
                    op_below(gx, nu, t*t+2*eta*D*D)
            for nu in laws_y:
                # Avoid building an n by n array of duplicate rows.
                for i, j in product(set(aa), repeat=2):
                    a, b = aa.index(i), aa.index(j)
                    for table, limit in [(k, eta), (rem, eta*D*D)]:
                        assert abs(sum((nu[y]-V[y])*table[a][y]*table[b][y]
                                       for y in Y)) <= limit
            # A genuinely dependent pair: Z uniform with probability 1-lam
            # and identically zero with probability lam.
            for f0, g1 in ((1, 2), (3, 1), (7, 3)):
                f = [parity((x*f0+1) & (x >> 1)) for x in X]
                g = [parity((y*g1+3) & (y >> 1)) for y in Y]
                changes = []
                for table in (big, rem, k):
                    value = F(0)
                    for s, mu in enumerate(laws_x):
                        fc = [sum(mu[x]*f[x]*table[x][y] for x in X) for y in Y]
                        for v, nu in enumerate(laws_y):
                            mean = sum(fc[y]*nu[y]*g[y] for y in Y)
                            value += lam*(F(s == v, 4)-F(1, 16))*mean
                            if table is rem:
                                assert mean*mean <= t*t+2*eta*D*D
                    changes.append(value)
                assert sum(changes[:2]) == changes[2]
                assert abs(changes[0]) <= lam/t and abs(changes[2]) <= 7*t
    # Check genuinely sparse conditional laws, coming from fixed translates
    # of the same masks. One half of the coordinates of each block is fixed.
    # a(x) is quadratic, b(y) linear over F2. K is a cubic phase on bits.
    def a(x):
        return ((x ^ (x >> 2)) & 1)*(((x >> 1) ^ (x >> 3)) & 1)
    def b(y):
        return (y ^ (y >> 1) ^ (y >> 2) ^ (y >> 3)) & 1
    mat = [[parity(a(x)*b(y)) for y in range(16)] for x in range(16)]
    tail = [[v*a(x) for v in row] for x, row in enumerate(mat)]
    u = [F(1,16)]*16
    row0, col0 = gram(list(zip(*mat)), u), gram(mat, u)
    laws = [[F(int((i ^ shift) < 4), 4) for i in range(16)] for shift in (0,4,8,12)]
    for w in laws:
        assert gram(mat,w) == col0 and gram(list(zip(*mat)),w) == row0
        for w2 in laws:
            op_below(gram(tail, w), w2, F(1,4))
    # Without the row mask on x the residual can instead have norm one.
    assert sum(tail[3][y]**2*u[y] for y in range(16)) == 1
    print("Rational spectral projections, two weighted Gram transfers and seed coupling PASS")


def jacobi(a):
    """Numerical eigensystem of a real symmetric matrix by plane rotations."""
    b = [row[:] for row in a]
    n = len(b)
    v = [[float(i == j) for j in range(n)] for i in range(n)]
    for _ in range(100*n*n):
        r, p, q = max((abs(b[i][j]), i, j) for i in range(n) for j in range(i))
        if r < 2.e-14:
            break
        theta = .5*cmath.phase(complex(b[q][q]-b[p][p], 2*b[p][q]))
        c, s = cos(theta), sin(theta)
        for mat in (b, v):
            for row in mat:
                row[p], row[q] = c*row[p]-s*row[q], s*row[p]+c*row[q]
        for j in range(n):
            b[p][j], b[q][j] = c*b[p][j]-s*b[q][j], s*b[p][j]+c*b[q][j]
    else:
        raise AssertionError("Jacobi did not converge")
    for col in range(n):
        for i in range(n):
            close(sum(a[i][j]*v[j][col] for j in range(n)), b[col][col]*v[i][col])
    return [b[i][i] for i in range(n)], v


def complex_gram(k, mu, nu):
    m = len(nu)
    g = [[sum(w*row[y].conjugate()*row[z] for w, row in zip(mu, k))
          *sqrt(nu[y]*nu[z]) for z in range(m)] for y in range(m)]
    return ([list(map(lambda x: x.real, row))+[-x.imag for x in row] for row in g]+
            [[x.imag for x in row]+[x.real for x in row] for row in g])


def check_complex_matrices():
    # Dense complex cubic and quartic crossing terms, unequal real scales.
    rng = Random(271828)
    n, m = 8, 4
    U, V = [1/n]*n, [1/m]*m
    for d in (3, 4):
        cross = [i for i in range(n*m) if i % n and i // n and popcount(i) <= d]
        for rep in range(5):
            terms = [(i, rng.uniform(-7, 7)*(1+rep)) for i in cross]
            def value(x, y):
                bits = x + n*y
                return sum(c for i, c in terms if bits & i == i)
            k = [[cmath.exp(1j*value(x, y)) for y in range(m)] for x in range(n)]
            # Fixed row or column leaves a real polynomial of degree <=d-1.
            for p, q in ((n, m), (m, n)):
                for a, b in product(range(q), repeat=2):
                    vals = [(value(i, a)-value(i, b) if p == n else value(a, i)-value(b, i))
                            for i in range(p)]
                    for i in range(p.bit_length()-1):
                        for j in range(p):
                            if j & (1 << i):
                                vals[j] -= vals[j ^ (1 << i)]
                    assert all(abs(x) < 1.e-10 for i, x in enumerate(vals) if popcount(i) >= d)
            ev, vec = jacobi(complex_gram(k, U, V))
            close(sum(ev), 2)
            assert min(ev) > -1.e-10
            for t in (.10, .33, .57, .84):
                large = [j for j, e in enumerate(ev) if e >= t*t]
                proj = [[sum(vec[i][l]*vec[j][l] for l in large)
                         for j in range(m)] for i in range(2*m)]
                P = [[complex(proj[i][j], proj[m+i][j]) for j in range(m)] for i in range(m)]
                for i in range(m):
                    assert sum(abs(x) for x in P[i]) <= 1/t+1.e-9
                    for j in range(m):
                        close(P[i][j], P[j][i].conjugate())
                        close(sum(P[i][l]*P[l][j] for l in range(m)), P[i][j])
                res = [[row[j]-sum(row[l]*P[l][j] for l in range(m))
                        for j in range(m)] for row in k]
                eta = t**4
                mu = list(map(float, perturbed(n, rep % n, eta/2)))
                nu = list(map(float, perturbed(m, rep % m, eta/2)))
                val0 = max(jacobi(complex_gram(res, U, V))[0])
                close(val0, max([e for e in ev if e < t*t]+[0.0]))
                val1 = max(jacobi(complex_gram(res, U, nu))[0])
                val2 = max(jacobi(complex_gram(res, mu, nu))[0])
                assert val1 <= val0+eta*(1+1/t)**2+1.e-9
                assert val2 <= val1+eta*(1+1/t)**2+1.e-9
    print("Complex cubic and quartic phases, spectral truncation (floating point) PASS")


def pois4(a):
    # e^(-rate) = a. Residues of the signed Poisson walk mod 4.
    den = 4*a.denominator**2
    x, y = a.denominator, a.numerator
    row = ((x+y)**2, x*x-y*y, (x-y)**2, x*x-y*y)
    assert sum(row) == den and min(row) >= 0
    assert row[0]-row[2] == den*a and row[0]+row[2]-2*row[1] == den*a*a
    return row, den


def poisson_test(shape, tensors, modulus):
    # T in units of 2pi/modulus. Integer probability numerators.
    I, J, K = shape
    params = [F(1, 2), F(2, 3), F(3, 5), F(1, 4), F(1, 3), F(3, 4)]
    def make_group(rates):
        nums = []
        den = 1
        for a in rates:
            row, n = pois4(a)
            if modulus == 2:
                row = (row[0]+row[2], row[1]+row[3])
            den *= n
            nums.append(row)
        vals = [(xx, prod(arr[x] for arr, x in zip(nums, xx)))
                for xx in product(range(modulus), repeat=len(nums))]
        assert sum(w for _, w in vals) == den
        return vals, den
    xx, dx = make_group(params[:I])
    yy, dy = make_group(params[I:I+J])
    zz, dz = make_group(params[I+J:I+J+K])
    triples = list(product(range(I), range(J), range(K)))
    hist = {}
    for x, a in xx:
        for y, b in yy:
            for z, c in zz:
                vec = tuple(x[i]*y[j]*z[k] % modulus for i, j, k in triples)
                hist[vec] = hist.get(vec, 0)+a*b*c
    real = [1, -1] if modulus == 2 else [1, 0, -1, 0]
    imag = [0, 0] if modulus == 2 else [0, 1, 0, -1]
    count = 0
    for tensor in tensors:
        count += 1
        direct = im = 0
        for v, mass in hist.items():
            residue = sum(x*y for x, y in zip(v, tensor)) % modulus
            direct += real[residue]*mass
            im += imag[residue]*mass
        assert im == 0 and 0 < direct <= dx*dy*dz
        # Slice z, use the conditional characteristic function on x.
        fs = []
        for z, prob in zz:
            num = 0
            for y, b in yy:
                coeff = [0]*I
                for (i,j,k), value in zip(triples, tensor):
                    coeff[i] += value*y[j]*z[k]
                char = prod(params[i]**(1-real[u % modulus]) for i, u in enumerate(coeff))
                num += b*char
            fs.append((num/dy, F(prob, dz)))
        assert sum(val*w for val, w in fs) == F(direct, dx*dy*dz)
        for cut in (F(1, 4), F(1, 2), F(3, 4)):
            assert sum(w for val, w in fs if val >= cut)*(1-cut) >= F(direct, dx*dy*dz)-cut
    return count


def check_poisson():
    rng = Random(912)
    count = poisson_test((1, 2, 2), product(range(4), repeat=4), 4)
    count += poisson_test((2, 2, 2), product(range(2), repeat=8), 2)
    count += poisson_test((2, 2, 2), [tuple(rng.randrange(4) for _ in range(8))
                                      for _ in range(18)], 4)
    # Nonlattice coefficients. Truncate independent Poisson counts, with
    # omitted mass bounded by a geometric series from count r+1 onward.
    r, rate = 14, .5
    mass = {}
    for j in range(r+1):
        w = exp(-rate)*rate**j/factorial(j)
        for k in range(j+1):
            val = 2*k-j
            mass[val] = mass.get(val, 0)+w*comb(j, k)/2**j
    tail = exp(-rate)*rate**(r+1)/factorial(r+1)/(1-rate/(r+2))
    assert 3*tail < 1.e-15
    for theta in (pi, .93, -sqrt(2), 12.8):
        total = sum(a*b*c*cmath.exp(1j*theta*x*y*z) for x, a in mass.items()
                    for y, b in mass.items() for z, c in mass.items())
        comp = sum(a*b*exp(-rate*(1-cos(theta*x*y)))
                   for x, a in mass.items() for y, b in mass.items())
        close(total, comp, 3.e-13)
        if theta == pi:
            q = (1-exp(-1))/2
            close(total, 1-2*q**3)
        assert 0 < total.real <= 1+1.e-12
    for _ in range(24):
        # A two-coordinate first group, with arbitrary phases missing
        # one of the three blocks.
        a, b = rng.uniform(-7, 7), rng.uniform(-10, 10)
        fx, fy, fz = [[cmath.exp(1j*rng.uniform(-6, 6)) for i in range(l)]
                      for l in (4, 8, 8)]
        col = lambda x: a*(x & 1)+b*(x >> 1)
        avg = sum(fx[2*y+z]*fy[2*x+z]*fz[2*x+y]*cmath.exp(1j*col(x)*y*z)
                  for x, y, z in product(range(4), range(2), range(2)))/16
        box = sum(cmath.exp(1j*(col(x)-col(xx))*(y-yy)*(z-zz))
                  for x, xx in product(range(4), repeat=2)
                  for y, yy, z, zz in product(range(2), repeat=4))/256
        upper = sum(u*v*exp(-.5*(2-cos(a*y*z)-cos(b*y*z)))
                    for y, u in mass.items() for z, v in mass.items())
        assert abs(box.imag) < 1.e-12 and abs(avg)**8 <= box.real+1.e-12 <= upper+2.e-12
    print(f"Three-way signed-Poisson kernel, {count} exact tensors, box averages PASS")


def binom_sum(n, k):
    return sum(comb(n, j) for j in range(min(n, k)+1))


def check_switch():
    for m in range(1, 7):
        size = 1 << m
        # Reduction of X-X' mod 2 is bitwise XOR. Count each difference.
        assert all(sum((u ^ v) == w for u, v in product(range(size), repeat=2)) == size
                   for w in range(size))
        odd = sum(parity(x & y) for x, y in product(range(size), repeat=2))
        assert odd == size
        for k in range(1, 5):
            ns = 1 << k
            switch_mean = sum((size*size if parity(z) == 1 else odd)
                              for z in range(ns))
            assert F(switch_mean, ns*size*size) == F(size+1, 2*size)
            # Explicitly enumerate all switch differences.
            diff = sum((size*size if parity(z ^ w) == 1 else odd)
                       for z in range(ns) for w in range(ns))
            assert F(diff, ns*ns*size*size) == F(size+1, 2*size)
            rate = exp(-1)
            q, qk = (1-rate)/2, (1-rate**k)/2
            close(sum(comb(k, j)*q**j*(1-q)**(k-j) for j in range(1, k+1, 2)), qk)
            pois = 1-qk+qk*(1-2*q*q)**m
            assert pois >= .5 and (k > 1 or pois >= exp(-.5))
        gram_num = [[size + sum(parity(x & y)*parity(x & yp) for x in range(size))
                     for yp in range(size)] for y in range(size)]
        for i in range(size):
            for y in range(size):
                assert sum(gram_num[y][z]*parity(z & i) for z in range(size)) == (
                    size+(size*size if i == 0 else 0))*parity(y & i)
        # Distance measured in pi/4 units, allowing centers off the binary grid.
        for _ in range(20):
            c = [(_*11+7*j) % 8 for j in range(m)]
            near = sum(int(2 < v < 6) << i for i, v in enumerate(c))
            costs = []
            for x in range(size):
                cost = sum(min((a-4*((x >> j) & 1)) % 8, (4*((x >> j) & 1)-a) % 8)**2
                           for j, a in enumerate(c))
                assert cost >= 4*popcount((x ^ near))
                costs.append(cost)
            for r in range(4*m+1):
                assert sum(w <= r for w in costs) <= binom_sum(m, r//4) <= (m+1)**(1+r//4)
        for t in range(1, 4):
            total = t**3
            mono = sum(a == b == c for a, b, c in product(range(t), repeat=3))
            assert F((total-mono)**m, total**m) == (1-F(1, t*t))**m
    # Every restriction on fewer than min(k,m) coordinates has a
    # nonzero third mixed difference mod 2, both k=1 and multiple switches.
    for k, m in ((1, 3), (2, 3), (3, 3), (4, 4)):
        n = k+2*m
        def qbit(bits):
            return (popcount((bits & mask(k))) *
                    popcount(((bits >> k) & (bits >> (k+m)) & mask(m)))) % 2
        for r in range(min(k, m)):
            for s in combinations(range(n), r):
                w = next(i for i in range(k) if i not in s)
                j = next(j for j in range(m) if k+j not in s and k+m+j not in s)
                for answers in product((0,1), repeat=r):
                    p = sum(b << i for b, i in zip(answers, s))
                    assert sum(qbit(p | (a << w) | (b << (k+j)) | (c << (k+m+j)))
                               for a,b,c in product(range(2), repeat=3)) % 2 == 1
    print("Single and parity switches, Gram spectrum, torus packing and restrictions PASS")


def sign(v):
    return 1 if v >= 0 else -1


def inner(x, y):
    return sum(a*b for a, b in zip(x, y))


def integer_vertex(rows, initial):
    """Construct the specific feasible vertex from Section 4 by exact elimination."""
    v = [F(x) for x in initial]
    dim = len(v)
    assert min(inner(r, v) for r in rows) >= 1
    basis = {}
    for _ in range(dim+1):
        slack = [inner(row, v)-1 for row in rows]
        assert min(slack) >= 0
        for i, row in enumerate(rows):
            if slack[i] != 0:
                continue
            reduced = list(map(F, row))
            for k, old in basis.items():
                if reduced[k]:
                    reduced = [u-reduced[k]*z for u, z in zip(reduced, old)]
            piv = next((k for k, y in enumerate(reduced) if y), None)
            if piv is not None:
                basis[piv] = [w/reduced[piv] for w in reduced]
        if len(basis) == dim:
            # A common denominator dividing the absolute determinant suffices.
            scale = 1
            for x in v:
                scale = scale // gcd(scale, x.denominator) * x.denominator
            ans = [int(x*scale) for x in v]
            assert max(map(abs, ans)) <= factorial(dim)
            assert min(inner(row, ans) for row in rows) >= 1
            return ans
        direction = [F(0)]*dim
        direction[next(i for i in range(dim) if i not in basis)] = F(1)
        for i, row in reversed(basis.items()):
            direction[i] = -inner(row, direction)
        slope = [inner(row, direction) for row in rows]
        if min(slope) >= 0:
            slope, direction = [-c for c in slope], [-c for c in direction]
        step = min(s/(-w) for s, w in zip(slack, slope) if w < 0)
        assert step > 0
        v = [x+step*y for x, y in zip(v, direction)]
    raise AssertionError("vertex did not terminate")


def char(j, m):
    return cmath.exp(2j*pi*(j % m)/m)


def check_thresholds():
    # Integer vertex reduction with exact ties, signs, irregular weights.
    rng = Random(1037)
    for n, d in ((1, 3), (3, 3), (4, 3), (5, 3), (4, 4)):
        mon = [i for i in range(1 << n) if popcount(i) <= d]
        rows = [[int(x & u == u) for u in mon] for x in range(1 << n)]
        D = len(mon)
        for trial in range(3):
            raw = [0 if trial == 0 else rng.randrange(-9, 10)*
                   (1 << ((i*101+23) % 180 if trial == 2 else 0)) for i in range(D)]
            raw[0] = 0
            values = [inner(row, raw) for row in rows]
            assert 0 in values
            lab = [sign(v) for v in values]
            signed = [[f*x for x in row] for row, f in zip(rows, lab)]
            start = [2*x for x in raw]
            start[0] += 1
            fixed = integer_vertex(signed, start)
            vals = [inner(row, fixed) for row in rows]
            W = D*factorial(D)
            assert all((1 if x % (2*W+1) <= W else -1) == f for x, f in zip(vals, lab))
            assert max(map(abs, vals)) <= W and all(vals)
        assert 3+2*log(W) <= 2**(8*d*height(n))
    for W in (1, 2, 3, 6, 13, 29, 101):
        m = 2*W+1
        f = [1 if j <= W else -1 for j in range(m)]
        hat = [sum(x*char(-j*i, m) for i, x in enumerate(f))/m for j in range(m)]
        for j in range(1, m):
            assert abs(hat[j]) <= 2/(m*sin(pi*j/m))+1.e-12 <= 1/min(j, m-j)+2.e-12
        assert sum(map(abs, hat)) <= 3+2*log(W)+1.e-10
        for x in range(-W, W+1):
            close(sum(c*char(x*j, m) for j, c in enumerate(hat)), sign(x))
    # Direct cubic threshold and complex-phase tests on the actual small generators.
    cases = [
        (6, 3, lambda x: x[0]*x[1]*x[2]+x[3]*x[4]*x[5]),
        (6, 3, lambda x: x[0]*(x[1]*x[2]+x[3]*x[4])+x[5]-1),
        (7, 3, lambda x: (x[0]+x[1]+x[2]-1)*(x[3]*x[4]-x[5]*x[6])),
        (7, 3, lambda x: (1 << 180)*(x[0]*x[1]*x[2]+1)+F(x[3]*x[4]*x[5]-x[6], 1 << 90)),
        (8, 3, lambda x: sum(((-1)**i)*F(x[i]*x[i+1]*x[i+2], 1 << (11*i))
                            for i in range(6))),
        (8, 4, lambda x: (x[0]*x[1]+x[2]*x[3])*(x[4]*x[5]+x[6]*x[7])),
        (8, 5, lambda x: sum(x)**5-4*sum(x)**3),
        (5, 3, lambda x: 0),
    ]
    for n, d, f in cases:
        g = Threshold(n, d, 3)
        exact = [f(x) for x in product((-1, 1), repeat=n)]
        sampled = [f(signs(g.bits(j), n)) for j in range(1 << g.length)]
        assert sorted(sampled) == sorted(exact)
        for tie in (-1, 1):
            def mean(seq):
                return F(sum(sign(x) if x else tie for x in seq), len(seq))
            assert abs(mean(exact)-mean(sampled)) <= F(1, 8)
        close(sum(char(int(x), 67) for x in exact), sum(char(int(x), 67) for x in sampled))
    print("Exact threshold vertices, Fourier signs, irregular weights, ties and mixed degrees PASS")


def check_triples():
    for m in range(1, 101):
        vals = [m-2*j for j in range(m+1)]
        ways = [comb(m, j) for j in range(m+1)]
        uniform = F(sum(c*sign(v) for c, v in zip(ways, vals)), 1 << m)
        conditioned = F(sum(ways[j]*sign(vals[j]) for j in range(0, m+1, 2)), 1 << (m-1))
        k = m//2
        atom = F(comb(2*k, k), 4**k)
        if k:
            assert 4*k*atom*atom >= 1
        if m % 2:
            assert uniform == 0 and conditioned-uniform == (-1)**k*atom
        else:
            assert uniform == atom
        if m <= 5:
            histogram = [0]*(m+1)
            counts = [0]*(1 << (3*m))
            for x in range(1 << (3*m)):
                b = sum(parity((x >> (3*i)) & 7) for i in range(m))
                histogram[(m-b)//2] += 1
                counts[x] = int(parity(x) == 1)
            assert histogram == [4**m*c for c in ways]
            spec = fwht(counts)
            assert spec[0] == spec[-1] == 1 << (3*m-1)
            assert not any(spec[1:-1])
            # Phase and threshold are exponentials and signs of products,
            # also when sign +1 is encoded by the first bit rather than the second.
            for theta in (pi/2, -.271, 1.04):
                close(sum(c*cmath.exp(1j*theta*v) for c, v in zip(histogram, vals))
                      /sum(histogram), cos(theta)**m)
        if m < 16:
            for r in range(m):
                assert sum((-1)**j*c*(m-2*j)**r for j, c in enumerate(ways)) == 0
    print("Disjoint triples, central atoms, full parity conditioning and moments PASS")


# ---------- Exact polynomials, Gaussian contractions, and restrictions ----------

def plus(*ps):
    out = {}
    for p in ps:
        for a, v in p.items():
            out[a] = out.get(a, 0)+v
    return {a: v for a, v in out.items() if v}


def scale(p, c):
    return {a: v*c for a, v in p.items() if v*c}


def times(p, q):
    result = {}
    for a, v in p.items():
        for b, w in q.items():
            c = tuple(x+y for x, y in zip(a, b))
            result[c] = result.get(c, 0)+v*w
    return {a: v for a, v in result.items() if v}


def deriv(p, i):
    return {a[:i]+(a[i]-1,)+a[i+1:]: v*a[i] for a, v in p.items() if a[i]}


def eval_poly(p, x):
    return sum(c*prod(xx**aa for xx, aa in zip(x, a) if aa) for a, c in p.items())


def nrm(p):
    return sum(v*v for v in p.values())


def influences(p, n):
    return [nrm(deriv(p, i)) for i in range(n)]


def restrict(p, i, value):
    return plus(*[{a[:i]+(0,)+a[i+1:]: v*value**a[i]} for a, v in p.items()])


def sample_poly(n, d):
    return {a: (1 if bits % 3 else -1)*(1+bits % 5)
            for bits, a in enumerate(product(range(2), repeat=n)) if sum(a) <= d}


@lru_cache(None)
def normal_moment(k):
    if k % 2:
        return 0
    return prod(range(1, k, 2))


def product_mean(p, law):
    # law -1 denotes a sign and nonnegative labels denote Gaussian buckets.
    total = 0
    for a, v in p.items():
        if any(e % 2 and l == -1 for e, l in zip(a, law)):
            continue
        total += v*prod(normal_moment(sum(e for e, b in zip(a, law) if b == l))
                        for l in set(law) if l >= 0)
    return total


def check_tree_moments():
    for n in (2, 3, 4, 5):
        d = min(4, n)
        p = sample_poly(n, d)
        p2 = times(p, p)
        p4 = times(p2, p2)
        N = nrm(p)
        assert sum(influences(p, n)) <= d*N
        for b in range(1 << n):
            types = [j if (b >> j) & 1 else -1 for j in range(n)]
            assert product_mean(p2, types) == N
            assert product_mean(p4, types) <= sum(3**sum(a)*c*c for a, c in p.items())**2 <= 9**d*N*N
        # A small threshold permits both active and frozen nodes.
        for tau in (F(1, 3), F(3, 5), F(7, 8)):
            frontier = [(F(1), p, False)]
            spent = F(0)
            for step in range(n):
                next_level = []
                for weight, q, frozen in frontier:
                    I = influences(q, n)
                    i = I.index(max(I))
                    if frozen or I[i] <= tau*nrm(q):
                        next_level.append((weight, q, True))
                    else:
                        spent += weight*nrm(q)*tau
                        pair = [restrict(q, i, a) for a in (-1, 1)]
                        assert sum(nrm(l) for l in pair) == 2*nrm(q)
                        assert sum(sum(influences(l, n)) for l in pair) == 2*(sum(I)-I[i])
                        next_level.extend((weight/2, l, False) for l in pair)
                frontier = next_level
                assert sum(w*nrm(l) for w, l, _ in frontier) == N
                assert sum(w*nrm(l)**2 for w, l, _ in frontier) <= product_mean(p4, [-1]*n)
                active = sum(w*nrm(l) for w, l, f in frontier if not f)
                assert d*N >= spent >= tau*(step+1)*active
            assert all(max(influences(l, n)) <= tau*nrm(l) for _, l, _ in frontier)
    # Interpolate exactly on rational points of the unit circle. For
    # z(t)=(1+it)/(1-it), |z(t)-z(u)|=2|t-u|/sqrt((1+t^2)(1+u^2)).
    def point(t):
        return ((1-t*t)/(1+t*t), 2*t/(1+t*t))
    def norm(z):
        return z[0]**2+z[1]**2
    def sub(u, v):
        return u[0]-v[0], u[1]-v[1]
    def mult(u, v):
        return u[0]*v[0]-u[1]*v[1], u[0]*v[1]+u[1]*v[0]
    def divide(u, v):
        r, i = mult(u, (v[0], -v[1]))
        return r/norm(v), i/norm(v)
    for d in range(1, 9):
        l = 2*d+1
        for arc in (F(1, 12), F(1, 3), F(1, 2)):
            zs = [point(2*arc*k/l) for k in range(l)]
            assert all(norm(x) == 1 for x in zs)
            assert min(norm(sub(a,b)) for a, b in combinations(zs, 2)) >= (2*arc/l)**2
            def poly(z):
                result = (z[0]**d+F(3, 10)*z[1]**(d-1)-F(1, 2), F(0))
                for _ in range(d):
                    result = mult(result, z)
                return result
            for z in (point(F(-1)), point(F(4)), (F(-1), F(0))):
                est = (F(0), F(0))
                for x in zs:
                    num, den = (F(1), F(0)), (F(1), F(0))
                    for y in zs:
                        if x != y:
                            num = mult(num, sub(z, y))
                            den = mult(den, sub(x, y))
                    term = mult(poly(x), divide(num, den))
                    est = (est[0]+term[0], est[1]+term[1])
                assert est == poly(z)
                assert norm(est) <= (l/arc)**(4*d)*l*l*max(norm(poly(x)) for x in zs)
    print("Multilinear moments, influence martingale and circle interpolation PASS")


def bucket_polynomial(p, H, m, remove):
    # Variables: original signs, followed by bucket variables.
    result = {}
    for a, c in p.items():
        exps = tuple(sum(e for i, e in enumerate(a) if H[i] == l) for l in range(m))
        repeated = max(exps) > 1
        if remove == repeated:
            result[a+exps] = c
    return result


def check_buckets():
    for n, d, m in ((3, 3, 2), (4, 3, 3), (4, 4, 2)):
        p = sample_poly(n, d)
        N = nrm(p)
        I = influences(p, n)
        denom = m**n
        avg_sq = 0
        deletion = [0, 0]
        for H in product(range(m), repeat=n):
            J = [sum(I[i] for i in range(n) if H[i] == l) for l in range(m)]
            assert sum(J) <= d*N
            avg_sq += sum(x*x for x in J)
            removed = bucket_polynomial(p, H, m, True)
            keep = bucket_polynomial(p, H, m, False)
            for use_z in range(2):
                law = [-1]*n+(list(range(m)) if use_z else [-1]*m)
                deletion[use_z] += product_mean(times(removed, removed), law)
            for k in range(m):
                b = deriv(keep, n+k)
                assert nrm(b) <= J[k]
                b2 = times(b, b)
                b4 = times(b2, b2)
                types = [-1]*n+list(range(k))+[-1]*(m-k)
                assert product_mean(b2, types) == nrm(b)
                assert product_mean(b4, types) <= (3**(2*d)*J[k])**2
        assert avg_sq*m == denom*(sum(I)**2+(m-1)*sum(x*x for x in I))
        assert avg_sq*m <= denom*(m*d*max(I)*N+d*d*N*N)
        assert max(deletion)*m <= denom*d*d*(2*d)**d*N
    print("Collision deletion, (20), bucket coefficients and mixed moments PASS")


def covariance_moments(D, t):
    """Exact E x^a and derivative at covariance I + tD via Gaussian pairing."""
    @lru_cache(None)
    def wick(a):
        if not any(a):
            return F(1), F(0)
        if sum(a) % 2:
            return F(0), F(0)
        i = next(i for i, c in enumerate(a) if c)
        b = list(a)
        b[i] -= 1
        w = dw = F(0)
        for j, c in enumerate(b):
            if c:
                b[j] -= 1
                z, dz = wick(tuple(b))
                b[j] += 1
                cov = int(i == j) + t*D[i][j]
                w += c*cov*z
                dw += c*(cov*dz + D[i][j]*z)
        return w, dw
    def mean(p, diff=0):
        return sum(c*wick(a)[diff] for a, c in p.items())
    return mean


def Dmatrix(H, sig):
    return tuple(tuple(sig[i]*sig[j]*int(i != j and H[i] == H[j])
                       for j in range(len(sig))) for i in range(len(sig)))


def contractions(p, D):
    n = len(D)
    v = [deriv(p, i) for i in range(n)]
    q = plus(*(scale(times(v[i], v[j]), D[i][j]) for i in range(n)
               for j in range(n) if D[i][j]))
    w = plus(*(scale(deriv(v[i], j), D[i][j]) for i in range(n)
               for j in range(n) if D[i][j]))
    return q, w


def check_covariance():
    checks = 0
    for n, d in ((3, 2), (3, 3), (4, 4)):
        p = sample_poly(n, d) if n == 3 else {(1,1,1,1):3, (0,0,0,1):-2, (1,1,0,0):1, (0,1,1,0):-1}
        pp = {a: abs(x) for a, x in p.items()}
        N, M = nrm(p), (24*d)**d
        p2 = times(p, p)
        # psi(P)=P^2 and P^3 are valid tests of the differential identity
        # (not the bounded sign sandwiches).
        tests = [(p2, scale(p, 2), {(0,)*n: 2}), (times(p2, p), scale(p2, 3), scale(p, 6))]
        X = list(product((-1, 1), repeat=n))
        hashes = list(product(range(2), repeat=n))
        for t in (F(0), F(9, 25), F(1)):
            lhs = [F(0), F(0)]
            rhs = [F(0), F(0)]
            cache = {}
            for H, sig in product(hashes, X):
                D = Dmatrix(H, sig)
                if D not in cache:
                    E = covariance_moments(D, t)
                    v, w = contractions(p, D)
                    for f, df, ddf in tests:
                        assert 2*E(f, 1) == E(times(v, ddf))+E(times(w, df))
                        checks += 1
                    cache[D] = E(times(v, v)), E(times(w, w))
                for k in range(2):
                    lhs[k] += cache[D][k]
            for sig in X:
                D = Dmatrix((0,)*n, sig)
                E = covariance_moments(D, t)
                v, w = contractions(pp, D)
                rhs[0] += E(times(v, v))
                rhs[1] += E(times(w, w))
            for k in range(2):
                # The first off-diagonal collision costs a factor 1/2.
                assert 2*lhs[k] <= len(hashes)*rhs[k]
            assert rhs[0] <= len(X)*(M*(d*d+d)*N)**2
            assert rhs[1] <= len(X)*M*d**4*N
        # (23) on the common Gaussian mixture, with signs averaged first
        # by enumeration and Gaussian moments evaluated conditionally.
        for k in range(3):
            lhs = F(0)
            for sig in X:
                if k == 0:
                    q = p
                elif k == 1:
                    q = plus(*(scale(deriv(p, i), sig[i]) for i in range(n)))
                else:
                    _, q = contractions(p, Dmatrix((0,)*n, sig))
                q2 = times(q, q)
                E = covariance_moments(Dmatrix((0,)*n, sig), F(9, 25))
                lhs += E(times(q2, q2))
            assert lhs <= len(X)*(M*d**(2*k)*N)**2
    assert checks == 336
    print(f"Gaussian interpolation ({checks} exact identities), contractions and marked derivatives PASS")


def check_shared_signs():
    """Test the equality case of (22) and the effect of resampling outer signs."""
    for d in (3, 4):
        signs_d = list(product((-1, 1), repeat=d))
        hashes = [tuple(mul(slope, i, 2) ^ shift for i in range(d))
                  for slope, shift in product(range(4), repeat=2)]
        assert sum(len(set(H)) == 1 for H in hashes) == 4
        assert sum(len(set(H)) == d for H in hashes) == 12
        p = {(1,)*d: 1}
        actual, shared, fresh = [0, 0], [0, 0], [0, 0]
        for sig in signs_d:
            common = Dmatrix((0,)*d, sig)
            moment = covariance_moments(common, F(1))
            for j, v in enumerate(contractions(p, common)):
                shared[j] += moment(times(v, v))
            for outer in signs_d:
                for j, v in enumerate(contractions(p, Dmatrix((0,)*d, outer))):
                    fresh[j] += moment(times(v, v))
            for H in hashes:
                D = Dmatrix(H, sig)
                hashed_moment = covariance_moments(D, F(1))
                for j, v in enumerate(contractions(p, D)):
                    actual[j] += hashed_moment(times(v, v))
        for j, power in enumerate((4*d-4, 2*d-4)):
            assert shared[j] == len(signs_d)*(d*(d-1))**2*normal_moment(power)
            assert 4*actual[j] == len(hashes)*shared[j]
            assert len(signs_d)*shared[j] == comb(d, 2)*fresh[j]
    print("Shared signs in (22), equality and resampling factors 3 and 6 PASS")


def check_paths():
    # A variable-depth path on six coordinates and three buckets.
    n, m = 6, 3
    xy = list(product((-1, 1), repeat=n))
    buckets = list(product((-1, 1), repeat=m))
    hashes = [tuple((a*(i%3)+b*(i//3)+c) % 3 for i in range(n))
              for a, b, c in product(range(3), repeat=3)]
    for i, j in combinations(range(n), 2):
        counts = [(H[i], H[j]) for H in hashes]
        assert all(counts.count(pair) == 3 for pair in product(range(m), repeat=2))
    def branch(x):
        if x[0] < 0:
            return ((0, -1),)
        if x[1] < 0:
            return ((0, 1), (1, -1))
        return ((0, 1), (1, 1), (3, x[3]))
    paths = sorted(set(map(branch, xy)))
    leaves = {}
    for path in paths:
        tail = [i for i in range(n) if i not in dict(path)]
        d = 3
        p = sample_poly(len(tail), d)
        values = {x:eval_poly(p, x) for x in product((-1, 1), repeat=len(tail))}
        leaves[path] = tail, values, nrm(p)
        assert sum(branch(x) == path for x in xy)*(1 << len(path)) == len(xy)
    price = {p: 0 for p in paths}
    colls = {p: 0 for p in paths}
    for H in hashes:
        good = [p for p in paths if len({H[i] for i, _ in p}) == len(p)]
        for path in paths:
            colls[path] += path not in good
        for sig in xy:
            def output(y):
                return tuple(sig[i]*y[H[i]] for i in range(n))
            actual = [(y, branch(output(y))) for y in buckets]
            bad = sum(p not in good for _, p in actual)
            assert F(bad, len(buckets)) == sum(F(1, 1 << len(p)) for p in paths if p not in good)
            for path in good:
                choices = [y for y, p in actual if p == path]
                tail, vals, _ = leaves[path]
                assert len(choices)*(1 << len(path)) == len(buckets)
                overwritten = []
                for y in buckets:
                    z = list(y)
                    for i, s in path:
                        z[H[i]] = sig[i]*s
                    z = tuple(z)
                    overwritten.append(z)
                    assert branch(output(z)) == path
                    diff = vals[tuple(sig[i]*y[H[i]] for i in tail)]-vals[tuple(sig[i]*z[H[i]] for i in tail)]
                    price[path] += diff*diff
                assert sorted(choices*(1 << len(path))) == sorted(overwritten)
    for path in paths:
        total = len(hashes)*len(xy)*len(buckets)
        assert colls[path]*m <= comb(len(path), 2)*len(hashes)
        assert price[path]*m <= total*4*3*len(path)*leaves[path][-1]
    assert max(price.values()) > 0 and max(colls.values()) > 0
    print("Adaptive hash path masses, overwritten bucket laws and (24) PASS")


def symbolic_budgets():
    """Polynomial slack certificates after d=1+x, a=1+y, h=1+z, p=1+w.

    A polynomial all of whose monomial coefficients are nonnegative
    is nonnegative at every nonnegative tuple. Analytic input inequalities,
    e.g. d <= 2^d, are established in the text.
    """
    one = {(0,0,0,0):1}
    d, a, h, p = [plus(one, {tuple(int(i == j) for i in range(4)):1})
                  for j in range(4)]
    d2 = times(d, d)
    u = plus(a, scale(d2, 64))
    du = times(d, u)
    k = times(d, h)
    # For N=2^h, the top or mask budget simplifies after cancellation
    # to 7(N-1) <= 8N. Also check the closed form of the degree recursion.
    N = {(0,0,0,1):1}
    assert plus(scale(N,8),scale(plus(N,scale(one,-1)),-7)) == plus(N,scale(one,7))
    step = plus(h, scale(one,3))
    b = plus(p, step)
    for k0 in range(15):
        assert b == plus(scale(p,4**k0),scale(step,(4**(k0+1)-1)//3))
        b = plus(scale(b,4), step)
    # Each row is an exponent difference (upper bound minus required cost).
    costs = [
        # (12): 3+4*k*(2^(2k)+1) <= 2^(4+3k) <= 2^(8k).
        (scale(k, 8), plus(scale(one, 4), scale(k, 3))),
        # (17) and (18): use 2d+1 <= 2^(2d) and 9 <= 16.
        (scale(du, 4), plus(scale(one, 3), scale(d, 5), u)),
        (scale(d, 12), plus(scale(one, 3), scale(d, 8))),
        (scale(u, 4), plus(scale(d, 12), u)),
        # (19) and (23): bound three summands each by a quarter
        # of the final constant, using (24*d)^d <= 2^(5*d^2).
        (scale(d2, 5), plus(scale(d, 4), d2)),
        (scale(d2, 16), plus(scale(one, 3), scale(d, 2), d2)),
        (scale(d2, 16), plus(scale(one, 3), scale(d, 6))),
        (scale(d2, 16), plus(scale(one, 3), scale(d2, 5), scale(d, 2))),
        # (25), including the factor of two for signs.
        (scale(du, 160), plus(one, scale(du, 136), u)),
        (scale(du, 80), plus(scale(one, 17), d, scale(du, 24+34), u)),
        (scale(du, 32), plus(scale(d2,16), scale(one, 18), scale(du,24), u)),
        (u, plus(a, scale(one, 5))),
    ]
    assert 7 < 2**3 and 10 <= 2**4
    for lhs, rhs in costs:
        residual = plus(lhs, scale(rhs, -1))
        assert all(c >= 0 for c in residual.values())
    # (4) after division by t^2: 9-1-2(1+t)^2 = 2(1-t)(3+t).
    t = {(1,0,0,0):1}
    assert plus(scale(one, 8), scale(times(plus(one,t), plus(one,t)), -2)) == (
        scale(times(plus(one,scale(t,-1)), plus(scale(one,3),t)),2))
    # (29) induction after clearing denominators: (2j+1)^2 >= 4j(j+1).
    assert plus(times(plus(scale(t,2),one),plus(scale(t,2),one)),
                scale(times(t,plus(t,one)),-4)) == one
    print("Symbolic parameter slacks and scalar identities PASS")


def main():
    symbolic_budgets()
    check_parameters()
    check_field()
    check_evaluator()
    check_spectral()
    check_complex_matrices()
    check_thresholds()
    check_triples()
    check_tree_moments()
    check_buckets()
    check_covariance()
    check_shared_signs()
    check_paths()
    check_poisson()
    check_switch()
    print("PASS")


if __name__ == "__main__":
    main()
