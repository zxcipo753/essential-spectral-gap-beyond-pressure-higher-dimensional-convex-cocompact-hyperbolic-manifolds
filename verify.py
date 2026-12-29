#!/usr/bin/env python3
"""Exact finite checks for the pressure gap and the comparison of pole orders.

The geometry at all scales, spectral continuation and theorems cited in the
paper are analytic inputs. This program does not compute a resonance spectrum.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial


def check(condition, label):
    if not condition:
        raise AssertionError(label)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def scale(a, x):
    return tuple(a * b for b in x)


def sphere(u):
    t = dot(u, u)
    return tuple(2 * x / (1 + t) for x in u) + ((1 - t) / (1 + t),)


def geometry():
    # Points on a possibly proper great sphere in the ambient sphere.
    count = 0
    for n in range(2, 8):
        for m in range(1, n + 1):
            u = tuple(F(i + 1, 2 * m + 5) if i < m else F(0) for i in range(n))
            v = tuple(F(-1, i + 2) if i < m else F(0) for i in range(n))
            x, y = sphere(u), sphere(v)
            b = sub(x, y)
            r2 = dot(b, b)

            def reflect(p):
                return sub(p, scale(2 * dot(b, p) / r2, b))

            check(dot(x, x) == dot(y, y) == 1, "stereographic normalization")
            check(reflect(x) == y and reflect(y) == x, "exchange")
            for j in range(m):
                unit = tuple(F(i == j) for i in range(n + 1))
                p = sub(unit, scale(x[j], x))
                q = reflect(p)
                check(dot(q, y) == 0 and all(vv == 0 for vv in q[m:n]),
                      "tangent map on the minimal sphere")
                check(dot(q, q) == dot(p, p) > 0, "isometry")
                # Differentiate 2(x-y)/|x-y|^2 in the second input.
                mixed = -2 * dot(p, q) / r2 + 4 * dot(p, b) * dot(q, b) / r2**2
                check(mixed == -2 * dot(p, p) / r2, "mixed derivative sign")
                count += 1
    return count


# Complex numbers as pairs of fractions, including exact unit phases.
ONE = (F(1), F(0))
ZERO = (F(0), F(0))


def mul(z, w):
    a, b = z
    c, d = w
    return a * c - b * d, b * c + a * d


def conj(z):
    return z[0], -z[1]


def csum(terms):
    x, y = ZERO
    for a, b in terms:
        x += a
        y += b
    return x, y


def unit_phase(t):
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def conditional_averaging():
    """Demodulated averaging with nonuniform weights and a product model."""
    size = 16
    weights = [F(j + 1, size * (size + 1) // 2) for j in range(size)]
    f = [(F(j - 4, 7), F(3 - j, 8)) for j in range(size)]
    for i in range(size):
        phase = [unit_phase(F(i * j + 2 * j + i, 131)) for j in range(size)]
        # (mass, index of representative, demodulated mean)
        nodes = [(weights[j], j, f[j]) for j in range(size)]
        depth = 0
        while len(nodes) > 1:
            out = []
            for start in range(0, len(nodes), 2):
                pair = nodes[start:start + 2]
                mass = sum(w for w, _, _ in pair)
                root = pair[depth % 2][1]
                avg = csum(scale(w / mass, mul(mul(phase[j], conj(phase[root])), val))
                           for w, j, val in pair)
                out.append((mass, root, avg))
            nodes = out
            depth += 1
        mass, root, avg = nodes[0]
        direct = csum(scale(weights[j], mul(phase[j], f[j])) for j in range(size))
        check(mass == 1 and mul(phase[root], avg) == direct, "telescoping")

    # A 2-by-2 block with phase angle below 1/2. After probability
    # normalization its Gram matrix has absolute row sums 100/101.
    half = unit_phase(F(1, 10))
    twist = mul(half, half)
    check(dot(half, half) == 1 and half[0] == F(99, 101), "unit phase")
    check(dot(sub(ONE, twist), sub(ONE, twist)) == F(40, 101)**2, "phase gap")
    rows = 0
    for depth in range(1, 5):
        labels = list(product((0, 1), repeat=depth))
        m = 2**depth
        phases = [ONE]
        for _ in range(depth):
            phases.append(mul(phases[-1], twist))
        matrix = [[scale(F(1, m), phases[dot(x, y[::-1])]) for y in labels]
                  for x in labels]
        for x, r in zip(labels, matrix):
            row_bound = F(0)
            for y, rr in zip(labels, matrix):
                g = csum(mul(z, conj(w)) for z, w in zip(r, rr))
                diffs = sum(a != b for a, b in zip(x, y))
                magnitude = F(1, m) * F(99, 101)**diffs
                check(dot(g, g) == magnitude**2, "Gram magnitude")
                row_bound += magnitude
            check(row_bound == F(100, 101)**depth < 1, "iterated Schur bound")
            rows += 1
    return size, rows


def contraction():
    count = 0
    dw = F(1, 32)
    for root_p, theta, ell in product([F(1, 2), F(1, 5), F(1, 1000)],
                                       [F(1), F(1, 4), F(1, 200)], [1, 4, 9]):
        p = root_p**2
        eta = theta * root_p / 128
        tau = p * theta**2 / 2048
        err = theta / 16
        check(err**2 == 8 * tau / p, "two error bounds")
        check(4 * tau / err**2 + p / 4 < p, "positive remaining mass")
        check(4 * err + 16 * eta / root_p == 3 * theta / 8 < theta,
              "four corner contradiction")
        k = ell
        while (1 + 4 * dw / eta) > F(16**k, 2):
            k += 1
        check((1 + 4 * dw / eta) / 16**k <= F(1, 2) <= 1 - tau, "Lipschitz reset")
        check(1 - p + p * (1 - tau)**2 <= 1 - p * tau < 1, "strict loss")
        for N in (90, 601, 1600, 10000):
            levels = list(range((N + 2) // 3, 2 * N // 3 + 1, k))
            check(abs(len(levels) - F(N, 3 * k)) <= 2, "block count")
            check(all(i + k <= 2 * N // 3 + k and N - i <= 2 * N // 3
                      for i in levels), "scale margins")
            check(all(N - a == N - b + k for a, b in zip(levels, levels[1:])),
                  "input coarsening")
            count += 1
    return count


def quantitative_dependence():
    """Test the geometric gain bound with a dyadic rational model.

    Fixed numerical prefactors here only model dimensional constants.
    Use a=b^2 and 2*delta=m so all powers are rational.
    """
    count = 0
    for a_exp, A_exp, m in product(range(1, 6), range(5), range(1, 13)):
        b = F(1, 2**a_exp)
        a = b**2
        A = F(2**A_exp)
        radius = a**2 / 128
        ell = 1
        while F(4, 16**ell) >= radius:
            ell += 1
        check(F(1, 16**ell) >= radius / 64, "least descendant depth")
        p = a**m / (16 * A**4)
        theta = a**2 / 32
        eta = theta * b**m / (4 * A**2 * 128)
        tau = p * theta**2 / 2048
        check(eta**2 == theta**2 * p / 128**2, "square-root mass dependence")
        check(p * tau == a**(2 * m + 4) / (2**29 * A**8), "power of A and a")
        k = ell
        while (1 + F(1, 8) / eta) > F(16**k, 2):
            k += 1
        check(k <= 8 * (1 + A_exp + 2 * a_exp), "sample logarithmic depth")
        count += 1
    return count


def rising(x, j):
    out = F(1)
    for i in range(j):
        out *= x + i
    return out


def radial_series():
    """Compare hypergeometric coefficients with the radial ODE."""
    count = 0
    for n in range(2, 11):
        for s in (F(1, 7), F(13, 5), F(-1, 5), F(151, 7)):
            prev = F(1)
            for j in range(1, 11):
                aj = (4**j * rising(s / 2, j) * rising((s + 1) / 2, j)
                      / (factorial(j) * rising(s + 1 - F(n, 2), j)))
                k = s + 2 * j
                residual = (k * (k + 1) - (n + 1) * k + s * (n - s)) * aj
                residual -= 4 * (k - 2) * (k - 1) * prev
                check(residual == 0, "radial series recurrence")
                prev = aj
                count += 1
    return count


def angular_coefficients():
    """Exact mixed derivatives in two trace-free (complex null) directions.

    Compare the coefficient of x^p y^q in
    (1 + A x + B y + (AB+E) x y)^(-s) via two binomial expansions.
    E is the mixed log derivative. Compare every power of E. The remaining
    monomials in A,B coincide. Interpolate in s with degree at most p+q.
    """
    count = 0
    for p, q in product(range(7), repeat=2):
        for s in range(1, p + q + 2):
            for j in range(min(p, q) + 1):
                direct = sum(F((-1)**(p + q - t) * rising(s, p + q - t) * comb(t, j),
                               factorial(p - t) * factorial(q - t) * factorial(t))
                             for t in range(j, min(p, q) + 1))
                separate = F((-1)**(p + q - j) * rising(s, j) *
                             rising(s + j, p - j) * rising(s + j, q - j),
                             factorial(j) * factorial(p - j) * factorial(q - j))
                check(direct == separate, "mixed derivative factorization")
                if j == 0:
                    leading = direct * factorial(p) * factorial(q)
                    prefactor = F((-1)**q, rising(s, p) * rising(s, q))
                    check(prefactor * leading == (-1)**p, "initial velocity sign")
                count += 1

    for exp_r in (F(3), F(7), F(29), F(100)):
        c, t = (exp_r + 1 / exp_r) / 2, (exp_r - 1 / exp_r) / 2
        # U=2c, U_x=-2t, U_y=2t along the geodesic.
        check(-1 + (t / c)**2 == -1 / c**2, "axial mixed log derivative")
        check(-2 / (2 * c) == -1 / c and 1 / c <= 2 / exp_r, "transverse decay")
    return count


def boost_words():
    """Enumerate reduced words for concrete groups in Section 6."""
    checked = 0
    # L=log(25) makes every Lorentz and Klein calculation rational.
    exp_L = F(25)
    c = (exp_L + 1 / exp_L) / 2
    t = (exp_L - 1 / exp_L) / 2
    cap = (exp_L - 1) / (exp_L + 1)
    check(2 * cap**2 > 1 and 1 - cap**2 <= F(1, 4), "disjoint closed caps")
    for d in (3, 4, 5):
        states = [(None, F(1), (F(0),) * d)]
        for j in range(1, 5):
            new = []
            for last, u, v in states:
                for i, sig in product(range(d), (-1, 1)):
                    if last == (i, -sig):
                        continue
                    a = c * u + sig * t * v[i]
                    w = v[:i] + (sig * t * u + c * v[i],) + v[i + 1:]
                    check(a**2 - dot(w, w) == 1, "Lorentz norm")
                    check(sig * w[i] > cap * a, "ping-pong cap")
                    check(a >= exp_L * u / 4 and a >= (exp_L / 4)**j, "growth")
                    check(2 * a <= exp_L**j + exp_L**(-j), "upper displacement")
                    check(c * a - sig * t * w[i] == u < a, "inverse descent")
                    new.append(((i, sig), a, w))
            check(len(new) == 2 * d * (2 * d - 1)**(j - 1), "reduced words")
            checked += len(new)
            states = new
    return checked


def strip_parameters():
    count = 0
    branches = set()
    cases = []
    for n, alpha in product(range(2, 13), [F(1, 5), F(1, 5000), F(1, 10**12), F(3)]):
        half = F(n, 2)
        # Include exact equality at both switching surfaces.
        values = {n * q for q in (F(1, 20), F(1, 2), F(50001, 100000), F(9, 10))}
        values.update((half + alpha / 4, half + alpha / 2, half + alpha,
                       n - 4 * alpha, n - 2 * alpha))
        cases.extend((n, d, alpha) for d in sorted(values) if 0 < d < n)
    for n, delta, alpha in cases:
        rho = 1 - min(F(1, 8), alpha / (2 * (n - delta)))
        beta = F(n, 2) - delta + alpha / 2
        eps = min(F(1, 2), alpha / 4)
        check(F(7, 8) <= rho < 1 and rho - F(2, 3) >= F(1, 12), "available levels")
        branches.add((beta > 0) - (beta < 0))
        check(0 < eps <= F(1, 2) and eps <= alpha / 4, "band margin")
        check(-F(n, 2) + rho * (n - delta) + alpha >= beta, "area conversion")
        y = delta - F(n, 2) - eps
        if beta > 0:
            check(y - (-beta + alpha / 8) == 3 * alpha / 8 - eps >= alpha / 8,
                  "strict margin at the closed edge")
        else:
            check(y >= alpha / 4 > 0, "physical sheet")
        re_s, re_z = F(n, 2) + y, y - F(n, 2)
        check(re_s == re_z + n == delta - eps > delta - 1, "band shift")
        # Complex s(n-s) for lambda=17+i*y.
        check(re_s * (n - re_s) + 17**2 == F(n * n, 4) + 17**2 - y**2
              and 17 * (2 * re_s - n) == 34 * y, "frequency normalization")
        count += 1
    check(branches == {-1, 0, 1}, "all signs of beta")
    return count


def obstruction():
    """Strict strip intersection after choosing a sufficiently small exponent."""
    count = 0
    for n, eps in product(range(2, 13), (F(1, 10000), F(1, 3), F(1), F(2))):
        margin = min(eps, F(1))
        delta = margin / (3 * (n + 1))
        eta = margin / 3
        lower = -n * delta - eta
        check(max(delta - eps, delta - 1) < lower < delta, "common nonreal strip")
        count += 1
    return count


def main():
    print("Tangent reflection checks", geometry())
    print("Exact demodulated rows and Gram row sums", conditional_averaging())
    print("Contraction and level schedules", contraction())
    print("Quantitative dependence checks", quantitative_dependence())
    print("Radial ODE coefficients", radial_series())
    print("Angular coefficient comparisons", angular_coefficients())
    print("Reduced boost words", boost_words())
    print("Strip parameter checks", strip_parameters())
    print("Nonuniformity strip checks", obstruction())
    print("PASS. Finite exact checks only. The spectral argument is analytic.")


if __name__ == "__main__":
    main()
