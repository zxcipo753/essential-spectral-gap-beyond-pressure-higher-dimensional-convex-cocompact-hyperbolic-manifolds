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
    """Check the exceptional mass, Lipschitz reset, and level schedules."""
    count = 0
    dw = F(1, 32)
    for p, theta in product([F(1), F(1, 4), F(1, 10**6)],
                            [F(1), F(1, 4), F(1, 200), F(1, 10**6)]):
        eta = theta / 128
        tau = p * theta**2 / 2048
        err = theta / 16
        check(4 * tau / err**2 + 2 * tau < p, "positive remaining mass")
        check(4 * err + 4 * eta == 9 * theta / 32 < theta,
              "two surviving columns")
        # A sample dimensional displacement constant, with b = theta.
        k = 2
        while F(1, 16**k) > theta / 256 or (1 + 4 * dw / eta) > F(16**k, 2):
            k += 1
        check((1 + 4 * dw / eta) / 16**k <= F(1, 2) <= 1 - tau, "Lipschitz reset")
        check(F(1, 64) + F(1, 16**k) <= F(1, 32), "cluster in one ball")
        for q in (F(0), F(1, 1000), F(1, 3), F(3, 4)):
            check(1 - q + q * (1 - tau)**2 <= 1 - q * tau <= 1, "split loss")
        for n, sigma in product((2, 5), (F(1, 3), F(2))):
            for dim in (sigma, F(n)):
                edge = dim / (dim + sigma)
                for rho in (edge, edge + (1 - edge)/100, (1 + edge)/2, F(1)):
                    g = rho * sigma - (1 - rho) * dim
                    if rho == edge:
                        check(g == 0, "strict threshold")
                        continue
                    u = g / (2 * rho - 1)
                    trim = g / (4 * (dim + sigma))
                    check(0 < u <= sigma and 0 < 2*trim <= (2*rho - 1)/4,
                          "scale window")
                    N = 10000
                    start, end = (1 - rho + trim)*N, (rho - trim)*N
                    i0 = -(-start.numerator // start.denominator)
                    i1 = end.numerator // end.denominator
                    levels = list(range(i0, i1 + 1))
                    check((2*rho - 1)*N/2 <= len(levels) <= 2*(2*rho - 1)*N,
                          "number of levels")
                    check(max(N - i0, i1) <= (rho - trim)*N, "scale margins")
                    classes = [levels[j::k] for j in range(k)]
                    check(sorted(i for row in classes for i in row) == levels,
                          "residue classes exhaust paired levels")
                    check(all(N - a == N - b + k for row in classes
                              for a, b in zip(row, row[1:])), "input coarsening")
                    check(sigma*(i1 + 1) - dim*i0 >= 3*g*N/4 - dim,
                          "available entropy in units of log S")
                    check((3*g*N/4 - g*N/4 - g*N/8) / len(levels) > u/6,
                          "allowance for missing scales before rounding")
                    count += 1
    return count


def energy_tree():
    """Exact finite tilted probabilities, entropy chain rule and split weights.

    Check log identities by exponentiating after clearing denominators.
    The factor (1-tau*q)^(-1) is the exact reciprocal split loss.
    """
    count = 0
    for nums in ((1, 2, 3, 4), (7, 1, 0, 2), (1, 0, 0, 0), (3, 3, 3, 3)):
        # Base masses proportional to (1,2,3,4), squared output values <= 1.
        base = [F(i, 10) for i in range(1, 5)]
        vals = [F(v, 10 * i) for i, v in enumerate(nums, 1)]
        Z = sum(b * v for b, v in zip(base, vals))
        P = [b * v / Z for b, v in zip(base, vals)]
        D = sum(nums)
        check(P == [F(m, D) for m in nums], "output tilt")
        entropy, chain, jensen = F(1), F(1), F(1)
        tau = F(1, 2048)
        for start in (0, 2):
            parent = sum(P[start:start + 2])
            if not parent:
                continue
            chain *= (1 / parent)**sum(nums[start:start + 2])
            for j in range(start, start + 2):
                if not nums[j]:
                    continue
                entropy *= (1 / P[j])**nums[j]
                chain *= (parent / P[j])**nums[j]
                jensen *= (vals[j] / Z)**nums[j]
        check(entropy == chain and jensen >= 1, "entropy chain and log Jensen")

        def split(indices):
            mass = sum(P[j] for j in indices)
            if len(indices) == 1 or not mass:
                return F(1)
            halves = [indices[:len(indices)//2], indices[len(indices)//2:]]
            w = [sum(P[j] for j in g) / mass for g in halves]
            q = 1 - max(w)
            total = sum(weight * (1 if j == w.index(max(w)) else (1 - tau)**2)
                        * split(g) for j, (weight, g) in enumerate(zip(w, halves)))
            return total / (1 - tau * q)

        check(0 < split(list(range(4))) <= 1, "weighted split induction")
        count += 1
    return count


def exceptional_cells():
    """Exact block averages with different bad rows on different paths."""
    count = 0
    base = F(31, 32)
    r = base**4
    for k, total in ((2, 11), (3, 14), (4, 17)):
        blocks = [list(range(a, min(a + k, total))) for a in range(0, total, k)]
        for path, parity in product(range(6), (0, 1)):
            # Weights in quarters. A zero includes the case of a bad cell.
            weights = [0 if (i+path) % 5 == 0 else (2*i+path) % 4 + 1
                       for i in range(total)]
            selected = blocks[parity::2]
            choices = list(product(*selected))
            average = F(0)
            for row in choices:
                check(all(j-i >= k for i, j in zip(row, row[1:])), "block stride")
                average += base**sum(weights[i] for i in row)
            exact, bound = F(1), F(1)
            for block in selected:
                exact *= sum(base**weights[i] for i in block) / len(block)
                bound *= 1 - (1-r) * sum(weights[i] for i in block) / (4*k)
            check(average / len(choices) == exact <= bound,
                  "independent block average and chord bound")
            count += 1
    return count


def quantitative_dependence():
    """Sample b, p, and p*theta^2. Model dimensional prefactors only."""
    count = 0
    for a_exp, A_exp, m in product(range(1, 6), range(5), range(1, 13)):
        root = F(1, 2**a_exp)
        a = root**2
        A = F(2**A_exp)
        b = a / 64
        # delta=m/2. Compare the ball of radius at/64 with radius 3t.
        p = root**m / (256**6 * A**2)
        check(p**2 <= (b / 3)**m / A**4, "slab mass lower bound")
        theta = b / 32
        tau = p * theta**2 / 2048
        check(tau == root**(m + 4) / (2**81 * A**2), "power of A and a")
        check(a / 32 - b == b and a / 64 + F(1, 16) < F(1, 8), "slab radii")
        count += 1
    return count


def principal_parts():
    """Test shifting a finite Laurent part and the regularized recurrence."""
    count = 0
    for n in range(2, 11):
        for s in (F(1, 3), F(n, 2), F(n, 2) - 1, F(n, 2) - 2, F(-1, 2)):
            if s <= -1 or s == 0:
                continue
            C = s + 1 - F(n, 2)
            zero = int(C.denominator == 1 and C <= 0)
            for length in range(7):
                # A holomorphic unit 1+2u times u^zero on a pole of this order.
                out = {}
                for j in range(1, length + 1):
                    for degree, coeff in ((zero, 1), (zero + 1, 2)):
                        if j > degree:
                            out[j - degree] = out.get(j - degree, 0) + coeff * (-1)**j
                check(max((i for i, val in out.items() if val), default=0)
                      == max(0, length - zero), "nilpotency index after shift")
                count += 1
            check(all(rising(s, p) for p in range(9)), "angular denominators")
            if zero:
                # Here 1/Gamma(C+j) is zero or the reciprocal of a factorial.
                prev = F(0)
                for j in range(10):
                    term = (F(0) if C + j <= 0 else
                            rising(s, 2 * j) / (factorial(j) * factorial(int(C + j - 1))))
                    if j:
                        check(j * (C + j - 1) * term ==
                              (s + 2*j - 2) * (s + 2*j - 1) * prev,
                              "regularized radial coefficient")
                    prev = term
    return count


def rising(x, j):
    out = F(1)
    for i in range(j):
        out *= x + i
    return out


def zero_parameter():
    """Taylor cancellation at zero and the mixed logarithmic derivative."""
    count = 0
    for p in range(9):
        r = min(1, p)
        check(rising(F(1), p-r) == factorial(p-r), "unit at zero")
        for s in (F(-1, 3), F(1, 7), F(2)):
            check(rising(s, p) == rising(s, r) * rising(s+r, p-r),
                  "reduction to linear tests")
            count += 1
    # U(x,y) = 1 + A*x + B*y + (A*B+E)*x*y at the origin.
    # Direct coefficient of x*y in U^(-s) plus s E has a double zero.
    for a, b, e in product((F(1), F(-2, 5)), (F(0), F(3)), (F(0), F(-1, 7))):
        for s in (F(-1, 5), F(0), F(3, 4)):
            mixed = -s*(a*b + e) + s*(s+1)*a*b
            check(mixed + s*e == s*s*a*b, "mixed cancellation")
            count += 1
    return count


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


def cover_edges():
    """Cycle bases and word bookkeeping for small Schreier graphs."""
    count = 0
    for size in (1, 2, 3, 5):
        b = 3
        # Shift, transposition, identity. Includes nonnormal covers.
        def step(v, letter):
            if abs(letter) == 1:
                return (v + (1 if letter > 0 else -1)) % size
            if abs(letter) == 2 and size >= 2 and v < 2:
                return 1 - v
            return v

        edges = [(v, i) for v in range(size) for i in range(1, b + 1)]
        tree = {(v, 1) for v in range(size-1)}
        cycles = 0
        for v, i in edges:
            if (v, i) in tree:
                continue
            # A nontree edge closed via the shift tree.
            boundary = [0] * size

            def push(a, j, w):
                boundary[a] -= w
                boundary[step(a, j)] += w

            push(v, i, 1)
            for a in range(v):
                push(a, 1, 1)
            for a in range(step(v, i)):
                push(a, 1, -1)
            check(not any(boundary), "averaged endpoint cancellation")
            cycles += 1
        check(cycles == 1 + (b-1)*size, "cycle dimension")
        letters = (-3, -2, -1, 1, 2, 3)
        words = [()]
        for length in range(1, 5):
            words = [w+(j,) for w in words for j in letters if not w or j != -w[-1]]
            for word in words:
                dest = list(range(size))
                for j in word:
                    dest = [step(v, j) for v in dest]
                check(sorted(dest) == list(range(size)), "one target per source")
                for i, j in product(range(1, 4), repeat=2):
                    a, c = 0, len(word)
                    while a < len(word) and abs(word[a]) == i:
                        a += 1
                    while c > a and abs(word[c-1]) == j:
                        c -= 1
                    if a == c:
                        check(i != j or a == len(word), "empty middle word")
                    else:
                        check(abs(word[a]) != i and abs(word[c-1]) != j,
                              "middle word avoids both end axes")
                    count += 1
    return count


def strip_parameters():
    count = 0
    branches = set()
    cases = []
    for n, alpha in product(range(2, 13), [F(1, 5), F(1, 5000), F(1, 10**12), F(1, 2)]):
        half = F(n, 2)
        values = {n * q for q in (F(1, 20), F(1, 2), F(50001, 100000), F(9, 10))}
        values.update((half + alpha / 2, half + alpha, half + 2*alpha))
        cases.extend((n, d, alpha) for d in sorted(values) if 0 < d < n)
    for n, delta, alpha in cases:
        beta = F(n, 2) - delta + alpha
        eps = alpha / 2
        for xi in (alpha / 4, (n - delta) / 8, 2 * (n - delta)):
            rho = 1 - min(F(1, 8), xi / (n - delta))
            g = rho * delta - (1 - rho) * delta
            check(F(7, 8) <= rho < 1 and g >= 3 * delta / 4
                  and g / (2*rho - 1) == delta, "matched exponents")
            check(-F(n, 2) + rho * (n - delta) + alpha >= beta - xi, "area conversion")
        branches.add((beta > 0) - (beta < 0))
        check(0 < eps < alpha <= F(1, 2), "band margin")
        y = delta - F(n, 2) - eps
        if beta > 0:
            check(y - (-beta + alpha / 4) == alpha / 4 > 0, "closed edge")
        else:
            check(y >= alpha - eps > 0, "physical sheet")
        re_s, re_z = F(n, 2) + y, y - F(n, 2)
        check(re_s == re_z + n == delta - eps > delta - 1, "band shift")
        # Complex s(n-s) for lambda=17+i*y.
        check(re_s * (n - re_s) + 17**2 == F(n * n, 4) + 17**2 - y**2
              and 17 * (2 * re_s - n) == 34 * y, "frequency normalization")
        count += 1
    check(branches == {-1, 0, 1}, "all signs of beta")
    return count


def obstruction():
    """Both edges of the width-one comparison with the Schottky strip."""
    count = 0
    for delta in (F(1, 10000), F(1, 3), F(1, 2), F(3, 5)):
        cap = delta + delta**2
        for eps in (cap + F(1, 10**6), (cap + 1)/2, F(1), F(2)):
            eta = (min(eps, 1) - cap) / 2
            lower = -delta**2 - eta
            check(eta > 0 and max(delta - eps, delta - 1) < lower < delta,
                  "Schottky strip fits both domains")
            count += 1
    return count


def main():
    print("Tangent reflection checks", geometry())
    print("Exact demodulated rows and Gram row sums", conditional_averaging())
    print("Contraction and level schedules", contraction())
    print("Tilted energy trees", energy_tree())
    print("Exceptional input paths", exceptional_cells())
    print("Quantitative dependence checks", quantitative_dependence())
    print("Radial ODE coefficients", radial_series())
    print("Principal part shifts", principal_parts())
    print("Zero parameter identities", zero_parameter())
    print("Angular coefficient comparisons", angular_coefficients())
    print("Reduced boost words", boost_words())
    print("Covering graph word cases", cover_edges())
    print("Strip parameter checks", strip_parameters())
    print("Nonuniformity strip checks", obstruction())
    print("PASS. Finite exact checks only. The spectral argument is analytic.")


if __name__ == "__main__":
    main()
