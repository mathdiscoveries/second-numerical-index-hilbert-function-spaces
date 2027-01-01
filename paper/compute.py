"""Exact checks behind the second numerical index of Hilbert-valued spaces.

The numerical checks use exact integers and fractions.Fraction. The script
also compares containers, including dictionaries of decimal strings.
No floating-point number is created. Square roots enter in two ways only:
through integer enclosures from math.isqrt, or by comparing squares of
nonnegative quantities. The constant of the paper is

    c = sqrt(243/343) = 9 sqrt(21)/49,    1/c = sqrt(343/243) = 7 sqrt(21)/27.

The ledger records one Boolean per call to ok. It counts a compound test
once and excludes control-flow comparisons such as the grid filter in
check_breach_grid.
The same functions are then run on deliberately wrong constants, and each
such planted mutant must be rejected.
"""

# Standard Library
from fractions import Fraction
import itertools
import math

# First Party
from ouropen_emit import Emitter

C2 = Fraction(243, 343)  # c squared
W2 = Fraction(343, 3)  # q0 squared, q0 = 7 sqrt(7/3)
SCALE = 10**8  # four decimal digits, squared


class Ledger:
    """Records the outcome of every exact comparison handed to it."""

    def __init__(self):
        self.results = []

    def __call__(self, cond):
        if not isinstance(cond, bool):
            raise TypeError(f'ledger expects a bool, got {type(cond)!r}')
        self.results.append(cond)
        return cond

    def mark(self):
        return len(self.results)

    def clean_since(self, start):
        return all(self.results[start:]) and len(self.results) > start

    def rejected(self):
        return not all(self.results)


# ---------------------------------------------------------------- algebra


def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return out


def poly_add(a, b):
    n = max(len(a), len(b))
    pad_a = list(a) + [0] * (n - len(a))
    pad_b = list(b) + [0] * (n - len(b))
    return [x + y for x, y in zip(pad_a, pad_b)]


def poly_scale(k, a):
    return [k * x for x in a]


def poly_trim(a):
    out = list(a)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def dot(u, v):
    return sum((x * y for x, y in zip(u, v)), Fraction(0))


def vadd(u, v):
    return tuple(x + y for x, y in zip(u, v))


def vscale(k, u):
    return tuple(k * x for x in u)


def matvec(m, u):
    return tuple(dot(row, u) for row in m)


def matmul(a, b):
    cols = list(zip(*b))
    return tuple(tuple(dot(row, col) for col in cols) for row in a)


def matsub(a, b):
    return tuple(tuple(x - y for x, y in zip(ra, rb)) for ra, rb in zip(a, b))


def matadd(a, b):
    return tuple(tuple(x + y for x, y in zip(ra, rb)) for ra, rb in zip(a, b))


def transpose(a):
    return tuple(tuple(col) for col in zip(*a))


def neg(a):
    return tuple(tuple(-x for x in row) for row in a)


def diag(entries):
    n = len(entries)
    return tuple(
        tuple(Fraction(entries[i]) if i == j else Fraction(0)
              for j in range(n)) for i in range(n))


def surd_mul(p, q, w2):
    """Product of x + y w and x' + y' w where w * w = w2."""
    return (p[0] * q[0] + p[1] * q[1] * w2, p[0] * q[1] + p[1] * q[0])


# ---------------------------------------------------------------- grids


def frac_grid(n, lo, hi):
    lo, hi = Fraction(lo), Fraction(hi)
    return [lo + (hi - lo) * Fraction(j, n) for j in range(n + 1)]


def circle_points(m):
    """Rational points of the unit circle from Pythagorean parameters."""
    pts = set()
    for p in range(m + 1):
        for q in range(1, m + 1):
            t = Fraction(p, q)
            x = (1 - t * t) / (1 + t * t)
            y = 2 * t / (1 + t * t)
            for sx, sy in itertools.product((1, -1), repeat=2):
                pts.add((sx * x, sy * y))
                pts.add((sy * y, sx * x))
    return sorted(pts)


def sphere_points(m):
    """Rational unit vectors in three dimensions (inverse stereographic)."""
    pts = set()
    for p, q in itertools.product(frac_grid(m, -2, 2), repeat=2):
        n2 = p * p + q * q
        v = (2 * p / (n2 + 1), 2 * q / (n2 + 1), (n2 - 1) / (n2 + 1))
        for perm in itertools.permutations(range(3)):
            pts.add(tuple(v[i] for i in perm))
    return sorted(pts)


def ball_points(sphere):
    out = [(Fraction(0), ) * 3]
    for lam in (Fraction(1, 3), Fraction(2, 3), Fraction(1)):
        out.extend(vscale(lam, u) for u in sphere)
    return out


E1 = (Fraction(1), Fraction(0), Fraction(0))
E2 = (Fraction(0), Fraction(1), Fraction(0))
A3 = diag([7, -1, 0])  # the plane witness: A u = 7 u1 e1 - u2 e2
J3 = ((Fraction(0), Fraction(-1), Fraction(0)),
      (Fraction(1), Fraction(0), Fraction(0)),
      (Fraction(0), Fraction(0), Fraction(0)))  # J e1 = e2, J e2 = -e1


def skew_samples(n):
    """A few exact rational skew-adjoint n by n matrices."""
    out = []
    for seed in (1, 2, 5):
        m = tuple(
            tuple(Fraction((i + 1) * seed + 3 * j * j - 2 * i * j, j + seed)
                  for j in range(n)) for i in range(n))
        out.append(matsub(m, transpose(m)))
    return out


# ---------------------------------------------------------------- 1


def check_constant(ok, c2=C2):
    """c = 9 sqrt(21)/49 squares to c2; c is below sqrt(3)/2 and above 1/2."""
    ok(Fraction(81 * 21, 49 * 49) == c2)
    ok(Fraction(49 * 21, 27 * 27) * c2 == 1)  # 1/c = 7 sqrt(21)/27
    ok(9 * 7 * 21 == 49 * 27)  # (9/49)(7/27) 21 = 1
    ok(Fraction(1, 4) < c2)
    ok(c2 < Fraction(3, 4))
    ok(c2 > Fraction(1, 2))
    ok(4 * 243 == 972)
    ok(3 * 343 == 1029)
    ok(972 < 1029)
    ok(4 * c2 < 3)


def check_floor_digits(ok, num, den, k):
    """k/10^4 < sqrt(num/den) < (k+1)/10^4, by squares."""
    ok(0 <= k < 10**4)
    ok(k * k * den < num * SCALE)
    ok(num * SCALE < (k + 1) * (k + 1) * den)


def check_ceil_digits(ok, num, den, k):
    """(k-1)/10^4 < sqrt(num/den) < k/10^4, by squares."""
    ok(0 < k < 10**4)
    ok((k - 1) * (k - 1) * den < num * SCALE)
    ok(num * SCALE < k * k * den)


# ---------------------------------------------------------------- 2


def check_scalar(ok, cubic=(157, 441, -225, 27)):
    """The scalar inequality: polynomial identity and positive cubic."""
    expected = [157, -501, -1458, 5346, -2187, 243]
    square = poly_mul([-1, -2, 1], [-1, -2, 1])  # (r^2 - 2r - 1)^2
    lhs = poly_add([1372, 3 * 1372],
                   poly_scale(-243, poly_mul([5, -1], square)))
    rhs = poly_mul(poly_mul([-1, 3], [-1, 3]), list(cubic))
    ok(poly_trim(lhs) == expected)
    ok(poly_trim(rhs) == expected)
    for r in frac_grid(120, 0, 1):
        cub = sum((Fraction(cf) * r**i for i, cf in enumerate(cubic)),
                  Fraction(0))
        g = (5 - r) * (r * r - 2 * r - 1)**2 / (4 * (3 * r + 1))
        gap = (3 * r - 1)**2 * cub / (972 * (3 * r + 1))
        ok(1 / C2 - g == gap)
        ok(441 * r - 225 * r * r >= 216 * r)
        ok(cub >= 157)
        ok(g <= 1 / C2)
        ok((g == 1 / C2) == (r == Fraction(1, 3)))
    g13 = Fraction(14, 3) * Fraction(-14, 9)**2 / 8
    ok(g13 == Fraction(343, 243))


def check_small_s(ok):
    """(1 + a s + (b/2) s^2)^2 - (1 + 2 a s + b s^2) = (a s + (b/2) s^2)^2."""
    for a, b in ((9, 225), (9, 49), (1, 4), (1, Fraction(25, 4)),
                 (1, 1)):
        a, b = Fraction(a), Fraction(b)
        lhs = poly_add(poly_mul([1, a, b / 2], [1, a, b / 2]),
                       [-1, -2 * a, -b])
        rhs = poly_mul([0, a, b / 2], [0, a, b / 2])
        ok(poly_trim(lhs) == poly_trim(rhs))


def check_planar(ok):
    """Normal form and bound in the planar inequality."""
    circle = circle_points(7)
    for r in frac_grid(24, 0, 1):
        a = (1 - r) / (1 + r)
        k = (1 + r)**2 / 2
        big_a = (1 + 2 * r - r * r) / 2
        d = big_a * big_a - r**4
        g = (5 - r) * (r * r - 2 * r - 1)**2 / (4 * (3 * r + 1))
        ok(r == (1 - a) / (1 + a))
        ok(k == 2 / (1 + a)**2)
        ok(k * a == (1 - r * r) / 2)
        ok(k * a * a == (1 - r)**2 / 2)
        ok(1 - k * a * a - k == -r * r)
        ok(1 - k * a * a == big_a)
        ok(d == (1 - r) * (1 + 3 * r) * (1 + r)**2 / 4)
        ok(d >= 0)
        ok(big_a**2 * (5 - r) / (1 + 3 * r) == g)
        if r < 1:
            ok((1 - r * r)**2 / d == 4 * (1 - r) / (1 + 3 * r))
            ok(big_a**2 * (1 + 4 * (1 - r) / (1 + 3 * r)) == g)
        else:
            ok(d == 0 and big_a == 1)
        for x, y in circle:
            p_val = 1 - k * (x - a)**2
            ok(p_val == -r * r * x * x + big_a * y * y + (1 - r * r) * x)
            ok(-1 <= p_val <= 1)
            su2 = r**4 * x * x + big_a**2 * y * y
            ok(su2 == big_a**2 - d * x * x)
            # sqrt(su2) + (1 - r^2)|x| <= sqrt(g), by squares
            beta = (1 - r * r) * abs(x)
            rest = g - su2 - beta * beta
            ok(rest >= 0)
            ok(4 * beta * beta * su2 <= rest * rest)
    r = Fraction(1, 3)
    big_a = (1 + 2 * r - r * r) / 2
    ok((1 - r) / (1 + r) == Fraction(1, 2))
    ok((9 * -r * r, 9 * big_a) == (-1, 7))
    ok((9 * (1 - r * r), 0) == (8, 0))


# ---------------------------------------------------------------- 3


def check_witness_identity(ok, w2=W2):
    """Plane witness, part (b) and (d): identities in Q(q0), q0^2 = w2."""
    ok(w2 == 49 * Fraction(7, 3))
    ok(256 * w2 == 224 * 224 * Fraction(7, 12))  # (16 q0)^2
    ok(w2 / 196 == Fraction(7, 12))  # q0 = 14 sqrt(7/12)
    ok(w2 - 49 == 112 * Fraction(7, 12))
    ok(w2 > 64)  # q0 > 8
    ok(81 / w2 == C2)  # (9/q0)^2 = c^2
    w = (Fraction(0), Fraction(1))
    for t in frac_grid(40, 0, 1):
        q = (Fraction(0) - 8 * t, Fraction(1))  # q0 - 8t
        lhs = surd_mul(q, q, w2)
        lhs = (lhs[0] - (49 - 48 * t * t), lhs[1])
        s = (t, -w[1] / 14)  # t - sqrt(7/12) = t - q0/14
        rhs = surd_mul(s, s, w2)
        rhs = (112 * rhs[0], 112 * rhs[1])
        ok(lhs == rhs)
        ok(lhs == (112 * t * t + w2 - 49, -16 * t))
    # equality point sqrt(5/12) e1 + sqrt(7/12) e2
    ok(49 * Fraction(5, 12) + Fraction(7, 12) == 21)
    ok(21 * Fraction(7, 12) == Fraction(7, 2)**2)
    ok(21 + 64 * Fraction(7, 12) + 16 * Fraction(7, 2) == w2)


def check_witness_radius(ok, bound=9):
    """Plane witness, part (a): |<Au,u>| + 8|u2| <= bound on B_H."""
    for t in frac_grid(60, 0, 1):
        ok(9 - (7 - 8 * t * t + 8 * t) == 2 * (2 * t - 1)**2)
        ok(9 - (t * t + 8 * t) == (1 - t) * (9 + t))
        ok(8 * t * t - 7 <= t * t)
    hit = False
    for u1, u2 in circle_points(9):
        for lam in (Fraction(1, 4), Fraction(1, 2), Fraction(1)):
            v1, v2 = lam * u1, lam * u2
            val = abs(7 * v1 * v1 - v2 * v2) + 8 * abs(v2)
            ok(val <= bound)
            hit = hit or val == bound
    ok(hit)  # attained at u = e2


def check_witness_norm(ok):
    """Part (b) on a grid, part (c) symmetry, part (e)."""
    for u1, u2 in circle_points(9):
        t = abs(u2)
        n = 49 * u1 * u1 + t * t  # ||Au||^2
        ok(n <= 49 - 48 * t * t)
        # sqrt(n) + 8t <= q0, by squares: 16 t q0 <= w2 + 64 t^2 - n
        rest = W2 + 64 * t * t - n
        ok(rest >= 0)
        ok(256 * t * t * W2 <= rest * rest)
        for tau in frac_grid(8, -2, 2):
            # ||(A - tau J)u||^2 = ||Au||^2 + 16 tau u1 u2 + tau^2
            m = (7 * u1 + tau * u2, -u2 - tau * u1)
            ok(m[0]**2 + m[1]**2 == n + 16 * tau * u1 * u2 + tau * tau)
            mr = (7 * u1 - tau * u2, u2 - tau * u1)  # (A - tau J) R u
            mp = (7 * u1 - tau * u2, -u2 + tau * u1)  # (A + tau J) u
            ok(mr[0]**2 + mr[1]**2 == mp[0]**2 + mp[1]**2)
    refl = diag([1, -1, 0])
    ok(matmul(matmul(refl, A3), refl) == A3)
    ok(matmul(matmul(refl, J3), refl) == neg(J3))
    sphere = sphere_points(4)
    for u in ball_points(sphere[::3]):
        au = matvec(A3, u)
        ok(dot(au, au) <= 49 * dot(u, u))
        for s in (Fraction(1, 50), Fraction(1, 7), Fraction(2)):
            for sig in (1, -1):
                w = vadd(u, vscale(sig * s, au))
                ok(dot(w, w) <= 1 + 2 * sig * s * dot(au, u) + 49 * s * s)


# ---------------------------------------------------------------- 4


def check_t0(ok, radius_bound=9):
    """Sup-norm witness: |<u,y>| <= 9, ||y|| <= 15, 1 + 18s + 225s^2."""
    sphere = sphere_points(4)
    balls = ball_points(sphere[::4])
    for u in balls:
        au = matvec(A3, u)
        for beta in frac_grid(4, -1, 1):
            for rho in (Fraction(0), Fraction(1, 2), Fraction(1)):
                y = vscale(rho, vadd(au, vscale(8 * beta, E2)))
                ok(abs(dot(u, y)) <= radius_bound)
                ok(dot(y, y) <= 225)
                for s in (Fraction(1, 100), Fraction(1, 9), Fraction(3)):
                    for sig in (1, -1):
                        w = vadd(u, vscale(sig * s, y))
                        ok(dot(w, w) <= 1 + 18 * s + 225 * s * s)
    for w in balls[::7]:
        for sig in (1, -1):
            for rho in frac_grid(6, 0, 1):
                x = vadd(vscale(rho, w), vscale((1 - rho) * sig, E1))
                ok(dot(x, x) <= 1)
    ok(dot(matvec(A3, E1), matvec(A3, E1)) == 49)  # ||A|| = 7


def check_t1(ok, s_max=Fraction(1, 7), quad=Fraction(49, 2)):
    """Absolute-sum witness: sqrt(N) + 8s|u2| <= 1 + 9s + quad s^2."""
    for alpha in frac_grid(14, -7, 7):
        for s in frac_grid(14, 0, s_max)[1:-1]:
            ok(1 + alpha * s + quad * s * s >= 1 - 7 * s)
            ok(1 - 7 * s >= 0)
            ok((1 + alpha * s + quad * s * s)**2 >= 1 + 2 * alpha * s +
               49 * s * s)
    for u in sphere_points(4)[::2]:
        au = matvec(A3, u)
        ok(abs(dot(au, u)) <= 7)
        for s in frac_grid(7, 0, s_max)[1:-1]:
            for sig in (1, -1):
                w = vadd(u, vscale(sig * s, au))
                big_r = 1 + 9 * s + quad * s * s - 8 * s * abs(u[1])
                ok(big_r >= 0)
                ok(dot(w, w) <= big_r * big_r)


# ---------------------------------------------------------------- 5


def check_retraction(ok, norm_sq_bound=4):
    """Pointwise algebra of the retraction witness a(t) J(x - Ex)."""
    sphere = sphere_points(4)
    balls = ball_points(sphere[::5])
    for u in balls:
        ok(dot(u, matvec(J3, u)) == 0)
        for w in balls[::9]:
            for a in frac_grid(4, -1, 1):
                y = vscale(a, matvec(J3, vadd(u, vscale(-1, w))))
                ok(dot(u, y) == -a * dot(u, matvec(J3, w)))
                ok(abs(dot(u, y)) <= 1)
                ok(dot(y, y) <= norm_sq_bound)
                for s in (Fraction(1, 20), Fraction(1, 2), Fraction(2)):
                    for sig in (1, -1):
                        z = vadd(u, vscale(sig * s, y))
                        ok(dot(z, z) <= 1 + 2 * s + 4 * s * s)
    # the extreme case x(t) = e1, (Ex)(t) = -e1, a(t) = 1
    y = matvec(J3, vadd(E1, E1))
    ok(y == vscale(2, E2))
    ok(dot(y, y) <= norm_sq_bound)
    for big_l in skew_samples(3):
        lam = dot(E2, matvec(big_l, E1))
        for a in frac_grid(8, -1, 1):
            z = vadd(vscale(2 * a, E2), vscale(-1, matvec(big_l, E1)))
            ok(dot(E2, z) == 2 * a - lam)
            ok(dot(z, z) >= (2 * a - lam)**2)
    for rho in frac_grid(6, 0, 1):
        ok((2 * rho - 1)**2 <= 1)
    for alpha0 in frac_grid(24, -3, 3):
        ok(max(abs(2 - alpha0), abs(-2 - alpha0)) == 2 + abs(alpha0))
        ok(2 + abs(alpha0) >= 2)
        for eps in (Fraction(1, 10), Fraction(1, 1000)):
            for lam in (alpha0 - eps * Fraction(9, 10), alpha0,
                        alpha0 + eps * Fraction(9, 10)):
                for a in (1 - eps * Fraction(9, 10), Fraction(1)):
                    ok(abs(2 * a - lam) > 2 - alpha0 - 3 * eps)
                for a in (-1 + eps * Fraction(9, 10), Fraction(-1)):
                    ok(abs(2 * a - lam) > 2 + alpha0 - 3 * eps)


# ---------------------------------------------------------------- 6


def check_l1(ok, gap_digits=3416):
    """Samples of the absolute-sum witness bound at positive grid values of s,
    and exact checks of the dual gap constants."""
    for u in sphere_points(4)[::2]:
        au = matvec(A3, u)
        alpha = dot(au, u)
        for s in frac_grid(12, 0, 3)[1:]:
            for sig in (1, -1):
                tau = 2 * sig * s * alpha + 49 * s * s
                ok(tau + 1 >= (7 * s - 1)**2)  # so tau >= -1
                ok((1 + tau / 2)**2 - (1 + tau) == tau * tau / 4)
                ok(1 + tau / 2 > 0)
                w = vadd(u, vscale(sig * s, au))
                ok(dot(w, w) <= 1 + tau)
                big_r = 1 + 9 * s + Fraction(49, 2) * s * s - 8 * s * abs(
                    u[1])
                ok(big_r >= 0)
                ok(dot(w, w) <= big_r * big_r)
    weights = ((Fraction(1, 3), Fraction(2)), (Fraction(5), Fraction(1, 7)))
    for mu1, mu2 in weights:
        for u in circle_points(3):
            ok(mu1 * (1 / mu1) * abs(u[1]) == abs(u[1]))  # integral of f_u
            ok(mu2 * (8 / mu2) * abs(u[1]) == 8 * abs(u[1]))
    ok(8416 * 8416 * 343 == 24294366208)
    ok(24294366208 < 243 * 10**8)
    check_floor_digits(ok, 243, 343, gap_digits + 5000)
    ok(4 * C2 > 1)  # c > 1/2


# ---------------------------------------------------------------- 7


def breach_block():
    from fractions import Fraction as F
    a, b = F(24, 25), F(-7, 25)
    assert a*a + b*b == 1
    row = (-a/2 + b, -(a + 1))
    q2 = row[0]**2 + row[1]**2
    assert row == (F(-19, 25), F(-49, 25))
    assert q2 == F(2762, 625)
    assert 1/q2 < F(1, 4) < F(243, 343)
    print(q2, 1/q2)
    return a, b, row, q2


def check_breach_row(ok, a, b, q2):
    """Test vector a e0 + b en and the squared norm of its image."""
    ok(a * a + b * b == 1)
    row = (-a / 2 + b, -(a + 1))
    ok(row == (Fraction(-19, 25), Fraction(-49, 25)))
    ok(row[0]**2 + row[1]**2 == q2)
    ok(q2 == Fraction(19 * 19 + 49 * 49, 625))
    ok(1 / q2 < Fraction(1, 4))
    ok(Fraction(1, 4) < C2)
    # the image minus a skew field: coordinates and squared norm
    for big_l in skew_samples(3):
        for k in (Fraction(1), Fraction(1, 10), Fraction(1, 1000)):
            ell = tuple(tuple(k * x for x in r) for r in big_l)
            eps = ell[1][0]  # <en, L e0>
            x = (a, b, Fraction(0))
            z = vadd((row[0], row[1], Fraction(0)),
                     vscale(-1, matvec(ell, x)))
            ok(z[0] == row[0] + b * eps)
            ok(z[1] == row[1] - a * eps)
            ok(dot(z, z) >=
               (Fraction(19, 25) - b * eps)**2 + (Fraction(49, 25) +
                                                  a * eps)**2)
    for phi in frac_grid(8, 0, 1):
        x = (phi * a - (1 - phi), phi * b)
        ok(x[0]**2 + x[1]**2 <= 1)


def check_breach_sensitivity(ok, cross_coeff=Fraction(-1)):
    """Exact unit-circle identity (-a/2 + b)^2 + (a + 1)^2 = 2 + 2a + a^2/4 - ab."""
    for a, b in circle_points(6):
        ok(a * a + b * b == 1)
        row = (-a / 2 + b, -(a + 1))
        ok(row[0]**2 + row[1]**2 == 2 + 2 * a + a * a / 4 + cross_coeff * a * b)


def check_breach_grid(ok):
    """Numerical radius and norm of the breach operator on a grid."""
    ok(Fraction(9, 4) + 4 == Fraction(25, 4))
    ok(50 * 50 == 2500)
    ok(2500 < 2762)
    vals = frac_grid(16, -1, 1)
    for x0, xu in itertools.product(vals, repeat=2):
        if x0 * x0 + xu * xu > 1:
            continue
        for y0 in frac_grid(8, -1, 1):
            val = x0 * (-x0 / 2 + xu) - (x0 - y0) * xu
            ok(val == -x0 * x0 / 2 + xu * y0)
            ok(val <= abs(xu))
            ok(abs(xu) <= 1)
            low = -(1 - xu * xu) / 2 - abs(xu)
            ok(val >= low)
            ok(low == (1 - abs(xu))**2 / 2 - 1)
            ok(low >= -1)
            ok(-1 <= val <= 1)
            first = (-x0 / 2 + xu)**2
            second = (x0 - y0)**2
            ok(first <= Fraction(9, 4))
            ok(second <= 4)
            for s in (Fraction(1, 10), Fraction(2)):
                ok(1 + 2 * s * abs(val) + s * s * (first + second) <=
                   1 + 2 * s + Fraction(25, 4) * s * s)


# ---------------------------------------------------------------- 8


def check_projection_identity(ok, keep_tail=True):
    """Delta - Q Delta Q = Delta P + P Delta Q for coordinate projections."""
    for n in (4, 6):
        ident = diag([1] * n)
        subsets = [s for k in range(n + 1)
                   for s in itertools.combinations(range(n), k)]
        if n == 6:
            subsets = [tuple(range(k)) for k in range(n + 1)] + [(0, 2, 4),
                                                                 (1, 5)]
        for delta in skew_samples(n):
            ok(transpose(delta) == neg(delta))
            for sub in subsets:
                p = diag([1 if i in sub else 0 for i in range(n)])
                q = matsub(ident, p)
                lhs = matsub(delta, matmul(matmul(q, delta), q))
                tail = matmul(matmul(p, delta), q) if keep_tail else matmul(
                    p, delta)
                rhs = matadd(matmul(delta, p), tail)
                ok(lhs == rhs)
                # (P Delta)^T = -(Delta P): the two norms agree
                ok(transpose(matmul(p, delta)) == neg(matmul(delta, p)))
                ok(transpose(matmul(matmul(q, delta), q)) == neg(
                    matmul(matmul(q, delta), q)))


def check_two_norms(ok):
    """(p + q)^2 <= 2 whenever p^2 + q^2 <= 1."""
    for p, q in itertools.product(frac_grid(20, 0, 1), repeat=2):
        if p * p + q * q > 1:
            continue
        ok((p + q)**2 + (p - q)**2 == 2 * (p * p + q * q))
        ok((p + q)**2 <= 2)


def sqrt_enclosure(num, den, digits):
    lo = Fraction(math.isqrt(num * 10**(2 * digits) // den), 10**digits)
    return lo, lo + Fraction(1, 10**digits)


def positivity_floor():
    """Four-digit floor of 1/(1/c + sqrt(2)(1/c + 1)), from enclosures."""
    ci_lo, ci_hi = sqrt_enclosure(343, 243, 12)
    s_lo, s_hi = sqrt_enclosure(2, 1, 12)
    d_lo = ci_lo + s_lo * (ci_lo + 1)
    d_hi = ci_hi + s_hi * (ci_hi + 1)
    return math.floor(10**4 / d_hi), math.floor(10**4 / d_lo)


def check_positivity_constant(ok, k):
    ci_lo, ci_hi = sqrt_enclosure(343, 243, 12)
    s_lo, s_hi = sqrt_enclosure(2, 1, 12)
    ok(0 < ci_lo and ci_lo * ci_lo < Fraction(343, 243) < ci_hi * ci_hi)
    ok(0 < s_lo and s_lo * s_lo < 2 < s_hi * s_hi)
    d_lo = ci_lo + s_lo * (ci_lo + 1)
    d_hi = ci_hi + s_hi * (ci_hi + 1)
    ok(d_lo < d_hi)
    ok(2 < d_lo)  # the coefficient exceeds 2, so the bound is at least 2V for V ≥ 0
    ok(0 <= k < 10**4)
    ok(k * d_hi < 10**4)  # k/10^4 < 1/d
    ok(10**4 < (k + 1) * d_lo)  # 1/d < (k+1)/10^4
    ok(625 * d_lo * d_lo > 2762)  # 1/d < 25/sqrt(2762)


# ---------------------------------------------------------------- main


def run_section(e, ok, name, fn, *args):
    start = ok.mark()
    fn(ok, *args)
    e.check(name, ok.clean_since(start), f'{ok.mark() - start} comparisons')


def mutant(fn, *args):
    trial = Ledger()
    fn(trial, *args)
    return trial.rejected()


def main():
    e = Emitter()
    ok = Ledger()

    # 1. the constant and its decimals
    run_section(e, ok, 'constant_square', check_constant)
    c_lo = math.isqrt(243 * SCALE // 343)
    run_section(e, ok, 'constant_decimals', check_floor_digits, 243, 343,
                c_lo)
    gap = c_lo - 5000

    # 2. planar section
    run_section(e, ok, 'scalar_inequality', check_scalar)
    run_section(e, ok, 'small_s_criterion', check_small_s)
    run_section(e, ok, 'planar_inequality', check_planar)

    # 3. plane witness
    run_section(e, ok, 'witness_identities', check_witness_identity)
    run_section(e, ok, 'witness_radius', check_witness_radius)
    run_section(e, ok, 'witness_norms', check_witness_norm)

    # 4. witness operators on sequence spaces and C(K,H)
    run_section(e, ok, 'sup_norm_witness', check_t0)
    run_section(e, ok, 'absolute_sum_witness', check_t1)

    # 5. retraction witness
    run_section(e, ok, 'retraction_witness', check_retraction)

    # 6. integrable functions and the dual
    run_section(e, ok, 'l1_and_dual', check_l1, gap)

    # 7. breach theorem
    a, b, row, q2 = breach_block()
    run_section(e, ok, 'breach_row', check_breach_row, a, b, q2)
    run_section(e, ok, 'breach_grid', check_breach_grid)
    br_k = math.isqrt(625 * SCALE // 2762) + 1
    run_section(e, ok, 'breach_decimals', check_ceil_digits, 625, 2762,
                br_k)
    e.check('breach_below_half', 2 * br_k < 10**4, 'k/10^4 < 1/2')
    run_section(e, ok, 'breach_sensitivity', check_breach_sensitivity)

    # 8. positivity on convergent sequences
    run_section(e, ok, 'projection_identity', check_projection_identity)
    run_section(e, ok, 'two_norms', check_two_norms)
    pos_k, pos_k_check = positivity_floor()
    e.check('positivity_floor_determined', pos_k == pos_k_check,
            'both enclosure ends give the same floor')
    run_section(e, ok, 'positivity_constant', check_positivity_constant,
                pos_k)
    e.check('lower_below_upper', pos_k < br_k, 'interval is nonempty')

    # 9. planted mutants: each wrong constant must be rejected
    muts = [
        ('c squared 244/343', mutant(check_constant, Fraction(244, 343))),
        ('c digits 0.8418', mutant(check_floor_digits, 243, 343, 8418)),
        ('gap digits 0.3417', mutant(check_l1, 3417)),
        ('cubic constant 158', mutant(check_scalar, (158, 441, -225, 27))),
        ('q0 squared 344/3', mutant(check_witness_identity, Fraction(344,
                                                                     3))),
        ('witness bound 89/10', mutant(check_witness_radius, Fraction(89,
                                                                      10))),
        ('sup witness radius 8', mutant(check_t0, 8)),
        ('retraction norm square 3', mutant(check_retraction, 3)),
        ('breach vector (23/25, -7/25)',
         mutant(check_breach_row, Fraction(23, 25), Fraction(-7, 25), q2)),
        ('breach square 2763/625',
         mutant(check_breach_row, a, b, Fraction(2763, 625))),
        ('breach digits 0.4756', mutant(check_ceil_digits, 625, 2762, 4756)),
        ('breach unit-circle cross term +ab',
         mutant(check_breach_sensitivity, Fraction(1))),
        ('positivity digits 0.2336', mutant(check_positivity_constant,
                                            2336)),
        ('projection identity without the tail term',
         mutant(check_projection_identity, False)),
    ]
    caught = [name for name, rejected in muts if rejected]
    e.check('mutants_rejected', len(caught) == len(muts),
            f'{len(caught)} of {len(muts)} rejected')

    # decimal strings, computed and compared with the stated values
    strings = {
        'c_lo_4': f'0.{c_lo:04d}',
        'c_hi_4': f'0.{c_lo + 1:04d}',
        'gap_lower_4': f'0.{gap:04d}',
        'breach_dec_4': f'0.{br_k:04d}',
        'pos_dec_4': f'0.{pos_k:04d}',
    }
    stated = {
        'c_lo_4': '0.8416',
        'c_hi_4': '0.8417',
        'gap_lower_4': '0.3416',
        'breach_dec_4': '0.4757',
        'pos_dec_4': '0.2335',
    }
    e.check('decimal_strings', strings == stated, str(strings))

    notes = {
        'c_lo_4': 'c = sqrt(243/343) rounded down to four digits',
        'c_hi_4': 'c = sqrt(243/343) rounded up to four digits',
        'gap_lower_4': 'c - 1/2 rounded down to four digits',
        'breach_dec_4': '25/sqrt(2762) rounded up to four digits',
        'pos_dec_4': ('1/(1/c + sqrt(2)(1/c + 1)) rounded down to four '
                      'digits'),
    }
    for key in sorted(strings):
        e.emit(key, strings[key], note=notes[key])
    e.emit('exact_checks', len(ok.results),
           note='exact comparisons evaluated by the main run')
    e.emit('mutants_caught', len(caught),
           note='planted false constants rejected by the same checks')
    e.save()
    print(f'exact comparisons: {len(ok.results)}; gates: {len(e.checks)}; '
          f'mutants rejected: {len(caught)} of {len(muts)}')
    for key in sorted(strings):
        print(key, strings[key])


if __name__ == '__main__':
    main()
