"""Shared helpers for the verification scripts.

Only the Python standard library (decimal, fractions, math) and numpy are used:
no mpmath / sympy / pari is assumed.  High-precision complex arithmetic is done
with ``decimal.Decimal`` pairs.

Contents
--------
* Report                      -- tiny pass/fail bookkeeping
* binary quadratic forms      -- reduction, Gauss composition, class groups
* Decimal complex arithmetic  -- pi, exp, cos, sin, Dedekind eta, w5, F(A)
* Rogers-Ramanujan values     -- r(tau), R(q), S(q) = -R(-q)
* Hecke L(1)-values           -- Mellin / theta-series evaluation (float)
* ray-class partial zeta difference for the split case (float)
* exact polynomial arithmetic over Z, Q, Q(sqrt d) and F_p
"""
from __future__ import annotations

import math
import sys
from decimal import Decimal, getcontext, localcontext
from fractions import Fraction
from functools import lru_cache

# ----------------------------------------------------------------------------
# Reporting
# ----------------------------------------------------------------------------


class Report:
    def __init__(self, name):
        self.name = name
        self.npass = 0
        self.nfail = 0

    def check(self, cond, msg):
        if cond:
            self.npass += 1
            print(f"  [ok]   {msg}")
        else:
            self.nfail += 1
            print(f"  [FAIL] {msg}")
        return bool(cond)

    def info(self, msg):
        print(f"  [info] {msg}")

    def section(self, msg):
        print(f"\n== {msg}")

    def done(self):
        print(f"\n-- {self.name}: {self.npass} passed, {self.nfail} failed")
        return self.nfail == 0


# ----------------------------------------------------------------------------
# Elementary number theory
# ----------------------------------------------------------------------------


def legendre5(n):
    """chi_5(n) = (n/5)."""
    return [0, 1, -1, -1, 1][n % 5]


def kronecker(D, n):
    """Kronecker symbol (D/n) for n > 0 (D a discriminant)."""
    if n == 0:
        return 1 if abs(D) == 1 else 0
    res = 1
    while n % 2 == 0:
        n //= 2
        if D % 2 == 0:
            return 0
        res *= 1 if D % 8 in (1, 7) else -1
    # Jacobi (D/n) for odd n
    a, m = D % n, n
    while a:
        while a % 2 == 0:
            a //= 2
            if m % 8 in (3, 5):
                res = -res
        a, m = m, a
        if a % 4 == 3 and m % 4 == 3:
            res = -res
        a %= m
    return res if m == 1 else 0


def factorint(n):
    f, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def is_prime(n):
    return n > 1 and factorint(n) == {n: 1}


def is_fundamental(D):
    if D % 4 == 1:
        return all(e == 1 for e in factorint(abs(D)).values())
    if D % 4 == 0:
        m = D // 4
        if m % 4 not in (2, 3):
            return False
        return all(e == 1 for e in factorint(abs(m)).values())
    return False


def mobius(n):
    f = factorint(n)
    if any(e > 1 for e in f.values()):
        return 0
    return -1 if len(f) % 2 else 1


def divisors(n):
    ds = [1]
    for p, e in factorint(n).items():
        ds = [d * p**k for d in ds for k in range(e + 1)]
    return sorted(ds)


# ----------------------------------------------------------------------------
# Binary quadratic forms
# ----------------------------------------------------------------------------


def disc(f):
    a, b, c = f
    return b * b - 4 * a * c


def reduce_form(f):
    a, b, c = f
    D = b * b - 4 * a * c
    while True:
        if c < a:
            a, b, c = c, -b, a
        # normalise b into (-a, a]
        if not (-a < b <= a):
            k = (a - b) // (2 * a)
            b2 = b + 2 * a * k
            c = (b2 * b2 - D) // (4 * a)
            b = b2
            continue
        if c < a:
            continue
        if a == c and b < 0:
            b = -b
        return (a, b, c)


def compose(f1, f2):
    """Gauss composition (Shanks/Cohen Alg. 5.4.7 style), then reduction."""
    a1, b1, c1 = f1
    a2, b2, c2 = f2
    D = disc(f1)
    if a1 > a2:
        a1, b1, c1, a2, b2, c2 = a2, b2, c2, a1, b1, c1
    s = (b1 + b2) // 2
    n = b2 - s
    # extended gcd of a1, a2
    d, u, v = _egcd(a2, a1)  # u*a2 + v*a1 = d
    if d == 1:
        A = -u * n
        d1 = d
    elif s % d == 0:
        A = -u * n
        d1 = d
        a1 //= d1
        a2 //= d1
        s //= d1
    else:
        d1, u1, v1 = _egcd(s, d)  # u1*s + v1*d = d1
        if d1 > 1:
            a1 //= d1
            a2 //= d1
            s //= d1
            d //= d1
        c1m = c1 % d
        c2m = c2 % d
        l = (-u1 * (u * c1m + v * c2m)) % d
        A = -u * (n // d) + l * (a1 // d)
    A %= a1
    A1 = a1 - A
    if A1 < A:
        A = -A1
    # build composite directly (no partial reduction)
    a3 = a1 * a2
    b3 = 2 * a2 * A + b2
    c3 = (b3 * b3 - D) // (4 * a3)
    return reduce_form((a3, b3, c3))


def _egcd(a, b):
    """Return (g, x, y) with x*a + y*b = g >= 0."""
    x0, y0, x1, y1 = 1, 0, 0, 1
    while b:
        q, a, b = a // b, b, a % b
        x0, x1 = x1, x0 - q * x1
        y0, y1 = y1, y0 - q * y1
    if a < 0:
        a, x0, y0 = -a, -x0, -y0
    return a, x0, y0


def compose_slow(f1, f2):
    """Dirichlet composition via united forms (used to cross-check compose)."""
    a1, b1, c1 = f1
    a2, b2, c2 = f2
    D = disc(f1)
    beta = (b1 + b2) // 2
    e, x, y = _egcd(a1, a2)
    e2, z, t = _egcd(e, beta)  # z*e + t*beta = e2
    # u*a1 + v*a2 + w*beta = e2
    u, v, w = z * x, z * y, t
    A = a1 * a2 // (e2 * e2)
    B = b2 + 2 * (a2 // e2) * (v * (beta - b2) - w * c2)
    B %= 2 * A
    C = (B * B - D) // (4 * A)
    assert B * B - 4 * A * C == D
    return reduce_form((A, B, C))


def inverse(f):
    a, b, c = f
    return reduce_form((a, -b, c))


def identity_form(D):
    return reduce_form((1, D % 2, (D % 2 - D) // 4))


def reduced_forms(D):
    """All reduced primitive positive definite forms of discriminant D < 0."""
    out = []
    a = 1
    while 3 * a * a <= -D:
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a):
                continue
            c = (b * b - D) // (4 * a)
            if c < a or (a == c and b < 0):
                continue
            if math.gcd(math.gcd(a, b), c) != 1:
                continue
            out.append((a, b, c))
        a += 1
    return out


def form_power(f, k):
    D = disc(f)
    res = identity_form(D)
    base = f
    if k < 0:
        base = inverse(f)
        k = -k
    while k:
        if k & 1:
            res = compose(res, base)
        base = compose(base, base)
        k >>= 1
    return res


def form_order(f):
    e = identity_form(disc(f))
    k, g = 1, f
    while g != e:
        g = compose(g, f)
        k += 1
    return k


def power_table(g):
    """[g^0, g^1, ..., g^{ord-1}] as reduced forms."""
    e = identity_form(disc(g))
    tab = [e]
    x = g
    while x != e:
        tab.append(x)
        x = compose(x, g)
    return tab


def cyclic_generator(D, prefer=None):
    forms = reduced_forms(D)
    h = len(forms)
    if prefer is not None:
        p = reduce_form(prefer)
        if form_order(p) == h:
            return p
    for f in forms:
        if form_order(f) == h:
            return f
    return None


def find_system(D, classes, cond, Amax=4000):
    """For each class (reduced form) find a primitive form [A,B,C] in it whose
    coefficients satisfy cond(A,B,C).  Returns dict class -> form."""
    want = set(classes)
    found = {}
    for A in range(1, Amax):
        for B in range(-2 * A * 6, 2 * A * 6 + 1):
            if (B * B - D) % (4 * A):
                continue
            C = (B * B - D) // (4 * A)
            if math.gcd(math.gcd(A, B), C) != 1:
                continue
            if not cond(A, B, C):
                continue
            r = reduce_form((A, B, C))
            if r in want and r not in found:
                found[r] = (A, B, C)
        if len(found) == len(want):
            return found
    raise RuntimeError("system not found")


# ----------------------------------------------------------------------------
# Decimal complex arithmetic
# ----------------------------------------------------------------------------


def set_prec(p):
    getcontext().prec = p


@lru_cache(maxsize=None)
def _pi(prec):
    with localcontext() as ctx:
        ctx.prec = prec + 10
        # Machin: pi = 16 atan(1/5) - 4 atan(1/239)
        def atan_inv(x):
            x = Decimal(x)
            x2 = x * x
            term = 1 / x
            s = term
            k = 1
            eps = Decimal(10) ** (-(prec + 8))
            while True:
                term = -term / x2
                t = term / (2 * k + 1)
                if abs(t) < eps:
                    break
                s += t
                k += 1
            return s
        return +(16 * atan_inv(5) - 4 * atan_inv(239))


def dpi():
    return +_pi(getcontext().prec)


def D(x):
    return Decimal(x) if not isinstance(x, Decimal) else x


def dsqrt(x):
    return D(x).sqrt()


def dcos_sin(x):
    """(cos x, sin x) for Decimal x."""
    x = D(x)
    with localcontext() as ctx:
        ctx.prec += 10
        twopi = 2 * _pi(ctx.prec)
        x = x - twopi * (x / twopi).to_integral_value()
        # halve until small, then double-angle
        k = 0
        while abs(x) > Decimal("0.01"):
            x /= 2
            k += 1
        x2 = x * x
        eps = Decimal(10) ** (-(ctx.prec + 2))
        c, s = Decimal(1), x
        term_c, term_s = Decimal(1), x
        n = 1
        while True:
            term_c = -term_c * x2 / ((2 * n - 1) * (2 * n))
            term_s = -term_s * x2 / ((2 * n) * (2 * n + 1))
            c += term_c
            s += term_s
            if abs(term_c) < eps and abs(term_s) < eps:
                break
            n += 1
        for _ in range(k):
            c, s = c * c - s * s, 2 * s * c
    return +c, +s


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cdiv(a, b):
    den = b[0] * b[0] + b[1] * b[1]
    return ((a[0] * b[0] + a[1] * b[1]) / den, (a[1] * b[0] - a[0] * b[1]) / den)


def cabs2(a):
    return a[0] * a[0] + a[1] * a[1]


def cabs(a):
    return cabs2(a).sqrt()


def cexp(z):
    r = D(z[0]).exp()
    c, s = dcos_sin(z[1])
    return (r * c, r * s)


def cpow_int(a, k):
    res = (Decimal(1), Decimal(0))
    base = a
    if k < 0:
        base = cdiv((Decimal(1), Decimal(0)), a)
        k = -k
    while k:
        if k & 1:
            res = cmul(res, base)
        base = cmul(base, base)
        k >>= 1
    return res


def cconj(a):
    return (a[0], -a[1])


def tau_from_form(A, B, Dd, scale=1):
    """CM point (-B + sqrt(D))/(2A), divided by `scale`, as Decimal pair."""
    re = D(-B) / D(2 * A * scale)
    im = dsqrt(-Dd) / D(2 * A * scale)
    return (re, im)


def qpoch_terms(im):
    """number of product terms for tolerance 10^-(prec+5) at Im tau = im."""
    prec = getcontext().prec
    return int((prec + 8) * math.log(10) / (2 * math.pi * float(im))) + 2


def eta(tau):
    """Dedekind eta at tau = (re, im) with im > 0 (Decimal pair)."""
    pi = dpi()
    q = cexp((-2 * pi * tau[1], 2 * pi * tau[0]))
    pre = cexp((-pi * tau[1] / 12, pi * tau[0] / 12))
    P = (Decimal(1), Decimal(0))
    qn = q
    for _ in range(qpoch_terms(tau[1])):
        P = cmul(P, (1 - qn[0], -qn[1]))
        qn = cmul(qn, q)
    return cmul(pre, P)


def log_abs_eta(tau):
    """log |eta(tau)|, computed with real arithmetic only."""
    pi = dpi()
    y = tau[1]
    rho = (-2 * pi * y).exp()
    c, s = dcos_sin(2 * pi * tau[0])
    # |1 - q^n|^2 = 1 - 2 rho^n cos(2 pi n x) + rho^{2n}
    tot = -pi * y / 12
    rn = rho
    cn, sn = c, s
    prod = Decimal(1)
    for _ in range(qpoch_terms(y)):
        prod *= 1 - 2 * rn * cn + rn * rn
        rn *= rho
        cn, sn = cn * c - sn * s, sn * c + cn * s
    return tot + prod.ln() / 2


def F_form(f, Dd):
    """Kronecker eta invariant F(A) = |eta(z_A)|^2 / sqrt(a)."""
    a, b, c = f
    return (2 * log_abs_eta(tau_from_form(a, b, Dd))).exp() / dsqrt(a)


def logF_form(f, Dd):
    a, b, c = f
    return 2 * log_abs_eta(tau_from_form(a, b, Dd)) - D(a).ln() / 2


def w5(tau):
    """generalised Weber function w5(tau) = eta(tau/5)/eta(tau)."""
    t5 = (tau[0] / 5, tau[1] / 5)
    return cdiv(eta(t5), eta(tau))


def rr_real(q, sign=1, terms=None):
    """R(q) = q^{1/5} prod (1-q^n)^{chi5(n)} for real 0<q<1 (sign=+1),
    or S(q) = -R(-q) = q^{1/5} prod (1-(-q)^n)^{chi5(n)} (sign=-1)."""
    q = D(q)
    prec = getcontext().prec
    if terms is None:
        terms = int((prec + 8) * math.log(10) / -math.log(float(q))) + 5
    num = Decimal(1)
    den = Decimal(1)
    qn = Decimal(1)
    sq = sign * q
    for n in range(1, terms + 1):
        qn *= sq
        e = legendre5(n)
        if e == 1:
            num *= 1 - qn
        elif e == -1:
            den *= 1 - qn
    return (q.ln() / 5).exp() * num / den


def rr_tau(tau):
    """r(tau) = q^{1/5} prod (1-q^n)^{chi5(n)}, q = e^{2 pi i tau} (complex)."""
    pi = dpi()
    q = cexp((-2 * pi * tau[1], 2 * pi * tau[0]))
    q15 = cexp((-2 * pi * tau[1] / 5, 2 * pi * tau[0] / 5))
    num = (Decimal(1), Decimal(0))
    den = (Decimal(1), Decimal(0))
    qn = (Decimal(1), Decimal(0))
    for n in range(1, qpoch_terms(tau[1]) + 1):
        qn = cmul(qn, q)
        e = legendre5(n)
        if e == 1:
            num = cmul(num, (1 - qn[0], -qn[1]))
        elif e == -1:
            den = cmul(den, (1 - qn[0], -qn[1]))
    return cmul(q15, cdiv(num, den))


def darcosh(x):
    x = D(x)
    return (x + (x * x - 1).sqrt()).ln()


# ----------------------------------------------------------------------------
# Hecke L(1)-values of class-group characters (float, theta/Mellin method)
# ----------------------------------------------------------------------------


def E1(x):
    """Exponential integral E1(x), x > 0 (float)."""
    if x < 1.0:
        s, term, k = 0.0, 1.0, 1
        while True:
            term *= -x / k
            t = -term / k
            s += t
            if abs(t) < 1e-18:
                break
            k += 1
        return -0.5772156649015329 - math.log(x) + s
    # continued fraction (Lentz)
    tiny = 1e-300
    b = x + 1.0
    c = 1.0 / tiny
    d = 1.0 / b
    h = d
    for i in range(1, 500):
        an = -i * i
        b += 2.0
        d = 1.0 / (an * d + b)
        c = b + an / c
        de = c * d
        h *= de
        if abs(de - 1.0) < 1e-16:
            break
    return h * math.exp(-x)


def rep_counts(f, nmax):
    """r_f(n) = #{(x,y) in Z^2 : f(x,y) = n} for 0 <= n <= nmax."""
    a, b, c = f
    Dd = b * b - 4 * a * c
    cnt = [0] * (nmax + 1)
    ymax = int(math.sqrt(4 * a * nmax / -Dd)) + 1
    for y in range(-ymax, ymax + 1):
        # a x^2 + b x y + c y^2 <= nmax
        disc_ = b * b * y * y - 4 * a * (c * y * y - nmax)
        if disc_ < 0:
            continue
        r = math.sqrt(disc_)
        x0 = int(math.floor((-b * y - r) / (2 * a))) - 1
        x1 = int(math.ceil((-b * y + r) / (2 * a))) + 1
        for x in range(x0, x1 + 1):
            v = a * x * x + b * x * y + c * y * y
            if 0 <= v <= nmax:
                cnt[v] += 1
    return cnt


def hecke_L1_classgroup(Dd, forms, chivals, tol=1e-16):
    """L_K(1, chi) for a class-group character chi given by its values on the
    list `forms` (one per class).  Uses the weight-one theta series
    theta_chi = (1/2) sum_A chi(A) theta_A of level |D| and its Fricke
    functional equation; the root number eps is computed numerically and
    returned together with L."""
    N = -Dd
    sq = math.sqrt(N)
    nmax = int(sq * (math.log(1 / tol) + 5) / (2 * math.pi)) + 10
    a = [0j] * (nmax + 1)
    for f, ch in zip(forms, chivals):
        rc = rep_counts(f, nmax)
        for n in range(1, nmax + 1):
            if rc[n]:
                a[n] += ch * rc[n] / 2
    # root number from g(1/y) = eps * y * conj-g(y), g(y) = f(iy/sqrt N)
    def g(y, conj=False):
        return sum((a[n].conjugate() if conj else a[n]) * math.exp(-2 * math.pi * n * y / sq)
                   for n in range(1, nmax + 1))
    y0 = 1.1
    eps = g(1 / y0) / (y0 * g(y0, True))
    y1 = 1.37
    eps1 = g(1 / y1) / (y1 * g(y1, True))
    S1 = 0j
    S2 = 0j
    for n in range(1, nmax + 1):
        if a[n] == 0:
            continue
        x = 2 * math.pi * n / sq
        S1 += a[n] * math.exp(-x) / x
        S2 += a[n].conjugate() * E1(x)
    L = (2 * math.pi / sq) * (S1 + eps * S2)
    return L, eps, abs(eps - eps1)


# ----------------------------------------------------------------------------
# Split case: difference of ray-class partial zeta values (float)
# ----------------------------------------------------------------------------


def split_twisted_sum(Dd, c, ymax=None):
    """S = sum_{(x,y) != 0} ((x + c y)/5) / Q(x,y),  Q = x^2 + xy + (1-D)/4 y^2,
    evaluated by Poisson summation in x (exponentially convergent in y)."""
    pi = math.pi
    # y = 0 term: sum_{x != 0} (x/5)/x^2 = sum_r (r/5) pi^2 / (25 sin^2(pi r/5))
    S = sum(legendre5(r) * pi**2 / (25 * math.sin(pi * r / 5) ** 2) for r in range(1, 5))
    if ymax is None:
        ymax = int(60 / (pi * math.sqrt(-Dd) / 5)) + 3
    for y in range(-ymax, ymax + 1):
        if y == 0:
            continue
        beta = math.sqrt(-Dd) * abs(y) / 2
        b = beta / 5
        for r in range(5):
            ch = legendre5(r + c * y)
            if ch == 0:
                continue
            aa = (r + y / 2) / 5
            # (1/25) (pi/b) [sinh/(cosh - cos)]; the constant part cancels over r
            cs = math.cos(2 * pi * aa)
            e = math.exp(-2 * pi * b)
            val = (cs - e) / (math.cosh(2 * pi * b) - cs) if b < 300 else 0.0
            S += ch * (pi / (25 * b)) * val
    return S


# ----------------------------------------------------------------------------
# Exact polynomial arithmetic.  Polynomials are coefficient lists, low -> high.
# ----------------------------------------------------------------------------


def pnorm(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def padd(p, q):
    n = max(len(p), len(q))
    return pnorm([(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)])


def pscale(p, s):
    return pnorm([s * x for x in p])


def pmul(p, q):
    if not p or not q:
        return []
    out = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        if x == 0:
            continue
        for j, y in enumerate(q):
            out[i + j] += x * y
    return pnorm(out)


def ppow(p, k):
    res = [1]
    for _ in range(k):
        res = pmul(res, p)
    return res


def pdivmod(p, q):
    """division over a field (Fraction coefficients)."""
    p = [Fraction(x) for x in p]
    q = [Fraction(x) for x in pnorm(q)]
    out = [Fraction(0)] * max(len(p) - len(q) + 1, 1)
    while len(pnorm(p)) >= len(q):
        p = pnorm(p)
        k = len(p) - len(q)
        coef = p[-1] / q[-1]
        out[k] = coef
        for i, y in enumerate(q):
            p[i + k] -= coef * y
        p = pnorm(p)
        if not p:
            break
    return pnorm(out), pnorm(p)


def pcompose(p, q):
    """p(q(x))."""
    res = []
    for c in reversed(p):
        res = padd(pmul(res, q), [c])
    return res


def peval(p, x):
    s = 0
    for c in reversed(p):
        s = s * x + c
    return s


def reciprocal_lift(Q, h):
    """Given Q(Y) of degree h, return X^h Q(X - 1/X)... as list.  Uses
    Y = X - X^{-1}: X^h * Y^k = X^{h-k} (X^2 - 1)^k."""
    out = []
    for k, c in enumerate(Q):
        if c == 0:
            continue
        term = pmul([0] * (h - k) + [1], ppow([-1, 0, 1], k))
        out = padd(out, pscale(term, c))
    return out


def reciprocal_lift_plus(Q, h):
    """X^h Q(X + 1/X)."""
    out = []
    for k, c in enumerate(Q):
        if c == 0:
            continue
        term = pmul([0] * (h - k) + [1], ppow([1, 0, 1], k))
        out = padd(out, pscale(term, c))
    return out


# ---- polynomials over F_p --------------------------------------------------


def fp_norm(p, P):
    return pnorm([x % P for x in p])


def fp_divmod(a, b, P):
    a = fp_norm(a, P)
    b = fp_norm(b, P)
    inv = pow(b[-1], P - 2, P)
    q = [0] * max(len(a) - len(b) + 1, 1)
    a = list(a)
    while len(a) >= len(b) and a:
        k = len(a) - len(b)
        c = a[-1] * inv % P
        q[k] = c
        for i, y in enumerate(b):
            a[i + k] = (a[i + k] - c * y) % P
        a = pnorm(a)
    return fp_norm(q, P), a


def fp_gcd(a, b, P):
    a, b = fp_norm(a, P), fp_norm(b, P)
    while b:
        a, b = b, fp_divmod(a, b, P)[1]
    if a:
        inv = pow(a[-1], P - 2, P)
        a = [x * inv % P for x in a]
    return a


def fp_mulmod(a, b, m, P):
    return fp_divmod(pmul(a, b), m, P)[1]


def fp_powmod(a, e, m, P):
    res = [1]
    base = fp_divmod(a, m, P)[1]
    while e:
        if e & 1:
            res = fp_mulmod(res, base, m, P)
        base = fp_mulmod(base, base, m, P)
        e >>= 1
    return res


def fp_deriv(a, P):
    return fp_norm([i * a[i] for i in range(1, len(a))], P)


def fp_irreducible(f, P):
    """Rabin-style test: f (monic after scaling) irreducible over F_p."""
    f = fp_norm(f, P)
    n = len(f) - 1
    if n <= 0:
        return False
    inv = pow(f[-1], P - 2, P)
    f = [x * inv % P for x in f]
    if len(fp_gcd(f, fp_deriv(f, P), P)) != 1:
        return False
    x = [0, 1]
    xp = x
    for k in range(1, n // 2 + 1):
        xp = fp_powmod(xp, P, f, P)
        g = fp_gcd(f, padd(xp, [0, -1]), P)
        if len(g) > 1:
            return False
    return True


def find_irreducible_prime(f, pmax=20000, skip=()):
    """Smallest prime p (not dividing the leading coefficient / discriminant
    issues are handled by the squarefree test) with f irreducible mod p."""
    for P in range(3, pmax):
        if not is_prime(P) or P in skip:
            continue
        if f[-1] % P == 0:
            continue
        if fp_irreducible(f, P):
            return P
    return None


# ---- arithmetic in Q(sqrt d): pairs (a, b) = a + b sqrt d ---------------------


class Quad:
    __slots__ = ("a", "b", "d")

    def __init__(self, a, b=0, d=5):
        self.a = Fraction(a)
        self.b = Fraction(b)
        self.d = d

    def __add__(self, o):
        o = _q(o, self.d)
        return Quad(self.a + o.a, self.b + o.b, self.d)

    __radd__ = __add__

    def __neg__(self):
        return Quad(-self.a, -self.b, self.d)

    def __sub__(self, o):
        return self + (-_q(o, self.d))

    def __rsub__(self, o):
        return _q(o, self.d) - self

    def __mul__(self, o):
        o = _q(o, self.d)
        return Quad(self.a * o.a + self.d * self.b * o.b, self.a * o.b + self.b * o.a, self.d)

    __rmul__ = __mul__

    def conj(self):
        return Quad(self.a, -self.b, self.d)

    def __eq__(self, o):
        o = _q(o, self.d)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b, self.d))

    def is_zero(self):
        return self.a == 0 and self.b == 0

    def is_rational(self):
        return self.b == 0

    def __repr__(self):
        return f"({self.a} + {self.b}*sqrt({self.d}))"

    def to_decimal(self, sqrt_d):
        return D(self.a.numerator) / D(self.a.denominator) + \
            D(self.b.numerator) / D(self.b.denominator) * sqrt_d


def _q(x, d):
    return x if isinstance(x, Quad) else Quad(x, 0, d)


def qpnorm(p):
    p = list(p)
    while p and (p[-1] == 0 if not isinstance(p[-1], Quad) else p[-1].is_zero()):
        p.pop()
    return p


def qpmul(p, q, d):
    out = [Quad(0, 0, d) for _ in range(len(p) + len(q) - 1)]
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] = out[i + j] + _q(x, d) * _q(y, d)
    return out


def qpconj(p, d):
    return [_q(x, d).conj() for x in p]


def frac_to_decimal(x):
    x = Fraction(x)
    return D(x.numerator) / D(x.denominator)


def decimal_close(x, y, digits):
    return abs(D(x) - D(y)) <= D(10) ** (-digits) * max(Decimal(1), abs(D(y)))


def matches_printed(x, s):
    """True if the printed decimal string s agrees with x to all printed
    places (allowing either truncation or rounding of the last digit)."""
    s = s.rstrip(".").strip()
    dec = len(s.split(".")[1]) if "." in s else 0
    return abs(D(x) - Decimal(s)) < Decimal(10) ** (-dec)


def j_invariant(tau):
    """Klein j(tau) = E4^3 / Delta (Decimal complex)."""
    pi = dpi()
    q = cexp((-2 * pi * tau[1], 2 * pi * tau[0]))
    nterms = qpoch_terms(tau[1])
    E4 = (Decimal(1), Decimal(0))
    qn = (Decimal(1), Decimal(0))
    for n in range(1, nterms + 1):
        qn = cmul(qn, q)
        s3 = sum(dd ** 3 for dd in divisors(n))
        E4 = (E4[0] + 240 * s3 * qn[0], E4[1] + 240 * s3 * qn[1])
    e = eta(tau)
    Delta = cpow_int(e, 24)
    return cdiv(cpow_int(E4, 3), Delta)


def ramanujan_G(n):
    """Ramanujan class invariant G_n = 2^{-1/4} q^{-1/24} prod (1+q^{2k-1}),
    q = exp(-pi sqrt n), n > 0 a Decimal/Fraction."""
    pi = dpi()
    q = (-pi * D(n).sqrt()).exp()
    terms = int((getcontext().prec + 8) * math.log(10) / -math.log(float(q))) + 5
    P = Decimal(1)
    qn = q
    q2 = q * q
    for _ in range(terms):
        P *= 1 + qn
        qn *= q2
    return (-(D(2).ln()) / 4 - q.ln() / 24).exp() * P


def interpolate(xs, ys):
    """Lagrange interpolation over Q: coefficient list low->high."""
    n = len(xs)
    res = [Fraction(0)] * n
    for i in range(n):
        num = [Fraction(1)]
        den = Fraction(1)
        for j in range(n):
            if j == i:
                continue
            num = pmul(num, [Fraction(-xs[j]), Fraction(1)])
            den *= xs[i] - xs[j]
        for k, c in enumerate(num):
            res[k] += c * ys[i] / den
    return pnorm(res)


def int_det(M):
    """exact determinant (Bareiss) of an integer matrix."""
    M = [list(r) for r in M]
    n = len(M)
    sign = 1
    prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for i in range(k + 1, n):
                if M[i][k] != 0:
                    M[k], M[i] = M[i], M[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


def sylvester(f, g):
    """Sylvester matrix of f, g (coefficient lists low->high)."""
    m, n = len(f) - 1, len(g) - 1
    F, G = f[::-1], g[::-1]
    rows = []
    for i in range(n):
        rows.append([0] * i + F + [0] * (n - 1 - i))
    for i in range(m):
        rows.append([0] * i + G + [0] * (m - 1 - i))
    return rows


def twisted_form_sum(a, b, c, l1, l2):
    """S = sum_{(x,y) != 0} chi5(l1 x + l2 y) / (a x^2 + b x y + c y^2)   (float),
    for a positive definite form with 5 not dividing a*l1.  Poisson summation in
    x; the y-sum converges exponentially."""
    pi = math.pi
    Dd = b * b - 4 * a * c
    S = legendre5(l1) / a * sum(legendre5(r) * pi ** 2 / (25 * math.sin(pi * r / 5) ** 2) for r in range(1, 5))
    ymax = int(80 * a / (pi * math.sqrt(-Dd) / 5)) + 3
    for y in range(-ymax, ymax + 1):
        if y == 0:
            continue
        beta = math.sqrt(-Dd) * abs(y) / (2 * a)
        bb = beta / 5
        if 2 * pi * bb > 700:
            continue
        for r in range(5):
            ch = legendre5(l1 * r + l2 * y)
            if ch == 0:
                continue
            al = (r + b * y / (2 * a)) / 5
            cs = math.cos(2 * pi * al)
            val = (cs - math.exp(-2 * pi * bb)) / (math.cosh(2 * pi * bb) - cs)
            S += ch * pi / (25 * a * bb) * val
    return S


def fp_factor_degrees(f, P):
    """degrees of the irreducible factors of a squarefree f mod P (DDF);
    returns None if f is not squarefree mod P."""
    f = fp_norm(f, P)
    inv = pow(f[-1], P - 2, P)
    f = [x * inv % P for x in f]
    if len(fp_gcd(f, fp_deriv(f, P), P)) != 1:
        return None
    degs = []
    xp = [0, 1]
    d = 0
    g = f
    while len(g) - 1 >= 2 * (d + 1):
        d += 1
        xp = fp_powmod(xp, P, g, P)
        h = fp_gcd(g, padd(xp, [0, -1]), P)
        k = len(h) - 1
        if k:
            degs += [d] * (k // d)
            g = fp_divmod(g, h, P)[0]
            xp = fp_divmod(xp, g, P)[1] if len(g) > 1 else [0]
    if len(g) > 1:
        degs.append(len(g) - 1)
    return sorted(degs)


def irreducible_by_patterns(f, nprimes=60, pmax=5000):
    """Prove f in Z[x] irreducible over Q from factorisation patterns modulo
    primes: a factor of degree d over Q forces, for every good prime, a
    sub-multiset of the mod-p degrees summing to d.  Returns (bool, primes)."""
    n = len(f) - 1
    possible = set(range(1, n))
    used = []
    for P in range(3, pmax):
        if not is_prime(P) or f[-1] % P == 0:
            continue
        degs = fp_factor_degrees(f, P)
        if degs is None:
            continue
        sums = {0}
        for dd in degs:
            sums |= {s + dd for s in sums}
        newp = possible & sums
        if newp != possible:
            used.append(P)
        possible = newp
        if not possible:
            return True, used
    return False, used
