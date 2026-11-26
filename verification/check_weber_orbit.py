"""Section 4 (algebraic part): the level-5 generalised-Weber realisation of the
mirrors and the field-degree statements.

  * Theorem 4.3: for every example a 5-system exists and
    F(g^{2M-j})/F(g^j) = |w5(tau_j)|^2 / sqrt5 for all j (indeed all 0<=j<h);
  * (30): w5(-5/z) = sqrt5 / w5(z) at random points;
  * w5(-conj z) = conj w5(z);
  * the 15-system of Theorem 4.7: existence (gcd(A,15)=1, 15|B, 5|C), the
    inverse and Fricke-image forms represent g^{-j}, g^{2M-j}, g^{j+2M} and are
    admissible, and (31) R_j = w5(tau)/w5(W5(-tau)) holds as complex numbers;
  * Galois structure of the orbit: the conjugates
        U_{j,i} = Z_{j+i} conj(Z_{j-i}) / 125   (Z = w5^6, 5-system)
        V_{j,i} = W_{j+i} conj(W_{j-i}) / 5     (W = w5^2, 15-system)
    give polynomials with rational coefficients, the half-turn conjugate is
    the inverse ((21), (29)), and the stabiliser computations behind (13), (22);
  * Theorem 3.4 for h = 4 and h = 8: an explicit sign choice of the square
    roots of the V-conjugates yields an integral, reciprocal, irreducible
    polynomial of degree h for R_j; Y_j = R_j + 1/R_j has degree h/2 and
    degree h/4 over Q(sqrt5).
"""
import itertools
import math
import random
import sys
from decimal import Decimal
from fractions import Fraction

import rrlib as L

R = L.Report("check_weber_orbit")
L.set_prec(70)
s5 = L.dsqrt(5)
one = (Decimal(1), Decimal(0))


def poly_from_roots(roots):
    poly = [one]
    for u in roots:
        new = [(Decimal(0), Decimal(0))] * (len(poly) + 1)
        for k, c in enumerate(poly):
            new[k + 1] = (new[k + 1][0] + c[0], new[k + 1][1] + c[1])
            uc = L.cmul(c, u)
            new[k] = (new[k][0] - uc[0], new[k][1] - uc[1])
        poly = new
    return poly


def rationalise(poly, den_base, maxpow, tol):
    """round complex coefficients to rationals with denominator den_base^e."""
    out = []
    worst = Decimal(0)
    for c in poly:
        if abs(c[1]) > tol * max(1, abs(c[0])):
            return None, abs(c[1])
        best = None
        for e in range(maxpow + 1):
            v = c[0] * den_base ** e
            n = v.to_integral_value()
            if abs(v - n) < tol * max(1, abs(v)):
                best = Fraction(int(n), den_base ** e)
                worst = max(worst, abs(v - n))
                break
        if best is None:
            return None, None
        out.append(best)
    return out, worst


R.section("Fricke identity (30) and real-coefficient symmetry")
random.seed(1)
ok30 = ok_conj = True
for _ in range(5):
    z = (Decimal(random.uniform(-1, 1)), Decimal(random.uniform(0.4, 1.5)))
    wz = L.w5(z)
    den = z[0] ** 2 + z[1] ** 2
    Wz = (-5 * z[0] / den, 5 * z[1] / den)  # -5/z
    lhs = L.w5(Wz)
    rhs = L.cdiv((s5, Decimal(0)), wz)
    ok30 &= abs(lhs[0] - rhs[0]) + abs(lhs[1] - rhs[1]) < Decimal(10) ** -55
    wm = L.w5((-z[0], z[1]))
    ok_conj &= abs(wm[0] - wz[0]) + abs(wm[1] + wz[1]) < Decimal(10) ** -55
R.check(ok30, "w5(-5/z) = sqrt5 / w5(z) at five random points")
R.check(ok_conj, "w5(-conj z) = conj w5(z)")

EXAMPLES = [(-155, (3, 1, 13)), (-95, (2, 1, 12)), (-895, (2, 1, 112)), (-3295, (2, -1, 412))]
for Dd, g in EXAMPLES:
    R.section(f"D = {Dd}")
    tab = L.power_table(g)
    h = len(tab)
    M = h // 4
    idx = {t: i for i, t in enumerate(tab)}
    f = [L.logF_form(t, Dd) for t in tab]
    sys5 = L.find_system(Dd, tab, lambda A, B, C: math.gcd(A, 5) == 1 and C % 5 == 0 and B % 10 == 5)
    R.check(len(sys5) == h, f"a 5-system exists (one admissible form for each of the {h} classes)")
    ok = True
    ok_shift = True
    Z = {}
    for t, (A, B, C) in sys5.items():
        j = idx[t]
        ok_shift &= L.reduce_form((5 * A, B, C // 5)) == tab[(j + 2 * M) % h]
        w = L.w5(L.tau_from_form(A, B, Dd))
        ok &= abs(L.cabs2(w) / s5 - (f[(2 * M - j) % h] - f[j]).exp()) < Decimal(10) ** -55
        Z[j] = L.cpow_int(w, 6)
    R.check(ok_shift, "tau_j/5 represents g^{j+2M}")
    R.check(ok, "Theorem 4.3 / (10): F(g^{2M-j})/F(g^j) = |w5(tau_j)|^2/sqrt5 for every j mod h")
    # 15-system
    sys15 = L.find_system(Dd, tab, lambda A, B, C: math.gcd(A, 15) == 1 and B % 15 == 0 and C % 5 == 0)
    R.check(len(sys15) == h, "a 15-system exists (gcd(A,15)=1, 15|B, 5|C)")
    ok_inv = ok_adm = ok31 = True
    W = {}
    for t, (A, B, C) in sys15.items():
        j = idx[t]
        ok_inv &= L.reduce_form((A, -B, C)) == tab[(-j) % h]
        fr1 = (C // 5, B, 5 * A)   # W5(-tau)
        fr2 = (C // 5, -B, 5 * A)  # W5(tau)
        ok_inv &= L.reduce_form(fr1) == tab[(2 * M - j) % h] and L.reduce_form(fr2) == tab[(j + 2 * M) % h]
        ok_adm &= (math.gcd(C // 5, 15) == 1 and C % 25 != 0 and C % 3 != 0)
        tau = L.tau_from_form(A, B, Dd)
        a = L.w5(tau)
        mt = (-tau[0], tau[1])
        den = mt[0] ** 2 + mt[1] ** 2
        b = L.w5((-5 * mt[0] / den, 5 * mt[1] / den))
        q = L.cdiv(a, b)
        if j < M:
            Rj = (f[(2 * M - j) % h] - f[j]).exp()
            ok31 &= abs(q[0] - Rj) < Decimal(10) ** -55 and abs(q[1]) < Decimal(10) ** -55
        W[j] = L.cpow_int(a, 2)
    R.check(ok_inv, "inverse form [A,-B,C] gives g^-j; [C/5,B,5A] gives g^{2M-j}; [C/5,-B,5A] gives g^{j+2M}")
    R.check(ok_adm, "the Fricke-image forms are again admissible (gcd(C/5,15)=1, 5||C, 3 does not divide C)")
    R.check(ok31, "(31): R_j = w5(tau)/w5(W5(-tau)) exactly (positive real) for 0 <= j < M")
    # conjugate polynomials
    for j in range(M):
        U = [L.cdiv(L.cmul(Z[(j + i) % h], L.cconj(Z[(j - i) % h])), (Decimal(125), Decimal(0))) for i in range(h)]
        V = [L.cdiv(L.cmul(W[(j + i) % h], L.cconj(W[(j - i) % h])), (Decimal(5), Decimal(0))) for i in range(h)]
        Rj = (f[(2 * M - j) % h] - f[j]).exp()
        half = abs(U[2 * M][0] * Rj ** 6 - 1) + abs(U[2 * M][1]) + abs(V[2 * M][0] * Rj ** 2 - 1) + abs(V[2 * M][1])
        R.check(half < Decimal(10) ** -45, f"j={j}: half-turn conjugates U_(j,2M) = R_j^-6 and V_(j,2M) = R_j^-2 ((21),(29))")
        if h <= 16:
            pU, eU = rationalise(poly_from_roots(U), 125, h, Decimal(10) ** -30)
            pV, eV = rationalise(poly_from_roots(V), 5, h, Decimal(10) ** -30)
            R.check(pU is not None and pV is not None,
                    f"j={j}: prod (X - U_(j,i)) and prod (X - V_(j,i)) have rational coefficients (5-power denominators)")
            if pV is not None:
                distinct = len(set(round(float(v[0]), 6) + 1j * round(float(v[1]), 6) for v in V)) == h
                R.check(distinct, f"j={j}: the {h} conjugates V_(j,i) are distinct, so [Q(R_j^2):Q] = h (Theorem 4.7, (22))")
    if h > 8:
        continue
    # Theorem 3.4 for small h: sign search for the conjugates of R_j
    for j in range(M):
        V = [L.cdiv(L.cmul(W[(j + i) % h], L.cconj(W[(j - i) % h])), (Decimal(5), Decimal(0))) for i in range(h)]
        sq = []
        for v in V:
            r = L.cabs(v)
            # principal square root
            re = ((r + v[0]) / 2).sqrt()
            im = ((r - v[0]) / 2).sqrt()
            if v[1] < 0:
                im = -im
            sq.append((re, im))
        found = None
        for signs in itertools.product((1, -1), repeat=h - 1):
            roots = [sq[0]] + [(s * x[0], s * x[1]) for s, x in zip(signs, sq[1:])]
            p, e = rationalise(poly_from_roots(roots), 5, 2 * h, Decimal(10) ** -30)
            if p is not None and all(c.denominator == 1 for c in p):
                found = [int(c) for c in p]
                break
        Rj = (f[(2 * M - j) % h] - f[j]).exp()
        R.check(found is not None, f"j={j}: a sign choice of sqrt(V_(j,i)) gives an integral polynomial for R_j: {found}")
        if found is None:
            continue
        R.check(abs(L.peval([Decimal(c) for c in found], Rj)) < Decimal(10) ** -40, f"j={j}: R_j is a root")
        recip = all(found[i] == found[h - i] for i in range(h + 1)) or all(found[i] == -found[h - i] for i in range(h + 1))
        R.check(recip, f"j={j}: the polynomial is (anti)reciprocal, so R_j^-1 is a conjugate ((7))")
        pr = L.find_irreducible_prime(found)
        R.check(pr is not None, f"j={j}: irreducible (mod {pr}); [Q(R_j):Q] = h = {h} ((9))")
        # Y = R + 1/R: degree h/2 polynomial via reciprocal reduction
        Ys = {}
        for v, s in zip(sq, (1,) + signs):
            pass
        roots = [sq[0]] + [(s * x[0], s * x[1]) for s, x in zip(signs, sq[1:])]
        Yr = []
        for rt in roots:
            inv = L.cdiv(one, rt)
            Yr.append((rt[0] + inv[0], rt[1] + inv[1]))
        uniq = []
        for y in Yr:
            if not any(abs(y[0] - u[0]) + abs(y[1] - u[1]) < Decimal(10) ** -30 for u in uniq):
                uniq.append(y)
        pY, _ = rationalise(poly_from_roots(uniq), 5, h, Decimal(10) ** -30)
        R.check(len(uniq) == h // 2 and pY is not None and all(c.denominator == 1 for c in pY),
                f"j={j}: Y_j = R_j + 1/R_j has the {h // 2} conjugates and integral minimal polynomial {[int(c) for c in pY] if pY else None}")
        if pY:
            pYi = [int(c) for c in pY]
            R.check(L.find_irreducible_prime(pYi) is not None, f"j={j}: that polynomial is irreducible: [Q(Y_j):Q] = h/2")
            # over Q(sqrt5): roots split into two Galois orbits of size h/4 under the genus character
            # test: the polynomial factors over Q(sqrt5) -- group roots by the genus class of i (i even/odd)
            ev = [Yr[i] for i in range(h) if i % 2 == 0]
            ue = []
            for y in ev:
                if not any(abs(y[0] - u[0]) + abs(y[1] - u[1]) < Decimal(10) ** -30 for u in ue):
                    ue.append(y)
            pe = poly_from_roots(ue)
            ok5 = True
            for c in pe:
                # c should be a + b sqrt5 with a, b in (1/2)Z: test via the conjugate root set
                if abs(c[1]) > Decimal(10) ** -30:
                    ok5 = False
            odd = [Yr[i] for i in range(h) if i % 2 == 1]
            uo = []
            for y in odd:
                if not any(abs(y[0] - u[0]) + abs(y[1] - u[1]) < Decimal(10) ** -30 for u in uo):
                    uo.append(y)
            po = poly_from_roots(uo)
            for c1, c2 in zip(pe, po):
                a2 = (c1[0] + c2[0])  # = 2a
                b2 = (c1[0] - c2[0]) / s5  # = 2b
                ok5 &= abs(a2 - a2.to_integral_value()) < Decimal(10) ** -30 and abs(b2 - b2.to_integral_value()) < Decimal(10) ** -30
            R.check(ok5 and len(ue) == h // 4, f"j={j}: Y_j has degree h/4 = {h // 4} over Q(sqrt5) (factor with coefficients in Z[(1+sqrt5)/2])")

sys.exit(0 if R.done() else 1)
