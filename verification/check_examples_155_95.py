"""Sections 5, 6 and Appendix A: the examples D = -155 (C4) and D = -95 (C8).

D = -155: reduced forms, Hilbert class polynomial H_{-155} (recomputed from
j-values), the level-5 Hauptmodul relation (90), exact divisibility of the
substituted class polynomial by P_155 (91), the factorisation over Q(sqrt5),
branch selection -2503 < Z < -2502, C_31 and S(e^{-pi/sqrt155}), the
cosh(3 Lambda_1) evaluation, the quartic in u, and L_K(1,chi) against an
independent theta-series computation.

D = -95: forms A1, A3, A4, the cosine relations, u + 1/u = A_19, 41 < u < 42,
C_19, (34) and the printed S-value, r + 1/r = B_19 and the reciprocal octic
(exactly), (35)-(36) and printed L-values; Section 6.1 (the polynomial M and
the elimination producing it; printed R-values); Section 6.2 (eta-duplication
identity, Ramanujan's G_95, G_{19/5}, Naika's auxiliary v).
"""
import math
import sys
from decimal import Decimal
from fractions import Fraction

import rrlib as L

R = L.Report("check_examples_155_95")
L.set_prec(80)
pi = L.dpi()
s5 = L.dsqrt(5)
Q5 = lambda a, b=0, den=1: L.Quad(Fraction(a, den), Fraction(b, den), 5)

# =========================================================== D = -155
R.section("D = -155: class group and Hilbert class polynomial")
Dd = -155
forms = L.reduced_forms(Dd)
R.check(sorted(forms) == sorted([(1, 1, 39), (3, -1, 13), (3, 1, 13), (5, 5, 9)]),
        "reduced forms of discriminant -155 are [1,1,39],[3,-1,13],[3,1,13],[5,5,9]")
g = (3, 1, 13)
tab = L.power_table(g)
R.check(len(tab) == 4 and tab[2] == (5, 5, 9), "Cl(-155) = C4 = <[3,1,13]>, g^2 = [5,5,9] = class of p")
Hprinted = [37425860028464856284790784000000, 20396251654725321097216000000,
            -44477871096357453824000, 96905542950912000, 1]
js = [L.j_invariant(L.tau_from_form(a, b, Dd)) for (a, b, c) in forms]
poly = [(Decimal(1), Decimal(0))]
for jv in js:
    new = [(Decimal(0), Decimal(0))] * (len(poly) + 1)
    for k, c in enumerate(poly):
        new[k + 1] = (new[k + 1][0] + c[0], new[k + 1][1] + c[1])
        uc = L.cmul(c, jv)
        new[k] = (new[k][0] - uc[0], new[k][1] - uc[1])
    poly = new
Hnum = [int(c[0].to_integral_value()) for c in poly]
err = max(abs(c[0] - int(c[0].to_integral_value())) for c in poly)
R.check(Hnum == Hprinted and err < Decimal(10) ** -20, f"H_-155(J) recomputed from j-values equals the printed polynomial (err {float(err):.1e})")

R.section("D = -155: level-5 Hauptmodul and P_155")
tau = (Decimal(-5) / 2, L.dsqrt(155) / 2)
Z = L.cpow_int(L.w5(tau), 6)
jt5 = L.j_invariant((tau[0] / 5, tau[1] / 5))
lhs = L.cdiv(L.cpow_int((Z[0] ** 2 - Z[1] ** 2 + 250 * Z[0] + 3125, 2 * Z[0] * Z[1] + 250 * Z[1]), 3), L.cpow_int(Z, 5))
R.check(abs(lhs[0] - jt5[0]) < Decimal(10) ** -40 * abs(jt5[0]) and abs(lhs[1] - jt5[1]) < Decimal(10) ** -40 * abs(jt5[0]),
        "(90): j(tau/5) = (Z^2+250Z+3125)^3 / Z^5 with Z = w5(tau)^6")
R.check(L.reduce_form((5, -5, 9 * 1)) == (5, 5, 9) and L.disc((5, -5, 9)) == Dd, "tau/5 is a root of [5,-5,9] ~ [5,5,9] (the ramified class)")
num = []
base = [3125, 250, 1]
for k, hk in enumerate(Hprinted):
    term = L.pmul(L.ppow(base, 3 * k), [0] * (5 * (4 - k)) + [1])
    num = L.padd(num, L.pscale(term, hk))
P155 = [15625, 312500, -5250, 2500, 1]
quo, rem = L.pdivmod(num, P155)
R.check(rem == [], "Z^20 H_-155(j(tau/5)) is divisible by P_155(Z) = Z^4+2500Z^3-5250Z^2+312500Z+15625")
R.check(L.find_irreducible_prime(P155) is not None, "P_155 is irreducible over Q")
# other degree-4 factors? quotient has degree 20; check gcd with P155 trivial is implied by squarefreeness
q1 = [Q5(125), Q5(1250, 560), Q5(1)]
q2 = [Q5(125), Q5(1250, -560), Q5(1)]
prod = L.qpmul(q1, q2, 5)
R.check([c.a for c in prod] == P155 and all(c.is_rational() for c in prod),
        "P_155 = (Z^2+(1250+560sqrt5)Z+125)(Z^2+(1250-560sqrt5)Z+125)")
R.check(abs(Z[1]) < Decimal(10) ** -60 and -2503 < Z[0] < -2502, f"Z is real and -2503 < Z < -2502 (Z = {float(Z[0]):.6f})")
R.check(abs(Z[0] + 125 / Z[0] + 1250 + 560 * s5) < Decimal(10) ** -60, "Z + 125/Z = -(1250 + 560 sqrt5)")
R0 = L.cabs2(L.w5(tau)) / s5
f155 = [L.logF_form(t, Dd) for t in tab]
R.check(abs(R0 - (f155[2] - f155[0]).exp()) < Decimal(10) ** -60, "R_0 = |w5(tau)|^2/sqrt5 = F(p)/F(1)")
R.check(abs(R0 ** 3 + Z[0] / (5 * s5)) < Decimal(10) ** -60, "R_0^3 = -Z/(5 sqrt5)")
C31 = 5 * s5 / R0 ** 3
C31_closed = 625 + 280 * s5 - 50 * (313 + 140 * s5).sqrt()
R.check(abs(C31 - C31_closed) < Decimal(10) ** -60, "(32): C_31 = 625 + 280 sqrt5 - 50 sqrt(313+140 sqrt5)")
t = Q5(1250, 560)
R.check(t * t - 500 == Q5(10000 * 313, 10000 * 140), "exact: (1250+560 sqrt5)^2 - 500 = 100^2 (313+140 sqrt5)")
X = L.rr_real((-pi / L.dsqrt(155)).exp(), sign=-1)
R.check(abs(X ** -5 + 11 - X ** 5 - C31) < Decimal(10) ** -60, "Ramanathan: S^-5 + 11 - S^5 = 5 sqrt5 (F(1)/F(p))^3 at q = e^{-pi/sqrt155}")
tt = 11 - C31
R.check(abs(((tt + (tt * tt + 4).sqrt()) / 2) ** Decimal("0.2") - X) < Decimal(10) ** -60, "(33) radical formula for S(e^{-pi/sqrt155})")

R.section("D = -155: Section 5 (cosh(3 Lambda_1), L-value)")
# chi(g) = i: Lambda_1 = -(f0 + i f1 - f2 - i f3); the imaginary part vanishes since f1 = f3
R.check(abs(f155[1] - f155[3]) < Decimal(10) ** -70, "F(g) = F(g^-1)")
Lam1 = -(f155[0] - f155[2])
d0 = f155[2] - f155[0]
R.check(abs(Lam1 - d0) < Decimal(10) ** -60, "M = 1: d_0 = Lambda_1 (Kronecker limit formula with F(A)=F(A^-1))")
R.check(abs(C31 - 5 * s5 * (-3 * Lam1).exp()) < Decimal(10) ** -60, "C_D = 5 sqrt5 e^{-3 Lambda_1}")
u = (3 * Lam1).exp()
R.check(abs((u + 1 / u) / 2 - (56 + 25 * s5)) < Decimal(10) ** -60, "cosh(3 Lambda_1) = 56 + 25 sqrt5")
R.check(abs(u ** 4 - 224 * u ** 3 + 46 * u ** 2 - 224 * u + 1) < Decimal(10) ** -50 * u ** 4, "u = e^{3 Lambda_1} satisfies u^4 - 224u^3 + 46u^2 - 224u + 1 = 0")
tq = Q5(112, 50)
R.check(tq * tq - 224 * tq + 44 == Q5(0), "exact: t = 112+50 sqrt5 satisfies t^2 - 224 t + 44 = 0 (hence the quartic)")
Lval = 2 * pi / (3 * L.dsqrt(155)) * L.darcosh(56 + 25 * s5)
z = [1, 1j, -1, -1j]
Lm, eps, _ = L.hecke_L1_classgroup(Dd, tab, z)
R.check(abs(Lm - float(Lval)) < 1e-13 and abs(eps - 1) < 1e-10,
        f"L(1,chi) = 2pi/(3 sqrt155) arcosh(56+25 sqrt5) = {float(Lval):.15f} (theta series: {Lm.real:.15f})")

# =========================================================== D = -95
R.section("D = -95: forms and cosine relations")
L.set_prec(80)
Dd = -95
g = (2, 1, 12)
tab = L.power_table(g)
R.check(len(tab) == 8 and len(L.reduced_forms(Dd)) == 8, "Cl(-95) = C8 generated by [2,1,12]")
R.check(tab[1] == (2, 1, 12) and tab[3] == (3, -1, 8) and tab[5] == (3, 1, 8) and tab[4] == (5, 5, 6),
        "g = [2,1,12]: g^3 = [3,-1,8], g^-3 = [3,1,8] (the draft's A3), g^4 = [5,5,6]")
R.check(abs(L.logF_form((3, 1, 8), Dd) - L.logF_form((3, -1, 8), Dd)) < Decimal(10) ** -70,
        "F([3,1,8]) = F([3,-1,8]), so the draft's choice A3 = [3,1,8] gives the same r")
f = [L.logF_form(tt_, Dd) for tt_ in tab]
uu = (3 * (f[4] - f[0])).exp()
rr = (f[3] - f[1]).exp()
Lam = {}
for k in (1, 3):
    Lam[k] = -sum(Decimal(math.cos(2 * math.pi * k * j / 8)) * f[j] for j in range(8))
# use exact cosines for high precision
c45 = L.dsqrt(2) / 2
cosv = [1, c45, 0, -c45, -1, -c45, 0, c45]
cos3 = [1, -c45, 0, c45, -1, c45, 0, -c45]
Lam[1] = -sum(cosv[j] * f[j] for j in range(8))
Lam[3] = -sum(cos3[j] * f[j] for j in range(8))
R.check(abs(Lam[1] + Lam[3] - 2 * uu.ln() / 3) < Decimal(10) ** -60, "Lambda_1 + Lambda_3 = (2/3) log u")
R.check(abs(Lam[1] - Lam[3] - 2 * L.dsqrt(2) * rr.ln()) < Decimal(10) ** -60, "Lambda_1 - Lambda_3 = 2 sqrt2 log r")
A19 = (21 + 10 * s5 + 5 * (31 + 14 * s5).sqrt()) / 2
B19 = (s5 + (2 * s5 - 1).sqrt()) / 2
R.check(abs(uu + 1 / uu - A19) < Decimal(10) ** -60, "u + 1/u = A_19 = (21+10 sqrt5 + 5 sqrt(31+14 sqrt5))/2")
R.check(41 < uu < 42, f"41 < u < 42 (u = {float(uu):.6f})")
C19 = 5 * s5 / uu
R.check(abs(C19 - 5 * s5 / 2 * (A19 - (A19 ** 2 - 4).sqrt())) < Decimal(10) ** -60, "C_19 = (5 sqrt5/2)(A_19 - sqrt(A_19^2 - 4))")
X = L.rr_real((-pi / L.dsqrt(95)).exp(), sign=-1)
R.check(abs(X ** -5 + 11 - X ** 5 - C19) < Decimal(10) ** -60, "S^-5 + 11 - S^5 = C_19 at q = e^{-pi/sqrt95}")
tt = 11 - C19
R.check(abs(((tt + (tt * tt + 4).sqrt()) / 2) ** Decimal("0.2") - X) < Decimal(10) ** -60, "(34) radical formula")
R.check(L.matches_printed(X, "1.610140342476231462"), "S(e^{-pi/sqrt95}) = 1.610140342476231462...")
R.check(abs(rr + 1 / rr - B19) < Decimal(10) ** -60, "r + 1/r = B_19 = (sqrt5 + sqrt(2 sqrt5 - 1))/2")
R.check(rr > 1, f"r > 1 (r = {float(rr):.6f}), so log r = arcosh(B_19/2)")
octic = [1, 0, 2, -5, 3, -5, 2, 0, 1]
R.check(abs(L.peval([Decimal(c) for c in octic], rr)) < Decimal(10) ** -60, "r^8 + 2r^6 - 5r^5 + 3r^4 - 5r^3 + 2r^2 + 1 = 0")
Bq = [1, -5, -2, 0, 1]  # B^4 - 2B^2 - 5B + 1
R.check(L.reciprocal_lift_plus(Bq, 4) == octic, "exact: X^4 (B^4-2B^2-5B+1)|_{B=X+1/X} is the displayed octic")
R.check(abs(L.peval([Decimal(c) for c in Bq], B19)) < Decimal(10) ** -60, "B_19 is a root of B^4 - 2B^2 - 5B + 1")
L1 = 2 * pi / L.dsqrt(95) * (L.darcosh(A19 / 2) / 3 + L.dsqrt(2) * L.darcosh(B19 / 2))
L3 = 2 * pi / L.dsqrt(95) * (L.darcosh(A19 / 2) / 3 - L.dsqrt(2) * L.darcosh(B19 / 2))
R.check(L.matches_printed(L1, "1.002863649022912222") and L.matches_printed(L3, "0.597148062169489849"),
        "(35)-(36) reproduce L_K(1,chi_1) = 1.002863649022912222..., L_K(1,chi_3) = 0.597148062169489849...")
for k, val in ((1, L1), (3, L3)):
    z = [complex(math.cos(2 * math.pi * k * j / 8), math.sin(2 * math.pi * k * j / 8)) for j in range(8)]
    Lm, eps, _ = L.hecke_L1_classgroup(Dd, tab, z)
    R.check(abs(Lm - float(val)) < 1e-13, f"theta-series L_K(1,chi_{k}) = {Lm.real:.15f} agrees")

R.section("Section 6.1: the companion polynomial M(X,Y)")


def Mpoly(X, Y):
    return (X ** 6 * Y ** 5 - X ** 5 * Y ** 6 + X ** 5 * Y - 5 * X ** 4 * Y ** 2 + 10 * X ** 3 * Y ** 3
            - 5 * X ** 2 * Y ** 4 + X * Y ** 5 + X - Y)


L.set_prec(60)
okmod = True
okM = True
for qs in ("0.05", "0.2", "0.37", "0.6"):
    q = Decimal(qs)
    u_ = L.rr_real(q)
    s_ = L.rr_real(q, sign=-1)
    v_ = L.rr_real(q * q)
    okmod &= abs(u_ * v_ ** 2 - (v_ - u_ ** 2) / (v_ + u_ ** 2)) < Decimal(10) ** -50
    okmod &= abs(u_ * s_ * v_ ** 2 - (u_ * s_ - v_) / (s_ - u_)) < Decimal(10) ** -50
    okM &= abs(Mpoly(u_, s_)) < Decimal(10) ** -50
R.check(okmod, "the two modular equations of [1, Thms 5.2, 5.7] hold numerically (q = 0.05, 0.2, 0.37, 0.6)")
R.check(okM, "M(R(q), S(q)) = 0 numerically at the same q")
# exact elimination: Res_v(f1, f2) is divisible by M(u, s) for several integer s
#   f1 = u v^3 + u^3 v^2 - v + u^2,  f2 = us(s-u) v^2 + v - us
okres = True
for s in (2, 3, 5, 7):
    xs = list(range(2, 22))
    ys = []
    for u in xs:
        f1 = [u * u, -1, u ** 3, u]
        f2 = [-u * s, 1, u * s * (s - u)]
        ys.append(L.int_det(L.sylvester(f1, f2)))
    res = L.interpolate(xs, ys)
    # M(u, s) as polynomial in u
    Mu = [0] * 7
    Mu[6] += s ** 5
    Mu[5] += -s ** 6 + s
    Mu[4] += -5 * s ** 2
    Mu[3] += 10 * s ** 3
    Mu[2] += -5 * s ** 4
    Mu[1] += s ** 5 + 1
    Mu[0] += -s
    q_, r_ = L.pdivmod(res, Mu)
    okres &= (r_ == [])
R.check(okres, "exact elimination: M(u,s) divides Res_v(f1,f2) in Q[u] for s = 2,3,5,7")
L.set_prec(60)
pi = L.dpi()
for n, pr in ((95, "0.618033988718136289"), (155, "0.618033988749859251")):
    q = (-pi / L.dsqrt(n)).exp()
    Rv = L.rr_real(q)
    Sv = L.rr_real(q, sign=-1)
    R.check(abs(Mpoly(Rv, Sv)) < Decimal(10) ** -45 and L.matches_printed(Rv, pr),
            f"M(R,S) = 0 and R(e^(-pi/sqrt{n})) = {pr}...")

R.section("Section 6.2: eta-duplication and Naika's invariants")
L.set_prec(60)
pi = L.dpi()
Dd = -95
forms6 = {0: (1, 1, 24), 1: (2, 1, 12), 3: (3, 1, 8), 4: (5, 5, 6)}
FF = {k: L.F_form(v, Dd) for k, v in forms6.items()}
G95 = L.ramanujan_G(95)
G195 = L.ramanujan_G(Fraction(19, 5).numerator / Decimal(5))
ratio = G95 / G195
R.check(abs(ratio - FF[4] * FF[1] / (FF[0] * FF[3])) < Decimal(10) ** -45, "G_95 / G_{19/5} = F(R4)F(R1) / (F(R0)F(R3))")
R.check(abs(rr ** 3 - uu / ratio ** 3) < Decimal(10) ** -45, "r^3 = u / (G_95/G_{19/5})^3")
v = 1 / (G95 * G195)
sq2 = L.dsqrt(2)
vroot = (-1 + (2 * L.dsqrt(5) - 1).sqrt()) / (2 * sq2)
R.check(abs(v - vroot) < Decimal(10) ** -45,
        "v = {16 a b (1-a)(1-b)}^{1/24} = 1/(G_95 G_{19/5}) equals (-1 + sqrt(2 sqrt5 - 1))/(2 sqrt2)")
R.check(abs(4 * v ** 4 + 4 * sq2 * v ** 3 + 4 * v ** 2 + sq2 * v - 1) < Decimal(10) ** -45,
        "v satisfies 4v^4 + 4 sqrt2 v^3 + 4v^2 + sqrt2 v - 1 = 0")

sys.exit(0 if R.done() else 1)
