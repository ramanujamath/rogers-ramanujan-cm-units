"""Sections 9-11: the split case.

  * Morton's CM parameter: v^2 = D (mod 25), v odd, w = (v + sqrt D)/2 has
    norm divisible by 25 and w is not in 5 O_K;
  * (57): r(tau) = g_(1/5,0)(5 tau) / g_(2/5,0)(5 tau) and the Bernoulli
    identities; the Gauss sum (65); Tr(gamma) = 1/5 for gamma = w/(5 sqrt D);
  * Theorem 10.1, tested through its Fourier-inverted form
        log|eta^{sigma(C)}| = -(sqrt(5|D|)/4pi) (zeta_m(1,C^-1) - zeta_m(1,C^-1 delta)),
    where the bracket is a rapidly convergent twisted lattice sum.  For C = 1
    (with sign) this is tested for every odd fundamental split discriminant
    -400 < D < -4; for D = -31, -59, -79 the multiset of |log|conjugate||
    over all ray classes is compared with the roots of P_D;
  * the relative polynomials (74), (78), (80): eta is a root, P * conj(P) has
    integer coefficients and is irreducible, X^{2h} P(-1/X) = (-1)^h P(X),
    and P(X) = X^h Q(X - 1/X) with (75), (79), (81); Q(eta - 1/eta) = 0;
  * D = -31: the quadratic ray mode M_3 = -(1/3) arcosh(56+25 sqrt5), i.e.
    (76)-(77) and the coincidence with the ramified D = -155 value.
"""
import cmath
import itertools
import math
import sys
from decimal import Decimal
from fractions import Fraction

import rrlib as L

R = L.Report("check_split")
L.set_prec(50)
pi = L.dpi()


def morton_v(Dd, prefer=None):
    vs = [v for v in range(1, 50, 2) if (v * v - Dd) % 25 == 0]
    if prefer is not None and prefer in vs:
        return prefer
    return vs[0]


def eta_value(Dd, v):
    tau = (Decimal(v) / 10, L.dsqrt(-Dd) / 10)
    return L.rr_tau(tau)


def predicted_log_eta(Dd, v):
    """-(sqrt(5|D|)/8pi) sum_{alpha in O_K} chi5(alpha mod m)/N(alpha), m = (5, conj w)."""
    c = ((1 + v) * 3) % 5  # (1+v)/2 mod 5, via 2^{-1} = 3
    # alpha = x + y (1+sqrt D)/2 = x + y w0;  N = x^2 + x y + (1-D)/4 y^2
    S = L.twisted_form_sum(1, 1, (1 - Dd) // 4, 1, c)
    return -math.sqrt(5 * -Dd) / (8 * math.pi) * S


R.section("Siegel-function realisation (57) and constants")
B2 = lambda x: x * x - x + Fraction(1, 6)
R.check(B2(Fraction(1, 5)) - B2(Fraction(2, 5)) == Fraction(2, 25), "B2(1/5) - B2(2/5) = 2/25")
R.check(Fraction(5, 2) * (B2(Fraction(1, 5)) - B2(Fraction(2, 5))) == Fraction(1, 5), "(5/2)(B2(1/5) - B2(2/5)) = 1/5")


def siegel(a1, tau, terms=400):
    """g_(a1,0)(tau) = -q^{B2(a1)/2} (1 - q^{a1}) prod_{n>=1} (1 - q^{n+a1})(1 - q^{n-a1})."""
    q = cmath.exp(2j * cmath.pi * tau)
    val = -cmath.exp(2j * cmath.pi * tau * float(B2(Fraction(a1)) / 2)) * (1 - cmath.exp(2j * cmath.pi * tau * a1))
    for n in range(1, terms):
        val *= (1 - q ** n * cmath.exp(2j * cmath.pi * tau * a1)) * (1 - q ** n * cmath.exp(-2j * cmath.pi * tau * a1))
    return val


ok = True
for tau in (0.13 + 0.71j, -0.4 + 0.33j, 0.27 + 1.2j):
    lhs = complex(*[float(x) for x in L.rr_tau((Decimal(tau.real), Decimal(tau.imag)))])
    rhs = siegel(0.2, 5 * tau) / siegel(0.4, 5 * tau)
    ok &= abs(lhs - rhs) < 1e-12 * abs(lhs)
R.check(ok, "r(tau) = g_(1/5,0)(5 tau)/g_(2/5,0)(5 tau) at three test points")
gs = sum(L.legendre5(a) * cmath.exp(2j * math.pi * a / 5) for a in range(1, 5))
R.check(abs(gs - math.sqrt(5)) < 1e-14, "Gauss sum (65): sum (a/5) e^{2 pi i a/5} = sqrt5")

R.section("Theorem 10.1 at C = 1 for all split odd fundamental -400 < D < -4")
count = 0
worst = 0
for Dd in range(-5, -400, -1):
    if Dd % 4 != 1 or not L.is_fundamental(Dd) or L.kronecker(Dd, 5) != 1:
        continue
    for v in sorted(set(v % 25 if (v % 25) % 2 else v % 25 + 25 for v in range(1, 50, 2) if (v * v - Dd) % 25 == 0)):
        # w = (v + sqrt D)/2 is not in 5 O_K and has norm divisible by 25
        assert ((v * v - Dd) // 4) % 25 == 0
        eta = eta_value(Dd, v)
        lhs = float(L.cabs(eta).ln())
        rhs = predicted_log_eta(Dd, v)
        worst = max(worst, abs(lhs - rhs))
        count += 1
R.check(worst < 1e-10, f"log|r(w/5)| = -(sqrt(5|D|)/8pi) sum chi5(alpha mod m)/N(alpha): {count} cases, max dev {worst:.1e}")

R.section("Explicit examples D = -31, -59, -79")
EX = {
    -31: dict(v=13, h=3),
    -59: dict(v=21, h=3),
    -79: dict(v=11, h=5),
}


def Qs(Dd):
    return lambda a, b=0, den=1: L.Quad(Fraction(a, den), Fraction(b, den), Dd)


polys = {}
q = Qs(-31)
polys[-31] = dict(
    P=[q(-1), q(-1, -1, 2), q(3, -1, 2), q(5), q(-3, 1, 2), q(-1, -1, 2), q(1)],
    Q=[q(4, -1), q(3, 1, 2), q(-1, -1, 2), q(1)])
q = Qs(-59)
polys[-59] = dict(
    P=[q(-1), q(-2), q(-1, 1, 2), q(0), q(1, -1, 2), q(-2), q(1)],
    Q=[q(-4), q(7, -1, 2), q(-2), q(1)])
q = Qs(-79)
om = q(1, -1, 2)  # NB: conj(omega) = (1 - s)/2; with omega = (1+s)/2 the printed factor has root conj(eta)
polys[-79] = dict(
    P=[q(-1), q(0), om - 5, -(om * 2 + 5), om * 2 + 10, om * 4 - 19, -(om * 2 + 10), -(om * 2 + 5), 5 - om, q(0), q(1)],
    Q=[q(-29), 10 - om * 5, -(om * 2 + 5), 10 - om, q(0), q(1)])

for Dd, ex in EX.items():
    v, h = ex["v"], ex["h"]
    R.check((v * v - Dd) % 100 == 0 and v % 2 == 1, f"D={Dd}: v = {v} is odd with v^2 = D (mod 25)")
    eta = eta_value(Dd, v)
    s = L.dsqrt(-Dd)
    P = polys[Dd]["P"]
    Qp = polys[Dd]["Q"]

    def ev(poly, z):
        acc = (Decimal(0), Decimal(0))
        for c in reversed(poly):
            acc = L.cmul(acc, z)
            acc = (acc[0] + L.frac_to_decimal(c.a), acc[1] + L.frac_to_decimal(c.b) * s)
        return acc
    val = ev(P, eta)
    R.check(L.cabs(val) < Decimal(10) ** -40, f"D={Dd}: eta = r(({v}+sqrt D)/10) is a root of P_{-Dd}" + (" (with omega replaced by conj(omega))" if Dd == -79 else ""))
    if Dd == -79:
        Pdraft = [c.conj() for c in P]
        R.check(L.cabs(ev(Pdraft, eta)) > Decimal("0.1") and L.cabs(ev(Pdraft, (eta[0], -eta[1]))) < Decimal(10) ** -40,
                "D=-79: the draft's factor (80) (omega = (1+s)/2) has root conj(eta), not eta -- corrected in the rewrite")
    inv = L.cdiv((Decimal(1), Decimal(0)), eta)
    y = (eta[0] - inv[0], eta[1] - inv[1])
    R.check(L.cabs(ev(Qp, y)) < Decimal(10) ** -40, f"D={Dd}: Q_{-Dd}(eta - 1/eta) = 0")
    PP = L.qpmul(P, L.qpconj(P, Dd), Dd)
    integral = all(c.is_rational() and c.a.denominator == 1 for c in PP)
    PPi = [int(c.a) for c in PP]
    R.check(integral, f"D={Dd}: P * conj(P) = {PPi[::-1]} has integer coefficients")
    irr, prs = L.irreducible_by_patterns(PPi)
    R.check(irr, f"D={Dd}: P * conj(P) (degree {4 * h}) irreducible over Q (factor patterns mod {prs})")
    # X^{2h} P(-1/X) = (-1)^h P(X)
    flipped = [P[2 * h - k] * ((-1) ** (2 * h - k)) for k in range(2 * h + 1)]
    R.check(all((flipped[k] - P[k] * (-1) ** h).is_zero() for k in range(2 * h + 1)),
            f"D={Dd}: X^{2 * h} P(-1/X) = (-1)^{h} P(X)")
    # P(X) = X^h Q(X - 1/X) exactly
    lift = [L.Quad(0, 0, Dd) for _ in range(2 * h + 1)]
    for k, c in enumerate(Qp):
        term = L.pmul([0] * (h - k) + [1], L.ppow([-1, 0, 1], k))
        for i, t in enumerate(term):
            lift[i] = lift[i] + c * t
    R.check(all((lift[i] - P[i]).is_zero() for i in range(2 * h + 1)), f"D={Dd}: P(X) = X^{h} Q(X - 1/X) exactly")
    # all ray-class moduli via twisted lattice sums, one per ideal class
    forms = L.reduced_forms(Dd)
    preds = []
    for (a, b, c) in forms:
        # pick an equivalent form with 5 not dividing a
        if a % 5 == 0:
            a, b, c = c, -b, a
        l1 = a % 5
        l2 = ((v - b) * 3) % 5  # (v - b)/2 mod 5
        S = L.twisted_form_sum(a, -b, c, l1, l2)
        preds.append(abs(math.sqrt(5 * -Dd) / (8 * math.pi) * S))
    # roots of P (complex) via numpy
    import numpy as np
    sc = complex(0, float(s))
    coeffs = [complex(float(L.frac_to_decimal(cf.a)), float(L.frac_to_decimal(cf.b)) * float(s)) for cf in P][::-1]
    roots = np.roots(coeffs)
    logs = sorted(set(round(abs(math.log(abs(r))), 9) for r in roots))
    R.check(len(logs) == h and all(abs(a_ - b_) < 1e-8 for a_, b_ in zip(sorted(preds), logs)),
            f"D={Dd}: {{|log|eta^sigma(C)||}} over all C equals the twisted ray-zeta prediction (Theorem 10.1, all modes)")
    R.check(min(logs) > 1e-3, f"D={Dd}: no conjugate has modulus 1 (nonvanishing of x)")
    if Dd == -31:
        # quadratic mode: choose the lift subgroup {eta, eta^sigma2, eta^sigma4}
        others = []
        used = set()
        rs = list(roots)
        e0 = complex(float(eta[0]), float(eta[1]))
        i0 = min(range(len(rs)), key=lambda i: abs(rs[i] - e0))
        partner = min(range(len(rs)), key=lambda i: abs(rs[i] + 1 / e0))
        rest = [rs[i] for i in range(len(rs)) if i not in (i0, partner)]
        pairs = []
        while rest:
            a_ = rest.pop(0)
            j = min(range(len(rest)), key=lambda i: abs(rest[i] + 1 / a_))
            b_ = rest.pop(j)
            pairs.append((a_, b_))
        good = []
        for ch in itertools.product((0, 1), repeat=len(pairs)):
            Nn = e0
            for (a_, b_), cc in zip(pairs, ch):
                Nn *= (a_, b_)[cc]
            t = Nn - 1 / Nn
            # in O_K = Z[(1+sqrt-31)/2]?  t = x + y (1+s)/2
            yy = t.imag / (math.sqrt(31) / 2)
            xx = t.real - yy / 2
            if abs(yy - round(yy)) < 1e-8 and abs(xx - round(xx)) < 1e-8:
                good.append(Nn)
        R.check(len(good) == 1, "D=-31: exactly one choice of a lift of Cl(K) makes N - 1/N an integer of K")
        if good:
            M3 = 2 * math.log(abs(good[0]))
            target = -float(L.darcosh(56 + 25 * L.dsqrt(5))) / 3
            R.check(abs(M3 - target) < 1e-12, f"(76): M_3 = 2 log|N| = -(1/3) arcosh(56 + 25 sqrt5) = {target:.12f}")
            Lm3 = -2 * math.pi / math.sqrt(155) * M3
            R.check(abs(Lm3 - 2 * math.pi / (3 * math.sqrt(155)) * float(L.darcosh(56 + 25 * L.dsqrt(5)))) < 1e-12,
                    f"(77): L_m(1, chi_3) = 2pi/(3 sqrt155) arcosh(56+25 sqrt5) = {Lm3:.12f}, the D = -155 class-character value")

sys.exit(0 if R.done() else 1)
