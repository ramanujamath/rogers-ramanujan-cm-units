"""Sections 2-4 (analytic part): Kronecker limit formula, full Fourier
extraction, the cyclic cosine transform and the norm-5 mirror.

For every ramified example D = -155, -95, -895, -3295, -8495:
  * the class-group L-values from the Kronecker limit formula (3) agree with an
    independent weight-one theta-series computation of L_K(1, chi);
  * Proposition 2.1 (all classes C) and its order-two simplification;
  * Lambda_{chi-bar} = Lambda_chi real, Lambda_{h-k} = Lambda_k;
  * Theorem 3.2 (both directions), Corollary 3.3 (Dirichlet-kernel form);
  * identities (16) and (18) from the proof of Theorem 4.5;
  * Proposition 4.2: C_n = S^-5 + 11 - S^5 = 5 sqrt5 exp(-3 d_0)
    = 5 sqrt5 exp(-(3/M) sum_{k odd} Lambda_k), with S computed directly
    from its q-product.
Also: Lemma 3.1 for M = 1..24, and a survey of Lemma 4.1 over all
fundamental discriminants -20000 < D < 0 satisfying the hypotheses of
Theorem 3.4.
"""
import cmath
import math
import sys
from decimal import Decimal

import rrlib as L

R = L.Report("check_cosine_transform")

R.section("Lemma 3.1 (odd cosine orthogonality)")
ok = True
for M in range(1, 25):
    for k in range(1, 2 * M, 2):
        for l in range(1, 2 * M, 2):
            s = 1 + 2 * sum(math.cos(k * math.pi * j / (2 * M)) * math.cos(l * math.pi * j / (2 * M)) for j in range(1, M))
            ok &= abs(s - (M if k == l else 0)) < 1e-9
R.check(ok, "1 + 2 sum_{j=1}^{M-1} cos(k pi j/2M) cos(l pi j/2M) = M delta_{kl} for M <= 24")

EXAMPLES = [(-155, (3, 1, 13)), (-95, (2, 1, 12)), (-895, (2, 1, 112)),
            (-3295, (2, -1, 412)), (-8495, (2, -1, 1062))]
L.set_prec(45)
for Dd, g in EXAMPLES:
    R.section(f"D = {Dd}")
    tab = L.power_table(g)
    h = len(tab)
    M = h // 4
    R.check(h == len(L.reduced_forms(Dd)) and h % 4 == 0, f"Cl({Dd}) = C{h} = <{list(g)}>")
    R.check(tab[2 * M][0] == 5, f"g^(2M) = {list(tab[2 * M])} is the ramified class of norm 5")
    fD = [L.logF_form(t, Dd) for t in tab]
    f = [float(x) for x in fD]
    R.check(all(abs(f[j] - f[(h - j) % h]) < 1e-13 for j in range(h)), "F(A) = F(A^-1)")
    zeta = cmath.exp(2j * math.pi / h)
    Lam = {}
    for k in range(1, h):
        Lam[k] = -sum(zeta ** (k * t) * f[t] for t in range(h))
    R.check(all(abs(Lam[k].imag) < 1e-11 and abs(Lam[k] - Lam[h - k]) < 1e-11 for k in Lam),
            "Lambda_k real and Lambda_{h-k} = Lambda_k")
    Lam = {k: v.real for k, v in Lam.items()}
    # independent L-values for a few characters
    ks = sorted(set([1, 2, 3, h // 2 - 1, h // 2]) & set(range(1, h)))
    worst = 0
    for k in ks:
        chis = [zeta ** (k * t) for t in range(h)]
        Lm, eps, de = L.hecke_L1_classgroup(Dd, tab, chis)
        Lk = 2 * math.pi / math.sqrt(-Dd) * Lam[k]
        worst = max(worst, abs(Lm - Lk), abs(eps - 1))
    R.check(worst < 1e-11, f"Kronecker limit formula (3) = theta-series L_K(1,chi_k) for k in {ks} (max dev {worst:.1e})")
    # Proposition 2.1
    dev = 0
    for c in range(h):
        lhs = f[0] - f[c]
        rhs = -sum((1 - zeta ** (k * c)) * Lam[k] for k in range(1, h)) / h
        dev = max(dev, abs(lhs - rhs))
    R.check(dev < 1e-11, f"Proposition 2.1 for every class C (max dev {dev:.1e})")
    lhs = f[0] - f[2 * M]
    rhs = -2 / h * sum(Lam[k] for k in range(1, h) if k % 2 == 1)
    R.check(abs(lhs - rhs) < 1e-11, "order-two case: log F(1)/F(p) = -(2/h) sum_{chi(p)=-1} Lambda_chi")
    # Theorem 3.2
    d = [f[2 * M - j] - f[j] for j in range(M)]
    dev4 = max(abs(d[j] - sum(Lam[k] * math.cos(k * math.pi * j / (2 * M)) for k in range(1, 2 * M, 2)) / M) for j in range(M))
    dev5 = max(abs(Lam[k] - d[0] - 2 * sum(d[j] * math.cos(k * math.pi * j / (2 * M)) for j in range(1, M))) for k in range(1, 2 * M, 2))
    R.check(dev4 < 1e-11 and dev5 < 1e-11, f"Theorem 3.2: (4) and (5) hold (dev {max(dev4, dev5):.1e})")
    e = [d[m] - (d[m + 1] if m + 1 < M else 0) for m in range(M)]
    dev = max(abs(Lam[k] - sum(math.sin((2 * m + 1) * k * math.pi / (4 * M)) / math.sin(k * math.pi / (4 * M)) * e[m] for m in range(M)))
              for k in range(1, 2 * M, 2))
    R.check(dev < 1e-11, "Corollary 3.3 (Dirichlet-kernel form)")
    # (16), (18)
    w = [f[(t + 2 * M) % h] - f[t] for t in range(h)]
    dev = max(abs(sum(w[t] * zeta ** (k * t) for t in range(h)) - (1 - (-1) ** k) * Lam[k]) for k in range(1, h))
    R.check(dev < 1e-10, "(16): sum_t w_t zeta^{kt} = (1 - (-1)^k) Lambda_k")
    dev = 0
    for j in range(M):
        ell = [12 * (w[(j + i) % h] + w[(j - i) % h]) for i in range(h)]
        lhs = sum(ell[i] * zeta ** i for i in range(h))
        dev = max(dev, abs(lhs - 48 * Lam[1] * math.cos(2 * math.pi * j / h)))
    R.check(dev < 1e-9 and Lam[1] > 0, f"(18): first Fourier coefficient of l_i is 48 Lambda_1 cos(2 pi j/h), Lambda_1 = {Lam[1]:.6f} > 0")
    # Proposition 4.2
    pi = L.dpi()
    n = -Dd // 5
    X = L.rr_real((-pi / L.dsqrt(5 * n)).exp(), sign=-1)
    Cn = X ** -5 + 11 - X ** 5
    d0 = fD[2 * M] - fD[0]
    rhs = 5 * L.dsqrt(5) * (-3 * d0).exp()
    R.check(abs(Cn - rhs) < Decimal(10) ** -38 * max(1, abs(rhs)) + Decimal(10) ** -40,
            f"Proposition 4.2: S^-5 + 11 - S^5 = 5 sqrt5 e^(-3 d0) (C = {float(Cn):.6e})")
    alt = 5 * math.sqrt(5) * math.exp(-3 / M * sum(Lam[k] for k in range(1, 2 * M, 2)))
    R.check(abs(alt - float(rhs)) < 1e-12 * max(1, alt) + 1e-30, "Proposition 4.2, second form (average of odd modes)")

R.section("Lemma 4.1 survey")
count = 0
bad = []
hits = []
for n in range(1, 4000):
    Dd = -5 * n
    if n % 2 == 0 or not L.is_fundamental(Dd):
        continue
    forms = L.reduced_forms(Dd)
    h = len(forms)
    if h % 4:
        continue
    g = None
    for fm in forms:
        if L.form_order(fm) == h:
            g = fm
            break
    if g is None:
        continue
    p = L.reduce_form((5, 5, (25 - Dd) // 20))
    if L.form_power(g, h // 2) != p:
        continue
    count += 1
    hits.append(Dd)
    ell = n
    if not (L.is_prime(ell) and ell % 4 == 3 and ell != 3):
        bad.append(Dd)
R.check(count > 0 and not bad,
        f"all {count} discriminants -20000 < D = -5n < 0 (n odd) with Cl = C_4M and p = g^2M have n = l prime, l = 3 mod 4, l != 3")
R.info(f"first such D: {hits[:12]}")
R.check(all(Dd in hits for Dd in (-155, -95, -895, -3295, -8495) if Dd > -20000), "the paper's examples are among them")

sys.exit(0 if R.done() else 1)
