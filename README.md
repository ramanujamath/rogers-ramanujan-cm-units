# Rogers–Ramanujan CM units: Kronecker Fourier transforms

Manuscript, audit and verification code for

> **Kronecker Fourier Transforms of Rogers–Ramanujan CM Units**
> Sumit Kumar Jha

When 5 **ramifies** in an imaginary quadratic field `K` and `Cl(K) ≅ C_{4M}`, the paper shows the following.

- Kronecker eta "mirror ratios" `R_j = F(g^{2M−j})/F(g^j)` give a discrete cosine transform of the odd class-character values `L_K(1, χ)`.
- One level-5 generalized-Weber orbit realizes all mirrors.
- `Q(R_j) = H^{⟨c⟩}`, `R_j^{σ^{2M}} = R_j^{−1}`, and `Q(R_j + R_j^{−1}) = H^{⟨c, σ^{2M}⟩}`.

When 5 **splits** (odd fundamental discriminant), the paper shows the following.

- Morton's one-sided ray generator `ξ = r(w/5)` is a local-minus quotient of Siegel–Ramachandra invariants.
- Its logarithmic Galois orbit has vanishing unramified Fourier modes.
- Every conductor-`𝔪` mode equals `−(√(5|D|)/2π) L_𝔪(1, χ̄)`.

Explicit examples:
- ramified: `D = −155, −95, −895, −3295, −8495`;
- split: `D = −31, −59, −79`.

## Layout

```
manuscript/
  main.tex, sections/*.tex, references.tex   rewritten manuscript (amsart)
  main.pdf                                   compiled rewrite
  original/                                  the audited draft (v5)
verification/
  rrlib.py                    shared library (Decimal complex arithmetic, eta,
                              forms + Gauss composition, theta-series L-values,
                              twisted lattice sums, exact polynomial algebra)
  check_cosine_transform.py   §§3–4: KLF vs theta L-values, cosine transform, Prop 4.2
  check_weber_orbit.py        §4: level-5 / 15-systems, Fricke, Galois structure, Thm 3.5
  check_examples_155_95.py    §5 + App. A: D = −155, −95, companion values, Naika input
  check_d895.py               §6: D = −895 certificate (Lemma 6.1 / Thm 6.2), quartics
  check_c32_c64.py            §7: D = −3295, −8495
  check_split.py              §§8–9: Thm 8.3 via ray-zeta lattice sums, split examples
  check_depletion.py          §10: depletion identities, Siegel distributions
  run_all.py                  runs everything, writes logs/ and logs/SUMMARY.txt
AUDIT.md                      audit report (findings, corrections, draft→rewrite map)
```

## Running the checks

```
cd verification
python3 run_all.py
```

The checks need only Python ≥ 3.9 and numpy. High precision comes from the standard `decimal` module, so no mpmath, sympy or pari is needed. A full run takes a few seconds. Current status: **349 checks, 0 failures** (see `verification/logs/SUMMARY.txt`).

## Building the manuscript

```
cd manuscript
latexmk -pdf main.tex
```

## Main audit findings

- The printed `D = −79` relative factor (draft eq. (80)–(81)) has root `conj(ξ)`. It is corrected in the rewrite by replacing `ω` with `ω̄`.
- All other printed values and polynomials were reproduced. This includes:
  - every `L`-value, by two independent methods;
  - the `D = −895` mirror polynomials, by the paper's own lattice certificate;
  - the `D = −3295` octic, which gives degree 32 for `R_7`;
  - the split-case transform constant.

See `AUDIT.md` for details.
