# Audit: *Kronecker Fourier Transforms of Rogers–Ramanujan CM Units*

Draft audited: `manuscript/original/Kronecker_Fourier_RR_CM_Units_ANT_v5.pdf` (36 pp.).
Rewrite: `manuscript/main.tex` → `manuscript/main.pdf` (27 pp.).

## 1. Summary

- **Every printed number and exact polynomial that could be recomputed was recomputed**, and all of them agree. The checks are listed in §2.
  - All `L`-values were computed by two independent methods: the Kronecker limit formula, and a weight-one theta series with its functional equation.
  - Class groups were recomputed by Gauss composition.
  - The `D = −895` mirror polynomials were re-certified by the paper's own lattice method (Lemma 7.1).
  - The exact factorizations were redone in exact arithmetic.
- **One genuine error was found.** In the split example `D = −79`, the printed relative factor (80)–(81) has the root `conj(ξ)`, not `ξ = r((11+√−79)/10)`, under the paper's stated convention (`√D` has positive imaginary part). The fix is to replace `ω = (1+s)/2` by `ω̄ = (1−s)/2`. The rewrite uses the corrected factor and notes the conjugate. The examples `−31` and `−59` are correct as printed.
- **The split-case main theorem (Thm 10.1) was confirmed numerically**, including its normalising constant `√(5|D|)/2π` and the conjugation `χ̄`. The check went through an independent route, a twisted lattice-sum evaluation of the ray-class partial zeta difference:
  - for 72 split discriminants at `C = 1`;
  - for every ray class when `D = −31, −59, −79`.
- No other mathematical errors were found. The remaining items are presentation fixes, notation clashes, and a few places where the argument was tightened.
- **All boxes around equations were removed.** The rewrite uses no `\boxed`/`\fbox`.

## 2. Verification

Run `python3 verification/run_all.py`. It needs only Python 3 and numpy (no mpmath, sympy or pari). The logs go to `verification/logs/`.

| Script | Checks | What is verified |
|---|---:|---|
| `check_cosine_transform.py` | 68 | For `D = −155, −95, −895, −3295, −8495`: (a) the KLF values agree with theta-series `L_K(1,χ)` (root number 1); (b) Prop 2.1 for every class, plus the order-2 form; (c) `Λ_{h−k} = Λ_k`; (d) Thm 3.2, both directions; (e) Cor 3.3; (f) (16) and (18); (g) Prop 4.2, with `S(q)` computed from its own q-product. Also: Lemma 3.1 for `M ≤ 24`, and a Lemma 4.1 survey of all 140 qualifying `D > −20000`. |
| `check_weber_orbit.py` | 80 | (a) the Fricke identity (30) and `w5(−τ̄) = conj w5(τ)`; (b) 5-systems and 15-systems exist for all examples; (c) Thm 4.3 (10) for every `j`; (d) the forms `[C/5, ±B, 5A]` are admissible and represent the stated classes; (e) (31) holds as an exact complex identity; (f) the conjugate polynomials of `R_j^6` and `R_j^2` are rational; (g) half-turns invert ((21), (29)); (h) Thm 3.4 for `h = 4, 8`: an integral, reciprocal, irreducible degree-`h` polynomial exists for `R_j`, `Y_j` has degree `h/2`, and degree `h/4` over `Q(√5)`. |
| `check_examples_155_95.py` | 51 | For `D = −155`: (a) `H_{−155}` recomputed from `j`-values; (b) the Hauptmodul relation (90); (c) `P_155` divides the substituted class polynomial exactly; (d) the `Q(√5)` factorization; (e) `−2503 < Z < −2502`; (f) `C_31` and the S-value; (g) `cosh 3Λ₁ = 56+25√5`; (h) the quartic in `u`; (i) the `L`-value. For `D = −95`: (j) the cosine relations; (k) `A_19`, `41 < u < 42`; (l) (34) and the printed S; (m) `B_19` and the octic, done exactly; (n) (35)–(36). Also: (o) §6.1, both modular equations and `M(R,S) = 0`, with the elimination checked exactly by resultants; (p) §6.2, `G_95/G_{19/5}` as an eta-product identity, `ϱ³`, Naika's `v`. |
| `check_d895.py` | 79 | (a) the class group and the printed `R_0..R_3`; (b) the 5-system table (discriminant, congruences, classes, `τ/5 ↦ g^{m+8}`); (c) (38) to 120 digits. (d) The Lemma 7.1 certificate, reproduced: the scaled coefficients of `Q_m` lie within `1e−90` of integers, `P_m(X) | Q_m(X^6)` exactly, `P_m` is irreducible, and `P_m(R_m) = 0`. (e) The quartics (41)–(44) descend exactly to `P_m`, the isolating intervals hold, and (45) recovers `R_m`. (f) (46)–(50) and the four printed `L`-values, by both methods. (g) The S-value (51). (h) Remark 7.3. |
| `check_c32_c64.py` | 27 | (a) The class groups and generators. (b) (53)–(54) and the printed `L`-values, checked against the theta series. (c) The S-values for `−3295` and `−8495`. (d) For `D = −3295`, `Y_7` is a root of (52); octic × conjugate lifts to a degree-32 integral polynomial with root `R_7`, and that polynomial is irreducible. This confirms degrees 32/16/8. (e) For `D = −8495`, spot checks of the 64 level-5 conjugates: they are distinct and the half-turn inverts. |
| `check_split.py` | 36 | (a) Siegel realisation (57) and the Bernoulli constants; (b) the Gauss sum (65). (c) Thm 10.1 tested through its Fourier-inverted form `log|ξ^{σ(C)}| = −(√(5|D|)/4π)(ζ_m(1,C⁻¹) − ζ_m(1,C⁻¹δ))`, using a closed-form Poisson lattice sum: 72 `(D, v)` cases with `C = 1`, and every ray class for `−31, −59, −79`. (d) `P_D(ξ) = 0` and `Q_D(ξ−ξ⁻¹) = 0`. (e) `P·P̄` is integral and irreducible (factor patterns mod `p`). (f) Anti-reciprocity and `P = X^h Q(X−1/X)`, checked exactly. (g) `D = −31`: quadratic mode (76)–(77). Also detects the `D = −79` conjugation error. |
| `check_depletion.py` | 8 | (a) Thm 12.1 exactly (q-power and all Euler exponents to `q^3000`) for every `f ≤ 120` with `(f,5) = 1`; (b) (83); (c) `E₁/E₂ = r`; (d) Prop 12.2, (86)–(87), with its Bernoulli exponent, for squarefree `f ≤ 120`; (e) Prop 12.3 on random groups. |

**Total: 349 checks, 0 failures.**

**Not re-run:**
- The interval-arithmetic radii and truncation lengths quoted for `C_32` and `C_64` (`2.4e−145`, `2.8e−82`, `2688`, `5786`).
- The full exact factorization of the `C_64` norm polynomials.

The degree pattern for `C_64` is proved by Thm 3.4 in any case.

## 3. Mathematical review

1. **Error, `D = −79` (draft (80)–(81)).** Take `s = i√79` and `ω = (1+s)/2`, as written. Then `P_79(ξ) ≈ 0.84`; the printed factor vanishes at `conj(ξ)` instead.
   - Replacing `ω` by `ω̄` gives the factor with root `ξ`, and `Q_79` must be changed the same way.
   - The product with the conjugate (Morton's degree-20 polynomial) is unaffected, as are anti-reciprocity and all structural claims.
   - The rewrite prints the corrected factor (§9.3).
2. **`D = −95` labelling.** With `g = [2,1,12]`, Gauss composition gives `g³ = [3,−1,8]`; the draft's `A_3 = [3,1,8]` is `g^{−3}`. This is harmless because `F(A) = F(A⁻¹)`. The rewrite states `g³ = [3,−1,8]` and notes the interchangeability.
3. **Hypothesis of Thm 3.4.** If `|D| > 20`, the prime above 5 is never principal. It is therefore automatically the unique involution `g^{2M}` of a cyclic class group of order `4M`. The rewrite adds this as Remark 3.6. It is checked over all 140 qualifying `D > −20000`, as is Lemma 4.1.
4. **New exact form for `D = −155`** (added as Remark 5.2, with proof). Thm 3.4 predicts `Y_0 ∈ Q(√5)`, and indeed `Y_0 = 4 + √5`, because `(4+√5)³ − 3(4+√5) = 112 + 50√5`. So `R_0` is a root of `X⁴ − 8X³ + 13X² − 8X + 1`.
   - **Not added to the paper:** for `D = −95` the verification also finds `R_0` as a root of `X⁸ − 3X⁷ + X⁶ − 8X⁵ − X⁴ − 8X³ + X² − 3X + 1`, with `Y_0` a root of `Y⁴ − 3Y³ − 3Y² + Y − 1`. The author may wish to record this.
5. **Lemma 3.1.** The draft's proof was a one-line sketch. The rewrite gives the full argument: reduce to the length-`2M` sum and use the geometric sum of an even frequency.
6. **Thm 12.1.** The rewrite writes out the exponent computation, including the substitution `e = f_0/d`.
7. **Second Kronecker limit formula.** Only the specialization (66) used in the paper is stated, now (8.12). The general Koo–Yoon formula is described but not transcribed, because its exact constants could not be checked against the source here. The specialization itself is confirmed numerically by the Thm 10.1 checks.
8. **Prop 12.3.** The rewrite makes explicit that `H_0` is regarded as a subgroup of `Cl(𝔉)` with `δ ∉ H_0`. The identity itself holds for any subgroup.
9. **(31) in the draft.** It is written `w5(W5(−τ))`; the intended point is `−τ̄`. The rewrite writes `W_5(−τ̄)` explicitly.
10. **Naika input (§6.2).** The rewrite defines `α, β` explicitly as the singular moduli with `G_n = {4α(1−α)}^{−1/24}`. It records `v = 1/(G_95 G_{19/5})`, which was confirmed numerically together with the quartic for `v`.
11. **`D = −31` quadratic mode.** Confirmed independently, without using the DLR identification. Exactly one lift of `Cl(K)` makes `N − 1/N` an integer of `K`, and for it `M_3 = 2 log|N| = −(1/3) arcosh(56+25√5)`.

### Points for the author
- **Claims not verified here.**
  - External citations with theorem numbers: Enge–Morain Thm 2.2, 3.2, 4.3, §6.1.1, Prop 7.2; Koo–Yoon Prop 3.3(ii), 3.6, Rem 3.7; Morton Thm 1.1, p. 1211, Table 1; Murty–Murty Props 13–14; Naika Thm 3.1; DLR Ex. 4.4; Maier Table 5; BCHKSS Thms 5.2, 5.7.
  - The statement that `P_D·P̄_D` equals the polynomial listed in Morton's Table 1. The products are integral and irreducible; they were not compared with the table.
- **[13]** (Jha, arXiv:2609.10642) is a self-citation for the normalization of Ramanathan's formula. Ramanathan's formula itself, in that normalization, was confirmed numerically for all five ramified examples.
- **[3] Duke and [10] Folsom** were listed but never cited in the draft. The rewrite cites them in the introduction; delete them instead if that is preferred.
- **Data availability.** The draft names four supplementary scripts that use mpmath/sympy. These scripts are not in this repository. The rewrite's statement now points to the verification suite here instead.

## 4. Presentation changes

- **Notation.** A new §2 "Notation and standard facts" defines every object before use:
  - `q`-products, `η`, `r`, `R`, `S`, `G_n`, `B_2`, `w5`, `W_5` and Siegel functions;
  - forms, CM points, class groups, Artin maps, `c`, the genus field and ray classes;
  - `F(A)`, `Λ_χ`, 5-systems and 15-systems, and Siegel–Ramachandra invariants.
- **Cited inputs.** The external results are numbered **F1–F8** and referenced by number in the proofs.
- **Boxes and layout.** No boxed equations remain. Overfull lines were eliminated, and the pdflatex log is clean.
- **Notation clashes resolved:**

| Draft | Rewrite | Reason |
|---|---|---|
| `η = r(w/5)` (split case) | `ξ` | clashed with the Dedekind `η` |
| `C_n, C_D, C_19, …` (Ramanathan) | `𝒞_n` | clashed with form coefficient `C` and classes `C` |
| `A = Cl(m)` | `𝒜` | clashed with classes `A` and coefficients `A_j` |
| `G(A)` (Murty–Murty) | `𝒢(A)` | clashed with `G = Cl(K)` and `G_n` |
| `B_j = R_j^{24}`, `Q_j`, `S_j` | `𝓑_j`, `𝒬_j`, `Θ_j` | clashed with `B_2`, `B_j`, `Q_m(U)`, `S(q)` |
| `w_t = f_{t+2M} − f_t` | `ϖ_t` | clashed with Morton's `w` and `w5` |
| `r = F(A_3)/F(A_1)` (`D = −95`) | `ϱ` | clashed with `r(τ)` |
| `A_19, B_19` | `𝖠_19, 𝖡_19` | clashed with form coefficients |
| `u, s, v` in §6.1 | `x, y, z` | `u, v, s` are used elsewhere |
| `R = rad f`, `g = f/R` | `f_0`, `f_1` | clashed with mirrors `R_j` and generator `g` |
| `M_k` (ray DFT) | `x̂(χ_k)` | clashed with `M`; it *is* `x̂(χ_k)` |
| `M(X,Y)` | `𝓜(X,Y)` | clashed with `M` |
| signs `δ, ε` in the proof of Thm 3.4 | `ε₁, ε₂`; lifts `θ, κ` | `δ` is the ray class |
| ray class field mod 30, `L` | `L_30` | `L` is the split ray class field |
| `τ_3` in Remark 7.3 | `τ_3'` | clashed with the 5-system `τ_3` |
| `σ = (−5+is)/10` (§6.2) | removed | never used |
| `F` modulus (§12.1) | `𝔉` | clashed with `F(A)` |

## 5. Draft → rewrite map

| Draft | Rewrite |
|---|---|
| §1 Introduction | §1 |
| — | §2 Notation and standard facts (new; F1–F8) |
| §2 (Prop 2.1), §3 (Lemma 3.1, Thm 3.2, Cor 3.3, Thm 3.4) | §3: Prop 3.1, Lemma 3.2, Thm 3.3, Cor 3.4, Thm 3.5 (+ Remark 3.6) |
| §4: Lemma 4.1, Prop 4.2, Thm 4.3, Rem 4.4, Thm 4.5, Cor 4.6, Thm 4.7, proof of Thm 3.4, Rem 4.8 | §4: Lemma 4.1, Prop 4.2, Thm 4.3, Rem 4.4, Thm 4.5, Cor 4.6, Thm 4.7, proof of Thm 3.5, Rem 4.8 |
| §5 (`C_4`), §6 (`D = −95`, §6.1, §6.2) | §5 (Example 5.1, Remark 5.2 new, §5.2–5.4) |
| §7 (`D = −895`, Lemma 7.1, Thm 7.2, Rem 7.3) | §6 (Lemma 6.1, Thm 6.2, Rem 6.3) |
| §8 (`C_32`, `C_64`, Rem 8.1) | §7 (Rem 7.1) |
| §9 (Thm 9.1, Rem 9.2), §10 (Thm 10.1, Cors 10.2–10.6) | §8 (Thm 8.1, Rem 8.2, Thm 8.3, Cors 8.4–8.8) |
| §11 (Cor 11.1, examples −31, −59, −79) | §9 (Cor 9.1; −79 corrected) |
| §12 (Thm 12.1, Prop 12.2, Prop 12.3, Conj 12.4) | §10 (Thm 10.1, Prop 10.2, Prop 10.3, Conj 10.4) |
| §13 | §11 |
| Appendix A | Appendix A |
