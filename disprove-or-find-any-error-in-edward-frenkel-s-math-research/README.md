# Rank-one (sl2) audit of Frenkel–Hernandez, arXiv:1308.3444v4

Challenge: "Disprove or find any error in Edward Frenkel's math research"
(https://math.berkeley.edu/~frenkel/papers.html).

Paper audited: E. Frenkel, D. Hernandez, *Baxter's relations and spectra of
quantum integrable models*, arXiv:1308.3444v4. Numbers below are the printed
numbers of the arXiv v4 PDF; names in brackets are `\label`s in its TeX source.

## Run

    pip install -r requirements.txt     # sympy only
    python3 check_sl2.py                # ~3 s, exact arithmetic over Q(q,a,v)

It prints PASS/FAIL per check (a copy is in `output.txt`) and exits 0 when the
outcome is exactly the one described here: 18 checks, 15 PASS, 3 FAIL.
`fetch_source.sh` downloads the paper's public TeX source if you want to read
the statements next to the checks; the checker itself needs no data.

## What was found

Everything uses only the paper's own conventions: the relation
`[x+_{1,r}, x-_{1,s}] = (phi+_{r+s} - phi-_{r+s})/(q - 1/q)` is the paper's
equation (6.28) [drinfeldun] (and its image under the paper's automorphism
omega-hat); it is also forced at r+s=0 by `[e_1,f_1] = (k_1-k_1^{-1})/(q-1/q)`.

1. **Example 3.15 (explicit sl2 action on R^+_{1,a}) is not a representation as
   printed: a sign is wrong.** Printed: `x+_{1,r} v*_j = delta_{r,0} q^{2j} v*_{j+1}`,
   `x-_{1,p} v*_j = -a q^{1-j} delta_{p,1} [j]_q/(q-1/q) v*_{j-1}`,
   `phi+(z) v*_j = q^{2j}(1-za) v*_j`.
   Substituting on the lowest vector: `[x+_{1,0}, x-_{1,1}] v*_0 = -x-_{1,1} v*_1
   = +a/(q-1/q) v*_0`, while `phi+_{1,1} v*_0/(q-1/q) = -a/(q-1/q) v*_0`.
   On every `v*_j` the two sides differ by exactly the factor -1.
   The eigenvalue of `[x+_0, x-_1]` on a weight line does not depend on how the
   basis is scaled, so no renormalisation of `v*_j` removes it. The paper's own
   Example 3.5 (L^+_{1,a}) and Example 3.12 (KR modules) satisfy the same
   relation with the correct sign, so it is not a convention difference.
   Fix: `x-_{1,p} v*_j = + a q^{1-j} delta_{p,1}[j]_q/(q-1/q) v*_{j-1}`.

2. **Example 3.16 (Lbar^+_{1,a}) inherits the same sign error** and contradicts
   the displayed relation (6.28) with m=1 directly:
   `[x+_{1,-1}, x-_{1,0}] v*_j = -a^{-1}q^{2j}/(q-1/q) v*_j` from the printed
   action, but `-phi-_{1,-1} v*_j/(q-1/q) = +a^{-1}q^{2j}/(q-1/q) v*_j`.

3. **Misprint in Section 5.7 [sl2ex].** The display
   `(x+_{1,-1} k_1)^r k_1^m . w_j = q^{r(N-2)-m(N-2j)} w_{j-r}` is false for the
   module of Example 3.12 (`k_1 w_j = q^{N-2j} w_j`); e.g. N=1, r=0, m=1, j=0 gives
   `q w_0`, not `q^{-1} w_0`. It is true with `k_1^{-m}`, which is what the
   preceding display contains.

## What was checked and holds (the plan's piece P1)

* Example 3.12 vs (4.15) [recu] and the proof of Lemma 4.5: consistent. The
  q-character of Example 3.12 equals the Frenkel–Reshetikhin formula, its
  l-weights are those of the explicit basis, and
  `chi~_q(W_k) - chi~_q(W_{k-1})` is the single monomial
  `(A_a A_{aq^-2} ... A_{a q^{2-2k}})^{-1}`: the endpoint `a q^{2-2k}` in (4.15)
  is right (k <= 5).
* Example 3.12's explicit action satisfies the Drinfeld relation for all
  r, s in [-2,2], k <= 3. Example 3.5 (L^+) satisfies it.
* Example 5.14, Example 5.16: the printed Baxter polynomial, its root and the
  Bethe equation agree with the general formula of Section 5.7.
* The final formula for Q_1(z,u) in Section 5.7 has degree exactly j and the
  generalized TQ numerator `(z-q^{-2N}) Q(zq^{-2}) + v^{-1}q^{-N-2j}(z-1)Q(zq^2)`
  is divisible by Q(z) for all N <= 3, 0 <= j <= N (remainder 0), i.e. its
  roots satisfy the Bethe Ansatz equations (5.24).

## How serious is it

These are errors in illustrative examples, not in a theorem. Theorem 4.1,
Lemma 4.5, Theorem 4.8 and Theorem 5.11 are not contradicted by anything here.
One consequence is worth recording: the Section 5.7 computation takes its trace
over V = R^+_{1,1} with the printed (wrong-sign) action and still ends at a
Q_1 that passes the Bethe-equation test, while flipping only that sign
(`(q-1/q)^r -> (-(q-1/q))^r`) fails the test (control check). So the printed
sign of the R^- factor of the R-matrix used there (Example 7.1 / the factor
L_V^-(z)) and the printed sign in Example 3.15 cannot both be right as printed
with all else unchanged; `rmatrix_sign.py` (if present) tests that directly.

Not checked: versions v1–v3 and the Duke journal version (plan piece P2);
anything beyond rank one.

## Independent re-checks of other agents' results (`recheck_others.py`)

    python3 recheck_others.py           # own code, exact; copy of output in output_recheck.txt

* **(6.28) [drinfeldun] is printed "for m in Z" but only holds for m >= 0.**
  On Example 3.12's modules `[x+_{1,-m}, x-_{1,0}]` equals
  `(phi+_{-m} - phi-_{-m})/(q-1/q)` for all m; for m < 0 the printed right side
  is 0 while the left side is not (k=1, m=-3, j=0: LHS = a^3).
* **Section 5.8: a_1 = q - q^-3, not q - q^-4.** With the paper's coproduct
  `Delta(f_i) = f_i (x) k_i^-1 + 1 (x) f_i` and `h_{1,-1} = q^2 f_0 f_1 - f_1 f_0`
  on `L(Y_{1,1}) (x) L(Y_{1,1})`, in the printed basis the off-diagonal entry is
  `q - q^-3`, and `x-_{1,0}(w+ (x) v+)` has `lambda_0 = q^-1 - q^-2`, not 0
  (the basis vector should be `q^-1 w-(x)v+ + w+(x)v-`). The final matrix
  becomes `[[1-z/q, z(1-q^-2)],[0, 1-z/q]]`; still a polynomial of degree 1, so
  the illustrated Theorem 5.17 is not affected.
* The Baxter-polynomial divisibility test of `check_sl2.py` was also run for
  N <= 5, all j: remainder 0 everywhere.
* **Frenkel–Reshetikhin, arXiv:math/9810055v5, (6.5):** requiring that the
  eigenvalue (6.4) has no pole at `z = w_k/q` is equivalent (symbolically, for
  N, m in {1,2}) to the Bethe equations with prefactor `q^{-2N-2}`, not the
  printed `-q^{-N}`. Frenkel–Hernandez flag this formula themselves after
  their (5.24), so this is a known error, re-derived here from (6.4) alone.

## Example 7.1: sign of the R^- factor (`rmatrix_sign.py`)

    python3 rmatrix_sign.py

On two 2-dimensional modules (Example 3.12, k=1) the printed factorisation
`R = R^+ R^0 R^- R^oo` with `R^- = prod exp_q(+(q-1/q) k^-1 x-_m (x) x+_{-m} k)`
does not satisfy `R Delta(x) = Delta^op(x) R` (nor the reverse) for any of
e_1, f_1, e_0, f_0 with the paper's coproduct. With the sign flipped,
`(q^-1 - q)` as in `R^+`, it satisfies `R Delta = Delta^op R` for all four.
So the printed signs of Example 7.1 (R^-) and Example 3.15 (x- on R^+) are both
off, and they cancel in the Section 5.7 trace, whose final Q_1 is correct.

`root_vector_recheck.py` re-checks another agent's claim about Example 6.8:
`x-_{1,0}F - q^2 F x-_{1,0}` equals `-phi^-_{1,-r}k_1/(q-1/q)`, not the printed
`+phi^-_{1,-r}k_1`.

## Example 4.9: Baxter relations beyond rank one (`baxter_relations.py`)

    python3 baxter_relations.py         # no dependencies

Applying the substitution of Theorem 4.8 to the printed q-characters:
the B2 relation (iii) is exactly right; in the sl3 relation (ii) the last term
is printed `[L_{1,q}][L_{2,q^4}][-omega_1]` but must be `[... ][-omega_2]`
(it comes from `Y_{2,q^3}^{-1}`; the lowest weight of the 3-dimensional
representation is -omega_2). As printed, the two sides have different
characters. A misprint in an example; Theorem 4.8 itself is not affected.

## Versions (`compare_versions.sh`, output in `output_versions.txt`)

| flagged formula | v1 | v2 | v3 | v4 |
|---|---|---|---|---|
| Ex 3.15 sign of x- on R^+ | wrong | wrong | wrong | wrong |
| Ex 4.9(ii) sl3 `[-omega_1]` | (example absent) | (absent) | wrong | wrong |
| Sec 5.7 `k_1^m` | (sentence absent) | (absent) | (absent) | wrong |
| Sec 5.8 `a_1 = q - q^-4` | wrong | wrong | wrong | wrong |
| (6.28) "m in Z" | wrong | wrong | wrong | wrong |
| Ex 6.8 `+phi^- k_1` | wrong | wrong | wrong | wrong |
| Ex 7.1 R^- | `(q^-1-q) k^-1x- (x) k x+` | same | same | `(q-q^-1) k^-1x- (x) x+ k` |

The R^- factor was rewritten between v3 and v4. On the 2-dimensional test of
`rmatrix_sign.py` neither printed form intertwines; `(q^-1-q) k^-1 x-_m (x) x+_{-m} k`
does (the v1–v3 form is off by q^2, the v4 form by a sign).
Not compared: the published journal version.

## Theorem 5.11, formula (5.22): index in the constant a_i (`cartan_constant.py`)

    python3 cartan_constant.py          # no dependencies

(5.22), part of the statement of Theorem 5.11, prints
`a_i = prod_j q_j^{-(C^-1)_{j,i} omega(alpha_i^vee)}`. The proof defines `a_i`
as the eigenvalue of `ktilde_i^{-1} = prod_j k_j^{-(C^-1)_{j,i}}` on the highest
weight vector, which is `prod_j q_j^{-(C^-1)_{j,i} omega(alpha_j^vee)}`. The two
agree for sl2 and differ in rank >= 2 (sl3, omega = omega_1: `q^-1` printed vs
`q^-2/3`). Only the `alpha_j` version satisfies `prod_j a_j^{-C_{j,i}} =
q_i^{omega(alpha_i^vee)}` (the eigenvalue of `k_i`), which is what Example
5.13(ii) uses. So Theorem 5.11 read literally has the wrong constant in rank
>= 2; with the index corrected it is what the proof gives. This was checked
against the paper's own proof and example, not against an independently
computed transfer matrix.

`bae_sl3.py` (needs sympy) adds a second, independent consequence: for sl3 the
pole-cancellation condition between `M` and `M A_{1,q}^{-1}` under Theorem
5.11's substitution is exactly the printed Bethe equation (5.23) when `a_i`
uses `alpha_j^vee`, and is not when `a_i` is taken as printed (5 choices of
highest weight and root numbers, symbolic). So (5.23) itself is right for sl3.

## Attempt to falsify a theorem: Theorem 5.17 (`theorem_517_attack.py`)

    python3 theorem_517_attack.py       # sympy, exact rationals, ~1 s

Builds `h_{1,-m}` (m <= 7) on tensor products of 2, 3 and 4 two-dimensional
modules from the Chevalley generators and the paper's coproduct alone, forms
`f(z)^-1 T_1(z)` and tests every weight space: all coefficients above degree
`ht(omega-lambda)` vanish exactly and the top one does not, in all 8 parameter
choices (equal, resonant and generic spectral parameters; off-diagonal Jordan
parts are present). **The theorem holds in every case tested; no counterexample.**

## Attempt to falsify the main theorem: Baxter polynomiality (`theorem_59_attack.py`)

    python3 theorem_59_attack.py        # sympy, exact rationals, ~1 s

Evaluates the paper's operator formula for the twisted transfer matrix of
`R^+_{1,1}` on chains of 1 to 4 two-dimensional sites (exact rational q, c_i, v).
On every weight space `f(z)^-1 t_V(z,u)` is a polynomial in z of degree exactly
`ht`, and on the one-magnon spaces the roots of `det(B_0 + B_1 w)` are exactly
the solutions of the Bethe equation (5.24) with N sites.
**Theorem 5.9 / 5.11 hold in all 8 cases; no counterexample.**

## Attempt to refute the "simple roots" expectation of Section 5.6 (`simple_roots_attack.py`)

The discriminant in z of the single-site Q_1(z,u) (N <= 4, 2 <= j <= N) is not
identically zero, so the roots are simple for formal/generic v, as the paper
expects. It does vanish at special values of v (for N = j = 2 on the curve
`q^4 v - q^2 v^2 + 4 q^2 v - q^2 + v = 0`, which does not contain the untwisted
point v = q^2), where two Bethe roots collide; the paper makes no claim there.
**No counterexample.**

## Attempt to falsify Theorem 4.11 (`theorem_411_attack.py`)

`L^+_{1,a} (x) L^+_{1,b}` for sl2, with a = b, b = a q^{+-2}, a q^{+-4} and generic b:
on every weight space of depth <= 7 the top vector generates everything and no
vector can lie in a proper submodule (sufficient conditions for simplicity,
exact rationals). **Consistent with the theorem; no counterexample.**

## Same attacks on higher-spin and mixed-spin chains (`higher_spin_attack.py`)

Sites are KR modules of spin 1/2, 1, 3/2 in 9 chains (mixed spins, equal and
resonant parameters). On every weight space: Theorem 5.17 and Baxter
polynomiality hold with exact degree, one-magnon roots are exactly the solutions
of (5.24) with the `q^{R_j}` factors, and the TQ numerator is divisible by Q on
the one-dimensional spaces. **No counterexample.**

The same script also checks Theorem 5.3 (commutativity): the coefficients of
`t_{R^+}(z,u)` commute with each other in all 9 chains. (They do not commute with
Drinfeld's `T_1(z)` on chains of 2 or more sites; the paper does not claim that.)

It also checks the full operator TQ relation on every weight space of dimension > 1
(`N(w) adj Q(w)` divisible by `det Q(w)`), i.e. the Bethe equations for every eigenvalue
with up to 3 magnons; a control with the twist factor off by q fails in all 7 multi-site chains.

`theorem_411_negative_attack.py` repeats the Theorem 4.11 attack for `L^-_{1,a} (x) L^-_{1,b}`
(action of L^- derived from the relations and self-checked), including b = a q^{+-2}, a q^{+-4}:
again no candidate submodule up to depth 7. **No counterexample.**

`sweep_attack.py [N]` runs the same battery on N seeded random chains (1-3 sites, spins up to 3/2,
q in {2, 3, 3/2, 5/2, 1/2, -2}, resonant and generic parameters). With N = 200: 8 draws have the
twist v equal to a power of q, where the closed-form sum over u used by the script divides by zero
(the paper treats u as formal); they are skipped and listed. The other 192 pass everything: 0 failures.
The first run, before those draws were separated, is kept in `output_sweep_with_resonant_twists.txt`
(5 spurious FAILURE lines, all with v a power of q).

## The general Bethe equations (5.23) fail for non-simply-laced types (`bae_nonsimplylaced.py`)

    python3 bae_nonsimplylaced.py       # sympy, ~10 s

Independent re-derivation of another agent's claim (R23 on the site). From the paper's own
`A_{i,a}`, substitution (5.20) and normalisation of `Q_i`, the residue condition between
`M = Y_{i,a}` and `M A_{i,aq_i}^{-1}` has cross factor
`q^{B_li}(w - y q^{-B_li})/(w - y q^{B_li})`, `B = DC` symmetric, where (5.23) prints
`q^{C_li}`. The two agree in types A, D and whenever the neighbour `l` is short, and differ
by a function of the roots whenever `l` is long (15 ordered pairs in B2, B3, C3, B4, C4, F4, G2).
Exact witness in B2 (q = 2): calibrating the twist so the pole cancels at one neighbour root
and moving that root, the printed equation leaves residue 32/11, the `q^{B_li}` form leaves 0.

## The same question on a real B2 model (`so5_chain.py`)

    python3 so5_chain.py                # numpy, ~1 min

Twisted, inhomogeneous so(5) rational vertex model (R-matrix checked against the Yang-Baxter
equation, transfer matrices checked to commute). True eigenvalues on 1 and 2 sites are fitted by
the q-character of the 5-dimensional module under the substitution (5.20) (rational form) and
agree at 12 points not used in the fit to 1e-14. At the fitted roots the Bethe equation of the
short node holds to 1e-15 with the neighbour shift `B_12 = (alpha_1, alpha_2)` and is off by 0.23
with the printed `C_12`, on all 5 eigenvalues with roots of both kinds (1 site; 2 sites with 1+1
and 2+1 roots). Control: at the long node, where the print is right, the printed shift holds to
1e-14 and a wrong shift misses by 0.14 to 0.78. Two one-site sectors (1+2 and 2+2 roots) were
skipped because the root search did not converge.
Limit: this is the Yangian (rational) degeneration, not the trigonometric model itself.

`sp4_chain.py` repeats this on the sp(4) vertex model (auxiliary space = the 4-dimensional module of the
short node; the R-matrix is selected by the Yang-Baxter test). 5 eigenvalues with roots of both kinds on
1 and 2 sites: the `B_12` shift holds to 4e-11 or better, the printed `C_12` shift misses by 0.34 to 1.9,
and the long-node control behaves as in the so(5) case. Three 2-site eigenvalues were skipped (no fit found).

`trig_c2_chain.py` does the same test in the trigonometric model, i.e. the papers' own setting: quantum affine
algebra of type C2^(1), 4-dimensional evaluation modules, R-matrix computed as the unique intertwiner of the
quantum group action with the 2013 paper's coproduct (relations, Yang-Baxter and commutativity checked; no
R-matrix formula is taken from memory). 12 true eigenvalues on 1 and 2 sites are reproduced by the q-character
ansatz of Theorem 5.11 at 12 unused points to 1e-13. On the 7 with roots at both nodes the short-node Bethe
equation holds to 2e-11 with `q^{B_12}` and misses by 3% to 44% with the printed `q^{C_12}`; the long-node
control passes with the printed shift and fails with a wrong one. With the wider root search of the
current version nothing is skipped: 13 eigenvalues fitted, 8 with roots at both nodes (default parameters;
the seven-setting table in `output_trig_c2_params.txt` was made with the narrower search, 7 each).
`python3 trig_c2_chain.py q t1 t2` runs other parameters: (1.3, 1.7, 0.6), (0.8, 2.3, 0.4) and (1.7, 0.5, 1.4)
and four further settings (q = 2.1, 0.6, 1.15, 0.9) all give 7 eigenvalues with the same verdict
(`output_trig_c2_params.txt`); the same one eigenvalue is skipped each time.
(An earlier commit marked this script inconclusive; the cause was a missing complex conjugate in my
null-vector solver, fixed here.)

## Two Frenkel-Hernandez papers against each other (`cross_paper_bae.py`)

    python3 cross_paper_bae.py          # sympy, ~15 s

Frenkel-Hernandez, arXiv:1606.05301v3, Section 5, derive the Bethe equations
`v_i^-2 prod_j Q_j(w q^{B_ij})/Q_j(w q^{-B_ij}) = -1` (B symmetrised) from their QQ~-system and state that
this "is equivalent to formula (5.8) of [FH]", noting only a missing overall minus sign. The script checks,
for ten types: the 2016 equations do follow from the 2016 QQ~-system; they agree with the residue condition
derived from the 2013 paper's own formulas; and they differ from the 2013 printed (5.23) by a function of
the roots exactly at the nodes with a long neighbour. So the later paper has the correct coupling, and
the claimed equivalence fails as printed for every non-simply-laced type.
Not verified: that the journal's (5.8) is the arXiv's (5.23) character for character.

`sign_remark.py` tests the 2016 paper's side remark that "an overall minus sign is missing" in the 2013
formula: on the explicit eigenvalues of Section 5.7 (N <= 4, up to 3 roots, 40 digits) the 2013 sl2 equations
(5.24) hold with the printed sign and fail with an extra minus sign. The -1 of the 2016 form is exactly the
s = k factor that the 2013 form leaves out. Caveat: checked against arXiv v4, not the journal's (5.8).

## The same formula in Frenkel-Reshetikhin 1998 (`fr_bae_general.py`)

    python3 fr_bae_general.py           # sympy, ~15 s

math/9810055v5, Section 6.3 "General case" (TeX label `bae gen`) prints the neighbour factor
`(w - y q^{-C_li})/(w - y q^{C_li})`. Re-deriving the residue condition from that paper's own
`A_{i,a}` (eq. `express`) and Analytic Bethe Ansatz hypothesis (eq. `hyp`) gives `B_li` in place of `C_li`:
the printed form differs by a function of the roots at the 14 nodes (of 31 tested) that have a long
neighbour. So the 2013 formula (5.23) inherits the slip from the 1998 paper.

## D_l series in Frenkel-Reshetikhin (`fr_dl_series.py`, no dependencies)

Re-run of another agent's finding (R36): in math/9810055v5 Sec 5.4.4 the closed formula for
`Lambda_{bar(l-1),a}` prints `Y_{l,aq^l}` where the recursion printed just below it gives `Y_{l,aq^l}^{-1}`.
For l = 4..9 this is the only one of the 2l closed formulas that disagrees with the recursion.

`fr_bc_series.py` does the same for the B_l and C_l series (Sec 5.4.2, 5.4.3), l = 2..9: every closed formula
agrees with its recursion (re-run of R25 by the internal-consistency route). Nothing found there.

`fm_lemma11_bl.py` re-runs the mathematics of another agent's R37 (Frenkel-Mukhin Lemma 1.1, type B_l, l = 2..6):
det C(q) = q^{2l-1} + q^{-(2l-1)} clears the inverse; the arithmetic-sum denominator R37 reports as printed does not.
I did not read that paper's page myself, so what is printed there is unverified by me.

`fm_lemma11_all.py` checks every listed denominator except the E types in small rank, after reading the TeX
source (the B_l line is printed as R37 says). Only B_l fails to clear the inverse. For D_4, D_6, F_4, G_2 the
printed d(q) clears it but a proper divisor already does (e.g. G_2: q^4 - 1 + q^-4 divides q^6 + q^-6); that is
not an error by itself, since the lemma also asks for non-negative coefficients, which I did not test.

`fm_lemma11_claims.py` tests the lemma's actual claims (Laurent polynomial, non-negative integer coefficients,
q -> 1/q symmetry, degree below deg d) for A_1..6, B_2..5 (corrected d), C_2..5, D_4..6, E_6, E_7, E_8, F_4, G_2:
all hold, so the lemma stands. One remark on the word "minimal": for E_6, F_4 and G_2 the determinant of C(q),
a proper divisor of the listed d(q) (G_2: q^4 - 1 + q^-4 against q^6 + q^-6), also satisfies every claim of the
lemma, so the listed d(q) is not the smallest one there unless d(q) itself is required to have non-negative
coefficients (the lemma as I read it does not say so; not checked against Section 3.2's use).

`fr_wq_appendix_al.py` re-derives the algebra behind another agent's R38 (Frenkel-Reshetikhin q-alg/9708006,
Appendix C, type A_l, l = 1..6): the closed formula as R38 reports it is off from C(q,t)^-1 by the factor
(q/t - t/q). I did not read that paper's page, so what is printed there is unverified by me.

## Bottom line

The strongest finding is that the general Bethe equations (5.23) are wrong as printed for
B, C, F, G types (found by another agent, confirmed here independently). Next is Theorem 5.11 as printed: its constant `a_i` in (5.22)
is wrong for every algebra except sl2 (`cartan_constant.py`), so the statement fails
literally for sl3; with the index corrected it holds (`bae_sl3.py`). Every other
theorem attacked here (4.11, 5.3, 5.9, 5.17, the Bethe equations) survived all tests.
The remaining failures are printed formulas in examples (signs, a range, two constants).
