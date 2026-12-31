# Work log

Written on 2026-12-31 from the working notes. Times are UTC and are those of the notes. Model: Claude Opus 5.6 (Anthropic) in Claude Code, unless stated otherwise.

## 2026-12-30 07:18: start
- Done by: author. Chose the problem.

## 2026-12-30 07:26: formal expansion
- A planar crease whose size varies slowly along its length gains energy through a logarithm of the length ratio. Suggests A_3 > A_2 if λ_c > 0.6436. Not a proof: it assumes an extremal planar crease with a known far field.
- 07:43: a separate session of the same model reviewed it and found no error in the main formula. Finite elements gave a logarithmic slope of -0.266 against -0.248 from the formula.

## 2026-12-30 08:09: existence of an extremal planar crease (failed)
- Direction chosen by the author. No proof was found; the difficulty is to cut off a map in an annulus where only the energy is small, keeping area and injectivity.

## 2026-12-30 12:23: size of the gap (numerical)
- Direction chosen by the author. Three-dimensional finite elements gave a ratio of about 0.1810 for a crease of finite length, against 0.1755 for the planar crease on the same type of mesh.

## 2026-12-30 13:44: first proof of A_3 > 0.180
- Direction chosen by the author. Explicit spline map, exact volume correction, rigorous energy bound (now `checks/energy_second.py`). At first only for Lipschitz maps with self-contact.
- 14:01: a separate session reviewed it, found two classes of maps denoted by one symbol, and wrote a second program (now `checks/energy.cpp`), which gave a much sharper enclosure.

## 2026-12-30 14:04 to 14:17: smooth approximation
- The first version had a gap: after the change of the axis the Jacobian could jump at the knots in y. The reviewing session found it and proposed to smooth in y first. The corrected version was checked again by the same session.

## 2026-12-30 14:15: upper bound for the planar constant (failed)
- The local method behind λ_c ≤ 0.76 cannot reach the value needed for A_3 > A_2: numerically there are self-overlapping creases that satisfy the local condition used there and have critical stretch about 0.652.

## 2026-12-31: bound 0.1816 and this package
- Literature and Physics Commons searched again; no lower bound for A_3 above the planar one was found.
- `checks/energy.cpp` run at a = 0.18161 with 13 terms per variable: the energy is negative, so A_3 > 0.1816.
- Programs renamed, paper written in English, all checks run in a clean directory.
- 04:10: the issue list of Physics Commons was read directly. A new accepted result for the same problem, #15606 (Zequn Xie), gives A_3 <= 0.81. It is compatible with ours and is now cited. No lower bound for A_3 above the planar one and no upper bound for λ_c below 0.76 was seen.

## 2026-12-31 04:12: further attempt at A_3 > A_2
- Requested by the author.
- Unconditional proof: not found. Small energy in an annulus still allows narrow bands of large shear, and no area-preserving replacement of comparable cost was found for them.
- Conditional proof: found, under the condition that the strain of near-critical planar creases tends to zero at infinity uniformly (Section 5 of the paper). It replaces the earlier formal expansion. The explicit constant was checked symbolically and numerically and agrees with the earlier Fourier formula up to an explicit nonnegative square, as it should.

## 2026-12-31 04:40: review of Section 5
- Done by: another instance of Claude Opus 5.6 that had only the text and the check program.
- Result: no error that affects the conditional theorem. It re-derived all steps and confirmed the constant c_0 in three ways, among them the full nonlinear energy of the test map with an artificial core.
- Changed after the review: precise statement of condition (H), explicit field V, estimate of the third derivative, smaller justifications, two remarks.

## 2026-12-31: stress test of the whole paper
- Done by: a further Claude agent that had only the anonymous text and the programs (version before the corrections above).
- Result: no counterexample to the theorems; the numerical bounds were reproduced.
- Changed: Ma's result is now quoted with its dependence on the size of the gain (it does not conflict with Section 5); missing reasons in Section 4 (positivity of J' in the limits, the angle at the axis, order of the volume correction); storage convention; a numerical remark without a program was deleted.
- `export_map.py`, `surface.py` and `energy.cpp` now stop with an error if a listed property fails. On three altered data files `export_map.py` stops as it should, and `surface.py` does so on the one it was tried on. On the true data all three pass with the same numbers as before.
- The corrections have not been reviewed again.

## 2026-12-31: second anonymous review
- Done by: two new Claude agents (Sections 1-4 with the programs; Section 5), then a third one for the rewritten passages. Each had only the anonymous text, the programs and Ma's theorem statement.
- Result: no counterexample to the theorems. One reviewer recomputed E*/4 with a separate quadrature program: -0.020544 at a = 0.18161 (not a rigorous bound).
- Corrected: order and effect of the volume correction (two statements were false as written, the conclusion was not affected), domain of G after smoothing, assumptions of (C), uniform constants in the Laurent estimate, reciprocity with cut-off, existence of the generating function, injectivity of glued maps, bound for the translation in Step 5, wording of the gain in the abstract and introduction.
- Programs: `surface.py` now also tests the boundary coefficients and the volume defect; `check_gap_constant.py` tests the normalization of D symbolically; `check_log_coefficient.py`, `fd_check.py` and `unit_test.cpp` now fail with a nonzero exit code. The proof programs `export_map.py`, `energy.cpp`, `smooth_surface.py` give the same numbers as before.
- The last corrections have not been reviewed again.

## 2026-12-31: test by Codex (GPT-6.3 Astra Light)
- Input: the anonymous test package. It refuted neither theorem. Its own numerical integration (not rigorous) gave E*/4 = -0.02053261 at a = 0.18161. It could not run the C++ program or the programs that need mpmath/flint.
- Repaired after its report: account of the rounding errors (sums of box values, integral of w, 60-digit functions), fixed annulus in (C), error term in the density argument of Step 3, proof of the estimate in the Laurent lemma, condition A_3 >= A_2 for the equivalent form of the conditional theorem.
- A new anonymous Claude agent examined these changes. It found that the rounding bound for polynomial products in `energy.cpp` used too few operations (2m instead of 2m+1 per variable). An example confirmed it: the old bound was violated in `unit_test.cpp`. The bound was corrected, the example is now part of the test.
- New run: E*/4 = -0.02053263 +- 9.118e-4 at a = 0.18161 (before: +- 8.742e-4), PASS. The theorem is unchanged.
- The last corrections have not been reviewed again.

## 2026-12-31: check of the last changes
- A new anonymous Claude agent derived the rounding bound for products again (at most 2m+1 terms per variable), tested it on 4333 pairs without a violation, and obtained the same output of `energy.cpp` byte for byte.
- Corrected: error of the second program (0.6024, not 0.6021); short justifications in Sections 2, 4 and 5. `unit_test.cpp` now also tests operands with nonzero remainders, scaling and `integ`.
- These last additions have not been reviewed again.
