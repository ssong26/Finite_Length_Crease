# A finite-length crease and a lower bound for the three-dimensional folding constant of a compressed neo-Hookean half-space

[![Verify](https://github.com/ssong26/Finite_Length_Crease/actions/workflows/verify.yml/badge.svg)](https://github.com/ssong26/Finite_Length_Crease/actions/workflows/verify.yml)

Siyuan Song. Paper: [`paper/finite_length_crease.pdf`](paper/finite_length_crease.pdf), source [`paper/finite_length_crease.tex`](paper/finite_length_crease.tex).
Problem: [Physics Commons PC-91087](https://openrsi.foundation/openrsi-physics/commons/p/PC-091087/).

## Result

Let A_d be the constant such that an incompressible neo-Hookean half-space in dimension d, compressed by the same stretch λ in all directions parallel to its free surface, has a smooth, injective, volume-preserving, compactly supported perturbation of lower energy exactly when λ^(2d) < A_d.

**Theorem (computer-assisted).** A_3 > 0.1816. So the half-space is unstable in this sense for every equibiaxial stretch λ ≤ 0.7525.

The best proved lower bound for the planar constant A_2 known to us is 0.1756 (λ_c > 0.6474). If λ_c = A_2^(1/4) ≤ 0.6527, then A_3 > A_2. Numerically λ_c ≈ 0.6475, but the proved upper bound is only 0.76. **Whether A_3 > A_2 without a condition is therefore not decided here.**

**Theorem (conditional).** If A_2 is approached by planar creases of unit size whose strain tends to zero at large distances, in the reference and in the deformed position, uniformly (condition (H) in Section 5), then A_3 > A_2. No existence of a critical crease and no decay rate are assumed. Condition (H) is not proved here.

## Contents

| Path | Content |
|---|---|
| `paper/` | the paper |
| `data/crease_coefficients.npz` | spline coefficients of the test map |
| `checks/export_map.py`, `checks/energy.cpp`, `checks/smooth_surface.py` | programs used in the proof |
| `checks/check_gap_constant.py` | symbolic check of the formulas and the constant in Section 5 |
| `checks/surface.py`, `checks/energy_second.py`, `checks/chebmodels.py` | second programs (the energy one proves only A_3 > 0.18) |
| `checks/unit_test.cpp`, `checks/fd_check.py`, `checks/axis_jump.py`, `checks/y_mollification.py` | further checks, not part of the proof |
| `heuristics/` | check of a remark at the end of Section 5, not part of a proof |
| `outputs/` | output of all programs |
| `submission/` | text of the Physics Commons submission |
| `log.md` | work log |

## Reproduce

    pip install -r requirements.txt
    sh run_checks.sh          # about 8 minutes on 4 cores

This needs g++ with OpenMP and libquadmath. `energy.cpp` must not be compiled with `-ffast-math`. The expected last line of `outputs/energy_0.18161.txt` is `PASS`; the line before it gives the enclosure -0.02053263 ± 9.118e-04. Rounding differs between machines, so the last digits may differ.

## AI use and review status

The author chose the problem and the direction of the work. The mathematics, the programs and the manuscript were produced by Claude Opus 5.6 (Anthropic) in Claude Code. A separate session of the same model reviewed the proof, wrote the main energy program, and found a gap in the smoothing argument, which was repaired in the way that session proposed. Section 5 was written later and reviewed by another instance of the same model that had not seen the derivation. It found no error that affects the theorem; after some changes, a further Claude agent (Anthropic) examined the whole paper in a stress test. It reproduced the numerical bounds and found no error that affects the theorems; it pointed out missing reasons, inexact wording and program checks that were printed but not enforced. After corrections, three more Claude agents examined all sections and then the rewritten passages, again without knowing the history. They found no error that affects the theorems, but some false or incomplete justifications, which were corrected. Then Codex (GPT-6.3 Astra Light, OpenAI) tested the anonymous version. It refuted neither theorem and reproduced the energy value with its own numerical integration, and it named gaps in the rounding account and in two proofs. A further Claude agent examined the repairs and found that the rounding bound for products in `energy.cpp` counted too few operations; this was corrected and the program was run again. One more agent confirmed the corrected bound and the new run and asked for some short justifications, which were added and have not been reviewed again. The author has not checked the proof, the programs or the text in detail. The paper has not been peer reviewed. The author takes responsibility for the content.

## Licence

Code (`checks/`, `heuristics/`, scripts): Apache-2.0, see [`LICENSE`](LICENSE). Paper, data and outputs: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
