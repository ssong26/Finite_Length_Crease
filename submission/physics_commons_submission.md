# Title

[PC-91087] Solution: A_3 > 0.1816, and A_3 > A_2 if near-critical planar creases have small strain far away

### Problem

PC-91087, Can three-dimensional surface folding lower the energy before any straight crease can? (https://openrsi.foundation/openrsi-physics/commons/p/PC-091087/)

### Which open part does this address?

Equality or strict gap: a strict gap is proved under one condition on planar creases, and a new lower bound for A_3 is proved without conditions. The unconditional question stays open.

### Earlier submissions this builds on

- #7718 (Siyuan Song, PC-90136): 0.6474 < lambda_c <= 0.76, hence A_3 >= A_2 > 0.1756. We raise the lower bound for A_3 to 0.1816 with a genuinely three-dimensional map.
- #13021 (Yue Ma, PC-91087): a gain over the planar constant needs a definite share of the second tangential displacement. Not used in the proof. In our map this share is about 0.21.
- #15606 (Zequn Xie, PC-91087): A_3 <= 0.81, and the quotient is at most 0.1756 if the displacement gradient is at most 0.112 everywhere. Not used in the proof. Our result is a bound from the other side; our map has large gradients.

### Result

(1) A_3 > 0.1816 (computer-assisted) in the class of the problem (smooth, injective up to the free surface, det = 1, compact support), so the half-space is unstable for every equibiaxial stretch lambda <= 0.7525. Consequently lambda_c <= 0.6527 would imply A_3 > A_2. The proved upper bound for lambda_c is 0.76, so this alone does not prove A_3 > A_2. (2) If A_2 is approached by planar creases of unit size whose strain tends to zero at large distances (in the reference and in the deformed position) uniformly along the sequence, then A_3 > A_2. This condition is not proved; existence of a critical crease and a decay rate are not assumed.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/ssong26/Finite_Length_Crease/tree/v1.0.0 (submission/, paper, data, programs, outputs/, log.md, README.md)

### AI trajectory

Not included. log.md lists the steps, including the failed ones.

### Sources used

- S. Song, Rigorous two-sided bounds on the critical strain for creasing of a neo-Hookean half-plane, https://doi.org/10.5281/zenodo.25632411
- X. Zhang, Z. Cui, Can a three-dimensional crease beat a straight fold?, https://github.com/DelicateNorman/fold-dimension (commit 3883da9)
- Y. Ma, materials of submission #13021
- Y. Ma, materials of submission #13055, https://github.com/yuema137/physics-commons-tasks/tree/3da25f25f55904e34481d0db2f1b0fb5540dbb82/results/pc-090136-crease-tail
- Z. Xie, submission #15606 and its proof, https://github.com/zqxie77/physics-commons/tree/83e5eb1a7a8f63c06d91d390d3e5b867fea788e6/solutions/zqxie77/PC-91087
- L. Chen, S. Yang, https://arxiv.org/abs/2612.29996 (abstract only)

### Tools used

Claude Opus 5.6 (Claude Code): test map, both proofs, programs, literature search, manuscript; a separate session of the same model: review, main energy program, repair of the smoothing step. Python (numpy, scipy, mpmath, python-flint), C++.
By hand: the author chose the problem and the direction of the work. The author has not checked the proof, the programs or the text in detail.

### AI models and settings (optional)

Claude Opus 5.6

### Harness (optional)

Claude Code

### Contributors

Siyuan Song | Independent researcher | https://github.com/ssong26 | ssong26 | solver

### Notes

- The energy bound relies on double-precision interval-type arithmetic in a C++ program that is not formally verified. A second program proves only A_3 > 0.18.
- The construction, the injectivity and the smooth approximation are proved on paper, with three finite checks in rational arithmetic. There is no Lean proof.
- Result (2) is conditional. The condition excludes planar maximizing sequences with strains of order one at arbitrarily large distances, for example in thin shear bands. We could not exclude them. The proof of (2) was reviewed by another instance of the same AI model, and the whole paper was examined by further Claude agents that had only an anonymous version; they found no error that affects the theorems. Codex (GPT-6.3 Astra Light, OpenAI) tested the anonymous version and refuted neither theorem. A rounding bound in the main program was too small; it was corrected and the program still proves the claim. The corrections made afterwards have not been reviewed again.
- Of the preprint by Chen and Yang only the abstract was read.
- The manuscript has not been peer reviewed.

### Confirmation

- [ ] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
