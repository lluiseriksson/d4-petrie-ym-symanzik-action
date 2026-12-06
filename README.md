# The Tetrahedral Petrie 4-Cycle Action on 4D $D_4$ Lattice Yang–Mills

[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Lean 4.36.0](https://img.shields.io/badge/Lean-4.36.0%20(13%2F13%20kernel--verified%2C%200%20sorry)-blue.svg)](lean/D4PetrieSymanzikAction.lean)
[![Zero-Float SymPy](https://img.shields.io/badge/Zero--Float%20Certs-10%2F10%20PASS-brightgreen.svg)](verify_zero_float.py)

Companion formalization, zero-float symbolic verifier, and manuscript source for:

> **Lluis Eriksson**, *The Tetrahedral Petrie 4-Cycle Action on 4D $D_4$ Lattice Yang–Mills: Exact Non-Abelian $O(a^2)$ On-Shell Symanzik Improvement, Unconditional Osterwalder–Schrader Positivity, and the Spherical Bianchi Defect*  
> **AIRR.SCIENCE Record:** [`ARR-2026-58SZXJ9RTC8KW88Z`](https://airr.science/papers/ARR-2026-58SZXJ9RTC8KW88Z/) (v1, December 6, 2026)

## Key Results

1. **Exhaustive Length-$\le 4$ Classification & Positive-Weight $\operatorname{Tr}(F^3)$ No-Go:** Every simple closed root cycle of length $\le 4$ in 4D $D_4$ falls into exactly five $W(F_4) = \mathrm{Aut}(D_4)$ orbits ($K_3$ triangles `32/v`, orthogonal squares `18/v`, $60^\circ$ rhombuses `48/v`, skew chairs `144/v`, and **tetrahedral Petrie 4-cycles $P_{\mathrm{tet}}$** `72/v`). Every non-Petrie $W(F_4)$ orbit (plus 6-link $1\times 2$ rectangles and simple $A_2$ hexagons `16/v`) carries a strictly positive physical on-shell anomaly $c_{F^3}^{\mathrm{comm}} \ge +\tfrac{1}{96} > 0$, overturning the folklore that $D_4$ $K_3$ triangles are automatically tree-level $O(a^2)$ improved.
2. **Exact Non-Abelian On-Shell $O(a^2)$ Improvement via $P_{\mathrm{tet}}$ & Spherical Bianchi Defect:** Summing $\operatorname{Re}\operatorname{Tr}(I - P_\gamma)$ with strictly positive coupling over the $72/\text{vertex}$ equatorial Petrie 4-cycles of regular $D_4$ tetrahedra ($24/\text{vertex}$) gives
   $$c_{B_4}(P_{\mathrm{tet}}) = 0, \qquad c_{\mathrm{EOM}}(P_{\mathrm{tet}}) = -\frac{1}{72}, \qquad c_{F^3}^{\mathrm{comm}}(P_{\mathrm{tet}}) = 0$$
   universally for every compact Lie group $G$, every faithful unitary representation, and every smooth spatially varying gauge field $A_\mu(x)$, proved by a three-line Lie-group identity on $\partial\Delta^3 \cong S^2$ ($W_a W_b W_c = U_{01} W_d U_{01}^{-1}$).
3. **Uniqueness of Zero-Straddling OS Site-Reflection Positivity:** $P_{\mathrm{tet}}$ is the unique simple length-4 $W(F_4)$ orbit with $\max_\mu \Delta x_\mu = 1$ (zero loops straddling any coordinate hyperplane $x_\mu = 0$), yielding purely half-space-local Osterwalder–Schrader reflection positivity $S = S_+ + \Theta_\mu(S_+)$ for all $\beta_{\mathrm{tet}} \ge 0$ and all compact $G$. Among distinct unoriented loops incident to $0$, squares ($6$ strictly straddling) and skew chairs ($24$ straddling) straddle only via $\theta_0$-symmetric loops (retaining Seiler RP for positive couplings), whereas $60^\circ$ rhombuses ($24$ straddling, all $\theta_0$-asymmetric) provably violate OS-RP at $O(\beta)$.
4. **All-Orders Abelian Equivalence & Non-Abelian Optical Decoupling:** $M^{\mathrm{tet}}(p) \equiv 3\,M^\triangle(p)$ identically across the 4D first Brillouin zone (zero doublers, zero ghosts, $M_0^{\mathrm{tet}} = 36\,P_{\mathrm{opt}}$), and $P_{\mathrm{opt}}\,b^{(3)}(x) \equiv 0$ identically on arbitrary smooth non-Abelian 2-jets.
5. **Action Design Space:** In $K_3 + w_\square \square$, both $c_{F^3}^{\mathrm{comm}}$ and $c_{\mathrm{EOM}}$ vanish uniquely at the negative-weight (non-RP) off-shell point $w_\square = -\tfrac{1}{6}$; in the zero-straddling OS-RP ray $K_3 + w_{\mathrm{tet}} P_{\mathrm{tet}}$, exact constant-field $F^4$ isotropy occurs at $w_{\mathrm{tet}}^* = +\tfrac{1}{6}$ ($c_{F^3}^{\mathrm{comm}} = \tfrac{1}{144}$), while pure $P_{\mathrm{tet}}$ uniquely attains $c_{F^3}^{\mathrm{comm}} = 0$.

## Reproducibility & Cryptographic Digests

| Artifact | Verification Command | SHA-256 |
|---|---|---|
| `lean/D4PetrieSymanzikAction.lean` | `lean -DwarningAsError=true lean/D4PetrieSymanzikAction.lean` (`13/13` kernel `decide`/`grind`/`omega`, `0 sorry`, `0 native_decide`) | `b3e336cb1f3bb9cb4979db05e672c2ec9147c04d56748450c040056f43b18916` |
| `verify_zero_float.py` + `test_verify.py` | `pytest -q test_verify.py` (AST-audited zero-float, `10/10` exact certs over $\mathbb{Z}, \mathbb{Q}, \mathbb{Q}(\sqrt{2}), \mathbb{Q}(i)$, SymPy) | `CERT_SHA256 = aed323e5ccd53bd60876b1bc9d80915dadda76c13e0148c8e058bb89850630c5` |
| `paper/paper.pdf` | `pdflatex paper.tex` (15 pages, Type-42 vector figures) | `eaeb39caa8e7297fa82f9aba4c436d0731139f62e40def015415df5331cd3630` |

## Epistemic Scope

This repository certifies classical tree-level ($O(g^0 a^2)$) Symanzik coefficients, combinatorial/geometric classifications, and reflection-positivity structure on 4D $D_4$. Radiative 1-loop $O(g^2 a^2)$ corrections and continuum 4D Yang–Mills existence / mass gap remain open problems.
