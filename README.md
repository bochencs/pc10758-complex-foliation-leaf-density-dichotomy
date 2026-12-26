# PC-010758: Complete Resolution of Ilyashenko's Problem 14 in Dimension $n \ge 3$

This repository resolves **both** parts of OpenPhysics Commons problem **PC-010758** (Ilyashenko's Problem 14, `doi:10.1088/0951-7715/21/7/T01`) in every dimension $n \ge 3$, establishing opposite answers for the two genericity classes:

1. **Entire holomorphic vector fields — Affirmative (residual set):** For every $n \ge 2$ (target $n \ge 3$), in the space of entire holomorphic vector fields on $\mathbb{C}^n$ with the compact-open topology, there is a countable intersection of open dense sets of fields for which **every** regular leaf is dense in $\mathbb{C}^n$ (`PROOF-10758.md`, `paper.pdf` Sections 2–5).
2. **Fixed-degree affine polynomial vector fields — Negative (positive-measure open set):** For every $n \ge 3$ and every degree $d \ge 2$, there is a nonempty Euclidean open set of degree-$d$ leading terms in $n$ variables such that, for **every** choice of lower-degree terms, the resulting polynomial vector field on $\mathbb{C}^n$ has **no** dense regular complex leaf (`POLYNOMIAL-10758.md`, `paper.pdf` Sections 6–7).

## Repository Contents

- `paper.pdf` / `paper.tex` (also `paper/main.pdf` / `paper/main.tex`): Unified manuscript containing complete proofs of both Theorem 1 (entire fields) and Theorem 2 (polynomial fields).
- `PROOF-10758.md`: Standalone proof of the entire-vector-field theorem.
- `POLYNOMIAL-10758.md`: Standalone proof of the fixed-degree polynomial disproof.
- `check_10758.py`: Deterministic, zero-dependency Python verification script checking rational exponent/contraction/holonomy-sign inequalities and high-accuracy Simpson quadrature for the corrected Gaussian tube kernel $(1 + W/h^2)$ ($O(h^2) = o(h^{3/2})$ error vs. $\Theta(h)$ plain error).
- `check_output.txt`: Captured verification output from `python3 -I -B check_10758.py`.
- `AI_TRAJECTORY.md` and `trace/session_trace.jsonl`: Sanitized derivation, primary-source verification, and independent review trace.
- `CITATION.cff` and `SHA256SUMS`: Citation metadata and file checksums.

## Verification

```bash
python3 -I -B check_10758.py
shasum -a 256 -c SHA256SUMS
```
