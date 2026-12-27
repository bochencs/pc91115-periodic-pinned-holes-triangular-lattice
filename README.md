# PC-91115: Unconditional Optimality and Uniqueness of the Triangular Lattice for Small Periodic Pinned Holes

Complete self-contained solution to OpenPhysics Commons problem **PC-91115** (*Can any periodic pattern of small pinned holes raise the lowest spin-wave frequency above the triangular lattice?*), without assuming the Gaussian universal-optimality conjecture.

## Main Result

**Theorem (`HOLES.md`; Part I of `paper.pdf`)**: There exists an absolute radius $r_0 > 0$ such that for every $0 < r < r_0$ and every admissible periodic pattern $P$ of density one (with unrestricted period lattice $\Gamma$, cell area $N$, and motif), the lowest Dirichlet eigenvalue $\lambda_P(r)$ satisfies
$$\lambda_P(r) \le \lambda_A(r),$$
with equality **if and only if** $P$ is a translate and rotation of the triangular lattice $A$ of covolume one.

Quantitatively, for the geometric defect $D_0(P, \Gamma)$ defined in `MESH.md` (1),
$$\lambda_P(r)^{-1} - \lambda_A(r)^{-1} \ge \frac{D_0(P, \Gamma)}{8N}.$$

## Proof Structure (100% Self-Contained, Parts I–V of `paper.pdf`)

1. **Resolvent comparison and uniform geometric defect (`HOLES.md`, Part I)**: Uses the same geometric defect $D$ fixed at spectral parameter $\mu = 0$ across all $0 \le \mu < \lambda_A(r)$, proving a positive multiple of $D$ at $\mu = 0$ (treating arbitrary charge shapes on the hole disks) and bounding the $\mu$-derivative loss by $O(D)$ (using a zero-mass correction from the triangular resolvent, with no additive error per defect-free site).
2. **Periodic comparison lemma and flat-mesh rigidity (`MESH.md`, Part II)**: Controls arbitrary periodic configurations with unrestricted period lattices and aspect ratios via Delaunay/Voronoi mesh development and rotation-covariant linear cancellation.
3. **Certified planar logarithmic minorant (`LP.md`, Part III)**: Constructs the explicit positive-definite planar kernel $K$ and minorant $f$ with $\widehat{K}(k) \le 1/(4\pi^2 |k|^2)$ (equal on $a|k|^2 \ge 2^{-10}$) certified by outward-rounded exact integer-interval arithmetic (`scripts/log_lp.py`), without invoking Gaussian universal optimality.
4. **Self-contained supporting framework (`SUPPORTING_MORSE.md`, `SUPPORTING_DEFECTS.md`, Parts IV–V)**: Includes the complete outward-rounded integer-interval operator norm framework (`scripts/norms.py`, `scripts/arith.py`, `scripts/morse.py`) and defect geometry lemmas so the package has zero external repository dependencies.

## Verification

All verification scripts use only the Python 3 standard library (exact outward-rounded integer-interval arithmetic):

```bash
python3 scripts/norms.py
python3 scripts/log_lp.py
```

Observed results (`log_lp.py`): both spatial (`side 0`) and Fourier (`side 1`) certificates pass across 152 refined cells with strictly positive certified normalized lower endpoints (`8.63e-6` and `9.66e-6`), $\gamma \in (0.024, 0.025)$, and tail bounds $< 6.7 \times 10^{-5}$.

## Repository Contents

- `paper.pdf` / `paper/main.tex` — Compiled self-contained manuscript (Parts I–V).
- `HOLES.md`, `MESH.md`, `LP.md` — Main proofs for PC-91115.
- `SUPPORTING_MORSE.md`, `SUPPORTING_DEFECTS.md` — Self-contained supporting framework for the certified minorant and defect decomposition.
- `scripts/log_lp.py`, `scripts/norms.py`, `scripts/morse.py`, `scripts/arith.py` — Pure-Python outward-rounded interval certificate.
- `audit/HOLES_REVIEW.md`, `audit/MESH_REVIEW.md` — Independent step-by-step audits of the spectral comparison, mesh lemma, and minorant certificate.
- `AI_TRAJECTORY.md`, `trace/session_trace.jsonl` — Sanitized derivation and verification trace.
- `CITATION.cff`, `SHA256SUMS` — Citation metadata and SHA-256 manifest.
