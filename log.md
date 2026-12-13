# Work Log — PC-90036

## 1. Problem Selection & Prior Submission Check
- Surveyed Physics Commons open problems (`commons_founding.json`, `commons.json`) and checked all existing GitHub issues on `OpenRSI-Foundation/physics-commons`.
- Selected **PC-90036** ("Maximin orientation of four equal-noise L-shaped gravitational-wave detectors", proposal `#726`), status `open`, `verification: "expert"`, with zero existing solution submissions.
- Opened and checked all listed sources (`arXiv:1003.4946`, `arXiv:1008.4997`, `arXiv:gr-qc/0508068`, `arXiv:2408.06032`, `#726`, and `baseline.md`). Confirmed normalization ($D_i = \frac{1}{2}(a_i a_i^{\mathsf{T}} - b_i b_i^{\mathsf{T}})$, unit-Frobenius $(e_+, e_\times)$ basis of $T_n$) and baseline lower bound $1/(2\sqrt{2}) \approx 0.35355339$ (Example 5).

## 2. Exploratory Symmetry & Multi-Start Searches
Tested several candidate discrete symmetry groups on $S^2$ grids before identifying the winning structure:
- **$C_4$ rotational orbit around $z$**: Best $m \approx 0.022354$ (singular values $\approx (0.9998, 0.9998, 0.0255, 0.0147)$); fails because $C_4$ collapses the $|m|=2$ plane to rank 1 (`det(K) ~ 0`).
- **Improper $S_4$ orbit**: Best $m \approx 0.022354$ (same $|m|=2$ degeneracy).
- **Klein $D_2$ (tetrahedral) orbit of a single detector**: Best $m \approx 0.378626$, already beating Example 5 (`0.353553`), with two pairs of nearly equal singular values $(1.0107, 0.8317, 0.3786, 0.3786)$.
- **$O(2)$-isotropic $\alpha = (0, \pi/4, \pi/2, 3\pi/4), \gamma = \pi/4$ family**: Achieved $m \approx 0.252675$ at $z_+ \approx 0.30$ (limited by off-diagonal $|m|=2 \leftrightarrow |m|=1$ cross-coupling).
- **Unconstrained 9-DOF multi-start BFGS (100 starts)**: Top runs all converged onto the same basin around $m \approx 0.4057$–$0.4069$, whose Gram matrix $D D^{\mathsf{T}}$ exhibited exact $C_2$ pairing ($D_2 = C_2 D_1 C_2$, $D_4 = C_2 D_3 C_2$, $C_2 = \operatorname{diag}(1, -1, -1)$).
- **5-DOF $C_2$-symmetric Remez active-set polish**: Polishing against an accumulating active sky set yielded candidate $\mathcal{N}_*$ with $m(\mathcal{N}_*) \approx 0.406952791657$, saturating $s_4(\mathcal{D}_*) \approx 0.406952791657$ with $|\det W_4| \approx 6.50 \times 10^{-18}$.

## 3. Theoretical Derivations
- **Theorem 1**: Proved $m(\mathcal{N}) \le s_4(\mathcal{D})$ for any four linear detectors by applying the intermediate value theorem to $\det(\cos\theta\, K + \sin\theta\, W_4)$.
- **Theorem 2**: Proved $m(\mathcal{N}) \le 1/\sqrt{5}$ for all trace-free linear networks normalized to $\sum \|D_i\|_F^2 = 2$ by decomposing $\mathcal{S}$ in the eigenframe of $\ker\mathcal{D}$ and averaging $\mathcal{D}|_{T_n}$ over the equator orthogonal to the dominant eigenvector. Constructed the $4\times 4$ Hadamard-weighted witness $D_i^{\mathrm{gen}}$ ($\det^2 = 1/4000$) attaining $1/\sqrt{5}$ on the equator.
- **Theorem 3**: Proved no L-shaped network can attain $1/\sqrt{5}$ by showing equality forces $G = \operatorname{diag}(0, 4/5, 4/5, 1/5, 1/5)$, reducing the L-shaped constraint to harmonic equations (1)–(4), and ruling out all partitions of $\{1,2,3,4\}$ via $4\times 4$ Vandermonde nonsingularity.
- **Proposition 5**: Derived the global orientation perturbation Lipschitz modulus via $\|u u^{\mathsf{T}} - \tilde{u}\tilde{u}^{\mathsf{T}}\|_F = \sqrt{2}\sin\alpha$ and Weyl's inequality.

## 4. Rational Lifting & Zero-Float Continuous-$S^2$ Certification
- Converted the $C_2$-symmetric Euler frames to rational Cayley vectors $q^{(1)} = (-44/189, 201/830, -721/750)$ and $q^{(2)} = (-364/893, 271/282, -2396/805)$, giving exact rational arms and tensors $\mathcal{N}_{\mathrm{rat}}$ in `submission/certificate.json`.
- Implemented `verify.py` (Python standard library only, zero floats) using homogeneous polynomials $Q_1$ (degree 4) and $Q_2$ (degree 8) and pure-integer De Casteljau Bernstein subdivision on the 3 antipodal cube faces.
- Ran `python3 -I -B verify.py`:
  - Geometry, rank 4, $\det K \neq 0$, and Theorem 2 Hadamard witness: `PASS`
  - Certified $m(\mathcal{N}_{\mathrm{rat}}) > 406951/1000000 = 0.406951$ across 2,270 total patches (Face 0: 5 + 1149; Face 1: 21 + 1093; Face 2: 1 + 1) in `< 0.5 s` (exact recorded timing in `check_output.txt`).
  - Adversarial controls: `N_rat` rejected at `406952/1000000`; Example 5 certified at `3535/10000` and rejected at `3536/10000`; rank-3 duplicate, rank-4 singular-kernel ($\det K = 0$), and non-orthogonal arm controls all rejected.
- Ran `python3 -I -B independent_check.py` (NumPy + SciPy, `< 10 s`; exact recorded timing in `check_output.txt`):
  - `N_rat` 50k-sky + Nelder-Mead minimum: `0.406951259931`
  - Example 5 check: `0.353553390593 == 1/(2*sqrt(2))`
  - `N_*` check: `0.406952791657`
  - 2,000-network Monte Carlo checks for Theorems 1–2 (`max m/s4 = 0.999969`, `max m = 0.336909`, Hadamard err `6.66e-16`), 30-start BFGS check for Theorem 3 (`min ||R||^2 = 0.212911 > 0.2`), and 200 $SO(3)^4$ perturbations for Proposition 5 (`max |dm|/bound = 0.479555 <= 1`) all passed.
