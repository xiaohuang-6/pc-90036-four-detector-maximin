# Two-Sided Bounds and Certified Rational Improvement for Four Equal-Noise L-Shaped Gravitational-Wave Detectors (PC-90036)

Solution materials for Physics Commons problem **[PC-90036](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90036)** (community proposal [#726](https://github.com/OpenRSI-Foundation/physics-commons/issues/726)).

## Summary of Results

We prove rigorous two-sided bounds on the all-sky worst tensor-polarization singular value
$$m_* = \sup_{\mathcal{N}\text{ four equal-noise L-shaped detectors}} \min_{n \in S^2} \sigma_2\bigl(A_{\mathcal{N}}(n)\bigr)$$
in the problem's normalization ($D_i = \frac{1}{2}(a_i a_i^{\mathsf{T}} - b_i b_i^{\mathsf{T}})$, $\|D_i\|_F^2 = 1/2$, unit-Frobenius $(e_+, e_\times)$ basis of $T_n$):

$$\frac{406951}{1000000} \;=\; 0.406951 \;<\; m(\mathcal{N}_{\mathrm{rat}}) \;\le\; m_* \;<\; \frac{1}{\sqrt{5}} \;\approx\; 0.4472135955.$$

| Result | Value / Statement | Status | Source |
|---|---|---|---|
| Baseline lower bound (Example 5) | $1/(2\sqrt{2}) \approx 0.35355339$ | Reference baseline | `#726` / `baseline.md` |
| **Certified rational lower bound (Theorem 4)** | **$406951/1000000 = 0.406951$** ($+15.10\%$ over baseline) | **Zero-float integer Bernstein proof on $S^2$** | `./verify.py`, `./submission/certificate.json` |
| Continuous $C_2$-symmetric candidate $\mathcal{N}_*$ | $m(\mathcal{N}_*) \approx 0.40695279$ ($m = s_4(\mathcal{D}_*)$, $\det W_4 = 0$) | Numerical guidance (non-certified) | `./submission/certificate.json` |
| **Universal rank-4 SVD bound (Theorem 1)** | $m(\mathcal{N}) \le s_4(\mathcal{D})$ | **Exact proof** | `./proof.md` §2 |
| **General trace-free upper bound (Theorem 2)** | $m(\mathcal{N}) \le 1/\sqrt{5}$ (sharp in $\mathcal{S}^4$ via Hadamard witness) | **Exact proof** | `./proof.md` §3, `./verify.py` |
| **L-shaped impossibility at $1/\sqrt{5}$ (Theorem 3)** | $m_* < 1/\sqrt{5}$ via $4\times 4$ Vandermonde obstruction | **Exact proof** | `./proof.md` §4 |
| **Perturbation stability modulus (Proposition 5)** | $\lvert m(\mathcal{N}) - m(\tilde{\mathcal{N}}) \rvert \le \frac{1}{\sqrt{2}}\bigl(\sum_{i=1}^4 (\sin\alpha_i + \sin\beta_i)^2\bigr)^{1/2}$ | **Exact proof** | `./proof.md` §6 |

The exact global maximum $m_*$ inside the open bracket $(0.406951,\, 0.4472136)$ and global uniqueness of the maximizer remain open.

## Method Overview

1. **Exact $C_2$-symmetric rational construction ($\mathcal{N}_{\mathrm{rat}}$).** Using the rational Cayley transform $R(q) \in SO(3, \mathbb{Q})$ with $q^{(1)} = (-44/189, 201/830, -721/750)$, $q^{(2)} = (-364/893, 271/282, -2396/805)$, and $C_2 = \operatorname{diag}(1, -1, -1)$, we obtain four exact rational L-shaped detectors satisfying $\|a_i\|^2 = \|b_i\|^2 = 1$, $a_i \cdot b_i = 0$, $\operatorname{rank}\mathcal{D} = 4$, and $\det K \neq 0$.
2. **Zero-float continuous $S^2$ certification.** Eliminating the $T_n$ basis choice gives the basis-free $4\times 4$ Gram matrix $M_{ij}(n) = \operatorname{tr}(D_i P_n D_j P_n) - \frac{1}{2}(n^{\mathsf{T}} D_i n)(n^{\mathsf{T}} D_j n)$. Homogenizing by $r = \|x\|_2$ produces exact rational polynomials $Q_1(x)$ (degree 4) and $Q_2(x)$ (degree 8) that are strictly positive on $\mathbb{R}^3 \setminus \{0\}$ iff $\sigma_2(A(n)) > c$ everywhere on $S^2$. Restricting to the three cube faces $(1, u, v)$, $(u, 1, v)$, $(u, v, 1)$ over $[-1, 1]^2$, clearing denominators to integers, and running pure-integer De Casteljau subdivision in the tensor-product Bernstein basis certifies $c = 406951/1000000$ (2,270 patches in ~0.34 s with zero floating-point operations).
3. **Analytical upper bound and L-shaped obstruction.** Aligning $\mathcal{S}$ with the eigenframe of $\ker\mathcal{D}$ and averaging $\mathcal{D}|_{T_n}$ along the equator orthogonal to the dominant eigenvector proves $m(\mathcal{N}) \le 1/\sqrt{5}$ for all trace-free linear networks with $\sum \|D_i\|_F^2 = 2$. A $4\times 4$ Vandermonde analysis of the complex harmonic equations forced by equality excludes all L-shaped detectors from attaining $1/\sqrt{5}$.

## Repository Contents

- `submission/certificate.json`: Exact rational Cayley vectors, rational arm coordinates $a_i, b_i, c_i$ and detector tensors $D_i$ for $\mathcal{N}_{\mathrm{rat}}$, certified bounds, and numerical candidate $\mathcal{N}_*$.
- `verify.py`: Standard-library-only zero-float verifier (`fractions.Fraction` + integer Bernstein subdivision) checking geometry, the Theorem 2 Hadamard witness, the continuous $S^2$ bound $406951/1000000$, and 6 adversarial negative/regression controls.
- `independent_check.py`: Independent NumPy/SciPy SVD sky cross-check and Monte Carlo suite validating $\mathcal{N}_{\mathrm{rat}}$, Example 5, $\mathcal{N}_*$, Theorems 1–3, and Proposition 5.
- `check_output.txt`: Recorded output of running `verify.py` and `independent_check.py`.
- `proof.md`: Complete proofs of Theorems 1–4 and Proposition 5.
- `log.md`: Chronological research and verification log.
- `trace/`: Redacted trajectory (`trace/trace.jsonl` and `trace/README.md`).
- `LICENSE`: Apache-2.0 (code) and CC BY 4.0 (text/data).

## Reproduction

```bash
python3 -I -B verify.py
python3 -I -B independent_check.py
```

`verify.py` requires only Python 3 (standard library, `< 0.5 s`). `independent_check.py` requires Python 3 with `numpy` and `scipy` (`< 10 s`).

## Sources Used

- L. Boyle, *Perfect porcupines: ideal networks for low frequency gravitational wave astronomy*, arXiv:1003.4946 (2010), https://arxiv.org/abs/1003.4946
- L. Boyle, *The general theory of porcupines, perfect and imperfect*, arXiv:1008.4997 (2010), https://arxiv.org/abs/1008.4997
- S. Klimenko, S. Mohanty, M. Rakhmanov, and G. Mitselmakher, *Constraint likelihood analysis for a network of gravitational wave detectors*, Phys. Rev. D 72, 122002 (2005), https://arxiv.org/abs/gr-qc/0508068
- M. Ebersold, T. Regimbau, and N. Christensen, *Next-generation global gravitational-wave detector network: Impact of detector orientation on compact binary coalescence and stochastic gravitational-wave background searches*, Phys. Rev. D 110, 122006 (2024), https://doi.org/10.1103/PhysRevD.110.122006, https://arxiv.org/abs/2408.06032
- J. Hollenbeck, Physics Commons problem proposal #726 (PC-90036), https://openrsi.foundation/openrsi-physics/#commons/p/PC-90036 and https://github.com/OpenRSI-Foundation/physics-commons/issues/726
- J. Hollenbeck, *Polarization blindness of gravitational-wave detector networks* (`baseline.md`), https://github.com/JHollenb/physics-commons-results/blob/1462568179c5682c4b8948a7dc4ce9d1e24b0501/wave-three/observation/four-detector-maximin/baseline.md
