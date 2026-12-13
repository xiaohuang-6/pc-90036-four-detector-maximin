# Two-Sided Bounds and Certified Rational Improvement for Four Equal-Noise L-Shaped Gravitational-Wave Detectors (PC-90036)

## 1. Setup, Normalization, and Symmetry Quotient

Let $\mathcal{S} = \{H \in \mathbb{R}^{3\times 3} : H = H^{\mathsf{T}},\ \operatorname{tr} H = 0\}$ denote the five-dimensional Euclidean space of real symmetric trace-free $3\times 3$ matrices equipped with the Frobenius inner product $\langle A, B \rangle = \operatorname{tr}(AB)$ and norm $\|A\|_F = \sqrt{\operatorname{tr}(A^2)}$.

An ideal, long-wavelength, $90^\circ$ Michelson interferometer $i \in \{1,2,3,4\}$ with orthogonal unit arm vectors $a_i, b_i \in S^2$ ($a_i \cdot b_i = 0$) has normalized detector tensor
$$
D_i = \frac{1}{2}\bigl(a_i a_i^{\mathsf{T}} - b_i b_i^{\mathsf{T}}\bigr) \in \mathcal{S}.
$$
Directly from $a_i \cdot b_i = 0$ and $\|a_i\|_2 = \|b_i\|_2 = 1$, every L-shaped detector tensor has eigenvalues $(1/2, 0, -1/2)$, so
$$
\operatorname{tr}(D_i) = 0, \qquad \det(D_i) = 0, \qquad \|D_i\|_F^2 = \frac{1}{2}.
$$
Let $\mathcal{D} : \mathcal{S} \to \mathbb{R}^4$ be the network response map $\mathcal{D}(H) = (\langle D_1, H \rangle, \dots, \langle D_4, H \rangle)^{\mathsf{T}}$, so that $\|\mathcal{D}\|_F^2 = \sum_{i=1}^4 \|D_i\|_F^2 = 2$.

For a unit propagation direction $n \in S^2$, the transverse trace-free strain subspace is
$$
T_n = \{H \in \mathcal{S} : Hn = 0\}, \qquad \dim T_n = 2.
$$
Given any right-handed orthonormal frame $(u, v, n)$ on $\mathbb{R}^3$, the unit-Frobenius plus/cross basis of $T_n$ is
$$
e_+ = \frac{1}{\sqrt{2}}\bigl(u u^{\mathsf{T}} - v v^{\mathsf{T}}\bigr), \qquad
e_\times = \frac{1}{\sqrt{2}}\bigl(u v^{\mathsf{T}} + v u^{\mathsf{T}}\bigr),
$$
satisfying $\langle e_+, e_+ \rangle = \langle e_\times, e_\times \rangle = 1$ and $\langle e_+, e_\times \rangle = 0$. (Standard antenna pattern functions $F_{+,\times}$ use tensors of Frobenius norm $\sqrt{2}$ and therefore equal $\sqrt{2}\,\langle D_i, e_{+,\times}\rangle$.) In this unit-Frobenius basis, the $4\times 2$ response matrix $A_{\mathcal{N}}(n)$ has $i$-th row $(\langle D_i, e_+ \rangle, \langle D_i, e_\times \rangle)$ and represents the restriction $\mathcal{D}|_{T_n}$, so its smaller singular value $\sigma_2(A_{\mathcal{N}}(n))$ is independent of the choice of orthonormal basis of $T_n$:
$$
\sigma_2\bigl(A_{\mathcal{N}}(n)\bigr) = \min_{\substack{H \in T_n \\ \|H\|_F = 1}} \|\mathcal{D}(H)\|_2.
$$
The all-sky worst polarization sensitivity is
$$
m(\mathcal{N}) = \min_{n \in S^2} \sigma_2\bigl(A_{\mathcal{N}}(n)\bigr), \qquad
m_* = \sup_{\mathcal{N}\ \text{four L-shaped detectors}} m(\mathcal{N}).
$$

**Symmetry quotient.** The objective $m(\mathcal{N})$ is invariant under:
1. **Detector permutation** ($S_4$), which permutes rows of $A_{\mathcal{N}}(n)$;
2. **Arm sign flips** $a_i \mapsto \pm a_i$, $b_i \mapsto \pm b_i$ (which leave $D_i$ unchanged) and **arm exchange** $(a_i, b_i) \mapsto (b_i, a_i)$ (which sends $D_i \mapsto -D_i$);
3. **Global orthogonal transformations** $Q \in O(3)$ acting simultaneously by $(a_i, b_i) \mapsto (Qa_i, Qb_i)$, since $D_i \mapsto Q D_i Q^{\mathsf{T}}$ preserves Frobenius inner products and maps $T_n$ isometrically onto $T_{Qn}$ (in particular, global inversion $-I_3 \in O(3) \setminus SO(3)$ fixes every $D_i$, so $O(3)$ and $SO(3)$ orbits coincide).

Because $(SO(3))^4$ is compact and $m(\mathcal{N})$ is continuous (by Proposition 5 below), the supremum $m_*$ is attained on $(SO(3))^4$.

---

## 2. Theorem 1 — Universal Rank-4 Singular-Value Bound

**Theorem 1.** *Let $\mathcal{D} : \mathcal{S} \to \mathbb{R}^4$ be any four-detector linear response map with singular values $s_1 \ge s_2 \ge s_3 \ge s_4 \ge 0 = s_5$ and corresponding orthonormal right singular vectors $W_1, W_2, W_3, W_4, K \in \mathcal{S}$ ($\mathcal{D}(K) = 0$). Then*
$$
m(\mathcal{N}) \;\le\; \min_{\substack{\theta \in [0,\pi) \\ \det(\cos\theta\, K + \sin\theta\, W_4) = 0}} |\sin\theta|\, s_4(\mathcal{D}) \;\le\; s_4(\mathcal{D}).
$$
*In particular, $m(\mathcal{N}) = s_4(\mathcal{D})$ can hold only if $\det W_4 = 0$ and the binary cubic $(x, y) \mapsto \det(x K + y W_4)$ has no real projective zero with $x \neq 0$.*

*Proof.* By Theorem A of Hollenbeck's baseline (`baseline.md`), if $\operatorname{rank}\mathcal{D} \le 3$ then $s_4(\mathcal{D}) = 0$ and $m(\mathcal{N}) = 0$, so the inequality holds trivially. Assume $\operatorname{rank}\mathcal{D} = 4$. On the two-dimensional subspace $\operatorname{span}(K, W_4) \subset \mathcal{S}$, consider the unit-norm pencil $H_\theta = \cos\theta\, K + \sin\theta\, W_4$ and $f(\theta) = \det H_\theta$. Because $H_\theta$ is $3\times 3$,
$$
f(\theta + \pi) = \det(-H_\theta) = -\det H_\theta = -f(\theta).
$$
By continuity and the intermediate value theorem, there exists at least one $\theta^* \in [0, \pi)$ with $\det H_{\theta^*} = 0$. Since $H_{\theta^*} \in \mathcal{S}$ has $\|H_{\theta^*}\|_F = 1$ and $\det H_{\theta^*} = 0$, its eigenvalues are $(-1/\sqrt{2}, 0, 1/\sqrt{2})$ and it has a unit null vector $n^* \in S^2$ with $H_{\theta^*} n^* = 0$, so $H_{\theta^*} \in T_{n^*}$. Because $\mathcal{D}(K) = 0$ and $\|\mathcal{D}(W_4)\|_2 = s_4(\mathcal{D})$,
$$
m(\mathcal{N}) \;\le\; \sigma_2\bigl(A_{\mathcal{N}}(n^*)\bigr) \;\le\; \|\mathcal{D}(H_{\theta^*})\|_2 \;=\; |\sin\theta^*|\, \|\mathcal{D}(W_4)\|_2 \;=\; |\sin\theta^*|\, s_4(\mathcal{D}) \;\le\; s_4(\mathcal{D}).
$$
Minimizing over all projective zeros $\theta^*$ of $f(\theta) = 0$ in $[0, \pi)$ gives the stated bound. Equality $m(\mathcal{N}) = s_4(\mathcal{D})$ requires $|\sin\theta^*| = 1$ for every zero $\theta^* \in [0, \pi)$, hence $\theta^* = \pi/2$, which means $\det W_4 = f(\pi/2) = 0$ and no root has $\cos\theta^* \neq 0$. $\square$

---

## 3. Theorem 2 — Sharp General Four-Detector Bound $m(\mathcal{N}) \le 1/\sqrt{5}$

**Theorem 2.** *For any four trace-free linear detectors $D_1, \dots, D_4 \in \mathcal{S}$ normalized so that $\sum_{i=1}^4 \|D_i\|_F^2 = 2$ (which holds for every four equal-noise L-shaped interferometers),*
$$
m(\mathcal{N}) \;\le\; \frac{1}{\sqrt{5}} \;\approx\; 0.4472135955.
$$
*Equality is attained in $\mathcal{S}^4$ by the Hadamard-weighted trace-free tensors*
$$
D_i^{\mathrm{gen}} = \frac{1}{2}\left(H_{i1}\frac{2}{\sqrt{5}}\, U_{2c} + H_{i2}\frac{2}{\sqrt{5}}\, U_{2s} + H_{i3}\frac{1}{\sqrt{5}}\, U_{1c} + H_{i4}\frac{1}{\sqrt{5}}\, U_{1s}\right), \qquad
H = \begin{pmatrix} 1 & 1 & 1 & 1 \\ 1 & -1 & 1 & -1 \\ 1 & 1 & -1 & -1 \\ 1 & -1 & -1 & 1 \end{pmatrix},
$$
*for which $\det(D_i^{\mathrm{gen}}) = \frac{1}{20\sqrt{10}} \neq 0$ (hence none of the four tensors is L-shaped).*

*Proof.* If $\operatorname{rank}\mathcal{D} \le 3$ or $\det K = 0$ for the unit kernel generator $K \in \ker\mathcal{D}$, then $m(\mathcal{N}) = 0 < 1/\sqrt{5}$. Assume $\operatorname{rank}\mathcal{D} = 4$ and $\det K \neq 0$. Replacing $K$ by $-K$ if needed so that $\det K > 0$, the eigenvalues of $K$ satisfy
$$
k_1 < 0 < k_2 \le k_3, \qquad k_1 + k_2 + k_3 = 0, \qquad k_1^2 + k_2^2 + k_3^2 = 1.
$$
Fix an orthonormal eigenbasis $(e_1, e_2, e_3)$ of $K$ corresponding to $(k_1, k_2, k_3)$. Because $k_2, k_3 > 0$ and $k_2^2 + k_3^2 = 1 - k_1^2$ while $k_1^2 = (k_2 + k_3)^2 = k_2^2 + k_3^2 + 2 k_2 k_3 \in (k_2^2 + k_3^2,\, 2(k_2^2 + k_3^2)]$, we obtain
$$
\frac{1}{2} < k_1^2 \le \frac{2}{3}.
$$
Define the orthonormal basis of $\mathcal{S}$ adapted to $(e_1, e_2, e_3)$:
$$
\begin{aligned}
U_0 &= \frac{1}{\sqrt{6}}\bigl(e_2 e_2^{\mathsf{T}} + e_3 e_3^{\mathsf{T}} - 2 e_1 e_1^{\mathsf{T}}\bigr), &
U_{2c} &= \frac{1}{\sqrt{2}}\bigl(e_2 e_2^{\mathsf{T}} - e_3 e_3^{\mathsf{T}}\bigr), \\
U_{2s} &= \frac{1}{\sqrt{2}}\bigl(e_2 e_3^{\mathsf{T}} + e_3 e_2^{\mathsf{T}}\bigr), &
U_{12} &= \frac{1}{\sqrt{2}}\bigl(e_1 e_2^{\mathsf{T}} + e_2 e_1^{\mathsf{T}}\bigr), &
U_{13} &= \frac{1}{\sqrt{2}}\bigl(e_1 e_3^{\mathsf{T}} + e_3 e_1^{\mathsf{T}}\bigr).
\end{aligned}
$$
In this basis,
$$
K = \alpha U_0 + \beta U_{2c}, \qquad \alpha = -\sqrt{\frac{3}{2}}\, k_1 \in \left(\frac{\sqrt{3}}{2},\, 1\right], \qquad \beta = \frac{k_2 - k_3}{\sqrt{2}} \in \left(-\frac{1}{2},\, 0\right],
$$
with $\alpha^2 + \beta^2 = 1$ (notice $|\beta| = 1/2$ would force $k_2 = 0$, contradicting $\det K \neq 0$). Let $V_\perp = \beta U_0 - \alpha U_{2c}$, so $(K, V_\perp, U_{2s}, U_{12}, U_{13})$ is an orthonormal basis of $\mathcal{S}$. Since $\mathcal{D}(K) = 0$,
$$
2 = \|\mathcal{D}\|_F^2 = \|\mathcal{D}(V_\perp)\|_2^2 + \|\mathcal{D}(U_{2s})\|_2^2 + \|\mathcal{D}(U_{12})\|_2^2 + \|\mathcal{D}(U_{13})\|_2^2.
$$

Write $m = m(\mathcal{N})$. Evaluate $\mathcal{D}$ along the great circle $n(\phi) = \cos\phi\, e_2 + \sin\phi\, e_3$ ($\phi \in [0, 2\pi)$) with tangent vector $u(\phi) = -\sin\phi\, e_2 + \cos\phi\, e_3$. The two orthonormal basis elements of $T_{n(\phi)}$ are
$$
\begin{aligned}
E_\times(\phi) &= \frac{1}{\sqrt{2}}\bigl(e_1 u(\phi)^{\mathsf{T}} + u(\phi) e_1^{\mathsf{T}}\bigr) = -\sin\phi\, U_{12} + \cos\phi\, U_{13}, \\
E_+(\phi) &= \frac{1}{\sqrt{2}}\bigl(u(\phi) u(\phi)^{\mathsf{T}} - e_1 e_1^{\mathsf{T}}\bigr) = \frac{\sqrt{3}}{2} U_0 - \frac{\cos 2\phi}{2} U_{2c} - \frac{\sin 2\phi}{2} U_{2s}.
\end{aligned}
$$

1. **Cross-mode sum rule.** For every $\phi$, $\|\mathcal{D}(E_\times(\phi))\|_2^2 \ge m^2$. Integrating over $\phi \in [0, 2\pi)$ gives
   $$
   \frac{1}{2}\Bigl(\|\mathcal{D}(U_{12})\|_2^2 + \|\mathcal{D}(U_{13})\|_2^2\Bigr) = \frac{1}{2\pi}\int_0^{2\pi} \|\mathcal{D}(E_\times(\phi))\|_2^2\, d\phi \;\ge\; m^2,
   $$
   hence
   $$
   \|\mathcal{D}(U_{12})\|_2^2 + \|\mathcal{D}(U_{13})\|_2^2 \;\ge\; 2 m^2.
   $$

2. **Plus-mode bounds.** Expanding $U_0 = \alpha K + \beta V_\perp$ and $U_{2c} = \beta K - \alpha V_\perp$ and using $\mathcal{D}(K) = 0$ gives
   $$
   \mathcal{D}\bigl(E_+(\phi)\bigr) = \frac{\sqrt{3}\beta + \alpha\cos 2\phi}{2}\,\mathcal{D}(V_\perp) - \frac{\sin 2\phi}{2}\,\mathcal{D}(U_{2s}).
   $$
   - Setting $\phi = 0$ ($\cos 2\phi = 1$, $\sin 2\phi = 0$, with $\beta \le 0$) gives
     $$
     m^2 \;\le\; \|\mathcal{D}(E_+(0))\|_2^2 = \frac{(\alpha - \sqrt{3}|\beta|)^2}{4}\,\|\mathcal{D}(V_\perp)\|_2^2.
     $$
     Since $\alpha > \sqrt{3}/2$ and $|\beta| < 1/2$, we have $\alpha - \sqrt{3}|\beta| > 0$, so
     $$
     \|\mathcal{D}(V_\perp)\|_2^2 \;\ge\; \frac{4 m^2}{(\alpha - \sqrt{3}|\beta|)^2}.
     $$
   - Averaging $\phi = \pi/4$ and $\phi = 3\pi/4$ ($\cos 2\phi = 0$, $\sin 2\phi = \pm 1$) cancels the cross-term and yields
     $$
     m^2 \;\le\; \frac{1}{2}\Bigl(\|\mathcal{D}(E_+(\pi/4))\|_2^2 + \|\mathcal{D}(E_+(3\pi/4))\|_2^2\Bigr) = \frac{3\beta^2}{4}\|\mathcal{D}(V_\perp)\|_2^2 + \frac{1}{4}\|\mathcal{D}(U_{2s})\|_2^2,
     $$
     or $\|\mathcal{D}(U_{2s})\|_2^2 \ge 4m^2 - 3\beta^2 \|\mathcal{D}(V_\perp)\|_2^2$.
   - Since $1 - 3\beta^2 > 1 - 3/4 = 1/4 > 0$, we obtain
     $$
     \|\mathcal{D}(V_\perp)\|_2^2 + \|\mathcal{D}(U_{2s})\|_2^2 \;\ge\; 4 m^2 + (1 - 3\beta^2)\|\mathcal{D}(V_\perp)\|_2^2 \;\ge\; 4\left(1 + \frac{1 - 3\beta^2}{(\alpha - \sqrt{3}|\beta|)^2}\right)m^2.
     $$
     Using $\alpha^2 + \beta^2 = 1$, $\alpha > \sqrt{3}/2$, and $|\beta| < 1/2$,
     $$
     (1 - 3\beta^2) - (\alpha - \sqrt{3}|\beta|)^2 = (1 - 3\beta^2) - (1 - \beta^2 - 2\sqrt{3}\alpha|\beta| + 3\beta^2) = 2|\beta|\left(\sqrt{3}\alpha - \frac{5}{2}|\beta|\right) \;\ge\; 2|\beta|\left(\frac{3}{2} - \frac{5}{4}\right) = \frac{|\beta|}{2} \;\ge\; 0,
     $$
     with equality if and only if $\beta = 0$. Therefore
     $$
     \|\mathcal{D}(V_\perp)\|_2^2 + \|\mathcal{D}(U_{2s})\|_2^2 \;\ge\; 8 m^2.
     $$

3. **Conclusion.** Summing the bounds on the two subspaces gives
   $$
   2 = \|\mathcal{D}\|_F^2 \;\ge\; (8 + 2)m^2 = 10 m^2 \quad\Longrightarrow\quad m(\mathcal{N}) \le \frac{1}{\sqrt{5}}.
   $$

4. **Sharpness in $\mathcal{S}^4$.** Taking $(U_0, U_{2c}, U_{2s}, U_{1c}, U_{1s})$ along $(e_1, e_2, e_3)$ and defining $D_i^{\mathrm{gen}}$ via the $4\times 4$ orthogonal Hadamard matrix $H$ ($H^{\mathsf{T}} H = 4 I_4$), every $D_i^{\mathrm{gen}}$ has $\operatorname{tr}(D_i^{\mathrm{gen}}) = 0$, $\|D_i^{\mathrm{gen}}\|_F^2 = \frac{1}{4}\bigl(\frac{4}{5}+\frac{4}{5}+\frac{1}{5}+\frac{1}{5}\bigr) = \frac{1}{2}$, and $\det(D_i^{\mathrm{gen}}) = \frac{1}{20\sqrt{10}} \neq 0$. Moreover,
   $$
   (\mathcal{D}^{\mathrm{gen}})^{\mathsf{T}} \mathcal{D}^{\mathrm{gen}} = \operatorname{diag}\!\left(0,\, \frac{4}{5},\, \frac{4}{5},\, \frac{1}{5},\, \frac{1}{5}\right).
   $$
   For any unit direction $n = (\sin\theta\cos\phi, \sin\theta\sin\phi, \cos\theta) \in S^2$, decomposing $T_n$ into $e_\times = \frac{1}{\sqrt{2}}(\hat\theta \hat\phi^{\mathsf{T}} + \hat\phi \hat\theta^{\mathsf{T}})$ and $e_+ = \frac{1}{\sqrt{2}}(\hat\theta \hat\theta^{\mathsf{T}} - \hat\phi \hat\phi^{\mathsf{T}})$ yields a diagonal $2\times 2$ restriction:
   $$
   \langle e_+, G e_+ \rangle = \frac{4}{5}\left(\frac{1+\cos^2\theta}{2}\right)^2 + \frac{1}{5}\sin^2\theta\cos^2\theta = \frac{1 + 3\cos^2\theta}{5}, \qquad
   \langle e_\times, G e_\times \rangle = \frac{4}{5}\cos^2\theta + \frac{1}{5}\sin^2\theta = \frac{1 + 3\cos^2\theta}{5},
   $$
   and $\langle e_+, G e_\times \rangle = 0$ by azimuthal isotropy. Hence $\sigma_1(A(n)) = \sigma_2(A(n)) = \sqrt{\frac{1 + 3 n_3^2}{5}} \ge \frac{1}{\sqrt{5}}$, attaining $m = 1/\sqrt{5}$ along the equator $n_3 = 0$. $\square$

---

## 4. Theorem 3 — Strict L-Shaped Vandermonde Obstruction ($m_* < 1/\sqrt{5}$)

**Theorem 3.** *No network of four equal-noise L-shaped detectors attains $m(\mathcal{N}) = 1/\sqrt{5}$. Consequently,*
$$
m_* \;<\; \frac{1}{\sqrt{5}}.
$$

*Proof.* Suppose for contradiction that four L-shaped detectors $D_1, \dots, D_4$ satisfy $m(\mathcal{N}) = 1/\sqrt{5}$. Tracing equality through the proof of Theorem 2 forces:
- $\beta = 0$ (so in the orthonormal eigenframe of $K$, renaming axes so the distinguished axis is $e_3$, we have $K = \pm U_0^{(3)} = \pm \frac{1}{\sqrt{6}}\operatorname{diag}(1,1,-2)$ and $V_\perp = \mp U_{2c}^{(3)}$);
- All inequalities in Steps 1 and 2 of Theorem 2 hold with equality, so $G = \mathcal{D}^{\mathsf{T}}\mathcal{D}$ satisfies
  $$
  P_{|m|=2}\, G\, P_{|m|=2} = \frac{4}{5} I_2, \qquad P_{|m|=1}\, G\, P_{|m|=1} = \frac{1}{5} I_2,
  $$
  where $P_{|m|=2}$ projects onto $\operatorname{span}(U_{2c}^{(3)}, U_{2s}^{(3)})$ and $P_{|m|=1}$ projects onto $\operatorname{span}(U_{1c}^{(3)}, U_{1s}^{(3)})$.
- Along the equator $n(\phi) = (\cos\phi, \sin\phi, 0)$ (so $u(\phi) = (-\sin\phi, \cos\phi, 0)$ and $v = e_3$), the $2\times 2$ Gram matrix $A(n(\phi))^{\mathsf{T}} A(n(\phi))$ has diagonal entries equal to $1/5$ and off-diagonal entry
  $$
  M_{+\times}(\phi) = \langle E_+(\phi), G E_\times(\phi) \rangle = -\frac{1}{2}\Bigl(\cos 2\phi\,\langle U_{2c}^{(3)}, G(-\sin\phi\, U_{1c}^{(3)} + \cos\phi\, U_{1s}^{(3)})\rangle + \sin 2\phi\,\langle U_{2s}^{(3)}, G(-\sin\phi\, U_{1c}^{(3)} + \cos\phi\, U_{1s}^{(3)})\rangle\Bigr).
  $$
  Because the smaller eigenvalue of $\begin{pmatrix} 1/5 & M_{+\times}(\phi) \\ M_{+\times}(\phi) & 1/5 \end{pmatrix}$ is $\frac{1}{5} - |M_{+\times}(\phi)| \ge m^2 = \frac{1}{5}$, we must have $M_{+\times}(\phi) \equiv 0$ for all $\phi$. Expanding $M_{+\times}(\phi)$ into the four linearly independent Fourier harmonics $\{\cos\phi, \sin\phi, \cos 3\phi, \sin 3\phi\}$ shows that all four entries of the cross-block $P_{|m|=2}\, G\, P_{|m|=1}$ vanish identically! Hence
  $$
  G = \mathcal{D}^{\mathsf{T}}\mathcal{D} = \operatorname{diag}\!\left(0,\, \frac{4}{5},\, \frac{4}{5},\, \frac{1}{5},\, \frac{1}{5}\right)
  $$
  in the basis $(U_0^{(3)}, U_{2c}^{(3)}, U_{2s}^{(3)}, U_{1c}^{(3)}, U_{1s}^{(3)})$.

Now write each L-shaped detector frame in $ZXZ$ or $ZYZ$ Euler angles $R_j = R_z(\alpha_j) R_y(\beta_j) R_z(\gamma_j)$ ($j=1,2,3,4$). Direct computation of $D_j = \frac{1}{2}(a_j a_j^{\mathsf{T}} - b_j b_j^{\mathsf{T}})$ gives
$$
\langle D_j, U_0^{(3)} \rangle = \frac{\sqrt{6}}{4}\bigl(2\sin^2\gamma_j - 1\bigr)\sin^2\beta_j.
$$
Because $\mathcal{D}(U_0^{(3)}) = 0$, every detector satisfies $\langle D_j, U_0^{(3)} \rangle = 0$, which holds if and only if $\sin\beta_j = 0$ or $\gamma_j \equiv \pm \frac{\pi}{4} \pmod\pi$.
- If $\sin\beta_j = 0$ ($\cos\beta_j = \pm 1$), rotating $\gamma_j$ around $z$ shifts the detector's azimuth in the $(e_1, e_2)$ plane by $2\gamma_j$, so by replacing $\alpha_j$ with $\alpha_j + \gamma_j - \pi/4$ (or $\alpha_j - \gamma_j - \pi/4$ when $\cos\beta_j = -1$), we may assume without changing $D_j$ that $\gamma_j = \pi/4$.
- For $\gamma_j = \sigma_j \frac{\pi}{4} + k_j \pi$ ($\sigma_j \in \{\pm 1\}$), direct substitution into $D_j$ gives the exact complex harmonic projections $z_{2,j} = \langle D_j, U_{2c}^{(3)} \rangle + i \langle D_j, U_{2s}^{(3)} \rangle$ and $z_{1,j} = \langle D_j, U_{1c}^{(3)} \rangle + i \langle D_j, U_{1s}^{(3)} \rangle$:
  $$
  z_{2,j} = \sigma_j \frac{i}{2\sqrt{2}}\bigl(e^{2i\beta_j} + 1\bigr) e^{i(2\alpha_j - \beta_j)} = \sigma_j \frac{i}{\sqrt{2}} \cos\beta_j\, e^{2i\alpha_j}, \qquad
  z_{1,j} = \sigma_j \frac{1}{2\sqrt{2}}\bigl(1 - e^{2i\beta_j}\bigr) e^{i(\alpha_j - \beta_j)} = -\sigma_j \frac{i}{\sqrt{2}} \sin\beta_j\, e^{i\alpha_j}.
  $$
(Replacing $\sigma_j \to -\sigma_j$ reverses the arm roles $a_j \leftrightarrow b_j$ and leaves the complex norms and phases up to $\pm 1$ unchanged; indeed $D_j \mapsto -D_j$ leaves $G$ invariant.)

Let $c_j = \cos\beta_j$, $s_j = \sin\beta_j$, $u_j = e^{i\alpha_j} \in S^1$, and $w_j = c_j s_j \in \mathbb{R}$. Expressing the diagonal and off-diagonal conditions of $G = \operatorname{diag}(0, 4/5, 4/5, 1/5, 1/5)$ in terms of $z_1, z_2 \in \mathbb{C}^4$:
- $\operatorname{Re}(z_1^{\dagger} z_1) = 1/5 + 1/5 = 2/5$, $\operatorname{Re}(z_2^{\dagger} z_2) = 8/5$:
  $$
  \text{(1a)}\quad \sum_{j=1}^4 s_j^2 = \frac{4}{5}, \qquad \text{(1b)}\quad \sum_{j=1}^4 c_j^2 = \frac{16}{5}.
  $$
- $P_{|m|=1} G P_{|m|=1} = \frac{1}{5} I_2 \iff \sum_{j=1}^4 z_{1,j}^2 = 0$:
  $$
  \text{(2)}\quad \sum_{j=1}^4 s_j^2 u_j^2 = 0.
  $$
- $P_{|m|=2} G P_{|m|=2} = \frac{4}{5} I_2 \iff \sum_{j=1}^4 z_{2,j}^2 = 0$:
  $$
  \text{(3)}\quad \sum_{j=1}^4 c_j^2 u_j^4 = 0.
  $$
- $P_{|m|=2} G P_{|m|=1} = 0 \iff \sum_{j=1}^4 z_{2,j} z_{1,j} = 0$ and $\sum_{j=1}^4 z_{2,j} \overline{z_{1,j}} = 0$:
  $$
  \text{(4a)}\quad \sum_{j=1}^4 w_j u_j^3 = 0, \qquad \text{(4b)}\quad \sum_{j=1}^4 w_j u_j = 0.
  $$

Since $w_j \in \mathbb{R}$ and $\overline{u_j} = u_j^{-1}$, taking complex conjugates of (4a) and (4b) yields four equations for $k \in \{0, 1, 2, 3\}$:
$$
\sum_{j=1}^4 \bigl(w_j u_j^{-3}\bigr)\, (u_j^2)^k = 0 \qquad (k = 0, 1, 2, 3).
$$
Let $v_j = u_j^2 \in S^1$, and partition $\{1, 2, 3, 4\}$ into equivalence classes $C_1, \dots, C_r$ ($1 \le r \le 4$) on which $v_j$ takes distinct values $V_1, \dots, V_r \in S^1$. Defining $A_a = \sum_{j \in C_a} w_j u_j^{-3}$, we have $\sum_{a=1}^r A_a V_a^k = 0$ for $0 \le k \le r - 1$. Because the $r\times r$ Vandermonde matrix $(V_a^k)_{0 \le k < r,\, 1 \le a \le r}$ is nonsingular, $A_a = 0$ for every class $a = 1, \dots, r$.

In particular, any singleton class $C_a = \{j\}$ satisfies $w_j = c_j s_j = 0$; since $s_j^2 \le \sum_{i=1}^4 s_i^2 = 4/5 < 1$, we cannot have $c_j = 0$, so $s_j = 0$ for every singleton $j$. Now check all integer partitions of $4$:
- **Partitions $4$, $3+1$, $2+1+1$, or $1+1+1+1$**: At most one class $C_a$ has $|C_a| \ge 2$, and every singleton class has $s_j^2 = 0$. Setting $S_a = \sum_{j \in C_a} s_j^2$, (1a) and (2) force $\frac{4}{5} V_1 = 0$, impossible since $|V_1| = 1$.
- **Partition $2+2$ ($r = 2$)**: Both classes satisfy $S_1 V_1 + S_2 V_2 = 0$ with $S_1 + S_2 = 4/5$ and $S_1, S_2 \ge 0$. Since $V_1 \neq V_2$ and $|V_1| = |V_2| = 1$, this forces $S_1 = S_2 = 2/5 > 0$ and $V_2 = -V_1$. Consequently, $u_j^4 = v_j^2 = V_1^2$ for ALL four detectors $j \in \{1,2,3,4\}$! Substituting into (3) gives
  $$
  0 = \sum_{j=1}^4 c_j^2 u_j^4 = V_1^2 \sum_{j=1}^4 c_j^2 = \frac{16}{5} V_1^2 \neq 0,
  $$
  contradiction.

Therefore no four L-shaped detectors can satisfy (1)–(4), proving $m(\mathcal{N}) < 1/\sqrt{5}$ for every L-shaped network and $m_* < 1/\sqrt{5}$ by compactness. $\square$

---

## 5. Theorem 4 — Explicit Rational $C_2$-Symmetric Network and Zero-Float $S^2$ Certificate

### 5.1 Rational Cayley Construction

For any rational vector $q = (q_x, q_y, q_z) \in \mathbb{Q}^3$ with $d = 1 + q_x^2 + q_y^2 + q_z^2$, the Cayley transform defines an exact rational rotation matrix in $SO(3, \mathbb{Q})$:
$$
R(q) = \frac{1}{d}\begin{pmatrix}
1 + q_x^2 - q_y^2 - q_z^2 & 2(q_x q_y - q_z) & 2(q_x q_z + q_y) \\
2(q_x q_y + q_z) & 1 - q_x^2 + q_y^2 - q_z^2 & 2(q_y q_z - q_x) \\
2(q_x q_z - q_y) & 2(q_y q_z + q_x) & 1 - q_x^2 - q_y^2 + q_z^2
\end{pmatrix}.
$$
Set $C_2 = \operatorname{diag}(1, -1, -1) \in SO(3, \mathbb{Q})$ and take the two compact rational Cayley vectors
$$
q^{(1)} = \left(-\frac{44}{189},\; \frac{201}{830},\; -\frac{721}{750}\right), \qquad
q^{(2)} = \left(-\frac{364}{893},\; \frac{271}{282},\; -\frac{2396}{805}\right).
$$
Define the four rational frames $R_1 = R(q^{(1)})$, $R_2 = C_2 R(q^{(1)})$, $R_3 = R(q^{(2)})$, $R_4 = C_2 R(q^{(2)})$, with arms $a_i = R_i e_1 \in \mathbb{Q}^3$, $b_i = R_i e_2 \in \mathbb{Q}^3$ and detector tensors $D_i = \frac{1}{2}(a_i a_i^{\mathsf{T}} - b_i b_i^{\mathsf{T}}) \in \mathbb{Q}^{3\times 3}$. The exact coordinates are archived in `submission/certificate.json` and verified over $\mathbb{Q}$ in `verify.py` (`rank(D) = 4`, `det(K) != 0`).

### 5.2 Basis-Free Homogeneous Polynomial Reduction and Integer Bernstein Proof

For any unit vector $n \in S^2$, let $P_n = I_3 - n n^{\mathsf{T}}$. The orthogonal projection of $D_i \in \mathcal{S}$ onto $T_n$ is
$$
\Pi_{T_n}(D_i) = P_n D_i P_n + \frac{1}{2}\bigl(n^{\mathsf{T}} D_i n\bigr) P_n,
$$
because $P_n D_i P_n$ is symmetric and annihilates $n$, $\operatorname{tr}(P_n D_i P_n) = \operatorname{tr}(D_i(I_3 - n n^{\mathsf{T}})) = -n^{\mathsf{T}} D_i n$, and $\operatorname{tr}(P_n) = 2$, so adding $\frac{1}{2}(n^{\mathsf{T}} D_i n) P_n$ makes $\Pi_{T_n}(D_i) \in T_n$ while matching $\langle D_i, H \rangle$ for every $H \in T_n$. Since $P_n^2 = P_n$ and $\operatorname{tr}(P_n D_i P_n) = -n^{\mathsf{T}} D_i n$, the $4\times 4$ Gram matrix $M(n) = A_{\mathcal{N}}(n) A_{\mathcal{N}}(n)^{\mathsf{T}}$ has entries
$$
M_{ij}(n) = \langle \Pi_{T_n}(D_i), \Pi_{T_n}(D_j) \rangle = \operatorname{tr}(D_i P_n D_j P_n) - \frac{1}{2}(n^{\mathsf{T}} D_i n)(n^{\mathsf{T}} D_j n).
$$
Its two nonzero eigenvalues coincide with $\sigma_1(A_{\mathcal{N}}(n))^2 \ge \sigma_2(A_{\mathcal{N}}(n))^2$. Clearing $r = \|x\|_2$ via $n = x/r$ for $x = (x_1, x_2, x_3) \in \mathbb{R}^3 \setminus \{0\}$ gives exact homogeneous polynomials in $\mathbb{Q}[x_1, x_2, x_3]$:
$$
\begin{aligned}
M_{ij,\mathrm{hom}}(x) &= \operatorname{tr}\!\bigl(D_i (r^2 I_3 - x x^{\mathsf{T}}) D_j (r^2 I_3 - x x^{\mathsf{T}})\bigr) - \frac{1}{2}(x^{\mathsf{T}} D_i x)(x^{\mathsf{T}} D_j x) && (\text{degree } 4), \\
T_{\mathrm{hom}}(x) &= \sum_{i=1}^4 M_{ii,\mathrm{hom}}(x) = r^4\bigl(\sigma_1^2 + \sigma_2^2\bigr) && (\text{degree } 4), \\
\Delta_{2,\mathrm{hom}}(x) &= \frac{1}{2}\left(T_{\mathrm{hom}}(x)^2 - \sum_{i,j=1}^4 M_{ij,\mathrm{hom}}(x)^2\right) = r^8\,\sigma_1^2 \sigma_2^2 && (\text{degree } 8).
\end{aligned}
$$

**Lemma (Polynomial Positivity Criterion).** *For any rational $c > 0$, $\sigma_2(A_{\mathcal{N}}(n)) > c$ holds everywhere on $S^2$ if and only if for every $x \in \mathbb{R}^3 \setminus \{0\}$,*
$$
Q_1(x) := T_{\mathrm{hom}}(x) - 2 c^2 r^4 > 0 \qquad\text{and}\qquad Q_2(x) := \Delta_{2,\mathrm{hom}}(x) - c^2 r^4 T_{\mathrm{hom}}(x) + c^4 r^8 > 0.
$$
*Proof.* Writing $\lambda_1 = \sigma_1^2 \ge \lambda_2 = \sigma_2^2 \ge 0$, we have $Q_1(x)/r^4 = (\lambda_1 - c^2) + (\lambda_2 - c^2)$ and $Q_2(x)/r^8 = (\lambda_1 - c^2)(\lambda_2 - c^2)$. If $\lambda_2 > c^2$, then $\lambda_1 \ge \lambda_2 > c^2$, so both $Q_1 > 0$ and $Q_2 > 0$. Conversely, if $Q_1 > 0$ and $Q_2 > 0$, then $(\lambda_1 - c^2) + (\lambda_2 - c^2) > 0$ and $(\lambda_1 - c^2)(\lambda_2 - c^2) > 0$ imply both factors are positive, so $\lambda_2 > c^2$. $\square$

By homogeneity and antipodal symmetry $Q_k(-x) = Q_k(x)$, strict positivity of $Q_1$ and $Q_2$ on $\mathbb{R}^3 \setminus \{0\}$ is equivalent to strict positivity on the three cube faces $(1, u, v)$, $(u, 1, v)$, $(u, v, 1)$ for $(u, v) \in [-1, 1]^2$, which project radially onto $100\%$ of $S^2$. Mapping $(u, v) = (2s - 1, 2t - 1)$ onto $(s, t) \in [0, 1]^2$, clearing denominators to integers, converting to tensor-product Bernstein polynomials of degree $(4,4)$ and $(8,8)$, and applying pure-integer De Casteljau midpoint subdivision (exact bit shifts, zero floats), `verify.py` certifies $Q_1 > 0$ and $Q_2 > 0$ across all three faces at
$$
c = \frac{406951}{1000000} = 0.406951
$$
(2,270 total patches in `< 0.5 s`; see `check_output.txt`). This rigorously establishes
$$
\frac{406951}{1000000} \;<\; m(\mathcal{N}_{\mathrm{rat}}) \;\le\; m_* \;<\; \frac{1}{\sqrt{5}}.
$$

---

## 6. Proposition 5 — Global Orientation Perturbation Stability Modulus

**Proposition 5.** *Let $\mathcal{N}$ and $\tilde{\mathcal{N}}$ be two four-detector L-shaped networks with arms $(a_i, b_i)$ and $(\tilde{a}_i, \tilde{b}_i)$, and let $\alpha_i = \angle(a_i, \tilde{a}_i) \in [0, \pi]$, $\beta_i = \angle(b_i, \tilde{b}_i) \in [0, \pi]$. Then*
$$
\bigl|m(\mathcal{N}) - m(\tilde{\mathcal{N}})\bigr| \;\le\; \|\mathcal{D} - \tilde{\mathcal{D}}\|_F \;\le\; \frac{1}{\sqrt{2}}\left(\sum_{i=1}^4 \bigl(\sin\alpha_i + \sin\beta_i\bigr)^2\right)^{1/2}.
$$
*In particular, if all eight arms are perturbed by at most $\delta$ radians each (or RMS angular error $\delta_{\mathrm{rms}} = \bigl(\frac{1}{8}\sum_{i=1}^4 (\alpha_i^2 + \beta_i^2)\bigr)^{1/2}$), then $|m(\mathcal{N}) - m(\tilde{\mathcal{N}})| \le 2\sqrt{2}\,\delta_{\mathrm{rms}}$ (and $\le 2\sqrt{2}\,\sin\delta$ under uniform worst-arm error $\max(\alpha_i, \beta_i) \le \delta$).*

*Proof.* For any two unit vectors $u, \tilde{u} \in S^2$ with $\alpha = \arccos(u \cdot \tilde{u})$,
$$
\|u u^{\mathsf{T}} - \tilde{u} \tilde{u}^{\mathsf{T}}\|_F^2 = \operatorname{tr}\!\bigl((u u^{\mathsf{T}} - \tilde{u} \tilde{u}^{\mathsf{T}})^2\bigr) = 2 - 2(u \cdot \tilde{u})^2 = 2\sin^2\alpha.
$$
By the triangle inequality, $\|D_i - \tilde{D}_i\|_F \le \frac{1}{2}\bigl(\|a_i a_i^{\mathsf{T}} - \tilde{a}_i \tilde{a}_i^{\mathsf{T}}\|_F + \|b_i b_i^{\mathsf{T}} - \tilde{b}_i \tilde{b}_i^{\mathsf{T}}\|_F\bigr) = \frac{1}{\sqrt{2}}(\sin\alpha_i + \sin\beta_i)$. For every sky direction $n \in S^2$, Weyl's singular-value perturbation inequality gives
$$
\bigl|\sigma_2(A_{\mathcal{N}}(n)) - \sigma_2(A_{\tilde{\mathcal{N}}}(n))\bigr| \;\le\; \|A_{\mathcal{N}}(n) - A_{\tilde{\mathcal{N}}}(n)\|_2 \;\le\; \|\mathcal{D} - \tilde{\mathcal{D}}\|_F.
$$
Taking the minimum over the compact sphere $S^2$ preserves this uniform Lipschitz constant. Using $(\sin\alpha_i + \sin\beta_i)^2 \le 2(\alpha_i^2 + \beta_i^2)$ yields $\frac{1}{\sqrt{2}}\sqrt{2 \cdot 8\,\delta_{\mathrm{rms}}^2}$? Carefully: $\frac{1}{\sqrt{2}}\bigl(2\sum_{i=1}^4 (\alpha_i^2 + \beta_i^2)\bigr)^{1/2} = \bigl(\sum_{i=1}^4 (\alpha_i^2 + \beta_i^2)\bigr)^{1/2} = \sqrt{8}\,\delta_{\mathrm{rms}} = 2\sqrt{2}\,\delta_{\mathrm{rms}}$. Consequently, $\mathcal{N}_{\mathrm{rat}}$ continues to beat the baseline $1/(2\sqrt{2})$ across all of $S^2$ whenever $\delta_{\mathrm{rms}} < (0.406951 - 1/(2\sqrt{2}))/\sqrt{8} \approx 0.018879\ \mathrm{rad} \approx 1.0817^\circ$. $\square$

---

## 7. Scope and Open Questions

- **What is proved rigorously:**
  1. $m_* \in (406951/1000000,\, 1/\sqrt{5}) \approx (0.406951,\, 0.447214)$, improving the baseline lower bound $1/(2\sqrt{2}) \approx 0.353553$ by $+15.10\%$ and establishing the first nontrivial upper bound strictly below $1/\sqrt{5}$.
  2. Sharpness of $1/\sqrt{5}$ in $\mathcal{S}^4$ via the non-L-shaped Hadamard witness, and impossibility of attaining $1/\sqrt{5}$ with L-shaped detectors.
  3. Universal bound $m(\mathcal{N}) \le s_4(\mathcal{D})$ and global orientation stability modulus.
- **What remains open:**
  1. Closing the remaining bracket $(0.406951,\, 0.4472136)$ to identify the exact value of $m_*$ and prove global optimality and uniqueness (up to detector symmetries) of the maximizing L-shaped configuration. (Numerical multi-start and $C_2$-symmetric Remez refinement find $m(\mathcal{N}_*) \approx 0.40695279$, saturating $m = s_4$ with $\det W_4 = 0$, but global optimality over $(SO(3))^4$ is not proved here.)
