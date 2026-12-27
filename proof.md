# Real-Space Frequency-Dependent Nonlocal Kinetic-Energy Functional for Quantum Hydrodynamic Nano-Optics: Analytic Structure, Passivity Obstructions, Primary-Source Audits, and a Parameter-Free Symmetric-Hyperbolic Realization

**Problem:** [PC-1946](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1946) (`PC-001946`)
**Claim:** `partial result`
**Units:** Unless otherwise stated, atomic units are used throughout: $\hbar = m_e = e = 4\pi\varepsilon_0 = 1$, $a_0 = 1$, $E_h = 27.211386245988\,\mathrm{eV}$.

---

## 0. Context, Prior Commons Work, and Scope

In the *Roadmap on Nonlocality in Photonic Materials and Metamaterials* (`arXiv:2503.00519v2`, Sec. `sec:Hu`), Hu, Della Sala, Zhang, and Ciracì identify finding a **spatially nonlocal and frequency-dependent kinetic-energy (KE) functional in real space** as a central open challenge for quantum hydrodynamic theory (QHT), because static Thomas–Fermi–von Weizsäcker ($\mathrm{TF}\lambda_W\mathrm{vW}$) functionals lack intrinsic broadening (Landau damping), while existing dynamic Lindhard-based Pauli kernels are formulated in reciprocal space or require fitted parameters. In a parallel closed-access study (Zhang & Huang, *J. Chem. Theory Comput.* 21, 5559–5570 (2025), `doi:10.1021/acs.jctc.5c00592`, abstract read via `PMID:40393951`), a Laguerre–exponential dynamic KE potential (DKEP) is constructed with a fitted kernel and an explicit kinetic memory energy term to guarantee total energy conservation.

Accepted Physics Commons submission `#7030` reformulated the exact independent-particle response via an orbital-dependent matrix realization $K(z)$ built from occupied and unoccupied Kohn–Sham (KS) orbitals and gaps, illustrated on a two-level model ($A=H=5, C=1$). Review of `#7030` explicitly left open:

1. An **orbital-free** construction of a frequency-dependent nonlocal kinetic-energy functional from the ground-state density $n_0(\mathbf{r})$ alone (no KS orbitals or gaps).
2. A **finite metal nanostructure** calculation of optical resonance positions and linewidths compared against an independent linear-response (TDKS/RPA) benchmark.

This submission has **zero overlap** with `#7030` and delivers four results:

- **Theorem 1** (unconditional, exact): Complete Herglotz–Stieltjes representation of the 3D Lindhard dynamic KE kernel $f_T^{\mathrm{FEG}}(q,z)$ for all $q>0$, exact high-frequency plasmonic expansion, exact finite-$q$ sum rules ($S_{-1}, S_{+1}, S_{+3}$), triple non-commuting limit $\{-\frac{3}{5}, 1, \frac{9}{5}\} f_{\mathrm{TF}}$ of $f_P^{\mathrm{FEG}}$, and unique static Pauli sign-reversal threshold $\eta_0$.
- **Theorem 2** (unconditional, exact + primary-source audits): Passivity no-go theorem proving that the $O(\eta^2)$ dynamic Laplacian-level gradient expansion violates passivity near the Fermi edge for every finite $\eta>0$, accompanied by verified exact audits of `arXiv:2102.06174v2` (Jiang & Pavanello 2021) and `arXiv:2201.03426v3` (Hu et al. 2022).
- **Theorem 3** (unconditional construction & theorems): A parameter-free, local real-space orbital-free symmetric-hyperbolic dynamic KE functional (`OF-SH-QHT`) constructed solely from $n_0(\mathbf{r})>0$ using Gauss–Legendre quadrature over the exact $q\to 0$ Stieltjes measure $\rho_0(s)$ plus one local dynamic von Weizsäcker memory pair ($c_W = 3/\sqrt{10}$), with an exact coupled Maxwell–`OF-SH-QHT` (and equivalent quasistatic) energy balance including symmetric $K_{\mathrm{xc}}$ and no Coulomb double counting (unconditionally positive-definite for $K_{\mathrm{xc}} \succeq 0$, or whenever $K_H + K_{\mathrm{xc}} + f_{\mathrm{TF}} + \frac{1}{9}D_W^* D_W \succ 0$).
- **Theorem 4** (finite metal nanostructure benchmark): Independent Sternheimer radial $\ell=1$ TDKS-ALDA dipole absorption spectra versus static QHT baselines and `OF-SH-QHT` (on both KS-LDA and converged purely orbital-free $\mathrm{TF}\lambda_W\mathrm{vW}$ ground-state densities) for closed-shell sodium jellium spheres $\mathrm{Na}_8, \mathrm{Na}_{20}, \mathrm{Na}_{40}, \mathrm{Na}_{92}$ ($r_s = 4\,a_0$), plus bulk plasmon dispersion and domain-/quadrature-convergence tests.

---

## 1. Conventions and Exact Definitions

For a 3D homogeneous electron gas (HEG) of density $n_0 = k_F^3/(3\pi^2)$ (with Fermi velocity $v_F = k_F$ in atomic units), define the dimensionless variables
$$\eta = \frac{q}{2k_F} > 0, \qquad u = \frac{z}{q k_F}, \qquad f_{\mathrm{TF}} = \frac{\pi^2}{k_F}, \qquad f_W(q) = \frac{q^2}{4n_0} = 3\eta^2 f_{\mathrm{TF}}.$$
With the retarded Fourier convention $\chi(\omega) = \int e^{i\omega t}\chi(t)\,dt$ (poles in $\operatorname{Im} z < 0$, boundary limit $z = \omega + i0^+$), the noninteracting 3D Lindhard density–density response function is
$$\chi_s(q,z) = \frac{k_F}{\pi^2}\frac{\Psi_3(u-\eta) - \Psi_3(u+\eta)}{2\eta}, \qquad \Psi_3(\zeta) = \frac{\zeta}{2} + \frac{1-\zeta^2}{4}\ln\frac{\zeta+1}{\zeta-1},$$
with the principal branch of $\ln$ cut along $[-1,1]$ so that $\ln\frac{\zeta+1}{\zeta-1} = \ln\left|\frac{\zeta+1}{\zeta-1}\right| - i\pi$ for $\zeta\in(-1,1)$ approached from $\operatorname{Im}\zeta > 0$. The condensed noninteracting boson response of the same density $n_0$ is
$$\chi_B(q,z) = \frac{n_0 q^2}{z^2 - q^4/4} = \frac{k_F}{\pi^2}\frac{1}{3(u^2 - \eta^2)}, \qquad \chi_B^{-1}(q,z) = \frac{z^2}{n_0 q^2} - f_W(q).$$
The exact dynamic Pauli kernel $f_P^{\mathrm{FEG}}$ and full dynamic kinetic-energy kernel $f_T^{\mathrm{FEG}}$ (with the Drude inertial term $z^2/(n_0 q^2)$ separated out) are defined by
$$f_P^{\mathrm{FEG}}(q,z) = \chi_B^{-1}(q,z) - \chi_s^{-1}(q,z), \qquad f_T^{\mathrm{FEG}}(q,z) = f_W(q) + f_P^{\mathrm{FEG}}(q,z) = \frac{z^2}{n_0 q^2} - \chi_s^{-1}(q,z).$$
In dimensionless form, $f_T^{\mathrm{FEG}}(q,z) = f_{\mathrm{TF}}\,\tilde{f}_T(u,\eta)$ with $\tilde{f}_T(u,\eta) = 3u^2 - \tilde{\chi}_s(u,\eta)^{-1}$ and $\tilde{\chi}_s(u,\eta) = \frac{\Psi_3(u-\eta)-\Psi_3(u+\eta)}{2\eta}$. Notice that the static Lindhard function is $\tilde{\chi}_s(0,\eta) = -L_0(\eta)$, where
$$L_0(\eta) = \frac{1}{2} + \frac{1-\eta^2}{4\eta}\ln\left|\frac{1+\eta}{1-\eta}\right|, \qquad L_0(0)=1, \qquad L_0(1)=\frac{1}{2}.$$
In the linearized hydrodynamic equation $(\omega^2 + i\gamma\omega - n_0 q^2 f_T(q,\omega))n_1 = n_0 q^2 v_{\mathrm{ext},1}$ (under $e^{-i\omega t}$), passive damping corresponds to $\operatorname{Im} f_T(q, \omega + i0^+) \le 0$ for $\omega > 0$ (matching $-i\gamma\omega$ on the left-hand side with the opposite sign of $\omega^2$, i.e., poles in the lower half-plane $\operatorname{Im}\omega < 0$).

---

## 2. Theorem 1 — Exact Analytic Structure, Sum Rules, and Triple Limit of $f_T^{\mathrm{FEG}}$ and $f_P^{\mathrm{FEG}}$

**Theorem 1.** *Fix any $q > 0$ ($\eta = q/(2k_F) > 0$), and set $\omega_-(q) = q k_F \max(0, \eta - 1)$ and $\omega_+(q) = q k_F(\eta + 1)$. Then:*

1. *(Zero-freeness and Herglotz–Stieltjes representation.)* $\chi_s(q,z)$ has no zeros in $\mathbb{C}\setminus[-\omega_+,\omega_+]$ and does not vanish at the boundary endpoints $\pm\omega_\pm$ (nor at $z=0$). Consequently $f_T^{\mathrm{FEG}}(q,z)$ is holomorphic on $\mathbb{C}\setminus[-\omega_+,\omega_+]$ and admits the unique Stieltjes representation with a purely absolutely continuous, strictly positive spectral measure on $(\omega_-,\omega_+)$:
   $$f_T^{\mathrm{FEG}}(q,z) = f_T^{\mathrm{FEG}}(q,\infty) - \int_{\omega_-(q)}^{\omega_+(q)} \frac{2\nu\,\rho_T(q,\nu)}{\nu^2 - z^2}\,d\nu, \qquad \rho_T(q,\nu) = -\frac{1}{\pi}\operatorname{Im} f_T^{\mathrm{FEG}}(q,\nu+i0^+) > 0.$$
   For all $z = x + iy$ with $x \ge 0$ and $y > 0$,
   $$\operatorname{Im} f_T^{\mathrm{FEG}}(q, x+iy) = -4xy \int_{\omega_-(q)}^{\omega_+(q)} \frac{\nu\,\rho_T(q,\nu)}{|\nu^2 - z^2|^2}\,d\nu \le 0,$$
   with strict inequality whenever $x > 0$. Since $f_W(q)$ is real and frequency-independent, $\rho_P(q,\nu) = \rho_T(q,\nu)$.

2. *(High-frequency plasmonic expansion and factor jumps.)* For fixed $q > 0$ as $|z| \to \infty$,
   $$f_T^{\mathrm{FEG}}(q,z) = \left(\frac{9}{5}f_{\mathrm{TF}} + f_W(q)\right) + f_{\mathrm{TF}}\frac{12(3 + 35\eta^2)}{175}\frac{(qk_F)^2}{z^2} + f_{\mathrm{TF}}\frac{4(23 + 540\eta^2 + 525\eta^4)}{875}\frac{(qk_F)^4}{z^4} + O(z^{-6}).$$
   Compared against the static gradient expansion $f_T^{\mathrm{FEG}}(q,0) = f_{\mathrm{TF}} + \frac{1}{9}f_W(q) + O(q^4)$, the TF term jumps by $\frac{9}{5}$ and the von Weizsäcker term jumps by $9$.

3. *(Exact finite-$q$ sum rules.)* For every $q > 0$,
   $$S_{-1}(q) := \int_{\omega_-}^{\omega_+} \frac{2\rho_T(q,\nu)}{\nu}\,d\nu = f_{\mathrm{TF}}\!\left(\frac{9}{5} + 3\eta^2 - \frac{1}{L_0(\eta)}\right) > 0,$$
   $$S_{+1}(q) := \int_{\omega_-}^{\omega_+} 2\nu\,\rho_T(q,\nu)\,d\nu = f_{\mathrm{TF}}\frac{12(3 + 35\eta^2)}{175}(qk_F)^2 > 0,$$
   $$S_{+3}(q) := \int_{\omega_-}^{\omega_+} 2\nu^3\,\rho_T(q,\nu)\,d\nu = f_{\mathrm{TF}}\frac{4(23 + 540\eta^2 + 525\eta^4)}{875}(qk_F)^4 > 0.$$
   In particular, as $q\to 0$ with $u = z/(qk_F)$ fixed, $\tilde{f}_T(u,0) = g_0(u) = 3u^2 + \frac{1}{1 - u\operatorname{artanh}(1/u)}$ has the universal measure
   $$\rho_0(s) = \frac{s}{2\left[(1 - s\operatorname{artanh} s)^2 + (\pi s/2)^2\right]} > 0, \qquad s\in(0,1),$$
   satisfying $\int_0^1 \frac{2\rho_0(s)}{s}\,ds = \frac{4}{5}$, $\int_0^1 2s\,\rho_0(s)\,ds = \frac{36}{175}$, and $\int_0^1 2s^3\,\rho_0(s)\,ds = \frac{92}{875}$.

4. *(Non-commuting triple limit and static sign reversal of $f_P^{\mathrm{FEG}}$.)* The Pauli kernel satisfies three distinct universal rational limits:
   $$\lim_{q\to 0} f_P^{\mathrm{FEG}}(q,0) = +1\cdot f_{\mathrm{TF}}, \qquad \lim_{q\to\infty} f_P^{\mathrm{FEG}}(q,\omega) = -\frac{3}{5}f_{\mathrm{TF}} \;\;(\text{fixed }\omega), \qquad \lim_{\omega\to\infty} f_P^{\mathrm{FEG}}(q,\omega) = +\frac{9}{5}f_{\mathrm{TF}} \;\;(\text{fixed }q),$$
   with large-$q$ static expansion $f_P^{\mathrm{FEG}}(q,0) = f_{\mathrm{TF}}\!\left(-\frac{3}{5} - \frac{24}{175}\eta^{-2} + \frac{69}{875}\eta^{-4} + O(\eta^{-6})\right)$. Moreover, $f_P^{\mathrm{FEG}}(q,0)$ vanishes at a **unique** $\eta_0 = q_0/(2k_F) \in (0,1)$ solving $3\eta_0^2 L_0(\eta_0) = 1$, is strictly positive for $0 \le \eta < \eta_0$, and is strictly negative for all $\eta > \eta_0$ (reaching $-f_{\mathrm{TF}}$ at the Kohn anomaly $\eta=1$ before rising toward $-\frac{3}{5}f_{\mathrm{TF}}$). Certified Arb enclosure:
   $$\eta_0 \in [0.623174709782724434582483232232489840582858426 \pm 5.50\times 10^{-46}].$$

**Proof.**
**(1)** For $u = \nu/(qk_F) > 0$, $\operatorname{Im}\Psi_3(\zeta + i0^+) = -\frac{\pi}{4}(1-\zeta^2)\mathbf{1}_{|\zeta|<1}$, so the Lindhard spectral density $\sigma(q,\nu) = -\frac{1}{\pi}\operatorname{Im}\chi_s(q,\nu+i0^+)$ equals
$$\sigma(q,\nu) = \frac{k_F}{8\pi^2\eta}\left[(1-(u-\eta)^2)\mathbf{1}_{|u-\eta|<1} - (1-(u+\eta)^2)\mathbf{1}_{|u+\eta|<1}\right].$$
For $\eta < 1$: on $0 < u < 1-\eta$, the bracket simplifies to $4u\eta > 0$; on $1-\eta \le u < 1+\eta$, only the first term survives and is strictly positive. For $\eta \ge 1$: since $u>0$, $u+\eta > 1$, so only the first term survives on $\eta-1 < u < \eta+1$ and is strictly positive. Hence $\sigma(q,\nu) > 0$ strictly on $(\omega_-,\omega_+)$ and vanishes identically outside $[\omega_-,\omega_+]$.

Setting $w = z^2$ and $h(w) := -\chi_s(q,\sqrt{w}) = \int_{\omega_-^2}^{\omega_+^2} \frac{d\mu(t)}{t-w}$ with $d\mu(t) = \sigma(q,\sqrt{t})\,dt$, note that $\operatorname{Im} h(w) = \operatorname{Im} w \int \frac{d\mu(t)}{|t-w|^2}$, so $h(w)\neq 0$ for all $w\notin\mathbb{R}$. On $\mathbb{R}\setminus[\omega_-^2,\omega_+^2]$, $h(w) > 0$ for $w < \omega_-^2$ and $h(w) < 0$ for $w > \omega_+^2$. Inside $(\omega_-^2,\omega_+^2)$, $\operatorname{Im} h(t+i0^+) = \pi\sigma(q,\sqrt{t}) > 0$, so $h(t+i0^+)\neq 0$. At the endpoints:
- At $t = \omega_+^2$ ($u = 1+\eta$), $\operatorname{Re}\Psi_3(1) = \frac{1}{2}$ and $\operatorname{Re}\Psi_3(1+2\eta) = \frac{1+2\eta}{2} - \eta(1+\eta)\ln(1+\eta^{-1})$, so $\operatorname{Re}\chi_s(q,\omega_+) = \frac{k_F}{2\pi^2}[(1+\eta)\ln(1+\eta^{-1}) - 1] > 0$ by the elementary inequality $\ln(1+x) > x/(1+x)$ for $x = 1/\eta > 0$.
- For $\eta > 1$ at $t = \omega_-^2$ ($u = \eta-1$), $\operatorname{Re}\Psi_3(-1) = -\frac{1}{2}$ and $\operatorname{Re}\Psi_3(2\eta-1) = \frac{2\eta-1}{2} - \eta(\eta-1)\ln\frac{\eta}{\eta-1}$, so $\operatorname{Re}\chi_s(q,\omega_-) = \frac{k_F}{2\pi^2}[-1 + (\eta-1)\ln(1+(\eta-1)^{-1})] < 0$ by $\ln(1+x) < x$ for $x = (\eta-1)^{-1} > 0$.
- For $\eta \le 1$ at $t = 0$, $h(0) = \frac{k_F}{\pi^2}L_0(\eta) \ge \frac{k_F}{2\pi^2} > 0$.

Therefore $1/h(w)$ is holomorphic on $\mathbb{C}\setminus[\omega_-^2,\omega_+^2]$ with continuous nonvanishing boundary values except possibly logarithmic behavior that stays bounded away from $0$, excluding all isolated poles and endpoint Dirac masses. Write the moment expansion $h(w) = -\frac{m_0}{w} - \frac{m_1}{w^2} - \frac{m_2}{w^3} - \cdots$ ($m_k = \int t^k\,d\mu(t) > 0$, where $m_0 = n_0 q^2$ is the $f$-sum rule). Inverting yields
$$f_T^{\mathrm{FEG}}(q,\sqrt{w}) = \frac{w}{m_0} + \frac{1}{h(w)} = \frac{m_1}{m_0^2} + \frac{m_0 m_2 - m_1^2}{m_0^3 w} + O(w^{-2}).$$
Thus $F(w) := f_T^{\mathrm{FEG}}(q,\infty) - f_T^{\mathrm{FEG}}(q,\sqrt{w})$ is holomorphic on $\mathbb{C}\setminus[\omega_-^2,\omega_+^2]$, decays as $O(w^{-1})$ as $|w|\to\infty$, and has boundary imaginary part $\operatorname{Im} F(t+i0^+) = -\operatorname{Im}(1/h(t+i0^+)) = \frac{\operatorname{Im} h(t+i0^+)}{|h(t+i0^+)|^2} = \pi\rho_T(q,\sqrt{t}) > 0$ on $(\omega_-^2,\omega_+^2)$. By Cauchy's integral formula on a keyhole contour around $[\omega_-^2,\omega_+^2]$ and the substitution $t = \nu^2$, $F(w) = \int_{\omega_-}^{\omega_+} \frac{2\nu\,\rho_T(q,\nu)}{\nu^2 - w}\,d\nu$, giving the exact Stieltjes representation. Taking the imaginary part at $z = x+iy$ gives $\operatorname{Im} f_T^{\mathrm{FEG}}(q,x+iy) = -4xy\int \frac{\nu\rho_T(q,\nu)}{|\nu^2-z^2|^2}\,d\nu \le 0$ for $x\ge 0, y>0$.

**(2) & (3)** Expanding $\ln\frac{\zeta+1}{\zeta-1} = 2\sum_{k=0}^\infty \frac{\zeta^{-(2k+1)}}{2k+1}$ for $|\zeta|>1$ gives
$$\tilde{\chi}_s(u,\eta) = \frac{1}{3u^2} + \frac{3+5\eta^2}{15 u^4} + \frac{3+14\eta^2+7\eta^4}{21 u^6} + \frac{5+45\eta^2+63\eta^4+15\eta^6}{45 u^8} + O(u^{-10}).$$
Inverting and subtracting from $3u^2$ yields the exact coefficients of $u^0, u^{-2}, u^{-4}$ (verified symbolically in `verify.py`). Expanding the Stieltjes representation at $z=0$ and $|z|\to\infty$ immediately equates $S_{-1}(q) = f_T(q,\infty) - f_T(q,0)$, $S_{+1}(q) = [z^{-2}]f_T(q,z) = (m_0 m_2 - m_1^2)/m_0^3 > 0$, and $S_{+3}(q) = [z^{-4}]f_T(q,z)$. At $\eta=0$, $\tilde{\chi}_s(u,0) = -\Psi_3'(u) = -1 + \frac{u}{2}\ln\frac{u+1}{u-1}$, so on $(0,1)+i0^+$, $\tilde{\chi}_s(s+i0^+,0) = -(1 - s\operatorname{artanh} s) - i\frac{\pi s}{2}$, giving $\rho_0(s)$ explicitly. Numerical quadrature in `mpmath` at 50 dps confirms all 15 cases of $(S_{-1}, S_{+1}, S_{+3})$ for $\eta\in\{0,0.25,0.5,1.5,3.0\}$ to maximum error $1.23\times 10^{-49}$.

**(4)** From (2), $\lim_{\omega\to\infty} f_P^{\mathrm{FEG}}(q,\omega) = \lim_{\omega\to\infty}[f_T^{\mathrm{FEG}}(q,\omega)-f_W(q)] = \frac{9}{5}f_{\mathrm{TF}}$. At fixed $\omega$ and $q\to\infty$, $u = \omega/(qk_F) = \omega/(2k_F^2\eta)\to 0$ and $\eta\to\infty$; expanding $\ln\frac{\eta+1}{\eta-1} = 2\sum_{k=0}^\infty \frac{\eta^{-(2k+1)}}{2k+1}$ gives
$$L_0(\eta) = \sum_{k=1}^\infty \frac{\eta^{-2k}}{4k^2-1} = \frac{1}{3\eta^2} + \frac{1}{15\eta^4} + \frac{1}{35\eta^6} + O(\eta^{-8}) > \frac{1}{3\eta^2} \qquad (\eta > 1).$$
Hence $L_0(\eta)^{-1} - 3\eta^2 = -\frac{3}{5} - \frac{24}{175}\eta^{-2} + \frac{69}{875}\eta^{-4} + O(\eta^{-6}) \to -\frac{3}{5}$ and $3\eta^2 L_0(\eta) - 1 > 0$ for all $\eta > 1$. To prove uniqueness of $\eta_0$ on $(0,1)$, set $\psi(\eta) := 3\eta^2 L_0(\eta) - 1 = \frac{3}{2}\eta^2 + \frac{3}{4}(\eta - \eta^3)\ln\frac{1+\eta}{1-\eta} - 1$. Then $\psi(0)=-1$, $\psi(1)=\frac{1}{2}$, and
$$\psi'(\eta) = \frac{9}{2}\eta + \frac{3}{4}(1 - 3\eta^2)\ln\frac{1+\eta}{1-\eta}.$$
On $(0, 1/\sqrt{3}]$, $1-3\eta^2 \ge 0$ so $\psi'(\eta) > 0$, while $\psi(1/\sqrt{3}) = L_0(1/\sqrt{3}) - 1 < 0$. On $(1/\sqrt{3}, 1)$, the quotient
$$\frac{\psi'(\eta)}{3\eta^2 - 1} = \frac{9\eta}{2(3\eta^2 - 1)} - \frac{3}{4}\ln\frac{1+\eta}{1-\eta}$$
has derivative $-\frac{9(3\eta^2+1)}{2(3\eta^2-1)^2} - \frac{3}{2(1-\eta^2)} < 0$ strictly, dropping from $+\infty$ to $-\infty$. Thus $\psi'$ has a unique zero $\eta_{\max}\in(1/\sqrt{3},1)$ (certified by Arb: $\eta_{\max} \in [0.937612143653014746387060364182024708051469559 \pm 7.32\times 10^{-46}]$). Hence $\psi$ increases strictly on $(0,\eta_{\max})$ across a unique root $\eta_0\in(1/\sqrt{3},\eta_{\max})$ and decreases strictly on $(\eta_{\max},1)$ to $\psi(1)=\frac{1}{2}>0$, so $\psi(\eta) > 0$ for all $\eta > \eta_0$. Certified Arb bisection encloses $\eta_0$ to radius $5.50\times 10^{-46}$. $\square$

---

## 3. Theorem 2 — Gradient-Expansion Passivity No-Go & Primary-Source Audits

### 3.1 Passivity No-Go Theorem for Dynamic Laplacian-Level Expansions

**Theorem 2.** *In the small-$\eta$ expansion $\tilde{f}_T(u,\eta) = g_0(u) + \eta^2 g_2(u) + O(\eta^4)$ at fixed $u$,*
$$g_0(u) = 3u^2 + \frac{1}{1 - u\operatorname{artanh}(1/u)}, \qquad g_2(u) = \frac{1}{3(1 - u^2)^2\!\left[1 - u\operatorname{artanh}(1/u)\right]^2}.$$
*Its boundary spectral density on $s\in(0,1)$ is*
$$\rho_2(s) = -\frac{1}{\pi}\operatorname{Im} g_2(s+i0^+) = \frac{s\,(1 - s\operatorname{artanh} s)}{3(1 - s^2)^2\left[(1 - s\operatorname{artanh} s)^2 + (\pi s/2)^2\right]^2}.$$
*Consequently:*
1. *$\rho_2(s)$ vanishes at the **unique** root $s_*\in(0,1)$ of $s_*\operatorname{artanh} s_* = 1$ (certified Arb enclosure $s_* \in [0.833556559600964698436161470224219349140391792 \pm 5.38\times 10^{-46}]$), is strictly positive on $(0, s_*)$, and is strictly negative on $(s_*, 1)$.*
2. *As $s\to 1^-$, $\rho_2(s) \sim -\frac{2}{3(1-s)^2|\ln(1-s)|^3}$, which is **not integrable** on $[s_*,1)$.*
3. *For **every** finite $\eta > 0$, there exists $s_{\mathrm{crit}}(\eta)\in(s_*,1)$ such that the truncated $O(\eta^2)$ dynamic Laplacian-level kernel violates passivity ($\operatorname{Im}[g_0(s+i0^+) + \eta^2 g_2(s+i0^+)] > 0$) for all $s\in(s_{\mathrm{crit}}(\eta), 1)$.*

**Proof.** Expanding $\tilde{\chi}_s(u,\eta) = \frac{\Psi_3(u-\eta)-\Psi_3(u+\eta)}{2\eta} = -\Psi_3'(u) - \frac{\eta^2}{6}\Psi_3'''(u) + O(\eta^4)$, direct differentiation yields $-\Psi_3'(u) = \frac{u}{2}\ln\frac{u+1}{u-1} - 1$ and $-\frac{1}{6}\Psi_3'''(u) = \frac{1}{3(1-u^2)^2}$ (verified symbolically). Thus $g_2(u) = c_2(u)/c_0(u)^2$. On $(0,1)+i0^+$, writing $c_0(s+i0^+) = -a(s) - ib(s)$ with $a(s) = 1 - s\operatorname{artanh} s$ and $b(s) = \pi s/2 > 0$, we obtain $c_0^{-2} = \frac{a^2 - b^2 - 2iab}{(a^2+b^2)^2}$ and hence $\rho_2(s) = \frac{2c_2 ab}{\pi(a^2+b^2)^2} = \frac{s\,a(s)}{3(1-s^2)^2(a(s)^2+b(s)^2)^2}$. Since $\phi(s) = s\operatorname{artanh} s - 1$ has $\phi(0)=-1$, $\lim_{s\to 1^-}\phi(s)=+\infty$, and $\phi'(s) = \operatorname{artanh} s + \frac{s}{1-s^2} > 0$ strictly on $(0,1)$, $s_*$ is unique and $\rho_2(s)<0$ on $(s_*,1)$. As $s\to 1^-$, $1-s^2 \sim 2(1-s)$ so $(1-s^2)^2 \sim 4(1-s)^2$, while $a(s) \sim -\frac{1}{2}|\ln(1-s)| \to -\infty$ and $b(s)\to\pi/2$. Hence $\rho_2(s) \sim \frac{a(s)^{-3}}{3\cdot 4(1-s)^2} \sim -\frac{2}{3(1-s)^2|\ln(1-s)|^3}$, whereas $\rho_0(s) \sim \frac{2}{|\ln(1-s)|^2}$. Therefore
$$\frac{-\rho_2(s)}{\rho_0(s)} \sim \frac{1}{3(1-s)^2 |\ln(1-s)|} \xrightarrow{s\to 1^-} +\infty,$$
so for **every** $\eta > 0$, $\rho_0(s) + \eta^2\rho_2(s) < 0$ (i.e., $\operatorname{Im} \tilde{f}_T^{(2)} > 0$) on a nonempty interval $(s_{\mathrm{crit}}(\eta), 1)$. Numerically, $\eta_{\mathrm{crit}}(0.95) \approx 0.2312$ and $\eta_{\mathrm{crit}}(0.999) \approx 0.004695$ (and at $(s,\eta)=(0.9,0.6)$, $\operatorname{Im}\tilde{f}_T^{(2)} > 0$ directly). $\square$

*(Physical implication: the true branch points of $\tilde{f}_T(u,\eta)$ sit at $u = 1\pm\eta$, not at $u=1$, so any Taylor expansion in $\eta$ at fixed $u$ breaks down non-uniformly at the Fermi velocity edge $u=1$ and destroys Stieltjes passivity. A passive real-space dynamic functional must keep the finite-order spatial operator bounded away from $g_2$'s edge singularity.)*

### 3.2 Exact Audit of `arXiv:2102.06174v2` (Jiang & Pavanello 2021)

Using the exact upper-half-plane expansion $f_P^{\mathrm{FEG}}(q, \omega+i0^+)/f_{\mathrm{TF}} = [1 - \frac{i\pi}{2}u + (4-\frac{\pi^2}{4})u^2 + O(u^3)] + \eta^2[-\frac{8}{3} - \frac{i\pi}{3}u + (\frac{4}{3}-\frac{\pi^2}{4})u^2 + O(u^3)] + O(\eta^4)$, verified symbolically in `verify.py`, we audit `eq:fp_nad` (`lr.tex`), `eq:fpnad_appendix` (`appendix4.tex`), and surrounding text:

| Item | Printed in `arXiv:2102.06174v2` | Exact result | Impact |
|---|---|---|---|
| **A1** (Imaginary sign) | $+i\frac{\pi^3}{12}\!\left(\frac{6}{k_F^2 q}+\frac{q}{k_F^4}\right)\omega > 0$ | $-i\frac{\pi^3}{12}\!\left(\frac{6}{k_F^2 q}+\frac{q}{k_F^4}\right)\omega < 0$ | Ratio $-1$. Violates retarded causality/passivity (matches `eq:fp_heg` branch $\omega+i0^+$ only with minus sign; `+` puts poles in $\operatorname{Im}\omega>0$). |
| **A2** (Real-space exponent) | $k_F^{-2/3}(\mathbf{r}')\mathcal{F}^{-1}\{\frac{\pi^2(16-\pi^2)}{4q^2}\omega^2\mathcal{F}\{k_F^{-2/3}(\mathbf{r})\cdots\}\}$ (`lr.tex` l. 172) | $k_F^{-3/2}(\mathbf{r}')\mathcal{F}^{-1}\{\cdots\mathcal{F}\{k_F^{-3/2}(\mathbf{r})\cdots\}\}$ | Geometric mean $\xi = k_F^{1/2}(\mathbf{r})k_F^{1/2}(\mathbf{r}')$ gives $\xi^{-3}=k_F^{-3/2}(\mathbf{r})k_F^{-3/2}(\mathbf{r}')$; printed $k_F^{-4/3}$ is off by $k_F^{5/3}$ and dimensionally inconsistent. |
| **A3** (Plasmonic breakdown) | $(4-\frac{\pi^2}{4})u^2 + \text{const}\cdot\eta^2 u^2$ and nonzero $\operatorname{Im} f_P$ for all $u>0$ | Saturates to $\frac{9}{5}f_{\mathrm{TF}}$ ($\Delta = \frac{4}{5}f_{\mathrm{TF}}$) with $\operatorname{Im} f_P = 0$ for $u > 1+\eta$ | Overshoots $\frac{4}{5}$ at $u_{\mathrm{cross}} = \sqrt{\frac{4}{5(4-\pi^2/4)}} \approx 0.72248817$; at $u=10$ errs by factor $191.57486\times$. |
| **A4** (Notation slips) | `f_P = \chi_B - \chi_s` (`appendix4.tex`); missing $\partial_t$ on $n$ (`appendix3.tex` `eq:Tbvb2`) | $f_P = \chi_B^{-1} - \chi_s^{-1}$; $\int \frac{\partial n}{\partial t}v_B$ | Typographical; does not affect the Dyson definition in `eq:fp_chi`. |
| **Confirmed correct** | Real-part coefficients $1, -\frac{8}{3}, 4-\frac{\pi^2}{4}, \frac{4}{3}-\frac{\pi^2}{4}$ and imaginary magnitudes $\frac{\pi}{2}, \frac{\pi}{3}$ | Identical | All six low-$u$ series coefficients match in magnitude (and real parts in sign). |

### 3.3 Exact Audit of `arXiv:2201.03426v3` (Hu et al. 2022)

| Item | Printed in `arXiv:2201.03426v3` | Exact result | Impact |
|---|---|---|---|
| **B1** (vW potential factor-of-8 error) | $\frac{\delta T_s^W}{\delta n} = E_h a_0^2\!\left(\frac{1}{8}\frac{|\nabla n|^2}{n^2} - 2\frac{\nabla^2 n}{n}\right)$ (`subeq:vW`) | $\frac{1}{8}\frac{|\nabla n|^2}{n^2} - \frac{1}{4}\frac{\nabla^2 n}{n} = -\frac{1}{2}\frac{\nabla^2\sqrt{n}}{\sqrt{n}}$ | On Gaussian $n(r)=e^{-r^2}$: exact $=\frac{3}{2}-\frac{r^2}{2}$ vs printed $=12-\frac{15}{2}r^2$ ($8\times$ error at $r=0$, wrong coefficient $15\times$ on $r^2$). |
| **B2** (Hartree unit typo) | $E_h = \hbar/(m_e a_0^2)$ | $E_h = \hbar^2/(m_e a_0^2)$ | Missing square on $\hbar$. |
| **B3** (Model status) | $D = A v_F^2/\omega_p$ with $A = 0.31 + 0.99 N_e^{-1/3}$, $\lambda_w = 0.4$, tail damping $r_q\approx 10$ | Empirical fits to Kreibig/TD-DFT | Not derived from a frequency-dependent KE functional (contrast with Theorem 3 below). |

---

## 4. Theorem 3 — Parameter-Free Local Real-Space Orbital-Free Symmetric-Hyperbolic Functional (`OF-SH-QHT`)

Given **only** a strictly positive ground-state electron density $n_0(\mathbf{r}) > 0$ (no KS orbitals, no fitted parameters), set $k_F(\mathbf{r}) = v_F(\mathbf{r}) = (3\pi^2 n_0(\mathbf{r}))^{1/3}$ and $f_{\mathrm{TF}}(\mathbf{r}) = \pi^2/k_F(\mathbf{r})$ (note $n_0 f_{\mathrm{TF}} = \frac{1}{3}v_F^2$). Let $\{(s_j, w_j)\}_{j=1}^M$ be the $M$-point Gauss–Legendre quadrature nodes and weights on $(0,1)$ for the exact measure $2\rho_0(s)/s\,ds$ (so $s_j\in(0,1)$ and $w_j > 0$ strictly, with $\sum_{j=1}^M w_j \to \frac{4}{5}$). Set $\beta_j(\mathbf{r}) = \sqrt{w_j f_{\mathrm{TF}}(\mathbf{r})}$, $c_W = \frac{3}{\sqrt{10}} = \sqrt{\frac{9}{10}} \in (0,1)$, and define the first-order operators
$$D_W \phi := \frac{1}{2}\sqrt{n_0}\,\nabla\!\left(\frac{\phi}{n_0}\right), \qquad \mathcal{G}\xi := c_W\sqrt{v_F}\,\nabla(\sqrt{v_F}\,\xi),$$
with formal $L^2(\mathbb{R}^3)$ adjoints $D_W^*\mathbf{w} = -\frac{1}{2n_0}\nabla\cdot(\sqrt{n_0}\,\mathbf{w})$ and $\mathcal{G}^*\mathbf{g} = -c_W\sqrt{v_F}\,\nabla\cdot(\sqrt{v_F}\,\mathbf{g})$. Note $\delta^2 T_W[n_0; n_1] = \frac{1}{2}\|D_W n_1\|_{L^2}^2 = \frac{1}{8}\int n_0|\nabla(n_1/n_0)|^2\,d\mathbf{r} \ge 0$.

Define the **local first-order-in-time `OF-SH-QHT` system** for $(n_1, \mathbf{J}=n_0\mathbf{v})$ coupled to $M$ TF-Stieltjes memory pairs $\{(\eta_j, \mathbf{u}_j)\}_{j=1}^M$, one von Weizsäcker memory pair $(\mathbf{g}_W, \xi_W)$, a symmetric time-independent exchange-correlation kernel $K_{\mathrm{xc}}$ (e.g., ALDA $(K_{\mathrm{xc}} n_1)(\mathbf{r}) = f_{\mathrm{xc}}(n_0(\mathbf{r}))n_1(\mathbf{r})$; $K_{\mathrm{xc}}=0$ in RPA/Hartree), optional nonnegative damping rates $\gamma_0, \gamma_j, \gamma_W \ge 0$, and the electric field $\mathbf{E}_{\mathrm{tot}} = \mathbf{E} + \mathbf{E}_{\mathrm{ext}}$ (where $\mathbf{E}$ is the self-consistent field obeying Maxwell's equations in Gaussian atomic units with electron charge density $\rho_e = -n_1$ and current density $\mathbf{J}_e = -\mathbf{J}$: $\nabla\cdot\mathbf{E} = -4\pi n_1$, $\nabla\times\mathbf{B} = \frac{1}{c}\partial_t\mathbf{E} - \frac{4\pi}{c}\mathbf{J}$, $\nabla\times\mathbf{E} = -\frac{1}{c}\partial_t\mathbf{B}$, $\nabla\cdot\mathbf{B}=0$, with vanishing Poynting flux at infinity or periodic boundary conditions):
$$\partial_t n_1 + \nabla\cdot\mathbf{J} = 0,$$
$$\frac{1}{n_0}\partial_t\mathbf{J} = -\mathbf{E} - \mathbf{E}_{\mathrm{ext}} - \nabla\!\left(K_{\mathrm{xc}} n_1 + f_{\mathrm{TF}} n_1 + \frac{1}{9}D_W^* D_W n_1 - \sum_{j=1}^M \beta_j \eta_j + \frac{8}{9} D_W^* \mathbf{g}_W\right) - \gamma_0\frac{\mathbf{J}}{n_0},$$
$$\partial_t\eta_j = -\beta_j\partial_t n_1 - \nabla\cdot(s_j v_F \mathbf{u}_j), \qquad \partial_t\mathbf{u}_j = -s_j v_F \nabla\eta_j - \gamma_j \mathbf{u}_j \quad (j=1,\dots,M),$$
$$\partial_t\mathbf{g}_W = D_W(\partial_t n_1) - \mathcal{G}\xi_W, \qquad \partial_t\xi_W = \mathcal{G}^*\mathbf{g}_W - \gamma_W \xi_W,$$
where $\partial_t n_1 = -\nabla\cdot\mathbf{J}$ makes the system purely first-order and local in space and time (for local $K_{\mathrm{xc}}$ such as ALDA).

**Theorem 3.** *The `OF-SH-QHT` system satisfies:*
1. *(Exact energy balance, passivity, and quasistatic equivalence.)* With the electromagnetic field energy $\mathcal{E}_{\mathrm{EM}} = \frac{1}{8\pi}\int(|\mathbf{E}|^2 + |\mathbf{B}|^2)\,d\mathbf{r}$ — which **already contains** the electrostatic Coulomb energy $\frac{1}{2}\int n_1 K_H n_1\,d\mathbf{r}$ (no separate $K_H$ term is added) — define the total quadratic energy
   $$\mathcal{E}_{\mathrm{tot}} = \mathcal{E}_{\mathrm{EM}} + \frac{1}{2}\int n_1 K_{\mathrm{xc}} n_1\,d\mathbf{r} + \frac{1}{2}\int\!\left[\frac{|\mathbf{J}|^2}{n_0} + f_{\mathrm{TF}} n_1^2 + \frac{1}{9}|D_W n_1|^2 + \sum_{j=1}^M(\eta_j^2 + |\mathbf{u}_j|^2) + \frac{8}{9}(|\mathbf{g}_W|^2 + \xi_W^2)\right] d\mathbf{r}.$$
   Then for **any** symmetric time-independent $K_{\mathrm{xc}}$,
   $$\frac{d\mathcal{E}_{\mathrm{tot}}}{dt} = -\int \mathbf{J}\cdot\mathbf{E}_{\mathrm{ext}}\,d\mathbf{r} - \int\!\left(\gamma_0\frac{|\mathbf{J}|^2}{n_0} + \sum_{j=1}^M \gamma_j|\mathbf{u}_j|^2 + \frac{8}{9}\gamma_W\xi_W^2\right) d\mathbf{r}.$$
   In particular, for an unforced closed system ($\mathbf{E}_{\mathrm{ext}}=0$), $\frac{d\mathcal{E}_{\mathrm{tot}}}{dt} \le 0$ whenever $\gamma_0,\gamma_j,\gamma_W\ge 0$, and $\mathcal{E}_{\mathrm{tot}}$ is **exactly conserved** when $\gamma_0=\gamma_j=\gamma_W=0$. By the Helmholtz decomposition $\mathbf{E} = \mathbf{E}_L + \mathbf{E}_T$ ($\nabla\cdot\mathbf{E}_L = -4\pi n_1$, $\nabla\cdot\mathbf{E}_T = 0$, $\int\mathbf{E}_L\cdot\mathbf{E}_T\,d\mathbf{r} = 0$), $\mathcal{E}_{\mathrm{EM}} = \frac{1}{8\pi}\int(|\mathbf{E}_T|^2 + |\mathbf{B}|^2)\,d\mathbf{r} + \frac{1}{2}\int n_1 K_H n_1\,d\mathbf{r}$, so $\mathcal{E}_{\mathrm{tot}}$ is strictly positive-definite in the RPA/Hartree case ($K_{\mathrm{xc}}=0$), for any $K_{\mathrm{xc}}\succeq 0$, or more generally whenever the static density-stiffness operator $K_H + K_{\mathrm{xc}} + f_{\mathrm{TF}} + \frac{1}{9}D_W^* D_W$ is strictly positive-definite (even when $f_{\mathrm{xc}}(n_0)<0$ pointwise in ALDA). Equivalently, in the **quasistatic limit** ($\mathbf{B}=0$, $\mathbf{E} = +\nabla(K_H n_1)$ so $-\mathbf{E}-\nabla(K_{\mathrm{xc}}n_1) = -\nabla((K_H+K_{\mathrm{xc}})n_1)$), dropping $\mathcal{E}_{\mathrm{EM}}$ and replacing it by $\frac{1}{2}\int n_1 K_H n_1\,d\mathbf{r}$ gives the quasistatic energy $\mathcal{E}_{\mathrm{qs}}$ satisfying the identical balance law (this longitudinal form is what Section 5 solves).

2. *(Exact Schur elimination & discrete PSD.)* In the frequency domain ($\partial_t\to -iz$, $\gamma_j=\gamma_W=0$), eliminating all auxiliary fields yields the exact real-space nonlocal dynamic KE operator
   $$\hat{f}_T^{\mathrm{OF\text{-}SH}}(z) = f_{\mathrm{TF}} + \frac{1}{9}D_W^* D_W + \sum_{j=1}^M \beta_j z^2(z^2 - s_j^2 A_F)^{-1}\beta_j + \frac{8}{9}\!\left[D_W^* D_W + (\mathcal{G}^* D_W)^*(z^2 - \mathcal{G}^*\mathcal{G})^{-1}(\mathcal{G}^* D_W)\right],$$
   where $A_F := -\nabla\cdot(v_F^2\nabla) \succeq 0$. For **any** discrete pair of matrices $(D_W, \mathcal{G})$ built on shared edges (exact discrete adjoints), the static ($z=0$) von Weizsäcker residual satisfies the exact projection identity
   $$D_W^* D_W - (\mathcal{G}^* D_W)^*(\mathcal{G}^*\mathcal{G})^+(\mathcal{G}^* D_W) = D_W^*(I - P_{\operatorname{ran}\mathcal{G}})D_W \succeq 0.$$

3. *(Exact uniform-gas matching & $O(q^4)$ plasmon dispersion.)* For uniform $n_0$ (as $M\to\infty$, or with $\sum_j w_j = \frac{4}{5}$ normalized):
   $$f_T^{\mathrm{OF\text{-}SH}}(q,z) = f_{\mathrm{TF}}\!\left[1 + \sum_{j=1}^M w_j\frac{u^2}{u^2 - s_j^2}\right] + f_W(q)\!\left[\frac{1}{9} + \frac{8}{9}\frac{u^2}{u^2 - 9/10}\right].$$
   It simultaneously satisfies: (i) **exact** static $\mathrm{TF} + \frac{1}{9}\mathrm{vW}$ at $z=0$ through $O(q^2)$; (ii) **exact** high-frequency $\frac{9}{5}\mathrm{TF} + 1\cdot\mathrm{vW}$ as $|z|\to\infty$ through $O(q^2)$; (iii) **exact** fifth-moment sum rule $S_{+1}(q) = f_{\mathrm{TF}}\frac{12(3+35\eta^2)}{175}(qk_F)^2$ through $O(q^2)$; (iv) **exact** Herglotz passivity $\operatorname{Im} f_T^{\mathrm{OF\text{-}SH}}(q, x+iy) \le 0$ for all $x\ge 0, y>0$; and (v) **exact** bulk plasmon dispersion $\omega_{\mathrm{pl}}^2(q)/\omega_p^2 = 1 + \frac{3k_F^2}{5\omega_p^2}q^2 + \frac{48k_F^4 + 175\omega_p^2}{700\omega_p^4}q^4 + O(q^6)$, matching exact Lindhard RPA through $O(q^4)$! (The leading discrepancy in $\tilde{\chi}_s(u,\eta)/\tilde{\chi}_B^{\mathrm{drude}}$ is strictly $O(u^{-6})$: $u^{-6}\eta^2(\frac{18}{175} + \frac{4}{5}\eta^2)$, corresponding to $O(q^6)$ in $\omega_{\mathrm{pl}}^2$.)

**Proof.**
**(1)** Take the $L^2$ inner product of the Euler equation with $\mathbf{J}$ and integrate by parts using $\int \mathbf{J}\cdot(-\nabla\Phi)\,d\mathbf{r} = \int (\nabla\cdot\mathbf{J})\Phi\,d\mathbf{r} = -\int (\partial_t n_1)\Phi\,d\mathbf{r}$ (assuming vanishing boundary terms), together with the symmetry and time-independence of $K_{\mathrm{xc}}$:
$$\frac{d}{dt}\frac{1}{2}\!\left[\int\frac{|\mathbf{J}|^2}{n_0}\,d\mathbf{r} + \int n_1 K_{\mathrm{xc}} n_1\,d\mathbf{r} + \int f_{\mathrm{TF}} n_1^2\,d\mathbf{r} + \frac{1}{9}\int |D_W n_1|^2\,d\mathbf{r}\right] + \gamma_0\int\frac{|\mathbf{J}|^2}{n_0}\,d\mathbf{r}$$
$$= -\int\mathbf{J}\cdot\mathbf{E}\,d\mathbf{r} - \int\mathbf{J}\cdot\mathbf{E}_{\mathrm{ext}}\,d\mathbf{r} + \sum_{j=1}^M \int (\partial_t n_1)\beta_j\eta_j\,d\mathbf{r} - \frac{8}{9}\int (D_W\partial_t n_1)\cdot\mathbf{g}_W\,d\mathbf{r}.$$
(Each gradient term $-\int(\partial_t n_1)(-\beta_j\eta_j)$ yields $+\int(\partial_t n_1)\beta_j\eta_j$, and $-\int(\partial_t n_1)(+\frac{8}{9}D_W^*\mathbf{g}_W)$ yields $-\frac{8}{9}\int(D_W\partial_t n_1)\cdot\mathbf{g}_W$.)
Meanwhile, testing the $(\eta_j,\mathbf{u}_j)$ pair with $(\eta_j,\mathbf{u}_j)$ and integrating by parts cancels the skew-adjoint terms $-\int\eta_j\nabla\cdot(s_j v_F\mathbf{u}_j)\,d\mathbf{r} - \int\mathbf{u}_j\cdot s_j v_F\nabla\eta_j\,d\mathbf{r} = 0$, giving
$$\frac{d}{dt}\frac{1}{2}\int(\eta_j^2 + |\mathbf{u}_j|^2)\,d\mathbf{r} + \gamma_j\int|\mathbf{u}_j|^2\,d\mathbf{r} = -\int(\partial_t n_1)\beta_j\eta_j\,d\mathbf{r},$$
which cancels the $+\int(\partial_t n_1)\beta_j\eta_j$ Euler coupling identically. Testing the $(\mathbf{g}_W,\xi_W)$ pair with $\frac{8}{9}(\mathbf{g}_W,\xi_W)$ cancels $-\frac{8}{9}\langle\mathbf{g}_W,\mathcal{G}\xi_W\rangle + \frac{8}{9}\langle\xi_W,\mathcal{G}^*\mathbf{g}_W\rangle = 0$, giving
$$\frac{d}{dt}\frac{1}{2}\cdot\frac{8}{9}\int(|\mathbf{g}_W|^2 + \xi_W^2)\,d\mathbf{r} + \frac{8}{9}\gamma_W\int\xi_W^2\,d\mathbf{r} = +\frac{8}{9}\int (D_W\partial_t n_1)\cdot\mathbf{g}_W\,d\mathbf{r},$$
which cancels the $-\frac{8}{9}\int(D_W\partial_t n_1)\cdot\mathbf{g}_W$ Euler coupling identically. Finally, Poynting's theorem for the self-consistent Maxwell fields with $\mathbf{J}_e = -\mathbf{J}$ gives
$$\frac{d\mathcal{E}_{\mathrm{EM}}}{dt} = \frac{1}{4\pi}\int\!\left[\mathbf{E}\cdot(c\nabla\times\mathbf{B} + 4\pi\mathbf{J}) - \mathbf{B}\cdot(c\nabla\times\mathbf{E})\right] d\mathbf{r} = -\frac{c}{4\pi}\int\nabla\cdot(\mathbf{E}\times\mathbf{B})\,d\mathbf{r} + \int\mathbf{J}\cdot\mathbf{E}\,d\mathbf{r} = +\int\mathbf{J}\cdot\mathbf{E}\,d\mathbf{r},$$
canceling $-\int\mathbf{J}\cdot\mathbf{E}\,d\mathbf{r}$ identically with no extra $\frac{1}{2}\int n_1 K_H n_1\,d\mathbf{r}$ term. (Adding $\frac{1}{2}\int n_1 K_H n_1\,d\mathbf{r}$ on top of $\mathcal{E}_{\mathrm{EM}}$ would double-count the Coulomb energy and leave an uncompensated rate $+\int(K_H n_1)\partial_t n_1\,d\mathbf{r}$.) Summing all equations yields the stated energy balance. For the Helmholtz decomposition $\mathbf{E}=\mathbf{E}_L+\mathbf{E}_T$ with $\mathbf{E}_L = -\nabla\phi_e$ and $-\nabla^2\phi_e = -4\pi n_1$ (so $\phi_e = -K_H n_1$ and $\mathbf{E}_L = +\nabla(K_H n_1)$), integrating by parts gives $\frac{1}{8\pi}\int|\mathbf{E}_L|^2\,d\mathbf{r} = -\frac{1}{8\pi}\int\phi_e\nabla^2\phi_e\,d\mathbf{r} = \frac{1}{2}\int n_1 K_H n_1\,d\mathbf{r}$ and $\int\mathbf{E}_L\cdot\mathbf{E}_T\,d\mathbf{r} = \int\phi_e\nabla\cdot\mathbf{E}_T\,d\mathbf{r} = 0$, proving both the positive-definiteness criterion and the equivalent quasistatic balance (where $-\int\mathbf{J}\cdot\nabla(K_H n_1)\,d\mathbf{r} = -\frac{d}{dt}\frac{1}{2}\int n_1 K_H n_1\,d\mathbf{r}$ replaces Poynting's theorem). Both the symbolic identities (including double-counting and sign-slip regressions) and a discrete inhomogeneous real-space Maxwell–`OF-SH-QHT` time integration are verified in `verify.py`.

**(2)** From $-iz\mathbf{u}_j = -s_j v_F\nabla\eta_j$ and $-iz\eta_j = iz\beta_j n_1 - \nabla\cdot(s_j v_F\mathbf{u}_j)$, multiplying by $iz$ gives $(z^2 - s_j^2 A_F)\eta_j = -z^2\beta_j n_1$, so $-\beta_j\eta_j = \beta_j z^2(z^2 - s_j^2 A_F)^{-1}\beta_j n_1$. For the vW pair, $-iz\xi_W = \mathcal{G}^*\mathbf{g}_W$ and $-iz\mathbf{g}_W = -iz D_W n_1 - \mathcal{G}\xi_W$ give $(z^2 - \mathcal{G}\mathcal{G}^*)\mathbf{g}_W = z^2 D_W n_1$. Applying the push-through (Woodbury) identity $z^2(z^2 - \mathcal{G}\mathcal{G}^*)^{-1} = I + \mathcal{G}(z^2 - \mathcal{G}^*\mathcal{G})^{-1}\mathcal{G}^*$ yields the stated operator, needing only scalar $N\times N$ operators $\mathcal{G}^*\mathcal{G}$ and $\mathcal{G}^* D_W$. At $z=0$, $D_W^* D_W - (\mathcal{G}^* D_W)^*(\mathcal{G}^*\mathcal{G})^+(\mathcal{G}^* D_W) = D_W^*(I - \mathcal{G}(\mathcal{G}^*\mathcal{G})^+\mathcal{G}^*)D_W = D_W^*(I - P_{\operatorname{ran}\mathcal{G}})D_W \succeq 0$.

**(3)** In Fourier space, $A_F = v_F^2 q^2$, $D_W^* D_W = q^2/(4n_0) = f_W(q)$, $\mathcal{G}^*\mathcal{G} = c_W^2 v_F^2 q^2$, and $\mathcal{G}^* D_W = c_W v_F q^2/(2\sqrt{n_0})$, yielding the displayed symbol. Expanding in $w=1/u$:
- $[w^0]$: $(1 + \frac{4}{5}) + 3\eta^2 = \frac{9}{5} + 3\eta^2$ (exact);
- $[w^2]$: $S_{+1}(0) + \frac{8}{3}c_W^2\eta^2 = \frac{36}{175} + \frac{8}{3}\cdot\frac{9}{10}\eta^2 = \frac{36}{175} + \frac{12}{5}\eta^2$ (exact);
- $[w^4]$: $\frac{92}{875} + \frac{54}{25}\eta^2$ versus exact $\frac{92}{875} + \frac{432}{175}\eta^2 + \frac{12}{5}\eta^4$.
Substituting into $1 = (\omega_p^2/z^2)(1 - w^2 \tilde{f}_T/3)^{-1}$ confirms exact matching of $a_2 = \frac{3k_F^2}{5\omega_p^2}$ and $a_4 = \frac{48k_F^4 + 175\omega_p^2}{700\omega_p^4}$, with residual $w^6\eta^2(\frac{18}{175}+\frac{4}{5}\eta^2)$ verified symbolically in `verify.py`. Notice also the natural tail behavior: as $n_0(\mathbf{r})\to 0$, $v_F(\mathbf{r})\to 0$, so for any fixed $\omega>0$, $\omega \gg v_F(\mathbf{r})q$ automatically shifts the tail response from $\frac{1}{9}\mathrm{vW}$ to $1\cdot\mathrm{vW}$ without an empirical $r_q$ parameter. $\square$

*(Remark on Gauss–Legendre quadrature rate.)* Because $\rho_0(s) \sim \frac{2}{|\ln(1-s)|^2}$ vanishes logarithmically as $s\to 1^-$, plain Gauss–Legendre quadrature on $(0,1)$ has strictly positive weights and converges monotonically ($M=48$ achieves $S_{-1}$ and $S_{+1}$ error $2.63\times 10^{-6}$, complex error $<5\times 10^{-4}$ at $z=0.6+0.15i, 1.5+0.05i$).

*(Bulk plasmon validation at Na density $r_s=4\,a_0$, $\omega_p = 5.891438\,\mathrm{eV}$, exact Lindhard Landau-damping onset $q_c = 0.453584\,a_0^{-1} = 0.945381\,k_F$):*

| $q/k_F$ | Exact $\omega_{\mathrm{pl}}$ (eV) | `OF-SH` ($\infty$) (eV) | $\Delta_{\mathrm{OF\text{-}SH}}$ (meV) | $\frac{9}{5}\mathrm{TF}+1\mathrm{vW}$ (eV) | $\Delta_{\mathrm{HF}}$ (meV) | Loss peak exact / `OF-SH`(48) (eV) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 5.896438 | 5.896438 | -0.0000 | 5.896436 | -0.002 | 5.8944 / 5.8944 |
| 0.10 | 5.911494 | 5.911494 | -0.0000 | 5.911468 | -0.026 | 5.9111 / 5.9111 |
| 0.20 | 5.972593 | 5.972593 | -0.0003 | 5.972139 | -0.454 | 5.9696 / 5.9696 |
| 0.30 | 6.077701 | 6.077692 | -0.0090 | 6.075141 | -2.560 | 6.0782 / 6.0782 |
| 0.40 | 6.232360 | 6.232254 | -0.1055 | 6.223101 | -9.258 | 6.2285 / 6.2285 |
| 0.50 | 6.445636 | 6.444874 | -0.7623 | 6.419330 | -26.306 | 6.4457 / 6.4457 |
| 0.60 | 6.731594 | 6.727557 | -4.0376 | 6.667511 | -64.083 | 6.7297 / 6.7297 |
| 0.70 | 7.111529 | 7.094513 | -17.0164 | 6.971384 | -140.145 | 7.1139 / 7.0972 |
| 0.80 | 7.618047 | 7.558390 | -59.6577 | 7.334460 | -283.587 | 7.6151 / 7.5567 |
| 0.90 | 8.307641 | 8.125162 | -182.4785 | 7.759806 | -547.835 | 8.3085 / 8.1247 |

---

## 5. Theorem 4 — Finite Spherical Jellium Cluster Benchmark ($\mathrm{Na}_8, \mathrm{Na}_{20}, \mathrm{Na}_{40}, \mathrm{Na}_{92}$)

To directly address the open finite-metal benchmark identified in `#7030`, we solve closed-shell spherical sodium jellium nanoparticles ($r_s = 4\,a_0$, $R = r_s N_e^{1/3}$, sharp positive background $n_+(r) = n_0^{\mathrm{bulk}}\Theta(R-r)$ renormalized to $\int 4\pi r^2 n_+ dr = N_e$, Dirac exchange + Perdew–Zunger LDA correlation) in a radial cavity $r\in[0, R+\mathrm{pad}]$ with uniform finite-difference spacing ($\Delta r \approx 0.16$–$0.18\,a_0$):

1. **Independent Reference (`TDKS-ALDA`):** Self-consistent KS-LDA ground state (converged to $\|\Delta n\|_\infty < 10^{-11}$) followed by exact radial $\ell=1$ Sternheimer Green's-function response $\chi_s(r,r';\omega+i\eta)$ ($\eta = 0.15\,\mathrm{eV}$, **zero unoccupied-state truncation**) solving $(I - \chi_s K_{\mathrm{Hxc}})n_1 = \chi_s r$, with exact $\ell=1$ Coulomb kernel $\frac{4\pi}{3}r_</r_>^2$ and ALDA $f_{\mathrm{xc}}(n_0(r))$.
2. **Real-space `OF-SH-QHT` (Theorem 3, $M=24$, zero fitted parameters):** Working in the density-weighted orthonormal variable $\rho = n_1/\sqrt{n_0}$ (eliminating $n_0^{-1/3}$ blow-up in the tail since $n_0 f_{\mathrm{TF}} = \frac{1}{3}v_F^2\to 0$), we assemble the exact discrete edge-factorized matrices $(D_W, \mathcal{G})$ guaranteeing $D_W^T D_W - C^T(G^T G)^+ C \succeq 0$ to machine precision, and solve $(S_0 z^2 - F_T^{\mathrm{OF\text{-}SH}}(z) - K_\rho)\rho = v_\rho$, where $S_0 = \sqrt{n_0}L_0^{-1}\sqrt{n_0}$ and $L_0 = -\nabla\cdot(n_0\nabla)$. We evaluate `OF-SH-QHT` both on the KS-LDA density $n_0^{\mathrm{KS}}(r)$ (isolating dynamic KE error from ground-state error) and on **fully orbital-free** self-consistent $\mathrm{TF}\lambda_W\mathrm{vW}$ ground-state densities $n_0^{\mathrm{OF}}(r)$ ($\lambda_W \in \{\frac{1}{9}, 0.4, 1.0\}$, minimized variationally via L-BFGS to $\|\nabla E\|_\infty < 10^{-6}$, zero KS orbitals anywhere).

### 5.1 KS-LDA Density Benchmark (Isolating Dynamic Kinetic-Energy Functional Error)

| Cluster ($R/a_0$, $v_F/R$) | Model | Peak $\omega_{\mathrm{LSP}}$ (eV) | FWHM (eV) | $\langle\omega\rangle$ (eV) | $\sigma_\omega$ (eV) | $\alpha(0.5\,\mathrm{eV})$ ($a_0^3$) | $f$-sum ($N_e$) |
|---|---|---:|---:|---:|---:|---:|---:|
| $\mathrm{Na}_{8}$ (8.00, 1.63 eV) | **TDKS-ALDA (ref)** | 2.70 | 0.25 | 3.08 | 0.76 | 741.6 | 7.62 |
|  | Static TF | 3.50 | 2.40 | 2.85 | 1.32 | 1687.9 | 7.39 |
|  | Static $\mathrm{TF}+\frac{1}{9}\mathrm{vW}$ | 2.75 | 3.70 | 2.84 | 1.26 | 2534.7 | 7.59 |
|  | Static $\mathrm{TF}+1\mathrm{vW}$ | 2.85 | 0.25 | 3.26 | 0.75 | 640.0 | 7.58 |
|  | Static $\frac{9}{5}\mathrm{TF}+1\mathrm{vW}$ | 3.00 | 0.25 | 3.44 | 0.79 | 572.9 | 7.52 |
|  | **`OF-SH-QHT` (ours)** | 2.95 | 1.75 | 3.37 | 0.96 | 705.1 | 7.50 |
| $\mathrm{Na}_{20}$ (10.86, 1.20 eV) | **TDKS-ALDA (ref)** | 2.65 | 0.65 | 3.15 | 0.76 | 1782.7 | 19.11 |
|  | Static TF | 2.55 | 1.75 | 3.25 | 0.94 | 66.2 | 16.86 |
|  | Static $\mathrm{TF}+\frac{1}{9}\mathrm{vW}$ | 3.55 | 1.70 | 2.97 | 1.16 | 4972.7 | 19.06 |
|  | Static $\mathrm{TF}+1\mathrm{vW}$ | 2.85 | 0.30 | 3.26 | 0.72 | 1604.1 | 19.03 |
|  | Static $\frac{9}{5}\mathrm{TF}+1\mathrm{vW}$ | 2.90 | 0.25 | 3.38 | 0.74 | 1477.3 | 18.94 |
|  | **`OF-SH-QHT` (ours)** | 3.15 | 1.50 | 3.33 | 0.89 | 1753.0 | 18.91 |
| $\mathrm{Na}_{40}$ (13.68, 0.95 eV) | **TDKS-ALDA (ref)** | 3.05 | 0.75 | 3.19 | 0.74 | 3491.2 | 38.25 |
|  | Static TF | 3.10 | 0.25 | 2.98 | 1.20 | 15158.3 | 37.97 |
|  | Static $\mathrm{TF}+\frac{1}{9}\mathrm{vW}$ | 3.50 | 1.00 | 3.04 | 1.08 | 8573.5 | 38.19 |
|  | Static $\mathrm{TF}+1\mathrm{vW}$ | 2.80 | 0.85 | 3.26 | 0.71 | 3208.7 | 38.17 |
|  | Static $\frac{9}{5}\mathrm{TF}+1\mathrm{vW}$ | 2.90 | 0.90 | 3.35 | 0.71 | 3004.6 | 38.02 |
|  | **`OF-SH-QHT` (ours)** | 3.10 | 1.10 | 3.31 | 0.845 | 3496.5 | 37.97 |
| $\mathrm{Na}_{92}$ (18.06, 0.72 eV) | **TDKS-ALDA (ref)** | 3.00 | 0.50 | 3.26 | 0.67 | 7285.4 | 88.02 |
|  | Static TF | 3.20 | 0.25 | 3.11 | 1.08 | 18703.3 | 87.48 |
|  | Static $\mathrm{TF}+\frac{1}{9}\mathrm{vW}$ | 3.60 | 0.95 | 3.15 | 0.97 | 13378.4 | 87.80 |
|  | Static $\mathrm{TF}+1\mathrm{vW}$ | 3.05 | 0.25 | 3.33 | 0.64 | 6811.2 | 87.70 |
|  | Static $\frac{9}{5}\mathrm{TF}+1\mathrm{vW}$ | 3.10 | 0.25 | 3.40 | 0.64 | 6475.3 | 87.40 |
|  | **`OF-SH-QHT` (ours)** | 3.20 | 0.35 | 3.37 | 0.76 | 7488.8 | 87.26 |

### 5.2 Purely Orbital-Free End-to-End Test (Zero KS Orbitals in Ground or Excited State)

| Cluster | OF Ground State ($\lambda_W$, $\|\nabla E\|_\infty$) | Peak (eV) | FWHM (eV) | $\langle\omega\rangle$ (eV) | $\sigma_\omega$ (eV) | $\alpha(0.5\,\mathrm{eV})$ ($a_0^3$) | $f$-sum |
|---|---|---:|---:|---:|---:|---:|---:|
| $\mathrm{Na}_{8}$ | $\lambda_W=1/9$ (7.5e-09) | 4.15 | 0.75 | 4.05 | 0.75 | 453.5 | 7.12 |
| $\mathrm{Na}_{8}$ | $\lambda_W=0.4$ (3.0e-08) | 3.65 | 1.05 | 3.75 | 0.77 | 572.1 | 7.51 |
| $\mathrm{Na}_{8}$ | $\lambda_W=1.0$ (3.5e-08) | 3.20 | 1.35 | 3.32 | 0.87 | 727.1 | 7.53 |
| $\mathrm{Na}_{20}$ | $\lambda_W=1/9$ (4.2e-08) | 3.85 | 0.85 | 3.84 | 0.69 | 1188.9 | 18.03 |
| $\mathrm{Na}_{20}$ | $\lambda_W=0.4$ (3.1e-08) | 3.70 | 1.10 | 3.64 | 0.73 | 1423.5 | 18.81 |
| $\mathrm{Na}_{20}$ | $\lambda_W=1.0$ (1.2e-07) | 3.50 | 1.15 | 3.34 | 0.82 | 1724.2 | 18.95 |
| $\mathrm{Na}_{40}$ | $\lambda_W=1/9$ (4.2e-08) | 3.85 | 0.75 | 3.74 | 0.65 | 2445.1 | 36.45 |
| $\mathrm{Na}_{40}$ | $\lambda_W=0.4$ (1.3e-07) | 3.75 | 0.75 | 3.58 | 0.69 | 2837.8 | 37.73 |
| $\mathrm{Na}_{40}$ | $\lambda_W=1.0$ (6.1e-07) | 3.50 | 0.60 | 3.35 | 0.77 | 3342.5 | 38.01 |
| $\mathrm{Na}_{92}$ | $\lambda_W=1/9$ (5.0e-08) | 3.75 | 0.35 | 3.65 | 0.61 | 5771.0 | 84.89 |
| $\mathrm{Na}_{92}$ | $\lambda_W=0.4$ (9.0e-08) | 3.60 | 0.30 | 3.53 | 0.65 | 6502.1 | 87.12 |
| $\mathrm{Na}_{92}$ | $\lambda_W=1.0$ (2.5e-07) | 3.35 | 0.30 | 3.36 | 0.72 | 7464.3 | 87.61 |

### 5.3 Domain-Size (`pad`), Discrete Schur PSD, and Stieltjes-Order ($M$) Convergence

- **Exact discrete Schur-complement PSD** $\lambda_{\min}(D_W^T D_W - C^T(G^TG)^+ C)$ across all 4 clusters on KS densities: $\mathrm{Na}_{8}$: `1.14e-14`, $\mathrm{Na}_{20}$: `-1.20e-14`, $\mathrm{Na}_{40}$: `2.99e-14`, $\mathrm{Na}_{92}$: `-1.08e-14`.
- **Box-size stability (`pad=18` vs `28 a_0`):** $\mathrm{Na}_{20}$ centroid `3.3311` vs `3.3418` eV ($\alpha(0.5)$: `1753.0` vs `1741.5` $a_0^3$); $\mathrm{Na}_{40}$ centroid `3.3120` vs `3.3050` eV ($\alpha(0.5)$: `3496.5` vs `3514.9` $a_0^3$).
- **Stieltjes quadrature convergence ($\mathrm{Na}_{20}$):** $M=12$: $\langle\omega\rangle=3.3311$ eV, $\alpha(0.5)=1753.06$; $M=24$: $\langle\omega\rangle=3.3311$ eV, $\alpha(0.5)=1752.98$; $M=48$: $\langle\omega\rangle=3.3311$ eV, $\alpha(0.5)=1753.00$.

*(Note on numerical conditioning of the diagnostic Schur check: for the rapidly decaying $\lambda_W=1/9$ orbital-free tail, the normal-equation diagnostic $D_W^T D_W - C^T(G^TG)^+ C$ suffers pivot-floor cancellation near $\lambda_{\min}(G^TG)\sim 10^{-15}$ in `data/na_clusters_benchmark.json`, whereas evaluating the algebraically identical SVD orthogonal complement $D_W^T(I - U U^T)D_W$ in `verify.py` yields $\lambda_{\min} = -1.51\times 10^{-17}$ on $\mathrm{Na}_8$ and agrees with the dynamic optical spectrum to $1.88\times 10^{-10}$.)*

*(All four KS-LDA ground states converged via Anderson mixing to $\|\Delta n\|_\infty < 10^{-11}$, with exact discrete $f$-sum checks verified in `verify.py`. Note that `OF-SH-QHT` uses **zero** fitted parameters across all four cluster sizes — in sharp contrast to `arXiv:2201.03426v3`, which fits $A(N_e)$, $\lambda_w$, and $r_q$.)*

### 5.4 Zero-Frequency ($\omega=0$) Polarizability Audit and Broadening Sensitivity

Evaluating the exact cluster code (`compute_clusters.py`) at $\omega=0$ and $\omega=0.5\,\mathrm{eV}$ with both $\eta=0.15\,\mathrm{eV}$ and $\eta=0.0001\,\mathrm{eV}$ broadening on KS-LDA densities (plus the purely orbital-free $\lambda_W=1.0$ ground state for comparison) shows that the close agreement of $\operatorname{Re}\alpha(0.5\,\mathrm{eV})$ ($-4.9\%$ to $+2.8\%$ on KS densities; $-4.3\%$ to $+2.5\%$ on pure OF $\lambda_W=1.0$ densities) is **specific to $\omega=0.5\,\mathrm{eV}$ and $\eta=0.15\,\mathrm{eV}$**:

| Cluster | $(\omega, \eta)$ (eV) | TDKS-ALDA ($a_0^3$) | Static $\mathrm{TF}+\frac{1}{9}\mathrm{vW}$ ($a_0^3$, %) | Static $\mathrm{TF}+1\mathrm{vW}$ ($a_0^3$, %) | `OF-SH-QHT` KS ($a_0^3$, %) | $\operatorname{Im}\alpha_{\mathrm{OF\text{-}SH}}$ / $\operatorname{Im}\alpha_{\mathrm{TDKS}}$ | Pure OF $\lambda_W=1.0$ ($a_0^3$, %) |
|---|---|---:|---:|---:|---:|---:|---:|
| $\mathrm{Na}_{8}$ | (0.0, 0.15) | 717.4 | 2007.3 (+179.8%) | 622.1 (-13.3%) | 995.0 (+38.7%) | 0.0 / 0.0 | 973.8 (+35.8%) |
|  | (0.0, 0.0001) | 719.5 | 2051.1 (+185.1%) | 623.7 (-13.3%) | 1388.1 (+92.9%) | 0.0 / 0.0 | 1267.0 (+76.1%) |
|  | (0.5, 0.15) | 741.6 | 2534.7 (+241.8%) | 640.0 (-13.7%) | 705.1 (-4.9%) | 240.6 / 15.2 | 727.1 (-1.9%) |
|  | (0.5, 0.0001) | 744.2 | 2813.2 (+278.0%) | 641.9 (-13.7%) | 4939.2 (+563.7%) | 3532.7 / 0.0 | 779.0 (+4.7%) |
| $\mathrm{Na}_{20}$ | (0.0, 0.15) | 1722.3 | 4025.1 (+133.7%) | 1559.3 (-9.5%) | 2310.2 (+34.1%) | 0.0 / 0.0 | 2156.7 (+25.2%) |
|  | (0.0, 0.0001) | 1727.6 | 4104.6 (+137.6%) | 1563.3 (-9.5%) | 3188.8 (+84.6%) | 0.0 / 0.0 | 2711.8 (+57.0%) |
|  | (0.5, 0.15) | 1782.7 | 4972.7 (+178.9%) | 1604.1 (-10.0%) | 1753.0 (-1.7%) | 439.4 / 39.1 | 1724.2 (-3.3%) |
|  | (0.5, 0.0001) | 1790.0 | 5502.8 (+207.4%) | 1608.9 (-10.1%) | 2066.3 (+15.4%) | 19.7 / 0.0 | 578.7 (-67.7%) |
| $\mathrm{Na}_{40}$ | (0.0, 0.15) | 3367.5 | 7027.0 (+108.7%) | 3119.1 (-7.4%) | 4384.5 (+30.2%) | 0.0 / 0.0 | 3995.4 (+18.65%) |
|  | (0.0, 0.0001) | 3378.3 | 7158.3 (+111.9%) | 3127.0 (-7.4%) | 5991.0 (+77.3%) | 0.0 / 0.0 | 4891.0 (+44.8%) |
|  | (0.5, 0.15) | 3491.2 | 8573.5 (+145.6%) | 3208.7 (-8.1%) | 3496.5 (+0.15%) | 674.3 / 83.0 | 3342.5 (-4.3%) |
|  | (0.5, 0.0001) | 3508.6 | 9533.6 (+171.7%) | 3218.1 (-8.3%) | 5351.9 (+52.5%) | 133.7 / 0.1 | 3729.0 (+6.3%) |
| $\mathrm{Na}_{92}$ | (0.0, 0.15) | 7080.8 | 11836.1 (+67.2%) | 6639.9 (-6.2%) | 8720.4 (+23.2%) | 0.0 / 0.0 | 8489.5 (+19.9%) |
|  | (0.0, 0.0001) | 7098.9 | 11963.9 (+68.5%) | 6655.1 (-6.2%) | 11013.0 (+55.1%) | 0.0 / 0.0 | 10056.6 (+41.7%) |
|  | (0.5, 0.15) | 7285.4 | 13378.4 (+83.6%) | 6811.2 (-6.5%) | 7488.8 (+2.8%) | 1036.8 / 130.8 | 7464.3 (+2.5%) |
|  | (0.5, 0.0001) | 7309.4 | 13839.5 (+89.3%) | 6828.9 (-6.6%) | 4918.3 (-32.7%) | 1674.2 / 0.1 | 6862.2 (-6.1%) |

Key zero-frequency findings:

- At $\omega=0$ on KS densities with $\eta=0.15\,\mathrm{eV}$, `OF-SH-QHT` lies **+23.16% to +38.69%** above TDKS-ALDA across $\mathrm{Na}_8$–$\mathrm{Na}_{92}$ (e.g., $\mathrm{Na}_8$: `995.0` vs `717.4` $a_0^3$). With $\eta=0.0001\,\mathrm{eV}$, it lies **+55.14% to +92.92%** above TDKS-ALDA (e.g., $\mathrm{Na}_8$: `1388.1` vs `719.5` $a_0^3$). This is smaller than static $\mathrm{TF}+\frac{1}{9}\mathrm{vW}$ (`+67.16%` to `+179.80%` at $\eta=0.15\,\mathrm{eV}$; `+68.53%` to `+185.06%` at $\eta=0.0001\,\mathrm{eV}$), but does **not** eliminate the static overestimation and is substantially worse than static $\mathrm{TF}+1\mathrm{vW}$ (`-6.23%` to `-13.28%` at $\eta=0.15\,\mathrm{eV}$; `-6.25%` to `-13.32%` at $\eta=0.0001\,\mathrm{eV}$).
- Broadening sweep at $\omega=0$ on $\mathrm{Na}_8$ KS density (`OF-SH-QHT` $\operatorname{Re}\alpha$ in $a_0^3$, vs exact discrete $z=0$ Schur-complement limit `1388.181` $a_0^3$, $\mathrm{TF}+\frac{1}{9}\mathrm{vW}$ `2051.1` $a_0^3$, $\mathrm{TF}+1\mathrm{vW}$ `623.7` $a_0^3$, TDKS-ALDA `719.5` $a_0^3$): $\eta=0.15$: `995.0` (+38.69%), $\eta=0.05$: `1186.8` (+64.99%), $\eta=0.01$: `1332.2` (+85.15%), $\eta=0.001$: `1383.6` (+92.28%), $\eta=0.0001$: `1388.1` (+92.92%), $\eta=1e-06$: `1388.2` (+92.93%).
- Domain-size check at $\omega=0$ on $\mathrm{Na}_8$ (`pad=28` $a_0$): at $\eta=0.15\,\mathrm{eV}$, `OF-SH-QHT` = `1038.6` vs TDKS-ALDA `749.9` $a_0^3$ (`+38.51%`); at $\eta=0.0001\,\mathrm{eV}$, `1452.9` vs `752.2` $a_0^3$ (`+93.16%`), confirming this discrepancy is not a box-size artifact.
- At $\omega=0.5\,\mathrm{eV}$ and $\eta=0.15\,\mathrm{eV}$, `OF-SH-QHT` already exhibits large low-frequency dissipation ($\operatorname{Im}\alpha = 240.6$ vs $15.2\,a_0^3$ for $\mathrm{Na}_8$), and reducing $\eta$ to $0.0001\,\mathrm{eV}$ exposes sharp low-frequency continuum/box modes ($\mathrm{Na}_8$: `4939.2` vs `744.2` $a_0^3$, `+563.72%`; $\mathrm{Na}_{20}$: `+15.43%`; $\mathrm{Na}_{40}$: `+52.54%`; $\mathrm{Na}_{92}$: `-32.71%`). On purely orbital-free $\lambda_W=1.0$ densities at $\omega=0$, `OF-SH-QHT` is likewise `+18.65%` to `+35.75%` above TDKS-ALDA at $\eta=0.15\,\mathrm{eV}$ and `+41.66%` to `+76.08%` above at $\eta=0.0001\,\mathrm{eV}$.

### 5.5 Model-Comparison Audit: Static $\mathrm{TF}+1\mathrm{vW}$ vs `OF-SH-QHT` (KS Densities, $\omega\in[0.5,6.0]\,\mathrm{eV}$, $\eta=0.15\,\mathrm{eV}$)

| Cluster | Metric | TDKS-ALDA (eV) | Static $\mathrm{TF}+1\mathrm{vW}$ (eV, $\Delta$) | `OF-SH-QHT` (eV, $\Delta$) | Closer to TDKS-ALDA |
|---|---|---:|---:|---:|---|
| $\mathrm{Na}_{8}$ | Peak $\omega_{\mathrm{LSP}}$ | 2.70 | 2.85 (+0.15) | 2.95 (+0.25) | Static $\mathrm{TF}+1\mathrm{vW}$ |
|  | FWHM | 0.25 | 0.25 (+0.00) | 1.75 (+1.50) | Static $\mathrm{TF}+1\mathrm{vW}$ |
|  | Centroid $\langle\omega\rangle$ | 3.0762 | 3.2638 (+0.1876) | 3.3741 (+0.2979) | Static $\mathrm{TF}+1\mathrm{vW}$ |
|  | RMS width $\sigma_\omega$ | 0.7640 | 0.7527 (-0.0113) | 0.9580 (+0.1940) | Static $\mathrm{TF}+1\mathrm{vW}$ |
| $\mathrm{Na}_{20}$ | Peak $\omega_{\mathrm{LSP}}$ | 2.65 | 2.85 (+0.20) | 3.15 (+0.50) | Static $\mathrm{TF}+1\mathrm{vW}$ |
|  | FWHM | 0.65 | 0.30 (-0.35) | 1.50 (+0.85) | Static $\mathrm{TF}+1\mathrm{vW}$ |
|  | Centroid $\langle\omega\rangle$ | 3.1530 | 3.2571 (+0.1041) | 3.3311 (+0.1781) | Static $\mathrm{TF}+1\mathrm{vW}$ |
|  | RMS width $\sigma_\omega$ | 0.7589 | 0.7233 (-0.0356) | 0.8915 (+0.1326) | Static $\mathrm{TF}+1\mathrm{vW}$ |
| $\mathrm{Na}_{40}$ | Peak $\omega_{\mathrm{LSP}}$ | 3.05 | 2.80 (-0.25) | 3.10 (+0.05) | `OF-SH-QHT` |
|  | FWHM | 0.75 | 0.85 (+0.10) | 1.10 (+0.35) | Static $\mathrm{TF}+1\mathrm{vW}$ |
|  | Centroid $\langle\omega\rangle$ | 3.1903 | 3.2565 (+0.0662) | 3.3120 (+0.1217) | Static $\mathrm{TF}+1\mathrm{vW}$ |
|  | RMS width $\sigma_\omega$ | 0.7428 | 0.7092 (-0.0336) | 0.8450 (+0.1022) | Static $\mathrm{TF}+1\mathrm{vW}$ |
| $\mathrm{Na}_{92}$ | Peak $\omega_{\mathrm{LSP}}$ | 3.00 | 3.05 (+0.05) | 3.20 (+0.20) | Static $\mathrm{TF}+1\mathrm{vW}$ |
|  | FWHM | 0.50 | 0.25 (-0.25) | 0.35 (-0.15) | `OF-SH-QHT` |
|  | Centroid $\langle\omega\rangle$ | 3.2614 | 3.3318 (+0.0704) | 3.3681 (+0.1067) | Static $\mathrm{TF}+1\mathrm{vW}$ |
|  | RMS width $\sigma_\omega$ | 0.6730 | 0.6380 (-0.0350) | 0.7583 (+0.0853) | Static $\mathrm{TF}+1\mathrm{vW}$ |

**Count where static $\mathrm{TF}+1\mathrm{vW}$ is strictly closer to TDKS-ALDA than `OF-SH-QHT`:** centroid **4/4**, RMS width **4/4**, peak position **3/4** (`OF-SH-QHT` closer only on $\mathrm{Na}_{40}$), and FWHM **3/4** (`OF-SH-QHT` closer only on $\mathrm{Na}_{92}$). In particular, the `OF-SH-QHT` FWHMs differ strongly from TDKS-ALDA for the small clusters ($\mathrm{Na}_8$: `1.75` vs `0.25 eV`; $\mathrm{Na}_{20}$: `1.50` vs `0.65 eV`). Static $\mathrm{TF}+1\mathrm{vW}$ attains its narrower peaks without intrinsic Landau damping (solely from the discrete radial cavity spectrum plus external $\eta=0.15\,\mathrm{eV}$ broadening), whereas `OF-SH-QHT` introduces parameter-free intrinsic damping; nonetheless, on the present benchmark data `OF-SH-QHT` does **not** outperform static $\mathrm{TF}+1\mathrm{vW}$ on centroid, RMS width, or (for three of four clusters) peak position and FWHM, and systematically overestimates the small-cluster linewidths and all four RMS widths (`+0.085` to `+0.194 eV`).

---

## 6. Honest Scope and Limitations

This submission is strictly a **partial result** toward `PC-1946`:

1. **Exactness domain:** `OF-SH-QHT` is exact at $q\to 0$ for all $\omega$, exact through $O(q^2)$ at $\omega=0$, $\omega\to\infty$, and $O(\omega^{-2})$, and exact for bulk plasmon dispersion through $O(q^4)$, while replacing the finite-$q$ Kohn-anomaly shifted continuum $[\omega_-(q),\omega_+(q)]$ by the local $q\to 0$ continuum $[0, q v_F]$. By Theorem 2, no finite-order Laplacian expansion can preserve passivity near $u=1$, so capturing exact finite-$q$ Landau-damping onset $q_c$ for $q\gtrsim 0.6 k_F$ remains open (a genuine two-point Yukawa/screened-kernel dynamic extension, cf. Sarcinella et al. 2021).
2. **Cluster spectra and honest limitations:** On KS-LDA densities, `OF-SH-QHT` conserves the dipole $f$-sum rule without fitted parameters and produces a monotonically decreasing RMS width with cluster size ($0.958, 0.892, 0.845, 0.758\,\mathrm{eV}$), but two important quantitative failures must be stated explicitly:
   - **Static ($\omega=0$) polarizability:** `OF-SH-QHT` does **not** match TDKS-ALDA static polarizabilities within a few percent and does **not** eliminate the static overestimation of $\mathrm{TF}+\frac{1}{9}\mathrm{vW}$. At $\omega=0$ on KS densities (Section 5.4), `OF-SH-QHT` lies **+23.2% to +38.7%** above TDKS-ALDA with $\eta=0.15\,\mathrm{eV}$ broadening (e.g., $\mathrm{Na}_8$: $995.0$ vs $717.4\,a_0^3$) and **+55.1% to +92.9%** above with $\eta=0.0001\,\mathrm{eV}$ broadening (e.g., $\mathrm{Na}_8$: $1388.1$ vs $719.5\,a_0^3$; exact discrete $z=0$ Schur-complement limit $1388.2\,a_0^3$). This is smaller than static $\mathrm{TF}+\frac{1}{9}\mathrm{vW}$ ($+67.2\%$ to $+179.8\%$ at $\eta=0.15\,\mathrm{eV}$; $+68.5\%$ to $+185.1\%$ at $\eta=0.0001\,\mathrm{eV}$), but substantially worse than static $\mathrm{TF}+1\mathrm{vW}$ ($-6.2\%$ to $-13.3\%$). The closer agreement of $\operatorname{Re}\alpha(0.5\,\mathrm{eV})$ ($-4.9\%$ to $+2.8\%$ on KS densities; $-4.3\%$ to $+2.5\%$ on pure OF $\lambda_W=1.0$ densities) is **specific to $\omega=0.5\,\mathrm{eV}$ and $\eta=0.15\,\mathrm{eV}$** (at $\omega=0.5\,\mathrm{eV}, \eta=0.0001\,\mathrm{eV}$, errors range from $-32.7\%$ to $+563.7\%$, and at $\eta=0.15\,\mathrm{eV}$, $\operatorname{Im}\alpha(0.5\,\mathrm{eV})$ is already $240.6$ vs $15.2\,a_0^3$ for $\mathrm{Na}_8$).
   - **Resonance positions and linewidths:** Across the four clusters ($\omega\in[0.5,6.0]\,\mathrm{eV}, \eta=0.15\,\mathrm{eV}$, KS densities; Section 5.5), static $\mathrm{TF}+1\mathrm{vW}$ is closer to TDKS-ALDA than `OF-SH-QHT` in **centroid** (4/4 clusters), **RMS width** (4/4 clusters), **peak position** (3/4 clusters: $\mathrm{Na}_8, \mathrm{Na}_{20}, \mathrm{Na}_{92}$; `OF-SH-QHT` closer only on $\mathrm{Na}_{40}$), and **FWHM** (3/4 clusters: $\mathrm{Na}_8, \mathrm{Na}_{20}, \mathrm{Na}_{40}$; `OF-SH-QHT` closer only on $\mathrm{Na}_{92}$). In particular, the `OF-SH-QHT` FWHMs differ strongly from TDKS-ALDA for the small clusters ($\mathrm{Na}_8$: $1.75$ vs $0.25\,\mathrm{eV}$; $\mathrm{Na}_{20}$: $1.50$ vs $0.65\,\mathrm{eV}$), and its RMS widths sit $0.085$–$0.194\,\mathrm{eV}$ above TDKS-ALDA. Accordingly, conclusions about finite-cluster resonance positions and linewidths are restricted to reporting these benchmark discrepancies: we do **not** claim accurate small-cluster resonance positions or linewidths or superiority over static $\mathrm{TF}+1\mathrm{vW}$ on those metrics. Discrete single-particle shell fragmentation peaks of small clusters ($\mathrm{Na}_8, \mathrm{Na}_{20}$) are not captured, and residual acoustic box-mode ripple persists when $\gamma_j = 0$ and $\eta$ is very small (while centroid and $\operatorname{Re}\alpha(0.5\,\mathrm{eV}, \eta=0.15\,\mathrm{eV})$ are stable to $<0.02\,\mathrm{eV}$ and $<1\%$ across `pad=18` vs `28`).
3. **Material scope:** Calculations treat free-electron spherical jellium sodium ($r_s=4\,a_0$); noble-metal $d$-band screening, interband absorption, phonon/disorder damping, atomistic ionic structure, and nonlinear dynamics are not included.
4. **Source access:** `doi:10.1021/acs.jctc.5c00592` (Zhang & Huang 2025) is closed-access; only its public PubMed abstract (`PMID:40393951`) was read. No claim is made about equations inside its paywalled full text.

---

## 7. References

1. F. Monticone et al. (Contribution `sec:Hu` by H. Hu, F. Della Sala, P. Zhang, and C. Ciracì), *Roadmap on Nonlocality in Photonic Materials and Metamaterials*, `arXiv:2503.00519v2` (2025).
2. X. Zhang and C. Huang, *Time-Dependent Orbital-Free Density Functional Theory: A New Development of the Dynamic Kinetic Energy Potential*, J. Chem. Theory Comput. **21**, 5559–5570 (2025), `doi:10.1021/acs.jctc.5c00592` (public abstract `PMID:40393951` only).
3. K. Jiang and M. Pavanello, *Time-dependent Orbital-free Density Functional Theory: Background and Pauli kernel approximations*, `arXiv:2102.06174v2` (2021).
4. Q.-H. Hu et al., *Parameter-free quantum hydrodynamic theory for plasmonics: Electron density-dependent damping rate and diffusion coefficient*, `arXiv:2201.03426v3` (2022).
5. J. Lindhard, *On the properties of a gas of charged particles*, K. Dan. Vidensk. Selsk. Mat.-Fys. Medd. **28**(8), 1–57 (1954).
6. F. Sarcinella, E. Fabiano, L. A. Constantin, and F. Della Sala, *Nonlocal kinetic energy functionals in real space using a Yukawa-potential kernel*, Phys. Rev. B **103**, 155127 (2021).
7. F. Della Sala, *Orbital-free methods for plasmonics: Linear response*, J. Chem. Phys. **157**, 104101 (2022).
8. H. M. Baghramyan, F. Della Sala, and C. Ciracì, *Laplacian-Level Quantum Hydrodynamic Theory for Plasmonics*, Phys. Rev. X **11**, 011049 (2021).
9. Physics Commons accepted submission `#7030`, *An orbital-response realization of a density-cell memory kernel with an open Maxwell port* (partial result, referenced solely for open-gap positioning).
