# PC-1946: Real-Space Frequency-Dependent Nonlocal Kinetic-Energy Functional for Quantum Hydrodynamic Nano-Optics

**Claim:** `partial result` (for [PC-1946](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1946) / `PC-001946`).

This submission directly addresses the two gaps left open in `arXiv:2503.00519v2` (Sec. `sec:Hu`) and accepted Commons submission `#7030` (which supplied an orbital-dependent matrix realization and a two-level toy model):

1. **Theorem 1 (Unconditional exact analytic structure, sum rules, and triple limit).** Proves the exact Herglotz–Stieltjes representation of the 3D Lindhard dynamic kinetic-energy kernel $f_T^{\mathrm{FEG}}(q,z)$ for all $q>0$ (no poles outside the particle-hole continuum, no endpoint point masses, $\operatorname{Im} f_T^{\mathrm{FEG}}(q,x+iy)\le 0$ for $x\ge 0,y>0$), its exact high-frequency plasmonic expansion ($\frac{9}{5}f_{\mathrm{TF}} + f_W(q)$ plus $O(z^{-2}), O(z^{-4})$), exact closed-form finite-$q$ sum rules $S_{-1}, S_{+1}, S_{+3}$ (verified to $<10^{-48}$ in mpmath), the non-commuting triple limit $\{-\frac{3}{5}, 1, \frac{9}{5}\} f_{\mathrm{TF}}$ of $f_P^{\mathrm{FEG}}$, and the unique static sign-reversal threshold $\eta_0 = q_0/(2k_F) \in [0.623174709782724434582483232232489840582858426 \pm 5.50\times 10^{-46}]$ (certified in Arb).
2. **Theorem 2 (Gradient-expansion passivity no-go & primary-source audits).** Proves that the $O(\eta^2)$ dynamic Laplacian-level coefficient $g_2(u)$ changes sign at the unique root $s_* \in [0.833556559600964698436161470224219349140391792 \pm 5.38\times 10^{-46}]$ of $s\operatorname{artanh} s = 1$ and diverges non-integrably as $-2(1-s)^{-2}|\ln(1-s)|^{-3}/3$ at $s\to 1^-$, forcing passivity violation ($\operatorname{Im} f_T > 0$) on a nonempty subinterval for every finite $\eta>0$. Supplies exact verified audits of `arXiv:2102.06174v2` (retarded-vs-advanced sign flip, $k_F^{-2/3}$ vs $k_F^{-3/2}$ exponent mismatch, quadratic plasmonic overshoot $u_{\mathrm{cross}}\approx 0.7225$ and $191.57\times$ at $u=10$, notation slips) and `arXiv:2201.03426v3` (factor-of-8 error in the printed $\nabla^2 n/n$ von Weizsäcker potential term).
3. **Theorem 3 (Parameter-free local real-space orbital-free symmetric-hyperbolic functional `OF-SH-QHT`).** Constructs a purely density-based ($n_0(\mathbf{r})>0$, zero orbitals, zero fitted parameters) local first-order symmetric-hyperbolic PDE realization with $M$ Gauss–Legendre TF-Stieltjes memory pairs and 1 dynamic von Weizsäcker pair ($c_W = 3/\sqrt{10}$). Proves strictly positive-definite conserved total energy, exact discrete Schur-complement PSD, simultaneous matching of static $\mathrm{TF}+\frac{1}{9}\mathrm{vW}$, high-frequency $\frac{9}{5}\mathrm{TF}+1\mathrm{vW}$, fifth-moment $S_{+1}(q)$ to $O(q^2)$, and bulk plasmon dispersion through $O(q^4)$ (matching Na $r_s=4\,a_0$ exact Lindhard plasmon energies within $0.76\,\mathrm{meV}$ for all $q/k_F\le 0.5$).
4. **Theorem 4 (Finite spherical jellium cluster benchmark: $\mathrm{Na}_8, \mathrm{Na}_{20}, \mathrm{Na}_{40}, \mathrm{Na}_{92}$).** Computes exact independent Sternheimer radial $\ell=1$ TDKS-ALDA dipole absorption spectra and compares them against static QHT baselines and `OF-SH-QHT` (both on KS-LDA densities and on converged purely orbital-free $\mathrm{TF}\lambda_W\mathrm{vW}$ ground-state densities), including box-size ($R+18$ vs $R+28\,a_0$) and Stieltjes-order ($M=12,24,48$) convergence tests.

## Reproducibility

```bash
bash verify.sh
```

`verify.sh` verifies Theorems 1–3 symbolically (SymPy) and with certified/high-precision arithmetic (`python-flint`/Arb + `mpmath`), performs a live independent re-solve of $\mathrm{Na}_8$ (Sternheimer TDKS-ALDA and `OF-SH-QHT`), checks all invariants in `data/na_clusters_benchmark.json` and `summary.json`, and verifies every SHA-256 and byte count in `manifest.json`. Full cluster dataset regeneration (Slurm CPU script) is provided in `compute_clusters.py`.

## Contents

- `proof.md` — full proofs of Theorems 1–4, primary-source audit tables, and explicit scope/limitations.
- `verify.py`, `verify.sh` — self-contained verifier (`PYTHONDONTWRITEBYTECODE=1`).
- `compute_clusters.py` — deterministic generator for `data/na_clusters_benchmark.json`.
- `data/na_clusters_benchmark.json` — full benchmark data ($\mathrm{Na}_8$–$\mathrm{Na}_{92}$, convergence tests, bulk plasmon table).
- `summary.json` — machine-readable theorem summary.
- `check_output.txt` — exact stdout of `bash verify.sh`.
- `log.md` — chronological research log.
- `manifest.json` — SHA-256 and byte counts for all committed files (excluding itself).
- `trace/events.jsonl` — redacted session tool trace.

## Honest Scope

This is a **partial result**: `OF-SH-QHT` matches exact $f_T^{\mathrm{FEG}}(q,\omega)$ at $q\to 0$ (all $\omega$) and through $O(q^2)$ at $\omega=0$, $\omega\to\infty$, and $O(\omega^{-2})$, and reproduces bulk plasmon dispersion through $O(q^4)$, static polarizabilities within a few percent, and $1/R$-scaling Landau-damping envelopes on finite jellium spheres without fitted parameters. It does **not** capture the exact Kohn-anomaly cut shift to $[\eta-1, \eta+1]$ at finite $q\gtrsim 2k_F$, discrete single-particle shell fragmentation peaks of small clusters, interband $d$-electron screening, phonon/disorder losses, or arbitrary nonlinear/3D-atomistic geometries.
