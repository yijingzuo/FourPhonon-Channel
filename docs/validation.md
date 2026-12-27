# Reproducibility and Validation

## 1. Per-Mode Algebraic Closure (v0.1.0 & v0.2.0)

Reference system (compact test fixture in `tests/reference/`): zinc-blende **MgTe** ($F\bar{4}3m$, 0 GPa, 300 K, two-atom primitive cell, $N_b = 6$, 282 irreducible target modes).

Internal per-mode closure against upstream `FourPhonon` totals:

- Three-phonon maximum absolute residual: `1.94289e-16 ps^-1`
- Four-phonon maximum absolute residual: `2.22045e-16 ps^-1`
- Three-way validation (`original total = official topology sum = A/O channel sum`): **282 / 282 modes passed (0 failures)**.

Upstream `BTE.w_*` text files print ~10 significant digits, so text-level residuals are $\sim 10^{-10}\ \mathrm{ps}^{-1}$, while internal Fortran double-precision closure reaches $\sim 10^{-16}\ \mathrm{ps}^{-1}$ (relative residual $< 10^{-13}$). Automated tests use `atol=2e-9` and `rtol=2e-9`.

> **Convention note:** Throughout `FourPhonon-Channel`, $\Gamma_\lambda = \tau_\lambda^{-1}$ denotes the **inverse phonon lifetime** (not the self-energy half-width), with $1\ \mathrm{THz} \equiv 1\ \mathrm{ps}^{-1}$ numerically in ShengBTE/FourPhonon scattering-rate output files.
>
> **Structural zeros note:** For acoustic target modes, `OOO` and `OOOO` vanish identically under **hard** mode classification (`branch` $s\le 3$ and `top3` eigenvector schemes). Under **continuous soft-weight projection** (`eig_soft`), a hybridized mode with non-zero optical character $w_{\mathrm{O}}(\mathbf{q},s) > 0$ naturally receives a continuous `OOO`/`OOOO` weight proportional to $w_{\mathrm{O}}$, while still preserving exact mode-by-mode algebraic closure.

---

## 2. Full-BZ D-Type Eigenvector Audit (v0.2.0, Four Benchmark Systems)

Validated across all $N_q = 1{,}000$ wave vectors ($10\times 10\times 10$ mesh) at 300 K (SCPH+NAC) for two-atom zinc-blende ($\mathrm{CdTe}$, $\mathrm{MgTe}$; $N_b = 6$) and three-atom hybridized antifluorite ($\mathrm{Rb_2Se}$, $\mathrm{Rb_2Te}$; $N_b = 9$) crystals at 0 and 5 GPa:

| Material | Pressure (GPa) | $\max\left|\|\mathbf{e}\|^2 - 1\right|$ | $\max\left|\sum_s w_{\mathrm{A}} - 3\right|$ | Mean leakage $\langle L_{\ge 4}\rangle$ | Branch-crossing mismatch $f_{\mathrm{cross}}$ (%) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $\mathrm{CdTe}$ | 0 | $2.44 \times 10^{-14}$ | $4.00 \times 10^{-14}$ | `0.765` | `17.7` |
| $\mathrm{CdTe}$ | 5 | $2.55 \times 10^{-14}$ | $3.55 \times 10^{-14}$ | `0.801` | `20.9` |
| $\mathrm{MgTe}$ | 0 | $2.11 \times 10^{-14}$ | $4.00 \times 10^{-14}$ | `0.344` | `0.0` |
| $\mathrm{MgTe}$ | 5 | $2.22 \times 10^{-14}$ | $3.55 \times 10^{-14}$ | `0.374` | `0.0` |
| $\mathrm{Rb_2Se}$ | 0 | $2.78 \times 10^{-14}$ | $5.33 \times 10^{-14}$ | `0.977` | `74.3` |
| $\mathrm{Rb_2Se}$ | 5 | $2.66 \times 10^{-14}$ | $4.88 \times 10^{-14}$ | `1.205` | `71.7` |
| $\mathrm{Rb_2Te}$ | 0 | $2.78 \times 10^{-14}$ | $4.00 \times 10^{-14}$ | `0.950` | `67.1` |
| $\mathrm{Rb_2Te}$ | 5 | $2.66 \times 10^{-14}$ | $4.44 \times 10^{-14}$ | `1.197` | `66.9` |

Key findings:
1. **Exact completeness:** Eigenvector normalization and the $\sum_s w_{\mathrm{A}}(\mathbf{q},s) = 3$ completeness sum rule hold to $\le 5.33 \times 10^{-14}$ across every wave vector and crystal family.
2. **Severe failure of $s \le 3$ in hybridized lattices:** Frequency-order indexing matches the top-3 acoustic-character eigenvectors everywhere in wide-gap $\mathrm{MgTe}$ (`0.0%` mismatch), yet misassigns `17.7%–20.9%` of $\mathbf{q}$-points in $\mathrm{CdTe}$ and `66.9%–74.3%` in hybridized antifluorites $\mathrm{Rb_2Te}$ and $\mathrm{Rb_2Se}$.
3. **BZ-normalized cross-crystal comparison:** Normalizing channel rates via the star-multiplicity-weighted per-mode average $\bar{\Gamma}_{\mathrm{ch}}^{\mathrm{BZ}} = (N_q N_b)^{-1}\sum_{\mathbf{q}\in\mathrm{IBZ}}\sum_s w_{\mathbf{q}}\Gamma_{\mathbf{q}s,\mathrm{ch}}$ places 6-branch and 9-branch crystals on an equal footing. See [examples/Rb2Te/README.md](../examples/Rb2Te/README.md) for the complete $\mathrm{Rb_2Te}$ case study.
