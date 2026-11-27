# Output Format

## 1. Scattering Channel Files

In each temperature directory (`T<temp>K`), the instrumented executable writes A/O composition-resolved scattering rates alongside the standard upstream `BTE.w_*` files:

### Frequency-order reference (v0.1.0 & v0.2.0)

- `BTE.Scatt3_AAA`, `BTE.Scatt3_AAO`, `BTE.Scatt3_AOO`, `BTE.Scatt3_OOO`
- `BTE.Scatt4_AAAA`, `BTE.Scatt4_AAAO`, `BTE.Scatt4_AAOO`, `BTE.Scatt4_AOOO`, `BTE.Scatt4_OOOO`

### Continuous soft-weight eigenvector projection (v0.2.0)

- `BTE.Scatt3_eig_AAA`, `BTE.Scatt3_eig_AAO`, `BTE.Scatt3_eig_AOO`, `BTE.Scatt3_eig_OOO`
- `BTE.Scatt4_eig_AAAA`, `BTE.Scatt4_eig_AAAO`, `BTE.Scatt4_eig_AAOO`, `BTE.Scatt4_eig_AOOO`, `BTE.Scatt4_eig_OOOO`

### Hard top-3 eigenvector identification (v0.2.0)

- `BTE.Scatt3_top3_AAA`, `BTE.Scatt3_top3_AAO`, `BTE.Scatt3_top3_AOO`, `BTE.Scatt3_top3_OOO`
- `BTE.Scatt4_top3_AAAA`, `BTE.Scatt4_top3_AAAO`, `BTE.Scatt4_top3_AAOO`, `BTE.Scatt4_top3_AOOO`, `BTE.Scatt4_top3_OOOO`

### Column layout of channel files

Every `BTE.Scatt3_*` and `BTE.Scatt4_*` file uses the same five-column whitespace-delimited format (`(3I10,2E24.14)`):

```text
mode_index  q_index  branch  omega(rad/ps)  scattering_rate(THz)
```

Line ordering matches the upstream branch-major `BTE.w_*` ordering (`do i = 1, Nbands; do ll = 1, Nlist`). Convert angular frequency to ordinary frequency using:

$$
f(\mathrm{THz}) = \frac{\omega(\mathrm{rad/ps})}{2\pi}.
$$

Numerically, $1\ \mathrm{THz} = 1\ \mathrm{ps}^{-1}$, so scattering rates labeled `THz` may equivalently be plotted in $\mathrm{ps}^{-1}$.

---

## 2. Closure Diagnostic Files

- `BTE.Scatt3_closure`, `BTE.Scatt4_closure`: eight columns (`(3I10,5E24.14)`):

```text
mode_index  q_index  branch  omega(rad/ps)  upstream_total  ao_sum  abs_residual  rel_residual
```

- `BTE.Scatt_AO_closure_summary`: maximum absolute and relative closure residuals across all irreducible modes for 3ph and 4ph.

---

## 3. Eigenvector Acoustic-Weight Files (v0.2.0)

Written in the calculation root directory immediately after phonon diagonalization (`init_acoustic_weights`):

- `BTE.acoustic_weights`: six columns (`(3I10,2E24.14,I6)`):

```text
mode_index  q_index  branch  omega(rad/ps)  w_A  isA_top3
```

  where `w_A` $\in [0, 1]$ is the D-type rigid-translation acoustic weight $w_{\mathrm{A}}(\mathbf{q}, s)$, and `isA_top3` $\in \{0, 1\}$ marks whether branch $s$ is among the top-3 acoustic-character branches at wave vector `q_index`.

- `BTE.acoustic_weights_audit`: key-value summary auditing the D-type gauge transform and completeness sum rule across the full mesh:
  - `gauge_L_ge4_neg_pos_zero`: full-BZ leakage $L_{\ge 4}$ for $\sigma = -1, +1, 0$
  - `selected_gauge_sign`: automatically selected gauge sign $\sigma$
  - `max_norm_err`: $\max_{\mathbf{q}, s} \bigl|\|\mathbf{e}_{\mathbf{q}s}\|^2 - 1\bigr|$
  - `max_sum_wA_minus_3`: $\max_{\mathbf{q}} \bigl|\sum_s w_{\mathrm{A}}(\mathbf{q}, s) - 3\bigr|$
  - `full_bz_mean_L_ge4`: full-BZ mean acoustic weight above branch 3 in the selected gauge
  - `top3_diff_qpoints_total`: count of mesh $\mathbf{q}$-points where the top-3 eigenvector set differs from branches `{1, 2, 3}`, followed by total `nptk`.
