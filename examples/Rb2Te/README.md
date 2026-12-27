# Rb₂Te Hybridized Antifluorite Validation Example (D-Type Eigenvector Projection)

This example demonstrates why **Wigner–Seitz D-type eigenvector projection** (`FourPhonon-Channel v0.2.0`) is essential in soft, hybridized lattices where low-lying optical modes intersect acoustic dispersions across the Brillouin zone.

Unlike wide-gap zinc-blende MgTe (where conventional frequency-order indexing $s \le 3$ has **0.0%** branch-crossing mismatch), antifluorite **$\mathrm{Rb_2Te}$** ($Fm\bar{3}m$, 3 atoms per primitive cell, $N_{\mathrm{bands}} = 9$) has no acoustic–optical phonon gap. Under hydrostatic compression (0 and 5 GPa at 300 K with SCPH+NAC), the longitudinal-acoustic (LA) branch rises directly through the low-lying optical manifold into **branch 6**.

![Rb2Te D-type eigenvector validation](figures/rb2te_dtype_validation.png)

---

## 1. Full-BZ D-Type Acoustic Weight Audit (10 × 10 × 10 Mesh, 1,000 q-Points)

Using the C-type to D-type transformation $e_{\mathbf{q}s,a\alpha}^{(D)} = e^{-i\mathbf{q}_{\mathrm{WS}}\cdot\mathbf{r}_a} e_{\mathbf{q}s,a\alpha}^{(C)}$ (Maradudin & Vosko, 1968) and mass-weighted rigid-translation projection inside `fortran/processes.f90`:

| State (300 K SCPH+NAC) | $\max\left|\|\mathbf{e}\|^2 - 1\right|$ | $\max\left|\sum_{s=1}^{9} w_{\mathrm{A}} - 3\right|$ | Mean leakage $\langle L_{\ge 4}\rangle$ | Branch-crossing mismatch $f_{\mathrm{cross}}$ |
| :--- | :---: | :---: | :---: | :---: |
| $\mathrm{Rb_2Te}$ (0 GPa) | $2.78 \times 10^{-14}$ | $4.00 \times 10^{-14}$ | `0.950` | **67.1%** (671 / 1,000 $\mathbf{q}$-points) |
| $\mathrm{Rb_2Te}$ (5 GPa) | $2.66 \times 10^{-14}$ | $4.44 \times 10^{-14}$ | `1.197` | **66.9%** (669 / 1,000 $\mathbf{q}$-points) |

### Branch-by-Branch Mean Acoustic Character $\langle w_{\mathrm{A}}\rangle$

Across the high-symmetry dispersion path ($\Gamma$–X–M–$\Gamma$–R–M), frequency-ordered **branch 6** carries **more acoustic character than nominal acoustic branch 3** at 5 GPa:

| Branch $s$ | Nominal ($s\le 3$) | 0 GPa $\langle w_{\mathrm{A}}\rangle$ (median) | 5 GPa $\langle w_{\mathrm{A}}\rangle$ (median) | Physical character |
| :---: | :---: | :---: | :---: | :--- |
| 1 | Acoustic | `0.626` (`0.765`) | `0.722` (`0.806`) | Predominantly TA |
| 2 | Acoustic | `0.807` (`0.822`) | `0.722` (`0.735`) | Predominantly TA |
| **3** | **Acoustic** | `0.635` (`0.839`) | **`0.395` (`0.300`)** | **Heavily mixed with low-lying optical modes** |
| 4 | Optical | `0.118` (`0.107`) | `0.172` (`0.134`) | Mostly optical |
| 5 | Optical | `0.091` (`0.040`) | `0.209` (`0.178`) | Mostly optical |
| **6** | **Optical** | **`0.529` (`0.701`)** | **`0.521` (`0.550`)** | **Carries LA branch ($w_{\mathrm{A}} \to 1.00$ at M)** |
| 7–9 | Optical | `0.048–0.088` | `0.053–0.116` | High-lying optical |

---

## 2. Eliminating Branch-Crossing Bias in Scattering Channels

Because `s <= 3` misclassifies roughly two-thirds of the Brillouin zone in $\mathrm{Rb_2Te}$, frequency-order channel decomposition introduces a qualitative artifact—making the 3ph `AAO` channel appear to *decrease* under 5 GPa compression—whereas both D-type eigenvector schemes (`top3` and continuous `eig_soft`) agree closely and reveal **concurrent pressure enhancement across all four 3ph channels and all acoustic-involving 4ph channels**.

Using the Brillouin-zone star-multiplicity-weighted per-mode average
$$\bar{\Gamma}_{\mathrm{ch}}^{\mathrm{BZ}} = \frac{1}{N_q N_b} \sum_{\mathbf{q}\in\mathrm{IBZ}} \sum_{s=1}^{N_b} w_{\mathbf{q}}\, \Gamma_{\mathbf{q}s,\mathrm{ch}}$$
(where $\Gamma_\lambda = \tau_\lambda^{-1}$ is the inverse phonon lifetime in $\mathrm{ps}^{-1}$, not the self-energy half-width), continuous D-type soft-weight projection yields (300 K, $10\times 10\times 10$ mesh, $N_b = 9$):

| Channel | 0 GPa ($\mathrm{ps}^{-1}$) | 5 GPa ($\mathrm{ps}^{-1}$) | $\Delta$ ($\mathrm{ps}^{-1}$) |
| :--- | :---: | :---: | :---: |
| `AAA` | `0.008` | `0.028` | `+0.020` |
| `AAO` | `0.064` | `0.101` | `+0.037` |
| `AOO` | `0.126` | `0.171` | `+0.045` |
| `OOO` | `0.023` | `0.058` | `+0.035` |
| `AAAA` | `0.000` | `0.006` | `+0.005` |
| `AAAO` | `0.003` | `0.011` | `+0.008` |
| `AAOO` | `0.010` | `0.020` | `+0.010` |
| `AOOO` | `0.021` | `0.018` | `-0.003` |
| `OOOO` | `0.025` | `0.014` | `-0.011` |
| **Total** | **`0.281`** | **`0.426`** | **`+0.145` (+51.7%)** |

Mode-by-mode closure against upstream `BTE.w_3ph` and `BTE.w_4ph` holds to $< 10^{-13}$ internally across all 423 irreducible modes.

---

## 3. Reproducing the Three-Scheme Audit on Your Own Run

```bash
# Audit D-type eigenvector weights and validate branch / top3 / eig_soft closure
python -m fourphonon_channel.eigenvector_validation /path/to/Rb2Te_0GPa/T300K \
  --compare /path/to/Rb2Te_5GPa/T300K \
  --csv rb2te_3scheme_comparison.csv
```

> Full production force constants and scattering datasets for $\mathrm{Rb_2Te}$, $\mathrm{Rb_2Se}$, $\mathrm{CdTe}$, and $\mathrm{MgTe}$ are archived in the companion Zenodo dataset (reserved DOI: `10.5281/zenodo.19441110`).
