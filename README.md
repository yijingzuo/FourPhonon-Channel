# FourPhonon-Channel

[![Version](https://img.shields.io/badge/version-v0.2.0-blue.svg)](CHANGELOG.md)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-green.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](pyproject.toml)

Channel-resolved three- and four-phonon scattering analysis based on **acoustic/optical (A/O) mode composition**, featuring **branch-crossing-free D-type Wigner–Seitz eigenvector projection** embedded directly inside the `FourPhonon`/`ShengBTE` scattering loops.

> **Independent extension:** This project is an independent extension and analysis tool for [FourPhonon](https://github.com/FourPhonon/FourPhonon) and [ShengBTE](https://www.shengbte.org/) under `GPL-3.0-only`, and is not the official FourPhonon distribution.

---

## Key Features

- **Full A/O composition decomposition** on the exact upstream event set:
  - **Three-phonon (3ph) channels:** `AAA`, `AAO`, `AOO`, `OOO`
  - **Four-phonon (4ph) channels:** `AAAA`, `AAAO`, `AAOO`, `AOOO`, `OOOO`
- **Branch-crossing-free eigenvector projection (new in v0.2.0):**
  - Automatic C-type to D-type gauge audit using Wigner–Seitz first-Brillouin-zone wave vectors $\mathbf{q}_{\mathrm{WS}}$.
  - Mass-weighted rigid-translation acoustic character $w_{\mathrm{A}}(\mathbf{q}, s) \in [0, 1]$ satisfying the exact completeness sum rule $\sum_{s} w_{\mathrm{A}}(\mathbf{q}, s) = 3$ across arbitrary $N_{\mathrm{atoms}}$ primitive cells.
  - Simultaneous evaluation of **three complementary A/O partitioning schemes** on identical scattering events:
    1. **Continuous soft-weight multinomial projection** (`BTE.Scatt{3,4}_eig_*`)
    2. **Hard top-3 eigenvector identification** (`BTE.Scatt{3,4}_top3_*`)
    3. **Conventional frequency-order reference ($s \le 3$)** (`BTE.Scatt{3,4}_*`)
- **Machine-precision closure & auditing:** Built-in per-mode closure diagnostics against upstream `BTE.w_3ph` and `BTE.w_4ph` ($< 10^{-13}$ relative residual internally) plus full-BZ eigenvector normalization and sum-rule audits (`BTE.acoustic_weights`, `BTE.acoustic_weights_audit`).
- **Python post-processing CLI & tests:** Validate, summarize, compare pressures, audit eigenvector-projected runs, and generate publication-ready channel plots.

This composition decomposition is **orthogonal** to upstream FourPhonon's process-topology decomposition (`+`/`-` for 3ph; `++`/`+-`/`--` for 4ph): **A/O composition** identifies *which phonon sectors* participate, whereas **topology** identifies *how* the scattering process occurs.

![MgTe 0 GPa scattering channels](examples/MgTe/figures/mgte_0gpa_channels.png)

---

## Supported Scope

- **v0.2.0 (eigenvector-projected A/O channels — recommended):** Supports **arbitrary primitive cell sizes** ($N_{\mathrm{bands}} = 3 N_{\mathrm{atoms}}$, including hybridized soft/complex lattices such as 3-atom antifluorites $\mathrm{Rb_2Se}$ and $\mathrm{Rb_2Te}$ where low-lying optical modes cross acoustic branches at 66.9%–74.3% of BZ wave vectors, as well as 2-atom rocksalt/zincblende systems such as $\mathrm{MgTe}$ and $\mathrm{CdTe}$).
- **v0.1.0 (legacy frequency-order patch `patches/fourphonon_channel.patch`):** Assigns branches `1–3` as acoustic and `4–6` as optical. Validated for two-atom primitive cells (`Nbands = 6`) without strong acoustic–optical band crossing.

---

## Theory

For each target mode $(\mathbf{q}, s)$, the total 3ph and 4ph RTA scattering rates decompose with exact algebraic closure:

$$
\Gamma_{3\mathrm{ph}} = \Gamma_{AAA} + \Gamma_{AAO} + \Gamma_{AOO} + \Gamma_{OOO},
$$

$$
\Gamma_{4\mathrm{ph}} = \Gamma_{AAAA} + \Gamma_{AAAO} + \Gamma_{AAOO} + \Gamma_{AOOO} + \Gamma_{OOOO}.
$$

Bookkeeping accumulates the **exact same per-event contribution** $g$ computed inside upstream FourPhonon—including Bose–Einstein occupation factors, anharmonic matrix elements, energy-conservation broadening/tetrahedron weights, symmetry multiplicities, and the upstream `1/2` double-counting factor for 3ph emission (`-`) channels. No scattering physics is reimplemented in Python.

### Branch-Crossing-Free D-Type Eigenvector Projection (v0.2.0)

In lattices where low-lying optical branches intersect acoustic dispersions, fixed frequency-order indexing ($s \le 3$) misassigns acoustic and optical character across a substantial portion of the Brillouin zone. `FourPhonon-Channel v0.2.0` resolves this directly inside `fortran/processes.f90` (`init_acoustic_weights`, `accum_ao3_eig`, `accum_ao4_eig`):

1. **Wigner–Seitz C-type to D-type Gauge Transform:** Each ShengBTE/FourPhonon eigenvector $\mathbf{e}_{\mathbf{q}s}^{(C)}$ is transformed into the D-type plane-wave gauge using the shortest Wigner–Seitz first-BZ wave vector $\mathbf{q}_{\mathrm{WS}}$:

$$
e_{\mathbf{q}s,a\alpha}^{(D)} = e^{i\sigma \mathbf{q}_{\mathrm{WS}} \cdot \mathbf{r}_a}\, e_{\mathbf{q}s,a\alpha}^{(C)}, \qquad \sigma \in \{-1, +1, 0\},
$$

where the gauge sign $\sigma$ is automatically selected to minimize full-BZ acoustic weight leakage above branch 3.

2. **Continuous Acoustic Character Weight:** Projecting $\mathbf{e}_{\mathbf{q}s}^{(D)}$ onto the three orthonormal mass-weighted rigid-translation basis vectors yields:

$$
w_{\mathrm{A}}(\mathbf{q}, s) = \frac{1}{M_{\mathrm{tot}}} \sum_{\alpha=1}^{3} \left| \sum_{a=1}^{N_{\mathrm{atoms}}} \sqrt{m_a}\, e_{\mathbf{q}s,a\alpha}^{(D)} \right|^2 \in [0, 1], \qquad w_{\mathrm{O}}(\mathbf{q}, s) = 1 - w_{\mathrm{A}}(\mathbf{q}, s),
$$

with $M_{\mathrm{tot}} = \sum_{a} m_a$, satisfying the exact completeness sum rule $\sum_{s=1}^{3 N_{\mathrm{atoms}}} w_{\mathrm{A}}(\mathbf{q}, s) = 3$ at every wave vector $\mathbf{q}$ to machine precision ($< 10^{-13}$).

3. **Exact Multinomial Soft-Weight Partitioning:** Each accepted event with contribution $g$ is partitioned continuously using $\prod_k \bigl(w_{\mathrm{A}}^{(k)} + w_{\mathrm{O}}^{(k)}\bigr) = 1$ (e.g., $\Gamma_{AAA}^{\mathrm{eig}} \mathrel{+}= g\, a_1 a_2 a_3$, $\Gamma_{AAO}^{\mathrm{eig}} \mathrel{+}= g\,(a_1 a_2 o_3 + a_1 o_2 a_3 + o_1 a_2 a_3)$, and analogously for 4ph), while simultaneously recording hard top-3 eigenvector (`top3`) and frequency-order (`s <= 3`) channels.

See [docs/theory.md](docs/theory.md) for full derivations and notation.

---

## Workflow Scope

FourPhonon-Channel is an instrumentation and analysis extension, not a standalone BTE solver or force-constant generator. It does not run DFT, fit IFCs, or perform SCPH calculations.

```text
DFT / force-constant generation
        -> valid FourPhonon input directory (CONTROL + 2nd/3rd/4th IFCs)
        -> FourPhonon compiled with FourPhonon-Channel instrumentation
        -> official totals/topologies + A/O channel files (eig, top3, branch)
        -> FourPhonon-Channel Python validation, comparison, and plotting
```

---

## Prerequisites

- A working upstream **FourPhonon / ShengBTE** build environment (Fortran compiler, MPI Fortran wrapper, BLAS/LAPACK, `spglib`, GNU Make, and a local `Src/arch.make`).
- **Python >= 3.9** and **NumPy** for post-processing; **Matplotlib** for plotting; **pytest** (optional) for running the test suite.

No machine-specific `arch.make`, compiler paths, executables, or private force constants are distributed in this repository.

---

## Installation

### 1. Build the instrumented FourPhonon executable

- **Option A — v0.2.0 (D-type eigenvector projection + three-scheme output, recommended):**
  Start from a clean upstream [FourPhonon](https://github.com/FourPhonon/FourPhonon) source tree (2023+ / coherent-enabled branch), copy the three modified GPL-3.0 source files from `fortran/` into `FourPhonon/Src/` (all upstream copyright headers are preserved), and build with your local `Src/arch.make`:

  ```bash
  git clone https://github.com/FourPhonon/FourPhonon.git
  cd FourPhonon
  cp /path/to/FourPhonon-Channel/fortran/{config.f90,processes.f90,ShengBTE.f90} Src/
  cd Src
  # Configure Src/arch.make for your compiler, MPI, BLAS/LAPACK, and spglib.
  make
  ```

- **Option B — v0.1.0 (minimal patch against FourPhonon `v1.1`, frequency-order only, 2-atom cells):**

  ```bash
  git clone https://github.com/FourPhonon/FourPhonon.git
  cd FourPhonon
  git checkout v1.1
  git apply --check /path/to/FourPhonon-Channel/patches/fourphonon_channel.patch
  git apply /path/to/FourPhonon-Channel/patches/fourphonon_channel.patch
  cd Src
  make
  ```

### 2. Install the Python post-processing package

```bash
cd /path/to/FourPhonon-Channel
python -m pip install '.[plot,test]'
```

Full build notes: [docs/installation.md](docs/installation.md) and [patches/README.md](patches/README.md).

---

## Usage

1. Run the compiled executable in a valid FourPhonon input directory. It produces the standard `BTE.w_*` outputs alongside the A/O channel and eigenvector-audit files.
2. Validate channel closure (branch-order three-way validation):

```bash
fourphonon-channel validate /path/to/calculation/T300K
```

3. Validate and compare all three v0.2.0 schemes (`branch`, `top3`, `eig_soft`) plus the acoustic-weight audit:

```bash
python -m fourphonon_channel.eigenvector_validation /path/to/0GPa/T300K
# Optional pressure comparison (e.g., 0 GPa vs 5 GPa):
python -m fourphonon_channel.eigenvector_validation /path/to/0GPa/T300K --compare /path/to/5GPa/T300K
```

4. Summarize acoustic target modes, plot channels, or compare two states:

```bash
fourphonon-channel summarize /path/to/calculation/T300K --acoustic-targets
fourphonon-channel plot /path/to/calculation/T300K --output channels.png
fourphonon-channel compare /path/to/0GPa/T300K /path/to/5GPa/T300K --output comparison.csv
```

---

## Output Files

| Category | Files written | Description |
| :--- | :--- | :--- |
| **v0.2.0 Soft-weight eigenvector** | `BTE.Scatt3_eig_{AAA,AAO,AOO,OOO}`<br>`BTE.Scatt4_eig_{AAAA,AAAO,AAOO,AOOO,OOOO}` | Continuous multinomial A/O projection ($w_{\mathrm{A}}, w_{\mathrm{O}}$) |
| **v0.2.0 Hard top-3 eigenvector** | `BTE.Scatt3_top3_{AAA,AAO,AOO,OOO}`<br>`BTE.Scatt4_top3_{AAAA,AAAO,AAOO,AOOO,OOOO}` | Top-3 $w_{\mathrm{A}}(\mathbf{q}, s)$ modes assigned as acoustic at each $\mathbf{q}$ |
| **Frequency-order reference** | `BTE.Scatt3_{AAA,AAO,AOO,OOO}`<br>`BTE.Scatt4_{AAAA,AAAO,AAOO,AOOO,OOOO}` | Conventional $s \le 3$ acoustic / $s \ge 4$ optical baseline |
| **Eigenvector audit (v0.2.0)** | `BTE.acoustic_weights`<br>`BTE.acoustic_weights_audit` | Per-mode $w_{\mathrm{A}}(\mathbf{q}, s)$, top-3 flag, gauge check, and sum-rule residuals |
| **Closure diagnostics** | `BTE.Scatt3_closure`, `BTE.Scatt4_closure`<br>`BTE.Scatt_AO_closure_summary` | Per-mode absolute and relative closure residuals vs. upstream totals |

Channel file columns:

```text
mode_index  q_index  branch  omega(rad/ps)  scattering_rate(THz)
```

Ordinary frequency is $f(\mathrm{THz}) = \omega(\mathrm{rad/ps}) / (2\pi)$. Numerically, $1\ \mathrm{THz} = 1\ \mathrm{ps}^{-1}$. See [docs/output_format.md](docs/output_format.md).

---

## Validation

- **MgTe reference benchmark (0 GPa, 300 K, 282 irreducible target modes):**
  - Internal 3ph maximum absolute closure residual: `1.94289e-16 THz`
  - Internal 4ph maximum absolute closure residual: `2.22045e-16 THz`
  - Three-way comparison (`original total = official topology sum = A/O sum`): `0 / 282` failed modes
  - Text-level residual against upstream `BTE.w_*` (~10 significant digits): `~1e-10 THz`
- **v0.2.0 eigenvector sum-rule & closure checks:** Verified across 2-atom ($\mathrm{MgTe}$, $\mathrm{CdTe}$) and 3-atom antifluorite ($\mathrm{Rb_2Se}$, $\mathrm{Rb_2Te}$) systems at 0 and 5 GPa, with $\max |\sum_s w_{\mathrm{A}}(\mathbf{q}, s) - 3| < 10^{-13}$ and mode-by-mode soft-weight closure residual $< 10^{-13}$.

Run the packaged automated tests:

```bash
python tests/run_tests.py
python -m pytest -q
fourphonon-channel validate tests/reference
```

See [docs/validation.md](docs/validation.md) and [examples/MgTe/README.md](examples/MgTe/README.md).

---

## License and Attribution

Upstream FourPhonon and ShengBTE are licensed under **GNU GPL v3**. This repository is distributed under **`GPL-3.0-only`** (`LICENSE`); the three modified Fortran source files in `fortran/` preserve all original upstream copyright and license headers and mark all additions. See [docs/license-audit.md](docs/license-audit.md).

---

## Citation

If you use `FourPhonon-Channel` in published work, please cite this software together with the upstream **FourPhonon** and **ShengBTE** papers (full metadata in [CITATION.cff](CITATION.cff)):

```bibtex
@software{zuo_2026_fourphonon_channel,
  author       = {Zuo, Yijing},
  title        = {FourPhonon-Channel: Acoustic/Optical Channel-Resolved Three- and Four-Phonon Scattering Analysis with Branch-Crossing-Free Eigenvector Projection},
  version      = {0.2.0},
  year         = {2026},
  url          = {https://github.com/yijingzuo/FourPhonon-Channel}
}

@article{han_2022_fourphonon,
  author  = {Han, Zherui and Yang, Xiaolong and Li, Wu and Feng, Tianli and Ruan, Xiulin},
  title   = {FourPhonon: An extension module to ShengBTE for computing four-phonon scattering rates and thermal conductivity},
  journal = {Computer Physics Communications},
  volume  = {270},
  pages   = {108179},
  year    = {2022},
  doi     = {10.1016/j.cpc.2021.108179}
}

@article{li_2014_shengbte,
  author  = {Li, Wu and Carrete, Jes{\'u}s and Katcho, Nebil A. and Mingo, Natalio},
  title   = {ShengBTE: A solver of the Boltzmann transport equation for phonons},
  journal = {Computer Physics Communications},
  volume  = {185},
  pages   = {1747--1758},
  year    = {2014},
  doi     = {10.1016/j.cpc.2014.02.015}
}
```
