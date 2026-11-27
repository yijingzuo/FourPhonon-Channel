# Theory and Classification

`FourPhonon-Channel` classifies every accepted three-phonon (3ph) and four-phonon (4ph) scattering event directly inside the upstream `FourPhonon` scattering loops. It accumulates the **exact same per-event scattering contribution** $g$ as upstream `FourPhonon`, without altering or reimplementing matrix elements, Bose–Einstein populations, energy conservation, prefactors, symmetry multiplicities, or process topology.

---

## 1. Acoustic/Optical (A/O) Composition Decomposition

For each target mode $(\mathbf{q}, s)$, classifying all participating phonons into acoustic ($A$) and optical ($O$) sectors yields four unordered 3ph composition channels and five unordered 4ph composition channels:

$$
\Gamma_{3\mathrm{ph}}(\mathbf{q}, s) = \Gamma_{AAA} + \Gamma_{AAO} + \Gamma_{AOO} + \Gamma_{OOO},
$$

$$
\Gamma_{4\mathrm{ph}}(\mathbf{q}, s) = \Gamma_{AAAA} + \Gamma_{AAAO} + \Gamma_{AAOO} + \Gamma_{AOOO} + \Gamma_{OOOO}.
$$

Composition and topology are **orthogonal labels**:

- **A/O composition** answers *which phonon sectors* participate (`AAA`–`OOO`, `AAAA`–`OOOO`).
- **Upstream topology** answers *how* the scattering occurs (`+`/`-` for 3ph; `++`/`+-`/`--` for 4ph).

---

## 2. Branch-Crossing-Free D-Type Eigenvector Projection (v0.2.0)

In complex or soft lattices with low-lying optical modes (e.g., antifluorites such as $\mathrm{Rb_2Se}$ and $\mathrm{Rb_2Te}$), optical branches hybridize with and cross below acoustic branches across large fractions of the Brillouin zone. Assigning acoustic modes purely by frequency rank ($s \le 3$) therefore introduces severe branch-crossing bias.

To eliminate this bias for arbitrary primitive cells ($N_{\mathrm{bands}} = 3 N_{\mathrm{atoms}}$), v0.2.0 computes an intrinsic, basis-independent **acoustic character weight** $w_{\mathrm{A}}(\mathbf{q}, s)$ for every mode on the full $\mathbf{q}$-mesh (`init_acoustic_weights` in `fortran/processes.f90`):

### 2.1 Wigner–Seitz C-type to D-type Gauge Transformation

ShengBTE/FourPhonon stores $\mathbf{q}$-points on $[0, 1)^3$ in reciprocal-lattice coordinates and diagonalizes the C-type dynamical matrix. Wrapping each $\mathbf{q}$-point into the shortest Cartesian wave vector $\mathbf{q}_{\mathrm{WS}}$ in the first Wigner–Seitz Brillouin zone (`ws_cell`) avoids unphysical $\mathbf{G}\cdot\mathbf{r}_a$ phase jumps for non-integer atomic positions. The D-type plane-wave eigenvector is then:

$$
e_{\mathbf{q}s,a\alpha}^{(D)} = e^{i\sigma \mathbf{q}_{\mathrm{WS}} \cdot \mathbf{r}_a}\, e_{\mathbf{q}s,a\alpha}^{(C)}, \qquad \sigma \in \{-1, +1, 0\},
$$

where $a = 1, \dots, N_{\mathrm{atoms}}$ indexes atoms in the primitive cell with Cartesian positions $\mathbf{r}_a$, and $\alpha \in \{x, y, z\}$. The gauge sign $\sigma$ is audited automatically over the full mesh by evaluating the mean acoustic weight leakage above branch 3,

$$
L_{\ge 4}(\sigma) = 3 - \frac{1}{N_{\mathbf{q}}} \sum_{\mathbf{q}} \sum_{s=1}^{3} w_{\mathrm{A}}(\mathbf{q}, s; \sigma),
$$

and selecting the sign $\sigma$ that minimizes $L_{\ge 4}$.

### 2.2 Mass-Weighted Rigid-Translation Projection and Sum Rule

Let $\mathbf{t}_{\beta}$ ($\beta \in \{x, y, z\}$) be the three orthonormal mass-weighted rigid-translation vectors of the primitive cell:

$$
t_{\beta, a\alpha} = \sqrt{\frac{m_a}{M_{\mathrm{tot}}}}\, \delta_{\alpha\beta}, \qquad M_{\mathrm{tot}} = \sum_{a=1}^{N_{\mathrm{atoms}}} m_a.
$$

The continuous acoustic character weight of mode $(\mathbf{q}, s)$ is its squared projection onto the three-dimensional rigid-translation subspace:

$$
w_{\mathrm{A}}(\mathbf{q}, s) = \sum_{\beta=1}^{3} \left| \mathbf{t}_{\beta}^{\dagger} \mathbf{e}_{\mathbf{q}s}^{(D)} \right|^2 = \frac{1}{M_{\mathrm{tot}}} \sum_{\alpha=1}^{3} \left| \sum_{a=1}^{N_{\mathrm{atoms}}} \sqrt{m_a}\, e_{\mathbf{q}s,a\alpha}^{(D)} \right|^2 \in [0, 1],
$$

and its complementary optical character weight is

$$
w_{\mathrm{O}}(\mathbf{q}, s) = 1 - w_{\mathrm{A}}(\mathbf{q}, s) \in [0, 1].
$$

Because $\{\mathbf{e}_{\mathbf{q}s}^{(D)}\}_{s=1}^{3 N_{\mathrm{atoms}}}$ forms a complete orthonormal basis at every $\mathbf{q}$, the weights obey the exact completeness sum rule:

$$
\sum_{s=1}^{3 N_{\mathrm{atoms}}} w_{\mathrm{A}}(\mathbf{q}, s) = 3 \qquad \forall \mathbf{q}.
$$

At $\mathbf{q} = \mathbf{0}$, $w_{\mathrm{A}} = 1$ for the three acoustic translational modes and $w_{\mathrm{A}} = 0$ for all optical modes; at general $\mathbf{q}$ with acoustic–optical hybridization, $w_{\mathrm{A}}(\mathbf{q}, s)$ smoothly quantifies the acoustic fraction of each mixed eigenstate.

### 2.3 Simultaneous Three-Scheme Event Partitioning

For every accepted scattering event with upstream rate contribution $g$, v0.2.0 simultaneously accumulates three complementary A/O channel decompositions on the identical event set:

1. **Continuous soft-weight multinomial projection (`eig`):** Let $a_k = w_{\mathrm{A}}(\mathbf{q}_k, s_k)$ and $o_k = 1 - a_k$ for each participating phonon $k$. Expanding $\prod_{k=1}^{n} (a_k + o_k) = 1$ partitions $g$ continuously across channels:
   - **3ph ($n = 3$):**

$$
\begin{aligned}
\Delta\Gamma_{AAA}^{\mathrm{eig}} &= g\, a_1 a_2 a_3, \\
\Delta\Gamma_{AAO}^{\mathrm{eig}} &= g\,(a_1 a_2 o_3 + a_1 o_2 a_3 + o_1 a_2 a_3), \\
\Delta\Gamma_{AOO}^{\mathrm{eig}} &= g\,(a_1 o_2 o_3 + o_1 a_2 o_3 + o_1 o_2 a_3), \\
\Delta\Gamma_{OOO}^{\mathrm{eig}} &= g\, o_1 o_2 o_3.
\end{aligned}
$$

   - **4ph ($n = 4$):**

$$
\begin{aligned}
\Delta\Gamma_{AAAA}^{\mathrm{eig}} &= g\, a_1 a_2 a_3 a_4, \\
\Delta\Gamma_{AAAO}^{\mathrm{eig}} &= g\,(o_1 a_2 a_3 a_4 + a_1 o_2 a_3 a_4 + a_1 a_2 o_3 a_4 + a_1 a_2 a_3 o_4), \\
\Delta\Gamma_{AAOO}^{\mathrm{eig}} &= g\,(a_1 a_2 o_3 o_4 + a_1 o_2 a_3 o_4 + a_1 o_2 o_3 a_4 + o_1 a_2 a_3 o_4 + o_1 a_2 o_3 a_4 + o_1 o_2 a_3 a_4), \\
\Delta\Gamma_{AOOO}^{\mathrm{eig}} &= g\,(a_1 o_2 o_3 o_4 + o_1 a_2 o_3 o_4 + o_1 o_2 a_3 o_4 + o_1 o_2 o_3 a_4), \\
\Delta\Gamma_{OOOO}^{\mathrm{eig}} &= g\, o_1 o_2 o_3 o_4.
\end{aligned}
$$

   Because the polynomial weights sum identically to unity, mode-by-mode closure holds to machine precision ($< 10^{-13}$).

2. **Hard top-3 eigenvector identification (`top3`):** At each $\mathbf{q}$-point, the three branches with the largest $w_{\mathrm{A}}(\mathbf{q}, s)$ are labeled acoustic ($I_{\mathrm{A}} = 1$) and the remaining $3 N_{\mathrm{atoms}} - 3$ branches optical ($I_{\mathrm{A}} = 0$). Each event is binned into channel index $n_{\mathrm{A}} = \sum_k I_{\mathrm{A}}(\mathbf{q}_k, s_k)$.

3. **Frequency-order baseline (`branch`):** Conventional assignment of branches $1\text{–}3$ as acoustic and $4\text{–}3 N_{\mathrm{atoms}}$ as optical (matching v0.1.0 for two-atom cells with `Nbands = 6`). Comparing `eig`, `top3`, and `branch` on the same event set directly isolates the quantitative impact of acoustic–optical branch crossing.
