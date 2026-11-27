# Changelog

## [0.2.0] - 2026-11-28

### Added
- **D-type Wigner--Seitz First-Brillouin-Zone Eigenvector Projection** directly inside the `FourPhonon`/`ShengBTE` 3ph and 4ph event loops (`fortran/ShengBTE.f90`, `fortran/processes.f90`, `fortran/config.f90`), eliminating acoustic--optical branch-crossing bias (affecting 66.9%--74.3% of mesh wave vectors in hybridized antifluorites such as Rb2Se and Rb2Te).
- Continuous soft-weight multinomial channel outputs (`BTE.Scatt3_eig_{AAA,AAO,AOO,OOO}`, `BTE.Scatt4_eig_{AAAA,AAAO,AAOO,AOOO,OOOO}`) with exact mode-by-mode closure (relative residual $< 10^{-13}$).
- Hard top-3 eigenvector translational-projection outputs (`BTE.Scatt3_top3_*`, `BTE.Scatt4_top3_*`) alongside original frequency-order outputs (`s <= 3`) evaluated simultaneously on the identical scattering event set.
- Full-Brillouin-zone mode acoustic-weight diagnostic output (`BTE.mode_acoustic_weight`) auditing eigenvector normalization and sum rule $\sum_s w_A(\mathbf{q},s) = 3$.
- `src/fourphonon_channel/eigenvector_validation.py` and updated `patches/fourphonon_channel_v0.2.0_eigenvector.patch`.

## 0.1.0 — 2026-10-06

- Added event-level acoustic/optical composition bookkeeping for three-phonon and four-phonon scattering.
- Added per-mode channel outputs and numerical closure diagnostics.
- Added validation, summary, comparison, and plotting tools.
- Added a compact validated MgTe reference dataset and automated tests.

This release is a patch and analysis-tool distribution; it does not redistribute the complete FourPhonon source tree.
