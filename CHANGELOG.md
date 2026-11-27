# Changelog

## [0.2.0] - 2026-11-28

### Added
- **D-type Wigner–Seitz First-Brillouin-Zone Eigenvector Projection** directly inside the `FourPhonon`/`ShengBTE` 3ph and 4ph event loops (`fortran/ShengBTE.f90`, `fortran/processes.f90`, `fortran/config.f90`), eliminating acoustic–optical branch-crossing bias across arbitrary $N_{\mathrm{atoms}}$ primitive cells (affecting 66.9%–74.3% of mesh wave vectors in hybridized antifluorites such as $\mathrm{Rb_2Se}$ and $\mathrm{Rb_2Te}$).
- Continuous soft-weight multinomial channel outputs (`BTE.Scatt3_eig_{AAA,AAO,AOO,OOO}`, `BTE.Scatt4_eig_{AAAA,AAAO,AAOO,AOOO,OOOO}`) with exact mode-by-mode closure (relative residual $< 10^{-13}$).
- Hard top-3 eigenvector translational-projection outputs (`BTE.Scatt3_top3_*`, `BTE.Scatt4_top3_*`) alongside original frequency-order outputs (`s <= 3`) evaluated simultaneously on the identical scattering event set.
- Full-Brillouin-zone mode acoustic-weight and audit outputs (`BTE.acoustic_weights`, `BTE.acoustic_weights_audit`) verifying eigenvector normalization, automatic gauge sign selection, and completeness sum rule $\sum_s w_{\mathrm{A}}(\mathbf{q}, s) = 3$.
- Reusable `fourphonon_channel.eigenvector_validation` CLI/library module for auditing and comparing `branch`, `top3`, and `eig_soft` outputs across arbitrary user run directories.

### Fixed
- Converted GitHub Markdown math blocks in `README.md`, `docs/theory.md`, and `docs/output_format.md` from `\[ ... \]` to `$$ ... $$` for native GitHub MathJax rendering.
- Removed machine-specific paths from `src/fourphonon_channel/eigenvector_validation.py` and `patches/fourphonon_channel_v0.2.0_eigenvector.patch`.

## [0.1.0] - 2026-10-06

- Added event-level acoustic/optical composition bookkeeping for three-phonon and four-phonon scattering.
- Added per-mode channel outputs and numerical closure diagnostics.
- Added validation, summary, comparison, and plotting tools.
- Added a compact validated MgTe reference dataset and automated tests.
