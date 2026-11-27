# FourPhonon Patches & Modified Sources

This directory contains source diffs for `FourPhonon`.

## 1. v0.2.0 — D-Type Eigenvector Projection (Recommended)

Because v0.2.0 instruments `config.f90`, `ShengBTE.f90`, and `processes.f90` (adding `init_acoustic_weights`, `accum_ao3_eig`, and `accum_ao4_eig`) on top of the 2023+ coherent-enabled `FourPhonon` source tree, the complete modified GPL-3.0 files are provided directly in [`../fortran/`](../fortran/):

- `fortran/config.f90`
- `fortran/processes.f90`
- `fortran/ShengBTE.f90`

Copy these three files into `FourPhonon/Src/` and compile with your local `Src/arch.make`.

`fourphonon_channel_v0.2.0_eigenvector.patch` records the `config.f90` and `ShengBTE.f90` driver/output diff (including modern `gfortran` `.eqv.` fixes and coherent-conductivity format-string fixes) for reference.

## 2. v0.1.0 — Frequency-Order Patch (`FourPhonon v1.1`)

`fourphonon_channel.patch` targets the official FourPhonon **v1.1** tag and implements frequency-order A/O bookkeeping (branches `1–3` acoustic, `4–6` optical; validated for two-atom primitive cells with `Nbands = 6`).

Apply from the root of a clean upstream checkout:

```bash
git checkout v1.1
git apply --check /path/to/FourPhonon-Channel/patches/fourphonon_channel.patch
git apply /path/to/FourPhonon-Channel/patches/fourphonon_channel.patch
cd Src
make
```
