# Installation

## Scope

`FourPhonon-Channel` has two components:

1. **Fortran instrumentation** for an existing `FourPhonon`/`ShengBTE` source build (`fortran/` for v0.2.0 eigenvector projection; `patches/fourphonon_channel.patch` for v0.1.0 against FourPhonon `v1.1`).
2. **Python post-processing tools** that validate, summarize, compare, and plot the generated channel outputs.

It is not a standalone replacement for `FourPhonon`/`ShengBTE` and does not generate force constants.

---

## System Requirements

- A working upstream **FourPhonon** build environment: Fortran compiler, MPI with Fortran wrapper, BLAS/LAPACK, `spglib`, and GNU Make. Configure `Src/arch.make` locally; this repository distributes no compiler, MPI, cluster, or machine-specific path configuration.
- Note: Upstream FourPhonon `v1.1` uses legacy `.eq. .false.` logical comparisons in `config.f90` and `ShengBTE.f90` that newer `gfortran` versions reject; `fortran/config.f90` and `fortran/ShengBTE.f90` in v0.2.0 update these to standard Fortran `.eqv.`.
- For Python post-processing: **Python >= 3.9** and **NumPy** (`matplotlib` optional for plotting; `pytest` optional for tests).

---

## Physical Inputs

Start from an input directory that already runs cleanly with upstream `FourPhonon` (`CONTROL`, 2nd/3rd/4th force constants, and Born effective charges / dielectric tensor for polar materials). File formats, units, and convergence settings follow upstream `FourPhonon`/`ShengBTE`.

---

## Build the Fortran Executable

### Option A: v0.2.0 (D-type eigenvector A/O projection, arbitrary $N_{\mathrm{atoms}}$, recommended)

Clone upstream [FourPhonon](https://github.com/FourPhonon/FourPhonon) (2023+ / coherent-enabled branch), copy the three GPL-3.0 modified source files from `fortran/` into `Src/`, and compile:

```bash
git clone https://github.com/FourPhonon/FourPhonon.git
cd FourPhonon
cp /path/to/FourPhonon-Channel/fortran/{config.f90,processes.f90,ShengBTE.f90} Src/
cd Src
# Configure Src/arch.make for your compiler, MPI, BLAS/LAPACK, and spglib.
make
```

### Option B: v0.1.0 (patch against FourPhonon `v1.1`, frequency-order only, 2-atom cells)

```bash
git clone https://github.com/FourPhonon/FourPhonon.git
cd FourPhonon
git checkout v1.1
git apply --check /path/to/FourPhonon-Channel/patches/fourphonon_channel.patch
git apply /path/to/FourPhonon-Channel/patches/fourphonon_channel.patch
cd Src
make
```

---

## Install Python Post-Processing Tools

```bash
cd /path/to/FourPhonon-Channel
python -m pip install .
# With plotting and test dependencies:
python -m pip install '.[plot,test]'
```

---

## End-to-End Verification

After running the compiled executable in a calculation directory, validate the outputs in `T<temp>K`:

```bash
# Three-way branch-order closure validation
fourphonon-channel validate /path/to/calculation/T300K

# v0.2.0 three-scheme (branch vs top3 vs eig_soft) closure and audit check
python -m fourphonon_channel.eigenvector_validation /path/to/calculation/T300K

# Plot channels
fourphonon-channel plot /path/to/calculation/T300K --output channels.png
```
