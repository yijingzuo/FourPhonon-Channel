# License Audit

## Upstream FourPhonon and ShengBTE

The official [FourPhonon](https://github.com/FourPhonon/FourPhonon) and [ShengBTE](https://www.shengbte.org/) distributions are licensed under the **GNU General Public License, version 3 (`GPL-3.0-only` / `GPL-3.0-or-later`)**. GPL-3.0 permits use, study, modification, and redistribution—including redistribution of modified source files—provided that:

1. all upstream copyright and license notices are preserved;
2. modifications are clearly identified;
3. the derivative distribution is licensed under GPL-3.0 and includes the full license text (`LICENSE`); and
4. corresponding source code is made available.

## Distribution Structure

- **v0.1.0 (`patches/fourphonon_channel.patch`):** Distributed as a focused unified diff against official FourPhonon `v1.1`, plus independently authored Python tools, documentation, tests, and compact reference data.
- **v0.2.0 (`fortran/` + `patches/fourphonon_channel_v0.2.0_eigenvector.patch`):** In addition to patches, v0.2.0 includes the three modified Fortran source files (`fortran/config.f90`, `fortran/processes.f90`, `fortran/ShengBTE.f90`) so users and reviewers can directly inspect and compile the complete D-type eigenvector projection implementation (`init_acoustic_weights`, `accum_ao3_eig`, `accum_ao4_eig`) against the 2023+ coherent-enabled FourPhonon branch. All three files retain their complete upstream FourPhonon and ShengBTE copyright and GPL-3.0 notices.

This repository does **not** redistribute the full upstream FourPhonon source tree, compiled binaries, machine-specific `arch.make` files, or private first-principles force constants.

## Citation Obligations

Upstream FourPhonon and ShengBTE request citation of their software papers when publishing results; full bibliographic entries are provided in `README.md` and `CITATION.cff`.

*This document is a technical provenance and compliance summary, not legal advice.*
