# Security Policy

## Supported Versions

Security and scientific-integrity fixes are maintained for the current release series of `FourPhonon-Channel`:

| Version | Supported |
| :--- | :---: |
| `0.2.x` (`main`) | Yes |
| `0.1.x` | Security/critical bug fixes only |

## Scope

`FourPhonon-Channel` consists of:
1. Pure-Fortran instrumentation patches/sources for upstream `FourPhonon` / `ShengBTE` (`fortran/`, `patches/`), and
2. A local Python post-processing and validation package (`src/fourphonon_channel/`).

Neither component opens network sockets, handles credentials, or executes remote code. Potential security or integrity issues include unsafe file/path handling in CLI post-processing, dependency vulnerabilities in `numpy`/`matplotlib`, or numerical bugs affecting channel-closure invariants.

## Reporting a Vulnerability

Please **do not** open a public GitHub issue for security vulnerabilities. Instead, report them privately by either:

1. Using GitHub's private Security Advisories page: [Security Advisories](https://github.com/yijingzuo/FourPhonon-Channel/security/advisories/new), or
2. Emailing the maintainer directly at `yijingzuo@whu.edu.cn` with the subject prefix `[FourPhonon-Channel Security]`.

Please include a minimal reproduction input (or affected file/function), expected vs. observed behavior, and Python/compiler version details. You can expect an initial acknowledgment within 5 business days.
