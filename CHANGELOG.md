# Changelog

All notable changes to the repository's infrastructure, tests and documentation are recorded here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

The manuscript has its own history, in Portuguese, in [`CHANGELOG_PAPER.md`](CHANGELOG_PAPER.md). Versions of the paper (currently v0.5.8, 2026-10-24) are recorded there and in `CITATION.cff`. This file starts on 2026-12-08; earlier repository changes are in the git history, `REMEDIATION_LOG.md` and `FINAL_REPORT.md`.

## [Unreleased]

### Added

- `security.yml` (#2):
  - gitleaks over the full history, with the binary verified against its checksum;
  - detect-secrets against an audited baseline;
  - pip-audit over `constraints.txt`;
  - CodeQL.
- `.github/dependabot.yml`, `SECURITY.md` and `.env.example` (#2).
- `pyproject.toml` with metadata and ruff, mypy and coverage configuration, plus `requirements-dev.txt` with pinned tools (#3).
- A blocking `lint` job (ruff, mypy) and a coverage gate of 45 % in the `tests` job (#3).
- `make.py` targets `install`, `lint`, `typecheck` and `format` (#3).
- Property-based tests (`tests/test_physics_properties.py`) for the moment gate, Γ, mass scaling, an analytic limit and the observed order of the edge law (#4).
- `REPO_AUDIT.md`, `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`, this changelog, `docs/PHYSICS.md` and `docs/ARCHITECTURE.md` (#5).

### Changed

- `.gitignore` now covers secrets, key files, virtual environments, caches, and local folders that must never be published (#2).
- `hypothesis` was added to `requirements.txt` and pinned in `constraints.txt`. No numerical pin changed (#4).
- README: badges, development setup, a BibTeX entry and links to the new documents. The change is additive only (#5).

### Fixed

- `scripts/scilit/export.py` recorded an absolute local path in `data/retrieval_provenance.json`; it now records a repository-relative path (#3).
- Four unused imports and a placeholder-less f-string (#3).

### Security

- The audit of 2026-12-07 found no secret in the history or the tree (`REPO_AUDIT.md`, section 2).
- Two lines of `HANDOFF_CLAUDE.md` carried a machine-specific path and a session id. They were replaced line for line (#2).
