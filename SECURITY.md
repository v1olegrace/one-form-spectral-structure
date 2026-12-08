# Security policy

## Scope

This repository holds research code, data and manuscripts. It runs no
service and handles no user data. The realistic risks are:

- a credential or token committed by mistake;
- a vulnerable dependency in the pinned environment (`constraints.txt`);
- a compromised CI action or downloaded tool.

## Reporting a vulnerability

Please **do not open a public issue** for a suspected leaked credential or a
security flaw. Report it privately through GitHub instead. Open the
repository's **Security** tab and choose **Report a vulnerability**. If that
button is not available, contact the maintainer, @v1olegrace on GitHub.

Include what you found, where (file and commit), and how you found it. You can
expect an acknowledgement within a week. A confirmed leaked credential is
revoked first and removed from the tree afterwards. Rewriting the published
history is discussed case by case, because it cannot reach existing clones.

## Supported versions

Only the tip of `main` is maintained. Tagged paper versions are archival.

## What is checked automatically

`.github/workflows/security.yml` runs on every push to `main`, on every pull
request and weekly. It runs four checks:

| Check | Tool | Configuration |
|---|---|---|
| Secrets in the full git history | gitleaks 8.30.1, checksum-verified | `.gitleaks.toml` |
| New high-entropy strings in tracked files | detect-secrets 1.5.0 | `.secrets.baseline` |
| Known vulnerabilities in the pinned environment | pip-audit 2.10.1 | `constraints.txt` |
| Static analysis of the Python code | CodeQL | default queries |

Dependabot proposes weekly updates for the GitHub Actions and pip dependencies.
Every action in the workflows is pinned to a commit SHA.

The false positives of the scanners were audited on 2026-12-07; see
`REPO_AUDIT.md`, section 2. They are bibliographic citation keys, Crossref
reference keys, SHA-256 provenance hashes and OpenAlex pagination cursors.

## Before you commit

```bash
gitleaks git . --config .gitleaks.toml --redact --log-opts=--all
detect-secrets scan --baseline .secrets.baseline   # then review any new entry
```

On Windows, run detect-secrets with `PYTHONUTF8=1`. Without it, Python
reads files in the ANSI code page, and detect-secrets silently skips every
file that is not plain ASCII. The local scan then reports fewer findings than
the Linux CI job.

Configuration that needs a private value goes in an untracked `.env` file. The
variables are listed in `.env.example`. `.gitignore` excludes `.env*` (except
`.env.example`), key files and local copies of the working tree.
