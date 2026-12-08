# Architecture

This is a research repository: a manuscript, the numerical code behind each of its numbers, and the guards that keep the two in step. Nothing is installed as a package. The code runs as scripts and is imported by the tests from its directory.

## Data flow

```mermaid
flowchart LR
    subgraph Inputs
        API["data/api_responses/<br/>cached bibliographic APIs"]
        SRC["reproducibility/*.py<br/>physics and numerics"]
    end
    API -->|make.py bib, offline| BIB["paper/references.bib<br/>data/literature_harvest.*"]
    SRC -->|make.py numerics| OUT["output/data/<br/>paper/figures/"]
    SRC -->|make.py certified| CERT["certified one-loop data<br/>(Arb via python-flint)"]
    OUT --> PAPER["paper/paper.tex"]
    BIB --> PAPER
    PAPER -->|scripts/build_claim_graph.py| CLAIMS[".agent/claims.json"]
    README["README.md<br/>Claim ledger"] --> CLAIMS
```

Each arrow is reproduced in CI. `references.bib` is generated: do not edit it by hand.

## Directories

| Path | Role |
|---|---|
| `paper/` | Canonical manuscript (`paper.tex`, `appendix.tex`) and a discussion brief. `references.bib` is generated. |
| `reproducibility/` | Physics and numerics: spectral models, the finite-moment gate, the RPA classifier, the one-loop certificates, and the E2c, E3 and E4 modules. |
| `scripts/` | Bibliography harvesting and building (`scilit/`, `build_bibliography.py`), audit tables, the claim graph, comparison of numerical outputs. |
| `tests/` | The suite. Every test is meant to be able to fail. `pytest.ini` scopes collection to this folder. |
| `notes/` | Derivations: proof notes for H3 in the RPA, E2c, E3 and E4. |
| `data/` | Versioned literature data with provenance, cached API responses, audit ledgers. |
| `output/data/` | Versioned numerical outputs, byte-compared in CI. |
| `.agent/` | Evidence records and the reviewed claim catalog. |
| `study/releases/` | Frozen study editions; bytes and line endings are preserved (`.gitattributes`). |

## Guards in CI

| Workflow, job | Guard |
|---|---|
| `tests.yml`, `tests` | The full suite with a coverage gate. `make.py numerics` is followed by `git diff --exit-code` on the deterministic outputs, plus a scientific comparison of four platform-dependent files. The audit ledgers are rebuilt, and the bibliography is reproduced offline. No generated artifact may be tracked. |
| `tests.yml`, `lint` | ruff (defect rules only, existing violations frozen per file) and mypy |
| `tests.yml`, `certified` | Arb-validated one-loop data and an independent re-integration. A skip counts as a failure. |
| `tests.yml`, `paper` | LaTeX structure checks, then a clean build in which any warning fails |
| `security.yml` | gitleaks over the full history, detect-secrets against an audited baseline, pip-audit over `constraints.txt`, CodeQL |

## Files whose bytes are recorded

Several files are pinned by SHA-256 in provenance records:

- certificate sources, through `scripts/archive_certificate_sources.py`;
- the PDF QA record, `output/data/canonical_pdf_qa.json`;
- the scilit exports, through `tests/test_scilit_integrity.py`;
- the canonical paper sources, in `.agent/claims.json`.

Change these files only deliberately, and regenerate the record in the same commit. Never reformat them. `python make.py format` touches only new files.

## Environment

| File | Role |
|---|---|
| `requirements.txt` | Minimum versions |
| `constraints.txt` | The exact environment the numerical guards were checked in. Install with `-c constraints.txt`. |
| `requirements-dev.txt` | Test and lint tools, pinned |
| `reproducibility/requirements-certified.txt` | python-flint, for the certified job |
| `pyproject.toml` | Metadata and tool configuration. It installs no package. |
