# Contributing

Thank you for looking at this work. It is a single-author research project, so the most useful contributions are the ones that can prove it wrong:

- an independent reproduction of a number;
- an error report with a reproducer;
- a test that fails under a wrong convention;
- a reference that contradicts a claim of novelty.

Please read [the README's Status section](README.md#status-be-precise-about-what-is-what) and ["How this repository is built"](README.md#how-this-repository-is-built) first. They define the vocabulary used here: proved, `CHECKED`, `CERTIFIED`, open. They also define the standard a change is held to.

## Setting up

Python 3.13.

```bash
python -m venv .venv && source .venv/bin/activate      # Windows: .venv\Scripts\activate
python make.py install     # requirements, dev tools, all with -c constraints.txt
python make.py test        # the full suite
```

For the certified backend, also install `reproducibility/requirements-certified.txt`. GNU make is optional; `make.py` provides the same targets.

## Workflow

1. **Branch from `main`.** Name the branch `feat/`, `fix/`, `test/`, `docs/` or `chore/`. Never push to `main`.
2. **Commit in small, atomic steps** with [Conventional Commits](https://www.conventionalcommits.org/), for example `fix(moments): refuse a singular H1 instead of clipping it`. A commit message says why, not only what.
3. **Open a pull request** with these sections:
   - Context;
   - Changes, separated into engineering and physics or mathematics;
   - How to test;
   - Risks and rollback;
   - a security checklist.
4. **All CI jobs must pass:** `tests`, `lint`, `certified`, `paper` and `security`. The maintainer squash-merges.

## Before you push

```bash
python make.py lint        # ruff, defect rules
python make.py typecheck   # mypy
python make.py test
python make.py format      # optional, and only for files you created
```

If your change can move a number, also run the following:

- `python make.py numerics`, then commit the regenerated `output/data/` and `paper/figures/` together with the change. CI rejects any byte difference you did not commit.
- `python make.py audit`, if you touched the literature or claims ledgers.
- `python make.py bib`, if you touched the bibliography. `paper/references.bib` is generated; never edit it by hand.
- `python scripts/build_claim_graph.py`, if you changed a theorem, a proposition or a claim in `paper/`. A new formal statement needs a reviewed entry in `.agent/claim_catalog.json`.

## Rules that protect the record

- **Do not reformat existing files.** Several sources and records are pinned by SHA-256 (see [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md)). A reformat also buries the real change. `make.py format` only touches new files.
- **The README's Claim ledger is parsed by a test.** Keep the table between `## Claim ledger` and `## Status`. Add no heading between them.
- **`study/releases/**` is frozen**, line endings included.
- **Physics changes need the following:**
  - the assumptions and units, stated next to the code;
  - an analytic limit or an independent reference, not only self-consistency;
  - evidence of convergence: two precisions or two resolutions;
  - for falsification tests, the prediction recorded before running.
- **Status words are not interchangeable.** `CHECKED` means high-precision numerics without a rigorous bound. `CERTIFIED` means an interval enclosure or a proved inequality. Never upgrade one to the other in prose.

## Security

Never commit credentials, `.env` files or keys; `.env.example` lists the variables. See [`SECURITY.md`](SECURITY.md) for private reporting and for the scans CI runs. On Windows, run detect-secrets with `PYTHONUTF8=1`.

## Conduct

This project follows the [Contributor Covenant 2.1](CODE_OF_CONDUCT.md).
