#!/usr/bin/env python
"""Portable build driver.

GNU make is not present in this environment (Git-Bash on Windows), so the
Makefile cannot be executed here.  This script provides the same targets with
no external dependency beyond Python:

    python make.py test      run the full test suite
    python make.py numerics  regenerate all numerical results and figures
    python make.py bib       verify the harvest offline, then rebuild references.bib
    python make.py audit     rebuild the audit ledgers
    python make.py pdf       compile paper/paper.pdf (requires a LaTeX toolchain)
    python make.py all       numerics + audit + test
    python make.py check     report which external tools are available
    python make.py certified generate the validated one-loop matched-data benchmark
    python make.py install   install the pinned dependencies and development tools
    python make.py lint      ruff (defect rules; configuration in pyproject.toml)
    python make.py typecheck mypy over reproducibility/ and scripts/
    python make.py format    ruff format, only on Python files that are new against origin/main

``pdf`` reports a clear, non-zero failure if no LaTeX engine is installed
rather than pretending to succeed.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LATEX_ENGINES = ["latexmk", "pdflatex", "xelatex", "lualatex", "tectonic"]


def run(cmd, cwd=ROOT):
    print(f"\n$ {' '.join(str(c) for c in cmd)}")
    return subprocess.call([str(c) for c in cmd], cwd=str(cwd))


def target_test():
    return run([sys.executable, "-m", "pytest", "tests", "-q", "-rs"])


def target_numerics():
    rc = 0
    # pdf_qa.py is deliberately absent: it checks the Quarto render of the
    # non-canonical pt-BR draft, not paper/paper.tex.
    scripts = [["reproducibility/analysis.py"],
                          ["reproducibility/laplace_geometry.py"],
                          ["reproducibility/extended_analysis.py"],
                          ["reproducibility/falsification_suite.py"],
                          ["reproducibility/interval_bounds.py"],
                          ["reproducibility/figure_data.py", "--check"]]
    missing = [script for script, *args in scripts if not (ROOT / script).is_file()]
    if missing:
        for script in missing:
            print(f"  ERROR: required numerical generator is absent: {script}")
        return 2
    for script, *args in scripts:
        path = ROOT / script
        rc |= run([sys.executable, path.name, *args], cwd=path.parent)
    return rc


def target_bib():
    """Offline.  Verify every harvested record against the cached API
    responses, then rebuild references.bib from the harvest.  Network steps
    are explicit: scripts/literature_harvester.py --fetch / --add."""
    rc = run([sys.executable, "scripts/literature_harvester.py"])
    if rc:
        return rc
    return run([sys.executable, "scripts/build_bibliography.py"])


def target_audit():
    """Rebuild the audit ledgers, then refuse a stale claim graph (.agent/claims.json)."""
    rc = run([sys.executable, "scripts/build_audit_tables.py"])
    if rc:
        return rc
    return run([sys.executable, "scripts/build_claim_graph.py", "--check"])


def target_pdf():
    engine = next((e for e in LATEX_ENGINES if shutil.which(e)), None)
    if engine is None:
        print("\nERROR: no LaTeX engine found.")
        print("  Looked for: " + ", ".join(LATEX_ENGINES))
        print("  paper/paper.tex cannot be compiled in this environment.")
        print("  Install TeX Live or MiKTeX, or run `python make.py pdf` elsewhere.")
        print("  Structural validation is still available: "
              "python -m pytest tests/test_latex_structure.py")
        return 2
    paper = ROOT / "paper"
    if engine == "latexmk":
        return run([engine, "-pdf", "-interaction=nonstopmode", "paper.tex"], cwd=paper)
    if engine == "tectonic":
        # keep paper.log: reproducibility/canonical_pdf_qa.py reads it
        return run([engine, "--keep-logs", "paper.tex"], cwd=paper)
    rc = run([engine, "-interaction=nonstopmode", "paper.tex"], cwd=paper)
    rc |= run(["bibtex", "paper"], cwd=paper)
    rc |= run([engine, "-interaction=nonstopmode", "paper.tex"], cwd=paper)
    rc |= run([engine, "-interaction=nonstopmode", "paper.tex"], cwd=paper)
    return rc


def target_check():
    print("External tool availability in this environment:")
    for tool in LATEX_ENGINES + ["bibtex", "make", "git", "quarto"]:
        where = shutil.which(tool)
        print(f"  {tool:12s} {where or 'NOT FOUND'}")
    print("\nPython packages:")
    for pkg in ["mpmath", "numpy", "scipy", "sympy", "matplotlib", "pytest"]:
        try:
            mod = __import__(pkg)
            print(f"  {pkg:12s} {getattr(mod, '__version__', 'present')}")
        except ImportError:
            print(f"  {pkg:12s} NOT INSTALLED")
    return 0


def target_all():
    rc = target_numerics()
    rc |= target_audit()
    rc |= target_test()
    return rc


def target_certified():
    return run([sys.executable, "reproducibility/run_one_loop_certificates.py"])


def target_install():
    return run([sys.executable, "-m", "pip", "install", "-r", "requirements.txt",
                "-r", "requirements-dev.txt", "-c", "constraints.txt"])


def target_lint():
    return run([sys.executable, "-m", "ruff", "check", "."])


def target_typecheck():
    return run([sys.executable, "-m", "mypy"])


FORMAT_SCOPE = ("reproducibility/", "scripts/", "tests/")


def _new_python_files():
    """New Python files under FORMAT_SCOPE: added against origin/main, or untracked.

    The scope matters: a working copy can hold untracked backup trees and
    agent work areas, which must never be reformatted.
    """
    def git(*args):
        out = subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True)
        return out.stdout.splitlines() if out.returncode == 0 else []
    scope = list(FORMAT_SCOPE)
    files = git("diff", "--name-only", "--diff-filter=A", "origin/main", "--", *scope)
    files += git("ls-files", "--others", "--exclude-standard", "--", *scope)
    return sorted({f for f in files if f.endswith(".py")})


def target_format():
    """Format new files only.

    ruff format rewrites whole files. Applied to an existing source, it would
    change bytes whose SHA-256 is recorded in provenance files and bury the
    real change in a reformat, so files that exist on origin/main are never
    passed to it, even when modified.
    """
    files = _new_python_files()
    if not files:
        print("no new Python files to format")
        return 0
    return run([sys.executable, "-m", "ruff", "format", *files])


TARGETS = {"test": target_test, "numerics": target_numerics, "bib": target_bib,
           "audit": target_audit, "pdf": target_pdf, "all": target_all,
           "check": target_check, "certified": target_certified,
           "install": target_install, "lint": target_lint,
           "typecheck": target_typecheck, "format": target_format}


def main(argv):
    name = argv[1] if len(argv) > 1 else "all"
    fn = TARGETS.get(name)
    if fn is None:
        print(f"unknown target {name!r}; choose from {', '.join(sorted(TARGETS))}")
        return 2
    rc = fn()
    print(f"\n[{name}] exit status {rc}")
    return rc


if __name__ == "__main__":
    sys.exit(main(sys.argv))
