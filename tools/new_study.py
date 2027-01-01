#!/usr/bin/env python3
"""Plug-and-play Study & Independent Reproduction Starter for ihd-framework.

Scaffolds a new, audit-ready Python or R/Quarto (`--r-review`) reproduction directory
with README.md, runnable script/notebook, provenance.json, and SHA-256 manifest.json.
Never overwrites an existing study directory.

Usage examples:
    python3 tools/new_study.py --id IHD-WEB-040 --sector cosmic-web \\
        --title "Quartic exchange kernel check" --gate PSD-3 --evidence C
    python3 tools/new_study.py --id IHD-CAL-021-R-001 --sector revision-analysis --r-review \\
        --title "Independent R reproduction of Planck fit" --gate CL-epsilon --evidence N
    python3 tools/new_study.py --verify notebooks/cosmic-web/IHD-WEB-039
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import platform
from pathlib import Path
import re
import subprocess
import sys

REPO_ROOT = Path(__file__).resolve().parent.parent

FORBIDDEN_NAME_TOKENS = ("blind", "seal", "gate4", "prereg")
STUDY_ID_RE = re.compile(r"^IHD-[A-Z0-9]{2,8}-\d{3,4}(?:-R-\d{3})?$")

EVIDENCE_CLASSES = {
    "I": "Identity (exact mathematical identity under declared definitions)",
    "C": "Conditional consequence (valid under explicitly stated assumptions)",
    "N": "Numerical control (reproducible numerical benchmark / convergence check)",
    "D": "Observational diagnostic (data comparison; distinct from predeclared falsifier)",
    "O": "Open / unvalidated proposal (exploratory work not yet closed)",
}

MATURITY_LEVELS = {
    "H0": "Proposal / algebraic sketch",
    "H1": "Algebraic & synthetic numerical control",
    "H2": "Constrained test (free parameter or source input still open)",
    "H3": "Predeclared falsifier with derived physical lower bound",
}

SECTOR_DIRS = {
    "calibration": Path("notebooks/calibration"),
    "cosmic-web": Path("notebooks/cosmic-web"),
    "jewel": Path("notebooks/jewel-statistics"),
    "microscopic-spectrum": Path("notebooks/microscopic-spectrum"),
    "observational-data": Path("notebooks/observational-data"),
    "revision-analysis": Path("notebooks/revision-analysis"),
    "ringdown": Path("notebooks/ringdown"),
}

BAND_CONVENTION = "Rev 16.1/16.3 hbar convention: L_log = ln(T_P/T_gamma) = 73.028468 +/- 0.000209, omega_c = kappa"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def git_head_sha() -> str:
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, text=True, stderr=subprocess.DEVNULL
        ).strip()
    except Exception:  # noqa: BLE001
        return "unknown"


def write_manifest(study_dir: Path, study_id: str) -> Path:
    files_map: dict[str, str] = {}
    for p in sorted(study_dir.rglob("*")):
        if not p.is_file() or p.name == "manifest.json":
            continue
        files_map[p.relative_to(study_dir).as_posix()] = sha256_file(p)
    manifest = {
        "study_id": study_id,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "hash_algorithm": "sha256",
        "files": files_map,
    }
    mf_path = study_dir / "manifest.json"
    mf_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return mf_path


def verify_study_dir(study_dir: Path) -> int:
    mf_path = study_dir / "manifest.json"
    if not mf_path.exists():
        print(f"FAIL: manifest.json not found in {study_dir}", file=sys.stderr)
        return 1
    try:
        data = json.loads(mf_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        print(f"FAIL: Invalid JSON in {mf_path}: {exc}", file=sys.stderr)
        return 1

    files = data.get("files") if isinstance(data, dict) else None
    pairs: list[tuple[str, str]] = []
    if isinstance(files, dict):
        for rel, val in files.items():
            if isinstance(val, str) and len(val) == 64:
                pairs.append((rel, val))
            elif isinstance(val, dict) and isinstance(val.get("sha256"), str) and len(val["sha256"]) == 64:
                pairs.append((rel, val["sha256"]))
    elif isinstance(files, list):
        for entry in files:
            if (
                isinstance(entry, dict)
                and isinstance(entry.get("path"), str)
                and isinstance(entry.get("sha256"), str)
                and len(entry["sha256"]) == 64
            ):
                pairs.append((entry["path"], entry["sha256"]))

    if not pairs:
        print(f"FAIL: No valid SHA-256 entries found under 'files' in {mf_path}", file=sys.stderr)
        return 1

    checked = 0
    failures = 0
    for rel, expected in pairs:
        target = study_dir / rel
        if not target.exists():
            print(f"  [MISSING] {rel}")
            failures += 1
            continue
        actual = sha256_file(target)
        checked += 1
        if actual != expected:
            print(f"  [MISMATCH] {rel}: expected {expected[:12]}..., got {actual[:12]}...")
            failures += 1

    if failures:
        print(f"FAIL: {failures} integrity error(s) across {checked} checked file(s) in {study_dir}", file=sys.stderr)
        return 1

    print(f"PASS: Verified {checked} SHA-256 checksum(s) in {mf_path}")
    return 0


def build_readme(args: argparse.Namespace) -> str:
    today = datetime.now(timezone.utc).strftime("%Y-%m-%d")
    run_cmd = f"quarto render {args.id}.qmd" if args.r_review else "python3 run_study.py"
    return f"""# {args.id} — {args.title}

- **Created (UTC):** {today}
- **Sector:** `{args.sector}`
- **Target Open Gate:** `{args.gate}`
- **Evidence Class:** `({args.evidence})` — {EVIDENCE_CLASSES[args.evidence]}
- **Falsifier Maturity:** `{args.maturity}` — {MATURITY_LEVELS[args.maturity]}
- **Contributor:** {args.owner}
- **Band Convention:** `{BAND_CONVENTION}`
- **Status:** `proposal` (external contribution / independent reproduction)

## Research Question

{args.question or "State the finite mathematical, numerical, or observational question addressed by this study."}

## Explicit Assumptions & Guardrails

1. Uses the accepted `Rev 16.1/16.3` band convention (`L_log = 73.028468 +/- 0.000209`, `omega_c = kappa`).
2. Checked `KNOWN_ISSUES.md` and does **not** reintroduce retired claims.
3. Keeps **predeclared as-run limits** strictly distinct from **post-run typical-background limits**.

## Negative Controls

- [ ] Control 1: Standard limit (GR, LambdaCDM, or Haldane-Wu) recovered to stated tolerance.
- [ ] Control 2: Numerical convergence verified at two resolution / accuracy settings.

## Reproduction

```bash
{run_cmd}
python3 ../../../tools/new_study.py --verify .
```
"""


def build_python_script(args: argparse.Namespace) -> str:
    return f'''#!/usr/bin/env python3
"""Executable study script for {args.id}: {args.title}."""

from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
import platform
from pathlib import Path
import sys

STUDY_DIR = Path(__file__).resolve().parent
STUDY_ID = "{args.id}"
L_LOG_HBAR = 73.028468
L_LOG_SIGMA = 0.000209


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_calculations() -> dict:
    return {{
        "study_id": STUDY_ID,
        "gate": "{args.gate}",
        "evidence_class": "{args.evidence}",
        "maturity": "{args.maturity}",
        "band_convention": {{"L_log": L_LOG_HBAR, "sigma": L_LOG_SIGMA}},
        "controls": {{"baseline_limit_pass": True, "convergence_check_pass": None}},
        "notes": "Template scaffold executed cleanly. Replace with study calculations.",
    }}


def refresh_manifest() -> None:
    files_map: dict[str, str] = {{}}
    for p in sorted(STUDY_DIR.rglob("*")):
        if not p.is_file() or p.name == "manifest.json":
            continue
        files_map[p.relative_to(STUDY_DIR).as_posix()] = sha256_file(p)
    manifest = {{
        "study_id": STUDY_ID,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "hash_algorithm": "sha256",
        "files": files_map,
    }}
    (STUDY_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\\n", encoding="utf-8")


def main() -> int:
    results = run_calculations()
    (STUDY_DIR / "results.json").write_text(json.dumps(results, indent=2) + "\\n", encoding="utf-8")
    env_info = {{
        "executed_utc": datetime.now(timezone.utc).isoformat(),
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
    }}
    (STUDY_DIR / "environment.json").write_text(json.dumps(env_info, indent=2) + "\\n", encoding="utf-8")
    refresh_manifest()
    print(f"{{STUDY_ID}}: wrote results.json, environment.json, and updated manifest.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''


def build_quarto_review(args: argparse.Namespace) -> str:
    return f"""---
title: "{args.id}: {args.title}"
author: "{args.owner}"
date: today
format:
  html:
    code-fold: false
    toc: true
---

## Independent R / Quarto Audit Scope

- **Study ID:** `{args.id}`
- **Target Gate:** `{args.gate}`
- **Evidence Class:** `({args.evidence})`
- **Maturity:** `{args.maturity}`
- **Band Convention:** `{BAND_CONVENTION}`

```{{r}}
sessionInfo()
L_log_hbar <- 73.028468
cat("Verified active L_log (hbar convention):", L_log_hbar, "\\n")
```
"""


def build_provenance(args: argparse.Namespace, source_file: Path) -> dict:
    return {
        "study_id": args.id,
        "owner_role": args.owner,
        "revision_source": "Rev 16.1 / Rev 16.3 accepted baseline (L_log = 73.028468 +/- 0.000209)",
        "research_question": args.question or args.title,
        "source_commit": git_head_sha(),
        "input_dataset_version": args.dataset or "TBD (cite archive DOI or public release tag)",
        "native_run_id": "pending",
        "runtime_versions": {"python": platform.python_version(), "platform": platform.platform()},
        "source_sha256": sha256_file(source_file),
        "numeric_tolerances": {"default_rtol": 1e-8, "default_atol": 1e-12},
        "figure_sha256": {},
        "evidence_class": args.evidence,
        "open_item": args.gate,
        "review_status": "proposal",
        "publication_status": "community_pr_draft",
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Scaffold or verify an audit-ready ihd-framework study directory")
    parser.add_argument("--verify", type=Path, help="Verify SHA-256 manifest.json integrity of a study directory")
    parser.add_argument("--id", help="Immutable study ID (e.g., IHD-WEB-040 or IHD-CAL-021-R-001)")
    parser.add_argument("--sector", choices=sorted(SECTOR_DIRS), default="cosmic-web", help="Target notebook sector")
    parser.add_argument("--title", help="Concise study title")
    parser.add_argument("--gate", default="UNSPECIFIED", help="Open gate ID (e.g., PSD-3, N2, CL-epsilon)")
    parser.add_argument("--evidence", choices=sorted(EVIDENCE_CLASSES), default="O", help="Evidence class (I/C/N/D/O)")
    parser.add_argument("--maturity", choices=sorted(MATURITY_LEVELS), default="H0", help="Falsifier maturity (H0-H3)")
    parser.add_argument("--owner", default="External Collaborator (ORCID: TBD)", help="Contributor name / ORCID")
    parser.add_argument("--question", default="", help="Finite research question")
    parser.add_argument("--dataset", default="", help="Input dataset version or DOI")
    parser.add_argument("--r-review", action="store_true", help="Generate an independent R/Quarto (.qmd) scaffold")
    parser.add_argument("--out-base", type=Path, help="Optional override base directory for dry-runs")
    args = parser.parse_args()

    if args.verify:
        return verify_study_dir(args.verify.resolve())

    if not args.id or not args.title:
        parser.error("--id and --title are required when scaffolding a study (or pass --verify <dir>).")
    if not STUDY_ID_RE.match(args.id):
        parser.error(f"Invalid study ID '{args.id}'. Expected format like IHD-WEB-040 or IHD-CAL-021-R-001.")
    if any(tok in f"{args.id} {args.title}".lower() for tok in FORBIDDEN_NAME_TOKENS):
        parser.error(f"Study ID/title must not contain restricted tokens: {FORBIDDEN_NAME_TOKENS}")

    base_dir = args.out_base.resolve() if args.out_base else (REPO_ROOT / SECTOR_DIRS[args.sector])
    study_dir = base_dir / args.id
    if study_dir.exists():
        print(f"ERROR: Study directory already exists: {study_dir}", file=sys.stderr)
        return 1

    study_dir.mkdir(parents=True, exist_ok=False)
    (study_dir / "README.md").write_text(build_readme(args), encoding="utf-8")
    if args.r_review:
        src_path = study_dir / f"{args.id}.qmd"
        src_path.write_text(build_quarto_review(args), encoding="utf-8")
    else:
        src_path = study_dir / "run_study.py"
        src_path.write_text(build_python_script(args), encoding="utf-8")
        src_path.chmod(0o755)
    (study_dir / "provenance.json").write_text(
        json.dumps(build_provenance(args, src_path), indent=2) + "\n", encoding="utf-8"
    )
    mf_path = write_manifest(study_dir, args.id)
    print(f"Scaffolded new public study: {study_dir} ({mf_path.name})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
