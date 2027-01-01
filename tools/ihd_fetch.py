#!/usr/bin/env python3
"""Sector-level selective fetch, sparse-clone helper, and AI pack builder for ihd-framework.

Lets researchers inspect public sectors, clone only the slice they need via Git sparse
checkout, export a SHA-256 verified sector bundle, or generate a sector-scoped Repomix
XML pack for LLM onboarding.

Usage examples:
    python3 tools/ihd_fetch.py --list
    python3 tools/ihd_fetch.py --sparse horizons-gw
    python3 tools/ihd_fetch.py --bundle jewel --out /tmp/ihd-bundles
    python3 tools/ihd_fetch.py --repomix calibration
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile

REPO_ROOT = Path(__file__).resolve().parent.parent
PUBLIC_REPO_URL = "https://github.com/johnkylegregory-001ax/ihd-framework.git"

FORBIDDEN_NAME_TOKENS = ("blind", "seal", "gate4", "prereg")
EXCLUDED_DIRS = {".git", ".venv", "__pycache__", ".ipynb_checkpoints", "node_modules"}
TEXT_EXTENSIONS = {
    ".md", ".txt", ".py", ".sql", ".json", ".yaml", ".yml", ".toml", ".sh",
    ".tex", ".wl", ".r", ".rmd", ".qmd", ".csv", ".cff",
}

SECTORS: dict[str, dict] = {
    "core": {
        "description": "Public overview, llms.txt, KNOWN_ISSUES, revision/notebook/figure indexes",
        "paths": [
            "llms.txt",
            "README.md",
            "KNOWN_ISSUES.md",
            "CITATION.cff",
            "framework/README.md",
            "framework/REVISIONS.csv",
            "notebooks/README.md",
            "notebooks/NOTEBOOKS.csv",
            "figures/README.md",
            "animations/README.md",
        ],
    },
    "calibration": {
        "description": "IHD-CAL calibration series (Planck, SDSS, DESI, SNe, ACT DR6, H0)",
        "paths": [
            "llms.txt",
            "KNOWN_ISSUES.md",
            "framework/calibration",
            "notebooks/calibration",
            "figures/calibration/README.md",
        ],
    },
    "cosmology": {
        "description": "Cosmology Revisions 5..17.3, microscopic spectrum & observational-data notebooks",
        "paths": [
            "llms.txt",
            "KNOWN_ISSUES.md",
            "framework/cosmology",
            "notebooks/microscopic-spectrum",
            "notebooks/observational-data",
            "notebooks/revision-analysis",
        ],
    },
    "horizons-gw": {
        "description": "Horizon sector revisions, black-hole clocks (BHC) & ringdown echo notebooks",
        "paths": [
            "llms.txt",
            "KNOWN_ISSUES.md",
            "framework/horizon-sector",
            "notebooks/black-hole-clocks",
            "notebooks/ringdown",
        ],
    },
    "jewel": {
        "description": "Jewel accessibility statistics foundations, He II updates & literature notebooks",
        "paths": [
            "llms.txt",
            "KNOWN_ISSUES.md",
            "framework/jewel-statistics",
            "notebooks/jewel-statistics",
            "notebooks/jewel-literature",
        ],
    },
    "cosmic-web": {
        "description": "WEB-001..039 theoretical studies, notebooks, inputs & results",
        "paths": [
            "llms.txt",
            "KNOWN_ISSUES.md",
            "notebooks/cosmic-web",
            "figures/cosmic-web/README.md",
        ],
    },
    "galaxy-rotation": {
        "description": "Vera Rubin galaxy rotation curves and poster galleries",
        "paths": [
            "llms.txt",
            "README.md",
            "figures/galaxy-rotation",
        ],
    },
}


def is_allowed(rel_posix: str) -> bool:
    name = Path(rel_posix).name.lower()
    if any(tok in name for tok in FORBIDDEN_NAME_TOKENS):
        return False
    if name.startswith(".env") or (name.startswith("repomix-") and name.endswith(".xml")):
        return False
    parts = Path(rel_posix).parts
    if any(part in EXCLUDED_DIRS for part in parts):
        return False
    return True


def collect_sector_files(sector: str) -> list[Path]:
    spec = SECTORS[sector]
    collected: dict[str, Path] = {}
    for rel in spec["paths"]:
        target = REPO_ROOT / rel
        if not target.exists():
            continue
        if target.is_file():
            rel_posix = target.relative_to(REPO_ROOT).as_posix()
            if is_allowed(rel_posix):
                collected[rel_posix] = target
        elif target.is_dir():
            for root, dirs, files in os.walk(target):
                dirs[:] = sorted(
                    d for d in dirs
                    if d not in EXCLUDED_DIRS
                    and not any(tok in d.lower() for tok in FORBIDDEN_NAME_TOKENS)
                )
                for fn in sorted(files):
                    p = Path(root) / fn
                    rel_posix = p.relative_to(REPO_ROOT).as_posix()
                    if is_allowed(rel_posix):
                        collected[rel_posix] = p
    return [collected[k] for k in sorted(collected)]


def git_head_sha() -> str:
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, text=True, stderr=subprocess.DEVNULL
        ).strip()
    except Exception:  # noqa: BLE001
        return "unknown"


def human_size(num_bytes: int) -> str:
    val = float(num_bytes)
    for unit in ("B", "KB", "MB", "GB"):
        if val < 1024 or unit == "GB":
            return f"{val:.1f} {unit}"
        val /= 1024.0
    return f"{num_bytes} B"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def cmd_list() -> int:
    print("IHD Public Framework Sectors\n")
    print(f"{'SECTOR':<17} {'FILES':>6}  {'SIZE':>9}  DESCRIPTION")
    print("-" * 92)
    for name, spec in SECTORS.items():
        files = collect_sector_files(name)
        total = sum(p.stat().st_size for p in files)
        print(f"{name:<17} {len(files):>6}  {human_size(total):>9}  {spec['description']}")
    print("\nExamples:")
    print("  python3 tools/ihd_fetch.py --sparse horizons-gw")
    print("  python3 tools/ihd_fetch.py --bundle core --out /tmp/ihd-bundles")
    print("  python3 tools/ihd_fetch.py --repomix calibration")
    return 0


def cmd_sparse(sector: str) -> int:
    dir_name = f"ihd-framework-{sector}"
    paths = SECTORS[sector]["paths"]
    quoted_paths = " ".join(f'"{p}"' for p in paths)
    print(f"# Sparse clone for public ihd-framework sector '{sector}'")
    print(f"git clone --filter=blob:none --no-checkout {PUBLIC_REPO_URL} {dir_name}")
    print(f"cd {dir_name}")
    print("git sparse-checkout init --no-cone")
    print(f"git sparse-checkout set {quoted_paths}")
    print("git checkout")
    return 0


def cmd_bundle(sector: str, out_dir: Path) -> int:
    files = collect_sector_files(sector)
    if not files:
        print(f"ERROR: No files matched sector '{sector}'.", file=sys.stderr)
        return 1

    out_dir.mkdir(parents=True, exist_ok=True)
    ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    archive_path = out_dir / f"ihd-framework-{sector}-{ts}.tar.gz"
    manifest_entries: dict[str, dict] = {}

    with tarfile.open(archive_path, "w:gz") as tar:
        for p in files:
            rel = p.relative_to(REPO_ROOT).as_posix()
            tar.add(p, arcname=f"ihd-framework-{sector}/{rel}")
            manifest_entries[rel] = {
                "size_bytes": p.stat().st_size,
                "sha256": sha256_file(p),
            }

        manifest = {
            "repository": "johnkylegregory-001ax/ihd-framework",
            "sector": sector,
            "description": SECTORS[sector]["description"],
            "source_commit": git_head_sha(),
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "file_count": len(files),
            "files": manifest_entries,
        }
        manifest_bytes = (json.dumps(manifest, indent=2) + "\n").encode("utf-8")
        info = tarfile.TarInfo(name=f"ihd-framework-{sector}/BUNDLE_MANIFEST.json")
        info.size = len(manifest_bytes)
        info.mtime = int(datetime.now(timezone.utc).timestamp())
        tar.addfile(info, io.BytesIO(manifest_bytes))

    print(f"Created sector bundle: {archive_path}")
    print(f"  Sector : {sector} ({len(files)} files, {human_size(archive_path.stat().st_size)} compressed)")
    print(f"  SHA256 : {sha256_file(archive_path)}")
    return 0


def find_repomix() -> list[str] | None:
    for candidate in (
        shutil.which("repomix"),
        str(Path.home() / ".local/node/bin/repomix"),
        str(Path.home() / ".local/bin/repomix"),
    ):
        if candidate and os.access(candidate, os.X_OK):
            return [candidate]
    npx = shutil.which("npx")
    if npx:
        return [npx, "--no-install", "repomix"]
    return None


def cmd_repomix(sector: str, max_file_kb: int) -> int:
    repomix_cmd = find_repomix()
    if not repomix_cmd:
        print("ERROR: repomix not found. Install Node.js and run `npx repomix`.", file=sys.stderr)
        return 1

    files = collect_sector_files(sector)
    include_rel: list[str] = []
    skipped_large = 0
    max_bytes = max_file_kb * 1024
    for p in files:
        if p.suffix.lower() not in TEXT_EXTENSIONS:
            continue
        if p.stat().st_size > max_bytes:
            skipped_large += 1
            continue
        include_rel.append(p.relative_to(REPO_ROOT).as_posix())

    if not include_rel:
        print(f"ERROR: No text files <= {max_file_kb} KB found for sector '{sector}'.", file=sys.stderr)
        return 1

    out_name = f"repomix-ihd-framework-{sector}.xml"
    cmd = [
        *repomix_cmd,
        "--include",
        ",".join(include_rel),
        "--output",
        out_name,
        "--ignore",
        "**/*blind*,**/*seal*,**/*gate4*,**/*prereg*,repomix-*.xml,.env*",
    ]
    print(
        f"Packing public sector '{sector}' ({len(include_rel)} text files <= {max_file_kb} KB; "
        f"skipped {skipped_large} larger files) -> {out_name}"
    )
    proc = subprocess.run(cmd, cwd=REPO_ROOT)
    return proc.returncode


def main() -> int:
    parser = argparse.ArgumentParser(description="IHD public framework sector fetch, bundle & AI pack helper")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--list", action="store_true", help="List available public sectors, file counts, and sizes")
    group.add_argument("--sparse", choices=sorted(SECTORS), help="Print git sparse-checkout commands for a sector")
    group.add_argument("--bundle", choices=sorted(SECTORS), help="Export a SHA-256 verified .tar.gz bundle")
    group.add_argument("--repomix", choices=sorted(SECTORS), help="Build a sector-scoped repomix XML pack")
    parser.add_argument("--out", type=Path, default=Path("/tmp/ihd-framework-exports"), help="Output directory for --bundle")
    parser.add_argument("--max-file-kb", type=int, default=128, help="Max text file size (KB) for --repomix (default: 128)")
    args = parser.parse_args()

    if args.list:
        return cmd_list()
    if args.sparse:
        return cmd_sparse(args.sparse)
    if args.bundle:
        return cmd_bundle(args.bundle, out_dir=args.out)
    if args.repomix:
        return cmd_repomix(args.repomix, max_file_kb=args.max_file_kb)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
