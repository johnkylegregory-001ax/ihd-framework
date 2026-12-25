"""Build per-supplement README files, MANIFEST.json and CROSS_VALIDATION.md from each results.json.

Everything is derived from what the scripts wrote; nothing is entered by hand. run_all.sh calls this after
the scripts and the notebook rebuild. Exit status is nonzero if any supplement has no results.
"""
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

SUPP = Path(__file__).resolve().parents[1]
STATUSES = ("PASS", "FAIL", "UNRESOLVED")
SECTIONS = ["Mathematical findings", "Comparison with the corpus, literature or data", "Jewel implications",
            "Open questions", "Validation status"]


def cell(x) -> str:
    return str(x).replace("|", "/").replace("\n", " ")


def table(rows, keys) -> list[str]:
    return ["| " + " | ".join(keys) + " |", "|" + "---|" * len(keys)] + [
        "| " + " | ".join(cell(r.get(k, "")) for k in keys) + " |" for r in rows]


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def title_of(script: Path) -> tuple[str, list[str]]:
    lines = script.read_text().splitlines()
    title, text, i = "", [], 0
    while i < len(lines):
        if lines[i].startswith("(* ::Title:: *)"):
            title = lines[i + 1].strip()[3:-2].strip()
        elif lines[i].startswith("(* ::Text:: *)") and title:
            i += 1
            while i < len(lines) and lines[i].startswith("(*") and not lines[i].startswith("(* ::"):
                text.append(lines[i].strip()[2:-2].strip())
                i += 1
            break
        i += 1
    return title, text


def supplement(d: Path) -> dict | None:
    res = d / "results.json"
    if not res.exists():
        print(f"{d.name}: no results.json", file=sys.stderr)
        return None
    r = json.loads(res.read_text())
    title, intro = title_of(d / f"{d.name}.wl")
    checks, cross = r.get("verification", []), r.get("cross_validation", [])
    files = sorted(str(p.relative_to(d)) for p in d.rglob("*") if p.is_file() and p.name != "README.md")
    return {"id": d.name, "title": title, "intro": intro, "metadata": r.get("metadata", {}),
            "validation_status": r.get("validation_status"), "checks": checks, "cross_validation": cross,
            "check_counts": dict(Counter(c["status"] if c["status"] in STATUSES else "OTHER" for c in checks)),
            "cross_counts": dict(Counter(c["status"] for c in cross)), "report": r.get("report", {}),
            "figures": r.get("figures", []), "files": files,
            "sha256": {f: sha256(d / f) for f in files if f.endswith((".wl", ".nb", ".json"))}}


def counts(c: dict) -> str:
    return ", ".join(f"{k} {v}" for k, v in sorted(c.items())) or "none"


def write_readme(s: dict) -> None:
    notpass = [c for c in s["checks"] if c["status"] != "PASS"]
    lines = [f"# {s['title'] or s['id']}", "", *s["intro"], "", "```text",
             *(f"{k}: {v}" for k, v in s["metadata"].items()), "```", "",
             f"Validation status: **{s['validation_status']}** (checks {counts(s['check_counts'])}; "
             f"cross-validation {counts(s['cross_counts'])}).", "", "## Findings", ""]
    for key, name in zip("ABCDE", SECTIONS):
        if key in s["report"]:
            lines += [f"**{key}. {name}.** {s['report'][key]}", ""]
    if notpass:
        lines += ["## Checks not passing", ""] + table(notpass, ["check", "status", "detail"]) + [""]
    lines += ["## Files", "", f"- `{s['id']}.wl` - headless script, the executed source of truth",
              f"- `{s['id']}.nb` - editable notebook generated from the script",
              "- `results.json`, `verification_report.md`", *(f"- `{f}`" for f in s["figures"]), "",
              f"Run: `../run_all.sh {s['id']}`.", ""]
    (SUPP / s["id"] / "README.md").write_text("\n".join(lines))


def main() -> int:
    dirs = sorted(d for d in SUPP.glob("JWL-*") if d.is_dir())
    sups = [supplement(d) for d in dirs]
    missing = [d.name for d, s in zip(dirs, sups) if s is None]
    sups = [s for s in sups if s]
    for s in sups:
        write_readme(s)
    xrows = [{"supplement": s["id"], **c} for s in sups for c in s["cross_validation"]]
    xc = Counter(r["status"] for r in xrows)
    xv = ["# Jewel cross-validation", "",
          "Each row compares the 30-digit Mathematica value with an independent implementation (the Python Jewel "
          "solver, Codex or Kiro outputs, or a corpus table). Tolerances were fixed in `Common.wl` before any "
          "comparison was run; a disagreement stays FAIL with both values.", "",
          f"Rows: {len(xrows)} ({counts(xc)}).", ""]
    xv += table(xrows, ["supplement", "quantity", "reference", "reference_value", "mathematica", "difference",
                        "tolerance", "status"])
    (SUPP / "CROSS_VALIDATION.md").write_text("\n".join(xv) + "\n")
    manifest = {"generated_by": "tools/build_reports.py",
                "shared": {f: sha256(SUPP / f) for f in ("JewelCore.wl", "Common.wl", "run_all.sh")},
                "supplements": [{k: s[k] for k in ("id", "title", "metadata", "validation_status", "check_counts",
                                                    "cross_counts", "files", "sha256")} for s in sups],
                "missing_results": missing}
    (SUPP / "MANIFEST.json").write_text(json.dumps(manifest, indent=1) + "\n")
    rd = ["# Jewel Mathematica supplements", "",
          "Wolfram Language supplements for Jewel accessibility statistics, written and run by Claude. "
          "Python notebooks belong to Codex and R notebooks to Kiro; their outputs are read here only as references.", "",
          "- `JewelCore.wl` - the three available-fraction laws, entropy, occupation by global maximisation, the "
          "minimal kernel's jump, exact finite-G counting, Wu's closed form, BE/FD; 30-digit working precision.",
          "- `Common.wl` - references, predeclared tolerances, report writer.",
          "- `JWL-REF-000/` - reproduction of the Python Jewel solver (the base every later supplement builds on).",
          "- `JWL-REV-*/` - one supplement per Jewel corpus revision (weekend compute queue).",
          "- `run_all.sh` - runs everything headless under a memory cap; `tools/` - notebook builder/checker, this report.", "",
          "## Supplements", ""]
    rd += table([{"id": f"[{s['id']}]({s['id']}/README.md)", "title": s["title"].split(" - ", 1)[-1],
                  "status": s["validation_status"], "checks": counts(s["check_counts"]),
                  "cross-checks": counts(s["cross_counts"])} for s in sups],
                ["id", "title", "status", "checks", "cross-checks"])
    rd += ["", f"Cross-validation: {len(xrows)} rows ({counts(xc)}); see [CROSS_VALIDATION.md](CROSS_VALIDATION.md).", ""]
    (SUPP / "README.md").write_text("\n".join(rd))
    print(f"reports: {len(sups)} supplements, {len(xrows)} cross-validation rows, missing {missing or 'none'}")
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
