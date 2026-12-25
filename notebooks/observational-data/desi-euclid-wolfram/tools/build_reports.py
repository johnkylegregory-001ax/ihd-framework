"""Build the README files, MANIFEST.json and CROSS_VALIDATION.md from the supplements' results.json.

Everything here is derived from what the scripts wrote; nothing is entered by hand. run_all.sh calls this
after the scripts and the notebook rebuild. Exit status is nonzero if any supplement has no results.
"""
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

SUPP = Path(__file__).resolve().parents[1]
REPO = SUPP.parents[2]
META_KEYS = ["Paper ID", "Python notebook", "Mathematica notebook", "IHD revision", "Dataset version",
             "Covariance product", "Analysis status"]
STATUSES = ("PASS", "FAIL", "UNRESOLVED")


def cell(x) -> str:
    return str(x).replace("|", "/").replace("\n", " ")


def table(rows, keys) -> list[str]:
    return ["| " + " | ".join(keys) + " |", "|" + "---|" * len(keys)] + [
        "| " + " | ".join(cell(r.get(k, "")) for k in keys) + " |" for r in rows]


def header(script: Path) -> tuple[str, list[str]]:
    """Title and the Text cell right after it (papers, pairing, question)."""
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


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def supplement(d: Path) -> dict | None:
    sid, script, res = d.name, d / f"{d.name}.wl", d / "results.json"
    if not res.exists():
        print(f"{sid}: no results.json", file=sys.stderr)
        return None
    r = json.loads(res.read_text())
    title, text = header(script)
    checks = r.get("verification", [])
    counts = Counter(c["status"] if c["status"] in STATUSES else "OTHER" for c in checks)
    cross = r.get("cross_validation", [])
    xcounts = Counter(c["status"] for c in cross)
    files = sorted(str(p.relative_to(d)) for p in d.rglob("*") if p.is_file() and p.name != "README.md")
    return {"id": sid, "title": title, "intro": text, "metadata": r["metadata"],
            "validation_status": r["validation_status"], "checks": checks, "check_counts": dict(counts),
            "cross_validation": cross, "cross_counts": dict(xcounts), "report": r.get("report", {}),
            "figures": r.get("figures", []), "files": files,
            "sha256": {f: sha256(d / f) for f in files if f.endswith((".wl", ".nb", ".json"))}}


def write_readme(s: dict) -> None:
    rep = s["report"]
    unresolved = [c for c in s["checks"] if c["status"] == "UNRESOLVED"]
    failed = [c for c in s["checks"] if c["status"] not in ("PASS", "UNRESOLVED")]
    lines = [f"# {s['title'] or s['id']}", "", *s["intro"], "",
             "## Pairing", "", "```text", *(f"{k}: {s['metadata'].get(k, '')}" for k in META_KEYS), "```", "",
             f"Validation status: **{s['validation_status']}** "
             f"({', '.join(f'{k} {v}' for k, v in sorted(s['check_counts'].items()))}; "
             f"Python cross-checks {', '.join(f'{k} {v}' for k, v in sorted(s['cross_counts'].items())) or 'none'}).", "",
             "## Scientific purpose and findings", ""]
    for key, name in zip("ABCDE", ["Mathematical findings", "Observational comparison", "IHD implications",
                                   "Open questions", "Validation status"]):
        if key in rep:
            lines += [f"**{key}. {name}.** {rep[key]}", ""]
    if unresolved or failed:
        lines += ["## Checks not passing", ""] + table(unresolved + failed, ["check", "status", "detail"]) + [""]
    lines += ["## Files", "",
              f"- `{s['id']}.wl` - headless script, the executed source of truth",
              f"- `{s['id']}.nb` - editable notebook generated from the script (`tools/build_notebooks.py`)",
              "- `results.json` - machine-readable results", "- `verification_report.md` - full check list and "
              "Python-Mathematica table",
              *(f"- `{f}`" for f in s["figures"]), "",
              "Run: `../run_all.sh " + s["id"] + "` (or `wolframscript -file " + s["id"] + ".wl`).", ""]
    (SUPP / s["id"] / "README.md").write_text("\n".join(lines))


def unresolved_core() -> list[str]:
    """Shared definitions IHDCore itself marks UNRESOLVED (none at present; kept so a future one is listed)."""
    return [m.group(0) for m in re.finditer(r"^\w+::usage = \".*UNRESOLVED.*\";", (SUPP / "IHDCore.wl").read_text(), re.M)]


def main() -> int:
    sups = [supplement(d) for d in sorted(SUPP.glob("IHD-*")) if d.is_dir()]
    missing = [d.name for d, s in zip(sorted(SUPP.glob("IHD-*")), sups) if s is None]
    sups = [s for s in sups if s]
    for s in sups:
        write_readme(s)

    xrows = [{"supplement": s["id"], **c} for s in sups for c in s["cross_validation"]]
    xc = Counter(r["status"] for r in xrows)
    xv = ["# Python-Mathematica cross-validation", "",
          "Every row is a quantity computed independently by both systems from the same inputs, units and covariance "
          "ordering. Tolerances were fixed in `Common.wl` (`$Tolerances`) before any comparison was run; a disagreement "
          "would be kept as FAIL with both values, never resolved by changing parameters.", "",
          f"Rows: {len(xrows)} ({', '.join(f'{k} {v}' for k, v in sorted(xc.items()))}).", ""]
    xv += table(xrows, ["supplement", "quantity", "python", "mathematica", "difference", "relative", "tolerance", "status"])
    (SUPP / "CROSS_VALIDATION.md").write_text("\n".join(xv) + "\n")

    manifest = {"generated_by": "tools/build_reports.py", "shared": {f: sha256(SUPP / f) for f in
                                                                     ("IHDCore.wl", "Common.wl", "run_all.sh")},
                "python_reference": {"script": "python_reference/python_reference.py",
                                     "sha256": sha256(SUPP / "python_reference" / "python_reference.json")},
                "supplements": [{k: s[k] for k in ("id", "title", "metadata", "validation_status", "check_counts",
                                                    "cross_counts", "files", "sha256")} for s in sups],
                "missing_results": missing}
    (SUPP / "MANIFEST.json").write_text(json.dumps(manifest, indent=1) + "\n")

    status = Counter(s["validation_status"] for s in sups)
    unres = [{"supplement": s["id"], **c} for s in sups for c in s["checks"] if c["status"] == "UNRESOLVED"]
    rd = ["# IHD Mathematica supplements (DESI-Euclid 2026 archive)", "",
          "Wolfram Language supplements that independently re-derive and re-evaluate the IHD observational analyses "
          "of the Python notebooks in `../10_NOTEBOOK_ATTACHMENTS` (papers July 29 - October 24, 2026). Each supplement "
          "is a headless `.wl` script run by `wolframscript`, with an editable `.nb` generated from it.", "",
          "## Layout", "",
          "- `IHDCore.wl` - shared IHD background definitions, each traced to the revision corpus (header lists the "
          "equation sources); flat by construction (Rev 15.4 eq. 23 has no curvature term).",
          "- `Common.wl` - data loaders, predeclared Python-Mathematica tolerances, report writer.",
          "- `python_reference/` - the Python side of every comparison, produced from the repository's own analysis code.",
          "- `IHD-XXX-NNN/` - one folder per supplement (script, notebook, README, results.json, verification_report.md, figures).",
          "- `run_all.sh` - runs everything headless; `tools/` - notebook builder/checker and this report builder.",
          "- `CROSS_VALIDATION.md`, `MANIFEST.json` - aggregated comparison table and file manifest with SHA-256.", "",
          "Parameter categories are kept separate throughout: (1) frozen historical internal cosmology "
          "(H0 = 67.777941, Om = 0.307511457, OI = 0.692398543, Or = 0.00009); (2) IHD theory-predicted matter fraction; "
          "(3) IHD-conditioned observational matter fraction; (4) matched flat LCDM (comparison only); (5) external "
          "fiducial cosmologies of the published reductions.", "",
          "## Supplements", "",
          f"Status: {', '.join(f'{k} {v}' for k, v in sorted(status.items()))}"
          + (f"; no results yet: {', '.join(missing)}" if missing else "") + ".", ""]
    rd += table([{"id": f"[{s['id']}]({s['id']}/README.md)", "area": s["title"].split(" - ", 1)[-1].replace(
        " (Mathematica supplement)", ""), "papers": s["metadata"].get("Paper ID", ""),
                  "python": s["metadata"].get("Python notebook", ""), "status": s["validation_status"],
                  "checks": ", ".join(f"{k} {v}" for k, v in sorted(s["check_counts"].items())),
                  "py cross-checks": ", ".join(f"{k} {v}" for k, v in sorted(s["cross_counts"].items()))} for s in sups],
                ["id", "area", "papers", "python", "status", "checks", "py cross-checks"])
    rd += ["", f"Python-Mathematica comparisons: {len(xrows)} rows "
               f"({', '.join(f'{k} {v}' for k, v in sorted(xc.items()))}); see [CROSS_VALIDATION.md](CROSS_VALIDATION.md).", "",
           "## Unresolved dependencies", "",
           "Shared definitions marked UNRESOLVED in IHDCore: " + (", ".join(unresolved_core()) or "none") + ".", ""]
    rd += (table(unres, ["supplement", "check", "detail"]) if unres else ["No check is UNRESOLVED."]) + [""]
    rd += ["## Running", "", "```bash", "./run_all.sh                 # Python reference, all supplements, notebooks, reports",
           "./run_all.sh IHD-LYA-008     # one supplement", "SKIP_PYTHON=1 ./run_all.sh   # reuse python_reference.json",
           "```", "", "Requires Wolfram Engine (`wolframscript`) and the repository's `uv` environment for the Python "
           "reference. No notebook front end or GPU is needed.", ""]
    (SUPP / "README.md").write_text("\n".join(rd))
    print(f"reports: {len(sups)} supplements, {len(xrows)} cross-validation rows, missing {missing or 'none'}")
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
