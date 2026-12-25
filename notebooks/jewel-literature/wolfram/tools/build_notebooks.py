"""Build an editable .nb next to every Jewel Mathematica script (supplements and paper screenings).

The .wl file is the executed source of truth. The notebook holds the same code split into cells at
the package-format markers ("(* ::Section:: *)" etc.), so it needs no front end to build. Rerun this
after editing a script; tools/check_notebooks.wl then confirms each notebook parses and that its code
cells reproduce the script's code exactly.
"""
import re
from pathlib import Path

SUPP = Path(__file__).resolve().parents[1]
MARK = re.compile(r"^\(\* ::(\w+):: \*\)\s*$")
COMMENT = re.compile(r"^\(\*(.*)\*\)\s*$")


def wl_string(s: str) -> str:
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'


def cells(lines):
    out, code, style = [], [], None

    def flush():
        text = "\n".join(code).strip("\n")
        if text.strip():
            out.append((text, "Code"))
        code.clear()

    i = 0
    while i < len(lines):
        m = MARK.match(lines[i])
        if m:
            flush()
            style = m.group(1)
            i += 1
            if style in ("Title", "Section", "Subsection", "Text"):
                text = []
                while i < len(lines) and COMMENT.match(lines[i]) and not MARK.match(lines[i]):
                    text.append(COMMENT.match(lines[i]).group(1))
                    i += 1
                if text:
                    out.append(("\n".join(text), style))
            continue
        code.append(lines[i])
        i += 1
    flush()
    return out


for wl in sorted([*SUPP.glob("JWL-*/JWL-*.wl"), *SUPP.parent.glob("10_NOTEBOOK_ATTACHMENTS/*/JWL-*.wl")]):
    cs = cells(wl.read_text().splitlines())
    body = ",\n".join(f"Cell[{wl_string(t)}, {wl_string(s)}]" for t, s in cs)
    wl.with_suffix(".nb").write_text(
        "(* Generated from " + wl.name + " by tools/build_notebooks.py; edit the .wl and rebuild. *)\n"
        "Notebook[{\n" + body + "\n}, StyleDefinitions -> \"Default.nb\"]\n")
    print(wl.with_suffix(".nb").relative_to(SUPP.parent), len(cs), "cells")
