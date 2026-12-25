from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest


PROJECT_ROOT = Path(__file__).resolve().parents[1]
JEWEL_STATISTICS = PROJECT_ROOT / "mathematica" / "Kernel" / "JewelStatistics.wl"


def find_wolframscript() -> str:
    candidates = [
        os.environ.get("WOLFRAMSCRIPT"),
        "/Applications/Wolfram.app/Contents/MacOS/wolframscript",
        shutil.which("wolframscript"),
    ]
    for candidate in candidates:
        if candidate and Path(candidate).is_file():
            return candidate
    pytest.skip("wolframscript is not available on this machine")


def test_wolfram_kernel_endpoint_and_corridor_smoke():
    wolframscript = find_wolframscript()
    code = f'''
Get["{JEWEL_STATISTICS.as_posix()}"];
proofs = JewelStatistics`EndpointProofs[];
ClearAll[x, w, g];
residual = g*Log[w] + (1 - g)*Log[1 + w] - x;
mon = FullSimplify[
  D[residual, w] > 0,
  Assumptions -> {{w > 0, 0 < g < 1, Element[x, Reals]}}
];
bound = FullSimplify[
  0 < JewelStatistics`HaldaneWuOccupationFromW[w, g] < 1/g,
  Assumptions -> {{w > 0, 0 < g < 1}}
];
If[
  proofs["BEProof"] === True && proofs["FDProof"] === True && mon === True && bound === True,
  "PASS",
  "FAIL"
]
'''
    result = subprocess.run(
        [wolframscript, "-code", code],
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )

    assert result.returncode == 0, result.stderr
    assert result.stdout.strip().endswith("PASS"), result.stdout + result.stderr
