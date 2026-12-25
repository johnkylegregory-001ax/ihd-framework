"""Execute notebook cells with IPython and assemble the finite research record."""
from pathlib import Path
import os, json, hashlib, shutil, zipfile, platform
from importlib.metadata import version
from IPython.core.interactiveshell import InteractiveShell
from IPython.utils.capture import capture_output

root=Path(__file__).resolve().parent
os.chdir(root)
shell=InteractiveShell.instance()
cells=[]
def md(source):
    cells.append({"cell_type":"markdown","metadata":{},"source":source.splitlines(keepends=True)})
def code(source):
    with capture_output() as cap:
        result=shell.run_cell(source,store_history=True)
    if result.error_before_exec or result.error_in_exec:
        raise RuntimeError(result.error_before_exec or result.error_in_exec)
    outputs=[]
    if cap.stdout:outputs.append({"output_type":"stream","name":"stdout","text":cap.stdout.splitlines(keepends=True)})
    if cap.stderr:outputs.append({"output_type":"stream","name":"stderr","text":cap.stderr.splitlines(keepends=True)})
    for out in cap.outputs:
        outputs.append({"output_type":"display_data","metadata":out.metadata,"data":out.data})
    cells.append({"cell_type":"code","metadata":{},"source":source.splitlines(keepends=True),
                  "execution_count":shell.execution_count-1,"outputs":outputs})

md("# IHD-WEB-022 — Expansion, decoherence and source balance\n\n"
   "A finite consistency task using recovered IHD tools. Read the companion derivation for the model assumptions. "
   "The required-power expression is a necessary matching condition, not a fitted physical source. "
   "Extract the complete ZIP before rerunning; the script and vendored source modules must remain beside this notebook.")
code("import json\nfrom pathlib import Path\nfrom IPython.display import display, Image\n"
     "import state_source_balance as study\nresults=study.run()")
md("## The three independent obligations\n\n"
   "A stationary energy floor, its gravitational density dressing, and the required pressure must all agree. "
   "The canonical fixed-comoving-mode dictionary does not acquire those properties merely through dephasing.")
code('print(json.dumps(results["background_checkpoints"][0],indent=2))')
code('display(Image(filename="01_required_exchange.png"))')
code('display(Image(filename="02_pressure_mismatch.png"))')
md("## Exchange through unresolved covariance\n\n"
   "The existing SPR003 local diagnostic supplies a controlled conservation check. Its interaction energy is retained. "
   "It is not a native IHD completion and does not predict cosmological input power.")
code('print(json.dumps(results["projected_exchange"],indent=2))\n'
     'print(json.dumps(results["fock_dephasing"],indent=2))\n'
     'print(json.dumps(results["physical_state_controls"],indent=2))')
md("## The decoherence partition stays distinct\n\n"
   "The archived gamma value is used only as a clock/partition check. It is not a mass fraction or the required energy rate.")
code('print(json.dumps(results["decoherence_partition"],indent=2))\n'
     'print(json.dumps(results["symbolic_identities"],indent=2))')
md("## Continuation\n\n"
   "Next derive the physical mode measure and resolved–unresolved interaction stress, then require energy, density, "
   "pressure and total conservation together. Shear remains paused. Rev16.3 is pending; no agreement with it is presumed.")
for i,cell in enumerate(cells):cell["id"]=f"web022-{i:02d}"
notebook={"cells":cells,"metadata":{"kernelspec":{"display_name":"Python 3","language":"python","name":"python3"},
          "language_info":{"name":"python","version":platform.python_version()},
          "execution_method":"Code cells executed with IPython InteractiveShell and captured rich outputs."},
          "nbformat":4,"nbformat_minor":5}
(root/"IHD-WEB-022_Executed.ipynb").write_text(json.dumps(notebook,indent=1)+"\n")

inputs=root/"inputs";inputs.mkdir(exist_ok=True)
sources=root.parent/"IHD-REV-AUDIT/source"
for name in ["IHD-MEM-005_Causal_Stress_Addendum_2026-11-28.md",
             "IHD-WEB-012_Derivation.md","IHD-WEB-017_Coarse_Grained_Closure.md",
             "IHD-SPR-003_Derivation.md",
             "IHD_Revision_14_11_Running_Estar_and_Gate4_Recomputation.pdf"]:
    shutil.copy2(sources/name,inputs/name)
control=root.parent/"IHD-REV-AUDIT/deliverables/IHD_Current_Toolbox_2026-12-11/controls"
for name in ["WEB021_Recovery_Correction_2026-12-11.md","IHD_Closure_Ledger_Supplement_2026-12-09.md"]:
    shutil.copy2(control/name,inputs/name)
requirements=["numpy","scipy","sympy","matplotlib","ipython"]
(root/"requirements.txt").write_text("\n".join(requirements)+"\n")
(root/"environment.json").write_text(json.dumps(
    {"python":platform.python_version(),"packages":{x:version(x) for x in requirements}},indent=2))
(root/"README.md").write_text("""# IHD-WEB-022

Read IHD-WEB-022_State_Source_Balance.md first. The package derives necessary
source-matching constraints, with no fitted energy supply or cosmological abundance.

Run python state_source_balance.py from this directory. The executed notebook
requires the accompanying script and vendor directory. It was executed through
IPython; dependency versions are in environment.json.

The vendor modules are copied unchanged from the recovered Observation Extensions
and SPR003 packages. The old source-matching failure and causal limitations remain
in force. This study does not rerun or recount the 212 historical package tests.

Results: seven symbolic identities; direct metric derivative; exact number-
dephasing control; positive quantum covariance fixtures; direct pressure checks;
decoherence partition; cross-covariance exchange with interaction energy retained.

The new result is conditional on the stated canonical dictionary, fixed comoving
measure and inherited metric stress. New interactions or a changing measure need
their full metric variation. Rev16.3 is pending upload.
""")
(root/"Continuation_Record.md").write_text("""# Continuation record — 11 December 2026

WEB022 derives a necessary canonical energy-input bound when imposing the adopted
stationary floor and density dressing in the MEM005 finite-mode dictionary.
At z=0 its lower bound is Q/(H epsilon_I)=2.996829. Energy-neutral dephasing cannot
satisfy it. The instantaneously unsqueezed density-matched class has w=+0.337147,
compared with adopted w_I=-0.997826, under the inherited stress operator.

Newly explicit bookkeeping: covariance drivers change the source balance.
Using 2Y versus the full dot X in the pressure differs when J_X is nonzero;
the interaction action, not an algebraic preference, determines full stress.

Constructive object: J_r=A_ru C^T+C A_ru^T, Q_r=Tr(G_r J_r)/(2V).
Cross-covariance can exchange energy at zero field means. Include interaction
energy and its stress. The SPR003 control checks this mechanism but does not
close the native cosmological source.

Next finite target: physical mode measure and resolved/unresolved interaction
stress, then simultaneous energy/density/pressure/conservation checks.
Keep expansion and decoherence ahead of shear. Do not fit a pumping rate or
equate the archived gamma benchmark to energy production.

Master-ledger MF/PB1 parent items remain open/gated. This is a conditional
sub-result; the original calibration, ledger and scientific revisions are unchanged.
The user will upload Rev16.3; reconcile it before adopting any superseding decision.
""")
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
vendor_originals={
 "ihd_observation_extensions.py":root.parent/"IHD-REV-AUDIT/packages/IHD_Observation_Extensions_v1/IHD_Observation_Extensions_v1/ihd_observation_extensions.py",
 "ihd_metric_stress.py":root.parent/"IHD-REV-AUDIT/packages/IHD_Observation_Extensions_v1/IHD_Observation_Extensions_v1/ihd_metric_stress.py",
 "local_parent.py":root.parent/"IHD-REV-AUDIT/packages/IHD_Observation_Extensions_v1/IHD_Observation_Extensions_v1/spatial_response/IHD-SPR-003/local_parent.py"}
preservation={name:sha(root/"vendor"/name)==sha(original) for name,original in vendor_originals.items()}
assert all(preservation.values())
payload=[p for p in root.rglob("*") if p.is_file() and "__pycache__" not in p.parts
         and p.name!="manifest.json"]
manifest={"study":"IHD-WEB-022","date":"2026-12-11","original_modules_unchanged":preservation,
  "execution":"Python script and IPython notebook cells executed; no Mathematica execution claimed.",
  "files":[{"path":str(p.relative_to(root)),"sha256":sha(p),"bytes":p.stat().st_size} for p in sorted(payload)]}
(root/"manifest.json").write_text(json.dumps(manifest,indent=2))
archive=root.parent/"IHD-WEB-022_Research_Package.zip"
with zipfile.ZipFile(archive,"w",zipfile.ZIP_DEFLATED) as z:
    for p in sorted(payload)+[root/"manifest.json"]:z.write(p,arcname=str(Path(root.name)/p.relative_to(root)))
with zipfile.ZipFile(archive) as z:assert z.testzip() is None
print(json.dumps({"notebook_code_cells":sum(c["cell_type"]=="code" for c in cells),
    "source_preservation":preservation,"zip_bytes":archive.stat().st_size,"archive":str(archive)},indent=2))
