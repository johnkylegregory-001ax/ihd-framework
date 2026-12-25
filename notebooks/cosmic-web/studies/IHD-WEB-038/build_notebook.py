"""Execute WEB-038 notebook code cells in local CPython and record outputs."""
from pathlib import Path
import base64
import contextlib
import hashlib
import io
import json
import os
import platform

HERE=Path(__file__).resolve().parent
STEM="IHD-WEB-038_Coarse_Energy_Exchange_and_Coupling"


def markdown(source,attachments=None):
    cell={"cell_type":"markdown","metadata":{},"source":source.splitlines(True)}
    if attachments:cell["attachments"]=attachments
    return cell


def main():
    sources=[
        """from pathlib import Path
import importlib.util
import json

candidates=[Path.cwd(),Path.cwd()/"analysis/web/studies/IHD-WEB-038"]
study=next((p for p in candidates if (p/"coarse_exchange_coupling.py").is_file()),None)
if study is None:
    raise RuntimeError("Run from the repository root or WEB-038 directory")
spec=importlib.util.spec_from_file_location("web038",study/"coarse_exchange_coupling.py")
web038=importlib.util.module_from_spec(spec)
spec.loader.exec_module(web038)
print("Loaded the coarse exchange and coupling calculation.")
""",
        """results=web038.main()
""",
        """print("Conserved population-response comparison:")
control=results["exchange_control"]
for key in ("exchange_rate","fixed_temperature_susceptibility",
            "conserved_mode_subtraction","closed_redistribution_susceptibility"):
    print(key,control[key])
print()
print("Common-coupling controls:")
for row in results["projection_controls"]:
    if row["common_coupling"]:
        print(json.dumps(row))
print()
print("Open physical inputs:")
for item in results["open_inputs"]:
    print("- "+item)
"""
    ]
    cells=[markdown("# WEB-038 executed calculation\n\n"
        "Coarse energy exchange and coupling, 17 December 2026 (Pacific).\n\n"
        "The three displayed code cells were actually executed sequentially in "
        "a shared local CPython namespace. No Jupyter kernel was used. The "
        "derivation and embedded figures follow the captured outputs.\n")]
    namespace={"__name__":"__notebook__"};previous=Path.cwd()
    try:
        os.chdir(HERE)
        for count,source in enumerate(sources,1):
            capture=io.StringIO()
            with contextlib.redirect_stdout(capture),contextlib.redirect_stderr(capture):
                exec(compile(source,f"WEB-038-cell-{count}","exec"),namespace)
            cells.append({"cell_type":"code","metadata":{},"execution_count":count,
                          "source":source.splitlines(True),"outputs":[{"output_type":"stream",
                          "name":"stdout","text":capture.getvalue().splitlines(True)}]})
    finally:os.chdir(previous)
    report=(HERE/f"{STEM}.md").read_text();attachments={}
    for name in ("01_coarse_energy_budget.png","02_conserved_metric_response.png"):
        attachments[name]={"image/png":base64.b64encode((HERE/name).read_bytes()).decode()}
        report=report.replace(f"]({name})",f"](attachment:{name})")
    cells.append(markdown(report,attachments))
    for i,cell in enumerate(cells,1):cell["id"]=f"web038-{i:02d}"
    notebook={"nbformat":4,"nbformat_minor":5,"cells":cells,"metadata":{
        "kernelspec":{"display_name":"Python 3","language":"python","name":"python3"},
        "language_info":{"name":"python","version":platform.python_version()},
        "execution_provenance":{"method":"Sequential local CPython exec of displayed code cells",
            "jupyter_kernel_used":False,"date_pacific":"2026-12-17","cell_count":3,
            "outputs":"Captured from actual execution; failures propagate",
            "dependencies":"environment.json"}}}
    (HERE/f"{STEM}.ipynb").write_text(json.dumps(notebook,indent=2,ensure_ascii=False)+"\n")
    files=[]
    for path in sorted(HERE.iterdir()):
        if path.is_file() and path.name!="manifest.json":
            data=path.read_bytes()
            files.append({"path":path.name,"bytes":len(data),"sha256":hashlib.sha256(data).hexdigest()})
    (HERE/"manifest.json").write_text(json.dumps({"study":"IHD-WEB-038",
        "date_pacific":"2026-12-17","excludes":["manifest.json","__pycache__/"],"files":files},indent=2)+"\n")
    print(json.dumps({"notebook":f"{STEM}.ipynb","executed_code_cells":3,
                      "embedded_figures":2,"manifest_files":len(files)}))


if __name__=="__main__":main()
