"""Execute WEB-031 notebook cells in CPython and store their actual outputs.

Run: python analysis/web/studies/IHD-WEB-031/build_notebook.py
No notebook execution service is used. The figure is a Markdown attachment.
"""
from pathlib import Path
import base64
import contextlib
import hashlib
import io
import json
import os
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.chdir(HERE)


def markdown(text, cell_id, attachments=None):
    cell={'cell_type':'markdown','id':cell_id,'metadata':{},'source':text.splitlines(keepends=True)}
    if attachments is not None:
        cell['attachments']=attachments
    return cell


cells=[markdown('''# IHD-WEB-031: spectral normalization

One finite task: normalize the coarse covariance spectrum and distinguish its energy trace from source noise. Physical IHD mode density and continuum ultraviolet completion remain open.

Code cells below are executed sequentially in CPython by `build_notebook.py`; standard output is captured from that execution. This is not a claim of execution by a Jupyter kernel. The generated plot is included as a Markdown attachment.

See `IHD-WEB-031_Spectral_Normalization.md` for assumptions, units and the derivation.
''','intro')]
sources=[
'''from spectral_normalization import main
results = main()
''',
'''import json
summary = {
    "Lehmann_max_errors": {
        key: max(row["errors"][key] for row in results["lehmann_controls"])
        for key in results["lehmann_controls"][0]["errors"]
    },
    "Fock_cutoff_convergence": results["fock_truncation_convergence"],
    "matrix_checks": results["matrix_covariance_checks"],
    "ultraviolet_status": results["ultraviolet_audit"]
}
print(json.dumps(summary, indent=2))
''',
'''control = results["lehmann_controls"][1]
print("At beta*hbar*omega = 1:")
for key in ["stationary_weight", "regular_weight", "total_variance", "missed_fraction_if_static_omitted"]:
    print(f"{key}: {control[key]:.12f}")
assert abs(control["stationary_weight"] + control["regular_weight"] - control["total_variance"]) < 1e-12
print("All spectral area is accounted for; no cosmological amplitude is fitted.")
''']
namespace={'__name__':'__main__'}
for number,source in enumerate(sources,1):
    stream=io.StringIO()
    with contextlib.redirect_stdout(stream):
        exec(compile(source,f'WEB031-cell-{number}','exec'),namespace)
    cells.append({'cell_type':'code','id':f'compute-{number}','metadata':{},'source':source.splitlines(keepends=True),'execution_count':number,
        'outputs':[{'output_type':'stream','name':'stdout','text':stream.getvalue().splitlines(keepends=True)}]})
png=base64.b64encode((HERE/'01_static_spectral_weight.png').read_bytes()).decode()
cells.append(markdown('''## Spectral accounting

![Integrated spectral line weights](attachment:static-spectral-weight.png)

Orange is the stationary contribution; blue contains the nonzero-frequency lines reconstructed from equilibrium response. The 39.32% example is not an IHD abundance.
''','figure',{'static-spectral-weight.png':{'image/png':png}}))
notebook={'cells':cells,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},'language_info':{'name':'python','version':sys.version.split()[0]},'execution_method':'Sequential CPython cells; real stdout; Markdown figure attachment'},'nbformat':4,'nbformat_minor':5}
(HERE/'IHD-WEB-031_Executed.ipynb').write_text(json.dumps(notebook,indent=1,ensure_ascii=False)+'\n')
files=[p for p in sorted(HERE.rglob('*')) if p.is_file() and p.name!='manifest.json' and '__pycache__' not in p.parts]
manifest={'study':'IHD-WEB-031','date':'2026-12-13','files':[{'path':str(p.relative_to(HERE)),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in files]}
(HERE/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(json.dumps({'executed_cells':len(sources),'files_in_manifest':len(files),'notebook':'IHD-WEB-031_Executed.ipynb','figure_embedded_as_markdown_attachment':True}))
