"""Execute WEB-033 notebook cells in CPython and capture real outputs."""
from pathlib import Path
import base64
import contextlib
import hashlib
import io
import json
import os
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
os.chdir(HERE)


def markdown(text,cell_id,attachments=None):
    cell={'cell_type':'markdown','id':cell_id,'metadata':{},'source':text.splitlines(keepends=True)}
    if attachments is not None:
        cell['attachments']=attachments
    return cell


cells=[markdown(r'''# IHD-WEB-033: coarse state, bath normalization and metric energy

A declared finite Gaussian system–bath action yields both its normalized retained state and the partition ratio $Z_{\rm ex}=Z_{\rm tot}/Z_B$. Their derivatives distinguish bare energy, thermodynamic excess energy and the complete source.

$$U_{\rm ex}=\langle H_{\rm mf}+\beta\partial_\beta H_{\rm mf}\rangle,
\qquad S_{\rm ex}=S_{\rm vN}+\beta^2\langle\partial_\beta H_{\rm mf}\rangle.$$

The same determinant recovers Revision 16.1's ground-shift integral. A separate conditional covariant check proves that a constant-coefficient term linear in expansion is a boundary term, not a bulk source.

All numerical controls use hbar = k_B = 1, unit masses and synthetic scaled parameters. Physical IHD bath normalization, mode measure, metric dependence, compression response and continuum convergence remain open.

These displayed code cells are executed sequentially in CPython by `build_notebook.py`, with actual stdout captured. This is not a claim of execution by a Jupyter kernel. Full derivations and scope are in `IHD-WEB-033_Coarse_State_and_Metric_Energy.md`.
''','intro')]
sources=[
'''from coarse_bath_dictionary import main
results = main()
''',
'''import json
ground = results["ground_control"]
decomposition = {
    key: ground[key]
    for key in ["U_bare", "U_interaction", "U_bath_shift", "U_ex", "S_vN", "S_ex", "normal_weight_N", "pair_weight_M"]
}
print(json.dumps(decomposition, indent=2))
assert abs(ground["U_bare"] + ground["U_interaction"] + ground["U_bath_shift"] - ground["U_ex"]) < 1e-12
print("The full energy decomposition closes; the two entropy quantities differ.")
''',
'''print("Symbolic geometry/source checks:")
for key, value in results["symbolic_residuals"].items():
    print(f"{key}: residual = {value}")
print()
print("Remaining physical inputs:")
print(json.dumps(results["status"], indent=2))
'''
]
namespace={'__name__':'__main__'}
for number,source in enumerate(sources,1):
    stream=io.StringIO()
    with contextlib.redirect_stdout(stream):
        exec(compile(source,f'WEB033-cell-{number}','exec'),namespace)
    cells.append({'cell_type':'code','id':f'compute-{number}','metadata':{},'source':source.splitlines(keepends=True),
                  'execution_count':number,'outputs':[{'output_type':'stream','name':'stdout','text':stream.getvalue().splitlines(keepends=True)}]})
for filename,title,caption in [
    ('01_energy_dictionary.png','Energy accounting','The coupled-total-minus-free-bath energy contains the retained bare energy, interaction energy and bath deformation. The counterterm is retained.'),
    ('02_entropy_dictionary.png','Entropy accounting','At zero temperature the reduced state remains mixed through entanglement while the thermodynamic excess entropy vanishes. Neither curve has been identified with the full horizon entropy.')]:
    png=base64.b64encode((HERE/filename).read_bytes()).decode()
    cells.append(markdown(f'## {title}\n\n![{title}](attachment:{filename})\n\n{caption}\n',filename.replace('.png',''),
                          {filename:{'image/png':png}}))
notebook={'cells':cells,'metadata':{
    'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},
    'language_info':{'name':'python','version':sys.version.split()[0]},
    'execution_method':'Sequential CPython cells; real stdout; Markdown figure attachments'},'nbformat':4,'nbformat_minor':5}
(HERE/'IHD-WEB-033_Executed.ipynb').write_text(json.dumps(notebook,indent=1,ensure_ascii=False)+'\n')
files=[p for p in sorted(HERE.rglob('*')) if p.is_file() and p.name!='manifest.json' and '__pycache__' not in p.parts]
manifest={'study':'IHD-WEB-033','date_pacific':'2026-12-13','files':[
    {'path':str(p.relative_to(HERE)),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in files]}
(HERE/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(json.dumps({'executed_cells':len(sources),'manifest_files':len(files),'embedded_figures':2,'notebook':'IHD-WEB-033_Executed.ipynb'}))
