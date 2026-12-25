"""Execute and package the joint coarse metric-response study."""
from pathlib import Path
import os,json,hashlib,zipfile,platform
from importlib.metadata import version
from IPython.core.interactiveshell import InteractiveShell
from IPython.utils.capture import capture_output
ROOT=Path(__file__).resolve().parent
os.chdir(ROOT);shell=InteractiveShell.instance();cells=[]
def md(s):cells.append(dict(cell_type='markdown',metadata={},source=s.splitlines(keepends=True)))
def code(s):
    with capture_output() as cap:r=shell.run_cell(s,store_history=True)
    if r.error_before_exec or r.error_in_exec:raise RuntimeError(r.error_before_exec or r.error_in_exec)
    outs=[]
    if cap.stdout:outs.append(dict(output_type='stream',name='stdout',text=cap.stdout.splitlines(keepends=True)))
    if cap.stderr:outs.append(dict(output_type='stream',name='stderr',text=cap.stderr.splitlines(keepends=True)))
    for o in cap.outputs:outs.append(dict(output_type='display_data',metadata=o.metadata,data=o.data))
    cells.append(dict(cell_type='code',metadata={},source=s.splitlines(keepends=True),execution_count=shell.execution_count-1,outputs=outs))
md('# IHD-WEB-028 — Joint metric-response matching\n\n'
   'Test the coarse compression matching target using full covariance response and explicit metric contacts. '
   'The stationary reference and evolving state are distinct tests. Extract the complete package before rerunning.')
code('import json\nfrom IPython.display import display, Image\n'
     'import response_matching as study\nresults=study.run()')
md('## Covariance and contact\n\n'
   'The explicit second metric derivative contributes to the same response as the retarded covariance. '
   'Dropping it changes the static sign in the inherited reference.')
code('print(json.dumps(results["reference"],indent=2))\n'
     'print(json.dumps(results["matching"],indent=2))\n'
     'display(Image(filename="01_covariance_and_metric_contact.png"))')
md('## Independent checks\n\n'
   'Compare matrix covariance evolution, Wick response, a dense canonical change of basis and '
   'finite differences of the adiabatic action. All covariance blocks are retained.')
code('print(json.dumps(results["symbolic_checks"],indent=2))\n'
     'print(json.dumps(results["independent_errors"],indent=2))')
md('## Joint geometry and the local limit\n\n'
   r'The joint block is proportional to $\left(\begin{smallmatrix}1&-1\\-1&1\end{smallmatrix}\right)$. '
   'Its null direction preserves physical expansion. This is not the single-lapse block of a P(tau,X) action. '
   'The covariance has pair poles; the zero-frequency approximation has a limited range.')
code('print(json.dumps(results["joint_static_matrix"],indent=2))\n'
     'print("Conserved-energy noise:",results["conserved_energy_noise"])\n'
     'display(Image(filename="02_response_memory_window.png"))')
md('## Evolving-state pulse\n\n'
   'The actual original preparation evolves without resetting. The compact lapse pulse changes '
   'physical expansion at fixed coordinate history. Both density and pressure include the metric contacts. '
   'The recorded responses are derivatives per unit pulse amplitude, not abundance fractions.')
code('print(json.dumps(results["evolving_lapse_pulse"],indent=2))\n'
     'display(Image(filename="03_evolving_metric_pulse.png"))')
md('## Next matching step\n\n'
   'Retain the expansion-trace operator and its memory before reducing the clock and metric constraints. '
   'C2 and a physical cluster amplitude have not been fixed by this reference calculation.')
code('print(results["disposition"])')
for i,c in enumerate(cells):c['id']=f'web028-{i:02d}'
notebook=dict(cells=cells,metadata={'kernelspec':dict(display_name='Python 3',language='python',name='python3'),
    'language_info':dict(name='python',version=platform.python_version()),
    'execution_method':'IPython InteractiveShell with captured actual stream and image outputs.'},nbformat=4,nbformat_minor=5)
(ROOT/'IHD-WEB-028_Executed.ipynb').write_text(json.dumps(notebook,indent=1)+'\n')
packages=['numpy','scipy','sympy','matplotlib','ipython']
(ROOT/'requirements.txt').write_text('\n'.join(packages)+'\n')
(ROOT/'environment.json').write_text(json.dumps(dict(python=platform.python_version(),packages={p:version(p) for p in packages}),indent=2)+'\n')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
provenance=json.loads((ROOT/'provenance.json').read_text())
preserved={v['path']:sha(ROOT/v['path'])==v['sha256'] for v in provenance}
assert all(preserved.values())
payload=sorted(p for p in ROOT.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='manifest.json')
manifest=dict(study='IHD-WEB-028',ancestor_preservation=preserved,
    notebook_code_cells_executed=sum(c['cell_type']=='code' for c in cells),
    files=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in payload])
(ROOT/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
archive=ROOT.parent/'IHD-WEB-028_Research_Package.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
    for p in payload+[ROOT/'manifest.json']:z.write(p,arcname=str(Path(ROOT.name)/p.relative_to(ROOT)))
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    for item in manifest['files']:assert hashlib.sha256(z.read(ROOT.name+'/'+item['path'])).hexdigest()==item['sha256']
assert not any(o['output_type']=='error' for c in cells for o in c.get('outputs',[]))
print(json.dumps(dict(archive=str(archive),bytes=archive.stat().st_size,sha256=sha(archive),
    code_cells=manifest['notebook_code_cells_executed'],
    images=sum('image/png' in o.get('data',{}) for c in cells for o in c.get('outputs',[])),
    preserved=preserved),indent=2))
