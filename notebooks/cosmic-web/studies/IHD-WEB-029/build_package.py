"""Execute the WEB029 notebook, retain actual outputs, and package verified inputs."""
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


md('# IHD-WEB-029 — Constraint reduction and causal response\n\n'
   'Continue the conditional coarse expansion-trace action from WEB-028. '
   'Density, momentum and pressure must be varied together. '
   'Extract the entire package before rerunning; no network access is needed.')
code('import json\nfrom IPython.display import display, Image\n'
     'import constraint_response as study\nresults=study.run()\n'
     'print(results["outcome"])')
md('## Stress and gravitational constraints\n\n'
   r'With $U=B\,\delta\mathcal J$, the expansion source is '
   r'$\delta\rho=-HU$, $q=-U/3$, $\delta p=(\dot U+3HU)/3$. '
   r'Consequently $\delta\rho-3Hq=0$ while the full clock source is $2\mathcal A(\dot\pi-\Psi)$. '
   'This operator can change dynamics but cannot be counted as an independent Poisson density.')
code('print(json.dumps(results["symbolic_checks"],indent=2))\n'
     'display(Image(filename="01_density_momentum_cancellation.png"))')
md('## Matter-inclusive evolution checks\n\n'
   'The retained active background includes dust and radiation. '
   'Six controls verify the reduced equations against the clock equation and the spatial Einstein trace. '
   'Coefficient values and initial seeds are declared checks, not fitted growth forecasts.')
code('print(json.dumps(results["today"],indent=2))\n'
     'print(json.dumps(results["coupled_constraint_controls"],indent=2))')
md('## Independent action reduction\n\n'
   'A separate single-clock action check eliminates lapse and shift by a Schur complement. '
   'The exact flat-background limit exposes a Jeans band despite positive quartic stiffness. '
   'That limit is not the retained IHD cosmological background.')
code('print(json.dumps(results["independent_schur_check"],indent=2))\n'
     'display(Image(filename="02_constraint_reduced_jeans_control.png"))')
md('## Retain memory through the constraint\n\n'
   r'The causal equation is $U=U_{\rm init}+\mathcal B^R*(\mathcal S_k-U/(6M^2))$. '
   'A stationary auxiliary-state realization is checked against an independent frequency resolvent. '
   'Its inherited spectral shape has an explicitly arbitrary B(0)/M² = 0.1 normalization.')
code('print(json.dumps(results["memory_control"],indent=2))\n'
     'display(Image(filename="03_retarded_constraint_response.png"))')
md('## Next finite target\n\n'
   'Match the irreducible clock-rest density response while holding the expansion perturbation fixed. '
   'That requires the physical spatial measure and state transport law; internal q labels are not spatial k. '
   'C2, physical B and the complete two-time/spatial kernel are still unselected. '
   'See the accompanying report and continuation record for the complete equations and references.')
code('print(results["scope"])')

for i,c in enumerate(cells):c['id']=f'web029-{i:02d}'
notebook=dict(cells=cells,metadata={'kernelspec':dict(display_name='Python 3',language='python',name='python3'),
    'language_info':dict(name='python',version=platform.python_version()),
    'execution_method':'IPython InteractiveShell with captured actual stream and image outputs.'},nbformat=4,nbformat_minor=5)
(ROOT/'IHD-WEB-029_Executed.ipynb').write_text(json.dumps(notebook,indent=1)+'\n')
packages=['numpy','scipy','sympy','matplotlib','ipython']
(ROOT/'requirements.txt').write_text('\n'.join(packages)+'\n')
(ROOT/'environment.json').write_text(json.dumps(dict(python=platform.python_version(),packages={p:version(p) for p in packages}),indent=2)+'\n')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
provenance=json.loads((ROOT/'provenance.json').read_text())
preserved={v['path']:sha(ROOT/v['path'])==v['sha256'] for v in provenance}
assert all(preserved.values())
payload=sorted(p for p in ROOT.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='manifest.json')
manifest=dict(study='IHD-WEB-029',ancestor_preservation=preserved,
    notebook_code_cells_executed=sum(c['cell_type']=='code' for c in cells),
    files=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in payload])
(ROOT/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
archive=ROOT.parent/'IHD-WEB-029_Research_Package.zip'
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
