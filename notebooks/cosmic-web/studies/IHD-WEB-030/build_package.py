"""Execute the WEB030 notebook, retain actual outputs, and package verified inputs."""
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


md('# IHD-WEB-030 — Compression at fixed expansion\n\n'
   'A complete response matrix isolates the independent compression channel. '
   'The background and expansion kernel do not select its physical coefficient. '
   'Extract the entire package before rerunning; no network access is needed.')
code('import json\nfrom IPython.display import display, Image\n'
     'import compression_projection as study\nresults=study.run()\n'
     'print(results["conclusion"])')
md('## Response projection and source-path convention\n\n'
   r'For the declared linear sources, $R_{vJ}=T^TRT$ and '
   r'$2V\mathcal A=(1,1)R(1,1)^T$. '
   'Metric contacts, measure, reference and first-variation path terms must be included. '
   'For a two-time kernel use the source transformation at each endpoint.')
code('print(json.dumps(results["symbolic_checks"],indent=2))\n'
     'print(json.dumps(results["projection_checks"],indent=2))')
md('## Same expansion history, different compression\n\n'
   r'Adding $f(\tau)(X-1)^2/2$ changes the response while leaving the background intact. '
   'The examples are unselected controls, not fitted physical coefficients.')
code('print(json.dumps(results["response_family"],indent=2))\n'
     'print(json.dumps(results["metric_check"],indent=2))\n'
     'display(Image(filename="01_compression_identifiability.png"))')
md('## Null projection of the supplied stationary reference\n\n'
   'The inherited kernel contains no independent compression channel. '
   'This does not select physical C2: its canonical source did not match the coarse background. '
   'The small imaginary frequency is a numerical retarded regulator, not a damping fit.')
code('display(Image(filename="02_projected_native_response.png"))\n'
     'print(results["disposition"])')

for i,c in enumerate(cells):c['id']=f'web030-{i:02d}'
notebook=dict(cells=cells,metadata={'kernelspec':dict(display_name='Python 3',language='python',name='python3'),
    'language_info':dict(name='python',version=platform.python_version()),
    'execution_method':'IPython InteractiveShell with captured actual stream and image outputs.'},nbformat=4,nbformat_minor=5)
(ROOT/'IHD-WEB-030_Executed.ipynb').write_text(json.dumps(notebook,indent=1)+'\n')
packages=['numpy','scipy','sympy','matplotlib','ipython']
(ROOT/'requirements.txt').write_text('\n'.join(packages)+'\n')
(ROOT/'environment.json').write_text(json.dumps(dict(python=platform.python_version(),packages={p:version(p) for p in packages}),indent=2)+'\n')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
provenance=json.loads((ROOT/'provenance.json').read_text())
preserved={v['path']:sha(ROOT/v['path'])==v['sha256'] for v in provenance}
assert all(preserved.values())
payload=sorted(p for p in ROOT.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='manifest.json')
manifest=dict(study='IHD-WEB-030',ancestor_preservation=preserved,
    notebook_code_cells_executed=sum(c['cell_type']=='code' for c in cells),
    files=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in payload])
(ROOT/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
archive=ROOT.parent/'IHD-WEB-030_Research_Package.zip'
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
