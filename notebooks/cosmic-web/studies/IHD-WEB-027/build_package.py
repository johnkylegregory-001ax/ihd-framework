"""Execute the WEB027 notebook and assemble the verified research package."""
from pathlib import Path
import os, json, hashlib, zipfile, platform
from importlib.metadata import version
from IPython.core.interactiveshell import InteractiveShell
from IPython.utils.capture import capture_output

ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
shell=InteractiveShell.instance()
cells=[]

def md(text):
    cells.append(dict(cell_type='markdown',metadata={},source=text.splitlines(keepends=True)))

def code(text):
    with capture_output() as cap:
        result=shell.run_cell(text,store_history=True)
    if result.error_before_exec or result.error_in_exec:
        raise RuntimeError(result.error_before_exec or result.error_in_exec)
    outputs=[]
    if cap.stdout: outputs.append(dict(output_type='stream',name='stdout',text=cap.stdout.splitlines(keepends=True)))
    if cap.stderr: outputs.append(dict(output_type='stream',name='stderr',text=cap.stderr.splitlines(keepends=True)))
    for out in cap.outputs:
        outputs.append(dict(output_type='display_data',metadata=out.metadata,data=out.data))
    cells.append(dict(cell_type='code',metadata={},source=text.splitlines(keepends=True),
                      execution_count=shell.execution_count-1,outputs=outputs))

md('# IHD-WEB-027 — Coarse action and metric response\n\n'
   'Construct and test one covariant macroscopic action reproducing the retained IHD background. '
   'The independent scalar-response coefficient remains a matching target. '
   'Extract the entire package before rerunning this notebook.')
code('import json\nfrom IPython.display import display, Image\n'
     'import coarse_action as study\nresults=study.run()')
md('## The background determines two action coefficients\n\n'
   r'$P_I=-\mathcal V(\tau)+\mathcal K(\tau)X+\mathcal C_2(\tau)(X-1)^2/2$, '
   r'$X=-g^{\mu\nu}\partial_\mu\tau\partial_\nu\tau$. '
   r'At $X=1$, $\rho=\mathcal V+\mathcal K$, $p=-\mathcal V+\mathcal K$. '
   'The following values are derived from the unchanged active-theory background.')
code('print(json.dumps(results["today"],indent=2))\n'
     'print(json.dumps(results["background_checks"],indent=2))\n'
     'display(Image(filename="01_coarse_background_action.png"))')
md('## Metric variation, clock conservation and linear source\n\n'
   'Check symbolic lapse and scale variations, the clock equation, and the principal quadratic action. '
   'Independently perturb the full determinant action and the exact mixed stress tensor.')
code('print(json.dumps(results["symbolic_checks"],indent=2))\n'
     'print(json.dumps(results["independent_metric_variation"],indent=2))\n'
     'print(json.dumps(results["independent_linear_stress"],indent=2))')
md('## Identical background, different propagation\n\n'
   r'$c_s^2=\mathcal K/(\mathcal K+2\mathcal C_2)$. '
   'The sampled coefficients demonstrate nonuniqueness; they are not fitted IHD parameters. '
   'The background derivative dp/drho is not the rest-frame sound speed. '
   'The graph concerns the scalar principal part, not a solved growth or lensing signal.')
code('print(json.dumps(results["response_family"],indent=2))\n'
     'print(json.dumps(results["unstable_controls"],indent=2))\n'
     'display(Image(filename="02_background_response_freedom.png"))')
md('## Matching target\n\n'
   'Match the density and pressure vertices of this action to the full covariance/contact response '
   'using a common clock, constraints and energy reference. Keep a retarded kernel when a local '
   'coefficient is inadequate. No microscopic explanation is required for this coarse task.')
code('print(results["conclusion"])')

for i,cell in enumerate(cells): cell['id']=f'web027-{i:02d}'
notebook=dict(cells=cells,metadata={
    'kernelspec':dict(display_name='Python 3',language='python',name='python3'),
    'language_info':dict(name='python',version=platform.python_version()),
    'execution_method':'IPython InteractiveShell; actual streams and image outputs captured.'},
    nbformat=4,nbformat_minor=5)
(ROOT/'IHD-WEB-027_Executed.ipynb').write_text(json.dumps(notebook,indent=1)+'\n')
packages=['numpy','scipy','sympy','matplotlib','ipython']
(ROOT/'requirements.txt').write_text('\n'.join(packages)+'\n')
(ROOT/'environment.json').write_text(json.dumps(dict(python=platform.python_version(),
    packages={name:version(name) for name in packages}),indent=2)+'\n')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
provenance=json.loads((ROOT/'provenance.json').read_text())
preserved={item['path']:sha(ROOT/item['path'])==item['sha256'] for item in provenance}
assert all(preserved.values())
payload=sorted(p for p in ROOT.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='manifest.json')
manifest=dict(study='IHD-WEB-027',ancestor_preservation=preserved,
              notebook_code_cells_executed=sum(c['cell_type']=='code' for c in cells),
              files=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in payload])
(ROOT/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
archive=ROOT.parent/'IHD-WEB-027_Research_Package.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
    for p in payload+[ROOT/'manifest.json']:
        z.write(p,arcname=str(Path(ROOT.name)/p.relative_to(ROOT)))
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    for item in manifest['files']:
        assert hashlib.sha256(z.read(ROOT.name+'/'+item['path'])).hexdigest()==item['sha256']
assert not any(o['output_type']=='error' for c in cells for o in c.get('outputs',[]))
print(json.dumps(dict(archive=str(archive),bytes=archive.stat().st_size,sha256=sha(archive),
    executed_code_cells=manifest['notebook_code_cells_executed'],
    embedded_images=sum('image/png' in o.get('data',{}) for c in cells for o in c.get('outputs',[])),
    ancestor_preservation=preserved),indent=2))
