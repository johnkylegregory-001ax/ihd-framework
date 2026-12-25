"""Execute the WEB023 notebook and package the existing reproducible inputs."""
from pathlib import Path
import os, json, hashlib, zipfile, platform
from importlib.metadata import version
from IPython.core.interactiveshell import InteractiveShell
from IPython.utils.capture import capture_output

ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
shell=InteractiveShell.instance()
cells=[]

def md(source):
    cells.append({'cell_type':'markdown','metadata':{},'source':source.splitlines(keepends=True)})

def code(source):
    with capture_output() as cap:
        result=shell.run_cell(source,store_history=True)
    if result.error_before_exec or result.error_in_exec:
        raise RuntimeError(result.error_before_exec or result.error_in_exec)
    outputs=[]
    if cap.stdout:outputs.append({'output_type':'stream','name':'stdout','text':cap.stdout.splitlines(keepends=True)})
    if cap.stderr:outputs.append({'output_type':'stream','name':'stderr','text':cap.stderr.splitlines(keepends=True)})
    for out in cap.outputs:
        outputs.append({'output_type':'display_data','metadata':out.metadata,'data':out.data})
    cells.append({'cell_type':'code','metadata':{},'source':source.splitlines(keepends=True),
                  'execution_count':shell.execution_count-1,'outputs':outputs})

md('# IHD-WEB-023 — Physical mode measure and interaction stress\n\n'
   'A finite expanding local-field diagnostic using the recovered IHD background and SPR003 model. '
   'Read the companion derivation for the native-matching limitations. The calculation uses no abundance fit. '
   'Extract the full package before rerunning this notebook.')
code('import json\nfrom pathlib import Path\nfrom IPython.display import display, Image\n'
     'import mode_measure_and_stress as study\nresults=study.run()')
md('## The transformation and metric stress\n\n'
   r'$Q=a^{3/2}\varphi$, $P=\dot Q-3HQ/2$. The generating Hamiltonian includes a Hubble mixing term. '
   'The action is varied before assigning gravitational density and pressure. '
   'The following checks include a separate off-shell finite action variation.')
code('print(json.dumps(results["symbolic_checks"],indent=2))\n'
     'print(json.dumps(results["independent_action_variation"],indent=2))')
md('## Closed total energy balance does not guarantee a background match\n\n'
   'The interaction energy is retained. The finite state includes the spatial zero mode. '
   'Its pressure and density history fail to match the adopted IHD homogeneous target.')
code('print(json.dumps(results["evolution_checks"],indent=2))\n'
     'display(Image(filename="01_expanding_stress_test.png"))')
md('## A covariance target independent of amplitude\n\n'
   r'For constant positive local coefficients, $1+w=2\eta_K+2\eta_G/3$. '
   'This constrains the kinetic and gradient shares of the homogeneous source, not the dark-matter fraction. '
   'The support bound uses the inherited scaled diagnostic coefficients.')
code('print(json.dumps(results["pressure_gate"],indent=2))\n'
     'display(Image(filename="02_covariance_pressure_gate.png"))')
md('## Physical windows exchange modes\n\n'
   'A constant density inside a fixed physical momentum window need not have vacuum pressure. '
   'This control uses a collisionless massless distribution, not a scalar-vacuum prescription.')
code('print(json.dumps(results["moving_window_control"],indent=2))')
md('## Continue with the native source dictionary\n\n'
   'Use the inherited IHD weighted covariance, energy prescription and metric dependence to test '
   'the same density/pressure/conservation requirements. The spatial measure must be identified '
   'without double counting. Decoherence fraction is retained as a separate obligation. '
   'Rev16.3 remains pending; shear remains paused.')
for i,cell in enumerate(cells):cell['id']=f'web023-{i:02d}'
notebook={'cells':cells,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},
    'language_info':{'name':'python','version':platform.python_version()},
    'execution_method':'Executed with IPython InteractiveShell; actual stream and image outputs captured.'},
    'nbformat':4,'nbformat_minor':5}
(ROOT/'IHD-WEB-023_Executed.ipynb').write_text(json.dumps(notebook,indent=1)+'\n')
packages=['numpy','scipy','sympy','matplotlib','ipython']
(ROOT/'requirements.txt').write_text('\n'.join(packages)+'\n')
(ROOT/'environment.json').write_text(json.dumps({'python':platform.python_version(),
    'packages':{p:version(p) for p in packages}},indent=2)+'\n')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
provenance=json.loads((ROOT/'vendor_provenance.json').read_text())
preserved={p['filename']:sha(ROOT/'vendor'/p['filename'])==p['sha256'] for p in provenance['modules']}
assert all(preserved.values()),preserved
payload=[p for p in ROOT.rglob('*') if p.is_file() and '__pycache__' not in p.parts
         and p.name!='manifest.json']
manifest={'study':'IHD-WEB-023','date':'2026-12-11','vendor_preservation':preserved,
  'notebook_code_cells_executed':sum(c['cell_type']=='code' for c in cells),
  'files':[{'path':str(p.relative_to(ROOT)),'sha256':sha(p),'bytes':p.stat().st_size} for p in sorted(payload)]}
(ROOT/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
archive=ROOT.parent/'IHD-WEB-023_Research_Package.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(payload)+[ROOT/'manifest.json']:z.write(p,arcname=str(Path(ROOT.name)/p.relative_to(ROOT)))
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    for item in manifest['files']:
        assert hashlib.sha256(z.read(ROOT.name+'/'+item['path'])).hexdigest()==item['sha256']
assert all(c.get('execution_count',1) is not None for c in cells)
print(json.dumps({'archive':str(archive),'bytes':archive.stat().st_size,
      'sha256':sha(archive),'code_cells_executed':manifest['notebook_code_cells_executed'],
      'vendor_preservation':preserved},indent=2))
