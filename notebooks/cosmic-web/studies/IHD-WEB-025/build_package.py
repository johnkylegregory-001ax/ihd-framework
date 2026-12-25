"""Execute the WEB025 notebook and assemble a reproducible research package."""
from pathlib import Path
import os, json, hashlib, zipfile, platform
from importlib.metadata import version
from IPython.core.interactiveshell import InteractiveShell
from IPython.utils.capture import capture_output

ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
shell=InteractiveShell.instance();cells=[]
def md(source):
    cells.append({'cell_type':'markdown','metadata':{},'source':source.splitlines(keepends=True)})
def code(source):
    with capture_output() as cap:result=shell.run_cell(source,store_history=True)
    if result.error_before_exec or result.error_in_exec:
        raise RuntimeError(result.error_before_exec or result.error_in_exec)
    outputs=[]
    if cap.stdout:outputs.append({'output_type':'stream','name':'stdout','text':cap.stdout.splitlines(keepends=True)})
    if cap.stderr:outputs.append({'output_type':'stream','name':'stderr','text':cap.stderr.splitlines(keepends=True)})
    for out in cap.outputs:outputs.append({'output_type':'display_data','metadata':out.metadata,'data':out.data})
    cells.append({'cell_type':'code','metadata':{},'source':source.splitlines(keepends=True),
                  'execution_count':shell.execution_count-1,'outputs':outputs})

md('# IHD-WEB-025 — Covariance transport and moving accessibility\n\n'
   'Executed conditional derivation and numerical checks. Read the companion report for '
   'the action, measure, source assumptions and limitations. Extract the full archive before rerunning. '
   'The native calibration is unchanged; Rev16.3 is pending.')
code('import json\nfrom IPython.display import display, Image\n'
     'import covariance_transport as study\nresults=study.run()')
md('## Covariance closure and ancestry\n\n'
   r'$\dot{\mathsf N}=-i[h,\mathsf N]+\lambda\mathsf M^\dagger+\mathsf M\lambda^\dagger$. '
   'The pair covariance is evolved as well. This uses the MEM conditional action without an a³ kinetic factor. '
   'The independent real canonical representation checks the complex evolution.')
code('print(json.dumps(results["symbolic_checks"],indent=2))\n'
     'print(json.dumps(results["background_preflight"],indent=2))\n'
     'print("Inherited stress comparison error:", results["inherited_metric_stress_error"])')
md('## Current, interaction energy and metric exchange\n\n'
   r'$J^E_{i\leftarrow j}=F_{ij}(C_{ij}-C_{ji})/2$ under the stated equal interaction-energy allocation. '
   'The externally prescribed expansion vertex is a consistency probe, not a native source generator. '
   'The comparison includes finite-difference energy and stress budgets, symplectic preservation and uncertainty.')
code('print(json.dumps(results["matrix_diagnostic"],indent=2))\n'
     'display(Image(filename="03_conditional_expansion_current.png"))')
md('## Running accessibility window\n\n'
   r'$u=x-s(N)$ implies $\mathcal J_u=\mathcal J_x-s^\prime\mathcal U$. '
   'A moving coordinate carries a flux even when transfer between fixed modes is zero. '
   'The turn is in the comoving/internal mode label, not a reversal of cosmic expansion.')
code('print(json.dumps(results["today_gate"],indent=2))\n'
     'print(json.dumps(results["gate_turning_point"],indent=2))\n'
     'display(Image(filename="01_accessibility_gate_motion.png"))')
md('## Evolving the weighted energy share\n\n'
   'The finite internal-label support has width 3, not the full native L. No physical mode-density '
   'normalization is inferred. Both diagonal state controls have zero inter-mode current. '
   'Their initial total and accessible action/energy agree, but their derivatives differ.')
code('print(json.dumps(results["diagonal_diagnostic"],indent=2))\n'
     'display(Image(filename="02_energy_share_budget.png"))')
md('## Decoherence and disposition\n\n'
   'The independent number-dephasing calculation is checked against a finite Fock density matrix. '
   'It is not identified with the retained IHD history partition. A physical state-selection '
   'and interaction law, mode measure and full spatial stress remain required before an abundance or lensing prediction.')
code('print(json.dumps(results["dephasing"],indent=2))\n'
     'print(json.dumps(results["archived_decoherence"],indent=2))\n'
     'print(results["conclusion"])')

for i,cell in enumerate(cells):cell['id']=f'web025-{i:02d}'
notebook={'cells':cells,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},
    'language_info':{'name':'python','version':platform.python_version()},
    'execution_method':'Executed with IPython InteractiveShell; actual stream and rich image outputs captured.'},
    'nbformat':4,'nbformat_minor':5}
(ROOT/'IHD-WEB-025_Executed.ipynb').write_text(json.dumps(notebook,indent=1)+'\n')
packages=['numpy','scipy','sympy','matplotlib','ipython']
(ROOT/'requirements.txt').write_text('\n'.join(packages)+'\n')
(ROOT/'environment.json').write_text(json.dumps({'python':platform.python_version(),
    'packages':{p:version(p) for p in packages}},indent=2)+'\n')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
provenance=json.loads((ROOT/'vendor_provenance.json').read_text())
preserved={p['filename']:sha(ROOT/'vendor'/p['filename'])==p['sha256'] for p in provenance['modules']}
inputs={p['filename']:sha(ROOT/'inputs'/p['filename'])==p['sha256'] for p in provenance['inputs']}
assert all(preserved.values()) and all(inputs.values())
payload=[p for p in ROOT.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='manifest.json']
manifest={'study':'IHD-WEB-025','date':'2026-12-11','vendor_preservation':preserved,'input_preservation':inputs,
  'notebook_code_cells_executed':sum(c['cell_type']=='code' for c in cells),
  'files':[{'path':str(p.relative_to(ROOT)),'sha256':sha(p),'bytes':p.stat().st_size} for p in sorted(payload)]}
(ROOT/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
archive=ROOT.parent/'IHD-WEB-025_Research_Package.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(payload)+[ROOT/'manifest.json']:z.write(p,arcname=str(Path(ROOT.name)/p.relative_to(ROOT)))
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    for item in manifest['files']:
        assert hashlib.sha256(z.read(ROOT.name+'/'+item['path'])).hexdigest()==item['sha256']
assert all(not any(o['output_type']=='error' for o in c.get('outputs',[])) for c in cells)
print(json.dumps({'archive':str(archive),'bytes':archive.stat().st_size,'sha256':sha(archive),
      'code_cells_executed':manifest['notebook_code_cells_executed'],
      'images_embedded':sum('image/png' in o.get('data',{}) for c in cells for o in c.get('outputs',[])),
      'vendor_preservation':preserved,'input_preservation':inputs},indent=2))
