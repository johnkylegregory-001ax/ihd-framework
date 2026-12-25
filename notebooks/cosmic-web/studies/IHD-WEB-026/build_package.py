"""Execute the WEB026 notebook, record versions and validate the research archive."""
from pathlib import Path
import os,json,hashlib,zipfile,platform
from importlib.metadata import version
from IPython.core.interactiveshell import InteractiveShell
from IPython.utils.capture import capture_output

ROOT=Path(__file__).resolve().parent
os.chdir(ROOT);shell=InteractiveShell.instance();cells=[]
def md(source):
    cells.append({'cell_type':'markdown','metadata':{},'source':source.splitlines(keepends=True)})
def code(source):
    with capture_output() as cap:result=shell.run_cell(source,store_history=True)
    if result.error_before_exec or result.error_in_exec:raise RuntimeError(result.error_before_exec or result.error_in_exec)
    outputs=[]
    if cap.stdout:outputs.append({'output_type':'stream','name':'stdout','text':cap.stdout.splitlines(keepends=True)})
    if cap.stderr:outputs.append({'output_type':'stream','name':'stderr','text':cap.stderr.splitlines(keepends=True)})
    for out in cap.outputs:outputs.append({'output_type':'display_data','metadata':out.metadata,'data':out.data})
    cells.append({'cell_type':'code','metadata':{},'source':source.splitlines(keepends=True),
                  'execution_count':shell.execution_count-1,'outputs':outputs})

md('# IHD-WEB-026 — Coarse physical state and source test\n\n'
   'A maximum-entropy initial Gaussian candidate, its dynamical squeezing, reduced state and retarded response. '
   'The entropy postulate and finite mode/energy inputs are explicit assumptions. '
   'This does not claim selection of the actual cosmological state or source. Extract the full package before rerunning.')
code('import json\nfrom IPython.display import display, Image\n'
     'import physical_state as study\nresults=study.run()')
md('## Initial state and energy prescription\n\n'
   r'$\varrho_i=\exp(-\beta_i H_i)/\mathcal Z_i$, with '
   r'$\mu_j=\coth(\beta_i E_j/2)/2$. '
   'The energy equation determines beta after fixing the actual mode list and measure. '
   'The test energy is twice the finite vacuum minimum, not an abundance calibration.')
code('print(json.dumps(results["diagnostic_normalization"],indent=2))\n'
     'print(json.dumps(results["fock_checks"],indent=2))\n'
     'print(json.dumps(results["symbolic_checks"],indent=2))')
md('## The evolving state\n\n'
   r'$\Sigma(t)=S(t,t_i)\Sigma_iS(t,t_i)^T$. '
   'A state thermal at initialization is generally squeezed later. Its instantaneous action weights change '
   'while its closed-system symplectic weights and entropy remain invariant. It is never reset to Gibbs.')
code('print(json.dumps(results["native_evolution"],indent=2))\n'
     'display(Image(filename="01_dynamical_state.png"))')
md('## Full matrix covariance correction\n\n'
   r'$\mathsf N$ is Hermitian and $\mathsf M$ is complex symmetric. '
   'The single-mode diagonal formulas are a restricted reduction. '
   'This check uses noncommuting mode weights and mixing, including nonzero initial pair covariance, '
   'and compares the full Bogoliubov formulas with independent real canonical propagation. '
   'It also checks basis invariance of the metric stress. '
   r'$Q_j$ denotes a field coordinate, $\varrho_i$ the density operator, and $\mathcal Z_i$ the scalar partition function.')
code('import matrix_form_check\n'
     'matrix_results=matrix_form_check.run()\n'
     'print(json.dumps(matrix_results,indent=2))')
md('## Reduced state and quantum noise\n\n'
   'Partial tracing retains the full initial cross-covariance terms. The separately tested channel inequality '
   'applies to a product preparation with a fixed unresolved state, not to arbitrary correlated inputs. '
   'The expansion probe is inherited unchanged from WEB-025 and remains external.')
code('print(json.dumps(results["coupled_probe_evolution"],indent=2))\n'
     'print(json.dumps(results["reduced_channel_check"],indent=2))')
md('## Retarded metric response\n\n'
   'The initial preparation is fixed. The covariance tangent solution is compared with an independently '
   'integrated retarded kernel and central finite perturbations of the inherited expansion stiffness. '
   'This does not close the full native finite-k action.')
code('print(json.dumps(results["retarded_metric_state_response"],indent=2))\n'
     'print(json.dumps(results["source_test"]["thermal_slow_channel"],indent=2))')
md('## Source test and decoherence\n\n'
   'WEB-022’s conditional pressure and required-power gates remain active. The actual evolved finite state '
   'also fails the adopted source match. A valid density operator alone does not establish a valid '
   'cosmological source. Multiplying all quantum covariance by a survival fraction is not a general dephasing map.')
code('print(json.dumps(results["source_test"]["today"],indent=2))\n'
     'print(json.dumps(results["source_test"]["decoherence_scaling_counterexample"],indent=2))\n'
     'display(Image(filename="02_passive_state_source_test.png"))\n'
     'print(results["conclusion"])')

for i,cell in enumerate(cells):cell['id']=f'web026-{i:02d}'
notebook={'cells':cells,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},
    'language_info':{'name':'python','version':platform.python_version()},
    'execution_method':'Executed with IPython InteractiveShell; actual stream and rich image output captured.'},
    'nbformat':4,'nbformat_minor':5}
(ROOT/'IHD-WEB-026_Executed.ipynb').write_text(json.dumps(notebook,indent=1)+'\n')
packages=['numpy','scipy','sympy','matplotlib','ipython']
(ROOT/'requirements.txt').write_text('\n'.join(packages)+'\n')
(ROOT/'environment.json').write_text(json.dumps({'python':platform.python_version(),
    'packages':{p:version(p) for p in packages}},indent=2)+'\n')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
provenance=json.loads((ROOT/'provenance.json').read_text())
preserved={p['path']:sha(ROOT/p['path'])==p['sha256'] for p in provenance}
assert all(preserved.values()),preserved
payload=[p for p in ROOT.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='manifest.json']
manifest={'study':'IHD-WEB-026','ancestor_preservation':preserved,
  'notebook_code_cells_executed':sum(c['cell_type']=='code' for c in cells),
  'files':[{'path':str(p.relative_to(ROOT)),'sha256':sha(p),'bytes':p.stat().st_size} for p in sorted(payload)]}
(ROOT/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
archive=ROOT.parent/'IHD-WEB-026_Research_Package.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(payload)+[ROOT/'manifest.json']:z.write(p,arcname=str(Path(ROOT.name)/p.relative_to(ROOT)))
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    for item in manifest['files']:
        assert hashlib.sha256(z.read(ROOT.name+'/'+item['path'])).hexdigest()==item['sha256']
assert not any(o['output_type']=='error' for c in cells for o in c.get('outputs',[]))
print(json.dumps({'archive':str(archive),'bytes':archive.stat().st_size,'sha256':sha(archive),
      'code_cells_executed':manifest['notebook_code_cells_executed'],
      'images_embedded':sum('image/png' in o.get('data',{}) for c in cells for o in c.get('outputs',[])),
      'ancestor_preservation':preserved},indent=2))
