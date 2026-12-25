"""Execute the WEB024 notebook and assemble a self-contained research package."""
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

md('# IHD-WEB-024 — Accessibility and density fractions\n\n'
   'A finite test of whether native counts determine a two-thirds / one-third density split. '
   'The recovered source is the unprojected NETP; its spectral representation and later metric '
   'dressing are kept distinct. Read the companion derivation for assumptions and limitations. '
   'Extract the full archive before rerunning this notebook.')
code('import json\nfrom IPython.display import display, Image\n'
     'import accessibility_fraction_test as study\nresults=study.run()')
md('## Count, covariance, energy and gravitational density\n\n'
   r'$r_E=f_N+\operatorname{Cov}_N(E_A,\Pi)/\langle E_A\rangle_N$. '
   'The geometric width is not itself the covariance-weighted share. '
   'The inherited running-scale background is checked before computing the new controls.')
code('print(json.dumps(results["background_preflight"],indent=2))\n'
     'print(json.dumps(results["symbolic_checks"],indent=2))\n'
     'print(json.dumps(results["necessary_variance_contrast_bounds"],indent=2))')
md('## Same total energy, different positive spectral profiles\n\n'
   'Every profile has unit NETP and a stationary internal energy profile. '
   'These are explicit non-uniqueness controls, not a selected physical PSD. '
   'Their pressure and complete native dynamics have not been established.')
code('display(Image(filename="01_energy_partition_nonuniqueness.png"))\n'
     'print(json.dumps(results["NETP_profiles"],indent=2))')
md('## Stronger counterexample and the moving boundary\n\n'
   'Two states also share total variance and accessible variance while retaining different '
   'accessible energies. The current equation includes motion of the accessibility boundary.')
code('print(json.dumps(results["fixed_moments_counterexample"],indent=2))\n'
     'print("Maximum moving-boundary derivative relative error:",\n'
     '      max(r["relative_error"] for r in results["moving_gate_checks"]))')
md('## Test the floor complement\n\n'
   'The complement is a bookkeeping hypothesis. Its density and separately conserved pressure '
   'fail the cold-component test. The calibrated matter fraction is not an independent output '
   'of the microscopic count.')
code('display(Image(filename="02_complement_and_cosmic_fractions.png"))\n'
     'print(json.dumps(results["naive_complement_tests"],indent=2))\n'
     'print(json.dumps(results["calibration_ancestry_controls"],indent=2))')
md('## Preserve decoherence and continue with the state law\n\n'
   'The archived decoherence-rate example is only a history/partition control. '
   'The next target is the energy-accessibility covariance and boundary-current difference, '
   'followed by the metric stress from the same native action. Rev16.3 remains pending.')
code('print(json.dumps(results["decoherence_partition"],indent=2))\n'
     'print(results["verdict"])')
for i,cell in enumerate(cells):cell['id']=f'web024-{i:02d}'
notebook={'cells':cells,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},
    'language_info':{'name':'python','version':platform.python_version()},
    'execution_method':'Executed with IPython InteractiveShell; actual stream and rich image outputs captured.'},
    'nbformat':4,'nbformat_minor':5}
(ROOT/'IHD-WEB-024_Executed.ipynb').write_text(json.dumps(notebook,indent=1)+'\n')
packages=['numpy','scipy','sympy','matplotlib','ipython']
(ROOT/'requirements.txt').write_text('\n'.join(packages)+'\n')
(ROOT/'environment.json').write_text(json.dumps({'python':platform.python_version(),
    'packages':{p:version(p) for p in packages}},indent=2)+'\n')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
provenance=json.loads((ROOT/'vendor_provenance.json').read_text())
preserved={p['filename']:sha(ROOT/'vendor'/p['filename'])==p['sha256'] for p in provenance['modules']}
assert all(preserved.values()),preserved
payload=[p for p in ROOT.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='manifest.json']
manifest={'study':'IHD-WEB-024','date':'2026-12-11','vendor_preservation':preserved,
  'notebook_code_cells_executed':sum(c['cell_type']=='code' for c in cells),
  'files':[{'path':str(p.relative_to(ROOT)),'sha256':sha(p),'bytes':p.stat().st_size} for p in sorted(payload)]}
(ROOT/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
archive=ROOT.parent/'IHD-WEB-024_Research_Package.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(payload)+[ROOT/'manifest.json']:z.write(p,arcname=str(Path(ROOT.name)/p.relative_to(ROOT)))
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    for item in manifest['files']:
        assert hashlib.sha256(z.read(ROOT.name+'/'+item['path'])).hexdigest()==item['sha256']
print(json.dumps({'archive':str(archive),'bytes':archive.stat().st_size,'sha256':sha(archive),
      'code_cells_executed':manifest['notebook_code_cells_executed'],'vendor_preservation':preserved},indent=2))
