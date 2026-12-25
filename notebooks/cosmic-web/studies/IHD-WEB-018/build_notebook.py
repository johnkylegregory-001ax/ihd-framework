"""Execute the notebook cells through IPython and package the finite study."""
from pathlib import Path
import os, json, hashlib, zipfile
from IPython.core.interactiveshell import InteractiveShell
from IPython.utils.capture import capture_output

root=Path(__file__).resolve().parent
os.chdir(root)
shell=InteractiveShell.instance()
def executed_cell(source):
    with capture_output() as cap:
        result=shell.run_cell(source,store_history=True)
    if result.error_before_exec or result.error_in_exec:
        raise RuntimeError(cap.stdout+cap.stderr)
    outputs=[]
    if cap.stdout: outputs.append({'output_type':'stream','name':'stdout','text':cap.stdout})
    if cap.stderr: outputs.append({'output_type':'stream','name':'stderr','text':cap.stderr})
    for obj in cap.outputs:
        outputs.append({'output_type':'display_data','data':obj.data,'metadata':obj.metadata})
    return {'cell_type':'code','metadata':{},'source':source,'execution_count':result.execution_count,'outputs':outputs}

source=(root/'weighted_metric.py').read_text().replace('ROOT=Path(__file__).resolve().parent','ROOT=Path.cwd()')
cells=[{'cell_type':'markdown','metadata':{},'source':(root/'IHD-WEB-018_Weighted_Covariance_and_Metric.md').read_text()},
       {'cell_type':'markdown','metadata':{},'source':'## Executed verification\n\nThese cells were executed through IPython. Run from this notebook’s directory; dependencies: numpy, scipy, sympy, matplotlib, IPython. Numerical examples are synthetic and use ℏ=1.'},
       executed_cell(source),
       executed_cell("from IPython.display import display, Image\ndisplay(Image(filename='01_weights_and_metric_vertex.png'))")]
nb={'nbformat':4,'nbformat_minor':4,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},'language_info':{'name':'python','version':'3'},'execution_method':'IPython InteractiveShell, captured real cell outputs'},'cells':cells}
(root/'IHD-WEB-018.ipynb').write_text(json.dumps(nb,indent=1)+'\n')
assert all(c.get('execution_count') is not None for c in cells if c['cell_type']=='code')
assert any(o.get('data',{}).get('image/png') for c in cells for o in c.get('outputs',[]))
sources=[]
for relative in ['IHD-WEB-017/IHD-WEB-017_Coarse_Grained_Closure.md','IHD-WEB-012/IHD-WEB-012_Derivation.md','IHD-WEB-013/IHD-WEB-013_Derivation.md','IHD-WEB-015/IHD-WEB-015_Metric_Mixing.md','IHD-WEB-014/IHD-WEB-014_Spatial_Map.md']:
    p=root.parent/relative
    sources.append({'source':relative,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
(root/'source_provenance.json').write_text(json.dumps({'local_sources':sources,'native_quadratic_source':{'library_file_id':'libfile_74bb7f46b7788191abdad40a84532b9d','pages':[6,7,8],'read_in_preceding_turn':True},'external_primary_sources':['https://doi.org/10.1103/PhysRev.166.1272','https://arxiv.org/abs/2403.16806','https://arxiv.org/abs/1012.3144']},indent=2)+'\n')
manifest={p.name:{'size':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in sorted(root.iterdir()) if p.is_file() and p.name!='manifest.json'}
(root/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
with zipfile.ZipFile(root.parent/'IHD-WEB-018.zip','w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(root.iterdir()):
        if p.is_file(): z.write(p,arcname=f'IHD-WEB-018/{p.name}')
with zipfile.ZipFile(root.parent/'IHD-WEB-018.zip') as z:
    assert z.testzip() is None
print(json.dumps({'notebook_cells_executed':2,'checks':json.loads((root/'results.json').read_text())['passed'],'bundle_files':len(list(root.iterdir()))}))
