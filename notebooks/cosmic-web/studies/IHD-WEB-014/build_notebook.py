"""Build a self-contained executed notebook and reproducibility bundle."""
from pathlib import Path
import base64, contextlib, hashlib, io, json, zipfile

root=Path(__file__).resolve().parent
source=(root/'spatial_map.py').read_text()
stream=io.StringIO()
with contextlib.redirect_stdout(stream):
    exec(compile(source,str(root/'spatial_map.py'),'exec'),{'__name__':'__main__','__file__':str(root/'spatial_map.py')})
results=json.loads((root/'results.json').read_text())
cells=[{'cell_type':'markdown','metadata':{},'source':[
 '# IHD-WEB-014 — Recovering the spatial map\n',
 'Revision 9.1 supplies an energy-coordinate map. Its photon wavelength interpretation is distinct from the collective gravitational response length.\n\n',
 '**Scope:** conditional physical mode measure, a proposed local gradient extension with free coefficient Y, and the absence of linear mismatch stress at the exactly matched background. No IHD density normalization or lensing fit. See the accompanying derivation for sources, assumptions, and units.\n']},
 {'cell_type':'code','execution_count':1,'metadata':{},'source':source.splitlines(keepends=True),
 'outputs':[{'output_type':'stream','name':'stdout','text':stream.getvalue().splitlines(keepends=True)}]}]
for filename in ['01_recovered_spatial_map.png','02_collective_spatial_response.png']:
    cells.append({'cell_type':'code','execution_count':len(cells),'metadata':{},
      'source':[f'from IPython.display import Image, display\ndisplay(Image(filename=str(OUT / "{filename}")))'],
      'outputs':[{'output_type':'display_data','metadata':{},'data':{
         'image/png':base64.b64encode((root/filename).read_bytes()).decode(),
         'text/plain':[filename]}}]})
nb={'cells':cells,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},
 'language_info':{'name':'python','version':'3'}},'nbformat':4,'nbformat_minor':5}
for i,cell in enumerate(nb['cells']):cell['id']=f'web014-{i}'
(root/'IHD-WEB-014.ipynb').write_text(json.dumps(nb,indent=1)+'\n')
manifest={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(root.iterdir()) if p.is_file() and p.name!='manifest.json'}
(root/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
bundle=root.parent/'IHD-WEB-014.zip'
with zipfile.ZipFile(bundle,'w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(root.iterdir()):
        if p.is_file():z.write(p,arcname='IHD-WEB-014/'+p.name)
with zipfile.ZipFile(bundle) as z:assert z.testzip() is None
print(f"Built notebook and bundle; {results['checks_passed']} analysis checks passed.")
