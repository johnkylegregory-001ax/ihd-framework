"""Build a self-contained executed notebook and reproducibility bundle."""
from pathlib import Path
import base64, contextlib, hashlib, io, json, zipfile

root=Path(__file__).resolve().parent
source=(root/'state_closure_audit.py').read_text()
stream=io.StringIO()
with contextlib.redirect_stdout(stream):
    exec(compile(source,str(root/'state_closure_audit.py'),'exec'),{'__name__':'__main__','__file__':str(root/'state_closure_audit.py')})
results=json.loads((root/'results.json').read_text())
cells=[{'cell_type':'markdown','metadata':{},'source':[
 '# IHD-WEB-011 — State normalization and energy-exchange audit\n',
 'Tests of the native IHD running-scale feedback and one-way accessibility energy budget.\n\n',
 '**Result:** the native running scale gives one density per supplied state normalization, without selecting that normalization. A tested energy-resolved one-way leakage realization requires an energy source. No cosmological deficit is fitted. The physical state, exchange law, and spatial metric completion remain open.\n\n',
 'The complete runnable code is below; it writes results and plots to the notebook working directory. Dependencies: numpy, scipy, sympy, matplotlib. See the accompanying derivation for assumptions, units, provenance, and scope.\n']},
 {'cell_type':'code','execution_count':1,'metadata':{},'source':source.splitlines(keepends=True),
 'outputs':[{'output_type':'stream','name':'stdout','text':stream.getvalue().splitlines(keepends=True)}]}]
for filename in ['01_state_normalization_feedback.png','02_leakage_energy_budget.png']:
    cells.append({'cell_type':'code','execution_count':len(cells),'metadata':{},
      'source':[f'from IPython.display import Image, display\ndisplay(Image(filename=str(OUT / "{filename}")))'],
      'outputs':[{'output_type':'display_data','metadata':{},'data':{
         'image/png':base64.b64encode((root/filename).read_bytes()).decode(),
         'text/plain':[filename]}}]})
nb={'cells':cells,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},
 'language_info':{'name':'python','version':'3'}},'nbformat':4,'nbformat_minor':5}
for i,cell in enumerate(nb['cells']):cell['id']=f'web011-{i}'
(root/'IHD-WEB-011.ipynb').write_text(json.dumps(nb,indent=1)+'\n')
manifest={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(root.iterdir()) if p.is_file() and p.name!='manifest.json'}
(root/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
bundle=root.parent/'IHD-WEB-011.zip'
with zipfile.ZipFile(bundle,'w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(root.iterdir()):
        if p.is_file():z.write(p,arcname='IHD-WEB-011/'+p.name)
with zipfile.ZipFile(bundle) as z:assert z.testzip() is None
print(f"Built notebook and bundle; {results['checks_passed']} analysis checks passed.")
