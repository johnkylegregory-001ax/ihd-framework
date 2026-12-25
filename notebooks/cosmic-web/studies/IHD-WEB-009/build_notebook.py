"""Build a self-contained executed notebook and reproducibility bundle."""
from pathlib import Path
import base64, contextlib, hashlib, io, json, zipfile

root=Path(__file__).resolve().parent
source=(root/'vacuum_response.py').read_text()
stream=io.StringIO()
with contextlib.redirect_stdout(stream):
    exec(compile(source,str(root/'vacuum_response.py'),'exec'),{'__name__':'__main__','__file__':str(root/'vacuum_response.py')})
results=json.loads((root/'results.json').read_text())
cells=[{'cell_type':'markdown','metadata':{},'source':[
 '# IHD-WEB-009 — Vacuum and Higgs response test\n',
 'Free scalar vacuum response and Higgs scale controls for Information Horizon Dynamics.\n\n',
 '**Result:** the free massive scalar vacuum has a pair threshold and analytic low-momentum response. The massless projected spectral limit is reproduced with the full momentum prefactor retained. Neither calculation supplies a cold IHD source. Higgs range and real-excitation lifetime are separate controls. This is not a full Standard Model calculation or an observational fit.\n\n',
 'The complete runnable code is below; it writes results and plots to the notebook working directory. Dependencies: numpy, scipy, sympy, matplotlib. See the accompanying derivation for assumptions, units, provenance, and scope.\n']},
 {'cell_type':'code','execution_count':1,'metadata':{},'source':source.splitlines(keepends=True),
 'outputs':[{'output_type':'stream','name':'stdout','text':stream.getvalue().splitlines(keepends=True)}]}]
for filename in ['01_massive_vacuum_threshold.png','02_massive_and_massless_limits.png']:
    cells.append({'cell_type':'code','execution_count':len(cells),'metadata':{},
      'source':[f'from IPython.display import Image, display\ndisplay(Image(filename=str(OUT / "{filename}")))'],
      'outputs':[{'output_type':'display_data','metadata':{},'data':{
         'image/png':base64.b64encode((root/filename).read_bytes()).decode(),
         'text/plain':[filename]}}]})
nb={'cells':cells,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},
 'language_info':{'name':'python','version':'3'}},'nbformat':4,'nbformat_minor':5}
for i,cell in enumerate(nb['cells']):cell['id']=f'web009-{i}'
(root/'IHD-WEB-009.ipynb').write_text(json.dumps(nb,indent=1)+'\n')
manifest={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(root.iterdir()) if p.is_file() and p.name!='manifest.json'}
(root/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
bundle=root.parent/'IHD-WEB-009.zip'
with zipfile.ZipFile(bundle,'w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(root.iterdir()):
        if p.is_file():z.write(p,arcname='IHD-WEB-009/'+p.name)
with zipfile.ZipFile(bundle) as z:assert z.testzip() is None
print(f"Built notebook and bundle; {results['checks_passed']} analysis checks passed.")
