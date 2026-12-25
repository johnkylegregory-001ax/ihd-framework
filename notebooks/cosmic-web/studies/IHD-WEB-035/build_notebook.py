"""Execute three actual code cells in local CPython and write WEB-035 nbformat 4.

This lightweight builder does not claim execution through a Jupyter kernel.
"""
from pathlib import Path
from contextlib import redirect_stdout,redirect_stderr
import base64
import io
import json
import os
import platform

HERE=Path(__file__).resolve().parent


def main():
    cells=[];namespace={'__name__':'__notebook__'};count=0

    def md(text,attachments=None):
        cell={'cell_type':'markdown','metadata':{},'source':text.splitlines(keepends=True)}
        if attachments:cell['attachments']=attachments
        cells.append(cell)

    def code(source):
        nonlocal count
        count+=1;out=io.StringIO()
        with redirect_stdout(out),redirect_stderr(out):
            exec(compile(source,f'WEB035-cell-{count}','exec'),namespace)
        cells.append({'cell_type':'code','metadata':{},'execution_count':count,
                      'source':source.splitlines(keepends=True),'outputs':[
                          {'output_type':'stream','name':'stdout','text':out.getvalue().splitlines(keepends=True)}]})

    def fig(filename,caption):
        data=base64.b64encode((HERE/filename).read_bytes()).decode('ascii')
        md(f'![{caption}](attachment:{filename})\n\n{caption}\n',{filename:{'image/png':data}})

    md(r'''# WEB-035 — Logarithmic spectral measure and energy per decade

17 December 2026, Pacific. Continuation of WEB-034.

The author's equal-logarithmic-interval proposal is implemented with its measure preserved.
Canonical spectral weight, the determinant integration density and an allocation of ground
energy to real bath frequencies are distinct objects.

$$x=\log_{10}(\omega/\omega_r),\qquad d\omega=\ln(10)\omega\,dx.$$

The code cells below were executed sequentially in one local CPython namespace,
not through a Jupyter kernel. The notebook retains actual outputs and embedded figures.
The full derivation and physical limits are in `IHD-WEB-035_Logarithmic_Spectral_Measure.md`.
''')
    code('''from pathlib import Path
import importlib.util
import json

candidates = [Path.cwd(), Path.cwd() / "analysis/web/studies/IHD-WEB-035"]
study = next((p for p in candidates if (p / "log_spectral_measure.py").is_file()), None)
if study is None:
    raise FileNotFoundError("Run from the study folder or the repository root")
spec = importlib.util.spec_from_file_location("web035", study / "log_spectral_measure.py")
web035 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(web035)
print("Loaded logarithmic measures; WEB-034 is a read-only dependency.")
''')
    md(r'''## Execute the representation and allocation checks

The canonical sum is
$$\sum_bZ_b+\int dx\,\frac{2\ln10}{\pi}\omega^2\operatorname{Im}\chi_R(\omega)=1.$$

Isolated mode weights are carried separately. The ground-shift allocation instead uses
$$\Delta E_i=\frac{\hbar}{2\pi}\int_0^\infty d\nu\,
A_i(\nu)\frac{\ln[1+A(\nu)]}{A(\nu)}.$$

This corresponds to turning all spectral couplings on uniformly. It is additive for that
declared path, not a unique measured energy spectrum. The calculation uses ℏ = 1 and unit canonical inertia.
''')
    code('''results = web035.main()
print()
print("Numerical environment:")
print((study / "environment.json").read_text())
''')
    fig('01_canonical_weight_per_decade.png',
        'Canonical continuum density per decade and isolated pole weights are shown separately; their integrated weights sum to one.')
    md(r'''## Approximately equal shift per decade in the high-band regime

At first order in band strength,
$$\mathcal E_x^{(1)}=\frac{\hbar\gamma_B\ln10}{2\pi}\frac{\omega}{\Omega+\omega}.$$

For a band high above the retained frequency and coupling scale, this approaches a constant.
The accepted width is 73.028468 natural-log units, or 31.7158606742 decades.
The scaled parameters in the following controls do not fit a physical cosmological density.
''')
    fig('02_ground_shift_per_decade.png',
        'A near-mode band is not flat; the high-band control is almost constant per decade. The allocation path is specified explicitly.')
    md('''## Grid checks and interpretation

Every bin is adaptively integrated, including the shortened final bin. Midpoint sampling
alone can miss sharp structure at ideal band edges. Changing the reference or logarithm
base preserves the integrals. The error numbers below are consistency residuals,
not independent physical error bars.

The split of interacting-band energy depends on how coupling is allocated; all paths
below have the same final total shift. The full normal and pair covariance, physical
mode measure, metric coupling and compression response remain open.
''')
    code('''print(f"Accepted band width: {results['accepted_width']['decades']:.10f} decades")
print("Uniform-bin fractional widths:")
for row in results["grid_examples"]:
    print(f"{row['bins_per_decade']:4d} bins/decade -> {100*row['fractional_width']:.6f}%")
print()
print("Different coupling allocations, identical total ground shift:")
for name, row in results["allocation_paths"].items():
    print(f"{name:12s}: lower={row['lower']:.12f}, upper={row['upper']:.12f}, sum={sum(row.values()):.12f}")
print()
print("Open physical inputs:")
for item in results["open_inputs"]:
    print("-", item)
''')
    md('''## Files and provenance

The report, CSV tables, source identities, environment and checksums accompany this notebook.
The standalone implementation is `log_spectral_measure.py`; its source dependency is
`../IHD-WEB-034/gapped_bath_metric.py`. Accepted revisions and earlier studies are unchanged.

AI assistance was used for the derivation, implementation, checks and documentation.
''')
    for i,cell in enumerate(cells):cell['id']=f'web035-{i+1:02d}'
    notebook={'nbformat':4,'nbformat_minor':5,'cells':cells,
              'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},
                          'language_info':{'name':'python','version':platform.python_version()},
                          'ihd_execution':{'method':'sequential code-cell execution in local CPython',
                                           'jupyter_kernel_used':False,'code_cells_executed':count,
                                           'date_pacific':'2026-12-17','success':True}}}
    path=HERE/'IHD-WEB-035_Logarithmic_Spectral_Measure.ipynb'
    path.write_text(json.dumps(notebook,indent=2,ensure_ascii=False)+'\n')
    print(f'Executed {count} code cells; saved {len(cells)} total cells with two embedded figures.')


if __name__=='__main__':
    os.chdir(HERE)
    main()
