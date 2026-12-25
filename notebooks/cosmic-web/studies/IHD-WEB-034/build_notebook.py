"""Build WEB-034 with code cells actually executed in one local CPython namespace.

This is a transparent lightweight executor, not a Jupyter-kernel execution claim.
Run from any directory. The notebook also resolves the study from a repo-root
or study-directory Jupyter working directory.
"""
from pathlib import Path
from contextlib import redirect_stdout, redirect_stderr
import base64
import io
import json
import os
import platform

HERE=Path(__file__).resolve().parent


def main():
    cells=[]
    namespace={'__name__':'__notebook__'}
    count=0

    def markdown(text,attachments=None):
        cell={'cell_type':'markdown','metadata':{},'source':text.splitlines(keepends=True)}
        if attachments:
            cell['attachments']=attachments
        cells.append(cell)

    def code(source):
        nonlocal count
        count+=1
        output=io.StringIO()
        with redirect_stdout(output),redirect_stderr(output):
            exec(compile(source,f'WEB034-cell-{count}','exec'),namespace)
        cells.append({'cell_type':'code','metadata':{},'execution_count':count,
                      'source':source.splitlines(keepends=True),
                      'outputs':[{'output_type':'stream','name':'stdout',
                                  'text':output.getvalue().splitlines(keepends=True)}]})

    def figure(filename,caption):
        encoded=base64.b64encode((HERE/filename).read_bytes()).decode('ascii')
        markdown(f'![{caption}](attachment:{filename})\n\n{caption}\n',
                 {filename:{'image/png':encoded}})

    markdown('''# WEB-034 — Gapped bath spectrum, bound modes and metric vertices

13 December 2026, Pacific. A continuation of WEB-033 using Revision 16.1's finite Ohmic band.

The full derivation is in `IHD-WEB-034_Gapped_Bath_and_Metric_Coupling.md`.
This notebook executes the standalone analysis and retains its actual outputs.
Cells were run sequentially in one **local CPython namespace**, not through an IPython kernel.
Dependencies and execution method are recorded in `environment.json`.

**Scope:** frozen linear bath, canonical inertia one, ℏ = 1. No cosmological fit.
Canonical spectral weight, state occupation, physical mode density and gravitational amplitude are distinct.
''')
    code('''from pathlib import Path
import importlib.util
import json

candidates = [Path.cwd(), Path.cwd() / "analysis/web/studies/IHD-WEB-034"]
study = next((p for p in candidates if (p / "gapped_bath_metric.py").is_file()), None)
if study is None:
    raise FileNotFoundError("Run this notebook from its study folder or the repository root")
spec = importlib.util.spec_from_file_location("web034", study / "gapped_bath_metric.py")
web034 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(web034)
print("Loaded the inherited finite-band analysis; no fitted parameters.")
''')
    markdown(r'''## 1. Execute the controls

The frozen inverse kernel is
$$D_E(s)=s^2+\Omega^2+s\widehat\gamma_B(s),\quad
\widehat\gamma_B(s)=\frac{2\gamma_B}{\pi}
[\arctan(\omega_2/s)-\arctan(\omega_1/s)].$$

Its below-gap expansion starts with added inertia, not a constant friction term.
The script checks the analytic continuation, isolated poles and continuum,
the three inherited energy controls, the metric vertices, and geometric damping.
''')
    code('''results = web034.main()
print()
print("Recorded numerical environment:")
print((study / "environment.json").read_text())
''')
    markdown(r'''## 2. The canonical sum includes isolated poles

$$\sum_b Z_b+\frac{2}{\pi}\int_{\omega_1}^{\omega_2}
\omega\,\operatorname{Im}\chi_R(\omega)\,d\omega=1.$$

The abrupt upper edge produces an additional isolated pole in this ideal model.
The following **scaled control** resolves it. Its percentages are not cosmological fractions.
''')
    figure('01_bound_mode_spectral_weight.png',
           'Both isolated poles and the bath continuum belong in the canonical normalization.')
    markdown(r'''## 3. Ground shift, inertia and damping probe different parts of the spectrum

$$\Delta E_0\simeq\frac{\hbar\gamma_B}{2\pi}\ln\frac{\omega_2}{\omega_1},
\qquad \delta Z_B=\frac{2\gamma_B}{\pi}(\omega_1^{-1}-\omega_2^{-1}).$$

The bath dissipative coefficient at a frequency below the band is zero.
This does not mean zero coordinate fluctuations or zero elastic response.
''')
    figure('02_shift_and_inertia.png',
           'The inherited high-band control has a growing ground shift, a saturating inertial correction and zero floor absorption.')
    markdown(r'''## 4. What the spectrum does not choose

The family $\gamma_B(X)=\gamma_0[1+b_X(X-1)^2/2]$ has an identical background
spectrum and identical first coupling derivative for every $b_X$, but different
second derivatives. Under the explicitly assumed local contribution
$P_{\rm bath}=-\mathfrak n\Delta E_0$, with fixed mode density in this counterexample,
$$\Delta\mathcal C_2=-\mathfrak n b_X\gamma_0\partial_{\gamma_B}\Delta E_0.$$

This is a non-uniqueness demonstration, not a selected physical coupling or a stability result.
A static energy Hessian is not automatically the cosmological retarded response.
The isolated modes also need a declared initial covariance; the gapped bath does
not thermalize them through its linear on-shell channel. Full normal and pair matrices remain required.
''')
    code('''representative = results["spectral_controls"][1]
print(f"Canonical weight missing from continuum alone: {100*representative['continuum_only_missing_weight']:.6f}%")
print("This is a normalization control, not a cosmological fraction.")
print()
print("Same spectrum, different conditional compression contributions:")
for row in results["metric_curvature_counterexamples"]:
    print(f"b_X={row['b_X']:+.1f}: C2 shift per mode density = {row['local_C2_shift_per_mode_density']:+.11f}")
print()
for key, value in results["status"].items():
    print(f"{key}: {value}")
''')
    markdown('''## Provenance and next input

See `provenance.json` for source commit and blob identities, and `manifest.json`
for study checksums. The derivation cites the inherited revisions and primary
context for distinguishing geometric expansion from bath dissipation.

Next input: a declared coarse clock/metric dependence of the existing bath coupling
and physical mode measure, plus a state/preparation prescription for the bound sector.
WEB-032's conditional entropy–energy bound and the earlier background/source constraints remain active.
AI assistance was used for derivation, code, checks and documentation.
''')
    for i,cell in enumerate(cells):
        cell['id']=f'web034-{i+1:02d}'
    notebook={'nbformat':4,'nbformat_minor':5,'cells':cells,
              'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},
                          'language_info':{'name':'python','version':platform.python_version()},
                          'ihd_execution':{'method':'sequential code-cell execution in local CPython',
                                           'jupyter_kernel_used':False,'date_pacific':'2026-12-13',
                                           'code_cells_executed':count,'success':True}}}
    target=HERE/'IHD-WEB-034_Gapped_Bath_and_Metric_Coupling.ipynb'
    target.write_text(json.dumps(notebook,indent=2,ensure_ascii=False)+'\n')
    print(f'Built executed notebook: {count} code cells, {len(cells)} total cells, {target.stat().st_size} bytes')


if __name__=='__main__':
    os.chdir(HERE)
    main()
