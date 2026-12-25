"""Build WEB-036 from three code cells executed in one local CPython namespace."""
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
        count+=1;stream=io.StringIO()
        with redirect_stdout(stream),redirect_stderr(stream):
            exec(compile(source,f'WEB036-cell-{count}','exec'),namespace)
        cells.append({'cell_type':'code','metadata':{},'execution_count':count,
                      'source':source.splitlines(keepends=True),'outputs':[
                          {'output_type':'stream','name':'stdout','text':stream.getvalue().splitlines(keepends=True)}]})

    def fig(filename,caption):
        data=base64.b64encode((HERE/filename).read_bytes()).decode('ascii')
        md(f'![{caption}](attachment:{filename})\n\n{caption}\n',{filename:{'image/png':data}})

    md(r'''# WEB-036 — Metric completion, source contacts and compression

17 December 2026, Pacific. Continuation of WEB-035.

This notebook tests a **declared fixed proper-volume, single-clock completion**.
It does not derive the physical IHD mode measure or select its clock coupling.

$$\Gamma_{\rm loc}=-\int\sqrt{-g}\,U(\tau,X)\,d^4x,\quad
\rho=U-2XU_X,\quad p=-U,\quad\mathcal C_2=-U_{XX}|_{X=1}.$$

The full derivation and its limits are in `IHD-WEB-036_Metric_Completion_and_Compression.md`.
Cells below were actually executed sequentially in local CPython, not through a Jupyter kernel.
''')
    code('''from pathlib import Path
import importlib.util
import json

candidates = [Path.cwd(), Path.cwd() / "analysis/web/studies/IHD-WEB-036"]
study = next((p for p in candidates if (p / "metric_completion.py").is_file()), None)
if study is None:
    raise FileNotFoundError("Run from the study folder or the repository root")
spec = importlib.util.spec_from_file_location("web036", study / "metric_completion.py")
web036 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(web036)
print("Loaded metric completion controls; WEB-033 and WEB-034 are read-only dependencies.")
''')
    md(r'''## Complete the source before taking the second derivative

For the specified finite Gaussian ground state,
$$E_{XX}=\langle H_{XX}\rangle-\chi^R_{H_XH_X}(0).$$

The explicit second derivative is a contact. The susceptibility supplies the change of state.
Counterterm and reference derivatives enter both. Full covariance matrices are retained.
The unique gapped ground-state calculation does not replace the thermal/BKM prescription
in a general state with stationary spectral weight.
''')
    code('''results = web036.main()
print()
print("Numerical environment:")
print((study / "environment.json").read_text())
''')
    md(r'''## A declared physical rescaling supplies a definite conditional coefficient

Scaling proper frequencies by $s(X)$ and finite bath couplings by $s(X)^2$ gives
$e(X)=s(X)e_0$, including the inherited continuum determinant. With
$a=s_X(1)$, $b=s_{XX}(1)$ and a fixed proper multiplicity,
$$\rho_0=U_0(1-2a),\quad p_0=-U_0,\quad
\mathcal C_2=-bU_0,\quad\mathcal A=-(a+2b)U_0.$$

The squared slope cancels: contact $=(a^2+b)e_0$, static susceptibility $=a^2e_0$.
The curves below are unselected local coupling candidates, not fits or global expanding solutions.
''')
    fig('01_metric_curvature_and_compression.png',
        'The same reference spectrum and first derivative admit different compression coefficients; the local kinetic-sign restriction is visible.')
    md(r'''## The high bath cutoff does not set the only response scale

The finite ground-state metric source has pair transitions at sums of normal frequencies.
The inherited low mode produces the first pair pole at $2\widetilde\omega_-$.
The plot stays below that pole, with no artificial damping. At finite frequency the result
is a source kernel; calling it a local compression coefficient requires a controlled low-frequency limit.
''')
    fig('02_metric_source_frequency_response.png',
        'The complete metric-source response departs from the static coefficient as the probe approaches the low-mode pair pole.')
    code('''dynamic = results["dynamic_source"]
print(f"Ground shift per finite control: {dynamic['ground_shift']:.12f}")
print(f"Contact: {dynamic['contact']:+.12f}")
print(f"Static susceptibility: {dynamic['static_susceptibility']:+.12f}")
print(f"Full C2 per multiplicity: {dynamic['C2_per_multiplicity']:+.12f}")
print(f"Contact-only value: {-dynamic['contact']:+.12f}")
print(f"First pair pole: {dynamic['first_pair_pole']:.12f}")
print()
print("Open physical inputs:")
for item in results["open_inputs"]:
    print("-", item)
''')
    md('''## Measure, conservation and scope

A fixed proper-volume density, a conserved count and a clock-scaled frequency prescription
give different metric sources. The report derives these alternatives and the clock conservation identity.
The calculations do not select the IHD measure, amplitude, physical state or finite-k response.
The adopted cosmological source must also satisfy its clock equation and any exchange law.

Source identities, versions and checksums accompany the notebook. The report cites the
inherited action and the standard single-clock stress/sound-speed context. AI assistance
was used for derivation, implementation, checks and documentation.
''')
    for i,cell in enumerate(cells):cell['id']=f'web036-{i+1:02d}'
    nb={'nbformat':4,'nbformat_minor':5,'cells':cells,
        'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},
                    'language_info':{'name':'python','version':platform.python_version()},
                    'ihd_execution':{'method':'sequential code-cell execution in local CPython',
                                     'jupyter_kernel_used':False,'date_pacific':'2026-12-17',
                                     'code_cells_executed':count,'success':True}}}
    target=HERE/'IHD-WEB-036_Metric_Completion_and_Compression.ipynb'
    target.write_text(json.dumps(nb,indent=2,ensure_ascii=False)+'\n')
    print(f'Executed {count} code cells; saved {len(cells)} cells and two embedded figures.')


if __name__=='__main__':
    os.chdir(HERE)
    main()
