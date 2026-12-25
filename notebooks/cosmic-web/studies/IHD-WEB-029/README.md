# IHD-WEB-029

Finite target: reduce the clock/gravity constraints for WEB-028's conditional expansion-trace operator and retain its causal response.

Main result: delta rho_exp - 3 H q_exp = 0. The operator still affects clock evolution and pressure, but is not an independent direct Poisson density. The full remaining source is 2 A (pi_dot - Psi). Local constraint reduction replaces B by B / (1 + B/(6 M^2)).

Read `IHD-WEB-029_Constraint_Reduction_and_Causal_Response.md` for the complete conventions and derivation. `IHD-WEB-029_Executed.ipynb` contains actual execution outputs and individual figures. Extract the whole ZIP before rerunning.

Run:

```bash
python -m pip install -r requirements.txt
python constraint_response.py
```

To rebuild the executed notebook and ZIP, run `python build_package.py`.

The local cosmological controls use explicitly unselected C2 and B values; they verify constraint propagation and conservation. The flat-space Jeans figure is a separate exact limit, not a model of the observed background. The stationary memory control inherits a spectral shape but assigns an arbitrary normalization. No growth, abundance or lensing prediction is claimed.

Next: isolate the physical clock-rest density response while holding the expansion perturbation fixed, using a specified physical spatial measure and transport/state law. Keep causal state variables or the two-time kernel. Do not turn internal mode labels into spatial wavenumbers without a derivation.
