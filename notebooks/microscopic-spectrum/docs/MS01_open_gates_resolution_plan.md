# MS01 Open Gates Resolution Plan

Date: 2026-10-10

This note records the next sensible path for the two MS01 gates that remain OPEN. It does not close either gate. The purpose is to make the next notebook work reproducible and prevent coefficient fitting or invented microscopic assumptions.

## Current Open Gates

- `G14 energy_variance_closure`: OPEN because the branch spectrum alone does not determine ensemble weights.
- `G15 spectral_density_available`: OPEN because no concrete kinetic/mass coefficient functions have been derived.

## G14: Energy-Variance Closure

For a two-branch spectrum with branch energies `E_plus` and `E_minus`, a generic two-weight ensemble gives

```text
<E> = w E_plus + (1-w) E_minus
<E^2> = w E_plus^2 + (1-w) E_minus^2
Var(E) = w(1-w)(E_plus - E_minus)^2
```

The frozen IHD target is

```text
E_star^2 = <(Delta Ehat)^2>
```

Therefore a two-branch closure would require

```text
E_star^2 = w(1-w)(E_plus - E_minus)^2
```

This equation is a constraint, not a fitting rule. The gate can pass only if `w` is derived from an independent microscopic or coarse-graining object.

### Allowed Weight Sources

- A density matrix or state rule: `w_i = Tr(rho P_i)`, where `P_i` are spectral projectors.
- A properly normalized accessibility/probe operator, if it is promoted to a POVM or state-derived weighting rule.
- A derived thermal/KMS, microcanonical, or maximum-entropy ensemble, only if its temperature/constraint data come from the model.

### Not Allowed

- Choosing `w` to force `E_star^2`.
- Setting `w=1/2` as a scientific closure without an independent symmetry or maximum-ignorance argument.
- Using illustrative overlap probabilities as physical ensemble weights without a normalization/measurement rule.

### Useful Two-Branch Diagnostic

If one solves the closure equation algebraically for `w`, real weights require

```text
(E_plus - E_minus)^2 >= 4 E_star^2
```

and

```text
w = (1 +/- sqrt(1 - 4 E_star^2/(E_plus - E_minus)^2))/2
```

This is only a feasibility diagnostic. It does not derive the ensemble.

## G15: Spectral-Density Availability

The generic Fourier-space operator is

```text
O_I(omega,k) = -omega^2 K_t + k^2 K_x + M^2
```

The honest spectral-density route is to derive the dispersion from the determinant condition

```text
det[-omega^2 K_t + A(k)] = 0
A(k) = k^2 K_x + M^2
```

If `K_t` is positive definite, the problem can be written as the generalized eigenvalue equation

```text
A(k) v_i(k) = omega_i(k)^2 K_t v_i(k)
```

Then, if the resulting `omega_i(k)^2` are real and nonnegative,

```text
E_i(k) = sqrt(omega_i(k)^2)
```

and only then does a provisional density of states make sense:

```text
rho_0(E) = sum_{i,k} delta(E - E_i(k))
```

## What Must Be Derived Before G15 Can Pass

- A justified `K_t`.
- A justified `K_x`.
- A justified `M^2`.
- A domain or sampling rule for `k`.
- A stability check for real, nonnegative branch energies.

## Recommended Next Notebook Move

Create an MS02 continuation layer that adds two symbolic protocols:

1. Energy-variance closure protocol:
   - define projectors for `O_I`;
   - accept a symbolic density matrix `rho`;
   - derive `w_i = Tr(rho P_i)`;
   - report the variance closure as PASS/FAIL/OPEN without fitting.

2. Generalized dispersion protocol:
   - derive `det[-omega^2 K_t + A(k)]`;
   - support a symbolic generalized eigenvalue form;
   - keep DOS generation disabled until coefficient functions and `k` domain are supplied.

These protocols can narrow the open gates without inventing microscopic physics.
