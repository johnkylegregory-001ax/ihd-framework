"""Reproduce the published Revision 14.11 gate-4 numbers before any new result (decision D14.11-2)."""

import numpy as np

from response import ihd_background, transfer

# Active registry (Revision 14.10 section 1): H0 = 67.8134755, Omega_m0 = 0.307546469, Omega_r0 = 9e-5
bg = ihd_background(0.307546469, 9.0e-5, z_max=3.0, points=3001)
z = bg.z
grid = np.linspace(0.0, 3.0, 301)                      # the 301-point grid of Revisions 14.10 / 14.11
at = lambda arr, zz: np.interp(zz, z[::-1], arr[::-1])

print(f"alpha_I = {bg.alpha:.11f}   (published 0.70579199495)")
print("preflight xi = alpha_I / (2 E^2):")
for zz, pub in ((0, 0.3528959971), (1, 0.1117054032), (3, 0.0172917913)):
    print(f"   z = {zz}:  {bg.alpha / (2 * at(bg.e, zz) ** 2):.10f}   published {pub:.10f}")

published = {"S": ((0.21404904, -0.97682292), 1.42931513, -2.220e-16),
             "A": ((0.23629124, -0.97168228), 1.21175118, 0.0040529846),
             "N": ((0.25225903, -0.96765974), 1.06996996, 0.0040529846)}
for c, (v_pub, norm_pub, eig_pub) in published.items():
    t = transfer(bg, c)
    k, v = t.k_regular()
    kg = np.array([at(k, zz) for zz in grid])
    eig = np.array([np.linalg.eigvalsh(m)[0] for m in t.k_h])
    print(f"\nclosure {c}:  Wronskian residual {t.wronskian_residual:.2e}")
    print(f"   regular v           = ({v[0]:.8f}, {v[1]:.8f})   published ({v_pub[0]:.8f}, {v_pub[1]:.8f})")
    print(f"   ||v^T K_H v||_2     = {np.linalg.norm(kg):.8f}                published {norm_pub:.8f}")
    print(f"   min eigenvalue K_H  = {eig.min():.10f} at z = {z[eig.argmin()]:.2f}       published {eig_pub:.10f}")
    print(f"   eta_M / Q at z = 0  = {t.eta_m / t.q[-1]:.10f}")
