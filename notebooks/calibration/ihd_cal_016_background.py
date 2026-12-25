"""Reproduces the background numbers of IHD-CAL-016 (band migration and LCDM precision).

Needs numpy and scipy.   Run:  python ihd_cal_016_background.py
The likelihood table uses analysis/desi/fit_bao.py and de_fit.py unchanged,
with their module constant L_LOG set to L_HBAR.
"""
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

C, H0, OR = 299792.458, 67.777941, 9e-5
ALPHA, OM173 = 0.7058279389, 0.307511457          # Revision 17.3, eqs. 34 and 37
L_OLD = 73.9474                                   # Revision 17.3, eq. 37
L_HBAR = np.log(1.416784e32 / 2.72548)            # D16.1-1: ln(T_P / T_gamma)
g = lambda D: np.arctanh(D) + D


class IHD:
    def __init__(s, L, alpha=None, om=None):
        s.L = L
        F = lambda a: 1 - g(np.sqrt(a / (1 + a))) / L
        s.al = alpha or brentq(lambda a: a * F(a) - (1 - om - OR), .1, 3, xtol=1e-15)
        s.D0 = np.sqrt(s.al / (1 + s.al)); s.OI = s.al * F(s.al); s.om = 1 - OR - s.OI
    def m(s, a): return s.om / a**3 + OR / a**4
    def E2(s, a):
        b = s.m(a)
        return brentq(lambda x: b + s.al * (1 - g(np.sqrt(s.al / (s.al + x))) / s.L) - x, b + 1e-14, b + 2 * s.al + 1, xtol=1e-14, rtol=1e-15)
    def D(s, a): return np.sqrt(s.al / (s.al + s.E2(a)))
    def eps(s, a):
        x, D = s.E2(a), s.D(a)
        return (3 * s.om / a**3 + 4 * OR / a**4) / (2 * x) / (1 - s.al * D * (2 - D * D) / (2 * s.L * x))
    def w(s, a):
        D = s.D(a); return -1 + D * (2 - D * D) * s.eps(a) / (3 * s.L * (1 - g(D) / s.L))


class LCDM:
    def __init__(s, om): s.om = om
    def E2(s, a): return s.om / a**3 + OR / a**4 + 1 - s.om - OR
    def eps(s, a): return (3 * s.om / a**3 + 4 * OR / a**4) / (2 * s.E2(a))


def chi(m, z): return C / H0 * quad(lambda y: m.E2(1 / (1 + y))**-.5, 0, z, epsabs=1e-12, epsrel=1e-12, limit=400)[0]
def dmu(m): return 5 * np.log10(3.087 * chi(m, 2.087) / (1.05 * chi(m, .05)))
def growth(m, z):
    f = lambda N, y: [y[1], -(2 - m.eps(np.exp(N))) * y[1] + 1.5 * m.om * np.exp(-3 * N) / m.E2(np.exp(N)) * y[0]]
    y = solve_ivp(f, [np.log(1 / 301), 0], [1, 1], rtol=1e-10, atol=1e-12, dense_output=True).sol(-np.log(1 + z))
    return y[0], y[1]


def report(tag, b):
    root = lambda f, lo, hi: brentq(f, lo, hi, xtol=1e-14)
    z = lambda f, lo, hi: 1 / root(f, lo, hi) - 1
    ai = root(lambda a: b.E2(a) - b.al, 1.5, 5)
    Di = root(lambda D: D * D / (1 - D * D) * (1 - g(D) / b.L) - 1, .6, .85)
    l, zs = LCDM(b.om), np.linspace(0, 3, 301)
    a = 1 / (1 + zs)
    dH = np.array([(b.E2(x) / l.E2(x))**.5 - 1 for x in a]) * 100
    dc = np.array([0] + [chi(b, x) / chi(l, x) - 1 for x in zs[1:]]) * 100
    (Db, fb), (Dl, fl) = growth(b, zs), growth(l, zs)
    big = lambda v: "%.4f at z=%.2f" % (v[np.argmax(abs(v))], zs[np.argmax(abs(v))])
    print(f"\n{tag}: L={b.L:.6f}")
    for k, v in dict(alpha_I=b.al, Delta_0=b.D0, Omega_m0=b.om, Omega_I0=b.OI, w_0=b.w(1.), w_z1=b.w(.5), q_0=b.eps(1.) - 1,
                     z_acc=z(lambda a: b.eps(a) - 1, .4, .9), z_eq=z(lambda a: b.E2(a) - b.m(a) - b.om / a**3, .5, .99),
                     z_A0=z(lambda a: b.D(a) - 3**-.5, .5, .99), z_2to1=z(lambda a: b.D(a) - .6, .5, .99), a_IGB=ai,
                     t_IGB_Gyr=977.7922216807891 / H0 * quad(lambda a: 1 / a / b.E2(a)**.5, 1, ai)[0], Omega_I_IGB=1 - b.m(ai) / b.E2(ai),
                     Delta_inf=Di, H_inf=(b.al * (1 - Di**2))**.5 / Di, C_star=2**.5 / b.L, c2min_cs2=1.5 * b.OI * (1 + b.w(1.)),
                     Omega_b_cand=b.om / 2 / np.pi, omega_b_cand=b.om / 2 / np.pi * (H0 / 100)**2, Omega_R_cand=b.om * (1 - .5 / np.pi),
                     dmu_IHD=dmu(b), dmu_LCDM=dmu(l), chi_rec=chi(b, 1089.9), bound=b.al * g(b.D0) / b.L).items():
        print(f"   {k:14s}{v:.10g}")
    print("   IHD vs LCDM, %, z=0-3:  H", big(dH), "| distance", big(dc), "| D", big((Db / Dl - 1) * 100), "| f sigma8", big((fb / fl - 1) * 100))
    print("   distance to z=1089.9: %.4f %%" % (100 * (chi(b, 1089.9) / chi(l, 1089.9) - 1)))


report("Revision 17.3 as issued", IHD(L_OLD, ALPHA))
report("IHD-CAL-016 (alpha_I fixed)", IHD(L_HBAR, ALPHA))
report("Alternative (Omega_m0 fixed)", IHD(L_HBAR, om=OM173))
