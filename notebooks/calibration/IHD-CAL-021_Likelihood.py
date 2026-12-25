"""IHD-CAL-021 (likelihood): Planck 2018 TT, TE, EE (plik lite), low-l TT and EE, and lensing, evaluated directly on CAMB spectra.

Data come from github.com/CobayaSampler (planck_native_data v1, planck_supp_data_and_covmats v2.1):
    cobaya-install planck_2018_lowl.TT planck_2018_lowl.EE planck_2018_highl_plik.TTTEEE_lite_native planck_2018_lensing.native -p PACKAGES
"""
import importlib.util,sys,os,logging,numpy as np
def load(n,f):
    s=importlib.util.spec_from_file_location(n,f); m=importlib.util.module_from_spec(s); sys.modules[n]=m; s.loader.exec_module(m); return m
M=load("cal021","IHD-CAL-021_Model.py"); camb=M.camb
PK=os.environ.get("COBAYA_PACKAGES",os.path.abspath(".cache/packages")); LMAX=2600
class Planck:
    def __init__(s):
        from cobaya.likelihood import Likelihood
        from cobaya.likelihoods.planck_2018_lowl import TT,EE
        from cobaya.component import get_component_class
        mk=lambda n:get_component_class(n,kind="likelihood")({"packages_path":PK},packages_path=PK)
        s.tt=mk("planck_2018_lowl.TT"); s.ee=mk("planck_2018_lowl.EE"); s.hi=mk("planck_2018_highl_plik.TTTEEE_lite_native"); s.le=mk("planck_2018_lensing.native")
        s.cal=s.le.calibration_param
    def parts(s,d,A=1.):
        """d: dict of L(L+1)C_L/2pi in muK^2 (tt te ee bb) and [L(L+1)]^2 C^phiphi/2pi (pp), from L = 0."""
        return dict(highl=float(s.hi.get_chi_squared(0,d["tt"],d["te"],d["ee"],A)),lowTT=float(-2*s.tt.log_likelihood(d["tt"],A)),lowEE=float(-2*s.ee.log_likelihood(d["ee"],A)),
                    lensing=float(-2*s.le.log_likelihood(d,**({s.cal:A} if s.cal else {}))),calib=float(((A-1)/.0025)**2))
def spectra(p,lmax=LMAX):
    r=camb.get_results(p); t=r.get_lensed_scalar_cls(lmax,CMB_unit="muK"); return dict(tt=t[:,0],ee=t[:,1],bb=t[:,2],te=t[:,3],pp=r.get_lens_potential_cls(lmax)[:,0]),r
