"""IHD-CAL-021 (convergence): CAMB lensing accuracy and an independent Limber integral on the frozen IHD background at L = 73.028468.

Closes the two OPEN rows of the IHD-CMB-005 table.  Run beside IHD-CAL-021_Model.py.
"""
import importlib.util,sys,time,json,numpy as np
def load(n,f):
    s=importlib.util.spec_from_file_location(n,f); m=importlib.util.module_from_spec(s); sys.modules[n]=m; s.loader.exec_module(m); return m
M=load("cal021","IHD-CAL-021_Model.py"); camb=M.camb
WB=.02237; H=M.H00/100; WC=M.OM0*H*H-WB-.06/93.14; LS=np.array([30,100,300,1000,2000,2500,3000])
ckk=lambda r,l:r.get_lens_potential_cls(l)[:,0]*2*np.pi/4          # [L(L+1)]^2 C^phiphi / 4
def limber(kmax=100.,n=2000,model="ihd",ls=LS):
    p=M.params(model,WB,WC,H,lens_acc=1); r=camb.get_background(p); cs=r.conformal_time(0)-r.tau_maxvis
    chi=np.linspace(0,cs,n); z=r.redshift_at_comoving_radial_distance(chi); d=(chi[2:]-chi[:-2])/2; chi=chi[1:-1]; z=z[1:-1]
    p.NonLinear=camb.model.NonLinear_both
    P=camb.get_matter_power_interpolator(p,nonlinear=True,hubble_units=False,k_hunit=False,kmax=kmax,var1=camb.model.Transfer_Weyl,var2=camb.model.Transfer_Weyl,zmax=z[-1])
    out=[]
    for l in ls:
        k=(l+.5)/chi; w=(k>=1e-4)&(k<kmax); out.append((l*(l+1.))**2*np.dot(d,np.where(w,P.P(z,k,grid=False)*((cs-chi)/(chi**2*cs))**2/k**4,0)))
    return np.array(out)
if __name__=="__main__":
    R={}
    for key in [(1,1.),(2,1.),(4,1.),(8,1.),(4,2.),(6,2.),(8,2.)]:
        t=time.time(); r=camb.get_results(M.params("ihd",WB,WC,H,lmax=4000,lens_acc=key[0],acc=key[1],lacc=key[1])); R[key]=(ckk(r,3000)[LS],time.time()-t); print(key,"%.1f s"%R[key][1],flush=True)
    ref=R[(8,2.)][0]; print("L",LS)
    for k,v in R.items(): print("lens accuracy %d, boost %.0f: %5.1f s, vs reference %%"%(k[0],k[1],v[1]),np.round(100*(v[0]/ref-1),3))
    Q={(km,n):limber(km,n) for km,n in ((25.,1000),(100.,1000),(100.,2000),(200.,4000))}
    for k,v in Q.items(): print("Limber kmax %g, N_chi %d vs reference %%"%k,np.round(100*(v/ref-1),3))
    lc=camb.get_results(M.params("lcdm",WB,WC,H,lmax=4000,lens_acc=8,acc=2.,lacc=2.)); print("IHD/LCDM-1 at the same parameters %",np.round(100*(R[(8,2.)][0]/ckk(lc,3000)[LS]-1),4))
    json.dump(dict(L=LS.tolist(),camb=[dict(lens_accuracy=k[0],boost=k[1],seconds=v[1],pct=(100*(v[0]/ref-1)).tolist()) for k,v in R.items()],limber=[dict(kmax=k[0],n_chi=k[1],pct=(100*(v/ref-1)).tolist()) for k,v in Q.items()],ihd_minus_lcdm_pct=(100*(R[(8,2.)][0]/ckk(lc,3000)[LS]-1)).tolist()),open("IHD-CAL-021_convergence.json","w"),indent=1)
