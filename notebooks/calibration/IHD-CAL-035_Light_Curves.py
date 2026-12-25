"""IHD-CAL-035 (light curves): observed light of calibrator and Hubble-flow supernovae against the SALT2 template that Pantheon+ used.

For every light curve in Pantheon+ with z < 0.15 and its photometry in the public release: predict each measurement from the published (x0, x1, c, peak date), then record
peak:   mean of observed minus predicted magnitude within 5 rest-frame days of peak, per filter
total:  the same for the light summed from -8 to +35 rest-frame days (needs at least 6 of 9 five-day bins, with both sides of peak)
width:  peak magnitude minus summed-light magnitude, against a standard supernova (x1 = 0, c = 0) seen through the same filter at the same redshift
A constant offset per survey and filter is removed later, in the comparison.
Needs numpy, sncosmo and the PantheonPlusSH0ES/DataRelease repository.  Set PANTHEON_RELEASE to its Pantheon+_Data folder.  Writes IHD-CAL-035_lightcurves.json.
"""
import os,re,glob,gzip,json,warnings,collections,numpy as np
warnings.filterwarnings("ignore"); import sncosmo
PP=os.environ["PANTHEON_RELEASE"]; TMP=os.environ.get("SALT_DIR","salt2_b21"); PHOT=PP+"/1_DATA/photometry/"
KC={"CSP":"kcor_CSPDR3","CFA":"kcor_PS1_CFA_COMBINED","LOWZ":"Land2_gkcor","KAITM":"kcor_KAIT_Stahl","KAIT":"kcor_KAIT_Mo","SWIFT":"kcor_SWIFT","FOUNDATION":"kcor_Foundation","ASASSN":"kcor_ASASSN"}
DIRS=("CSPDR3_anthony","CSP_data2","CfA3_DJ20","KAIT_DS15","LOSS","PS1_LOWZ_COMBINED_TEXT_DS17","PS1s_LOWZ_JRK07_NOCFA_DS15","SWIFT","Foundation_DJ17","ASASSN")
EDGE=np.arange(-10,36,5.)   # rest-frame bins for the summed light, first one trimmed to -8
def source():
    os.makedirs(TMP,exist_ok=True)
    for f in glob.glob(PP+"/3_SALT2/SALT2_B21trained_withsys/SALT2.MODEL000/*.gz"): open(TMP+"/"+os.path.basename(f)[:-3],"wb").write(gzip.open(f).read())
    return sncosmo.SALT2Source(modeldir=TMP,clfile="salt2_color_correction_final.dat")
def filters():
    F={}
    for k,f in KC.items():
        path=None; m={}
        for l in open(f"{PP}/2_CALIBRATION/SNANA_kcor/{f}.input",errors="replace"):
            t=l.split("#")[0].split()
            if len(t)<2: continue
            if t[0]=="FILTPATH:": path=t[1].split("/")[-1]
            if t[0]=="FILTER:": m.setdefault(t[1][-1],(path,t[2]))
        F[k]=m
    for a,b in (("KAITM","KAIT"),("KAIT","KAITM")): [F[a].setdefault(c,v) for c,v in list(F[b].items())]
    F["SWIFT"]={c:F["SWIFT"][c] for c in "UBV"}   # the three ultraviolet channels have no SALT2 coverage
    return F
def band(cache,F,key,ch):
    if (key,ch) in cache: return cache[key,ch]
    b=None
    if ch in F[key]:
        d,f=F[key][ch]; c=[p for p in (f"{PP}/2_CALIBRATION/filters/{d}/{f}",) if os.path.exists(p)] or glob.glob(f"{PP}/2_CALIBRATION/filters/*/{f}")
        if c:
            a=np.array([[float(v) for v in l.split()[:2]] for l in open(c[0],errors="replace") if re.match(r"\s*[\d.+-]+[\sEe\d.+-]*\s+[\d.+-]",l) and l.strip()[0]!="#"]); a=a[np.unique(a[:,0],return_index=True)[1]]; a[:,1]=np.clip(a[:,1],0,None); b=sncosmo.Bandpass(a[:,0],a[:,1]/a[:,1].max(),name=key+ch); b.eff=float((a[:,0]*a[:,1]).sum()/a[:,1].sum()) if np.ptp(np.diff(a[:,0]))<1 else float(np.trapezoid(a[:,0]*a[:,1],a[:,0])/np.trapezoid(a[:,1],a[:,0]))
    cache[key,ch]=b; return b
def curves():
    for d in DIRS:
        for f in sorted(glob.glob(PHOT+d+"/*")):
            if re.search(r"LIST|README|IGNORE|oldformat|~$",f): continue
            h={}; O=[]; var=None
            for l in open(f,errors="replace"):
                if l.startswith("OBS:"): O.append(l.split()[1:])
                elif l.startswith("VARLIST:"): var=l.split()[1:]
                elif ":" in l and not O: k,v=l.split(":",1); h.setdefault(k.strip(),v.split("#")[0].strip())
            if not O or var is None: continue
            n=len(var); O=[o for o in O if len(o)>=n]; var=["FLT" if v in ("BAND","FILTER") else v for v in var]; i={v:var.index(v) for v in ("MJD","FLT","FLUXCAL","FLUXCALERR")}; yield h["SNID"].split()[0],h["SURVEY"].split()[0].split("(")[-1].strip(")"),d,np.array([float(o[i["MJD"]]) for o in O]),[o[i["FLT"]] for o in O],np.array([float(o[i["FLUXCAL"]]) for o in O]),np.array([float(o[i["FLUXCALERR"]]) for o in O])
SID={"CSP":(5,),"CFA3S":(63,),"CFA3K":(64,),"CFA4p1":(65,),"CFA4p2":(66,),"CFA1":(61,),"CFA2":(62,),"LOWZ":(50,18,61,62),"KAITM":(56,57),"KAITW":(56,57),"KAIT":(56,57),"PS1MD":(15,),"SWIFT":(51,),"FOUNDATION":(150,),"ASASSN":(100,101,106,51,18)}
def main():
    L=[l.split() for l in open(PP+"/4_DISTANCES_AND_COVAR/Pantheon+SH0ES.dat")] if os.path.exists(PP+"/4_DISTANCES_AND_COVAR/Pantheon+SH0ES.dat") else [l.split() for l in open(os.environ["PANTHEON"]+"/Pantheon+SH0ES.dat")]
    H,R=L[0],L[1:]; g=lambda r,k:float(r[H.index(k)]); T=collections.defaultdict(list); [T[r[0].lower()].append((j,r)) for j,r in enumerate(R) if g(r,"zHD")<.15]
    S=source(); F=filters(); C={}; out=[]; miss=collections.Counter()
    for sn,sv,d,t,fl,y,e in curves():
        key="FOUNDATION" if sv=="PS1MD" else "KAITM" if sv=="KAITW" else next(k for k in ("CFA","CSP","KAITM","KAIT","SWIFT","FOUNDATION","ASASSN","LOWZ") if sv.startswith(k)); rows=[(j,r) for j,r in T.get(sn.lower(),[]) if int(r[1]) in SID.get(sv,())]
        if not rows: miss[sv]+=1; continue
        j,r=rows[0]; z=g(r,"zHEL"); m=sncosmo.Model(S,effects=[sncosmo.F99Dust(3.1)],effect_names=["mw"],effect_frames=["obs"]); m.set(z=z,t0=g(r,"PKMJD"),x0=g(r,"x0")*1e-5,x1=g(r,"x1"),c=g(r,"c"),mwebv=max(g(r,"MWEBV"),0)); m0=sncosmo.Model(S,effects=[sncosmo.F99Dust(3.1)],effect_names=["mw"],effect_frames=["obs"]); m0.set(z=z,t0=g(r,"PKMJD"),x0=g(r,"x0")*1e-5,x1=0,c=0,mwebv=max(g(r,"MWEBV"),0)); p=(t-g(r,"PKMJD"))/(1+z); fl=np.array(fl); B={}
        for ch in sorted(set(fl)):
            b=band(C,F,key,ch)
            if b is None: miss["filter "+key+ch]+=1; continue
            lam=b.eff/(1+z)
            if not 3000<lam<8200 or b.minwave()/(1+z)<2000 or b.maxwave()/(1+z)>9200:
                if not 3000<lam<8200: continue
                q=(b.wave/(1+z)>2005)&(b.wave/(1+z)<9195); b=sncosmo.Bandpass(b.wave[q],b.trans[q])
            k=(fl==ch)&(p>-10)&(p<36)&(e>0)&(y>3*e)
            if k.sum()<2: continue
            M=m.bandflux(b,t[k],zp=27.5,zpsys="ab"); ph,Y,E=p[k],y[k],np.hypot(e[k],.02*y[k]); ok=M>0; ph,Y,E,M=ph[ok],Y[ok],E[ok],M[ok]; D=dict(lam=lam); n=abs(ph)<=5
            if n.sum(): w=(M[n]/E[n])**2; D["peak"]=float(-2.5*np.log10((w*Y[n]/M[n]).sum()/w.sum())); D["peak_err"]=float(1.0857*w.sum()**-.5); D["n_peak"]=int(n.sum())
            a=(ph>=-8)&(ph<35); ib=np.digitize(ph,EDGE)-1; G=[(i,np.average(Y[a&(ib==i)]/M[a&(ib==i)],weights=(M/E)[a&(ib==i)]**2)) for i in range(9) if (a&(ib==i)).any()]; I=[i for i,_ in G]
            if len(G)>=6 and min(I)<=1 and max(I)>=6:
                gt=np.arange(-8,35,.5); fm=m.bandflux(b,g(r,"PKMJD")+gt*(1+z),zp=27.5,zpsys="ab"); gi=np.digitize(gt,EDGE)-1; w=np.array([fm[gi==i].sum() for i,_ in G]); v=np.array([v for _,v in G]); D["total"]=float(-2.5*np.log10((w*v).sum()/w.sum())); D["ratio_by_phase"]=[[float(EDGE[i]+2.5),float(-2.5*np.log10(x))] for i,x in G]; f0=m0.bandflux(b,g(r,"PKMJD")+gt*(1+z),zp=27.5,zpsys="ab"); pt=lambda f:float(-2.5*np.log10(f.max()/(f.sum()*.5)))
                if "peak" in D: D["width"]=pt(fm)-pt(f0)+D["peak"]-D["total"]; own=lambda x:-2.5*np.log10(np.interp(x,gt,fm)/fm.max()/(np.interp(x,gt,f0)/f0.max())); D["shape_by_phase"]=[[x,v-D["peak"]+float(own(x))] for x,v in D["ratio_by_phase"]]
            if len(D)>1: B[ch]=D
        if B: out.append(dict(row=j,sn=r[0],survey=int(r[1]),system=key+":"+sv,dir=d,calibrator=g(r,"IS_CALIBRATOR")==1,hubble_flow=g(r,"USED_IN_SH0ES_HF")==1,z=g(r,"zHD"),bands=B))
    json.dump(out,open("IHD-CAL-035_lightcurves.json","w")); print(len(out),"light curves;",len({o["sn"] for o in out if o["calibrator"]}),"calibrators;",len({o["sn"] for o in out if o["hubble_flow"]}),"Hubble-flow supernovae"); print(dict(miss)); return out
if __name__=="__main__": main()
