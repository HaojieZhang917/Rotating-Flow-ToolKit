
from pathlib import Path
import csv, math, cmath
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root=Path(__file__).parent/"results"/"hlns_input_equivalence"
groups=("baseline","deep_evanscent")
cases=("A","B","C","D")
colors={"A":"#1769aa","B":"#d1495b","C":"#2a9d8f","D":"#8a5cf6"}

def read(p):
    with p.open() as f: return list(csv.DictReader(f))
def zc(r,p):
    return complex(float(r[p+"_re"]),float(r[p+"_im"]))
def ratio(r):
    return complex(float(r["ratio_re"]),float(r["ratio_im"]))

# Axis-aligned incident profile comparison
fig,ax=plt.subplots(2,4,figsize=(15,7),layout="constrained")
for gi,g in enumerate(groups):
    er=read(root/f"incident_edge_{g}.csv"); pr=read(root/f"incident_profiles_{g}.csv")
    for c in cases:
        e=sorted([r for r in er if r["case"]==f"{g}_{c}"],key=lambda x:float(x["r"]))
        p=sorted([r for r in pr if r["case"]==f"{g}_{c}"],key=lambda x:float(x["z_over_gap"]))
        e0=next(r for r in e if abs(float(r["r"])-304)<1e-8)
        h0=float(e0["horizontal_norm"]); u0=zc(e0,"ur")
        z=np.array([float(r["z_over_gap"]) for r in p])
        u=np.array([zc(r,"u") for r in p]); v=np.array([zc(r,"v") for r in p])
        st={"color":colors[c],"label":c}
        ax[gi,0].plot(z,abs(u)/h0,**st); ax[gi,1].plot(z,abs(v)/h0,**st)
        ax[gi,2].plot(z,np.degrees(np.unwrap(np.angle(u/u0))),**st)
        ax[gi,3].plot(z,np.degrees(np.unwrap(np.angle(v/u0))),**st)
    for j,t in enumerate(("|u| / edge norm","|v| / edge norm","phase u relative to u_r","phase v relative to u_r")):
        ax[gi,j].set_title(f"{g}: {t}"); ax[gi,j].set_xlabel("z/H"); ax[gi,j].grid(alpha=.2)
    ax[gi,0].set_ylabel("rotor wall → edge")
ax[0,0].legend(frameon=False,ncol=4)
fig.suptitle("Incident rotor-layer profiles at r/δ = 304",fontsize=15)
fig.savefig(root/"incident_profiles_comparison.png",dpi=260); plt.close(fig)

# Roughness band
fig,ax=plt.subplots(2,3,figsize=(14,7),layout="constrained")
for gi,g in enumerate(groups):
    er=read(root/f"incident_edge_{g}.csv")
    for c in cases:
        rr=sorted([r for r in er if r["case"]==f"{g}_{c}"],key=lambda x:float(x["r"]))
        r=np.array([float(x["r"]) for x in rr]); h=np.array([float(x["horizontal_norm"]) for x in rr])
        u=np.array([zc(x,"ur") for x in rr]); q=np.array([ratio(x) for x in rr])
        style={"color":colors[c],"label":c}
        ax[gi,0].plot(r,h/h[np.argmin(abs(r-304))],**style)
        ax[gi,1].plot(r,np.gradient(np.unwrap(np.angle(u)),r),**style)
        ax[gi,2].plot(r,abs(q),**style)
    ax[gi,0].set_title(f"{g}: horizontal norm / center")
    ax[gi,1].set_title(f"{g}: phase slope of u")
    ax[gi,2].set_title(f"{g}: |v/u|")
    for j in range(3): ax[gi,j].set_xlabel("r/δ")
    ax[gi,0].set_ylabel("rotor-edge input")
    twin=ax[gi,2].twinx()
    for c in cases:
        rr=sorted([r for r in er if r["case"]==f"{g}_{c}"],key=lambda x:float(x["r"]))
        r=np.array([float(x["r"]) for x in rr]); q=np.array([ratio(x) for x in rr])
        twin.plot(r,np.degrees(np.unwrap(np.angle(q))),color=colors[c],ls="--",alpha=.75)
    twin.set_ylabel("phase(v/u) [deg]"); twin.grid(False)
ax[0,0].legend(frameon=False,ncol=4)
fig.suptitle("Incident field across roughness band r/δ ∈ [284,324]",fontsize=15)
fig.savefig(root/"roughness_band_edges.png",dpi=260); plt.close(fig)

# Scattered complex amplitudes and window stability
sr=read(root/"scattered_amplitudes.csv"); wr=read(root/"window_amplitudes.csv")
fig,ax=plt.subplots(2,2,figsize=(12,9),layout="constrained")
for gi,g in enumerate(groups):
    for c in cases:
        x=next(r for r in sr if r["group"]==g and r["case"]==c and abs(float(r["r"])-348)<1e-8)
        vals=[(zc(x,"wall"),"wall"),(zc(x,"volume"),"volume"),(zc(x,"total"),"total")]
        for val,label in vals:
            ax[gi,0].plot([0,val.real],[0,val.imag],color=colors[c],lw=1.4)
            ax[gi,0].scatter([val.real],[val.imag],color=colors[c],s=24)
            ax[gi,0].text(val.real,val.imag,f"{c}-{label}",fontsize=7)
        q=sorted([r for r in wr if r["group"]==g and r["case"]==c and r["component"]=="total"],key=lambda x:float(x["window_center"]))
        ax[gi,1].plot([float(r["window_center"]) for r in q],[float(r["amplitude"]) for r in q],color=colors[c],label=c)
    ax[gi,0].axhline(0,color=".6",lw=.7); ax[gi,0].axvline(0,color=".6",lw=.7)
    ax[gi,0].set_aspect("equal","box"); ax[gi,0].set_title(f"{g}: A at r*=348")
    ax[gi,0].set_xlabel("Re A"); ax[gi,0].set_ylabel("Im A")
    ax[gi,1].set_title(f"{g}: total amplitude after window foldback")
    ax[gi,1].set_xlabel("window center r/δ"); ax[gi,1].set_ylabel("|A_tot|")
    ax[gi,1].legend(frameon=False,ncol=4)
fig.suptitle("Type-I scattered amplitude comparison",fontsize=15)
fig.savefig(root/"scattered_amplitude_comparison.png",dpi=260); plt.close(fig)

# Summary table
summary=[]
for g in groups:
    er=read(root/f"incident_edge_{g}.csv")
    def ev(c):
        r=next(x for x in er if x["case"]==f"{g}_{c}" and abs(float(x["r"])-304)<1e-8)
        return np.array([zc(r,"ur"),zc(r,"vr")]),r
    a,_=ev("A")
    for c in cases:
        b,r=ev(c)
        x=next(q for q in sr if q["group"]==g and q["case"]==c and abs(float(q["r"])-348)<1e-8)
        q=sorted([q for q in wr if q["group"]==g and q["case"]==c and q["component"]=="total"],key=lambda x:float(x["window_center"]))
        amps=np.array([float(z["amplitude"]) for z in q])
        summary.append(dict(group=g,case=c,edge_norm=np.linalg.norm(b),
            edge_match_residual=np.linalg.norm(b-a)/np.linalg.norm(a),
            ratio_abs=abs(b[1]/b[0]),ratio_phase_deg=np.degrees(np.angle(b[1]/b[0])),
            A348_total=x["total_abs"],A348_wall=x["wall_abs"],A348_volume=x["volume_abs"],
            A348_phase_deg=x["total_phase_deg"],window_min=amps.min(),window_max=amps.max(),
            window_relative_span=(amps.max()-amps.min())/max(amps.mean(),1e-300)))
with (root/"case_summary.csv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(summary[0])); w.writeheader(); w.writerows(summary)
print("wrote",root)
for x in summary: print(x["group"],x["case"],"match",f'{x["edge_match_residual"]:.4f}',"A348",f'{float(x["A348_total"]):.4e}')

