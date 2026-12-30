"""Temps de montée/descente TMDS_33 extraits du modèle IBIS Vivado (impl_1.ibs)."""
import re, sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
f=sys.argv[1]; L=open(f).read().splitlines()
start=[i for i,l in enumerate(L) if l.startswith('[Model]  TMDS_33_HR_O')][0]
unit={'S':1,'pS':1e-12,'nS':1e-9}
def val(t):
    m=re.match(r'([-\d.eE]+)(pS|nS|S|V|mV)?$',t); x=float(m[1]); u=m[2] or ''
    return x*{'pS':1e-12,'nS':1e-9,'S':1,'V':1,'mV':1e-3,'':1}[u]
def table(key):
    i=next(k for k in range(start,len(L)) if L[k].startswith(key)); rows=[]
    for l in L[i+1:]:
        if l.startswith('[') : break
        p=l.split()
        if p and re.match(r'[\d.]',p[0]): rows.append([val(x) for x in p[:4]])
    return np.array(rows)
def edge(t,v,lo,hi):  # instants de passage par interpolation linéaire
    v0,v1=v[0],v[-1]; out=[]
    for frac in (lo,hi):
        th=v0+frac*(v1-v0); s=np.sign(v1-v0)
        k=np.argmax(s*(v-th)>=0); out.append(t[k-1]+(th-v[k-1])*(t[k]-t[k-1])/(v[k]-v[k-1]))
    return out[1]-out[0]
res={}
fig,ax=plt.subplots(1,2,figsize=(11,4))
for j,(key,name) in enumerate([('[Rising Waveform]','montée'),('[Falling Waveform]','descente')]):
    T=table(key)
    for c,corner in enumerate(['typ','min','max']):
        t,v=T[:,0],T[:,c+1]
        res[(name,corner)]=(v[0],v[-1],edge(t,v,.2,.8),edge(t,v,.1,.9))
        ax[j].plot(t*1e9,v,label=corner)
    ax[j].set_title(f'TMDS_33_HR_O - {name} (50 Ω vers 3,3 V)'); ax[j].set_xlabel('t (ns)'); ax[j].set_ylabel('V (pad)'); ax[j].grid(); ax[j].legend()
plt.tight_layout(); plt.savefig('tmds33_ibis_waveforms.png',dpi=130)
print(f"{'front':9s}{'coin':5s}{'V début':>9s}{'V fin':>8s}{'swing':>8s}{'20-80 %':>10s}{'10-90 %':>10s}")
for (n,c),(a,b,t28,t19) in res.items():
    print(f"{n:9s}{c:5s}{a:9.3f}{b:8.3f}{abs(b-a):8.3f}{t28*1e12:8.0f} ps{t19*1e12:8.0f} ps")
