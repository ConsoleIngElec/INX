"""Écart P-N dû au boîtier CSGA225, à partir du [Define Package Model] du fichier IBIS Vivado."""
import sys,re,numpy as np
L=open(sys.argv[1]).read().splitlines()
def matrix(name):
    i=next(k for k,l in enumerate(L) if l.startswith('['+name+' Matrix]')); M={}; row=None
    for l in L[i+1:]:
        if l.startswith('[') and not l.startswith('[Row]') and not l.startswith('[Bandwidth]'): break
        if l.startswith('[Row]'): row=l.split()[1]; continue
        p=l.split()
        if row and len(p)==2 and not l.startswith('|'): M[(row,p[0])]=float(p[1]); M[(p[0],row)]=float(p[1])
        elif row and len(p)==1 and not l.startswith('|'):  # banded R, bandwidth 0 -> diagonal
            M[(row,row)]=float(p[0])
    return M
R,Lm,Cm=matrix('Resistance'),matrix('Inductance'),matrix('Capacitance')
pairs={'HDMI_CLK':('H1','G1'),'HDMI_D0':('K1','J1'),'HDMI_D1':('M1','L1'),'HDMI_D2':('P1','N1')}
def step50(r,l,c,dt=0.05e-12,T=600e-12):
    # source idéale 0->1 V + 50 ohms -> R,L série -> C/2 aux deux bouts (Pi) -> charge 50 ohms ; retour : t(50 %) en sortie
    v1=v2=i=0.0; t=0.0; Rs=Rl=50.0; out=[]
    while t<T:
        vs=1.0
        dv1=((vs-v1)/Rs - i)/(c/2); di=(v1-v2-r*i)/l; dv2=(i - v2/Rl)/(c/2)
        v1+=dv1*dt; i+=di*dt; v2+=dv2*dt; t+=dt; out.append((t,v2))
    out=np.array(out); th=0.25  # 50 % de la valeur finale 0,5 V
    k=np.argmax(out[:,1]>=th); return out[k,0]
print(f"{'paire':9s}{'bille':6s}{'R (ohm)':>9s}{'L (nH)':>8s}{'C (pF)':>8s}{'sqrt(LC) ps':>12s}{'t50% ps':>9s}")
res={}
for p,(bp,bn) in pairs.items():
    for b in (bp,bn):
        r,l,c=R.get((b,b),0),Lm[(b,b)],Cm[(b,b)]
        res[b]=(np.sqrt(l*c)*1e12, step50(r,l,c)*1e12)
        print(f"{p:9s}{b:6s}{r:9.4f}{l*1e9:8.3f}{c*1e12:8.3f}{res[b][0]:12.2f}{res[b][1]:9.2f}")
    print(f"   -> écart boîtier {p}: sqrt(LC) {res[bp][0]-res[bn][0]:+.2f} ps ; t50% {res[bp][1]-res[bn][1]:+.2f} ps  (P - N)")
    print(f"      couplage P-N : Lm={Lm.get((bp,bn),0)*1e9:.3f} nH  Cm={Cm.get((bp,bn),0)*1e12:.3f} pF")
