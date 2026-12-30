"""Retard dû à une capacité ESD en dérivation sur une ligne adaptée Z (front en rampe 20-80 % = 522 ps, IBIS TMDS_33)."""
import numpy as np
Z=105.343/2          # ohm : impédance de mode impair, Saturn Zdiff(0,219/0,203)=105,343 ohm
tr=522e-12/0.6       # rampe linéaire 0-100 % équivalente à 522 ps entre 20 et 80 %
def t50(C,dt=0.01e-12,T=3e-9):
    # source Z -> noeud avec C -> charge Z (ligne adaptée des deux côtés) : R équivalente Z/2
    v=0.0; t=0.0
    while t<T:
        vs=min(t/tr,1.0); v+=((vs-v)/(Z/2*C) if C>0 else 0)*dt if C>0 else 0; t+=dt
        if C==0: v=vs/1
        if v>=0.5*1.0*1: return t   # vs final =1 ; tension finale noeud = 1 (normalisée)
for C in (0.25e-12,0.33e-12,0.25e-12+0.07e-12):
    print(f"C={C*1e12:.2f} pF : retard t50 = {(t50(C)-t50(0))*1e12:.2f} ps   (formule Z*C/2 = {Z*C/2*1e12:.2f} ps)")
print(f"écart P-N max (dC=0,07 pF) : simulé {(t50(0.32e-12)-t50(0.25e-12))*1e12:.2f} ps ; Z*dC/2 = {Z*0.07e-12/2*1e12:.2f} ps")
