"""Validation de la chaîne Gmsh+Elmer sur un cas de référence publié :
microruban seul, cuivre quasi nul, formules de Hammerstad & Jensen (IEEE MTT-S 1980),
précision annoncée par les auteurs : Z0 mieux que 0,01 % (W/H), eps_eff mieux que 0,2 %."""
import math, subprocess, sys
er=4.1; W=0.219; H=0.2064; u=W/H
f=6+(2*math.pi-6)*math.exp(-(30.666/u)**0.7528)
Z01=60*math.log(f/u+math.sqrt(1+4/u**2))
a=1+math.log((u**4+(u/52)**2)/(u**4+0.432))/49+math.log(1+(u/18.1)**3)/18.7
b=0.564*((er-0.9)/(er+3))**0.053
ee=(er+1)/2+(er-1)/2*(1+10/u)**(-a*b)
print(f"Hammerstad-Jensen : Z0 = {Z01/math.sqrt(ee):.3f} ohm, eps_eff = {ee:.4f}")

# Correction d'épaisseur de Hammerstad & Jensen (même article) pour t = 0,002 mm
t=0.002/H
def hj(u,er):
    f=6+(2*math.pi-6)*math.exp(-(30.666/u)**0.7528); Z=60*math.log(f/u+math.sqrt(1+4/u**2))
    a=1+math.log((u**4+(u/52)**2)/(u**4+0.432))/49+math.log(1+(u/18.1)**3)/18.7
    b=0.564*((er-0.9)/(er+3))**0.053; ee=(er+1)/2+(er-1)/2*(1+10/u)**(-a*b); return Z,ee
coth=lambda x: 1/math.tanh(x)
du1=t/math.pi*math.log(1+4*math.e/(t*coth(math.sqrt(6.517*u))**2)); dur=0.5*(1+1/math.cosh(math.sqrt(er-1)))*du1
Z01,_=hj(u+du1,1); Z0r,eer=hj(u+dur,er)
Z=Z0r/math.sqrt(eer); ee=eer*(Z01/Z0r)**2
print(f"Hammerstad-Jensen avec t=0,002 mm : Z0 = {Z:.3f} ohm, eps_eff = {ee:.4f}")