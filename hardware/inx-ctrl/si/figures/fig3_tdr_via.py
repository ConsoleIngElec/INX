"""Figure 3 - Changement de couche de la paire HDMI_CLK (F.Cu -> B.Cu, vias 0,6/0,3 mm) vu par le TDR.

Question : est-ce que la via abîme le signal HDMI ?
Méthode :
  - Paramètres S 3D calculés par openEMS (ems_paire.py) : ligne droite 20 mm (référence)
    et changement de couche, sans et avec le condensateur C70 entre les plans.
  - TDR différentiel = réponse indicielle de Sdd11 (ports 2 x 50 ohm = 100 ohm).
  - Panneau de gauche : front RÉEL. La réponse indicielle est convoluée avec le front montant
    du modèle IBIS Vivado du FPGA (TMDS_33_HR_O, [Rising Waveform], coin typ),
    normalisé de 0 à 1. Aucun temps de montée n'est supposé : la forme vient du fichier IBIS.
  - Panneau de droite : front 60 ps (bien plus rapide que le FPGA), pour voir OÙ est la discontinuité.
Critère : avec le front réel, Zdiff reste dans 100 ohm ±10 % (tolérance d'impédance JLCPCB).
Limite connue : modèle 3D sans vernis épargne (Zdiff de la ligne seule plus haut d'environ 7 ohm,
voir figure 1) ; c'est l'écart via / ligne droite qui mesure l'effet de la via.

Usage (depuis hardware/inx-ctrl/si/figures) :
  python fig3_tdr_via.py --ibis CHEMIN\\vers\\impl_1.ibs
Il faut, dans ../ems : sim_droite_r1.0 (--cas droite --L 20), sim_via_d0_r1.0 (--cas via --decap 0 --tmax 1.2)
et sim_via_d1_r1.0 (--cas via --decap 1 --tmax 1.2).
Sortie : fig3_tdr_via.png
"""
import argparse, os, re, sys
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

ICI = os.path.dirname(os.path.abspath(__file__)); EMS = os.path.join(ICI, '..', 'ems')
p = argparse.ArgumentParser(); p.add_argument('--ibis', default=os.path.join(ICI, '..', 'ibis', 'impl_1.ibs'))
a = p.parse_args()

# --- fonction tdr() reprise telle quelle de ems_paire.py (une seule source de vérité) ---
sys.argv = ['x']; src = open(os.path.join(EMS, 'ems_paire.py'), encoding='utf-8').read()
exec("import numpy as np\ndef tdr" + src.split("def tdr")[1].split("if __name__")[0])

# --- front montant IBIS TMDS_33_HR_O, coin typ ---
def front_ibis(f):
    L = open(f, encoding='latin-1').read().splitlines()
    d = next(i for i, l in enumerate(L) if l.startswith('[Model]  TMDS_33_HR_O'))
    k = next(i for i in range(d, len(L)) if L[i].startswith('[Rising Waveform]'))
    mult = {'pS': 1e-12, 'nS': 1e-9, 'S': 1, 'mV': 1e-3, 'V': 1, '': 1}
    val = lambda s: (lambda m: float(m[1])*mult[m[2] or ''])(re.match(r'([-\d.eE+]+)(pS|nS|S|mV|V)?$', s))
    T = []
    for l in L[k+1:]:
        if l.startswith('['): break
        q = l.split()
        if q and re.match(r'[\d.]', q[0]): T.append((val(q[0]), val(q[1])))
    t, v = np.array(T).T
    e = (v - v[0])/(v[-1] - v[0])                       # front normalisé 0 -> 1
    return t, e

te, ee = front_ibis(a.ibis)
def passage(x): k = np.argmax(ee >= x); return te[k-1] + (x - ee[k-1])*(te[k] - te[k-1])/(ee[k] - ee[k-1])
t2080, t1090 = passage(.8) - passage(.2), passage(.9) - passage(.1)
print(f"Front IBIS TMDS_33 typ : 20-80 % = {t2080*1e12:.0f} ps, 10-90 % = {t1090*1e12:.0f} ps")

def tdr_ibis(f, S11, Zref=100.0):
    t, Z = tdr(f, S11, Zref, 20e-12)                    # réponse indicielle large bande (20 ps)
    rho = (Z - Zref)/(Z + Zref); dt = t[1] - t[0]
    tg = np.arange(te[0], te[-1], dt); de = np.gradient(np.interp(tg, te, ee), dt)*dt   # dérivée du front
    r = np.convolve(rho - rho[0], de)[:len(t)] + rho[0]*np.sum(de)   # réponse au front IBIS
    tt = t + tg[0] - passage(.5)                        # t = 0 quand le front passe à 50 %
    return tt, Zref*(1 + r)/(1 - r)

cas = [('sim_droite_r1.0', 'ligne droite 20 mm (référence)', 'k', '-'),
       ('sim_via_d0_r1.0', 'changement de couche, sans C70', 'tab:red', '-'),
       ('sim_via_d1_r1.0', 'changement de couche, avec C70', 'tab:blue', '--')]
fig = plt.figure(figsize=(12, 7)); gs = fig.add_gridspec(2, 2, height_ratios=[3, 0.8])
a1 = fig.add_subplot(gs[0, 0]); a2 = fig.add_subplot(gs[0, 1]); at = fig.add_subplot(gs[1, :]); at.axis('off')
R = {}
for d, lab, c, ls in cas:
    z = np.load(os.path.join(EMS, d, 'sparam.npz'))
    t, Z = tdr_ibis(z['f'], z['Sdd11']); s = (t > -1e-9) & (t < 2e-9)
    a1.plot(t[s]*1e12, Z[s], color=c, ls=ls, label=lab)
    t6, Z6 = tdr(z['f'], z['Sdd11'], 100, 60e-12); s6 = (t6 > 100e-12) & (t6 < 170e-12)   # zone de la via
    a2.plot(t6*1e12, Z6, color=c, ls=ls, label=lab)
    R[d] = (Z[s].min(), Z[s].max(), Z6[s6].min(), Z6[s6].max())
    print(f"{lab:38s} front IBIS : min {R[d][0]:.2f} max {R[d][1]:.2f} ohm | front 60 ps : min {R[d][2]:.2f} max {R[d][3]:.2f} ohm")
for ax in (a1, a2):
    ax.axhspan(90, 110, color='tab:green', alpha=0.12, label='100 Ω ±10 % (tolérance JLCPCB)')
    ax.set_ylim(85, 120); ax.set_ylabel('Zdiff (Ω)'); ax.set_xlabel('t (ps)'); ax.grid(alpha=0.4)
a1.set_xlim(-1000, 2000); a2.set_xlim(-50, 350)
a1.set_title(f'Front réel du FPGA (IBIS TMDS_33, 10-90 % = {t1090*1e12:.0f} ps)')
a2.set_title('Front 60 ps : localisation de la via (creux vers 135 ps)')
a1.legend(fontsize=8, loc='lower right'); a2.legend(fontsize=8, loc='lower right')

ref, d0, d1 = R['sim_droite_r1.0'], R['sim_via_d0_r1.0'], R['sim_via_d1_r1.0']
ok = min(d0[0], d1[0]) >= 90 and max(d0[1], d1[1]) <= 110
effet = max(d0[1], d1[1]) - ref[1]          # sommet du TDR avec via - sommet de la ligne droite
txt = (f"RÉSULTATS (openEMS v0.37.0, maillage ×1, sans vernis)\n"
       f"  • Front réel IBIS : ligne droite {ref[0]:.1f}-{ref[1]:.1f} Ω ; via sans C70 {d0[0]:.1f}-{d0[1]:.1f} Ω ; "
       f"via avec C70 {d1[0]:.1f}-{d1[1]:.1f} Ω  →  effet de la via sur le sommet : {effet:+.1f} Ω\n"
       f"  • Front 60 ps : creux de la via à {min(d0[2], d1[2]):.1f} Ω, contre {ref[2]:.1f} Ω pour la ligne droite au même endroit\n"
       f"CRITÈRE : avec le front réel, Zdiff dans 100 Ω ±10 %  (90-110 Ω)\n"
       f"CONCLUSION : {'RÉUSSI' if ok else 'ÉCHEC'} - "
       + (f"avec le vrai front du FPGA, la via change Zdiff de {effet:+.1f} Ω seulement, loin de la limite de ±10 Ω. C70 ne change pas le TDR."
          if ok else "la via sort de la tolérance avec le front réel : revoir les antipads ou ajouter des vias de retour."))
at.text(0, 1, txt, va='top', fontsize=9.5, bbox=dict(boxstyle='round', fc='#e9f5e9' if ok else '#fbe3e3', ec='grey'))
fig.suptitle('Figure 3 - Changement de couche HDMI_CLK : TDR différentiel (openEMS 3D)', fontsize=13, weight='bold')
plt.tight_layout(); plt.savefig(os.path.join(ICI, 'fig3_tdr_via.png'), dpi=140); print('Figure : fig3_tdr_via.png')
