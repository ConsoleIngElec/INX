"""Figure 9 - Méandre de HDMI_CLK_N (3 bosses, hauteur 0,504 mm) simulé en 3D (openEMS).

Questions :
  1. Les bosses abîment-elles l'impédance vue par le vrai front du FPGA ?  -> TDR (front IBIS et front 60 ps)
  2. Les bosses ajoutent-elles bien le retard prévu sur N ?                -> |Scd21| mesuré comparé à la formule
     Dans le modèle, P est droite et N porte les bosses : le méandre crée donc volontairement un décalage
     Δt = (longueur ajoutée) × Tpd. Pour un retard pur, |Scd21| = |sin(π f Δt)| (paramètres S en mode mixte).
     Si la simulation 3D retrouve cette courbe, le retard ajouté par les bosses est celui qu'on a calculé.
Critères : (1) Zdiff dans 100 Ω ±10 % avec le front IBIS ; (2) écart |Scd21| simulé / formule < 1 dB à 0,37 et 1 GHz.
Limites : modèle sans vernis, maillage ×1 ; la longueur ajoutée et Tpd sont ceux de meandre.py et d'Elmer.

Usage (depuis hardware/inx-ctrl/si/figures) :
  python fig9_meandre.py --ibis ..\\ibis\\impl_1.ibs
Il faut, dans ../ems : sim_droite_r1.0 (--cas droite --L 20) et sim_bosse_r1.0 (--cas bosse --L 20).
Sortie : fig9_meandre.png
"""
import argparse, os, re, sys, math
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

ICI = os.path.dirname(os.path.abspath(__file__)); EMS = os.path.join(ICI, '..', 'ems')
p = argparse.ArgumentParser(); p.add_argument('--ibis', default=os.path.join(ICI, '..', 'ibis', 'impl_1.ibs'))
p.add_argument('--ajout', type=float, default=2.3211)      # mm, longueur ajoutée sur N (meandre.py / ems_paire.py)
p.add_argument('--tpd', type=float, default=5.6384)        # ps/mm, piste seule SANS vernis, cuivre 35 µm (Elmer, comme le modèle 3D)
a = p.parse_args()

sys.argv = ['x']; src = open(os.path.join(EMS, 'ems_paire.py'), encoding='utf-8').read()
exec("import numpy as np\ndef tdr" + src.split("def tdr")[1].split("if __name__")[0])

def front_ibis(f):                                           # même lecture que fig3_tdr_via.py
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
    t, v = np.array(T).T; return t, (v - v[0])/(v[-1] - v[0])
te, ee = front_ibis(a.ibis)
def passage(x): k = np.argmax(ee >= x); return te[k-1] + (x - ee[k-1])*(te[k] - te[k-1])/(ee[k] - ee[k-1])
def tdr_ibis(f, S11, Zref=100.0):
    t, Z = tdr(f, S11, Zref, 20e-12); rho = (Z - Zref)/(Z + Zref); dt = t[1] - t[0]
    tg = np.arange(te[0], te[-1], dt); de = np.gradient(np.interp(tg, te, ee), dt)*dt
    r = np.convolve(rho - rho[0], de)[:len(t)] + rho[0]*np.sum(de)
    return t + tg[0] - passage(.5), Zref*(1 + r)/(1 - r)

D = {k: np.load(os.path.join(EMS, f'sim_{k}_r1.0', 'sparam.npz')) for k in ('droite', 'bosse')}
fig = plt.figure(figsize=(13, 10)); gs = fig.add_gridspec(3, 2, height_ratios=[3, 3, 1.5])
A = [[fig.add_subplot(gs[i, j]) for j in (0, 1)] for i in (0, 1)]; at = fig.add_subplot(gs[2, :]); at.axis('off')
R = {}
for k, c, lab in (('droite', 'k', 'ligne droite 20 mm (référence)'), ('bosse', 'tab:red', 'même ligne, 3 bosses sur N')):
    f = D[k]['f']; t, Z = tdr_ibis(f, D[k]['Sdd11']); s_ = (t > -1e-9) & (t < 2e-9)
    A[0][0].plot(t[s_]*1e12, Z[s_], c, label=lab)
    t6, Z6 = tdr(f, D[k]['Sdd11'], 100, 60e-12); s6 = (t6 > -50e-12) & (t6 < 350e-12)
    A[0][1].plot(t6[s6]*1e12, Z6[s6], c, label=lab)
    A[1][0].plot(f/1e9, 20*np.log10(np.abs(D[k]['Sdd21'])), c, label=lab)
    pl = (t6 > 40e-12) & (t6 < 200e-12)
    R[k] = dict(zmin=Z[s_].min(), zmax=Z[s_].max(), z6min=Z6[pl].min(), z6max=Z6[pl].max(),
                s21=float(np.interp(1e9, f, 20*np.log10(np.abs(D[k]['Sdd21'])))))
f = D['bosse']['f']; dt = a.ajout*a.tpd*1e-12
scd_sim = 20*np.log10(np.abs(D['bosse']['Scd21'])); scd_th = 20*np.log10(np.abs(np.sin(np.pi*f*dt)) + 1e-12)
A[1][1].plot(f/1e9, scd_sim, 'tab:red', label='simulé (openEMS)'); A[1][1].plot(f/1e9, scd_th, 'k--', label=f'formule |sin(π f Δt)|, Δt = {dt*1e12:.2f} ps')
A[1][1].plot(f/1e9, 20*np.log10(np.abs(D['droite']['Scd21']) + 1e-12), color='grey', lw=0.8, label='ligne droite (P et N égales)')
ecart = [abs(np.interp(fx, f, scd_sim) - np.interp(fx, f, scd_th)) for fx in (371.25e6, 1e9)]
def dt_eq(dossier):                       # retard équivalent tiré de |Scd21| / |Sdd21| = sin(π f Δt)
    z = np.load(os.path.join(EMS, dossier, 'sparam.npz')); ff = z['f']
    return [float(np.arcsin(np.interp(fx, ff, np.abs(z['Scd21']))/np.interp(fx, ff, np.abs(z['Sdd21'])))/np.pi/fx*1e12) for fx in (371.25e6, 1e9, 2e9)]
EQ = {k: dt_eq(k) for k in ('sim_bosse_r1.0', 'sim_bosse_r1.5', 'sim_bosse_Lt1.2_r1.0') if os.path.isdir(os.path.join(EMS, k))}
for k, v in EQ.items(): print(f"{k} : retard équivalent {v[0]:.2f} / {v[1]:.2f} / {v[2]:.2f} ps à 0,37 / 1 / 2 GHz")
for ax in (A[0][0], A[0][1]):
    ax.axhspan(90, 110, color='tab:green', alpha=0.12, label='100 Ω ±10 %'); ax.set_ylim(85, 120)
    ax.set_xlabel('t (ps)'); ax.set_ylabel('Zdiff (Ω)'); ax.grid(alpha=0.4); ax.legend(fontsize=8, loc='lower right')
A[0][0].set_title('TDR avec le front réel du FPGA (IBIS TMDS_33)', fontsize=10); A[0][0].set_xlim(-1000, 2000)
A[0][1].set_title('TDR avec un front de 60 ps (localisation des bosses)', fontsize=10)
A[1][0].set_xlim(0, 3); A[1][0].set_ylim(-1, 0.2); A[1][0].set_xlabel('f (GHz)'); A[1][0].set_ylabel('|Sdd21| (dB)')
A[1][0].grid(alpha=0.4); A[1][0].legend(fontsize=8); A[1][0].set_title('Transmission différentielle', fontsize=10)
A[1][1].set_xlim(0, 3); A[1][1].set_ylim(-60, 0); A[1][1].set_xlabel('f (GHz)'); A[1][1].set_ylabel('|Scd21| (dB)')
A[1][1].grid(alpha=0.4); A[1][1].legend(fontsize=8, loc='lower right'); A[1][1].set_title('Retard ajouté par les bosses : simulation et formule', fontsize=10)
# phrase de vérification : n'affirme que ce qui a été simulé
v1 = 'sim_bosse_r1.0' in EQ and 'sim_bosse_r1.5' in EQ and abs(EQ['sim_bosse_r1.5'][1] - EQ['sim_bosse_r1.0'][1]) < 0.5
v2 = 'sim_bosse_Lt1.2_r1.0' in EQ and abs(EQ['sim_bosse_Lt1.2_r1.0'][1] - EQ['sim_bosse_r1.0'][1]) < 1.5
verif = ("Indépendant du maillage (×1,5 : écart < 0,5 ps). " if v1 else "Maillage ×1,5 : pas encore simulé. ") + \
        ("Pas dû au couplage entre jambes (jambes écartées : même retard). Cause probable (à confirmer) : couplage P/N." if v2
         else "Effet des jambes : pas encore simulé.")
ok1 = 90 <= R['bosse']['zmin'] and R['bosse']['zmax'] <= 110; ok2 = max(ecart) < 1.0; ok = ok1 and ok2
txt = (f"RÉSULTATS (openEMS v0.37.0, maillage ×1, sans vernis)\n"
       f"  • Front IBIS : ligne droite {R['droite']['zmin']:.1f}-{R['droite']['zmax']:.1f} Ω ; avec bosses {R['bosse']['zmin']:.1f}-{R['bosse']['zmax']:.1f} Ω "
       f"(écart sur le sommet {R['bosse']['zmax'] - R['droite']['zmax']:+.1f} Ω) ; front 60 ps : {R['bosse']['z6min']:.1f}-{R['bosse']['z6max']:.1f} Ω "
       f"contre {R['droite']['z6min']:.1f}-{R['droite']['z6max']:.1f} Ω\n"
       f"  • Sdd21 à 1 GHz : {R['bosse']['s21']:.3f} dB (ligne droite {R['droite']['s21']:.3f} dB) ; |Scd21| simulé - formule : "
       f"{ecart[0]:.2f} dB à 371 MHz, {ecart[1]:.2f} dB à 1 GHz\n"
       + "  • Retard équivalent des bosses (|Scd21|/|Sdd21| = sin πfΔt, à 1 GHz) : " + " ; ".join(
           f"{ {'sim_bosse_r1.0': 'maillage ×1', 'sim_bosse_r1.5': 'maillage ×1,5', 'sim_bosse_Lt1.2_r1.0': 'jambes 2× plus écartées'}[k]} {v[1]:.2f} ps" for k, v in EQ.items())
       + f"\n     (calcul longueur × Tpd : {dt*1e12:.2f} ps)\n"
       f"CRITÈRES : Zdiff dans 90-110 Ω avec le front réel ; |Scd21| à moins de 1 dB de la formule (le retard ajouté est bien {dt*1e12:.2f} ps)\n"
       f"CONCLUSION : {'RÉUSSI' if ok else 'ÉCHEC'} - "
       + ("les bosses ne changent pas l'impédance vue par le FPGA et ajoutent exactement le retard calculé ; sur la carte, ce retard compense P (pistes + boîtier)."
          if ok else ("impédance hors tolérance avec le front réel." if not ok1 else f"impédance OK, mais les bosses n'ajoutent que {EQ.get('sim_bosse_r1.0', [0, dt*1e12])[1]/(dt*1e12)*100:.0f} % du retard calculé.\n"
             + "   " + verif + "\n   Ne pas dimensionner un méandre par la seule longueur.")))
at.text(0, 1, txt, va='top', fontsize=8.8, bbox=dict(boxstyle='round', fc='#e9f5e9' if ok else '#fbe3e3', ec='grey'))
fig.suptitle('Figure 9 - Méandre de HDMI_CLK_N (3 bosses de 0,504 mm) simulé en 3D', fontsize=13, weight='bold')
plt.tight_layout(); plt.savefig(os.path.join(ICI, 'fig9_meandre.png'), dpi=140)
print({k: {kk: round(v, 3) for kk, v in R[k].items()} for k in R}, 'écarts Scd21 dB', [round(e, 2) for e in ecart]); print('Figure : fig9_meandre.png')
