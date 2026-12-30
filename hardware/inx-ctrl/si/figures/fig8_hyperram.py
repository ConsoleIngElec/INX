"""Figure 8 - Budget de temps du bus HyperRAM (S27KS0642, 1,8 V, 166 MHz) de l'INX-CTRL.

Question : les écarts de retard entre DQ[7:0], RWDS et CK, créés par la carte et par les deux boîtiers,
laissent-ils assez de marge dans les fenêtres de la fiche technique ?

Chaque contribution est CALCULÉE :
  1. Pistes : longueurs lues dans le PCB KiCad × Tpd d'une piste seule de 0,15 mm avec vernis (Elmer, coupe.py).
  2. Vias : nombre de vias lu dans le PCB ; chaque via traverse F.Cu -> B.Cu, soit 1,543 mm
     (1,578 - 0,035, empilement JLC04161H-3313A). Son retard n'est pas simulé : il est ENCADRÉ entre
     le vide (3,336 ps/mm) et εr = 4,5 (cœur), soit 1,543 × 3,336 × [1 ; √4,5] ps.
  3. Boîtier FPGA : IBIS Vivado, [Define Package Model] xc7s25_csga225, billes de l'XDC.
  4. Boîtier HyperRAM : IBIS Cypress s27ks0642ga-5j_85c.ibs, colonnes R_pin/L_pin/C_pin.
  Pour les deux boîtiers, même méthode que pkg_skew.py : instant à 50 % d'un échelon à travers R, L série
  et C/2 aux deux bouts, entre 50 Ω et 50 Ω. Seuls les ÉCARTS entre billes servent.

Lecture (la mémoire envoie DQ et RWDS) : écart DQ - RWDS à l'arrivée dans le FPGA.
Écriture (le FPGA envoie DQ et CK) : écart DQ - CK à l'arrivée dans la mémoire (CK = moyenne de CK et CK#).

Fenêtres (fiche S27KS0642, Rev. *F, tableaux 25 et 27, 166 MHz, 1,8 V) :
  lecture  : tDV min = 1,8 ns ;
  écriture : demi-période min 2,7 ns (rapport cyclique 45 %) - tIS 0,6 - tIH 0,6 = 1,5 ns.
Critère choisi : l'étalement (max - min) des écarts doit rester sous 10 % de chaque fenêtre.
Ce n'est pas une règle de la norme : c'est une part du budget réservée à la carte, choisie et écrite ici.

Usage (depuis hardware/inx-ctrl/si/figures) :
  python fig8_hyperram.py --pcb "..\\..\\kicad\\la carte de contrôle FPGA.kicad_pcb" --ibis ..\\ibis\\impl_1.ibs --ibis_mem ..\\ibis\\s27ks0642ga-5j_85c.ibs
Sortie : fig8_hyperram.png
"""
import argparse, math, os, re, subprocess, sys
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

ICI = os.path.dirname(os.path.abspath(__file__)); COUPE = os.path.join(ICI, '..', 'coupe')
p = argparse.ArgumentParser()
p.add_argument('--pcb', required=True)
p.add_argument('--ibis', default=os.path.join(ICI, '..', 'ibis', 'impl_1.ibs'))
p.add_argument('--ibis_mem', default=os.path.join(ICI, '..', 'ibis', 's27ks0642ga-5j_85c.ibs'))
a = p.parse_args()

SIG = ['DQ0', 'DQ1', 'DQ2', 'DQ3', 'DQ4', 'DQ5', 'DQ6', 'DQ7']
BILLE_FPGA = {'RWDS': 'N8', 'DQ0': 'N7', 'DQ1': 'P7', 'DQ2': 'R10', 'DQ3': 'N6', 'DQ4': 'R11',
              'DQ5': 'P6', 'DQ6': 'R5', 'DQ7': 'R6', 'CK': 'R7', 'CK#': 'R8'}          # INX-CTRL.xdc
NET = {**{s: 'HR_' + s for s in SIG}, 'RWDS': 'HR_RWDS', 'CK': 'HR_CK_P', 'CK#': 'HR_CK_N'}

def t50(r, l, c, dt=0.05e-12, T=600e-12):
    v1 = v2 = i = 0.0; t = 0.0
    while t < T:
        v1 += ((1.0 - v1)/50 - i)/(c/2)*dt; i += (v1 - v2 - r*i)/l*dt; v2 += (i - v2/50)/(c/2)*dt; t += dt
        if v2 >= 0.25: return t*1e12
    raise SystemExit('échelon trop lent')

# Boîtier FPGA (matrices du [Define Package Model])
L = open(a.ibis, encoding='latin-1').read().splitlines()
def matrice(nom):
    k = next(i for i, l in enumerate(L) if l.startswith('[' + nom + ' Matrix]')); M = {}; row = None
    for l in L[k+1:]:
        if l.startswith('[') and not l.startswith(('[Row]', '[Bandwidth]')): break
        if l.startswith('[Row]'): row = l.split()[1]; continue
        q = l.split()
        if row and not l.startswith('|'):
            if len(q) == 2: M[(row, q[0])] = float(q[1])
            elif len(q) == 1: M[(row, row)] = float(q[0])
    return M
Rm, Lm, Cm = matrice('Resistance'), matrice('Inductance'), matrice('Capacitance')
pf = {s: t50(Rm.get((b, b), 0), Lm[(b, b)], Cm[(b, b)]) for s, b in BILLE_FPGA.items()}

# Boîtier HyperRAM ([Pin] R_pin L_pin C_pin)
u = {'m': 1e-3, 'n': 1e-9, 'p': 1e-12}; val = lambda x: float(x[:-1])*u[x[-1]]
txt = open(a.ibis_mem, encoding='latin-1').read(); pm = {}
for m in re.finditer(r'^[A-E]\d\s+(\S+)\s+\S+\s+([\d.]+m)\s+([\d.]+n)\s+([\d.]+p)\s*$', txt, re.M):
    pm[m.group(1)] = t50(val(m.group(2)), val(m.group(3)), val(m.group(4)))

# PCB : longueurs et vias
s = open(a.pcb, encoding='utf-8').read()
nets = {int(i): n for i, n in re.findall(r'\(net (\d+) "([^"]*)"\)', s)}
long_, nv = {}, {}
for m in re.finditer(r'\(segment\s+\(start ([-\d.]+) ([-\d.]+)\)\s+\(end ([-\d.]+) ([-\d.]+)\).*?\(net (\d+)\)', s, re.S):
    x1, y1, x2, y2, n = m.groups(); n = nets[int(n)]
    long_[n] = long_.get(n, 0) + math.hypot(float(x2) - float(x1), float(y2) - float(y1))
for m in re.finditer(r'\(via\s.*?\(net (\d+)\)', s, re.S):
    n = nets[int(m.group(1))]; nv[n] = nv.get(n, 0) + 1

r = subprocess.run([sys.executable, 'coupe.py', '--raffinement', '2', '--W', '0.15', '--S', '10', '--X', '16',
                    '--dossier', 'hr_seule'], cwd=COUPE, capture_output=True, text=True)
if r.returncode: print(r.stdout, r.stderr); sys.exit('coupe.py a échoué')
tpd = float(re.search(r'Zeven.*?Tpd = ([\d.]+)', r.stdout).group(1))
LV = 1.578 - 0.035; via = (LV*3.336, LV*3.336*math.sqrt(4.5))
print(f"Tpd piste 0,15 mm avec vernis (Elmer) = {tpd:.4f} ps/mm ; via traversante : {via[0]:.1f} à {via[1]:.1f} ps")

def carte(sig):                      # retard carte : [min, max] selon la borne des vias
    b = long_[NET[sig]]*tpd; k = nv.get(NET[sig], 0); return (b + k*via[0], b + k*via[1])
ck_b = [(carte('CK')[i] + carte('CK#')[i])/2 for i in (0, 1)]
ck_pf, ck_pm = (pf['CK'] + pf['CK#'])/2, (pm['CK'] + pm['CK#'])/2
lec, ecr = {}, {}
for sg in SIG:
    cs, cr = carte(sg), carte('RWDS')
    base = (pm[sg] - pm['RWDS']) + (pf[sg] - pf['RWDS'])
    lec[sg] = sorted((base + cs[0] - cr[1], base + cs[1] - cr[0]))          # intervalle complet
    if nv.get(NET[sg], 0) == nv.get('HR_RWDS', 0):                          # mêmes vias : elles s'annulent
        v0 = base + long_[NET[sg]]*tpd - long_['HR_RWDS']*tpd; lec[sg] = [v0, v0]
    b2 = (pf[sg] - ck_pf) + (pm[sg] - ck_pm)
    ecr[sg] = sorted((b2 + cs[0] - ck_b[0], b2 + cs[1] - ck_b[1]))
    print(f"{sg}: lecture DQ-RWDS {lec[sg][0]:+7.1f} .. {lec[sg][1]:+7.1f} ps | écriture DQ-CK {ecr[sg][0]:+7.1f} .. {ecr[sg][1]:+7.1f} ps")
eta_l = max(v[1] for v in lec.values()) - min(v[0] for v in lec.values())
eta_e = max(v[1] for v in ecr.values()) - min(v[0] for v in ecr.values())
F_L, F_E = 1800.0, 2700.0 - 600 - 600
ok = eta_l < 0.1*F_L and eta_e < 0.1*F_E
print(f"Étalement lecture {eta_l:.1f} ps = {eta_l/F_L*100:.1f} % de {F_L:.0f} ps ; écriture {eta_e:.1f} ps = {eta_e/F_E*100:.1f} % de {F_E:.0f} ps")

fig = plt.figure(figsize=(12, 7)); gs = fig.add_gridspec(2, 2, height_ratios=[3, 0.95])
a1 = fig.add_subplot(gs[0, 0]); a2 = fig.add_subplot(gs[0, 1]); at = fig.add_subplot(gs[1, :]); at.axis('off')
x = np.arange(len(SIG))
for ax, D, ttl, F in ((a1, lec, 'Lecture : DQ - RWDS à l\'arrivée dans le FPGA', F_L),
                      (a2, ecr, 'Écriture : DQ - CK à l\'arrivée dans la HyperRAM', F_E)):
    lo = np.array([D[sg][0] for sg in SIG]); hi = np.array([D[sg][1] for sg in SIG]); mid = (lo + hi)/2
    ax.bar(x, mid, 0.55, color='tab:blue', alpha=0.8)
    ax.errorbar(x, mid, yerr=[mid - lo, hi - mid], fmt='none', ecolor='k', capsize=4, label='encadrement (retard des vias)')
    c0 = (max(hi) + min(lo))/2
    ax.axhspan(c0 - 0.05*F, c0 + 0.05*F, color='tab:green', alpha=0.15, label=f'critère : étalement < 10 % de {F/1000:.1f} ns')
    ax.axhline(0, color='k', lw=0.8); ax.set_xticks(x, SIG); ax.set_ylabel('écart (ps)'); ax.grid(axis='y', alpha=0.4)
    ax.set_title(ttl, fontsize=10); ax.legend(fontsize=8, loc='lower left')
pire_l = max(SIG, key=lambda sg: max(abs(v) for v in lec[sg])); pire_e = max(SIG, key=lambda sg: max(abs(v) for v in ecr[sg]))
txt = (f"RÉSULTATS : Tpd = {tpd:.3f} ps/mm (Elmer, piste 0,15 mm avec vernis) ; via traversante {via[0]:.1f}-{via[1]:.1f} ps ; "
       f"boîtiers FPGA et HyperRAM tirés de leurs fichiers IBIS\n"
       f"  • Lecture : étalement {eta_l:.0f} ps = {eta_l/F_L*100:.1f} % de tDV (1,8 ns) ; pire signal {pire_l} "
       f"({lec[pire_l][0]:+.0f} à {lec[pire_l][1]:+.0f} ps), à comparer aussi à tDSS = ±450 ps propre à la mémoire\n"
       f"  • Écriture : étalement {eta_e:.0f} ps = {eta_e/F_E*100:.1f} % de la fenêtre 2,7 - 0,6 - 0,6 = 1,5 ns ; pire signal {pire_e}\n"
       f"CRITÈRE (choisi) : étalement < 10 % de chaque fenêtre de la fiche technique S27KS0642\n"
       f"CONCLUSION : {'RÉUSSI' if ok else 'ÉCHEC'} - "
       + ("pas de méandre nécessaire sur les DQ ; la marge de lecture côté FPGA reste à prouver (capture dans le VHDL)." if ok
          else "les écarts consomment trop de fenêtre : appairer les DQ en tenant compte des deux boîtiers."))
at.text(0, 1, txt, va='top', fontsize=9.3, bbox=dict(boxstyle='round', fc='#e9f5e9' if ok else '#fbe3e3', ec='grey'))
fig.suptitle('Figure 8 - Bus HyperRAM : écarts de retard (pistes + vias + boîtier FPGA + boîtier HyperRAM)', fontsize=12.5, weight='bold')
plt.tight_layout(); plt.savefig(os.path.join(ICI, 'fig8_hyperram.png'), dpi=140); print('Figure : fig8_hyperram.png')
