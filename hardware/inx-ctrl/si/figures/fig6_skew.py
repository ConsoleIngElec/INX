"""Figure 6 - ESTIMATION du décalage P-N (skew intra-paire) des paires HDMI et CSI de l'INX-CTRL.

Question : P et N arrivent-ils en même temps, en comptant la carte ET le boîtier du FPGA ?
ATTENTION : la partie « pistes » utilise la règle (écart de longueur) × Tpd. La figure 10 (trajet réel de HDMI_CLK
simulé en 3D) montre que cette règle SURESTIME le décalage d'une paire couplée (+17,7 ps estimés, +3,5 ps simulés).
Cette figure sert d'ordre de grandeur et de majorant ; les valeurs simulées de trajet priment.
Chaque contribution est CALCULÉE, rien n'est recopié à la main :
  1. Pistes : longueurs P et N lues dans le fichier PCB KiCad (segments par net), multipliées par le
     temps de propagation d'une piste seule AVEC vernis calculé par Elmer (coupe.py, pistes à 10 mm).
  2. Boîtier CSGA225 : [Define Package Model] du fichier IBIS Vivado ; instant à 50 % d'un échelon à
     travers R, L série et C/2 aux deux bouts, entre 50 Ω et 50 Ω (même méthode que ibis/pkg_skew.py).
  3. ESD TPD4E02B04 (HDMI seulement) : ΔCL max 0,07 pF (fiche TI), retard Zodd·ΔC/2, Zodd par Elmer ;
     compté au pire cas.
Totaux : HDMI = |pistes + boîtier| + ESD ; CSI = |pistes + boîtier| (pas d'ESD sur les paires CSI).
Limites :
  HDMI : 0,15 Tbit au connecteur source (HDMI 1.4, TP1), Tbit = 1/742,5 Mbit/s (720p60).
  CSI  : UI/50 pour toute la liaison (règle TI de mode de conversion), UI = 1/445,5 Mbit/s
         (AR0144 : 74,25 MHz × 12 bits / 2 voies). Budget choisi pour l'INX-CTRL : 1/3, soit UI/150
         (le reste pour INX-CAM et la nappe FFC).
Mode commun : |Scd21| = |sin(π f Δt)| pour un retard pur Δt entre P et N (paramètres S en mode mixte).

Usage (depuis hardware/inx-ctrl/si/figures) :
  python fig6_skew.py --pcb "..\\..\\kicad\\la carte de contrôle FPGA.kicad_pcb" --ibis ..\\ibis\\impl_1.ibs
Sortie : fig6_skew.png
"""
import argparse, math, os, re, subprocess, sys
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

ICI = os.path.dirname(os.path.abspath(__file__)); COUPE = os.path.join(ICI, '..', 'coupe')
p = argparse.ArgumentParser()
p.add_argument('--pcb', required=True); p.add_argument('--ibis', default=os.path.join(ICI, '..', 'ibis', 'impl_1.ibs'))
p.add_argument('--debit_hdmi', type=float, default=742.5e6); p.add_argument('--debit_csi', type=float, default=445.5e6)
a = p.parse_args()
HDMI = {'HDMI_CLK': ('H1', 'G1'), 'HDMI_D0': ('K1', 'J1'), 'HDMI_D1': ('M1', 'L1'), 'HDMI_D2': ('P1', 'N1')}   # XDC
CSI = {'CSI_CLK': ('B13', 'B14'), 'CSI_D0': ('C15', 'B15'), 'CSI_D1': ('C13', 'C14')}                        # XDC

# 1. Longueurs dans le PCB
s = open(a.pcb, encoding='utf-8').read()
nets = {int(i): n for i, n in re.findall(r'\(net (\d+) "([^"]*)"\)', s)}
L = {}
for m in re.finditer(r'\(segment\s+\(start ([-\d.]+) ([-\d.]+)\)\s+\(end ([-\d.]+) ([-\d.]+)\).*?\(net (\d+)\)', s, re.S):
    x1, y1, x2, y2, n = m.groups(); n = nets[int(n)]
    L[n] = L.get(n, 0) + math.hypot(float(x2) - float(x1), float(y2) - float(y1))
if '(arc' in s: sys.exit('Le PCB contient des arcs : ajouter leur longueur au script avant de conclure.')

# Tpd et Zodd par Elmer
def elmer(*args):
    r = subprocess.run([sys.executable, 'coupe.py', '--raffinement', '2', *args], cwd=COUPE, capture_output=True, text=True)
    if r.returncode: print(r.stdout, r.stderr); sys.exit('coupe.py a échoué')
    return r.stdout
tpd = float(re.search(r'Zeven.*?Tpd = ([\d.]+)', elmer('--S', '10', '--X', '16', '--dossier', 'skew_seule')).group(1))
zodd = float(re.search(r'Zodd\s*=\s*([\d.]+)', elmer('--dossier', 'skew_paire')).group(1))

# 2. Boîtier FPGA
Lb = open(a.ibis, encoding='latin-1').read().splitlines()
def matrice(nom):
    k = next(i for i, l in enumerate(Lb) if l.startswith('[' + nom + ' Matrix]')); M = {}; row = None
    for l in Lb[k+1:]:
        if l.startswith('[') and not l.startswith(('[Row]', '[Bandwidth]')): break
        if l.startswith('[Row]'): row = l.split()[1]; continue
        q = l.split()
        if row and not l.startswith('|'):
            if len(q) == 2: M[(row, q[0])] = float(q[1])
            elif len(q) == 1: M[(row, row)] = float(q[0])
    return M
Rm, Lm, Cm = matrice('Resistance'), matrice('Inductance'), matrice('Capacitance')
def t50(b, dt=0.05e-12, T=600e-12):
    r_, l_, c_ = Rm.get((b, b), 0), Lm[(b, b)], Cm[(b, b)]; v1 = v2 = i = t = 0.0
    while t < T:
        v1 += ((1 - v1)/50 - i)/(c_/2)*dt; i += (v1 - v2 - r_*i)/l_*dt; v2 += (i - v2/50)/(c_/2)*dt; t += dt
        if v2 >= 0.25: return t*1e12
esd = zodd*0.07e-12/2*1e12
scd = lambda dt, f=1e9: 20*math.log10(max(abs(math.sin(math.pi*f*dt*1e-12)), 1e-12))
lim_h = 0.15e12/a.debit_hdmi; ui_c = 1e12/a.debit_csi; lim_c, bud_c = ui_c/50, ui_c/150

def bilan(groupe, avec_esd):
    out = []
    for nom, (bp, bn) in groupe.items():
        lp, ln = L[nom + '_P'], L[nom + '_N']; pis = (lp - ln)*tpd; pk = t50(bp) - t50(bn)
        e = esd if avec_esd else 0.0; tot = abs(pis + pk) + e
        out.append(dict(nom=nom, lp=lp, ln=ln, pis=pis, pk=pk, esd=e, tot=tot, scd=scd(tot)))
        print(f"{nom:9s} P {lp:6.2f} N {ln:6.2f} mm  pistes {pis:+6.2f}  boîtier {pk:+6.2f}  ESD ±{e:.2f}  "
              f"total {tot:5.2f} ps  |Scd21| 1 GHz {scd(tot):6.1f} dB")
    return out
print(f"Elmer : Tpd piste seule avec vernis = {tpd:.4f} ps/mm ; Zodd = {zodd:.3f} ohm ; ESD Zodd·ΔC/2 = {esd:.2f} ps")
H, C = bilan(HDMI, True), bilan(CSI, False)

fig = plt.figure(figsize=(13, 10)); gs = fig.add_gridspec(3, 2, height_ratios=[3, 3, 1.45])
ax = [[fig.add_subplot(gs[i, j]) for j in (0, 1)] for i in (0, 1)]; at = fig.add_subplot(gs[2, :]); at.axis('off')
for k, (R, lim, titre, lab_lim) in enumerate(((H, lim_h, 'HDMI', f'limite 0,15 Tbit = {lim_h:.0f} ps'),
                                              (C, bud_c, 'CSI', f'budget INX-CTRL UI/150 = {bud_c:.1f} ps'))):
    x = np.arange(len(R)); w = 0.2
    cols = [('pis', 'pistes (PCB)', 'tab:blue'), ('pk', 'boîtier BGA (IBIS)', 'tab:orange'),
            ('esd', 'ESD (pire cas)', 'tab:purple'), ('tot', 'total pire cas', 'k')]
    for j, (key, lab, c) in enumerate(cols):
        ax[k][0].bar(x + (j - 1.5)*w, [r_[key] for r_ in R], w, color=c, label=lab)
    ax[k][0].axhline(0, color='k', lw=0.8); ax[k][0].set_xticks(x, [r_['nom'] for r_ in R]); ax[k][0].grid(axis='y', alpha=0.4)
    ax[k][0].set_ylabel('écart P - N (ps)'); ax[k][0].legend(fontsize=8); ax[k][0].set_title(f'{titre} : contributions (le boîtier et les méandres se compensent)', fontsize=10)
    tots = [r_['tot'] for r_ in R]
    ax[k][1].bar(x, tots, 0.5, color='tab:green'); ax[k][1].axhline(lim, color='tab:red', lw=2, label=lab_lim)
    if titre == 'CSI': ax[k][1].axhline(lim_c, color='tab:red', lw=1, ls='--', label=f'liaison complète UI/50 = {lim_c:.1f} ps')
    for i, t_ in enumerate(tots): ax[k][1].text(i, t_ + lim*0.02, f'{t_:.1f} ps\n{t_/lim*100:.0f} %', ha='center', fontsize=9)
    ax[k][1].set_xticks(x, [r_['nom'] for r_ in R]); ax[k][1].set_ylim(0, (lim_c if titre == 'CSI' else lim)*1.15)
    ax[k][1].set_ylabel('skew total au pire cas (ps)'); ax[k][1].grid(axis='y', alpha=0.4); ax[k][1].legend(fontsize=8, loc='center right')
    ax[k][1].set_title(f'{titre} : total comparé à la limite', fontsize=10)
okh = max(r_['tot'] for r_ in H) < lim_h; okc = max(r_['tot'] for r_ in C) < bud_c; ok = okh and okc
ph = max(H, key=lambda r_: r_['tot']); pc = max(C, key=lambda r_: r_['tot'])
txt = (f"RÉSULTATS : Tpd = {tpd:.3f} ps/mm (Elmer, piste seule avec vernis) ; ESD : {zodd:.2f} Ω × 0,07 pF / 2 = {esd:.2f} ps ; boîtier : IBIS Vivado\n"
       f"  • HDMI : pire paire {ph['nom']} = {ph['tot']:.1f} ps = {ph['tot']/lim_h*100:.1f} % de {lim_h:.0f} ps ; mode commun au pire {max(r_['scd'] for r_ in H):.1f} dB à 1 GHz\n"
       f"  • CSI : pire paire {pc['nom']} = {pc['tot']:.1f} ps = {pc['tot']/bud_c*100:.0f} % du budget INX-CTRL ({bud_c:.1f} ps) et {pc['tot']/lim_c*100:.0f} % de la liaison ({lim_c:.1f} ps)\n"
       f"  • ATTENTION : « pistes » = règle longueur × Tpd, qui surestime (fig. 10 : HDMI_CLK +17,7 ps estimés, +3,5 ps simulés) - ordre de grandeur, pas mesure\n"
       f"CRITÈRES : HDMI < 0,15 Tbit (HDMI 1.4 TP1, {a.debit_hdmi/1e6:g} Mbit/s) ; CSI < UI/150 (1/3 de UI/50, choisi), {a.debit_csi/1e6:g} Mbit/s par voie (AR0144)\n"
       f"CONCLUSION : {'RÉUSSI' if ok else 'ÉCHEC'} - "
       + ("toutes les paires sont sous leur limite ; les écarts restants sont au niveau du plancher de l'ESD (HDMI) ou sous la moitié du budget (CSI)."
          if ok else "au moins une paire dépasse sa limite : corriger sa longueur en comptant le boîtier."))
at.text(0, 1, txt, va='top', fontsize=9.3, bbox=dict(boxstyle='round', fc='#e9f5e9' if ok else '#fbe3e3', ec='grey'))
fig.suptitle('Figure 6 - Skew intra-paire HDMI et CSI : ESTIMATION (règle longueur × Tpd + boîtier + ESD)', fontsize=13, weight='bold')
plt.tight_layout(); plt.savefig(os.path.join(ICI, 'fig6_skew.png'), dpi=140); print('Figure : fig6_skew.png')
