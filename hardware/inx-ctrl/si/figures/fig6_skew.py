"""Figure 6 - Bilan du décalage P-N (skew intra-paire) des 4 paires HDMI de l'INX-CTRL.

Question : le décalage entre P et N reste-t-il sous la limite HDMI ?
Chaque contribution est CALCULÉE, rien n'est recopié à la main :
  1. Pistes : longueurs P et N lues dans le fichier PCB KiCad (segments par net),
     multipliées par le temps de propagation d'une piste seule AVEC vernis, calculé par Elmer
     (coupe.py, pistes écartées de 10 mm). Le surplus de longueur d'un méandre est une piste seule.
  2. Boîtier CSGA225 : pkg_skew.py, à partir du [Define Package Model] du fichier IBIS Vivado
     (écart des instants à 50 % entre la bille P et la bille N).
  3. ESD TPD4E02B04 : écart de capacité max entre deux voies ΔCL = 0,07 pF (fiche technique TI),
     retard Zodd·ΔC/2 avec Zodd calculé par Elmer (paire avec vernis). Compté au pire cas (signe défavorable).
Total au pire cas = |pistes + boîtier| + ESD.
Limite : 0,15 Tbit au connecteur source (HDMI 1.4, TP1), avec Tbit = 1/742,5 Mbit/s (720p60, horloge pixel 74,25 MHz).

Usage (depuis hardware/inx-ctrl/si/figures) :
  python fig6_skew.py --pcb CHEMIN\\INX-CTRL.kicad_pcb --ibis CHEMIN\\impl_1.ibs
Sortie : fig6_skew.png
"""
import argparse, math, os, re, subprocess, sys
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

ICI = os.path.dirname(os.path.abspath(__file__)); COUPE = os.path.join(ICI, '..', 'coupe')
p = argparse.ArgumentParser()
p.add_argument('--pcb', required=True); p.add_argument('--ibis', default=os.path.join(ICI, '..', 'ibis', 'impl_1.ibs'))
p.add_argument('--debit', type=float, default=742.5e6)     # bit/s par paire TMDS (720p60)
a = p.parse_args()
PAIRES = ('CLK', 'D0', 'D1', 'D2')

# 1. Longueurs des pistes dans le PCB
s = open(a.pcb, encoding='utf-8').read()
nets = {int(i): n for i, n in re.findall(r'\(net (\d+) "([^"]*)"\)', s)}
L = {}
for m in re.finditer(r'\(segment\s+\(start ([-\d.]+) ([-\d.]+)\)\s+\(end ([-\d.]+) ([-\d.]+)\).*?\(net (\d+)\)', s, re.S):
    x1, y1, x2, y2, n = m.groups(); n = nets[int(n)]
    L[n] = L.get(n, 0) + math.hypot(float(x2) - float(x1), float(y2) - float(y1))
if '(arc' in s: sys.exit('Le PCB contient des arcs : ajouter leur longueur au script avant de conclure.')

# Temps de propagation et Zodd calculés par Elmer
def elmer(*args):
    r = subprocess.run([sys.executable, 'coupe.py', '--raffinement', '2', *args], cwd=COUPE, capture_output=True, text=True)
    if r.returncode: print(r.stdout, r.stderr); sys.exit('coupe.py a échoué')
    return r.stdout
tpd = float(re.search(r'Zeven.*?Tpd = ([\d.]+)', elmer('--S', '10', '--X', '16', '--dossier', 'skew_seule')).group(1))
zodd = float(re.search(r'Zodd\s*=\s*([\d.]+)', elmer('--dossier', 'skew_paire')).group(1))
print(f"Elmer : Tpd piste seule avec vernis = {tpd:.4f} ps/mm ; Zodd paire avec vernis = {zodd:.3f} ohm")

# 2. Boîtier, depuis l'IBIS
r = subprocess.run([sys.executable, os.path.join(ICI, '..', 'ibis', 'pkg_skew.py'), a.ibis], capture_output=True, text=True)
if r.returncode: print(r.stderr); sys.exit('pkg_skew.py a échoué')
pkg = {m[0]: float(m[1]) for m in re.findall(r'écart boîtier HDMI_(\w+):.*?t50% ([-+\d.]+) ps', r.stdout)}

# 3. ESD
dC = 0.07e-12; esd = zodd*dC/2*1e12
Tbit = 1e12/a.debit; lim = 0.15*Tbit

rows = []
for q in PAIRES:
    lp, ln = L[f'HDMI_{q}_P'], L[f'HDMI_{q}_N']
    pis = (lp - ln)*tpd; tot = abs(pis + pkg[q]) + esd
    rows.append((q, lp, ln, pis, pkg[q], esd, tot))
    print(f"HDMI_{q:3s} P {lp:6.2f} mm  N {ln:6.2f} mm  pistes {pis:+6.2f}  boîtier {pkg[q]:+5.2f}  ESD ±{esd:.2f}  "
          f"total {tot:5.2f} ps = {tot/lim*100:4.1f} % de {lim:.0f} ps")

# Figure
fig = plt.figure(figsize=(12, 7)); gs = fig.add_gridspec(2, 2, height_ratios=[3, 0.85])
a1 = fig.add_subplot(gs[0, 0]); a2 = fig.add_subplot(gs[0, 1]); at = fig.add_subplot(gs[1, :]); at.axis('off')
x = np.arange(len(rows)); w = 0.2
for k, (lab, col, c) in enumerate((('pistes (PCB)', 3, 'tab:blue'), ('boîtier BGA (IBIS)', 4, 'tab:orange'),
                                   ('ESD (pire cas)', 5, 'tab:purple'), ('total pire cas', 6, 'k'))):
    v = [r_[col] for r_ in rows]; a1.bar(x + (k - 1.5)*w, v, w, color=c, label=lab)
a1.axhline(0, color='k', lw=0.8); a1.set_xticks(x, [f'HDMI_{r_[0]}' for r_ in rows]); a1.set_ylabel('écart P - N (ps)')
a1.grid(axis='y', alpha=0.4); a1.legend(fontsize=8); a1.set_title('Contributions (le boîtier compense en partie les pistes sur CLK)')

tots = [r_[6] for r_ in rows]
a2.bar(x, tots, 0.5, color='tab:green'); a2.axhline(lim, color='tab:red', lw=2, label=f'limite HDMI 0,15 Tbit = {lim:.0f} ps')
for i, t_ in enumerate(tots): a2.text(i, t_ + 3, f'{t_:.1f} ps\n{t_/lim*100:.1f} %', ha='center', fontsize=9)
a2.set_xticks(x, [f'HDMI_{r_[0]}' for r_ in rows]); a2.set_ylim(0, lim*1.15); a2.set_ylabel('skew total au pire cas (ps)')
a2.grid(axis='y', alpha=0.4); a2.legend(fontsize=9, loc='center right'); a2.set_title('Total comparé à la limite HDMI')

i = int(np.argmax(tots)); ok = max(tots) < lim
txt = (f"RÉSULTATS : Tpd = {tpd:.3f} ps/mm (Elmer, piste seule avec vernis) ; ESD : Zodd·ΔC/2 = {zodd:.2f} Ω × 0,07 pF / 2 = {esd:.2f} ps\n"
       f"  pire paire : HDMI_{rows[i][0]} - pistes {rows[i][3]:+.1f} ps (P {rows[i][1]:.2f} mm, N {rows[i][2]:.2f} mm), "
       f"boîtier {rows[i][4]:+.2f} ps, ESD {esd:.2f} ps  →  {tots[i]:.1f} ps\n"
       f"CRITÈRE : skew < 0,15 Tbit = {lim:.0f} ps (HDMI 1.4 TP1, {a.debit/1e6:g} Mbit/s)\n"
       f"CONCLUSION : {'RÉUSSI' if ok else 'ÉCHEC'} - le pire skew vaut {tots[i]/lim*100:.1f} % de la limite"
       + (" : marge de plus de 10 fois." if tots[i] < lim/10 else "."))
at.text(0, 1, txt, va='top', fontsize=9.5, bbox=dict(boxstyle='round', fc='#e9f5e9' if ok else '#fbe3e3', ec='grey'))
fig.suptitle('Figure 6 - Bilan du skew intra-paire HDMI (pistes + boîtier + ESD)', fontsize=13, weight='bold')
plt.tight_layout(); plt.savefig(os.path.join(ICI, 'fig6_skew.png'), dpi=140); print('Figure : fig6_skew.png')
