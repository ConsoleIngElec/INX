"""Figure 2 - Validation des outils de simulation (INX-CTRL, intégrité du signal).

Question : peut-on faire confiance aux logiciels utilisés (Elmer 2D, openEMS 3D) ?
Méthode :
  (a) Elmer comparé à une formule publiée : microruban seul, Hammerstad & Jensen,
      "Accurate Models for Microstrip Computer-Aided Design", IEEE MTT-S 1980.
      Une piste seule est obtenue avec coupe.py en écartant les deux pistes de 10 mm
      (couplage < 0,01 %, vérifié par Zodd ≈ Zeven).
  (b) openEMS (3D, ligne droite) comparé à Elmer (2D) sur la même paire sans vernis,
      cuivre rectangulaire 35 µm : le plateau du TDR doit donner le Zdiff d'Elmer.
Critère choisi : écart < 2 %, soit 5 fois plus petit que la tolérance d'impédance JLCPCB (±10 %).
Une erreur d'outil aussi petite est sans effet sur la conclusion « dans la tolérance / hors tolérance ».

Usage (depuis hardware/inx-ctrl/si/figures) :
  python fig2_validation.py
Il faut : Elmer dans le PATH, gmsh, et le calcul openEMS ../ems/sim_droite_r1.0 déjà fait
(python ems_paire.py --cas droite --L 20, lancé dans ../ems).
Sortie : fig2_validation.png
"""
import math, os, re, subprocess, sys
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

ICI = os.path.dirname(os.path.abspath(__file__))
COUPE = os.path.join(ICI, '..', 'coupe')
EMS = os.path.join(ICI, '..', 'ems')
RAFF = '2'          # raffinement du maillage Elmer (convergé : écart < 0,03 % entre ×1 et ×2)

# ---------- (a) Hammerstad & Jensen, avec correction d'épaisseur (même article) ----------
def hj_base(u, er):
    f = 6 + (2*math.pi - 6)*math.exp(-(30.666/u)**0.7528)
    Z = 60*math.log(f/u + math.sqrt(1 + 4/u**2))
    a = 1 + math.log((u**4 + (u/52)**2)/(u**4 + 0.432))/49 + math.log(1 + (u/18.1)**3)/18.7
    b = 0.564*((er - 0.9)/(er + 3))**0.053
    return Z, (er + 1)/2 + (er - 1)/2*(1 + 10/u)**(-a*b)

def hj(W, H, T, er):
    u, t = W/H, T/H
    coth = lambda x: 1/math.tanh(x)
    du1 = t/math.pi*math.log(1 + 4*math.e/(t*coth(math.sqrt(6.517*u))**2))
    dur = 0.5*(1 + 1/math.cosh(math.sqrt(er - 1)))*du1
    Z01, _ = hj_base(u + du1, 1); Z0r, eer = hj_base(u + dur, er)
    return Z0r/math.sqrt(eer), eer*(Z01/Z0r)**2      # Z0, eps_eff

# ---------- Elmer : lance coupe.py et lit sa sortie ----------
def elmer(*args):
    r = subprocess.run([sys.executable, 'coupe.py', '--raffinement', RAFF, *args],
                       cwd=COUPE, capture_output=True, text=True)
    if r.returncode: print(r.stdout, r.stderr); sys.exit('coupe.py a échoué')
    zo, eo = map(float, re.search(r'Zodd\s*=\s*([\d.]+) ohm\s+eps_eff = ([\d.]+)', r.stdout).groups())
    ze, ee = map(float, re.search(r'Zeven\s*=\s*([\d.]+) ohm\s+eps_eff = ([\d.]+)', r.stdout).groups())
    return zo, eo, ze, ee

W, H, er = 0.219, 0.2064, 4.1      # mm, mm, - (PCB, JLC04161H-3313A, JLC Capabilities)
lignes = []                        # (nom, référence, Elmer)
for T in (0.002, 0.035):
    Zhj, ehj = hj(W, H, T, er)
    zo, eo, ze, ee = elmer('--T', str(T), '--vernis', '0', '--dtop', '0', '--S', '10', '--X', '16',
                           '--dossier', f'valid_seule_T{T}')
    couplage = abs(zo - ze)/ze*100
    print(f"Piste seule T={T} mm : H-J Z0={Zhj:.3f} eps={ehj:.4f} | Elmer Z0={ze:.3f} eps={ee:.4f} "
          f"(couplage résiduel {couplage:.3f} %)")
    lignes.append((f'Z0 piste seule\nT = {T*1000:g} µm', 'Hammerstad-Jensen', Zhj, 'Elmer 2D', ze))

# ---------- (b) openEMS ligne droite comparé à Elmer, paire sans vernis ----------
zo, eo, ze, ee = elmer('--T', '0.035', '--vernis', '0', '--dtop', '0', '--dossier', 'valid_paire_nue')
Zd_elmer = 2*zo
print(f"Paire nue T=35 µm : Elmer Zdiff={Zd_elmer:.3f} ohm (Zodd {zo:.3f}, Zeven {ze:.3f})")

sys.argv = ['x']                                         # ems_paire.py lit ses options à l'import
src = open(os.path.join(EMS, 'ems_paire.py'), encoding='utf-8').read()
exec("import numpy as np\ndef tdr" + src.split("def tdr")[1].split("if __name__")[0])
z = np.load(os.path.join(EMS, 'sim_droite_r1.0', 'sparam.npz'))
t, Z = tdr(z['f'], z['Sdd11'], 100, 60e-12)
plat = (t > 60e-12) & (t < 180e-12)                      # milieu de la ligne de 20 mm (TD ≈ 105 ps aller)
Zd_ems = Z[plat].mean()
print(f"openEMS ligne droite : plateau TDR = {Zd_ems:.3f} ohm (min {Z[plat].min():.3f}, max {Z[plat].max():.3f})")
lignes.append(('Zdiff paire nue\nT = 35 µm', 'Elmer 2D', Zd_elmer, 'openEMS 3D', Zd_ems))

# ---------- Figure ----------
fig = plt.figure(figsize=(12, 7))
gs = fig.add_gridspec(2, 2, height_ratios=[3, 0.9])
a1 = fig.add_subplot(gs[0, 0]); a2 = fig.add_subplot(gs[0, 1]); at = fig.add_subplot(gs[1, :]); at.axis('off')

ecarts = [(e - r)/r*100 for (_, _, r, _, e) in lignes]
x = np.arange(len(lignes))
a1.axhspan(-2, 2, color='tab:green', alpha=0.15, label='critère ±2 %')
a1.bar(x, ecarts, color=['tab:blue', 'tab:blue', 'tab:orange'], width=0.5)
for i, (e, l) in enumerate(zip(ecarts, lignes)):
    a1.text(i, e + (0.12 if e >= 0 else -0.12), f'{e:+.2f} %', ha='center', va='bottom' if e >= 0 else 'top', fontsize=10)
a1.axhline(0, color='k', lw=0.8)
court = {'Hammerstad-Jensen': 'H-J', 'Elmer 2D': 'Elmer', 'openEMS 3D': 'openEMS'}
a1.set_xticks(x, [f"{n}\n{court[o]} / {court[r]}" for (n, r, _, o, _) in lignes], fontsize=8.5)
a1.set_ylim(-3, 3); a1.set_ylabel('écart (%)'); a1.grid(axis='y', alpha=0.4); a1.legend(loc='lower left', fontsize=8)
a1.set_title("Écart de l'outil par rapport à la référence")

a2.plot(t*1e12, Z, 'tab:orange', label='openEMS 3D : TDR de la ligne droite (front 60 ps)')
a2.axhline(Zd_elmer, color='tab:blue', ls='--', label=f'Elmer 2D : Zdiff = {Zd_elmer:.2f} Ω')
a2.axvspan(60, 180, color='grey', alpha=0.15, label='zone moyennée (plateau)')
a2.set_xlim(-50, 350); a2.set_ylim(95, 115); a2.set_xlabel('t (ps)'); a2.set_ylabel('Zdiff (Ω)')
a2.grid(alpha=0.4); a2.legend(fontsize=8, loc='lower center'); a2.set_title('openEMS (3D) contre Elmer (2D), même paire')

ok = all(abs(e) < 2 for e in ecarts)
txt = ("RÉSULTATS\n" + "\n".join(
    f"  • {n.replace(chr(10), ', ')} : {r_n} = {r:.3f} Ω, {o_n} = {o:.3f} Ω  →  écart {e:+.2f} %"
    for (n, r_n, r, o_n, o), e in zip(lignes, ecarts)) +
    "\nCRITÈRE : écart < 2 % (5 fois plus petit que la tolérance de fabrication JLCPCB ±10 %)\n"
    f"CONCLUSION : {'RÉUSSI' if ok else 'ÉCHEC'} - "
    + ("Elmer retrouve la formule publiée, et openEMS retrouve Elmer. Les deux outils sont utilisables pour la carte."
       if ok else "au moins un outil s'écarte trop de sa référence : ne pas utiliser ses résultats."))
at.text(0, 1, txt, va='top', ha='left', fontsize=9.5, family='DejaVu Sans',
        bbox=dict(boxstyle='round', fc='#e9f5e9' if ok else '#fbe3e3', ec='grey'))
fig.suptitle('Figure 2 - Validation des outils : Elmer (2D) et openEMS (3D)', fontsize=13, weight='bold')
plt.tight_layout(); plt.savefig(os.path.join(ICI, 'fig2_validation.png'), dpi=140)
print('Figure : fig2_validation.png')
