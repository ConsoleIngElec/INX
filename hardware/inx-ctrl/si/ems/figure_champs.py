"""Champs calculés par openEMS (domaine fréquentiel), lus dans les fichiers HDF5 de la simulation.
Usage : python figure_champs.py sim_via_d0_r1.0 [fréquence en Hz, défaut 371.25e6]
Sorties : courants_plans.png (courant de surface sur les 4 faces de In1 GND et In2 +3V3), champ_E_coupe_via.png"""
import sys, os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from openEMS.utilities import HDF5Dump

d = sys.argv[1] if len(sys.argv) > 1 else 'sim_via_d0_r1.0'
fv = float(sys.argv[2]) if len(sys.argv) > 2 else 371.25e6

def lire(nom):
    with HDF5Dump(os.path.join(d, nom + '.h5')) as h:
        m = h.GetMesh(); s = m['scaling']
        x, y, z = (np.asarray(l)/s for l in m['lines'])          # en mm
        for f, F in h.IterFD():
            if abs(f - fv) < 1e6: return x, y, z, np.asarray(F)  # F : (3, Nx, Ny, Nz), complexe
    raise SystemExit(f'fréquence {fv} absente de {nom}')

def reperes(ax):                                    # vias (positions du modèle) pour s'orienter
    for (xc, yc, nom) in ((0, 0.555, 'via P'), (0, -0.555, 'via N'), (0, -1.755, 'via GND')):
        ax.add_patch(plt.Circle((xc, yc), 0.3, fill=False, color='w', lw=1)); ax.text(xc + 0.35, yc, nom, color='w', fontsize=7)

# 1) courant de surface dans les plans : |K| = |n x H| = composantes tangentes de H (Hx, Hy) près de chaque face
faces = (('H_In1_face_haute', 'In1 (GND), face haute : côté des pistes F.Cu'),
         ('H_In1_face_basse', 'In1 (GND), face basse : côté du cœur'),
         ('H_In2_face_haute', 'In2 (+3V3), face haute : côté du cœur'),
         ('H_In2_face_basse', 'In2 (+3V3), face basse : côté des pistes B.Cu'))
data = []
for nom, titre in faces:
    x, y, z, F = lire(nom); K = np.sqrt(np.abs(F[0, :, :, 0])**2 + np.abs(F[1, :, :, 0])**2).T
    data.append((x, y, K, titre))
kmax = max(np.nanmax(K) for _, _, K, _ in data)          # même échelle pour les 4 faces : comparables entre elles

# Mesure chiffrée : courant de retour de la piste P qui traverse une ligne x = x0 sur chaque face.
# La paire va selon x, donc le courant de retour est Kx = ±Hy ; on intègre Hy sur y > 0 (côté de la piste P,
# car les retours de P et de N sont opposés et s'annulent sur toute la largeur).
# Les deux faces d'un plan sont indépendantes si l'épaisseur de peau est plus petite que l'épaisseur du plan :
rho_cu, mu0, t_plan = 1.72e-8, 4e-7*np.pi, 15.2e-6          # ohm.m (cuivre recuit, IEC 60028), H/m, m (JLC 3313A)
delta = np.sqrt(rho_cu/(np.pi*fv*mu0))
print(f"Épaisseur de peau à {fv/1e6:.2f} MHz : {delta*1e6:.2f} µm ; plan interne : {t_plan*1e6:.1f} µm")
X0 = (-3.0, 3.0)                                            # mm : à 3 mm de chaque côté des vias
I = {}
for nom, _ in faces:
    x, y, z, F = lire(nom); s_ = y > 0
    I[nom] = [abs(np.trapezoid(F[1, np.argmin(abs(x - x0)), s_, 0], y[s_]*1e-3)) for x0 in X0]
part = {n: [I[n][k]/sum(I[m][k] for m in I)*100 for k in range(2)] for n in I}
for n in I: print(f"{n:18s} x = -3 mm : {part[n][0]:5.1f} %   x = +3 mm : {part[n][1]:5.1f} %")
ok = (max(part, key=lambda n: part[n][0]) == 'H_In1_face_haute' and
      max(part, key=lambda n: part[n][1]) == 'H_In2_face_basse' and delta < t_plan)

fig, axs = plt.subplots(2, 2, figsize=(13, 11.2))
fig.subplots_adjust(bottom=0.2)
txt = (f"RÉSULTATS (part du courant de retour de la piste P, mesurée à 3 mm de chaque côté des vias, {fv/1e6:.2f} MHz)\n"
       f"  • Côté F.Cu (x = -3 mm) : In1 face haute {part['H_In1_face_haute'][0]:.1f} % ; cavité In1/In2 (faces intérieures) "
       f"{part['H_In1_face_basse'][0]:.1f} % + {part['H_In2_face_haute'][0]:.1f} % ; In2 face basse {part['H_In2_face_basse'][0]:.1f} %\n"
       f"  • Côté B.Cu (x = +3 mm) : In2 face basse {part['H_In2_face_basse'][1]:.1f} % ; cavité In1/In2 "
       f"{part['H_In1_face_basse'][1]:.1f} % + {part['H_In2_face_haute'][1]:.1f} % ; In1 face haute {part['H_In1_face_haute'][1]:.1f} %\n"
       f"  • Épaisseur de peau du cuivre {delta*1e6:.2f} µm < plan {t_plan*1e6:.1f} µm : les deux faces d'un plan portent des courants séparés\n"
       f"CRITÈRE (physique) : de chaque côté, le courant revient surtout sur la face du plan qui regarde la piste\n"
       f"CONCLUSION : {'RÉUSSI' if ok else 'ÉCHEC'} - "
       + ("le retour suit la piste ; au changement de couche, une partie passe par la cavité entre In1 et In2 (courants égaux et opposés)."
          if ok else "le courant de retour ne suit pas la piste : vérifier le modèle."))
fig.text(0.06, 0.02, txt, fontsize=9.5, va='bottom', bbox=dict(boxstyle='round', fc='#e9f5e9' if ok else '#fbe3e3', ec='grey'))
for ax, (x, y, K, titre) in zip(axs.flat, data):
    im = ax.pcolormesh(x, y, K/kmax, norm=LogNorm(vmin=1e-3, vmax=1), cmap='inferno', shading='auto')
    reperes(ax); ax.set_aspect('equal'); ax.set_title(titre, fontsize=10); ax.set_xlabel('x (mm)'); ax.set_ylabel('y (mm)')
    ax.axvline(0, color='c', lw=0.6, ls='--')
    for x0 in X0: ax.axvline(x0, color='lime', lw=0.8, ls=':')     # lignes où le courant est mesuré
    fig.colorbar(im, ax=ax, label='|K| = |n × H| (normalisé, log)')
fig.suptitle(f'Figure 4 - Courant de retour dans les plans à {fv/1e6:.2f} MHz (openEMS, même échelle pour les 4 faces)\n'
             'x < 0 : paire sur F.Cu (au-dessus de In1) ; x > 0 : paire sur B.Cu (sous In2)')
fig.savefig(os.path.join(d, 'courants_plans.png'), dpi=140)

# 2) champ électrique dans la coupe verticale passant par la via P
x, y, z, F = lire('E_coupe_via_P'); E = np.sqrt(np.sum(np.abs(F[:, :, 0, :])**2, axis=0)).T
fig, ax = plt.subplots(figsize=(12, 4.5))
im = ax.pcolormesh(x, z, E/np.nanmax(E), norm=LogNorm(vmin=1e-3, vmax=1), cmap='viridis', shading='auto')
for zz, nm in ((0.0, 'B.Cu'), (0.2414, 'In2 +3V3'), (1.3216, 'In1 GND'), (1.5432, 'F.Cu')):
    ax.axhline(zz, color='w', lw=0.5, ls=':'); ax.text(x.min() + 0.05, zz + 0.02, nm, color='w', fontsize=8)
ax.set_xlabel('x (mm)'); ax.set_ylabel('z (mm)'); ax.set_title(f'|E| dans la coupe verticale à travers la via P, {fv/1e6:.2f} MHz (normalisé, échelle log)')
fig.colorbar(im, ax=ax); fig.savefig(os.path.join(d, 'champ_E_coupe_via.png'), dpi=140, bbox_inches='tight')
print('Figures :', os.path.join(d, 'courants_plans.png'), os.path.join(d, 'champ_E_coupe_via.png'))
