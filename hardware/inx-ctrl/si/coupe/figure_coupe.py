"""Figure de la coupe 2D : lance coupe.py, puis dessine la coupe maillée et écrit les résultats en dessous.
Usage : python figure_coupe.py --raffinement 2      (mêmes options que coupe.py)
Sortie : coupe_resultats.png"""
import sys, os, re, subprocess
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt, gmsh

args = sys.argv[1:]
dossier = args[args.index('--dossier') + 1] if '--dossier' in args else 'run'
r = subprocess.run([sys.executable, 'coupe.py'] + args, capture_output=True, text=True)
print(r.stdout, r.stderr)
if r.returncode != 0: sys.exit('coupe.py a échoué')
txt = r.stdout.strip().splitlines()
g = dict(re.findall(r'(\w+)=([\d.]+)', txt[0]))               # W, S, H, T lus dans la sortie de coupe.py
W, S, H, T = (float(g[k]) for k in ('W', 'S', 'H', 'T'))
dtop = W - float(re.search(r'sommet ([\d.]+)', txt[0]).group(1))

gmsh.initialize(); gmsh.option.setNumber('General.Terminal', 0)
gmsh.open(os.path.join(dossier, 'coupe.msh'))
tags, xyz, _ = gmsh.model.mesh.getNodes(); P = xyz.reshape(-1, 3)[:, :2]
idx = {t: i for i, t in enumerate(tags)}
fig = plt.figure(figsize=(11, 6.6))
ax = fig.add_axes([0.07, 0.36, 0.9, 0.58])
coul = {1: '#dbe9f6', 2: '#9fd39a', 3: '#2e7d32'}
nom = {1: 'air', 2: 'FR-4 préimprégné 3313', 3: 'vernis épargne'}
for dim, tag in gmsh.model.getPhysicalGroups(2):
    for e in gmsh.model.getEntitiesForPhysicalGroup(dim, tag):
        _, _, nod = gmsh.model.mesh.getElements(2, e)
        tri = np.array([idx[n] for n in nod[0]]).reshape(-1, 6)[:, :3]
        ax.tripcolor(P[:, 0], P[:, 1], tri, facecolors=np.zeros(len(tri)),
                     cmap=matplotlib.colors.ListedColormap([coul[tag]]), edgecolors='#666', linewidth=0.12)
    ax.plot([], [], 's', color=coul[tag], ms=10, label=nom[tag])
gmsh.finalize()
for x0 in (S/2, -S/2 - W):                                   # pistes P (droite) et N (gauche)
    d = dtop / 2
    ax.fill([x0, x0+W, x0+W-d, x0+d], [H, H, H+T, H+T], color='#b87333')
ax.plot([], [], 's', color='#b87333', ms=10, label='cuivre (pistes N et P)')
ax.axhline(0, color='k', lw=2.5); ax.text(0.10, 0.008, 'plan de masse GND (In1.Cu)', fontsize=8)
ax.annotate('', xy=(0.45, H), xytext=(0.45, 0), arrowprops=dict(arrowstyle='<->'))
ax.text(0.46, H/2, f'H = {H} mm', fontsize=9, va='center')
ax.set_xlim(-0.6, 0.65); ax.set_ylim(-0.02, 0.40); ax.set_aspect('equal')
ax.set_xlabel('x (mm)'); ax.set_ylabel('y (mm)'); ax.legend(loc='upper left', fontsize=8)
ax.set_title(f'INX-CTRL – coupe de la paire HDMI : W = {W} mm, S = {S} mm (zoom sur le maillage Gmsh)')
fig.text(0.07, 0.29, 'Résultats Elmer FEM (StatElecSolver, quasi-TEM) – sortie de coupe.py :',
         fontsize=10, weight='bold')
fig.text(0.07, 0.27, '\n'.join(txt), fontsize=9.5, family='monospace', va='top')
fig.savefig('coupe_resultats.png', dpi=150)
print('Figure enregistrée : coupe_resultats.png')