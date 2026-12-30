"""Vue 3D du modèle simulé, lue dans geometrie.xml (fichier écrit par ems_paire.py, format CSXCAD).
Usage : python figure_3d.py sim_via_d1_r1.0      -> sim_via_d1_r1.0/modele_3d.png
Tout ce qui est dessiné vient du fichier : c'est exactement la géométrie donnée à openEMS."""
import sys, os, numpy as np, xml.etree.ElementTree as ET, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

d = sys.argv[1] if len(sys.argv) > 1 else 'sim_via_d1_r1.0'
X0, X1, Y0, Y1 = -2.2, 2.2, -2.6, 2.6                  # fenêtre autour des vias (mm)
root = ET.parse(os.path.join(d, 'geometrie.xml')).getroot()
P = lambda e: np.array([float(e.get(k)) for k in 'XYZ'])

def boite(ax, a, b, coul, alpha=1.0):
    a = np.maximum(a, [X0, Y0, -9]); b = np.minimum(b, [X1, Y1, 9])
    if np.any(a[:2] >= b[:2]): return
    x, y, z = [a[0], b[0]], [a[1], b[1]], [a[2], b[2]]
    f = [[(x[0], y[0], z[0]), (x[1], y[0], z[0]), (x[1], y[1], z[0]), (x[0], y[1], z[0])],
         [(x[0], y[0], z[1]), (x[1], y[0], z[1]), (x[1], y[1], z[1]), (x[0], y[1], z[1])],
         [(x[0], y[0], z[0]), (x[1], y[0], z[0]), (x[1], y[0], z[1]), (x[0], y[0], z[1])],
         [(x[0], y[1], z[0]), (x[1], y[1], z[0]), (x[1], y[1], z[1]), (x[0], y[1], z[1])],
         [(x[0], y[0], z[0]), (x[0], y[1], z[0]), (x[0], y[1], z[1]), (x[0], y[0], z[1])],
         [(x[1], y[0], z[0]), (x[1], y[1], z[0]), (x[1], y[1], z[1]), (x[1], y[0], z[1])]]
    ax.add_collection3d(Poly3DCollection(f, facecolor=coul, edgecolor='k', linewidths=0.2, alpha=alpha))

def cylindre(ax, a, b, r, coul, alpha=1.0, n=24):
    t = np.linspace(0, 2*np.pi, n + 1); cx, cy = a[0], a[1]
    cot = [[(cx + r*np.cos(t[i]), cy + r*np.sin(t[i]), a[2]), (cx + r*np.cos(t[i+1]), cy + r*np.sin(t[i+1]), a[2]),
            (cx + r*np.cos(t[i+1]), cy + r*np.sin(t[i+1]), b[2]), (cx + r*np.cos(t[i]), cy + r*np.sin(t[i]), b[2])] for i in range(n)]
    cap = [[(cx + r*np.cos(u), cy + r*np.sin(u), z) for u in t] for z in (a[2], b[2])]
    ax.add_collection3d(Poly3DCollection(cot + cap, facecolor=coul, edgecolor='none', alpha=alpha))

fig = plt.figure(figsize=(12, 8)); ax = fig.add_subplot(111, projection='3d')
plans = []
for pr in root.find('Properties'):
    prims = pr.find('Primitives'); nom = pr.get('Name', '')
    if prims is None: continue
    for q in prims:
        pts = [P(e) for e in q if e.tag == 'P1'] + [P(e) for e in q if e.tag == 'P2']
        if len(pts) < 2: continue
        a, b = np.minimum(pts[0], pts[1]), np.maximum(pts[0], pts[1])
        if pr.tag == 'Metal':
            if q.tag == 'Box' and (b[0] - a[0]) > 20:          # plans In1 / In2 (toute la largeur)
                plans.append((a[2], b[2]))
                boite(ax, a, b, '#7a8a99', 0.18)
            elif q.tag == 'Box':
                boite(ax, a, b, '#c87533')
            elif q.tag == 'Cylinder':
                cylindre(ax, a, b, float(q.get('Radius')), '#c87533')
        elif pr.tag == 'Material' and q.tag == 'Cylinder':      # anti-pastilles : trous dans les plans
            r = float(q.get('Radius')); t = np.linspace(0, 2*np.pi, 60)
            ax.plot(a[0] + r*np.cos(t), a[1] + r*np.sin(t), (a[2] + b[2])/2, color='k', lw=1.2)
        elif pr.tag == 'LumpedElement' and nom == 'C70':
            boite(ax, a, b, '#2e7d32')
ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1); ax.set_zlim(-0.1, 1.7)
ax.set_box_aspect((X1 - X0, Y1 - Y0, 1.8*1.6))
ax.set_xlabel('x (mm)'); ax.set_ylabel('y (mm)'); ax.set_zlabel('z (mm)'); ax.view_init(elev=24, azim=-58)
ax.set_title('Modèle openEMS lu dans geometrie.xml : paire HDMI_CLK, vias F.Cu → B.Cu\n'
             'cuivre (orange), plans In1 GND et In2 +3V3 (gris), trous des plans (cercles noirs), C70 (vert)', fontsize=10)
fig.savefig(os.path.join(d, 'modele_3d.png'), dpi=140, bbox_inches='tight')
print('Figure :', os.path.join(d, 'modele_3d.png'))
