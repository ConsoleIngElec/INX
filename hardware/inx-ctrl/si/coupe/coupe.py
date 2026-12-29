#!/usr/bin/env python3
"""
INX-CTRL - Coupe 2D d'une paire différentielle microruban (couche externe), solveur de champ Elmer FEM.

Chaîne : Gmsh (géométrie + maillage) -> ElmerGrid (conversion) -> ElmerSolver (StatElecSolver,
matrice de capacité 2x2) -> post-traitement (Zodd, Zeven, Zdiff, εeff, Tpd).

Méthode (quasi-TEM, sans pertes) :
  - calcul 1 : matériaux réels  -> matrice C   (F/m)
  - calcul 2 : tout en air       -> matrice C0  (F/m)
  - Elmer donne les capacités partielles : Cg (piste -> masse) et Cm (piste -> piste)
  - mode impair : C_o = Cg + 2 Cm ; mode pair : C_e = Cg
  - Z = 1 / (c0 * sqrt(C * C0)) ; eps_eff = C / C0 ; Tpd = sqrt(eps_eff) / c0 ; Zdiff = 2*Zodd

Usage :
  python coupe.py                      # cas de référence : JLC04161H-3313A + paramètres du calculateur JLCPCB
  python coupe.py --vernis 0           # sans vernis (comparaison avec Saturn « Bare PCB »)
  python coupe.py --raffinement 2      # maillage 2x plus fin (étude de convergence)
"""
import argparse, os, subprocess, sys, shutil, math

C0 = 299792458.0          # m/s, vitesse de la lumière (valeur exacte SI)
EPS0 = 8.8541878128e-12   # F/m, permittivité du vide (CODATA 2018)

p = argparse.ArgumentParser()
# --- Géométrie : source entre crochets ---
p.add_argument('--W', type=float, default=0.219)    # mm, largeur piste   [PCB widened.kicad_pcb]
p.add_argument('--S', type=float, default=0.203)    # mm, écart bord à bord [PCB, mesure P/N parallèles]
p.add_argument('--H', type=float, default=0.2064)   # mm, diélectrique L1-L2 [JLC04161H-3313A : 0,1070 + 0,0994]
p.add_argument('--T', type=float, default=0.04064)  # mm, cuivre externe 1 oz fini 1.6 mil [guide calculateur JLCPCB]
p.add_argument('--er', type=float, default=4.1)     # préimprégné 3313 [JLCPCB Capabilities]
# --- Vernis épargne ---
p.add_argument('--vernis', type=int, default=1)      # 1 = avec vernis, 0 = sans (Bare PCB)
# Valeurs du guide du calculateur JLCPCB (« User Guide to the JLCPCB Impedance Calculator »,
# mis à jour le 16/09/2026, tableau « Calculation Parameters Used ») :
p.add_argument('--er_v', type=float, default=3.8)      # Soldermask dielectric constant 3.8
p.add_argument('--t_lam', type=float, default=0.03048) # mm, base soldermask 1.2 mil (sur FR-4 et entre pistes)
p.add_argument('--t_pis', type=float, default=0.01524) # mm, copper-surface soldermask 0.6 mil
p.add_argument('--dtop', type=float, default=0.01778)  # mm, trapèze : sommet = base - 0.7 mil [guide JLCPCB]
# --- Domaine et maillage ---
p.add_argument('--X', type=float, default=3.0)      # mm, demi-largeur du domaine
p.add_argument('--Y', type=float, default=3.0)      # mm, hauteur du domaine (air au-dessus)
p.add_argument('--raffinement', type=float, default=1.0)
p.add_argument('--dossier', default='run')
a = p.parse_args()

def build_mesh(path):
    import gmsh
    gmsh.initialize(); gmsh.option.setNumber('General.Terminal', 0)
    gmsh.model.add('coupe'); occ = gmsh.model.occ
    W, S, H, T = a.W, a.S, a.H, a.T
    xP = S/2; xN = -S/2 - W                  # bords gauches des pistes P (droite) et N (gauche)
    diel = occ.addRectangle(-a.X, 0, 0, 2*a.X, H)
    air  = occ.addRectangle(-a.X, 0, 0, 2*a.X, a.Y)
    def trap(x0, y0, wb, wt, h):   # trapèze symétrique : base wb en y0, sommet wt en y0+h
        dx = (wb - wt) / 2
        pts = [occ.addPoint(x0, y0, 0), occ.addPoint(x0 + wb, y0, 0),
               occ.addPoint(x0 + wb - dx, y0 + h, 0), occ.addPoint(x0 + dx, y0 + h, 0)]
        ln = [occ.addLine(pts[i], pts[(i + 1) % 4]) for i in range(4)]
        return occ.addPlaneSurface([occ.addCurveLoop(ln)])
    tP = trap(xP, H, W, W - a.dtop, T); tN = trap(xN, H, W, W - a.dtop, T)
    tools = [(2, diel), (2, tP), (2, tN)]
    if a.vernis:
        lam = occ.addRectangle(-a.X, H, 0, 2*a.X, a.t_lam)
        # enveloppe du vernis autour de chaque piste : même trapèze, élargi de t_pis
        mP = trap(xP - a.t_pis, H, W + 2*a.t_pis, W - a.dtop + 2*a.t_pis, T + a.t_pis)
        mN = trap(xN - a.t_pis, H, W + 2*a.t_pis, W - a.dtop + 2*a.t_pis, T + a.t_pis)
        vern, _ = occ.fuse([(2, lam)], [(2, mP), (2, mN)])
        tools += vern
    out, _ = occ.fragment([(2, air)], tools)
    occ.synchronize()
    eps = 1e-5
    def surf_in(x0, y0, x1, y1):
        return [t for (d, t) in gmsh.model.getEntitiesInBoundingBox(x0-eps, y0-eps, -1, x1+eps, y1+eps, 1, 2)]
    allS = [t for (d, t) in gmsh.model.getEntities(2)]
    s_tP = surf_in(xP, H, xP+W, H+T); s_tN = surf_in(xN, H, xN+W, H+T)
    s_diel = surf_in(-a.X, 0, a.X, H)
    s_vern = []
    if a.vernis:
        s_vern = [t for t in surf_in(-a.X, H, a.X, H+max(T+a.t_pis, a.t_lam)) if t not in s_tP + s_tN]
    s_air = [t for t in allS if t not in s_tP + s_tN + s_diel + s_vern]
    # Les pistes sont des conducteurs parfaits : on retire leur intérieur, on garde leur contour.
    def bnd(surfs): return sorted({abs(c) for (d, c) in gmsh.model.getBoundary([(2, s) for s in surfs], oriented=False)})
    c_P, c_N = bnd(s_tP), bnd(s_tN)
    gmsh.model.removeEntities([(2, s) for s in s_tP + s_tN])
    c_gnd = [t for (d, t) in gmsh.model.getEntitiesInBoundingBox(-a.X-eps, -eps, -1, a.X+eps, eps, 1, 1)]
    c_out = [t for (d, t) in gmsh.model.getEntities(1)
             if t not in c_P + c_N + c_gnd and
             (abs(gmsh.model.getValue(1, t, [0.5])[0]) > a.X - 1e-6 or gmsh.model.getValue(1, t, [0.5])[1] > a.Y - 1e-6)]
    gmsh.model.addPhysicalGroup(2, s_air, 1, 'air'); gmsh.model.addPhysicalGroup(2, s_diel, 2, 'dielectrique')
    if s_vern: gmsh.model.addPhysicalGroup(2, s_vern, 3, 'vernis')
    gmsh.model.addPhysicalGroup(1, c_gnd, 1, 'masse'); gmsh.model.addPhysicalGroup(1, c_P, 2, 'piste_P')
    gmsh.model.addPhysicalGroup(1, c_N, 3, 'piste_N'); gmsh.model.addPhysicalGroup(1, c_out, 4, 'exterieur')
    # Maillage fin près des pistes (là où le champ varie vite), grossier au loin.
    r = a.raffinement; hmin = min(a.T, a.t_pis if a.vernis else a.T) / (4*r); hmax = a.H / (1.0*r)
    f = gmsh.model.mesh.field
    f.add('Distance', 1); f.setNumbers(1, 'CurvesList', c_P + c_N); f.setNumber(1, 'Sampling', 400)
    f.add('Threshold', 2); f.setNumber(2, 'InField', 1); f.setNumber(2, 'SizeMin', hmin)
    f.setNumber(2, 'SizeMax', hmax); f.setNumber(2, 'DistMin', a.T); f.setNumber(2, 'DistMax', 4*a.H)
    f.add('Distance', 3); f.setNumbers(3, 'CurvesList', c_gnd); f.setNumber(3, 'Sampling', 2000)
    f.add('Threshold', 4); f.setNumber(4, 'InField', 3); f.setNumber(4, 'SizeMin', a.H/(6*r))
    f.setNumber(4, 'SizeMax', 1.0); f.setNumber(4, 'DistMin', a.H); f.setNumber(4, 'DistMax', 2.0)
    f.add('Min', 5); f.setNumbers(5, 'FieldsList', [2, 4]); f.setAsBackgroundMesh(5)
    for k in ('MeshSizeExtendFromBoundary', 'MeshSizeFromPoints', 'MeshSizeFromCurvature'):
        gmsh.option.setNumber('Mesh.' + k, 0)
    gmsh.option.setNumber('Mesh.ElementOrder', 2)          # éléments quadratiques
    gmsh.option.setNumber('Mesh.MshFileVersion', 2.2)
    gmsh.model.mesh.generate(2)
    nel = len(gmsh.model.mesh.getElementsByType(9)[0])
    gmsh.write(path); gmsh.finalize()
    return nel

SIF = """Header
  Mesh DB "." "maillage"
End
Simulation
  Coordinate System = Cartesian 2D
  Simulation Type = Steady State
  Steady State Max Iterations = 1
  Coordinate Scaling = 0.001
  Output Intervals = 0
End
Constants
  Permittivity Of Vacuum = {eps0}
End
Body 1
  Target Bodies(1) = 1
  Equation = 1
  Material = 1
End
Body 2
  Target Bodies(1) = 2
  Equation = 1
  Material = 2
End
{body3}Solver 1
  Equation = Stat Elec Solver
  Variable = Potential
  Procedure = "StatElecSolve" "StatElecSolver"
  Calculate Capacitance Matrix = True
  Capacitance Matrix Filename = {capfile}
  Linear System Solver = Direct
  Linear System Direct Method = UMFPack
End
Equation 1
  Active Solvers(1) = 1
End
Material 1
  Name = "air"
  Relative Permittivity = 1.0
End
Material 2
  Name = "dielectrique"
  Relative Permittivity = {er}
End
Material 3
  Name = "vernis"
  Relative Permittivity = {erv}
End
Boundary Condition 1
  Target Boundaries(1) = 1
  Name = "masse"
  Potential = 0.0
End
Boundary Condition 2
  Target Boundaries(1) = 2
  Name = "piste_P"
  Capacitance Body = 1
End
Boundary Condition 3
  Target Boundaries(1) = 3
  Name = "piste_N"
  Capacitance Body = 2
End
Boundary Condition 4
  Target Boundaries(1) = 4
  Name = "exterieur"
  Electric Infinity BC = True
End
"""
BODY3 = """Body 3
  Target Bodies(1) = 3
  Equation = 1
  Material = 3
End
"""

def run(cmd, cwd):
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-3000:], r.stderr[-3000:]); sys.exit(f"Échec : {' '.join(cmd)}")
    return r.stdout

def readcap(f):
    rows = [list(map(float, l.split())) for l in open(f) if l.strip()]
    return rows

if __name__ == '__main__':
    d = os.path.abspath(a.dossier); os.makedirs(d, exist_ok=True)
    nel = build_mesh(os.path.join(d, 'coupe.msh'))
    if os.path.isdir(os.path.join(d, 'maillage')): shutil.rmtree(os.path.join(d, 'maillage'))
    run(['ElmerGrid', '14', '2', 'coupe.msh', '-out', 'maillage', '-autoclean'], d)
    res = {}
    for cas, er, erv in (('reel', a.er, a.er_v), ('air', 1.0, 1.0)):
        sif = SIF.format(eps0=EPS0, er=er, erv=erv, capfile=f'cap_{cas}.dat', body3=BODY3 if a.vernis else '')
        open(os.path.join(d, f'{cas}.sif'), 'w').write(sif)
        run(['ElmerSolver', f'{cas}.sif'], d)
        res[cas] = readcap(os.path.join(d, f'cap_{cas}.dat'))
    C, Ca = res['reel'], res['air']
    # Elmer (StatElecSolve.F90, l. 486-497) écrit les capacités « partielles » :
    #   diagonale = capacité vers la masse Cg, hors diagonale = capacité mutuelle Cm (> 0).
    # Mode impair : Cg + 2 Cm ; mode pair : Cg.
    cg, cm = (C[0][0] + C[1][1]) / 2, C[0][1]; ag, am = (Ca[0][0] + Ca[1][1]) / 2, Ca[0][1]
    out = {}
    for mode, cc, ca in (('impair', cg + 2*cm, ag + 2*am), ('pair', cg, ag)):
        Z = 1 / (C0 * math.sqrt(cc * ca)); ee = cc / ca; tpd = math.sqrt(ee) / C0 * 1e12 * 1e-3
        out[mode] = (Z, ee, tpd)
    print(f"Géométrie : W={a.W} (sommet {a.W-a.dtop:.4f}) S={a.S} H={a.H} T={a.T} mm, er={a.er}, vernis={'oui (er=%g, %g/%g mm)' % (a.er_v, a.t_lam, a.t_pis) if a.vernis else 'non'}")
    print(f"Domaine {2*a.X}x{a.Y} mm, raffinement {a.raffinement}, {nel} triangles quadratiques")
    print(f"C (pF/m) : Cg={cg*1e12:.3f} Cm={cm*1e12:.3f}  |  air : Cg={ag*1e12:.3f} Cm={am*1e12:.3f}")
    print(f"Mode impair : Zodd  = {out['impair'][0]:.3f} ohm  eps_eff = {out['impair'][1]:.4f}  Tpd = {out['impair'][2]:.4f} ps/mm")
    print(f"Mode pair   : Zeven = {out['pair'][0]:.3f} ohm  eps_eff = {out['pair'][1]:.4f}  Tpd = {out['pair'][2]:.4f} ps/mm")
    print(f"==> Zdiff = {2*out['impair'][0]:.3f} ohm   Zcommun = {out['pair'][0]/2:.3f} ohm")