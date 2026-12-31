"""INX-CTRL - Étape 2 : simulation 3D (openEMS, FDTD) d'une paire différentielle HDMI.
Excitation différentielle (+1 / -1) par ports localisés 50 ohm -> Sdd11, Sdd21, Scd21 et TDR.
Cas : 'droite' (validation), 'seule' (piste seule), 'via' (changement de couche F.Cu -> B.Cu),
      'bosse' (ligne droite dont la piste N porte les 3 bosses du méandre de HDMI_CLK_N).
Empilement JLC04161H-3313A (z = 0 en bas de B.Cu) ; sans vernis (comparaison Elmer « Bare »).
Ports localisés d'épaisseur nulle en x (forme des tutoriels openEMS) : avec une épaisseur de 0,05 mm,
openEMS v0.37.0 ne mesurait pas le courant des ports de sortie (Sdd21 faux de -6 dB)."""
import os, sys, argparse, numpy as np
from CSXCAD import ContinuousStructure
from openEMS import openEMS
from openEMS.physical_constants import C0

p = argparse.ArgumentParser()
p.add_argument('--cas', default='droite'); p.add_argument('--res', type=float, default=1.0)
p.add_argument('--L', type=float, default=30.0)        # mm, longueur de ligne (cas droite)
p.add_argument('--decap', type=int, default=1)   # 1 = condensateur de découplage C70 modélisé près des vias
p.add_argument('--Lf', type=float, default=10.0); p.add_argument('--Lb', type=float, default=10.0)
p.add_argument('--post', type=int, default=0)  # 1 = relit une simulation déjà faite (pas de nouveau calcul)
p.add_argument('--fin', type=float, default=1e-5)  # critère d'arrêt (énergie relative)
p.add_argument('--tmax', type=float, default=0)   # ns, durée simulée maximale (0 = pas de limite)
p.add_argument('--champ', type=int, default=1)  # 1 = enregistre les champs (E, courants) pour les figures 3D
p.add_argument('--fmax', type=float, default=20e9)
p.add_argument('--tr', type=float, default=60e-12)   # s, temps de montée du TDR (10-90 %)
# méandre (cas 'bosse') : valeurs de meandre.py pour HDMI_CLK_N (A : hauteur d'axe à axe, c : chanfrein,
# Lt : sommet, s : positions de début des bosses le long de la piste, en mm depuis x = -3)
p.add_argument('--A', type=float, default=0.5040); p.add_argument('--c', type=float, default=0.10)
p.add_argument('--Lt', type=float, default=0.60); p.add_argument('--s', default='0.40,3.80,5.393')
a = p.parse_args()

W, S, er = 0.219, 0.203, 4.1                             # PCB / JLC Capabilities (3313)
T = 0.035; H = 0.2064; tin = 0.0152; core = 1.065; er_core = 4.5   # JLC04161H-3313A ; er cœur : KiCad (non sourcé JLC)
# cotes z (mm) des faces basses de chaque couche
zB = 0.0; zP3 = zB + T; zIn2 = zP3 + H; zCore = zIn2 + tin; zIn1 = zCore + core; zP1 = zIn1 + tin; zF = zP1 + H; zTop = zF + T
Zport = 50.0
r = a.res

def nettoie(l, dmin):
    """Trie les lignes et fusionne celles qui sont plus proches que dmin (évite des cellules minuscules,
    qui imposeraient un pas de temps FDTD minuscule - critère de Courant)."""
    l = sorted(set(round(v, 6) for v in l)); out = [l[0]]
    for v in l[1:]:
        if v - out[-1] >= dmin: out.append(v)
    return out

def maillage(m, xs, ys, zs):
    dm = 0.012/r
    xs, ys = nettoie(xs, dm), nettoie(ys, dm); zs = nettoie(zs, 0.006/r)
    m.AddLine('x', xs); m.SmoothMeshLines('x', 0.12/r, 1.3)
    m.AddLine('y', ys); m.SmoothMeshLines('y', 0.12/r, 1.3)
    m.AddLine('z', zs); m.SmoothMeshLines('z', 0.12/r, 1.3)

def bords(a0, a1, d):
    """Lignes de maillage d'une piste [a0, a1] : règle des tiers aux deux bords (recommandation openEMS
    pour les bords de conducteurs minces : ligne à -d/3 hors du métal et à +2d/3 dans le métal),
    puis pas d régulier à l'intérieur."""
    l = [a0 - d/3, a0 + 2*d/3, a1 - 2*d/3, a1 + d/3]
    n = max(1, int(round((a1 - a0 - 4*d/3)/d)))
    l += list(np.linspace(a0 + 2*d/3, a1 - 2*d/3, n + 1))
    return l

def construire(CSX, F):
    m = CSX.GetGrid(); m.SetDeltaUnit(1e-3)
    fr4 = CSX.AddMaterial('FR4_3313', epsilon=er); coeur = CSX.AddMaterial('coeur', epsilon=er_core)
    cu = CSX.AddMetal('cuivre')
    X = (a.L/2 if a.cas != 'via' else max(a.Lf, a.Lb)) + 3.0; Y = 4.0
    # empilement complet (dimensions latérales = domaine)
    fr4.AddBox([-X, -Y, zP3], [X, Y, zIn2]); coeur.AddBox([-X, -Y, zCore], [X, Y, zIn1]); fr4.AddBox([-X, -Y, zP1], [X, Y, zF])
    cu.AddBox([-X, -Y, zIn2], [X, Y, zCore], priority=1)     # plan In2 (+3V3)
    cu.AddBox([-X, -Y, zIn1], [X, Y, zP1], priority=1)       # plan In1 (GND)
    yP = (S/2, S/2 + W); yN = (-S/2 - W, -S/2)
    d = 0.025/r
    ys = [-Y, Y] + bords(*yN, d) + bords(*yP, d)
    xs = [-X, X, -a.L/2, a.L/2]
    zs = [zB - 2.0, zB, zP3, zIn2, zCore, zIn1, zP1, zF, zTop, zTop + 2.0] + list(np.linspace(zP1, zF, int(6*r) + 1)) + list(np.linspace(zF, zTop, 3)) \
         + list(np.linspace(zP3, zIn2, int(6*r) + 1)) + list(np.linspace(zB, zP3, 3))
    ports = []
    if a.cas == 'droite':
        for (y0, y1) in (yP, yN):
            cu.AddBox([-a.L/2, y0, zF], [a.L/2, y1, zTop], priority=10)
        # ports localisés verticaux plan GND (In1, face haute) -> piste, aux deux extrémités
        for k, (x0, sgn) in enumerate(((-a.L/2, 1), (a.L/2, 0))):
            for j, ((y0, y1), s) in enumerate(((yP, 1), (yN, -1))):
                exc = s if x0 < 0 else 0
                ports.append(F.AddLumpedPort(len(ports) + 1, Zport, [x0, y0, zP1], [x0, y1, zF], 'z', excite=exc, priority=20))
        # ordre : 1 = P gauche, 2 = N gauche, 3 = P droite, 4 = N droite
    if a.cas == 'via':
        # Changement de couche HDMI (modèle simplifié, cotes du PCB) :
        # F.Cu (réf. In1 GND) de x=-Lf à la zone des vias -> vias 0,6/0,3 en x=0, écart P-N 1,11 mm
        # (HDMI_CLK : (186,458 ; 98,501) et (187,122 ; 99,390)) -> B.Cu (réf. In2 +3V3) jusqu'à x=+Lb.
        yv = 1.11/2; dj = 0.6                     # demi-écart des vias ; longueur des écartements
        rv, rp, ra = 0.15, 0.30, 0.50              # rayon perçage, pastille (0,6), anti-pastille (0,6 + 2 x 0,2)
        for (y0, y1), sg in ((yP, 1), (yN, -1)):
            yc = sg*yv; wy = (y0, y1)
            # F.Cu : ligne couplée, puis écartement vers la via
            cu.AddBox([-a.Lf, y0, zF], [-dj, y1, zTop], priority=10)
            cu.AddBox([-dj, min(y0, yc - W/2), zF], [-dj + W, max(y1, yc + W/2), zTop], priority=10)
            cu.AddBox([-dj, yc - W/2, zF], [0, yc + W/2, zTop], priority=10)
            # B.Cu : symétrique
            cu.AddBox([0, yc - W/2, zB], [dj, yc + W/2, zP3], priority=10)
            cu.AddBox([dj - W, min(y0, yc - W/2), zB], [dj, max(y1, yc + W/2), zP3], priority=10)
            cu.AddBox([dj, y0, zB], [a.Lb, y1, zP3], priority=10)
            # via : fût (diamètre de perçage), pastilles F.Cu et B.Cu, anti-pastilles dans In1 et In2
            cu.AddCylinder([0, yc, zB], [0, yc, zTop], rv, priority=12)
            cu.AddCylinder([0, yc, zF], [0, yc, zTop], rp, priority=12)
            cu.AddCylinder([0, yc, zB], [0, yc, zP3], rp, priority=12)
            fr4.AddCylinder([0, yc, zIn2], [0, yc, zCore], ra, priority=5)
            fr4.AddCylinder([0, yc, zIn1], [0, yc, zP1], ra, priority=5)
        # via GND la plus proche (0,45 / 0,2), à 1,2 mm de la via N : relie In1 (GND), traverse In2 (anti-pastille 0,85)
        xg, yg = 0.0, -(yv + 1.2)
        cu.AddCylinder([xg, yg, zB], [xg, yg, zTop], 0.1, priority=12)
        fr4.AddCylinder([xg, yg, zIn2], [xg, yg, zCore], 0.425, priority=5)
        if a.decap:
            # C70 (100 nF, 0402, B.Cu) : relie In2 (+3V3) à GND près des vias (à ~1,7 mm dans le PCB).
            # Modèle : via +3V3 (reliée à In2, isolée de In1) et via GND, espacées de 0,96 mm (pastilles 0402),
            # reliées sur B.Cu par un élément localisé C = 100 nF (sans ESL : non sourcée).
            x3, y3 = -1.0, yv + 1.2; xg2, yg2 = -1.0 + 0.96, yv + 1.2
            cu.AddCylinder([x3, y3, zB], [x3, y3, zCore], 0.1, priority=12)       # via +3V3 : B.Cu -> In2
            cu.AddCylinder([xg2, yg2, zB], [xg2, yg2, zTop], 0.1, priority=12)    # via GND
            fr4.AddCylinder([xg2, yg2, zIn2], [xg2, yg2, zCore], 0.425, priority=5)
            cu.AddBox([x3 - 0.25, y3 - 0.28, zB], [x3 + 0.25, y3 + 0.28, zP3], priority=10)
            cu.AddBox([xg2 - 0.25, yg2 - 0.28, zB], [xg2 + 0.25, yg2 + 0.28, zP3], priority=10)
            cap = CSX.AddLumpedElement('C70', ny='x', caps=True, C=100e-9)
            cap.AddBox([x3 + 0.25, y3 - 0.28, zB], [xg2 - 0.25, yg2 + 0.28, zP3], priority=11)
        # ports : gauche sur F.Cu (réf. In1), droite sur B.Cu (réf. In2)
        for (y0, y1), sg in ((yP, 1), (yN, -1)):
            ports.append(F.AddLumpedPort(len(ports) + 1, Zport, [-a.Lf, y0, zP1], [-a.Lf, y1, zF], 'z', excite=sg, priority=20))
        for (y0, y1), sg in ((yP, 1), (yN, -1)):
            ports.append(F.AddLumpedPort(len(ports) + 1, Zport, [a.Lb, y0, zP3], [a.Lb, y1, zIn2], 'z', excite=0, priority=20))
        for yc in (yv, -yv, -(yv + 1.2)) + ((yv + 1.2,) if a.decap else ()):
            ys += [yc - rp, yc - rv, yc, yc + rv, yc + rp]
        xs += [-a.Lf, a.Lb, -dj, -dj + W, dj - W, dj, -rp, -rv, 0, rv, rp] + ([-1.25, -0.75, -0.29, 0.21] if a.decap else [])
        if a.champ:
            # Enregistrements de champ (domaine fréquentiel, HDF5) pour les figures :
            #  - champ E dans le plan vertical (x, z) qui passe par l'axe de la via P (y = +yv) ;
            #  - champ H juste contre chaque face des plans In1 et In2. Dans un plan métallique le courant
            #    circule en surface et vaut |n x H| (densité de courant de surface, A/m) : le champ H tangent
            #    près de la face montre donc directement où passe le courant de retour. (Un enregistrement
            #    de courant DANS le métal parfait donne 0 : on l'a vérifié.)
            fd = [371.25e6, 1e9]                        # fondamentale de l'horloge TMDS 720p (742,5 Mb/s / 2), et 1 GHz
            e = CSX.AddDump('E_coupe_via_P', dump_type=10, file_type=1, frequency=fd)
            e.AddBox([-3, yv, zB - 0.3], [3, yv, zTop + 0.3])
            for nom, zc in (('H_In1_face_haute', zP1 + 0.01), ('H_In1_face_basse', zIn1 - 0.01),
                            ('H_In2_face_haute', zCore + 0.01), ('H_In2_face_basse', zIn2 - 0.01)):
                h = CSX.AddDump(nom, dump_type=11, file_type=1, frequency=fd)
                h.AddBox([-5, -3.5, zc], [5, 3.5, zc])
    if a.cas == 'bosse':
        # Même empilement et mêmes ports que 'droite'. L'empilement JLC est symétrique : une paire sur F.Cu
        # au-dessus de In1 équivaut à la paire réelle sur B.Cu sous In2 (même H, même εr).
        from shapely.geometry import LineString
        cu.AddBox([-a.L/2, yP[0], zF], [a.L/2, yP[1], zTop], priority=10)
        yc = (yN[0] + yN[1])/2; n = -1.0; c, A, Lt = a.c, a.A, a.Lt      # bosses vers -y : à l'opposé de P
        pts = [(-a.L/2, yc)]
        for s0 in sorted(float(v) for v in a.s.split(',')):
            t0 = -3.0 + s0
            for (tt, hh) in ((t0, 0), (t0 + c, c), (t0 + c, A - c), (t0 + 2*c, A), (t0 + Lt, A),
                             (t0 + Lt + c, A - c), (t0 + Lt + c, c), (t0 + Lt + 2*c, 0)):
                pts.append((tt, yc + n*hh))
            xs += bords(t0 + c - W/2, t0 + c + W/2, d) + bords(t0 + Lt + c - W/2, t0 + Lt + c + W/2, d)
        pts.append((a.L/2, yc)); ys += bords(yc - A - W/2, yc - A + W/2, d)
        poly = LineString(pts).buffer(W/2, cap_style=2, join_style=2, mitre_limit=3.0)
        xy = np.array(poly.exterior.coords[:-1]).T
        cu.AddLinPoly(points=xy, norm_dir='z', elevation=zF, length=T, priority=10)
        self_len = LineString(pts).length - a.L
        print(f"méandre : longueur ajoutée sur N = {self_len:.4f} mm")
        for k, (x0, sgn) in enumerate(((-a.L/2, 1), (a.L/2, 0))):
            for j, ((y0, y1), s_) in enumerate(((yP, 1), (yN, -1))):
                exc = s_ if x0 < 0 else 0
                ports.append(F.AddLumpedPort(len(ports) + 1, Zport, [x0, y0, zP1], [x0, y1, zF], 'z', excite=exc, priority=20))
    if a.cas == 'seule':        # validation : piste seule (comparaison Hammerstad-Jensen / Elmer)
        y0, y1 = -W/2, W/2
        cu.AddBox([-a.L/2, y0, zF], [a.L/2, y1, zTop], priority=10)
        ports.append(F.AddLumpedPort(1, Zport, [-a.L/2, y0, zP1], [-a.L/2, y1, zF], 'z', excite=1, priority=20))
        ports.append(F.AddLumpedPort(2, Zport, [a.L/2, y0, zP1], [a.L/2, y1, zF], 'z', excite=0, priority=20))
        ys = [-Y, Y] + bords(y0, y1, d)
    maillage(m, xs, ys, zs)
    return ports

def simuler():
    d = os.path.abspath(f'sim_{a.cas}' + (f'_d{a.decap}' if a.cas == 'via' else '') + (f'_Lt{a.Lt:g}' if a.cas == 'bosse' and a.Lt != 0.60 else '') + f'_r{r}'); os.makedirs(d, exist_ok=True)
    F = openEMS(NrTS=200000, EndCriteria=a.fin); F.SetGaussExcite(a.fmax/2, a.fmax/2)
    F.SetBoundaryCond(['PML_8', 'PML_8', 'PML_8', 'PML_8', 'PML_8', 'PML_8'])
    if a.tmax: F.SetMaxTime(a.tmax*1e-9)
    # Avec les vias, une onde s'installe entre les plans GND et +3V3 et décroît lentement : l'énergie totale
    # n'atteint pas le critère d'arrêt avant longtemps, alors que les signaux des ports sont déjà à -55 dB
    # après 0,75 ns (mesuré). --tmax 1.2 arrête le calcul à 1,2 ns sans changer les paramètres S.
    CSX = ContinuousStructure(); F.SetCSX(CSX)
    ports = construire(CSX, F)
    CSX.Write2XML(os.path.join(d, 'geometrie.xml'))   # modèle 3D, à ouvrir avec AppCSXCAD (fourni avec openEMS)
    if not a.post: F.Run(d, verbose=0, cleanup=True)
    f = np.linspace(a.fmax/400, a.fmax, 400)
    for pt in ports: pt.CalcPort(d, f, ref_impedance=Zport)
    if a.cas == 'seule':
        S11 = ports[0].uf_ref/ports[0].uf_inc; S21 = ports[1].uf_ref/ports[0].uf_inc
        return f, S11, S21, S21*0, S11*0
    a1, a2, a3, a4 = (pt.uf_inc for pt in ports); b1, b2, b3, b4 = (pt.uf_ref for pt in ports)
    ad = (a1 - a2)                                   # onde incidente différentielle (gauche)
    Sdd11 = (b1 - b2)/ad; Sdd21 = (b3 - b4)/ad; Scd21 = (b3 + b4)/ad; Scd11 = (b1 + b2)/ad
    np.savez(os.path.join(d, 'sparam.npz'), f=f, Sdd11=Sdd11, Sdd21=Sdd21, Scd21=Scd21, Scd11=Scd11)
    return f, Sdd11, Sdd21, Scd21, Scd11

def tdr(f, S11, Zref=100.0, tr=100e-12, tau=1e-9):
    """TDR : réponse indicielle de S11, filtrée par une gaussienne de temps de montée tr (10-90 %).
    Le filtre gaussien est symétrique (non causal) : on retarde la réponse de tau avant la transformée
    inverse, puis on recale l'axe des temps, pour ne perdre aucune partie de la réponse."""
    df = f[1] - f[0]; fk = np.concatenate([[0.0], f])
    S = np.concatenate([[np.real(S11[0])], S11])                # extrapolation DC (ordre 0)
    g = np.exp(-2*(np.pi*fk*tr/2.563)**2)                        # gaussienne : tr(10-90) = 2,563 sigma
    N = 16384; Hf = np.zeros(N//2 + 1, complex); Hf[:len(fk)] = S*g*np.exp(-2j*np.pi*fk*tau)
    rho = np.cumsum(np.fft.irfft(Hf, N)); t = np.arange(N)/(N*df) - tau
    return t, Zref*(1 + rho)/(1 - rho)

if __name__ == '__main__':
    f, Sdd11, Sdd21, Scd21, Scd11 = simuler()
    t, Z = tdr(f, Sdd11, Zref=Zport if a.cas == 'seule' else 2*Zport, tr=a.tr)
    sel = (f > 0.3e9) & (f < 3e9)
    print(f"cas {a.cas} r={r} : |Sdd11| max (0,3-3 GHz) = {20*np.log10(np.abs(Sdd11[sel]).max()):.1f} dB ; "
          f"Sdd21 à 1 GHz = {20*np.log10(np.abs(np.interp(1e9, f, np.abs(Sdd21)))):.2f} dB")
    tl = 2*(a.L if a.cas != 'via' else a.Lf + a.Lb)*5.3e-12            # aller-retour approximatif (ps/mm Elmer) pour repérer le plateau
    pl = (t > 0.35*tl) & (t < 0.75*tl)
    print(f"TDR (tr {a.tr*1e12:.0f} ps) : plateau Zdiff = {np.mean(Z[pl]):.2f} ohm (min {Z[pl].min():.2f}, max {Z[pl].max():.2f})")
    np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), f'tdr_{a.cas}' + (f'_d{a.decap}' if a.cas == 'via' else '') + f'_r{r}.npz'), t=t, Z=Z)
