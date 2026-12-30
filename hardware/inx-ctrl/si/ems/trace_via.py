"""Figures de l'étape 2 : TDR différentiel et paramètres S du changement de couche HDMI,
comparés à la ligne droite de même longueur (référence, mêmes ports)."""
import numpy as np, matplotlib, os, sys
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.argv = ['x']; src = open(os.path.join(os.path.dirname(__file__) or '.', 'ems_paire.py')).read()
exec("import numpy as np\ndef tdr" + src.split("def tdr")[1].split("if __name__")[0])
cas = [('sim_droite_r1.0', 'ligne droite 20 mm (référence)', 'k'),
       ('sim_via_d1_r1.0', 'changement de couche, avec C70', 'C0'),
       ('sim_via_d0_r1.0', 'changement de couche, sans découplage', 'C3')]
fig, ax = plt.subplots(2, 2, figsize=(12, 8)); res = []
for d, lab, c in cas:
    if not os.path.exists(os.path.join(d, 'sparam.npz')): continue
    z = np.load(os.path.join(d, 'sparam.npz')); f = z['f']
    for k, (key, axx, ttl) in enumerate((('Sdd11', ax[0, 1], 'Sdd11 (réflexion différentielle)'),
                                         ('Sdd21', ax[1, 0], 'Sdd21 (transmission différentielle)'),
                                         ('Scd21', ax[1, 1], 'Scd21 (conversion différentiel → mode commun)'))):
        axx.plot(f/1e9, 20*np.log10(np.abs(z[key]) + 1e-12), c, label=lab); axx.set_title(ttl)
    for tr, ls in ((60e-12, '-'), (522e-12, '--')):
        t, Z = tdr(f, z['Sdd11'], 100, tr)
        ax[0, 0].plot(t*1e12, Z, c + ls if len(c) == 1 else ls, color=c, label=f'{lab} (tr {tr*1e12:.0f} ps)')
        sel = (t > 0) & (t < 230e-12); res.append((lab, tr, Z[sel].min(), Z[sel].max()))
    i1, i3 = np.argmin(abs(f - 371.25e6)), np.argmin(abs(f - 3e9))
    res.append((lab, 'S', 20*np.log10(abs(z['Sdd21'][i1])), 20*np.log10(np.abs(z['Sdd11'][f < 3e9]).max()), 20*np.log10(np.abs(z['Scd21'][f < 3e9]).max())))
ax[0, 0].set_xlim(-50, 400); ax[0, 0].set_ylim(80, 130); ax[0, 0].set_xlabel('t (ps)'); ax[0, 0].set_ylabel('Zdiff (Ω)')
ax[0, 0].set_title('TDR différentiel (60 ps et 522 ps = front réel TMDS_33)'); ax[0, 0].legend(fontsize=6.5); ax[0, 0].grid()
for axx in (ax[0, 1], ax[1, 0], ax[1, 1]): axx.set_xlim(0, 10); axx.set_xlabel('f (GHz)'); axx.set_ylabel('dB'); axx.grid(); axx.legend(fontsize=7)
ax[1, 0].set_ylim(-3, 0.2)
fig.suptitle('INX-CTRL – étape 2 : changement de couche HDMI_CLK (openEMS, sans vernis, maillage ×1)')
plt.tight_layout(); plt.savefig('via_hdmi.png', dpi=140)
for r_ in res: print(r_)
