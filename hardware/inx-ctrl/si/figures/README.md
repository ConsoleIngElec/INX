# INX-CTRL — Intégrité du signal : figures de preuve

Chaque figure répond à **une question**. Elle porte sous le graphique ses résultats chiffrés, son critère réussi / pas réussi et sa conclusion. Chaque chiffre est calculé par le script, à partir des fichiers du projet (PCB KiCad, IBIS Vivado, simulations Elmer / openEMS). Aucune valeur n'est recopiée à la main.

| N° | Question | Script | Critère | État |
|---|---|---|---|---|
| 2 | Les outils sont-ils fiables ? | `fig2_validation.py` | écart < 2 % par rapport à la référence | fait |
| 1 | Les pistes font-elles 100 Ω ? | `../coupe/figure_coupe.py` | 100 Ω ±10 % (JLCPCB) | fait |
| 3 | Le changement de couche abîme-t-il le signal ? | `fig3_tdr_via.py` | 90–110 Ω avec le front IBIS réel | fait |
| 4 | Par où revient le courant ? | `../ems/figure_champs.py` | figure qualitative | fait |
| 5 | Le passage dans l'ESD U10/U11 abîme-t-il le signal ? | à venir | 90–110 Ω avec le front IBIS réel | à faire |
| 6 | Le skew P-N respecte-t-il HDMI ? | `fig6_skew.py` | < 0,15 Tbit = 202 ps | fait |
| 7 | L'œil est-il ouvert au connecteur ? | à venir | masque HDMI (source à citer) | à faire |

Les figures sont présentées dans l'ordre 2 → 1 → 3 → 4 → 5 → 6 → 7 : d'abord la preuve que les outils sont fiables, ensuite les résultats.

## Ordre des commandes (Windows, depuis `hardware\inx-ctrl\si`)

```
cd ems
python ems_paire.py --cas droite --L 20
python ems_paire.py --cas via --decap 0 --tmax 1.2
python ems_paire.py --cas via --decap 1 --tmax 1.2
python figure_champs.py sim_via_d0_r1.0
cd ..\figures
python fig2_validation.py
python fig3_tdr_via.py --ibis ..\ibis\impl_1.ibs
python fig6_skew.py --pcb ..\..\INX-CTRL.kicad_pcb --ibis ..\ibis\impl_1.ibs
```

`python` désigne `C:\Users\conso\Projets\simu-env\Scripts\python.exe`. Elmer doit être dans le PATH, et gmsh installé dans cet environnement.

## Limites connues

- Modèle 3D openEMS sans vernis épargne, maillage ×1. La convergence du maillage reste à vérifier (annexe).
- εr du cœur fixé à 4,5 (valeur de KiCad, non sourcée chez JLCPCB). Ce cœur se trouve entre In1 et In2.
- C70 est modélisé comme une capacité idéale, sans inductance série (ESL).
- La limite de conversion de mode Scd21 n'est pas encore sourcée. Elle n'est donc pas jugée.
