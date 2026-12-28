#!/usr/bin/env python3
"""
pkg2kicad.py — Génère un symbole KiCad 8 (.kicad_sym) à partir d'un fichier
de brochage AMD/Xilinx 7-series (ex. xc7s25csga225pkg.txt).

Le symbole est découpé en unités :
  - unité 1 : alimentations (VCC*, GND*, VCCBATT)
  - unité 2 : banque 0 (configuration, JTAG, XADC) + broches NC
  - unités suivantes : une par banque d'I/O (14, 15, 34...)

Usage :
  python pkg2kicad.py xc7s25csga225pkg.txt \
      --name XC7S25-1CSGA225I \
      --footprint "INX:Xilinx_CSGA225" \
      -o XC7S25-1CSGA225I.kicad_sym
"""

import argparse
import re
import sys

GRID = 2.54          # pas des broches (mm)
PIN_LEN = 5.08       # longueur des broches (mm)
FONT = 1.27          # taille de texte (mm)

PIN_RE = re.compile(r"^[A-Z]{1,2}\d{1,2}$")

INPUT_PINS = {"TCK_0", "TMS_0", "TDI_0", "PROGRAM_B_0", "M0_0", "M1_0",
              "M2_0", "CFGBVS_0"}
OUTPUT_PINS = {"TDO_0"}
ANALOG_PREFIXES = ("VP_", "VN_", "VREFP_", "VREFN_", "DXP_", "DXN_")


def natural_key(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


def parse_pkg(path):
    """Retourne une liste de (numéro, nom, banque) lue dans le fichier AMD."""
    pins = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            tok = line.split()
            if len(tok) < 2 or not PIN_RE.match(tok[0]):
                continue
            number, name = tok[0], tok[1]
            bank = tok[3] if len(tok) > 3 and tok[3].isdigit() else None
            pins.append((number, name, bank))
    if not pins:
        sys.exit("Aucune broche trouvée : vérifie le fichier d'entrée.")
    return pins


def classify(name, bank):
    """Renvoie la clé d'unité d'une broche."""
    if name.startswith(("VCC", "GND")):
        return "POWER"
    if bank is None or bank == "0":
        return "BANK0"
    return f"BANK{bank}"


def electrical_type(name):
    if name.startswith(("VCC", "GND")):
        return "power_in"
    if name == "NC" or name.startswith("NC"):
        return "no_connect"
    if name in INPUT_PINS:
        return "input"
    if name in OUTPUT_PINS:
        return "output"
    if name.startswith(ANALOG_PREFIXES):
        return "passive"
    return "bidirectional"


def snap(v):
    return round(v / GRID) * GRID


def unit_top(title, pins):
    """Ordonnée du haut du rectangle d'une unité (même calcul que build_unit)."""
    if title == "POWER":
        n_left = sum(1 for p in pins if not p[1].startswith("GND"))
        rows = max(n_left, len(pins) - n_left, 1)
    else:
        rows = max((len(pins) + 1) // 2, 1)
    return snap((rows + 1) * GRID / 2) + GRID


def build_unit(sym_name, unit_idx, title, pins):
    """Construit le bloc S-expression d'une unité."""
    pins = sorted(pins, key=lambda p: natural_key(p[1]))

    if title == "POWER":
        # VCC à gauche, GND à droite
        left = [p for p in pins if not p[1].startswith("GND")]
        right = [p for p in pins if p[1].startswith("GND")]
    else:
        half = (len(pins) + 1) // 2
        left, right = pins[:half], pins[half:]

    rows = max(len(left), len(right), 1)
    longest = max((len(p[1]) for p in pins), default=4)
    # Largeur : chaque côté doit contenir le nom le plus long sans chevauchement
    # (avance d'un caractère ≈ 0,95 × taille de police en police KiCad)
    half_w = snap(max(10.16, longest * FONT * 0.95 + 3.81))
    top = snap((rows + 1) * GRID / 2) + GRID
    bottom = top - (rows + 1) * GRID

    label = {"POWER": "ALIMENTATIONS", "BANK0": "BANQUE 0 / CONFIG"}.get(
        title, title.replace("BANK", "BANQUE "))

    out = []
    out.append(f'    (symbol "{sym_name}_{unit_idx}_1"')
    out.append(f'      (rectangle (start {-half_w:.2f} {top:.2f}) '
               f'(end {half_w:.2f} {bottom:.2f}) '
               f'(stroke (width 0.254) (type default)) (fill (type background)))')
    out.append(f'      (text "{label}" (at 0 {top + 1.27:.2f} 0) '
               f'(effects (font (size {FONT} {FONT}) bold)))')

    def pin_line(p, x, y, angle):
        number, name, _ = p
        return (f'      (pin {electrical_type(name)} line (at {x:.2f} {y:.2f} {angle}) '
                f'(length {PIN_LEN}) '
                f'(name "{name}" (effects (font (size {FONT} {FONT})))) '
                f'(number "{number}" (effects (font (size {FONT} {FONT})))))')

    for i, p in enumerate(left):
        y = top - GRID * (i + 1)
        out.append(pin_line(p, -half_w - PIN_LEN, y, 0))
    for i, p in enumerate(right):
        y = top - GRID * (i + 1)
        out.append(pin_line(p, half_w + PIN_LEN, y, 180))

    out.append("    )")
    return "\n".join(out)


def prop(key, value, y, hidden=False):
    hide = " hide" if hidden else ""
    return (f'    (property "{key}" "{value}" (at 0 {y:.2f} 0) '
            f'(effects (font (size {FONT} {FONT})){hide}))')


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pkgfile", help="fichier de brochage AMD (…pkg.txt)")
    ap.add_argument("--name", required=True, help="nom du symbole, ex. XC7S25-1CSGA225I")
    ap.add_argument("--footprint", default="", help="empreinte associée, ex. INX:Xilinx_CSGA225")
    ap.add_argument("--description",
                    default="Spartan-7 FPGA IC 150 E/S, 23360 cellules logiques, 225-LFBGA, CSPBGA",
                    help="texte du champ Description")
    ap.add_argument("--keywords", default="FPGA",
                    help="mots-clés (recherche dans la fenêtre de choix des symboles)")
    ap.add_argument("--datasheet",
                    default="https://docs.amd.com/v/u/en-US/ug475_7Series_Pkg_Pinout",
                    help="lien de la fiche technique")
    ap.add_argument("-o", "--output", required=True, help="fichier .kicad_sym à créer")
    args = ap.parse_args()

    pins = parse_pkg(args.pkgfile)

    groups = {}
    for p in pins:
        groups.setdefault(classify(p[1], p[2]), []).append(p)

    banks = sorted((k for k in groups if k.startswith("BANK") and k != "BANK0"),
                   key=lambda k: int(k[4:]))
    order = [k for k in ("POWER", "BANK0") if k in groups] + banks

    # Référence et valeur au-dessus du plus haut rectangle, hors des noms de broches
    y_txt = max(unit_top(k, groups[k]) for k in order) + 3.81

    lines = ['(kicad_symbol_lib (version 20231120) (generator "inx_pkg2sym") '
             '(generator_version "1.4")',
             f'  (symbol "{args.name}" (pin_names (offset 1.016)) '
             f'(exclude_from_sim no) (in_bom yes) (on_board yes)',
             prop("Reference", "U", y_txt + 2.54),
             prop("Value", args.name, y_txt),
             prop("Footprint", args.footprint, -2.54, hidden=True),
             prop("Datasheet", args.datasheet, -5.08, hidden=True),
             prop("Description", args.description, -7.62, hidden=True),
             prop("ki_keywords", args.keywords, -10.16, hidden=True),
             prop("ki_locked", "", 0, hidden=True)]

    for idx, key in enumerate(order, start=1):
        lines.append(build_unit(args.name, idx, key, groups[key]))

    lines.append("  )")
    lines.append(")")

    with open(args.output, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    print(f"{len(pins)} broches, {len(order)} unités → {args.output}")
    for idx, key in enumerate(order, start=1):
        print(f"  unité {idx} : {key:8s} {len(groups[key]):3d} broches")


if __name__ == "__main__":
    main()
