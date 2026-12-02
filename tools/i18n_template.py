#!/usr/bin/env python3
"""Génère un modèle de traduction pour un script EclipseHDR.

    python3 tools/i18n_template.py scripts/EclipseHDR-4-Corona.py > EclipseHDR-4-Corona.de.json

Le fichier produit est une table {"texte anglais": "traduction"} (valeurs vides à
remplir). Placez-le À CÔTÉ du script, avec le même nom et le code de langue
(« de », « es », « pt_BR »…) avant « .json » : le script le charge si la langue de
Siril correspond (ou si la variable d'environnement ECLIPSEHDR_LANG la fixe).

  --lang fr   préremplit avec le français intégré (utile comme exemple)
  --check F   vérifie un fichier de traduction : clés inconnues, marqueurs {…} différents

Les marqueurs {nom}, {v0:.0f}… et les retours à la ligne (\\n) doivent être conservés.
Un texte non traduit (valeur vide ou absente) reste en anglais.
"""
import argparse
import ast
import json
import string
import sys
from pathlib import Path


def collect(path):
    tree = ast.parse(Path(path).read_text(encoding="utf-8"))
    keys, fr = [], {}
    for n in ast.walk(tree):
        if (isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id == "_"
                and n.args and isinstance(n.args[0], ast.Constant) and isinstance(n.args[0].value, str)):
            keys.append(n.args[0].value)
        if isinstance(n, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "_FR" for t in n.targets):
            fr = ast.literal_eval(n.value)
    for k in fr:                       # textes passés via une variable : _(k)
        keys.append(k)
    return list(dict.fromkeys(keys)), fr


def placeholders(s):
    try:
        return sorted({f[1] for f in string.Formatter().parse(s) if f[1] is not None})
    except ValueError:
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("script")
    ap.add_argument("--lang", choices=["fr"], help="préremplir avec le français intégré")
    ap.add_argument("--check", metavar="FICHIER.json")
    a = ap.parse_args()
    keys, fr = collect(a.script)
    if a.check:
        data = json.loads(Path(a.check).read_text(encoding="utf-8"))
        bad = 0
        for k, v in data.items():
            if k not in keys:
                print(f"? clé inconnue : {k[:70]!r}"); bad += 1
            elif v and placeholders(k) != placeholders(v):
                print(f"✗ marqueurs différents : {k[:70]!r}"); bad += 1
        miss = [k for k in keys if not data.get(k)]
        print(f"{len(keys) - len(miss)}/{len(keys)} textes traduits, {bad} problème(s)")
        sys.exit(1 if bad else 0)
    out = {k: (fr.get(k, "") if a.lang == "fr" else "") for k in keys}
    json.dump(out, sys.stdout, ensure_ascii=False, indent=1)
    print()


if __name__ == "__main__":
    main()
