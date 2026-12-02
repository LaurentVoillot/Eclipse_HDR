#!/usr/bin/env python3
"""Prépare le dossier EclipseHDR/ à soumettre à gitlab.com/free-astro/siril-scripts.

La soumission GitLab ne contient PAS EclipseHDR-5-Composite (encore expérimental,
disponible sur GitHub). Ce script copie les scripts 1 à 4 dans dist/gitlab/EclipseHDR/
et y retire les quelques références à Composite ou au nombre de scripts.

Sur GitLab les scripts sont déjà dans le dossier EclipseHDR/ : le préfixe « EclipseHDR- »
est donc retiré des noms de fichiers (1-Convert.py, 2-Align.py, 3-FusionHDR.py,
4-Corona.py) ET des références à ces noms dans le texte des scripts — Convert charge
Align par son nom de fichier, qui doit rester juste.

    python3 tools/build_gitlab_package.py

Les sources de scripts/ ne sont jamais modifiées.
"""
import py_compile
import re
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "scripts"
OUT = ROOT / "dist" / "gitlab" / "EclipseHDR"

SCRIPTS = [
    "EclipseHDR-1-Convert.py",
    "EclipseHDR-2-Align.py",
    "EclipseHDR-3-FusionHDR.py",
    "EclipseHDR-4-Corona.py",
]

# (fichier, ancien, nouveau) — chaque ancien doit apparaître EXACTEMENT une fois.
EDITS = [
    ("EclipseHDR-1-Convert.py",
     "copiez les cinq scripts dans le même dossier.",
     "copiez les quatre scripts dans le même dossier."),
    ("EclipseHDR-3-FusionHDR.py",
     "évite à Corona et à EclipseHDR-5-Composite\n    de le redécouvrir",
     "évite à Corona\n    de le redécouvrir"),
    ("EclipseHDR-3-FusionHDR.py",
     "Corona et EclipseHDR-5-Composite le reprendront sans ",
     "Corona le reprendra sans "),
    # même message, côté anglais : le littéral du code et la clé du dictionnaire _FR
    ("EclipseHDR-3-FusionHDR.py",
     '"and EclipseHDR-5-Composite will reuse it without re-detection.")',
     '"will reuse it without re-detection.")'),
    ("EclipseHDR-3-FusionHDR.py",
     "Corona and EclipseHDR-5-Composite will reuse it without re-detection.\":",
     "Corona will reuse it without re-detection.\":"),
]


def main():
    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir(parents=True)
    texts = {n: (SRC / n).read_text(encoding="utf-8") for n in SCRIPTS}
    for name, old, new in EDITS:
        if texts[name].count(old) != 1:
            sys.exit(f"✗ {name} : motif introuvable ou multiple ({texts[name].count(old)}) : {old[:50]!r}")
        texts[name] = texts[name].replace(old, new)
    # Retrait du préfixe dans tous les noms (1 à 4) ; aucun nom de doc ni d'URL ne
    # commence ainsi dans ces scripts (les liens pointent vers le dépôt GitHub).
    pref = re.compile(r"EclipseHDR-(?=[1-4]-)")
    texts = {pref.sub("", n): pref.sub("", t) for n, t in texts.items()}
    bad = 0
    for name, txt in texts.items():
        if "Composite" in txt:
            for i, line in enumerate(txt.splitlines(), 1):
                if "Composite" in line:
                    print(f"✗ {name}:{i}: {line.strip()}")
                    bad += 1
        (OUT / name).write_text(txt, encoding="utf-8")
        py_compile.compile(str(OUT / name), doraise=True, cfile=str(OUT / (name + "c")))
        (OUT / (name + "c")).unlink()
    if bad:
        sys.exit(f"✗ {bad} référence(s) à Composite restante(s)")
    print(f"✓ {len(texts)} scripts dans {OUT} : {', '.join(sorted(texts))}")


if __name__ == "__main__":
    main()
