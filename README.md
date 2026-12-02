# Eclipse_HDR

Outils Python pour [Siril](https://siril.org/) dédiés au **traitement HDR d'éclipse solaire** — et réutilisables pour le lunaire, le planétaire et le ciel profond.

*Python tools for Siril focused on solar-eclipse HDR processing — also usable for lunar, planetary and deep-sky imaging. The UI is English by default and switches to French (or any language with a translation file) following Siril; bilingual guides are included.*

Les scripts s'exécutent depuis **Siril → Scripts**, ouvrent une interface PyQt6 (thème sombre) et installent leurs dépendances au premier lancement via `sirilpy.ensure_installed`.

---

## Outils

| Script | Rôle | Réutilisable au-delà de l'éclipse |
|---|---|---|
| [`scripts/EclipseHDR-2-Align.py`](scripts/EclipseHDR-2-Align.py) | **Alignement, deux modes.** ☼ *Soleil* : recalage **multi-points** de la surface (corrélation de phase + champ de déformation local — corrige la turbulence, qu'une transformation globale ne peut pas suivre). ☾ *Éclipse* : recalage de poses de luminosités très différentes sur le **disque lunaire**, seul repère commun (détection adaptative : disque sombre enclos, ou limbe par RANSAC pour le diamant). Charge par défaut la séquence ouverte dans Siril. → 🇫🇷 [doc](docs/EclipseHDR-2-Align_FR.md) · 🇬🇧 [doc](docs/EclipseHDR-2-Align_US.md) | ✅ solaire haute résolution (mode ☼), lunaire |
| [`scripts/EclipseHDR-1-Convert.py`](scripts/EclipseHDR-1-Convert.py) | **Conversion RAW → FITS triés par vitesse.** Lit les EXIF sans rien convertir, affiche le plan de rangement, puis crée un sous-dossier par vitesse (1/160 s → `1-160`) avec les FITS dématriçés et la séquence. Les RAW ne sont ni copiés ni déplacés (liens temporaires). | ✅ toute série bracketée |
| [`scripts/EclipseHDR-3-FusionHDR.py`](scripts/EclipseHDR-3-FusionHDR.py) | **Fusion HDR radiométrique** de poses bracketées (déjà alignées, linéaires) → FITS **32 bits** linéaire. Échelle d'exposition lue dans l'en-tête ou estimée par recouvrement. Cinq modes : *Zones non saturées* (défaut — masque de saturation + marge + fondu **spatial**, le relais entre poses se fait loin de la saturation, donc sans paliers), *Variance minimale (MLE)* (poids = 1/Var(radiance) par pixel, l'estimateur statistiquement optimal, modèle de bruit `Var(I) = a + b·I` estimé sur chaque pose, d'après Granados et al. 2010), *Mertens*, *mélange pondéré SNR* et *remplacement par seuil*. Masque lunaire continu, superposition des protubérances sans halo, coude doux en hautes lumières, calibration croisée. | ✅ lunaire (clair de Terre, éclipse de Lune), planétaire (planète + satellites), **ciel profond** (cœur de M42…) |
| [`scripts/EclipseHDR-4-Corona.py`](scripts/EclipseHDR-4-Corona.py) | **Révélation de la couronne** : retrait du gradient radial, avec trois méthodes — *Détail tangentiel* (ACHF, flou le long des arcs — **méthode par défaut**), *FNRGF* et *MGN*. Plus le coude hautes lumières, la neutralisation de la couronne à Hα préservé, et le disque lunaire au niveau du fond. Centre lu dans l'en-tête (`MOONX`/`MOONY`/`MOONR`) ou sélectionné à la main. | ❌ spécifique à la couronne solaire |
| [`scripts/EclipseHDR-5-Composite.py`](scripts/EclipseHDR-5-Composite.py) | **Composition par couches** *(v0.1, esthétique assumée)* : Lune (clair de Terre), couronne interne d'une pose de référence superposée au résultat de Corona, protubérances à sélectivité Hα, étoiles. | ❌ éclipse |

> **Chaîne recommandée :** EclipseHDR-1-Convert → EclipseHDR-2-Align ☾ + `stack` (par vitesse) → EclipseHDR-2-Align ☾ (co-alignement) → EclipseHDR-3-FusionHDR → EclipseHDR-4-Corona → GHS. Voir la [procédure complète](docs/Procedure_Complete_FR.md).
>
> Les scripts sont numérotés dans l'ordre de la chaîne : lancez-les de 1 à 5. Avec un **seul jeu de poses bracketées**, l'empilement par vitesse n'a pas lieu d'être — voir la procédure complète pour savoir où reprendre.

---

## Programme autonome — `eclipse-hdr` *(phase 1)*

Une **seconde voie**, sans Siril : tous les RAW dans un dossier, un pipeline en étapes
indépendantes, un TIFF 32 bits linéaire à chaque étape, et un export 16 bits à tout
moment pour Photoshop, DxO ou Affinity. Chaque étape est lançable seule,
interruptible et reprenable — le dossier projet porte son propre journal de bord.

```bash
python3 -m venv .venv && .venv/bin/pip install -e .
.venv/bin/eclipse-hdr scan   ~/totalite     # inventaire par vitesse (EXIF seuls)
.venv/bin/eclipse-hdr decode ~/totalite     # RAW → linéaire + masque de saturation
.venv/bin/eclipse-hdr stack  ~/totalite     # un master par vitesse
.venv/bin/eclipse-hdr export 03_stack/master_1-160.tif -o pour_photoshop.tif
```

Inventaire, décodage, empilement et export **fonctionnent et sont validés sur RAW
réels** ; l'empilement a été comparé à Siril 1.4.4 sur les mêmes données (médiane
exacte au bit près, percentile : 1 pixel divergent sur 2 880 000). Alignement,
fusion HDR, couronne, composition et interface graphique restent à porter.

- 🇫🇷 [Programme autonome FR](docs/Programme_Autonome_FR.md)
- 🇬🇧 [Standalone program EN](docs/Programme_Autonome_US.md)

---

## Guides

**Procédure complète** — de la prise de vue à l'image finale : conversion, alignement et
empilement par exposition, fusion HDR, révélation de la couronne, finition. Inclut les
**précautions de sécurité oculaire** (filtre retiré à C2 / remis à C3), le dépannage, et
une annexe décrivant l'effet de chaque réglage de chaque écran.

- 🇫🇷 [Procédure complète FR](docs/Procedure_Complete_FR.md)
- 🇬🇧 [Full procedure EN](docs/Procedure_Complete_US.md)

Documentation par outil :

- **EclipseHDR-2-Align** — 🇫🇷 [FR](docs/EclipseHDR-2-Align_FR.md) · 🇬🇧 [EN](docs/EclipseHDR-2-Align_US.md)

Les autres scripts sont documentés dans la procédure complète : chaque phase décrit
son outil, et l'**annexe** détaille l'effet de chaque réglage de chaque écran.

---

## Voir aussi

Les outils d'**analyse et de mesure** pour Siril (mesures interactives, comptage de
particules, relief 3D, planche-contact, animation) sont dans le dépôt
**[SirilJ](https://github.com/LaurentVoillot/SirilJ)**.

> `EclipseHDR-2-Align.py` fait aussi l'alignement **multi-points de la surface solaire**
> (mode ☼), hors éclipse. Le `SirilJ_SolarAlign.py` du dépôt SirilJ est l'aligneur solaire
> d'origine, par StackReg ou ECC — une transformation globale, sans mode Lune.

---

## Langues de l'interface

Les scripts sont **bilingues**. L'interface suit la langue de Siril (*Préférences → Général → Langue*) :

- **anglais** par défaut ;
- **français** si Siril est en français (traduction intégrée aux scripts) ;
- **toute autre langue** : déposez à côté du script un fichier `<nom du script>.<langue>.json`
  (par exemple `EclipseHDR-4-Corona.de.json`) — table `{"texte anglais": "traduction"}`.
  Un texte non traduit reste en anglais ; une traduction dont les marqueurs `{…}` diffèrent de
  l'original est ignorée (avec un avertissement dans la console).

Pour forcer une langue : variable d'environnement `ECLIPSEHDR_LANG` (`en`, `fr`, `de`, `pt_BR`…).
Pour écrire une traduction :

```bash
python3 tools/i18n_template.py scripts/EclipseHDR-4-Corona.py > EclipseHDR-4-Corona.de.json
python3 tools/i18n_template.py scripts/EclipseHDR-4-Corona.py --check EclipseHDR-4-Corona.de.json
```

Le premier produit un modèle (valeurs vides à remplir, `--lang fr` le préremplit avec le français),
le second vérifie le fichier. Les traductions sont les bienvenues en *pull request*.

---

## Installation

1. Copier `scripts/*.py` dans le dossier de scripts de Siril (ex. `~/siril/scripts/`).
2. Dans Siril : **Scripts → Rafraîchir**, puis lancer le script voulu.
3. Les dépendances Python manquantes sont installées automatiquement au premier lancement.

## Prérequis

- **Siril 1.3+**, **Python 3.10+** (via `sirilpy`)
- `EclipseHDR-3-FusionHDR` / `EclipseHDR-4-Corona` / `EclipseHDR-5-Composite` : `numpy`, `astropy`, `scipy`, `PyQt6`
- `EclipseHDR-2-Align` : `numpy`, `astropy`, `scipy`, `opencv-python`, `PyQt6`
- `EclipseHDR-1-Convert` : `exifread`, `PyQt6` (+ `exiftool` pour les RAW type CR3). Son bouton **⛓ Enchaînement automatique** appelle aussi `EclipseHDR-2-Align` (même dossier requis) : il faut alors les dépendances d'Align, installées à la première utilisation du bouton.

---

## Flux résumé

```
RAW bracketé → EclipseHDR-1-Convert (tri par vitesse + dématriçage)
   → Align ☾ puis stack med/rej -nonorm -32b   (1 master par vitesse — ou tout cela
                                                d'un clic : ⛓ Enchaînement automatique)
   → Align ☾                                    (co-alignement des masters)
   → EclipseHDR-3-FusionHDR                     (→ HDR 32 bits linéaire)
   → EclipseHDR-4-Corona                        (couronne révélée)
   → EclipseHDR-5-Composite                     (facultatif : Lune, étoiles)
   → Siril (GHS en mode luminance, saturation, export)
```

> ⚠️ Deux règles qui conditionnent tout le reste : **`set32bits` avant l'empilement**
> (sinon la couronne faible se terrasse), et **`-nonorm` à l'empilement** (toute
> normalisation casse la relation valeur ∝ pose × luminance dont dépend la fusion HDR).

---

## Crédits

- **FNRGF** — Fourier Normalizing Radial-Graded Filter (Druckmüllerová, Morgan & Habbal, *ApJ* 2011)
- **MGN** — Multi-Scale Gaussian Normalization (Morgan & Druckmüller, *Solar Physics* 2014)
- **ACHF** / détail tangentiel — d'après Druckmüller (*Contrib. Astron. Obs. Skalnaté Pleso* 2006)
- **Variance minimale** — Granados et al. 2010, reconstruction HDR optimale
- **Fusion d'expositions** — Mertens, Kautz & Van Reeth (*Pacific Graphics* 2007)
- Bibliothèques : numpy, astropy, scipy, opencv-python, exifread, PyQt6

## Licence

[GPL-3.0-or-later](LICENSE). Chaque script porte l'en-tête `SPDX-License-Identifier: GPL-3.0-or-later`.
