# Procédure complète — éclipse totale, du RAW à l'image finale

**Chaîne Siril + scripts Python**, de la conversion des RAW jusqu'à l'étirement final.

> **Interface multilingue.** Les scripts suivent la langue de Siril : **anglais** par défaut, **français** si Siril est en français, et toute autre langue pour laquelle un fichier de traduction `<script>.<langue>.json` est déposé à côté du script (voir le [README](../README.md#langues-de-linterface)). Les libellés cités dans ce guide sont les libellés français.

---

## ⚠ Sécurité — vue & matériel (à lire en premier)

**En dehors de la totalité, le Soleil reste dangereux pour les yeux et le capteur.** La photosphère est visible pendant toutes les phases partielles (avant C2, après C3) : la regarder — ou la viser — sans protection cause des **brûlures rétiniennes irréversibles et indolores**, et peut détruire le capteur ou provoquer un incendie.

| Moment | Yeux | Optique / appareil |
|---|---|---|
| **Phases partielles** (avant C2, après C3) | **Lunettes éclipse certifiées ISO 12312-2** uniquement. Jamais à l'œil nu, ni dans un viseur / des jumelles / un télescope sans filtre. | **Filtre solaire certifié** (ex. Baader AstroSolar) **devant** l'objectif, en permanence. |
| **Totalité** (entre C2 et C3, **seulement**) | Observation à l'œil nu **autorisée** — c'est le seul moment. | Photo **sans filtre** autorisée. |

- **À C2 / fin du diamant** : retirez le filtre **seulement** une fois les grains de Baily et le diamant disparus, totalité pleinement installée.
- **À C3 / réapparition du diamant** : la photosphère revient **brutalement**. **Remettez le filtre et cessez toute observation directe à l'instant où le diamant réapparaît** — n'attendez pas : une fraction de seconde suffit à blesser.
- Connaissez vos **horaires de contact (C2, C3)** précis, gardez le filtre **prêt à remettre**, et prévenez toute personne présente. En cas de doute : **filtre en place**.

> Les lunettes éclipse protègent **les yeux**, pas l'appareil ; le filtre d'objectif protège **l'appareil**, pas vos yeux si vous regardez ailleurs. Les deux sont nécessaires pendant les phases partielles.

---

## Vue d'ensemble

```mermaid
flowchart TD
    A[RAW du bracket] -->|EclipseHDR-1-Convert| B[FITS triés par vitesse<br/>1-4000/ 1-160/ 2s/]
    B -->|Align ☾ + stack med| C[1 master par vitesse]
    C -->|Align ☾| D[Masters co-alignés]
    D -->|FusionHDR v1.2| E[HDR linéaire 32 bits]
    E -->|Corona v1.1| F[Couronne révélée]
    F -->|EclipseHDR-5-Composite<br/>optionnel| G[Couches Lune / étoiles]
    G -->|Siril : SCNR + GHS| H[Image finale]
```

| Phase | Outil | Entrée → Sortie |
|---|---|---|
| 1 | `EclipseHDR-1-Convert.py` | RAW → FITS triés par vitesse |
| 2 | `EclipseHDR-2-Align.py` (☾) + Siril `stack` | Sous-poses → 1 master par vitesse |
| 3 | `EclipseHDR-2-Align.py` (☾) | Masters → masters co-alignés |
| 4 | `EclipseHDR-3-FusionHDR.py` | Masters → HDR linéaire |
| 5 | `EclipseHDR-4-Corona.py` | HDR → couronne révélée |
| 6 | `EclipseHDR-5-Composite.py` *(option)* | + Lune, couronne interne, protubérances, étoiles |
| 7 | Siril | SCNR, débruitage, GHS → image finale |

### Un seul jeu de bracketing ? Sautez l'empilement

La phase 2 aligne puis empile les poses **d'une même vitesse**. Si vous n'avez photographié
qu'un seul jeu — une pose par vitesse, sans répéter le bracket pendant la totalité — il n'y
a rien à empiler : **sautez la phase 2** et passez de la phase 1 à la [phase
3](#phase-3--co-alignement-des-masters). Vos poses converties tiennent lieu de masters.

| Phase | Plusieurs jeux par vitesse | **Un seul jeu** |
|---|---|---|
| 1 · Conversion et tri par vitesse | oui | oui |
| 2 · Align ☾ + empilement par vitesse | oui | **sautée** |
| 3 · Co-alignement | oui | oui — **reprenez ici** |
| 4 à 7 | inchangées | inchangées |

> **La phase 3, elle, ne se saute pas.** Entre la pose à 1/4000 s et celle à 2 s, la monture
> a bougé et la Lune a avancé : sans co-alignement, la fusion HDR superposerait des images
> décalées.

> **Ce que vous perdez, et qu'aucun réglage ne rattrape :** sans empilement, chaque niveau
> reste une pose unique, donc beaucoup plus bruitée — la couronne externe en souffre le
> plus. C'est le prix d'un seul jeu ; pour la prochaine éclipse, trois à cinq images par
> palier changent tout (voir *Pour la prochaine éclipse*).

---

## Phase 0 — Préparation

### Prérequis

- **Siril 1.3+** avec le support des scripts Python (`sirilpy`).
  *Les commandes de ce guide ont été vérifiées sur **Siril 1.4.4**.*
- Les scripts dans le dossier de scripts de Siril (`~/siril/scripts/`).
- **`exiftool`** si vous shootez en **CR3** (Canon R5/R6/R7…) ou autre conteneur récent.
  Sans lui, `exifread` couvre déjà CR2, NEF, ARW, DNG, ORF, RAF…
  L'installation dépend du système :

  **macOS** (avec [Homebrew](https://brew.sh)) :
  ```bash
  brew install exiftool
  ```

  **Windows** — au choix :
  ```powershell
  winget install OliverBetz.ExifTool
  ```
  ou, sans gestionnaire de paquets : télécharger le *Windows Executable* sur
  <https://exiftool.org>, le décompresser, **renommer `exiftool(-k).exe` en
  `exiftool.exe`**, puis placer ce fichier **et le dossier `exiftool_files`
  qui l'accompagne** dans un dossier présent dans la variable `PATH`
  (par exemple `C:\Windows`). Le dossier `exiftool_files` doit rester à côté de
  l'exécutable, sinon `exiftool` ne démarre pas.

  **Linux** — selon la distribution :
  ```bash
  sudo apt install libimage-exiftool-perl     # Debian, Ubuntu, Mint
  sudo dnf install perl-Image-ExifTool        # Fedora
  sudo pacman -S perl-image-exiftool          # Arch, Manjaro
  ```

  **Vérifier** l'installation, dans un terminal (PowerShell sous Windows) :
  ```bash
  exiftool -ver
  ```
  Un numéro de version s'affiche. **Fermez et relancez Siril ensuite** : il
  hérite du `PATH` au moment de son démarrage et ne verrait pas l'outil sinon.

### Passer Siril en 32 bits — **indispensable**

Dans la console Siril :

```
set32bits
```

**Pourquoi c'est critique :** la couronne externe vaut environ 10⁻³ de la pleine échelle.
En 16 bits, il ne lui reste que ~65 niveaux → après étirement, des **terrasses** apparaissent
le long des isophotes (anneaux concentriques). En 32 bits flottant : continu.

Ce réglage doit être actif **avant l'empilement** (phase 2) — c'est là qu'il se joue.

### Arborescence de départ

```
totalité/
  raw/          ← déposez ici tous vos RAW
```

---

## Phase 1 — Conversion et tri par vitesse

**Outil : `EclipseHDR-1-Convert.py`**

Chaque niveau d'exposition doit être aligné et empilé **séparément**. Première étape :
séparer les poses par temps d'exposition.

1. Lancez le script depuis Siril.
2. **Dossier RAW** : `totalité/raw` — **Sortie** : `totalité`.
3. **🔍 Analyser les RAW** : lit les EXIF sans rien convertir, et affiche le plan de rangement.
4. Cochez les vitesses à traiter (décochez pour ne prendre qu'une partie — les diamants
   par exemple).
5. **▶ Convertir la sélection**.

| Réglage | Valeur | Note |
|---|---|---|
| Tolérance | **3 %** | fusionne les arrondis APEX (1/1000 vs 1/1024) sans mélanger deux crans de ⅓ de diaph |
| Dématriçage | **coché** | `convert -debayer` |
| Mise en place | **Lien** | les RAW ne sont ni copiés ni déplacés (économise des dizaines de Go) |
| Passer en 32 bits | décoché | inutile ici (RAW 14 bits) ; à activer avant la phase 2 |

**Résultat :**

```
totalité/
  raw/
  1-4000/   ← FITS dématriçés + séquence
  1-1000/
  1-160/
  2s/
```

> 💡 Si des poses ressortent « inconnues », c'est la lecture EXIF : installez `exiftool`.

---

## Phase 2 — Alignement et empilement, vitesse par vitesse

**Outils : `EclipseHDR-2-Align.py` (mode ☾ Éclipse) puis `stack` de Siril**

> **Un seul jeu de bracketing ?** Une seule image par vitesse ne s'empile pas : sautez
> cette phase et passez à la [phase 3](#phase-3--co-alignement-des-masters).

### Pourquoi aligner sur la Lune ici

C'est **l'étape la plus importante de toute la chaîne** pour la qualité du limbe.

Pendant l'acquisition d'un même niveau, la Lune **avance**. Si vous empilez les sous-poses
sans les recaler sur elle, chaque master mélange « protubérance au début » et « Lune noire
à la fin » → une **morsure sombre définitive** dans le master. Aucune fusion en aval ne
peut la rattraper : l'information est détruite.

### Raccourci : l'enchaînement automatique

Dans `EclipseHDR-1-Convert.py`, le bouton **⛓ Enchaînement automatique** (à la place de
*Convertir la sélection*) fait toute cette phase à votre place. Après la conversion, pour
chaque vitesse :

1. ouvre `EclipseHDR-2-Align` sur les FITS qui viennent d'être créés, détecte la Lune et
   aligne, sans clic ;
2. **si l'alignement est allé jusqu'au bout** (toutes les poses alignées), empile selon le
   nombre de poses — mêmes règles que le tableau d'empilement plus bas ;
3. range `master_<vitesse>.fit` dans `masters/`, au même niveau que les dossiers de vitesse.

À la fin, Siril est déjà positionné dans `masters/` : passez directement à la
[phase 3](#phase-3--co-alignement-des-masters).

À savoir :

- **Pause automatique.** Si la détection est douteuse (limbe introuvable, ou confiance en
  rouge sur au moins une pose), la fenêtre d'Align reste ouverte : vérifiez les cercles
  bleus, corrigez, puis cliquez *Aligner sur la Lune*. La case **Vérifier la Lune avant
  chaque alignement** impose cette pause à chaque vitesse.
- **Arrêter = tout arrêter.** *⏹ Arrêter* dans Align, ou la fermeture de sa fenêtre, interrompt
  l'enchaînement : rien n'est empilé pour cette vitesse ni pour les suivantes. Les masters
  déjà faits restent dans `masters/`. Un alignement arrêté en cours de route laisse des
  `aligned_*.fit` et un `aligned_.seq` **partiels** : ils ne servent pas de preuve de
  réussite, l'enchaînement ne se fie qu'au fait que *toutes* les poses ont été alignées.
- **Une seule pose pour une vitesse** : ni alignement ni empilement, la pose convertie est
  recopiée comme master.
- **`EclipseHDR-2-Align.py` doit être dans le même dossier que `EclipseHDR-1-Convert.py`.**
  À la première utilisation du bouton, ses dépendances (dont `opencv-python`) peuvent
  s'installer : patientez.

Vous préférez garder la main vitesse par vitesse ? La procédure manuelle suit.

### Pour chaque dossier de vitesse

1. Dans Siril, **définissez le dossier de la vitesse comme répertoire de travail (*home*)**
   (ex. `1-160/`) : bouton *Home* (icône maison) de la barre d'en-tête, ou dans la console :
   ```
   cd "/chemin/vers/totalité/1-160"
   ```
   (guillemets si le chemin contient des espaces). Puis chargez la séquence du dossier.
   Le *home* compte : l'alignement écrit `aligned_*.fit` dans ce dossier (par défaut), et la commande
   `stack aligned_` de l'étape 5 les cherche **là** — avec un autre *home*, elle ne trouve
   rien.
2. Lancez **`EclipseHDR-2-Align.py`** → mode **☾ Éclipse — Lune (inter-poses)**.
   La séquence courante se charge automatiquement.
   > 💡 **Le bouton vert est toujours la prochaine étape** : *Ajouter* tant que la liste est
   > vide, puis *Détecter la Lune*, puis *Aligner sur la Lune*. C'est un guide, pas une
   > contrainte : rien n'est bloqué.
3. **↻ Détecter la Lune (toutes)**, puis vérifiez les cercles bleus (surtout sur les
   confiances orange/rouge). Corrigez au clic-glissé si besoin.
4. **▶ Aligner sur la Lune** → produit `aligned_*.fit` + `aligned_.seq`.
5. Empilez dans la console Siril — voir la configuration détaillée ci-dessous, par exemple
   pour 4 à 6 poses :

   ```
   stack aligned_ rej p 0.2 0.1 -nonorm -32b -out=master_1-160
   ```

### Configuration d'empilement recommandée

> Syntaxe vérifiée sur **Siril 1.4.4** :
> ```
> stack seqfilename { sum | min | max } [-output_norm] [-out=] [-maximize] [-upscale] [-32b]
> stack seqfilename { med | median } [-nonorm|-norm=] [-fastnorm] [-rgb_equal] [-output_norm] [-out=] [-32b]
> stack seqfilename { rej | mean } [type] [sigma_bas sigma_haut] [-rejmap] [-nonorm|-norm=] …
> ```
> Types de rejet : `n`(aucun) `p`(percentile) `s`(sigma) `m`(médiane) `w`(Winsorized,
> défaut) `l`(ajustement linéaire) `g`(GESDT) `a`(k-MAD).

**Choisissez selon le nombre d'images par vitesse** (c'est le seul critère qui compte ici) :

| Images / vitesse | Méthode | Commande |
|---|---|---|
| **2 – 3** | médiane | `stack aligned_ med -nonorm -32b -out=master_1-160` |
| **4 – 6** | rejet percentile | `stack aligned_ rej p 0.2 0.1 -nonorm -32b -out=master_1-160` |
| **7 et plus** | rejet Winsorized | `stack aligned_ rej w 3 3 -nonorm -32b -out=master_1-160` |

Le percentile est l'algorithme prévu pour les petits lots (≤ 6 images) ; au-delà, le
Winsorized est plus robuste sur les valeurs aberrantes (rayons cosmiques, pixels chauds,
avion ou satellite qui traverse).

### Les trois règles à ne pas enfreindre

1. **`-nonorm` est obligatoire.** Toute normalisation à l'empilement casse la relation
   radiométrique (valeur ∝ temps de pose × luminance) sur laquelle repose toute la fusion
   HDR. Sans lui : des paliers impossibles à corriger ensuite.

2. **Jamais `sum`.** L'empilement additif multiplie l'échelle du master par le nombre
   d'images — et vos vitesses n'ont pas forcément le même nombre de poses. Les masters
   seraient alors dans des échelles incohérentes entre eux. `med` et `rej`/`mean`
   retournent une **moyenne** : même échelle qu'une pose unique, donc l'`EXPTIME` de
   l'en-tête garde son sens. (Au passage, `sum` n'accepte même pas `-nonorm`.)

3. **Jamais `-maximize` ni `-upscale`.** Ils changent les dimensions de sortie ; les
   masters n'auraient plus tous le même cadre et FusionHDR refuserait la fusion
   (« Dimensions différentes »).

### Options utiles / à éviter

| Option | Verdict | Pourquoi |
|---|---|---|
| `-nonorm` | ✅ **toujours** | préserve la radiométrie |
| `-32b` | ✅ **toujours** | force la sortie en 32 bits, même si `set32bits` a été oublié |
| `-out=master_<vitesse>` | ✅ | nommage clair pour la phase 3 |
| `-rejmap` | 💡 diagnostic | écrit la carte des pixels rejetés — **vérifiez que vos protubérances n'y figurent pas** |
| `-output_norm` | ❌ | renormalise chaque master **indépendamment** → détruit le rapport d'échelle entre vitesses |
| `-rgb_equal` | ❌ | égalise les fonds RVB par master → dérive de couleur d'un master à l'autre |
| `-weight=…` | ❌ | inutile (toutes les poses d'un niveau ont la même exposition) et modifie l'échelle effective |
| `-norm=…`, `-fastnorm` | ❌ | voir règle 1 |
| `-filter-…` | — | inopérant : nos séquences n'ont pas de données de qualité issues de la registration Siril. Écartez les poses ratées à la main dans la séquence |

> 💡 **Vérification rapide du résultat :** les masters doivent être d'autant plus brillants
> que la pose est longue, dans le rapport des temps de pose. Chargez-en deux et comparez
> une même zone non saturée de la couronne : si le rapport des valeurs ne colle pas au
> rapport des `EXPTIME`, c'est qu'une normalisation s'est glissée quelque part.

Répétez pour chaque vitesse.

**Rassemblez ensuite les masters dans un même dossier** — créez `masters/` à côté des
dossiers de vitesse, et déplacez-y chaque `master_<vitesse>.fit` (Siril l'a écrit dans
le dossier de la vitesse, son *home* du moment). La phase 3 en dépend : voir ci-dessous.

```
totalité/
  raw/
  1-4000/  1-1000/  1-160/  2s/
  masters/   ← master_1-4000.fit, master_1-1000.fit, master_1-160.fit, master_2s.fit
```

---

## Phase 3 — Co-alignement des masters

**Outil : `EclipseHDR-2-Align.py` (mode ☾ Éclipse)**

> **Phase 2 sautée ?** Vos poses converties tiennent lieu de masters. La phase 1 en a mis
> une par dossier de vitesse : **copiez-les d'abord dans un même dossier `masters/`**
> (voir le prérequis ci-dessous), puis utilisez *Ajouter → Dossier*. Tout le reste de
> cette phase est identique.

Les masters de vitesses différentes ne sont pas cadrés pareil. Il faut les recaler entre
eux — et le seul repère commun entre une pose « diamant » et une pose « couronne pleine »
est le **disque lunaire** (la corrélation classique de Siril échoue : le contenu diffère
trop d'un niveau à l'autre).

> ⚠️ **Prérequis : tous les masters dans le même dossier** (`masters/`, voir fin de la
> phase 2). C'est indispensable : l'alignement écrit ses `aligned_*.fit` — et
> `aligned_.seq` — dans le dossier de la **première** pose de la liste. Avec des masters
> éparpillés dans les dossiers de vitesse, les résultats iraient dans l'un d'eux, à côté
> des `aligned_*.fit` de la phase 2 — mêmes noms, donc des **fichiers écrasés**.
> Ne mettez dans `masters/` que les masters : « Ajouter → Dossier » prend *tous* les
> FITS qu'il y trouve, y compris d'anciens `aligned_*.fit` d'un essai précédent.

1. Dans Siril, définissez **`masters/` comme répertoire de travail (*home*)** :
   `cd "/chemin/vers/totalité/masters"`.
2. `EclipseHDR-2-Align.py` → mode **☾ Éclipse**, puis **Ajouter → Dossier** et choisissez
   `masters/` (ou **Ajouter → FITS** et sélectionnez-les tous).
3. **↻ Détecter la Lune (toutes)** — la détection s'adapte automatiquement
   (centroïde du disque enclos pour les poses lumineuses, ajustement de limbe par RANSAC
   pour le diamant).
4. Vérifiez chaque cercle. Astuce : réglez un centre parfait sur une pose nette, puis
   **⊕ Appliquer le centre affiché à toutes les poses** (la Lune bouge à peine entre les
   niveaux d'un même bracket).
5. **▶ Aligner sur la Lune**.

**Résultat :** `aligned_00001.fit …` dans `masters/` — `EXPTIME` préservé dans les en-têtes, et valeurs
divisées par une **constante du format** (65535 pour les FITS 16 bits). Ce diviseur étant
le même à chaque exécution, les masters restent comparables entre vitesses : c'est la
condition pour que FusionHDR lise les bons rapports.

---

## Phase 4 — Fusion HDR

**Outil : `EclipseHDR-3-FusionHDR.py`**

1. La séquence ouverte dans Siril est chargée d'office au lancement (jusqu'à 40 images).
   Sinon **Ajouter → FITS / Séquence / Dossier** : les masters co-alignés. Les temps de pose
   sont lus dans les en-têtes — vérifiez la colonne *Expo (s)*.
2. **Mode : Zones non saturées (spatial)** (défaut).
3. **▶ Fusionner**, puis **Enregistrer + charger dans Siril**
   (`hdr_merge.fit` dans le dossier de travail de Siril, chargé en 32 bits).

> **Le cercle lunaire voyage avec l'image.** Align ☾ l'inscrit dans l'en-tête de
> chaque pose recalée (`MOONX`, `MOONY`, `MOONR`), FusionHDR le recopie dans le HDR, et
> Corona comme EclipseHDR-5-Composite le reprennent tels quels — plus besoin de « Détecter le
> centre ». Siril conserve ces mots-clés au chargement et à l'enregistrement, la voie
> *⟳ Image Siril* les transmet donc aussi. Le journal de FusionHDR le confirme.

### Réglages

| Réglage | Défaut | Rôle |
|---|---|---|
| Seuil saturation | **0,85** | on fusionne sous le coude non linéaire du capteur |
| Transition | **0,20** | zone de mélange en intensité (autres modes) |
| Marge zone saturée | **20 px** | la saturation contamine son voisinage (bavure, halo) |
| Fondu spatial | **20 px** | rampe sur la **distance** au masque, pas sur l'intensité |
| Protubérances : superposition sans halo | **coché**, N = **3** | union des protubérances de N poses courtes |
| Limbe mono-pose | **décoché** | zone à règle différente, dont la frontière peut se voir comme un cercle — voir A4 |
| Coude hautes lumières | **0,85** | compression douce au lieu de l'écrêtage → le cœur garde son modelé |
| Calibration croisée | **coché** | recale gain + offset entre poses (anti-paliers) |

> Les réglages propres au mode *Zones* sont regroupés dans leur propre encadré, qui
> n'apparaît que dans ce mode ; en *Mertens*, les réglages sans effet (seuil, coude, fond,
> calibration) sont grisés. Le panneau défile : sur un petit écran, les boutons d'action
> restent visibles en bas.

### Ce que fait le mode « Zones »

Le relais entre poses se fait sur la **distance aux zones saturées**, donc **loin de la
saturation, en pleine zone linéaire** où les poses concordent → plus de marche le long des
isophotes. Les protubérances sont ensuite **superposées sans leur halo** : de chaque pose
courte, seuls les excès localisés au-dessus de la ligne de base azimutale sont extraits,
puis on prend l'**union** des N époques (aucune protubérance n'est érodée, aucun halo mélangé).

### À surveiller dans le journal

- ⚠ **« Poses en entiers 8/16 bits détectées »** → refaites la phase 2 avec `set32bits`.
- Les **cercles lunaires détectés par pose** : si les centres bougent de plusieurs pixels,
  la dérive lunaire est réelle (normal, elle est gérée).
- « Protubérances : union de 3 pose(s) courte(s), N px ajoutés (sans halo) ».

---

## Phase 5 — Rehaussement de la couronne

**Outil : `EclipseHDR-4-Corona.py`**

Trois méthodes. **Le détail tangentiel est le défaut** : c'est lui qui donne les
meilleurs résultats.

| Méthode | Principe | Quand l'utiliser |
|---|---|---|
| **Détail tangentiel (ACHF)** *(défaut)* | flou le long des arcs, soustrait → seules les structures **radiales** ressortent | **par défaut** — n'amplifie que ce qui dépasse le plancher de bruit, et préserve la tonalité du HDR |
| **MGN** | normalisation locale multi-échelle | repli quand le centre n'est pas fiable : il ne l'utilise pas |
| **FNRGF** | (I − moyenne)/σ par séries de Fourier azimutales, ordre réglable | champ à bon SNR, jusqu'au bord |

> Le détail tangentiel et FNRGF sont des méthodes **radiales** : elles partent du centre
> du disque, repris de l'en-tête (phase 4). FNRGF est à écarter quand la couronne externe
> est noyée dans le bruit : la normalisation l'étire alors à plein contraste.

### Marche à suivre (détail tangentiel)

1. Le HDR est déjà chargé dans Siril → **⟳ Image Siril**
   (ou **Fichier…** pour ouvrir `hdr_merge.fit` directement).
2. **Vérifiez le centre.** S'il vient de l'en-tête, le journal affiche « Cercle lunaire lu
   dans l'en-tête » et il n'y a rien à faire. Sinon, **◎ Détecter le centre** puis
   contrôlez le cercle bleu au limbe en zoomant — corrigez au clic-glissé (centre) et
   Maj+molette (rayon). Un rayon trop grand mange la couronne interne.

> C'est le point qui conditionne tout le reste : un centre faux donne un résultat
> médiocre sans jamais le signaler.

3. **Rayon max couronne** : Ctrl+molette jusqu'à ce que le cercle ambré pointillé englobe
   juste la couronne visible → les coins bruités passent en noir.
4. Arc **8°**, force **1,0–2,0**.
5. **▶ Appliquer**, puis **Enregistrer + charger dans Siril**.

### Si vous passez à MGN

Le groupe *Centre* disparaît : MGN est purement local, il n'utilise ni centre ni rayon.
Réglez **Échelles** (Standard), **Contraste k** (0,7) et **Global ↔ détail h** (0,7) —
voir l'annexe A5.

> 💡 Combinaison possible si le SNR le permet : **FNRGF** (aplatir) → enregistrer → recharger
> → **Détail tangentiel** (affûter) → GHS.

---

## Phase 6 — Composite *(optionnel, expérimental)*

**Outil : `EclipseHDR-5-Composite.py`**

Ajoute au HDR des couches issues des poses alignées. C'est une composition **assumée comme
esthétique**, plus radiométrique.

| Couche | Source | Réglages clés |
|---|---|---|
| ☾ **Lune** (clair de Terre) | médiane des N poses longues | N = 3, *Retirer le halo interne* coché, niveau 3 % |
| 🌟 **Couronne interne** | une pose de référence, choisie à la main | portée 40 % du rayon, opacité 100 % |
| 🔥 **Protubérances** | poses courtes | **épaisseur d'anneau 4 px**, saturation couleur **×2** |
| ✶ **Étoiles** | poses longues, hors couronne | seuil 6σ, rayon min 2,5 × R, confirmation croisée |

Deux points de terrain :

- **Épaisseur d'anneau = 4 px.** Avec un anneau large, les racines des streamers sont
  elles aussi des « excès au-dessus de la médiane azimutale » et se font booster comme de
  fausses protubérances.
- **Saturation couleur ×2** : le GHS écrase la chrominance près du blanc ; sans
  pré-amplification, le rose des éruptions disparaît à l'étirement.

> Si la superposition sans halo de FusionHDR v1.2 (phase 4) vous convient déjà, la couche
> protubérances du composite fait double emploi — ne gardez que la Lune et/ou les étoiles.

---

## Phase 7 — Finition dans Siril

1. **Vert résiduel** — les capteurs Bayer donnent une dominante verte à la couronne :
   ```
   rmgreen
   ```
   (SCNR, *Suppression du bruit chromatique vert*).

2. **Débruitage** *(optionnel, sur données linéaires)* — plus efficace **avant** l'étirement :
   ```
   denoise
   ```

3. **GHS — Generalized Hyperbolic Stretch** : c'est l'étirement tonal final.

   > **Choisissez le mode luminance / préservation des couleurs**, pas « canaux
   > indépendants » : ce dernier blanchit le limbe et fait disparaître les protubérances
   > roses.

   Procédez par petits incréments successifs plutôt qu'un seul étirement violent.

4. **Saturation** — un coup de saturation après l'étirement finit de faire ressortir les
   protubérances et les nuances de la couronne.

5. Export : `savetif`, `savejpg`, ou *Fichier → Enregistrer sous*.

---

## Récapitulatif des réglages

| Étape | Réglage | Valeur |
|---|---|---|
| Siril | Profondeur | **32 bits** (`set32bits`) |
| EclipseHDR-1-Convert | Tolérance / dématriçage | 3 % / coché |
| Empilement (phase 2) | 2–3 images | `med -nonorm -32b` |
| | 4–6 images | `rej p 0.2 0.1 -nonorm -32b` |
| | 7 images et + | `rej w 3 3 -nonorm -32b` |
| | À proscrire | `sum`, `-output_norm`, `-rgb_equal`, `-maximize` |
| FusionHDR v1.2 | Mode | Zones non saturées |
| | Seuil saturation / transition | 0,85 / 0,20 |
| | Marge / fondu spatial | 20 px / 20 px |
| | Protubérances (union N) | coché, N = 3 |
| | Coude hautes lumières | 0,85 |
| Corona v1.1 | Méthode | **Détail tangentiel** (défaut), arc 8°, force 1–2 — MGN si le centre est douteux |
| | Rayon max couronne | réglé au cercle ambré |
| EclipseHDR-5-Composite | Anneau protubérances | **4 px**, saturation ×2 |
| Siril | Étirement | GHS **mode luminance** |

---

## Dépannage

| Symptôme | Cause | Correctif |
|---|---|---|
| **Taches noires au limbe** | la Lune a dérivé pendant l'empilement d'un niveau → morsure figée dans le master | **Phase 2** : réaligner sur la Lune *avant* d'empiler. C'est le seul vrai correctif |
| **Paliers / niveaux concentriques** | poses discordantes (EXIF arrondis, capteur non linéaire, ciel variable) | mode **Zones**, calibration croisée, marge 20 → 40 px |
| **Terrasses dans la couronne faible** | chaîne en 16 bits | `set32bits` **avant** l'empilement, puis tout refaire depuis la phase 2 |
| **Cœur cramé, sans modelé** | écrêtage dur en sortie | **Coude** 0,85 → 0,70 |
| **Coins bruités après Corona** | égalisation d'un champ sans signal | **Rayon max couronne**, ou méthode Détail tangentiel |
| **Rendu « marbré », fond gris** | FNRGF sur un champ dominé par le bruit | passer au **Détail tangentiel** |
| **Protubérances qui disparaissent au stretch** | le GHS écrase la chrominance | GHS **mode luminance** + saturation ×2 dans le composite |

---

## Notes et limites

- **Les scripts sont numérotés dans l'ordre de la chaîne** (`EclipseHDR-1-` à
  `EclipseHDR-5-`). `EclipseHDR-3-FusionHDR.py` et `EclipseHDR-4-Corona.py` proposent leurs
  modes côte à côte dans le même écran : vous pouvez comparer les méthodes sur les mêmes
  données, sans changer de script.
- **EclipseHDR-5-Composite est encore en v0.1** — les niveaux sont à ajuster à l'œil, il n'y a pas de
  vérité radiométrique.
- Une image ne peut pas révéler ce qui n'a pas été enregistré : si le cœur de la couronne
  est déjà saturé jusque dans votre pose la plus courte, aucun réglage ne le récupérera.
  Idem pour les morsures figées dans un master.

### Pour la prochaine éclipse — prise de vue

- **ISO et ouverture fixes**, ne faire varier que la vitesse. Changer l'ISO change le gain
  et la non-linéarité → paliers garantis à la fusion.
- **3 à 5 images par palier**, balayage 1/4000 s → 2 s par pas de 1 EV, répété tant que
  dure la totalité.
- Chaque niveau en **rafales rapprochées dans le temps** (et non étalé sur toute la
  totalité) : c'est la parade à la racine contre les morsures lunaires.
- **RAW**, réduction de bruit pose longue **désactivée**, obturateur électronique,
  mise au point scotchée.
- **Des flats** avec le montage exact — ils élimineront le vignettage qu'on voit sinon
  dans les coins.
- Protubérances : rafales **très courtes (1/1000–1/4000)** juste après C2 et juste avant C3.
- Lumière cendrée / étoiles : poses de **1–4 s au milieu de la totalité**, cadrées avec de
  la marge autour de la couronne.

---

# Annexe — effet de chaque réglage

Référence champ par champ, écran par écran. Pour chaque réglage : sa valeur par défaut,
sa plage, et **ce qui change si vous l'augmentez ou le diminuez**.

> Convention : ⬆ = effet quand on **augmente** la valeur, ⬇ = quand on la **diminue**.
> Les valeurs marquées **⚠** sont celles qui cassent quelque chose si on les touche à la légère.

---

## A1 — EclipseHDR-1-Convert

### Dossiers

| Champ | Défaut | Effet |
|---|---|---|
| **RAW** | `<dossier Siril>/raw` | Dossier scanné. Seuls les fichiers d'extension reconnue sont lus ; les sous-dossiers sont ignorés. |
| **Sortie** | dossier parent des RAW | Où sont créés les sous-dossiers par vitesse. Le pointer sur un dossier contenant déjà des FITS déclenche le garde-fou (groupe ignoré). |

### Regroupement

| Champ | Défaut | Plage | Effet |
|---|---|---|---|
| **Tolérance (%)** | 3,0 | 0–25 | Écart relatif sous lequel deux poses vont dans le même groupe. ⬆ fusionne des vitesses distinctes (à 26 % on mélange deux crans de ⅓ de diaph) ; ⬇ à 0 sépare `1/1000` et `1/1024`, qui sont pourtant la même vitesse arrondie par le boîtier. |
| **Préfixe séquence** | *(vide)* | — | Nom de base des FITS et de la séquence. Vide → `1-160_00001.fit`. Utile si un nom commençant par un chiffre gêne. |

### Conversion

| Champ | Défaut | Effet |
|---|---|---|
| **Dématriçage** | coché | Décoché, les FITS gardent la matrice de Bayer brute — inutilisable pour la suite de cette chaîne. |
| **Mise en place** | Lien | *Lien* : 0 octet, les RAW ne bougent pas. *Copie* : duplique les RAW (des dizaines de Go) — à réserver aux systèmes qui refusent les liens. |
| **Passer Siril en 32 bits** | décoché | ⬆ double la taille des FITS **sans gain** (les RAW sont en 14 bits). À activer **avant l'empilement**, pas ici. |
| **Vider le dossier cible** ⚠ | décoché | Supprime tous les `.fit/.fits/.seq` du sous-dossier. Sans lui, un groupe contenant des FITS étrangers est **ignoré** plutôt que corrompu. |

### Boutons

| Bouton | Effet |
|---|---|
| **▶ Convertir la sélection** | Conversion seule, vitesse par vitesse. La suite (alignement, empilement) reste à faire à la main — phase 2. |
| **⛓ Enchaînement automatique** | Convertit, puis pour chaque vitesse : alignement sur la Lune → empilement choisi d'après le nombre de poses → `master_<vitesse>.fit` dans `masters/`. Voir *Raccourci* en phase 2. Exige `EclipseHDR-2-Align.py` dans le même dossier. |
| **☐ Vérifier la Lune avant chaque alignement** | Utilisé par l'enchaînement. Décochée (défaut), l'alignement part seul si la détection est fiable et s'arrête de lui-même sinon. Cochée, pause à chaque vitesse pour contrôler les cercles. |
| **⏹ Arrêter** | Interrompt la conversion ; pendant l'enchaînement, arrête tout (l'empilement en cours se termine d'abord — c'est une commande Siril indivisible). |

---

## A2 — EclipseHDR-2-Align, mode ☼ Soleil

### Image de référence

| Champ | Défaut | Effet |
|---|---|---|
| **Mode** | Meilleure netteté | Détermine la géométrie finale de toute la série. *Meilleure netteté* analyse toutes les images (plus lent au départ, meilleur résultat). *Manuel* + **Index** si vous savez laquelle est la meilleure. |

### Alignement multi-points

| Champ | Défaut | Plage | Effet |
|---|---|---|---|
| **Correction locale** | coché | — | Décoché → translation globale seule : rapide, mais la turbulence n'est plus corrigée. |
| **Boîte (px)** | 128 | 48–384 | Taille du patch de mesure. ⬇ suit un détail plus fin mais devient instable sur le bruit ; ⬆ plus robuste, mais lisse la déformation et rate les variations rapides. |
| **Pas de grille (px)** | 64 | 16–256 | Espacement des points. ⬇ champ plus fin, calcul plus long (le temps croît en 1/pas²) ; ⬆ champ plus grossier. Garder ≈ moitié de la boîte. |
| **Décalage local max (px)** | 12 | 2–64 | Au-delà, le point est rejeté. ⬇ trop bas rejette de vrais décalages en forte turbulence ; ⬆ laisse passer des mesures aberrantes qui déforment l'image. |
| **Passes de raffinement** | 2 | 1–4 | ⬆ affine le champ (résidu ÷ ~1,3 par passe) sans flou supplémentaire — les cartes sont composées, l'image n'est rééchantillonnée **qu'une fois**. Coût : durée × N. |

### Sortie & intégration

| Champ | Défaut | Effet |
|---|---|---|
| **Préfixe** | `mp_` | Nom du sous-dossier isolé **et** de la séquence. L'isolement évite que `convert` mélange originaux et images alignées. |
| **Convertir / Empiler / Charger** | cochés | Enchaînent les commandes Siril. Décocher *Empiler* si vous préférez empiler à la main avec des options plus fines. |
| **Méthode** | `sum` | ⚠ Pour la chaîne éclipse, préférez **`med`** ou **`rej`** : `sum` multiplie l'échelle par le nombre d'images (voir phase 2). |

---

## A3 — EclipseHDR-2-Align, mode ☾ Éclipse

| Champ | Défaut | Plage | Effet |
|---|---|---|---|
| **Rayon lunaire (px)** | médiane détectée | 0–20000 | Rayon du cercle de contrôle. N'influence **pas** l'alignement lui-même (qui n'utilise que le centre) : c'est une aide visuelle pour valider la détection. |
| **Verrouiller au rayon médian** | — | — | Impose le rayon médian à toutes les poses — utile quand quelques détections dérivent. |
| **⊕ Appliquer le centre à toutes** | — | — | Le geste le plus rentable : réglez un centre parfait sur une pose nette et propagez-le. La Lune bouge à peine dans un bracket. |
| **Définir la pose affichée comme référence** | meilleure confiance | — | Choisit la pose dont le centre sert de cible. Change le **cadrage** de toute la série, pas son échelle. C'est aussi l'image notée comme référence dans `aligned_.seq`. |
| **Dossier** | dossier des poses | — | Vide = à côté des poses. |
| **Créer aligned_.seq** | coché | — | Écrit la séquence directement : elle ne référence **que** les images alignées, même si d'autres FITS traînent. |

**Colonne Conf.** — confiance de détection : vert ≥ 0,15, orange ≥ 0,07, rouge en dessous.
Une valeur de 1,00 signifie disque sombre enclos détecté (le cas le plus sûr) ou centre posé
à la main. Contrôlez systématiquement les lignes orange et rouges.

---

## A4 — FusionHDR v1.2

### Fusion

| Champ | Défaut | Plage | Effet |
|---|---|---|---|
| **Mode** | Zones non saturées | — | *Zones* : masque de saturation + marge + fondu **spatial** (relais loin de la saturation). *Variance minimale* : pondération 1/variance, sans notion de zone. *Seuil* / *Pondéré* : modes simples, par intensité. *Mertens* : rendu tone-mappé, ignore les temps de pose. |
| **Pleine échelle** | Auto | — | Valeur considérée comme saturation matérielle. *Auto* = max des poses. Forcer *1.0* si vos FITS sont normalisés, *65535* s'ils sont en 16 bits bruts. |
| **Seuil saturation** | 0,85 | 0,50–1,0 | Fraction de la pleine échelle au-delà de laquelle un pixel est déclaré saturé. ⬇ fusionne plus bas dans la plage linéaire du capteur (moins de paliers) mais utilise moins de signal ; ⬆ conserve plus de signal mais capte le haut non linéaire. |
| **Transition (× éch.)** | 0,20 | 0–0,5 | Largeur du fondu **en intensité** (modes autres que *Zones*). ⬆ adoucit les raccords. |
| **Marge zone saturée (px)** | 20 | 0–500 | Exclusion étendue autour de chaque zone saturée — la saturation contamine son voisinage (bavure, halo, non-linéarité). ⬆ **le réglage clé contre les paliers** ; trop haut = plus de bruit aux raccords (on s'appuie sur moins de poses). |
| **Fondu spatial (px)** | 20 | 1–500 | Longueur de la rampe de poids sur la **distance** au masque. ⬆ transition plus douce ; ⬇ vers 1 recrée un bord franc. |
| **Protubérances : superposition sans halo** | coché | — | Extrait de chaque pose courte les seuls excès au-dessus de la ligne de base azimutale, puis en fait l'**union**. Décocher si vos protubérances sont déjà correctes. |
| **…union des N courtes** | 3 | 1–5 | Nombre de poses courtes dont les protubérances sont superposées. ⬆ couvre plusieurs époques (protubérances des deux bords) ; l'union n'érode rien, contrairement à une médiane. |
| **…hauteur (× rayon Lune)** ⚠ | 0,15 | 0,02–1,0 | Hauteur de la bande de recherche au-dessus du limbe. ⬆ **au-delà de ~0,3 la bande capte les streamers** (eux aussi des excès azimutaux) et rehausse toute la couronne interne. |
| **Limbe mono-pose** | décoché | — | Force la bande du limbe à provenir d'une seule pose. C'est une zone à règle différente : **sa frontière peut se voir comme un cercle**. Le masque lunaire continu la rend inutile dans la plupart des cas. |
| **Coude hautes lumières** | 0,85 | 0,50–1,0 | Compression douce au lieu de l'écrêtage. ⬇ protège davantage le cœur (0,70 pour un cœur très brillant) ; 1,00 = écrêtage dur. Sans effet en *Mertens*. |

### Options

| Champ | Défaut | Effet |
|---|---|---|
| **Soustraire le fond** + **Percentile** | décoché / 5,0 | Pour le ciel profond. **À laisser décoché en éclipse** : la couronne n'a pas de « fond » à retirer. |
| **Normaliser la sortie à [0,1]** | coché | Sans effet quand toutes les poses partagent la même vitesse (l'échelle radiométrique est alors préservée volontairement). |
| **Calibration croisée (anti-bandes)** | coché | Recale gain + offset entre poses voisines. Se **désactive automatiquement** si le gain médian par cran sort de 0,80–1,25 : ce n'est plus un résidu mais un temps de pose faux — le journal le dit. |

### Boutons

| Bouton | Effet |
|---|---|
| **⟳ Séquence Siril courante** | Remplace la liste par les images de la séquence ouverte dans Siril (fait au lancement, sauf au-delà de 40 images — chaque pose est lue en entier). |
| **Estimer les expositions (recouvrement)** ⚠ | Calcule des rapports **relatifs** depuis les pixels communs non saturés, référence = 1. Dépanne quand les EXIF manquent, mais ces valeurs **ne sont pas des secondes** : l'`EXPTIME` écrit dans un master fusionné serait alors faux. Saisissez les vraies vitesses dès que vous les connaissez. |
| **⏹ Arrêter** | Interrompt la fusion à la fin de la pose en cours. |

### Colonne « Expo (s) »

Saisie acceptée : `0.004`, `0,004`, `1/250`, `1/1000 s`, `2s`. Une saisie invalide est
**refusée avec un message** (et non silencieusement annulée). Ces valeurs pilotent toute la
radiométrie : une erreur ici se propage à tout le reste.

---

## A5 — Corona v1.1

### Méthode

| Méthode | Quand l'utiliser |
|---|---|
| **Détail tangentiel (ACHF)** *(défaut)* | le meilleur rendu constaté — n'amplifie que ce qui dépasse le plancher de bruit, et préserve la tonalité du HDR |
| **MGN** | normalisation locale, sans centre ni masque — repli quand le centre n'est pas fiable |
| **FNRGF** | champ externe à bon SNR, avec un ordre réglable |

> Le groupe **Centre** n'apparaît que pour FNRGF et le tangentiel. MGN étant
> purement local, il ne s'affiche pas en mode MGN — et le pointage à la souris y est
> désactivé.

### Centre — méthodes radiales

| Champ | Défaut | Effet |
|---|---|---|
| **Rayon lunaire (px)** | détecté | Tout ce qui est en deçà passe en noir. ⬆ trop grand **mange la couronne interne** ; ⬇ trop petit laisse un liseré de Lune. |
| **Rayon max couronne (px)** | 0 (aucune limite) | Au-delà, tout passe en noir — supprime les coins bruités. Réglez au `Ctrl+molette` jusqu'à ce que le cercle ambré englobe juste la couronne visible. |

### FNRGF

| Champ | Défaut | Plage | Effet |
|---|---|---|---|
| **Ordre Fourier** | 8 | 1–40 | Nombre d'harmoniques azimutales. ⬇ (2–4) grandes structures, rendu naturel ; ⬆ (12–20) très aplati, détail fin, supprime les lobes sombres. |
| **Lissage radial** | 8,0 | 1–200 | Lissage du profil radial. ⬆ profil plus doux, moins sensible au bruit ; ⬇ suit les variations fines au risque d'absorber de vraies structures. |

### Détail tangentiel

| Champ | Défaut | Plage | Effet |
|---|---|---|---|
| **Arc de flou (°)** | 8,0 | 1–45 | Longueur d'arc du flou circulaire. ⬇ détail radial fin ; ⬆ structures radiales larges. |
| **Force** | 1,0 | 0,1–5,0 | Amplitude du détail ajouté. ⬆ accentue les streamers ; au-delà de ~2–3 le rendu durcit. |

### MGN

| Champ | Défaut | Plage | Effet |
|---|---|---|---|
| **Échelles** | Standard | 3 choix | *Fin* = détail serré, *Large* = grandes structures. |
| **Contraste k** | 0,7 | 0,1–3,0 | ⬆ renforce le détail local (borné par l'arctan, donc jamais d'écrêtage). |
| **Gamma global** | 3,2 | 1–6 | Tonalité de la composante globale. Effet **faible** sur le cramage (mesuré : 3,3 → 4,7 %). |
| **Global ↔ détail (h)** | 0,7 | 0–1 | Dosage entre tonalité globale et détail. ⬇ privilégie le détail. Effet faible sur le cramage. |

### Commun

| Champ | Défaut | Plage | Effet |
|---|---|---|---|
| **Réduction du bruit** | 2,0 | 0–10 | Plancher sous lequel l'écart-type local n'est plus divisé (× σ estimé) — aucun flou. ⬆ moins de grain dans les zones plates et le champ vide ; ⬇ vers 0 laisse le bruit s'amplifier. |
| **Coude hautes lumières** | 0,85 | 0,50–1,0 | **Le vrai levier contre la couronne cramée** : la sortie des filtres est bornée, seul cet étirement final écrête. Mesuré : 1,00 → 4,19 % de couronne interne cramée ; 0,85 → 0,80 % ; **0,75 → 0,00 %**. Sans effet en *Détail tangentiel*. |
| **Neutraliser la couronne** | 0 | 0–1 | **0 conserve les couleurs.** Au-delà, désature la couronne (blanche par nature) en préservant le rouge Hα, ce qui efface aussi ses nuances. Maximise le **rapport** de saturation couronne/protubérances : 1,6× à 0 → 74× à 0,8. La saturation absolue se remonte ensuite d'un curseur. |
| **Retirer la dominante** | coché | — | Balance des blancs mesurée sur la couronne seule, pixels rouges exclus pour ne pas blanchir les protubérances. |
| **Disque lunaire** | Image d'origine | 3 choix | Ce que devient l'intérieur du disque, avec un bord net sur le cercle. *Image d'origine* : le traitement ne s'applique qu'à l'**extérieur** du disque, qui garde le HDR tel quel (raccord à l'échelle de la sortie). *Au niveau du fond* : gris uniforme, la Lune est silhouettée. *Noir pur* : les méthodes radiales forcent le disque à 0, et ce noir absolu au milieu d'un fond gris devient le point le plus contrasté de l'image. |
| **Préserver la couleur** | coché | — | Décoché → sortie monochrome (la nouvelle luminance seule). |

### Boutons

| Bouton | Effet |
|---|---|
| **⏹ Arrêter** | Interrompt le filtre en cours. **La réponse n'est pas instantanée** : les filtres sont vectorisés (numpy), on ne peut pas sortir du milieu d'un calcul — l'arrêt est examiné entre deux opérations. Comptez la durée de l'opération en cours, bien moins que le filtre entier (11 à 34 s mesurés à 45 Mpx). MGN et FNRGF, qui bouclent sur les échelles et les ordres, réagissent plus vite. **Rien n'est publié** après un arrêt : l'image précédente reste affichée, car une couronne à demi traitée ressemble à une image valable et serait enregistrée comme telle par erreur. |

Fermer la fenêtre pendant un calcul demande l'arrêt, masque la fenêtre aussitôt, puis
attend la fin réelle du thread — la fenêtre n'est jamais détruite avec un calcul encore
en cours derrière elle.

---

## A6 — EclipseHDR-5-Composite

### Disque lunaire

| Champ | Effet |
|---|---|
| **Rayon (px)** | Définit où s'arrête la couche Lune et où commence l'anneau des protubérances. Vérifiez-le au zoom : c'est lui qui cadre les deux couches. |

### ☾ Lune — clair de Terre

| Champ | Défaut | Plage | Effet |
|---|---|---|---|
| **Poses longues (N)** | 3 | 1–50 | Nombre de poses les plus longues empilées (médiane) pour le disque. ⬆ moins de bruit, mais mélange davantage d'époques. |
| **Retirer le halo interne** | coché | — | Retire la diffusion de la couronne qui déborde sur le bord du disque, en conservant le piédestal cendré et les mers. |
| **Niveau (% couronne)** | 3,0 | 0,1–50 | Luminosité du disque, en % de la couronne interne. ⬆ disque plus visible ; au-delà de ~10 % le rendu devient irréaliste. |
| **Plancher du disque (%)** | 0,0 | 0–5 | Relève le disque à un gris sombre uniforme. **N'invente aucun détail** — purement cosmétique — mais le disque cesse de lire comme un trou. 0,10–0,30 suffit. |
| **Ignorer si disque vide** | coché | — | Mesure la structure du disque face au bruit ; si les poses longues y sont noires, la couche est **passée** au lieu d'amplifier du grain. Le journal donne le SNR mesuré. |

### 🌟 Couronne interne — pose de référence

Si l'une de vos poses (par exemple un `master_1-320`) rend mieux que Corona la couronne proche du limbe, on la **superpose** au résultat de Corona. Charger d'abord ce résultat comme image de base et ajouter les poses. La couche est cochée par défaut (décochez-la pour l'écarter) ; si sa case est décochée, ses réglages sont grisés.

| Champ | Défaut | Plage | Effet |
|---|---|---|---|
| **Pose** | la première de la liste | — | La pose superposée. Son contenu fait le masque : fenêtre radiale à partir du limbe, **zones blanches saturées exclues** (les trois canaux écrêtés ; un rouge seul écrêté, typique d'une protubérance Hα, est conservé), signal au-dessus du bruit (pas de grain collé), et seuil de luminosité (voir ci-dessous). |
| **Portée (% du rayon)** | 40 | 5–300 | Jusqu'où la pose remplace la base, depuis le limbe ; le bord extérieur est un fondu. ⬆ étend la zone ; au-delà du cœur de la couronne, la pose devient bruitée. |
| **Luminosité min. (% du max)** | 10 | 0–90 | **Ne superpose que ce qui est assez lumineux** dans la pose : le noir et le sombre sont laissés à la base. Seuil en % du point le plus clair de la pose dans la zone, avec une transition douce (de 0,5× à 1,5× le seuil). ⬆ ne garde que les parties brillantes (limbe, structures vives) ; 0 = seul le bruit est écarté. |
| **Opacité (%)** | 100 | 5–100 | Dosage entre la base et la pose. |

**Cœur saturé : la couleur est reprise du pourtour.** Une protubérance très brillante est parfois écrêtée sur les trois canaux dans la pose : son cœur y est blanc, la teinte est perdue. Elle est alors reconstituée à partir des pixels non saturés voisins (le rouge du bord est propagé vers l'intérieur), et la protubérance remplace la zone blanche de la base. Un cœur saturé dont le pourtour est neutre (couronne blanche) reste celui de la base. Si le rouge vous paraît trop orangé, choisissez une pose plus courte où le cœur n'est pas saturé.

Le **niveau est recalé rayon par rayon** sur la base : on reprend la structure et la couleur de la pose, pas sa luminosité, donc aucun saut aux bords du masque. Le disque lunaire et tout ce qui est au-delà de la portée ne sont pas touchés. La couche est appliquée **en dernier**, après la neutralisation, le rouge pur et le disque : sa couleur n'est pas retouchée, et **rien n'est modifié hors du masque** (le noir reste tel quel). Sa luminosité est plafonnée au maximum de la base, pour ne pas assombrir le reste de l'image.

### 🔥 Protubérances

| Champ | Défaut | Plage | Effet |
|---|---|---|---|
| **Poses courtes (N)** | 1 | 1–20 | Poses les plus courtes servant de source. |
| **Épaisseur anneau (px)** ⚠ | 4 | 2–2000 | **Fin (2–8) = protubérances du limbe seulement.** Large → les racines des streamers deviennent de fausses protubérances. |
| **Niveau (% couronne)** | 80 | 1–200 | Intensité ajoutée. |
| **Saturation couleur (×)** | 2,0 | 1–5 | Pré-amplifie la couleur pour qu'elle survive au GHS, qui écrase la chrominance près du blanc. ⬆ jusqu'à 3 si le rose disparaît encore. |
| **Sélectivité Hα (rouge)** | 0,7 | 0–1 | Ne rehausse que ce qui est réellement rouge. Rapport protubérances/streamers mesuré : 1,5× à 0 → **5,1× à 0,7**. C'est ce qui les fait ressortir dans une couronne brillante. |

> ⚠ **Ordre des opérations :** la purification du rouge est appliquée au détail **avant** la
> saturation. C'est essentiel — le renfort de saturation amplifie la teinte présente : sur un
> détail déjà un peu jaune (V ≈ R) il écrase le bleu et **fabrique** du jaune franc.
> Mesuré : teinte finale V/R = 0,81 (jaune) sans purification → **0,36 (rouge naturel) à 0,5**.

### ✶ Étoiles

| Champ | Défaut | Plage | Effet |
|---|---|---|---|
| **Seuil (σ)** | 6,0 | 3–20 | ⬇ détecte des étoiles plus faibles **et** des faux positifs ; ⬆ ne garde que les plus sûres. |
| **Rayon min (× R lune)** | 2,5 | 1,2–20 | En deçà, la couronne domine : aucune détection. ⬆ si la couronne est très étendue. |
| **Confirmation croisée** | coché | — | Exige la présence dans deux demi-empilements. Sur champ de bruit pur : **0 faux positif** dans les tests. |
| **Niveau (% couronne)** | 25 | 1–100 | Luminosité des étoiles rehaussées. |

### Couronne — couleur

| Champ | Défaut | Plage | Effet |
|---|---|---|---|
| **Neutraliser (Hα préservé)** | 0 | 0–1 | Comme dans Corona : 0 conserve les couleurs. **Si vous neutralisez déjà dans Corona, laissez à 0** pour ne pas désaturer deux fois. |
| **Retirer la dominante** | coché | — | Balance des blancs sur la couronne, pixels rouges exclus. Fonctionne même si *Neutraliser* vaut 0 (ce sont deux réglages indépendants). |
| **Rouge pur (retire le vert)** | 0,0 | 0–1 | Sur les pixels où le rouge domine le bleu, ramène le vert vers le bleu : le jaune/orange redevient rouge. Plus agressif que le SCNR de Siril, qui plafonne seulement le vert au niveau neutre. **0,5 donne un rouge naturel ; 1,0 est souvent trop franc.** |
| **Disque au niveau du fond** | coché | — | Garantie finale : si une couche a laissé le disque plus sombre que le fond de ciel, il y est ramené. Sans effet si Corona l'a déjà fait. |

### Boutons

| Bouton | Effet |
|---|---|
| **⏹ Arrêter** | Interrompt la composition. L'arrêt est examiné entre deux étapes (empilement, Lune, protubérances, étoiles, neutralisation, disque) et **à chaque pose** pendant l'empilement, qui est la phase la plus longue puisqu'elle lit un FITS par pose. **Rien n'est produit** après un arrêt — pas de composite partiel. |

Comme dans Corona, fermer la fenêtre pendant un calcul demande l'arrêt puis attend la
fin réelle du thread.

---

## A7 — Réglages à ne pas toucher sans raison

| Réglage | Pourquoi |
|---|---|
| `stack … **-nonorm**` | Toute normalisation casse la relation valeur ∝ pose × luminance dont dépend toute la fusion. |
| FusionHDR — **hauteur des protubérances** > 0,3 | Capte les streamers et rehausse toute la couronne interne. |
| FusionHDR — **Soustraire le fond** en éclipse | La couronne n'a pas de fond à retirer ; l'activer ampute le signal faible. |
| Corona — **Rayon lunaire** trop grand | Mange la couronne interne, définitivement. |
| EclipseHDR-1-Convert — **Vider le dossier cible** | Destructif ; le garde-fou par défaut est plus sûr. |
