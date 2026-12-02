# Soumission au dépôt officiel `siril-scripts`

Mémo de la procédure et texte prêt à coller pour la *merge request*.

- Dépôt : <https://gitlab.com/free-astro/siril-scripts> (GitLab, **pas** GitHub)
- Licence du dépôt : MIT au niveau racine, mais **chaque fichier garde la sienne** si
  elle est déclarée en en-tête — notre `SPDX-License-Identifier: GPL-3.0-or-later`
  prévaut donc, et c'est explicitement prévu par le README du dépôt.
- Aucune candidature ni droit particulier : *« It is not necessary to apply to join the
  FA / siril-scripts project or to have special permission. Simply opening a merge
  request on your fork is enough. »*

## Procédure

1. Créer un compte GitLab, puis **forker** `free-astro/siril-scripts`.
2. Créer une branche, par exemple `add-eclipsehdr-suite`.
3. **Générer le paquet**, puis créer le dossier **`EclipseHDR/`** à la racine du fork et y
   copier son contenu : les **quatre** scripts `1-Convert.py` à `4-Corona.py`
   (le préfixe `EclipseHDR-` est retiré des noms : le dossier le porte déjà).
   ```bash
   python3 tools/build_gitlab_package.py     # → dist/gitlab/EclipseHDR/
   ```
   **`EclipseHDR-5-Composite.py` n'est pas soumis** : encore expérimental, il reste sur
   GitHub (la MR y renvoie). Le générateur copie les scripts 1 à 4 sans toucher à
   `scripts/` et retire les quelques mentions de Composite ou du « cinq scripts »
   (il échoue si une référence à Composite subsiste).
   Le dossier donne un **sous-menu** dans Scripts → comme `VeraLux/`, `RC-Astro/`,
   `StarNetAstro/`, `SyQon/`. Un dossier local, hors dépôt officiel, ne le donne pas.
   Les dossiers de ces sous-menus ne contiennent que des scripts : pas de README à ajouter.
4. Commiter, pousser sur le fork.
5. Ouvrir la *merge request* : le modèle du dépôt se remplit tout seul, on remplace son
   contenu par le texte ci-dessous.

## Texte de la merge request

Le dépôt, son README et son modèle de MR sont en anglais : la MR l'est aussi.

---

### Description

This merge request adds **EclipseHDR**, a four-script suite for solar-eclipse HDR
processing, in a new top-level `EclipseHDR/` directory.

Totality exposures span an enormous dynamic range — the inner corona and the outer
corona are several thousand times apart in brightness — so a single exposure cannot
record the whole scene. The established answer is exposure bracketing, but the
processing chain it requires (grouping by shutter speed, aligning frames of wildly
different brightness, merging them while preserving radiometry, then revealing the
corona) has no equivalent in Siril today. These scripts cover that chain end to end.

The suite is numbered in processing order, so the sub-menu reads as the workflow itself:

| Script | Purpose |
|---|---|
| `1-Convert.py` | Reads EXIF and sorts bracketed RAWs into one sub-folder per shutter speed, then debayers via Siril's `convert`. RAWs are neither copied nor moved (temporary links). An optional **automatic chain** button then runs, for each speed: alignment (script 2) → stacking chosen from the frame count → master filed in `masters/`. |
| `2-Align.py` | Two alignment modes. **Eclipse**: registers frames of very different brightness on the lunar disc, the only feature they share (adaptive detection: enclosed dark disc, or limb by RANSAC for the diamond ring). **Sun**: multi-point registration of the solar surface with a local deformation field, which follows seeing that a global transform cannot. |
| `3-FusionHDR.py` | Radiometric HDR merge of bracketed, aligned, linear frames → linear 32-bit FITS. Five modes, including minimum-variance (MLE) weighting and a spatial unsaturated-zone blend. |
| `4-Corona.py` | Reveals the corona by removing the radial gradient: tangential detail (simplified ACHF), FNRGF or MGN. |

Two correctness points that the scripts enforce, because getting them wrong silently
ruins the merge:

- **Frames must be stacked with `-nonorm` and in 32-bit.** Any per-frame normalisation
  breaks the `value ∝ exposure × radiance` relation that the HDR merge depends on.
- **Full scale is taken from `BITPIX`, never from the data.** Deriving a scale factor
  from each run's own maximum made the same scene differ by a factor of ~29 between
  shutter speeds; reading it from the FITS format instead makes the speeds agree to
  within 1e-4.

The lunar-disc centre and radius found at the alignment stage travel through the chain
in the FITS header (`MOONX` / `MOONY` / `MOONR`): script 2 writes them, script 3 copies
them into the HDR, script 4 reads them. Siril preserves these unknown keywords through
load/save, so the centre no longer has to be re-detected on an already-processed image,
where a max-corona-radius cut can leave a circle sharper than the limb itself.

### Changes Made

New directory `EclipseHDR/` with four Python scripts. No existing file is modified.

All four use PyQt6 (not the deprecated `tksiril`), share one dark-theme stylesheet and
the same window layout, run their processing in a `QThread` so the UI never freezes, and
write their outputs through Siril so the result is loaded and ready. All four offer an
**Abort** button that leaves the previous result untouched.

### Not included

A fifth script, `EclipseHDR-5-Composite.py` (optional layered composite: earthshine,
inner corona from a reference exposure, prominences, stars), is still experimental and is
**not part of this merge request**. It is available in the GitHub repository for anyone who
wants to try it: <https://github.com/LaurentVoillot/Eclipse_HDR>. The four scripts here
are complete on their own and do not depend on it.

### Related Issues

None — this is a new contribution, not a fix.

### Additional Notes

**Platforms tested.** Developed and used on **macOS** (Apple silicon) with Siril 1.4.4.
Not yet exercised on Windows or Linux. Nothing in the code is platform-specific — no
shell invocation, no hard-coded separator, paths go through `pathlib` and are quoted
when passed to Siril commands — but I cannot claim those two platforms are verified, and
I will fix any report on them.

**External dependencies**, installed on first run via `sirilpy.ensure_installed`:

| Script | Requires |
|---|---|
| `1-Convert` | `PyQt6`, `exifread` — plus optional `exiftool` on `PATH`, only for RAW formats exifread cannot read (e.g. Canon CR3). The automatic-chain button additionally loads `2-Align` (same folder) and thus its dependencies, installed on first use of that button only |
| `2-Align` | `PyQt6`, `numpy`, `astropy`, `scipy`, `opencv-python` |
| `3-FusionHDR` | `PyQt6`, `numpy`, `astropy`, `scipy` |
| `4-Corona` | `PyQt6`, `numpy`, `astropy`, `scipy` |

The automatic chain imports `2-Align.py` from its own folder, so the four scripts must stay together in `EclipseHDR/` — which they do by design.

No script calls out to external software other than Siril itself, and the one optional
binary (`exiftool`) is detected, never required.

**On aborting, stated precisely.** The filters are fully vectorised (numpy / scipy),
with no per-pixel Python loop, so a running `map_coordinates` or `gaussian_filter`
cannot be exited from Python. Abort is therefore tested *between* operations: the
response time is the current operation, not zero. That is still a large improvement over
waiting out a whole filter, which was measured at 11–34 s on a 45 Mpx image. Where the
code does loop in Python — MGN over scales and FNRGF over Fourier orders —
the granularity is fine. An aborted run publishes no result at
all: a half-processed corona looks like a valid image and would otherwise be saved as
one by mistake.

Closing a window during a run requests the abort, hides the window immediately, then
waits for the thread to actually finish, so no window is ever destroyed with a worker
still writing into arrays it owns.

**Interface language.** The UI and inline help are **English by default** and switch to
**French** when Siril itself is set to French (`core.lang`, read through
`get_siril_config`). Any other language can be added without touching the code: drop a
`<script name>.<lang>.json` file next to the script (a `{"English text": "translation"}`
map; a missing entry stays in English, and an entry whose `{placeholders}` differ from the
original is ignored). The `ECLIPSEHDR_LANG` environment variable forces a language.
Source comments and docstrings are still partly in French. Full bilingual documentation
(FR + EN) lives in the upstream repository, linked from each script's header:
<https://github.com/LaurentVoillot/Eclipse_HDR>.

**Licence.** Each script carries `SPDX-License-Identifier: GPL-3.0-or-later` in its
header, which per this repository's README takes precedence over the repo-level MIT.

### Merge Request Checklists

- [x] The script complies with the Commands Reference (.SSF scripts) or sirilpy API (python scripts).
- [x] I have avoided unnecessary or excessive imports (python scripts).
- [x] I have included a version and licence in my script (a SPDX licence identifier is sufficient).
- [x] I have included author details and a means of contact (may be social media) for reporting issues.
- [x] I acknowledge I am responsible for maintaining my script and that unmaintained scripts may be removed if they stop working.
