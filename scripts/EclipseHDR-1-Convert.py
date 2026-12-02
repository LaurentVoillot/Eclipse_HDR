##############################################
# EclipseHDR-1-Convert
# Conversion RAW → FITS, rangés par vitesse d'obturation
# Version 1.0.0
##############################################
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Auteur  : Laurent Voillot
# Contact : https://github.com/LaurentVoillot
#           Signalements et suggestions : ouvrir une issue sur
#           https://github.com/LaurentVoillot/Eclipse_HDR/issues
# Dépôt   : https://github.com/LaurentVoillot/Eclipse_HDR
#
# Crédits
# -------
#   • Lecture EXIF : exifread (repli sur exiftool si présent)
#   • Conversion / dématriçage : Siril (commande `convert -debayer`)
#   • Interface : PyQt6 / conventions VeraLux

"""
EclipseHDR-1-Convert — prépare une session bracketée pour l'alignement.

Cas d'usage : totalité d'éclipse (ou diamants, ou toute série où seule la
VITESSE varie — ouverture et ISO constants). Chaque vitesse doit être
alignée et empilée séparément avant la fusion HDR : il faut donc d'abord
séparer les poses par temps d'exposition.

Ce que fait le script
---------------------
  1. lit le temps de pose EXIF de chaque RAW (sans rien convertir) ;
  2. regroupe les poses par vitesse (tolérance réglable) et affiche le
     plan de rangement — cochez/décochez les groupes à traiter (utile
     pour ne prendre qu'une partie, ex. les diamants) ;
  3. crée un sous-dossier par vitesse, nommé comme la vitesse avec « / »
     remplacé par « - » (1/160 s → « 1-160 », 2 s → « 2s ») ;
  4. y convertit les RAW en FITS **avec dématriçage**, via Siril, ce qui
     crée aussi la séquence `.seq` prête pour l'alignement.

Enchaînement automatique (bouton « ⛓ »)
---------------------------------------
Fait en plus, pour chaque vitesse, ce que le guide décrit en phase 2 :
  a. alignement sur la Lune, en ouvrant EclipseHDR-2-Align sur les FITS
     qui viennent d'être créés (détection puis alignement sans clic ; pause
     automatique si la détection est douteuse, ou si la case « Vérifier la
     Lune » est cochée) ;
  b. si l'alignement est allé jusqu'au bout — TOUTES les poses alignées —
     empilement choisi d'après leur nombre (médiane, percentile ou
     Winsorized, toujours -nonorm -32b) ;
  c. rangement de `master_<vitesse>.fit` dans `masters/`, au même niveau que
     les dossiers de vitesse.
Arrêter l'alignement d'une vitesse arrête tout l'enchaînement. Une vitesse
à une seule pose ne s'aligne ni ne s'empile : elle sert de master telle
quelle. Ce bouton exige EclipseHDR-2-Align.py dans le même dossier ; ses
dépendances (numpy, astropy, scipy, opencv-python) ne sont installées qu'à
la première utilisation du bouton.

Arborescence obtenue :

    totalité/
      raw/            ← vos RAW (inchangés)
      1-4000/         ← FITS + séquence de la vitesse 1/4000 s
      1-160/
      2s/
      masters/        ← (enchaînement automatique) un master par vitesse

Les RAW ne sont ni déplacés ni copiés : des liens temporaires sont posés
dans le dossier cible le temps de la conversion, puis retirés.

Compatibilité
-------------
• Siril 1.3+   • Python 3.10+ (via sirilpy)
• Dépendances : exifread, PyQt6
• Formats : tout ce que Siril/libraw sait lire. La lecture EXIF couvre
  les RAW TIFF (CR2, NEF, ARW, DNG, ORF, PEF, RAF…) ; pour les
  conteneurs récents (CR3…), installez `exiftool` — le script s'en sert
  automatiquement s'il est présent.
"""

import sys
import os
import html
import shutil
import subprocess
import importlib.util
from fractions import Fraction

try:
    import sirilpy as s
except ImportError:
    print("Error: sirilpy module not found.")
    sys.exit(1)

s.ensure_installed("exifread", "PyQt6")

from pathlib import Path
from typing import Optional

from PyQt6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QGridLayout,
    QLabel, QLineEdit, QPushButton, QComboBox, QCheckBox,
    QDoubleSpinBox, QProgressBar, QTextEdit, QFileDialog, QGroupBox,
    QTableWidget, QTableWidgetItem, QHeaderView, QAbstractItemView
)
from PyQt6.QtCore import Qt, QThread, pyqtSignal, QSettings, QTimer
from PyQt6.QtGui import QColor

VERSION = "1.0.0"

DARK_SS = """
QWidget            { background:#2b2b2b; color:#d4d4d4; font-size:11px; }
QMainWindow        { background:#2b2b2b; }
QPushButton        { background:#3c3c3c; color:#d4d4d4; border:1px solid #555;
                     border-radius:4px; padding:4px 10px; }
QPushButton:hover  { background:#4a4a4a; }
QPushButton:disabled { color:#666; border-color:#444; }
QPushButton#BtnGo  { background:#1e6b1e; color:#fff; font-weight:bold;
                     border:1px solid #2a9b2a; padding:6px 12px; }
QPushButton#BtnGo:hover    { background:#248c24; }
QPushButton#BtnGo:disabled { background:#333; color:#666; border-color:#444; }
QPushButton#BtnScan { background:#1e3d6b; color:#fff; border:1px solid #2a60a0;
                      padding:5px 10px; }
QPushButton#BtnScan:hover    { background:#255080; }
QPushButton#BtnScan:disabled { background:#333; color:#666; border-color:#444; }
QLineEdit          { background:#1e1e1e; border:1px solid #555; border-radius:3px;
                     padding:3px 6px; color:#d4d4d4; }
QComboBox          { background:#3c3c3c; border:1px solid #555; border-radius:3px;
                     padding:3px 6px; color:#d4d4d4; }
QComboBox QAbstractItemView { background:#2b2b2b; color:#d4d4d4;
                               selection-background-color:#555; }
QSpinBox, QDoubleSpinBox { background:#1e1e1e; border:1px solid #555;
                            border-radius:3px; padding:2px 4px; color:#d4d4d4; }
QCheckBox::indicator { width:14px; height:14px; border:1px solid #666;
                        border-radius:2px; background:#1e1e1e; }
QCheckBox::indicator:checked { background:#4caf50; border-color:#4caf50; }
QGroupBox          { border:1px solid #555; border-radius:4px;
                     margin-top:8px; padding-top:4px; }
QGroupBox::title   { subcontrol-origin:margin; subcontrol-position:top left;
                     padding:0 4px; color:#aaa; }
QProgressBar       { border:1px solid #555; border-radius:3px; background:#1e1e1e;
                     text-align:center; color:#d4d4d4; }
QProgressBar::chunk { background:#2a6f2a; }
QTextEdit          { background:#1a1a1a; border:1px solid #444; color:#b4b4b4;
                     font-family:monospace; font-size:10px; }
QTableWidget       { background:#1e1e1e; gridline-color:#3a3a3a; color:#d4d4d4; }
QTableWidget::item:selected { background:#3a5f3a; }
QHeaderView::section { background:#333; color:#aaa; padding:3px; border:1px solid #444; }
QScrollBar:vertical   { background:#2b2b2b; width:10px; }
QScrollBar::handle:vertical { background:#555; border-radius:5px; }
"""

# Extensions RAW / images que Siril (libraw) sait convertir.
RAW_EXT = {
    ".cr2", ".cr3", ".crw", ".nef", ".nrw", ".arw", ".srf", ".sr2", ".dng",
    ".orf", ".pef", ".ptx", ".raf", ".rw2", ".raw", ".rwl", ".mrw", ".srw",
    ".x3f", ".3fr", ".fff", ".iiq", ".mos", ".kdc", ".dcr", ".erf",
    ".tif", ".tiff", ".jpg", ".jpeg", ".png", ".bmp",
}


# ── Lecture du temps de pose ──────────────────────────────────────────────────
def _exposure_exifread(path: str):
    """→ (num, den, secondes) ou None."""
    try:
        import exifread
    except Exception:
        return None
    try:
        with open(path, "rb") as fh:
            tags = exifread.process_file(fh, details=False)
    except Exception:
        return None
    for key in ("EXIF ExposureTime", "Image ExposureTime"):
        t = tags.get(key)
        if t is not None and getattr(t, "values", None):
            try:
                r = t.values[0]
                num, den = int(r.num), int(r.den)
                if num > 0 and den > 0:
                    return num, den, num / den
            except Exception:
                pass
    return None


def _exposure_exiftool(path: str, exe: str):
    """Repli pour les conteneurs non-TIFF (CR3…) → (num, den, secondes)."""
    try:
        out = subprocess.run([exe, "-s3", "-n", "-ExposureTime", path],
                             capture_output=True, text=True, timeout=30)
        v = out.stdout.strip()
        if not v:
            return None
        sec = float(v)
        if sec <= 0:
            return None
        fr = Fraction(sec).limit_denominator(100000)
        return fr.numerator, fr.denominator, sec
    except Exception:
        return None


def speed_label(sec: float, num: Optional[int] = None,
                den: Optional[int] = None) -> str:
    """Nom de dossier pour une vitesse : 1/160 s → « 1-160 », 2 s → « 2s »,
    1,3 s → « 1s3 ». Jamais de « / » ni de « . » (noms de fichiers portables)."""
    if sec >= 1.0:
        if abs(sec - round(sec)) < 1e-6:
            return f"{int(round(sec))}s"
        txt = f"{sec:.2f}".rstrip("0").rstrip(".")
        return txt.replace(".", "s")
    if num == 1 and den and den > 1:
        return f"1-{den}"
    inv = 1.0 / sec
    return f"1-{int(round(inv))}" if inv >= 1 else f"1-{inv:.3g}".replace(".", "s")


def group_by_speed(entries, tol_pct: float):
    """Regroupe des poses triées par temps croissant.

    Deux poses sont dans le même groupe si leur écart relatif est sous la
    tolérance (par défaut 3 % : fusionne les arrondis APEX du type 1/1000
    vs 1/1024, sans mélanger deux crans de 1/3 de diaph, distants de 26 %).
    Retourne [{label, sec, num, den, files:[...]}] + la liste des inconnus.
    """
    known = [e for e in entries if e.get("sec")]
    unknown = [e for e in entries if not e.get("sec")]
    known.sort(key=lambda e: (e["sec"], e["path"]))
    groups = []
    for e in known:
        if groups:
            ref = groups[-1]["sec_ref"]
            if abs(e["sec"] - ref) <= (tol_pct / 100.0) * ref:
                groups[-1]["files"].append(e)
                continue
        groups.append({"sec_ref": e["sec"], "files": [e]})
    out = []
    for g in groups:
        mid = g["files"][len(g["files"]) // 2]          # pose médiane du groupe
        out.append({
            "label": speed_label(mid["sec"], mid.get("num"), mid.get("den")),
            "sec": mid["sec"], "num": mid.get("num"), "den": mid.get("den"),
            "files": g["files"],
        })
    return out, unknown


def speed_text(sec: float, num: Optional[int], den: Optional[int]) -> str:
    """Libellé lisible : « 1/160 s », « 2 s »."""
    if sec >= 1.0:
        return f"{sec:g} s"
    if num == 1 and den:
        return f"1/{den} s"
    return f"1/{round(1.0/sec)} s"


def place_file(src: str, dst: Path, mode: str) -> str:
    """Met le RAW à disposition dans le dossier cible : lien symbolique, à
    défaut lien dur, à défaut copie. Retourne la méthode réellement utilisée."""
    if mode == "copie":
        shutil.copy2(src, dst)
        return "copie"
    try:
        os.symlink(os.path.abspath(src), dst)
        return "lien"
    except Exception:
        pass
    try:
        os.link(src, dst)
        return "lien dur"
    except Exception:
        pass
    shutil.copy2(src, dst)
    return "copie"


def siril_safe_cmd(siril, *args) -> bool:
    try:
        siril.cmd(*args)
        return True
    except Exception:
        return False


def siril_safe_log(siril, msg: str):
    try:
        siril.log(msg)
    except Exception:
        pass


# ── Workers ───────────────────────────────────────────────────────────────────
class ScanWorker(QThread):
    progress = pyqtSignal(int, str)
    done     = pyqtSignal(object)
    error    = pyqtSignal(str)

    def __init__(self, files, parent=None):
        super().__init__(parent)
        self.files = files
        self._abort = False

    def abort(self):
        self._abort = True

    def run(self):
        exe = shutil.which("exiftool")
        n = len(self.files)
        entries = []
        n_tool = 0
        for i, p in enumerate(self.files):
            if self._abort:
                return
            r = _exposure_exifread(p)
            if r is None and exe:
                r = _exposure_exiftool(p, exe)
                if r is not None:
                    n_tool += 1
            entries.append({"path": p,
                            "num": r[0] if r else None,
                            "den": r[1] if r else None,
                            "sec": r[2] if r else None})
            if (i + 1) % 10 == 0 or i + 1 == n:
                self.progress.emit(int(100 * (i + 1) / n),
                                   _("Reading EXIF {v0}/{n}  —  {name}").format(v0=i+1, n=n, name=Path(p).name))
        if n_tool:
            self.progress.emit(100, _("({n_tool} file(s) read via exiftool)").format(n_tool=n_tool))
        self.done.emit(entries)


class ConvertWorker(QThread):
    progress = pyqtSignal(int, str)
    done     = pyqtSignal(int, int, bool)      # groupes OK, total, interrompu
    error    = pyqtSignal(str)

    def __init__(self, siril, params, parent=None):
        super().__init__(parent)
        self.siril = siril
        self.p = params
        self._abort = False

    def abort(self):
        self._abort = True

    def run(self):
        p = self.p
        groups = p["groups"]
        out_root = Path(p["out_root"])
        prefix = p["prefix"]
        mode = p["place_mode"]
        debayer = p["debayer"]
        purge_all = p["purge_all"]
        orig_wd = os.getcwd()
        n = len(groups)
        n_ok = 0

        if p["set32"]:
            if siril_safe_cmd(self.siril, "set32bits"):
                self.progress.emit(0, _("→ Siril switched to 32-bit."))

        try:
            for gi, g in enumerate(groups):
                if self._abort:
                    break
                label = g["label"]
                base = f"{prefix}{label}" if prefix else label
                target = out_root / label
                pc0 = int(100 * gi / n)
                self.progress.emit(pc0, _("━━ {v0} → {name}/  ({v2} images)").format(v0=speed_text(g['sec'], g.get('num'), g.get('den')), name=target.name, v2=len(g['files'])))
                try:
                    target.mkdir(parents=True, exist_ok=True)
                except Exception as e:
                    self.progress.emit(pc0, f"✗ {target} : {e}")
                    continue

                # Purge : nos propres sorties d'un run précédent (sinon `convert`
                # ré-intégrerait ces FITS dans la nouvelle séquence).
                try:
                    for pat in (f"{base}_*.fit", f"{base}_*.fits", f"{base}*.seq"):
                        for old in target.glob(pat):
                            old.unlink()
                    if purge_all:
                        for pat in ("*.fit", "*.fits", "*.seq"):
                            for old in target.glob(pat):
                                old.unlink()
                except Exception as e:
                    self.progress.emit(pc0, _("⚠ Partial purge: {e}").format(e=e))

                # FITS étrangers restants → `convert` les avalerait : on saute.
                strays = [f for f in target.iterdir()
                          if f.is_file() and f.suffix.lower() in (".fit", ".fits")]
                if strays:
                    self.progress.emit(pc0,
                        _("⚠ {v0} FITS already present in {name}/ and not produced by this script — group "
                          "skipped. Tick “Empty the target folder” or choose another output folder.").format(v0=len(strays), name=target.name))
                    continue

                # Liens temporaires, numérotés dans l'ordre chronologique.
                links = []
                used = set()
                try:
                    for i, f in enumerate(g["files"]):
                        if self._abort:
                            break
                        ext = Path(f["path"]).suffix.lower()
                        dst = target / f"_src_{i+1:05d}{ext}"
                        used.add(place_file(f["path"], dst, mode))
                        links.append(dst)
                except Exception as e:
                    self.progress.emit(pc0, _("✗ Set-up: {e}").format(e=e))
                    for l in links:
                        try: l.unlink()
                        except Exception: pass
                    continue

                if self._abort:
                    for l in links:
                        try: l.unlink()
                        except Exception: pass
                    break

                # Conversion par Siril, dans le dossier cible.
                ok = siril_safe_cmd(self.siril, f'cd "{target.resolve()}"')
                if not ok:
                    self.progress.emit(pc0, _("✗ cd failed: {target}").format(target=target))
                else:
                    args = ["convert", base] + (["-debayer"] if debayer else [])
                    ok = siril_safe_cmd(self.siril, *args)
                    if not ok and debayer:
                        self.progress.emit(pc0, _("⚠ convert -debayer failed — retrying without debayering."))
                        ok = siril_safe_cmd(self.siril, "convert", base)

                # Retrait des liens : ne restent que les FITS + la séquence.
                for l in links:
                    try: l.unlink()
                    except Exception: pass

                made = sorted(target.glob(f"{base}_*.fit")) + \
                       sorted(target.glob(f"{base}_*.fits"))
                if ok and made:
                    n_ok += 1
                    via = "/".join(sorted(used)) or "—"
                    self.progress.emit(int(100 * (gi + 1) / n),
                        _("✓ {name}/: {v1} FITS + sequence “{base}” ({via}).").format(name=target.name, v1=len(made), base=base, via=via))
                else:
                    self.progress.emit(int(100 * (gi + 1) / n),
                        _("✗ {name}/: conversion produced nothing.").format(name=target.name))
        finally:
            siril_safe_cmd(self.siril, f'cd "{orig_wd}"')

        self.done.emit(n_ok, n, self._abort)


def stack_command(n: int, out_name: str) -> list:
    """Commande Siril d'empilement d'un niveau, choisie sur le NOMBRE de poses.

    Mêmes règles que le guide (phase 2) : médiane pour 2-3 poses, rejet
    percentile pour 4-6, rejet Winsorized à partir de 7. Toujours `-nonorm`
    (toute normalisation casse la relation valeur ∝ pose × luminance dont la
    fusion HDR dépend) et `-32b`. Jamais `sum`, `-maximize`, `-upscale`."""
    tail = ["-nonorm", "-32b", f"-out={out_name}"]
    if n <= 3:
        return ["stack", "aligned_", "med"] + tail
    if n <= 6:
        return ["stack", "aligned_", "rej", "p", "0.2", "0.1"] + tail
    return ["stack", "aligned_", "rej", "w", "3", "3"] + tail


class StackWorker(QThread):
    """Un niveau : empile `aligned_` (ou, pour une pose unique, la recopie) puis
    range le master dans `masters/`."""
    progress = pyqtSignal(str)
    done     = pyqtSignal(bool, str)           # succès, message

    def __init__(self, siril, folder, label, n, masters, single=None, parent=None):
        super().__init__(parent)
        self.siril = siril
        self.folder = Path(folder)
        self.label = label
        self.n = n
        self.masters = Path(masters)
        self.single = single                    # chemin de la pose unique, sinon None

    def run(self):
        try:
            self.masters.mkdir(parents=True, exist_ok=True)
            dst = self.masters / f"master_{self.label}.fit"
            if self.single is not None:
                shutil.copy2(self.single, dst)
                self.done.emit(True, _("master_{label}.fit (single frame, copied)").format(label=self.label))
                return
            if not siril_safe_cmd(self.siril, f'cd "{self.folder.resolve()}"'):
                self.done.emit(False, _("cd failed: {folder}").format(folder=self.folder))
                return
            cmd = stack_command(self.n, f"master_{self.label}")
            self.progress.emit("   " + " ".join(cmd))
            ok = siril_safe_cmd(self.siril, *cmd)
            made = [self.folder / f"master_{self.label}{e}" for e in (".fit", ".fits")]
            made = [m for m in made if m.is_file()]
            if not (ok and made):
                self.done.emit(False, _("Siril stacking produced no master"))
                return
            os.replace(made[0], dst)            # remplace un master précédent
            self.done.emit(True, _("master_{label}.fit ({n} frames)").format(label=self.label, n=self.n))
        except Exception as e:
            self.done.emit(False, str(e))


# ── Fenêtre principale ────────────────────────────────────────────────────────
class ConvertWindow(QMainWindow):

    def __init__(self, siril):
        super().__init__()
        self.siril = siril
        self.setWindowTitle(_("EclipseHDR 1 · Convert — RAW sorted by shutter speed — v{VERSION}").format(VERSION=VERSION))
        self.setMinimumSize(980, 620)
        self.setStyleSheet(DARK_SS)

        self._entries = []
        self._groups = []
        self._unknown = []
        self._scan = None
        self._conv = None
        self._chain = None          # état de l'enchaînement automatique
        self._auto_run = False
        self._align_mod = None

        self._build_ui()
        self._restore_settings()
        self._guess_folders()

    # =========================================================================
    def _build_ui(self):
        central = QWidget(); self.setCentralWidget(central)
        h = QHBoxLayout(central); h.setContentsMargins(6, 6, 6, 6); h.setSpacing(8)

        left = QWidget(); left.setFixedWidth(340)
        lv = QVBoxLayout(left); lv.setContentsMargins(0, 0, 0, 0); lv.setSpacing(6)

        grp_d = QGroupBox(_("Folders"))
        gd = QGridLayout(grp_d)
        gd.addWidget(QLabel(_("RAW:")), 0, 0)
        self.ed_raw = QLineEdit()
        self.ed_raw.setPlaceholderText(_("folder containing the RAW files"))
        gd.addWidget(self.ed_raw, 0, 1)
        b1 = QPushButton("…"); b1.setFixedWidth(28); b1.clicked.connect(self._browse_raw)
        gd.addWidget(b1, 0, 2)
        gd.addWidget(QLabel(_("Output:")), 1, 0)
        self.ed_out = QLineEdit()
        self.ed_out.setPlaceholderText(_("folder where the sub-folders are created"))
        gd.addWidget(self.ed_out, 1, 1)
        b2 = QPushButton("…"); b2.setFixedWidth(28); b2.clicked.connect(self._browse_out)
        gd.addWidget(b2, 1, 2)
        self.btn_scan = QPushButton(_("🔍  Scan the RAW files"))
        self.btn_scan.setObjectName("BtnScan")
        self.btn_scan.clicked.connect(self._scan_raw)
        gd.addWidget(self.btn_scan, 2, 0, 1, 3)
        lv.addWidget(grp_d)

        grp_g = QGroupBox(_("Grouping"))
        gg = QGridLayout(grp_g)
        gg.addWidget(QLabel(_("Tolerance (%):")), 0, 0)
        self.spn_tol = QDoubleSpinBox()
        self.spn_tol.setRange(0.0, 25.0); self.spn_tol.setSingleStep(0.5)
        self.spn_tol.setDecimals(1); self.spn_tol.setValue(3.0)
        self.spn_tol.setToolTip(
            _("Two frames go into the same group if their relative difference\n"
              "is below this threshold. 3 % merges rounding differences (1/1000 vs 1/1024)\n"
              "without mixing two 1/3-stop steps (26 % apart)."))
        self.spn_tol.valueChanged.connect(self._regroup)
        gg.addWidget(self.spn_tol, 0, 1)
        gg.addWidget(QLabel(_("Sequence prefix:")), 1, 0)
        self.ed_prefix = QLineEdit("")
        self.ed_prefix.setPlaceholderText(_("(empty = folder name)"))
        self.ed_prefix.setToolTip(_("Base name of the FITS files and of the sequence.\n"
                                    "Empty: “1-160_00001.fit”. With “v”: “v1-160_00001.fit”."))
        gg.addWidget(self.ed_prefix, 1, 1)
        lv.addWidget(grp_g)

        grp_c = QGroupBox(_("Conversion"))
        gc = QGridLayout(grp_c)
        self.chk_debayer = QCheckBox(_("Debayer (colour RAW)"))
        self.chk_debayer.setChecked(True)
        self.chk_debayer.setToolTip(_("Siril command “convert -debayer”. Untick to keep the raw Bayer matrix."))
        gc.addWidget(self.chk_debayer, 0, 0, 1, 2)
        gc.addWidget(QLabel(_("Set-up:")), 1, 0)
        self.cmb_place = QComboBox()
        self.cmb_place.addItems([_("Link (fast, 0 bytes)"), _("Copy the RAW files")])
        self.cmb_place.setToolTip(_("The RAW files are made available in the target folder\n"
                                    "for the duration of the conversion, then removed. A link avoids\n"
                                    "duplicating tens of GB."))
        gc.addWidget(self.cmb_place, 1, 1)
        self.chk_32 = QCheckBox(_("Switch Siril to 32-bit"))
        self.chk_32.setToolTip(
            _("Global Siril setting. Useless here (the RAW files are 14-bit) and it\n"
              "doubles the size of the FITS files — but essential BEFORE stacking\n"
              "to avoid posterisation of the faint corona."))
        gc.addWidget(self.chk_32, 2, 0, 1, 2)
        self.chk_purge = QCheckBox(_("Empty the target folder before conversion"))
        self.chk_purge.setToolTip(_("Deletes every .fit/.fits/.seq file in the target\n"
                                    "sub-folder (not the RAW files). Use knowingly."))
        gc.addWidget(self.chk_purge, 3, 0, 1, 2)
        lv.addWidget(grp_c)

        hint = QLabel(_("One sub-folder per shutter speed is created in the output folder (1/160 s → "
                        "“1-160”), with the debayered FITS files and the sequence ready for "
                        "EclipseHDR-2-Align."))
        hint.setWordWrap(True); hint.setStyleSheet("font-size:8pt; color:#888;")
        lv.addWidget(hint)

        lv.addStretch()
        self.chk_pause = QCheckBox(_("Check the Moon before each alignment"))
        self.chk_pause.setToolTip(
            _("Automatic chain: after detection, stops so that you can check\n"
              "the blue circles before aligning. Unticked, the alignment starts\n"
              "by itself — but stops on its own if a detection is doubtful\n"
              "(limb not found or red confidence)."))
        lv.addWidget(self.chk_pause)
        self.btn_auto = QPushButton(_("⛓  Automatic chain"))
        self.btn_auto.setObjectName("BtnScan"); self.btn_auto.setEnabled(False)
        self.btn_auto.setToolTip(
            _("Converts the selection, then for each speed: alignment on the\n"
              "Moon (EclipseHDR-2-Align), stacking chosen from the number of frames, and\n"
              "filing of the master in “masters/” next to the speed folders.\n"
              "Stopping the alignment of one speed stops the whole chain."))
        self.btn_auto.clicked.connect(lambda: self._convert(chain=True))
        lv.addWidget(self.btn_auto)
        self.btn_go = QPushButton(_("▶  Convert the selection"))
        self.btn_go.setObjectName("BtnGo"); self.btn_go.setEnabled(False)
        self.btn_go.clicked.connect(lambda: self._convert())
        lv.addWidget(self.btn_go)
        self.btn_abort = QPushButton(_("⏹  Stop"))
        self.btn_abort.setEnabled(False); self.btn_abort.clicked.connect(self._abort_all)
        lv.addWidget(self.btn_abort)
        h.addWidget(left)

        right = QWidget()
        rv = QVBoxLayout(right); rv.setContentsMargins(0, 0, 0, 0); rv.setSpacing(4)
        grp_t = QGroupBox(_("Filing plan"))
        gt = QVBoxLayout(grp_t)
        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels([_("Speed"), _("Folder"), _("Images"), _("Exposure (s)")])
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        for c in (1, 2, 3):
            self.table.horizontalHeader().setSectionResizeMode(
                c, QHeaderView.ResizeMode.ResizeToContents)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        gt.addWidget(self.table)
        row = QHBoxLayout()
        b_all = QPushButton(_("Tick all")); b_all.clicked.connect(lambda: self._check_all(True))
        b_non = QPushButton(_("Untick all")); b_non.clicked.connect(lambda: self._check_all(False))
        row.addWidget(b_all); row.addWidget(b_non); row.addStretch()
        self.lbl_sum = QLabel("—"); self.lbl_sum.setStyleSheet("color:#999;")
        row.addWidget(self.lbl_sum)
        gt.addLayout(row)
        rv.addWidget(grp_t, stretch=3)
        self.prog = QProgressBar(); rv.addWidget(self.prog)
        self.log = QTextEdit(); self.log.setReadOnly(True); self.log.setFixedHeight(140)
        rv.addWidget(self.log)
        h.addWidget(right, stretch=1)

        self.statusBar().showMessage(_("Choose the RAW folder, then “Scan”."))

    # =========================================================================
    #  Dossiers
    # =========================================================================
    def _guess_folders(self):
        if self.ed_raw.text().strip():
            return
        cwd = Path(os.getcwd())               # dossier de travail de Siril
        for name in ("raw", "RAW", "Raw"):
            if (cwd / name).is_dir():
                self.ed_raw.setText(str(cwd / name))
                self.ed_out.setText(str(cwd))
                return
        self.ed_raw.setText(str(cwd))
        self.ed_out.setText(str(cwd.parent if cwd.parent != cwd else cwd))

    def _browse_raw(self):
        d = QFileDialog.getExistingDirectory(self, _("RAW folder"),
                                             self.ed_raw.text() or os.getcwd())
        if d:
            self.ed_raw.setText(d)
            if not self.ed_out.text().strip():
                self.ed_out.setText(str(Path(d).parent))

    def _browse_out(self):
        d = QFileDialog.getExistingDirectory(self, _("Output folder"),
                                             self.ed_out.text() or os.getcwd())
        if d:
            self.ed_out.setText(d)

    # =========================================================================
    #  Analyse
    # =========================================================================
    def _scan_raw(self):
        raw_dir = Path(self.ed_raw.text().strip() or ".")
        if not raw_dir.is_dir():
            self._log(_("✗ Folder not found: {raw_dir}").format(raw_dir=raw_dir))
            return
        files = sorted(str(f) for f in raw_dir.iterdir()
                       if f.is_file() and f.suffix.lower() in RAW_EXT)
        if not files:
            self._log(_("No convertible file in {raw_dir}.").format(raw_dir=raw_dir))
            return
        self.btn_scan.setEnabled(False); self._set_go(False)
        self.btn_abort.setEnabled(True); self.prog.setValue(0)
        self._log(_("━━ Scanning {v0} file(s) in {raw_dir}").format(v0=len(files), raw_dir=raw_dir))
        if not shutil.which("exiftool"):
            self._log(_("(exiftool not found: recent RAW formats such as CR3 may not be readable — install "
                        "it if some frames come out “unknown”.)"))
        self._scan = ScanWorker(files)
        self._scan.progress.connect(lambda v, m: (self.prog.setValue(v), self._log(m)))
        self._scan.done.connect(self._on_scan_done)
        self._scan.error.connect(lambda e: self._log(f"✗ {e}"))
        self._scan.finished.connect(self._set_idle)
        self._scan.start()

    def _on_scan_done(self, entries):
        self._entries = entries
        n_ok = sum(1 for e in entries if e.get("sec"))
        self._log(_("✓ Exposure time read from {n_ok}/{v1} file(s).").format(n_ok=n_ok, v1=len(entries)))
        self._regroup()

    def _regroup(self):
        if not self._entries:
            return
        self._groups, self._unknown = group_by_speed(self._entries, self.spn_tol.value())
        self._refresh_table()
        if self._unknown:
            self._log(_("⚠ {v0} file(s) without a readable exposure time — not filed (install exiftool, or "
                        "process them separately).").format(v0=len(self._unknown)))
        self._set_go(bool(self._groups))

    def _refresh_table(self):
        self.table.blockSignals(True)
        self.table.setRowCount(len(self._groups))
        for i, g in enumerate(self._groups):
            it0 = QTableWidgetItem(speed_text(g["sec"], g.get("num"), g.get("den")))
            it0.setFlags(it0.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            it0.setCheckState(Qt.CheckState.Checked)
            it1 = QTableWidgetItem(g["label"] + "/")
            it1.setForeground(QColor("#7ec77e"))
            it2 = QTableWidgetItem(str(len(g["files"])))
            it3 = QTableWidgetItem(f"{g['sec']:.6g}")
            for c, itm in enumerate((it0, it1, it2, it3)):
                if c:
                    itm.setFlags(itm.flags() & ~Qt.ItemFlag.ItemIsEditable)
                self.table.setItem(i, c, itm)
        self.table.blockSignals(False)
        self.lbl_sum.setText(_("{v0} speed(s) · {v1} image(s)").format(v0=len(self._groups), v1=sum(len(g['files']) for g in self._groups)))

    def _check_all(self, state: bool):
        st = Qt.CheckState.Checked if state else Qt.CheckState.Unchecked
        for i in range(self.table.rowCount()):
            it = self.table.item(i, 0)
            if it:
                it.setCheckState(st)

    def _selected_groups(self):
        out = []
        for i, g in enumerate(self._groups):
            it = self.table.item(i, 0)
            if it and it.checkState() == Qt.CheckState.Checked:
                out.append(g)
        return out

    # =========================================================================
    #  Conversion
    # =========================================================================
    def _convert(self, chain=False):
        groups = self._selected_groups()
        if not groups:
            self._log(_("No group ticked."))
            return
        out_root = Path(self.ed_out.text().strip() or ".")
        try:
            out_root.mkdir(parents=True, exist_ok=True)
        except Exception as e:
            self._log(_("✗ Output folder: {e}").format(e=e))
            return
        if chain and not self._align_path().is_file():
            self._log(_("✗ EclipseHDR-2-Align.py not found next to this script ({parent}). The chain needs "
                        "it: copy all the scripts into the same folder.").format(parent=self._align_path().parent))
            return
        self._auto_run = bool(chain)
        self._run_groups = groups
        self._run_out = out_root
        self._run_prefix = self.ed_prefix.text().strip()
        params = {
            "groups":     groups,
            "out_root":   str(out_root),
            "prefix":     self.ed_prefix.text().strip(),
            "place_mode": "copie" if self.cmb_place.currentIndex() == 1 else "lien",
            "debayer":    self.chk_debayer.isChecked(),
            "set32":      self.chk_32.isChecked(),
            "purge_all":  self.chk_purge.isChecked(),
        }
        self._set_go(False); self.btn_scan.setEnabled(False)
        self.btn_abort.setEnabled(True); self.prog.setValue(0)
        self._log(_("━━ Converting {v0} speed(s) → {out_root}").format(v0=len(groups), out_root=out_root))
        siril_safe_log(self.siril,
                       _("EclipseHDR-1-Convert — {v0} speed(s) in progress…").format(v0=len(groups)))
        self._conv = ConvertWorker(self.siril, params)
        self._conv.progress.connect(lambda v, m: (self.prog.setValue(v), self._log(m)))
        self._conv.done.connect(self._on_convert_done)
        self._conv.error.connect(lambda e: self._log(f"✗ {e}"))
        self._conv.finished.connect(self._set_idle)
        self._conv.start()

    def _on_convert_done(self, n_ok, n, aborted):
        self.prog.setValue(100)
        if aborted:
            self._log(_("⏹ Interrupted: {n_ok}/{n} speed(s) processed.").format(n_ok=n_ok, n=n))
            self._auto_run = False
            return
        msg = _("✓ Done: {n_ok}/{n} speed(s) converted.").format(n_ok=n_ok, n=n)
        self._log(msg)
        siril_safe_log(self.siril, _("EclipseHDR-1-Convert — {msg}").format(msg=msg))
        if self._auto_run:
            self._auto_run = False
            self._auto_begin()
        elif n_ok:
            self._log(_("→ In Siril: open a sequence in the sub-folder you want, or run EclipseHDR-2-Align "
                        "on it."))

    # =========================================================================
    #  ⛓  Enchaînement automatique : Align → empilement → masters/
    # =========================================================================
    def _set_go(self, on):
        self.btn_go.setEnabled(bool(on)); self.btn_auto.setEnabled(bool(on))

    def _align_path(self):
        return Path(__file__).resolve().with_name("EclipseHDR-2-Align.py")

    def _load_align(self):
        """Importe EclipseHDR-2-Align.py (nom à tirets : pas d'`import` ordinaire).

        À la première fois, ses dépendances (opencv…) peuvent s'installer : c'est
        pourquoi l'import n'est fait qu'au moment où on en a besoin."""
        if self._align_mod is None:
            self._log(_("Loading EclipseHDR-2-Align (the first time, its dependencies may be installed — "
                        "please wait)…"))
            QApplication.processEvents()
            spec = importlib.util.spec_from_file_location(
                "eclipsehdr_align", str(self._align_path()))
            mod = importlib.util.module_from_spec(spec)
            sys.modules["eclipsehdr_align"] = mod
            spec.loader.exec_module(mod)
            if hasattr(mod, "set_language"):
                mod.set_language(self.siril, _LANG)
            self._align_mod = mod
        return self._align_mod

    def _auto_begin(self):
        queue = []
        for g in self._run_groups:
            label = g["label"]
            base = f"{self._run_prefix}{label}" if self._run_prefix else label
            folder = self._run_out / label
            files = sorted(folder.glob(f"{base}_*.fit")) + \
                    sorted(folder.glob(f"{base}_*.fits"))
            if files:
                queue.append({"label": label, "folder": folder, "files": files})
        if not queue:
            self._log(_("✗ No speed converted: nothing to chain."))
            return
        self._chain = {"queue": queue, "total": len(queue), "done": [], "stopped": None,
                       "masters": self._run_out / "masters", "win": None, "cur": None,
                       "stack": None}
        self._set_go(False); self.btn_scan.setEnabled(False)
        self.btn_abort.setEnabled(True)
        self._log(_("━━ Chain: {v0} speed(s) → {masters}").format(v0=len(queue), masters=self._chain['masters']))
        self._auto_next()

    def _auto_next(self):
        c = self._chain
        if c is None:
            return
        if c["stopped"] or not c["queue"]:
            self._auto_end(); return
        item = c["queue"].pop(0)
        c["cur"] = item
        n = len(item["files"])
        idx = c["total"] - len(c["queue"])
        self._log(_("━━ [{idx}/{total}] {label} — {n} frame(s)").format(idx=idx, total=c['total'], label=item['label'], n=n))
        if n == 1:
            self._log(_("   A single frame: no alignment and no stacking, it is used as the master."))
            self._auto_stack(item, single=str(item["files"][0]))
            return
        try:
            mod = self._load_align()
            win = mod.AlignWindow(self.siril, autoload=False)
        except Exception as e:
            self._log(_("✗ Cannot load EclipseHDR-2-Align: {e}").format(e=e))
            c["stopped"] = item["label"]; self._auto_end(); return
        c["win"] = win
        win.chain_finished.connect(self._on_align_finished)
        win.show(); win.raise_()
        win.start_chain([str(f) for f in item["files"]], str(item["folder"]),
                        pause=self.chk_pause.isChecked())

    def _on_align_finished(self, ok):
        c = self._chain
        if c is None:
            return
        item = c["cur"]
        win = c.get("win"); c["win"] = None
        if win is not None:
            QTimer.singleShot(0, win.close)      # hors du slot : le thread finit d'abord
        seq_ok = (item["folder"] / "aligned_.seq").is_file()
        if c["stopped"] or not ok or not seq_ok:
            c["stopped"] = c["stopped"] or item["label"]
            self._log(_("⏹ Alignment of {label} stopped or incomplete — chain interrupted (no stacking).").format(label=item['label']))
            self._auto_end(); return
        self._log(_("✓ {label}: alignment done.").format(label=item['label']))
        self._auto_stack(item, single=None)

    def _auto_stack(self, item, single):
        c = self._chain
        n = len(item["files"])
        w = StackWorker(self.siril, item["folder"], item["label"], n,
                        c["masters"], single=single)
        c["stack"] = w
        w.progress.connect(self._log)
        w.done.connect(self._on_stack_done)
        w.start()

    def _on_stack_done(self, ok, msg):
        c = self._chain
        if c is None:
            return
        item = c["cur"]
        if not ok:
            c["stopped"] = item["label"]
            self._log(_("✗ {label}: {msg} — chain interrupted.").format(label=item['label'], msg=msg))
            self._auto_end(); return
        c["done"].append(item["label"])
        self._log(_("✓ {label} → masters/{msg}").format(label=item['label'], msg=msg))
        QTimer.singleShot(0, self._auto_next)

    def _auto_end(self):
        c = self._chain
        if c is None:
            return
        self._chain = None
        w = c.get("stack")
        if w is not None and w.isRunning():
            w.wait()
        if c["done"]:
            # La phase 3 se fait depuis masters/ : on y positionne Siril.
            siril_safe_cmd(self.siril, f'cd "{c["masters"].resolve()}"')
        k, tot = len(c["done"]), c["total"]
        if c["stopped"]:
            left = [i["label"] for i in c["queue"]]
            self._log(_("⏹ Chain stopped at “{stopped}”: {k}/{tot} master(s) in masters/.").format(stopped=c['stopped'], k=k, tot=tot) + (_(" Not processed: {v0}.").format(v0=', '.join(left)) if left else ""))
        else:
            self._log(_("✓ Chain finished: {k}/{tot} master(s) in {masters}").format(k=k, tot=tot, masters=c['masters']))
            self._log(_("→ Siril is now in masters/: phase 3 (EclipseHDR-2-Align, ☾ Eclipse → Add → Folder)."))
            siril_safe_log(self.siril, _("EclipseHDR-1-Convert — chain: {k}/{tot} masters.").format(k=k, tot=tot))
        self.prog.setValue(100)
        self._set_idle()

    def _set_idle(self):
        if self._chain is not None:       # enchaînement en cours : on reste « occupé »
            self.btn_abort.setEnabled(True)
            return
        self.btn_scan.setEnabled(True)
        self.btn_abort.setEnabled(False)
        self._set_go(bool(self._groups))

    def _abort_all(self, wait: bool = False):
        c = self._chain
        if c is not None:
            c["stopped"] = c["stopped"] or (c["cur"]["label"] if c["cur"] else "?")
            if c.get("win") is not None:
                c["win"].close()          # → chain_finished(False)
            if not wait:
                self._log(_("⏹ Stop requested — the stacking in progress (if any) finishes before stopping."))
        for w in (self._scan, self._conv):
            if w and w.isRunning():
                w.abort()
                if wait:
                    w.wait(5000)
        if not wait:
            self._log(_("⏹ Stop requested…"))

    # =========================================================================
    def _log(self, msg: str):
        esc = html.escape(str(msg))
        weight = "bold" if str(msg).lstrip().startswith(("⚠", "✗")) else "normal"
        self.log.append(f'<div style="font-weight:{weight}">{esc}</div>')
        self.log.ensureCursorVisible()
        self.statusBar().showMessage(str(msg))

    def _restore_settings(self):
        st = QSettings("VeraLux", "EclipseHDR-1-Convert")
        if st.contains("geometry"):
            self.restoreGeometry(st.value("geometry"))
        self.ed_raw.setText(st.value("raw_dir", ""))
        self.ed_out.setText(st.value("out_dir", ""))
        self.ed_prefix.setText(st.value("prefix", ""))
        self.chk_pause.setChecked(str(st.value("auto_pause", "false")).lower() == "true")

    def closeEvent(self, event):
        self._abort_all(wait=True)
        st = QSettings("VeraLux", "EclipseHDR-1-Convert")
        st.setValue("geometry", self.saveGeometry())
        st.setValue("raw_dir", self.ed_raw.text())
        st.setValue("out_dir", self.ed_out.text())
        st.setValue("prefix", self.ed_prefix.text())
        st.setValue("auto_pause", self.chk_pause.isChecked())
        super().closeEvent(event)


# ═══════════════════════════════════════════════════════════════════════════
#  Internationalisation / Internationalization
#
#  English is the default language. French is built in (_FR below). Any other
#  language is read from a "<this script's name>.<lang>.json" file placed next
#  to the script: a {"English text": "translation"} map (see
#  tools/i18n_template.py to generate a template). The language is the one of
#  Siril (Preferences → General → Language); the environment variable
#  ECLIPSEHDR_LANG (e.g. "fr", "de", "pt_BR") overrides it. A missing entry
#  or file simply leaves the English text.
# ═══════════════════════════════════════════════════════════════════════════
import json
import os
import subprocess
import sys
from pathlib import Path

_FR = {
    "Reading EXIF {v0}/{n}  —  {name}":
        "Lecture EXIF {v0}/{n}  —  {name}",
    "({n_tool} file(s) read via exiftool)":
        "({n_tool} fichier(s) lus via exiftool)",
    "→ Siril switched to 32-bit.":
        "→ Siril passé en 32 bits.",
    "⚠ Partial purge: {e}":
        "⚠ Purge partielle : {e}",
    "⚠ {v0} FITS already present in {name}/ and not produced by this script — group skipped. Tick “Empty the target folder” or choose another output folder.":
        "⚠ {v0} FITS déjà présents dans {name}/ et non produits par ce script — groupe ignoré. Cochez « Vider le dossier cible » ou choisissez un autre dossier de sortie.",
    "✗ Set-up: {e}":
        "✗ Mise en place : {e}",
    "✗ cd failed: {target}":
        "✗ cd impossible : {target}",
    "⚠ convert -debayer failed — retrying without debayering.":
        "⚠ convert -debayer a échoué — nouvel essai sans dématriçage.",
    "✓ {name}/: {v1} FITS + sequence “{base}” ({via}).":
        "✓ {name}/ : {v1} FITS + séquence «{base}» ({via}).",
    "✗ {name}/: conversion produced nothing.":
        "✗ {name}/ : conversion sans résultat.",
    "master_{label}.fit (single frame, copied)":
        "master_{label}.fit (pose unique, recopiée)",
    "cd failed: {folder}":
        "cd impossible : {folder}",
    "Siril stacking produced no master":
        "l'empilement Siril n'a produit aucun master",
    "master_{label}.fit ({n} frames)":
        "master_{label}.fit ({n} poses)",
    "EclipseHDR 1 · Convert — RAW sorted by shutter speed — v{VERSION}":
        "EclipseHDR 1 · Convert — RAW triés par vitesse — v{VERSION}",
    "Folders":
        "Dossiers",
    "RAW:":
        "RAW :",
    "folder containing the RAW files":
        "dossier contenant les RAW",
    "Output:":
        "Sortie :",
    "folder where the sub-folders are created":
        "dossier où créer les sous-dossiers",
    "🔍  Scan the RAW files":
        "🔍  Analyser les RAW",
    "Grouping":
        "Regroupement",
    "Tolerance (%):":
        "Tolérance (%) :",
    "Two frames go into the same group if their relative difference\nis below this threshold. 3 % merges rounding differences (1/1000 vs 1/1024)\nwithout mixing two 1/3-stop steps (26 % apart).":
        "Deux poses sont mises dans le même groupe si leur écart relatif\nest sous ce seuil. 3 % fusionne les arrondis (1/1000 vs 1/1024)\nsans mélanger deux crans de 1/3 de diaph (26 % d'écart).",
    "Sequence prefix:":
        "Préfixe séquence :",
    "(empty = folder name)":
        "(vide = nom du dossier)",
    "Base name of the FITS files and of the sequence.\nEmpty: “1-160_00001.fit”. With “v”: “v1-160_00001.fit”.":
        "Nom de base des FITS et de la séquence.\nVide : « 1-160_00001.fit ». Avec « v » : « v1-160_00001.fit ».",
    "Debayer (colour RAW)":
        "Dématriçage (RAW couleur)",
    "Siril command “convert -debayer”. Untick to keep the raw Bayer matrix.":
        "Commande Siril « convert -debayer ». Décochez pour garder la matrice de Bayer brute.",
    "Set-up:":
        "Mise en place :",
    "Link (fast, 0 bytes)":
        "Lien (rapide, 0 octet)",
    "Copy the RAW files":
        "Copie des RAW",
    "The RAW files are made available in the target folder\nfor the duration of the conversion, then removed. A link avoids\nduplicating tens of GB.":
        "Les RAW sont mis à disposition dans le dossier cible\nle temps de la conversion, puis retirés. Le lien évite\nde dupliquer des dizaines de Go.",
    "Switch Siril to 32-bit":
        "Passer Siril en 32 bits",
    "Global Siril setting. Useless here (the RAW files are 14-bit) and it\ndoubles the size of the FITS files — but essential BEFORE stacking\nto avoid posterisation of the faint corona.":
        "Réglage global de Siril. Inutile ici (les RAW sont en 14 bits) et\ndouble la taille des FITS — mais indispensable AVANT l'empilement\npour éviter la postérisation de la couronne faible.",
    "Empty the target folder before conversion":
        "Vider le dossier cible avant conversion",
    "Deletes every .fit/.fits/.seq file in the target\nsub-folder (not the RAW files). Use knowingly.":
        "Supprime tous les .fit/.fits/.seq du sous-dossier\ncible (pas les RAW). À utiliser en connaissance de cause.",
    "One sub-folder per shutter speed is created in the output folder (1/160 s → “1-160”), with the debayered FITS files and the sequence ready for EclipseHDR-2-Align.":
        "Un sous-dossier par vitesse est créé dans le dossier de sortie (1/160 s → « 1-160 »), avec les FITS dématriçés et la séquence prête pour EclipseHDR-2-Align.",
    "Check the Moon before each alignment":
        "Vérifier la Lune avant chaque alignement",
    "Automatic chain: after detection, stops so that you can check\nthe blue circles before aligning. Unticked, the alignment starts\nby itself — but stops on its own if a detection is doubtful\n(limb not found or red confidence).":
        "Enchaînement automatique : après la détection, s'arrête pour que vous\ncontrôliez les cercles bleus avant d'aligner. Décoché, l'alignement\npart seul — mais s'arrête de lui-même si une détection est douteuse\n(limbe introuvable ou confiance rouge).",
    "⛓  Automatic chain":
        "⛓  Enchaînement automatique",
    "Converts the selection, then for each speed: alignment on the\nMoon (EclipseHDR-2-Align), stacking chosen from the number of frames, and\nfiling of the master in “masters/” next to the speed folders.\nStopping the alignment of one speed stops the whole chain.":
        "Convertit la sélection, puis pour chaque vitesse : alignement sur la\nLune (EclipseHDR-2-Align), empilement selon le nombre de poses, et\nrangement du master dans « masters/ » à côté des dossiers de vitesse.\nArrêter l'alignement d'une vitesse arrête tout l'enchaînement.",
    "▶  Convert the selection":
        "▶  Convertir la sélection",
    "⏹  Stop":
        "⏹  Arrêter",
    "Filing plan":
        "Plan de rangement",
    "Speed":
        "Vitesse",
    "Folder":
        "Dossier",
    "Exposure (s)":
        "Pose (s)",
    "Tick all":
        "Tout cocher",
    "Untick all":
        "Tout décocher",
    "Choose the RAW folder, then “Scan”.":
        "Choisissez le dossier des RAW, puis « Analyser ».",
    "RAW folder":
        "Dossier des RAW",
    "Output folder":
        "Dossier de sortie",
    "✗ Folder not found: {raw_dir}":
        "✗ Dossier introuvable : {raw_dir}",
    "No convertible file in {raw_dir}.":
        "Aucun fichier convertible dans {raw_dir}.",
    "━━ Scanning {v0} file(s) in {raw_dir}":
        "━━ Analyse de {v0} fichier(s) dans {raw_dir}",
    "(exiftool not found: recent RAW formats such as CR3 may not be readable — install it if some frames come out “unknown”.)":
        "(exiftool absent : les RAW récents type CR3 pourraient ne pas être lus — installez-le si des poses ressortent « inconnues ».)",
    "✓ Exposure time read from {n_ok}/{v1} file(s).":
        "✓ Temps de pose lu sur {n_ok}/{v1} fichier(s).",
    "⚠ {v0} file(s) without a readable exposure time — not filed (install exiftool, or process them separately).":
        "⚠ {v0} fichier(s) sans temps de pose lisible — non rangés (installez exiftool, ou traitez-les à part).",
    "{v0} speed(s) · {v1} image(s)":
        "{v0} vitesse(s) · {v1} image(s)",
    "No group ticked.":
        "Aucun groupe coché.",
    "✗ Output folder: {e}":
        "✗ Dossier de sortie : {e}",
    "✗ EclipseHDR-2-Align.py not found next to this script ({parent}). The chain needs it: copy all the scripts into the same folder.":
        "✗ EclipseHDR-2-Align.py introuvable à côté de ce script ({parent}). L'enchaînement en a besoin : copiez les cinq scripts dans le même dossier.",
    "━━ Converting {v0} speed(s) → {out_root}":
        "━━ Conversion de {v0} vitesse(s) → {out_root}",
    "EclipseHDR-1-Convert — {v0} speed(s) in progress…":
        "EclipseHDR-1-Convert — {v0} vitesse(s) en cours…",
    "⏹ Interrupted: {n_ok}/{n} speed(s) processed.":
        "⏹ Interrompu : {n_ok}/{n} vitesse(s) traitée(s).",
    "✓ Done: {n_ok}/{n} speed(s) converted.":
        "✓ Terminé : {n_ok}/{n} vitesse(s) converties.",
    "→ In Siril: open a sequence in the sub-folder you want, or run EclipseHDR-2-Align on it.":
        "→ Dans Siril : Ouvrir une séquence dans le sous-dossier voulu, ou lancez EclipseHDR-2-Align dessus.",
    "Loading EclipseHDR-2-Align (the first time, its dependencies may be installed — please wait)…":
        "Chargement d'EclipseHDR-2-Align (la première fois, ses dépendances peuvent s'installer — patientez)…",
    "✗ No speed converted: nothing to chain.":
        "✗ Aucune vitesse convertie : rien à enchaîner.",
    "━━ Chain: {v0} speed(s) → {masters}":
        "━━ Enchaînement : {v0} vitesse(s) → {masters}",
    "━━ [{idx}/{total}] {label} — {n} frame(s)":
        "━━ [{idx}/{total}] {label} — {n} pose(s)",
    "   A single frame: no alignment and no stacking, it is used as the master.":
        "   Une seule pose : ni alignement ni empilement, elle sert de master.",
    "✗ Cannot load EclipseHDR-2-Align: {e}":
        "✗ Impossible de charger EclipseHDR-2-Align : {e}",
    "⏹ Alignment of {label} stopped or incomplete — chain interrupted (no stacking).":
        "⏹ Alignement de {label} arrêté ou incomplet — enchaînement interrompu (pas d'empilement).",
    "✓ {label}: alignment done.":
        "✓ {label} : alignement terminé.",
    "✗ {label}: {msg} — chain interrupted.":
        "✗ {label} : {msg} — enchaînement interrompu.",
    "⏹ Chain stopped at “{stopped}”: {k}/{tot} master(s) in masters/.":
        "⏹ Enchaînement arrêté à «{stopped}» : {k}/{tot} master(s) dans masters/.",
    " Not processed: {v0}.":
        " Non traité : {v0}.",
    "✓ Chain finished: {k}/{tot} master(s) in {masters}":
        "✓ Enchaînement terminé : {k}/{tot} master(s) dans {masters}",
    "→ Siril is now in masters/: phase 3 (EclipseHDR-2-Align, ☾ Eclipse → Add → Folder).":
        "→ Siril est positionné dans masters/ : phase 3 (EclipseHDR-2-Align, ☾ Éclipse → Ajouter → Dossier).",
    "EclipseHDR-1-Convert — chain: {k}/{tot} masters.":
        "EclipseHDR-1-Convert — enchaînement : {k}/{tot} masters.",
    "⏹ Stop requested — the stacking in progress (if any) finishes before stopping.":
        "⏹ Arrêt demandé — l'empilement en cours (s'il y en a un) se termine avant l'arrêt.",
    "⏹ Stop requested…":
        "⏹ Arrêt demandé…",
}

_CATALOG = {}
_LANG = "en"


def _(text):
    """Translate a UI text (English source text → current language)."""
    return _CATALOG.get(text, text)


def _placeholders(text):
    import string
    try:
        return sorted({f[1] for f in string.Formatter().parse(text) if f[1] is not None})
    except ValueError:
        return None


def _system_language():
    """Language of the operating system (used when Siril is set to 'system')."""
    for var in ("LC_ALL", "LC_MESSAGES", "LANG"):
        code = os.environ.get(var, "")
        if code and code not in ("C", "POSIX") and not code.startswith(("C.", "POSIX.")):
            return code
    code = ""
    if sys.platform == "darwin":        # GUI apps have no LANG: ask the system
        try:
            code = subprocess.run(["defaults", "read", "-g", "AppleLocale"],
                                  capture_output=True, text=True, timeout=3).stdout.strip()
        except Exception:
            code = ""
    elif sys.platform.startswith("win"):
        try:
            import ctypes
            import locale
            code = locale.windows_locale.get(
                ctypes.windll.kernel32.GetUserDefaultUILanguage(), "")
        except Exception:
            code = ""
    if not code:
        import locale
        try:
            code = locale.getlocale()[0] or ""
        except Exception:
            code = ""
    return code


def _detect_language(siril=None):
    """Language code: ECLIPSEHDR_LANG > Siril (core.lang) > system. Lower case, 'fr' or 'pt_br'."""
    lang = os.environ.get("ECLIPSEHDR_LANG", "").strip()
    if not lang and siril is not None:
        try:
            lang = str(siril.get_siril_config("core", "lang") or "").strip()
        except Exception:
            lang = ""
        if "not set" in lang.lower():    # Siril renvoie un texte « not set » si la langue est vide
            lang = ""
        if not lang:                     # secours : lire le fichier de configuration de Siril
            try:
                import configparser
                cfgdir = Path(siril.get_siril_configdir())
                inis = sorted(cfgdir.glob("config*.ini"), key=lambda p: p.stat().st_mtime, reverse=True)
                if inis:
                    cp = configparser.ConfigParser(interpolation=None)
                    cp.read(inis[0], encoding="utf-8")
                    lang = cp.get("core", "lang", fallback="").strip()
            except Exception:
                lang = ""
    if not lang:
        lang = _system_language()
    return lang.replace("-", "_").split(".")[0].split("@")[0].lower()


def set_language(siril=None, lang=None):
    """Select the UI language. Returns the code actually used ('en' if none)."""
    global _CATALOG, _LANG
    _CATALOG, _LANG = {}, "en"
    code = (lang or _detect_language(siril) or "en").replace("-", "_").lower()
    candidates = [code] + ([code.split("_")[0]] if "_" in code else [])
    here = Path(__file__).resolve()
    files = {}
    for f in here.parent.glob(here.stem + ".*.json"):
        files[f.name[len(here.stem) + 1:-5].replace("-", "_").lower()] = f
    for cand in candidates:
        if cand in ("en", ""):
            return _LANG
        cat = dict(_FR) if cand == "fr" else {}
        if cand in files:
            try:
                data = json.loads(files[cand].read_text(encoding="utf-8"))
                for k, v in data.items():
                    if isinstance(v, str) and v and _placeholders(k) == _placeholders(v):
                        cat[k] = v
                    elif isinstance(v, str) and v:
                        print(f"[i18n] {files[cand].name}: placeholders differ, entry ignored: {k[:50]!r}")
            except Exception as e:
                print(f"[i18n] {files[cand].name}: {e}")
        if cat:
            _CATALOG, _LANG = cat, cand
            return _LANG
    return _LANG


def main():
    app = QApplication(sys.argv)
    app.setStyle("Fusion")
    siril = s.SirilInterface()
    try:
        siril.connect()
    except Exception as e:
        print(f"Warning: cannot connect to Siril ({e}).")
    set_language(siril)
    win = ConvertWindow(siril)
    win.show()
    app.exec()


if __name__ == "__main__":
    main()
