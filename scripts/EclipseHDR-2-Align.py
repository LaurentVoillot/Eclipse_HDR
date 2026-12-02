##############################################
# EclipseHDR-2-Align — Éclipse (Lune) & Soleil (surface)
# Alignement unifié : disque lunaire OU surface solaire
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
# Réunit en un seul outil à deux modes l'alignement multi-points de la surface
# solaire (ex-SirilJ_SolarAlign_v1.1) et le recalage sur la Lune (ex-EclipseAlign,
# retiré du dépôt : ce script le remplace).
#
# Crédits
# -------
#   • Soleil  : corrélation de phase multi-points (OpenCV), à la
#     AutoStakkert! (lucky imaging solaire)
#   • Éclipse : détection du limbe lunaire par ajustement de cercle
#     RANSAC + Kåsa, recalage par translation
#   • Interface : PyQt6 / conventions VeraLux

"""
EclipseHDR-2-Align — un seul programme, deux cibles.

  ☼ Soleil (surface, multi-points)
    Aligne la séquence courante de Siril (même exposition) sur la structure
    de surface (granulation, protubérances). Translation globale par
    corrélation de phase + champ de déformation local multi-points qui
    corrige la turbulence. Sortie : séquence alignée → empilement.

  ☾ Éclipse (Lune, inter-poses)
    Recale des poses de luminosités TRÈS différentes (du diamant à la
    couronne) en les alignant sur le seul repère commun : le disque
    lunaire. Détection adaptative (centroïde du disque enclos ou limbe
    RANSAC) + translation. Sortie : poses recalées → FusionHDR.

Compatibilité
-------------
• Siril 1.3+   • Python 3.10+ (via sirilpy)
• Dépendances : numpy, opencv-python, astropy, scipy, PyQt6
"""

import sys
import os
import re
import html

try:
    import sirilpy as s
except ImportError:
    print("Error: sirilpy module not found.")
    sys.exit(1)

s.ensure_installed("numpy", "astropy", "scipy", "opencv-python", "PyQt6")

import numpy as np
import cv2
from pathlib import Path

from astropy.io import fits
from scipy.ndimage import gaussian_filter, label, binary_closing, map_coordinates

from PyQt6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QGridLayout,
    QLabel, QLineEdit, QPushButton, QComboBox, QCheckBox, QSpinBox,
    QProgressBar, QTextEdit, QFileDialog, QGroupBox, QStackedWidget,
    QGraphicsView, QGraphicsScene,
    QTableWidget, QTableWidgetItem, QHeaderView, QAbstractItemView
)
from PyQt6.QtCore import Qt, QThread, pyqtSignal, QTimer
from PyQt6.QtGui import QImage, QPixmap, QPainter, QPen, QColor

VERSION = "1.0.0"

DARK_SS = """
QWidget            { background:#2b2b2b; color:#d4d4d4; font-size:11px; }
QMainWindow        { background:#2b2b2b; }
QPushButton        { background:#3c3c3c; color:#d4d4d4; border:1px solid #555;
                     border-radius:4px; padding:4px 10px; }
QPushButton:hover  { background:#4a4a4a; }
QPushButton:pressed{ background:#555; }
QPushButton:disabled { color:#666; border-color:#444; }
QPushButton#BtnGo  { font-weight:bold; padding:6px 12px; }
/* Guidage de la progression (mode Éclipse) : le bouton vert est LE prochain
   geste attendu. Propriété dynamique « guide », posée par _update_guide(). */
QPushButton[guide="true"]          { background:#1e6b1e; color:#fff; font-weight:bold;
                                     border:1px solid #2a9b2a; }
QPushButton[guide="true"]:hover    { background:#248c24; }
QPushButton[guide="true"]:disabled { background:#333; color:#666; border-color:#444; }
QPushButton#BtnStart { background:#1e6b1e; color:#fff; font-weight:bold;
                       font-size:12px; border:1px solid #2a9b2a; padding:6px 12px; }
QPushButton#BtnStart:hover    { background:#248c24; }
QPushButton#BtnStart:disabled { background:#333; color:#666; border-color:#444; }
QPushButton#BtnPrep  { background:#1e3d6b; color:#fff; border:1px solid #2a60a0;
                       padding:4px 10px; }
QPushButton#BtnPrep:hover    { background:#255080; }
QPushButton#BtnPrep:disabled { background:#333; color:#666; border-color:#444; }
QLineEdit          { background:#1e1e1e; border:1px solid #555; border-radius:3px;
                     padding:3px 6px; color:#d4d4d4; }
QComboBox          { background:#3c3c3c; border:1px solid #555; border-radius:3px;
                     padding:3px 6px; color:#d4d4d4; }
QComboBox QAbstractItemView { background:#2b2b2b; color:#d4d4d4;
                               selection-background-color:#555; }
QSpinBox           { background:#1e1e1e; border:1px solid #555; border-radius:3px;
                     padding:2px 4px; color:#d4d4d4; }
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
QGraphicsView      { background:#111; border:1px solid #444; }
QPushButton#BtnZoom { background:rgba(58,58,58,215); color:#d4d4d4;
                      border:1px solid #6a6a6a; border-radius:3px;
                      padding:0; font-size:11px; font-weight:bold; }
QPushButton#BtnZoom:hover   { background:rgba(90,90,90,240); border-color:#8a8a8a; }
QPushButton#BtnZoom:pressed { background:rgba(125,125,125,255); }
QTableWidget       { background:#1e1e1e; gridline-color:#3a3a3a; color:#d4d4d4; }
QTableWidget::item:selected { background:#3a5f3a; }
QHeaderView::section { background:#333; color:#aaa; padding:3px; border:1px solid #444; }
QScrollBar:vertical   { background:#2b2b2b; width:10px; }
QScrollBar::handle:vertical { background:#555; border-radius:5px; }
QScrollBar:horizontal { background:#2b2b2b; height:10px; }
QScrollBar::handle:horizontal { background:#555; border-radius:5px; }
QLabel#SeqInfoOK   { color:#7ec77e; font-weight:bold; }
QLabel#SeqInfoKO   { color:#d77; font-weight:bold; }
"""

FITS_EXT = {".fit", ".fits", ".fts"}


# ── FITS / display helpers ────────────────────────────────────────────────────
def natural_key(name: str):
    return [int(c) if c.isdigit() else c.lower() for c in re.split(r"(\d+)", name)]

def table_height_for(table, n_rows):
    """Hauteur d'une table montrant `n_rows` lignes pleines, en-tête et cadre compris.

    Calculée sur les métriques réelles du widget, jamais fixée en pixels : la
    hauteur d'une ligne suit la police et la densité d'affichage du système,
    donc une constante juste sur un écran serait fausse sur un autre.
    """
    rh = table.verticalHeader().defaultSectionSize()
    hh = table.horizontalHeader().sizeHint().height()
    return hh + n_rows * rh + 2 * table.frameWidth()


def load_fits(path):
    """FITS → (data float32 aux valeurs d'origine, header). Couleur → (C,H,W)."""
    with fits.open(path) as hdul:
        hdr = hdul[0].header
        data = hdul[0].data.astype(np.float32)
    if data.ndim == 3 and data.shape[2] in (3, 4) and data.shape[0] not in (3, 4):
        data = data.transpose(2, 0, 1)
    if data.ndim == 3 and data.shape[0] == 4:
        data = data[:3]
    return data, hdr

def to_lum(d):
    return d if d.ndim == 2 else d.mean(axis=0)

def reg_lum(data):
    """Luminance normalisée [0,1] pour l'enregistrement / la corrélation."""
    lum = to_lum(data).astype(np.float32)
    mn, mx = float(lum.min()), float(lum.max())
    return (lum - mn) / (mx - mn) if mx > mn else lum

def estimate_sharpness(lum):
    return float(np.var(np.diff(lum, axis=0)) + np.var(np.diff(lum, axis=1)))

def save_fits(data, hdr, path, moon=None):
    """FITS float32 (BITPIX=-32), header préservé (dont EXPTIME pour FusionHDR).

    `moon` = (cx, cy, r) APRÈS recalage : écrit MOONX/MOONY/MOONR dans
    l'en-tête. Le cercle voyage ainsi avec la donnée, mesuré sur l'image brute
    au moment du recalage. EclipseHDR-3-FusionHDR les relit sur les poses alignées
    et les recopie dans le HDR, d'où EclipseHDR-4-Corona les reprend."""
    out = np.asarray(data, dtype=np.float32)
    h = hdr.copy()
    for kw in ("BZERO", "BSCALE", "BLANK", "DATAMAX", "DATAMIN"):
        h.remove(kw, ignore_missing=True)
    if moon is not None:
        h["MOONX"] = (float(moon[0]), "px, Moon centre (EclipseHDR-2-Align)")
        h["MOONY"] = (float(moon[1]), "px, Moon centre (EclipseHDR-2-Align)")
        h["MOONR"] = (float(moon[2]), "px, Moon radius (EclipseHDR-2-Align)")
    fits.PrimaryHDU(out, header=h).writeto(path, overwrite=True)

def fits_full_scale(path, dmax):
    """Pleine échelle d'un FITS d'après son FORMAT — jamais d'après son contenu.

    Les poses sont ramenées dans [0,1] pour que Siril les affiche (un flottant
    supérieur à 1 y paraît blanc). Le diviseur doit être une CONSTANTE : si
    l'on divisait par le maximum observé, chaque exécution — donc chaque
    vitesse, traitées une à une en phase 2 — aurait le sien, et les masters ne
    seraient plus proportionnels à pose × luminance. Mesuré : ×29,6 d'écart
    entre deux vitesses sur un cas d'essai, et une fusion HDR qui accuse alors
    à tort les temps de pose.

    `convert` de Siril produit du 16 bits en ADU, même après `set32bits`.
      entiers 8 / 16 / 32 bits → 255 / 65535 / 2³²−1
      flottant déjà normalisé (max ≤ 1,5) → 1
      flottant en ADU → 65535
    """
    try:
        bitpix = int(fits.getheader(path).get("BITPIX", -32))
    except Exception:
        bitpix = -32
    if bitpix == 8:
        return 255.0
    if bitpix == 16:
        return 65535.0
    if bitpix == 32:
        return 4294967295.0
    return 1.0 if dmax <= 1.5 else 65535.0


def translate(data, dx, dy):
    """Translation sous-pixel de (dx, dy) px : sortie[y, x] = entrée(y − dy, x − dx).

    Interpolation bilinéaire écrite en clair — quatre copies décalées d'un
    nombre entier de pixels, pondérées par la partie fractionnaire. Résultat
    identique à `scipy.ndimage.shift(order=1, mode="constant")` à l'arrondi
    flottant près (10⁻⁷, bords et marches franches compris), en 0,36 s au lieu
    de 6,0 s pour une pose couleur de 45 Mpx.

    `cv2.warpAffine` serait encore plus rapide, mais il quantifie les poids au
    1/32 de pixel et interpole le pixel de bord vers zéro : sur un bord franc
    l'écart atteint 0,7 en valeur. Ici on recale des données radiométriques,
    donc pas d'approximation.

    Hors champ = 0 franc, y compris le pixel de bord partiellement couvert :
    une fraction de sa valeur passerait pour une mesure, alors que zéro est
    lu par Siril comme « pas de donnée » et écarté de l'empilement.
    """
    def one(a):
        H, W = a.shape
        kx = int(np.floor(dx)); tx = np.float32(dx - kx)
        ky = int(np.floor(dy)); ty = np.float32(dy - ky)
        out = np.zeros((H, W), np.float32)
        for sy, wy in ((ky, 1 - ty), (ky + 1, ty)):
            for sx, wx in ((kx, 1 - tx), (kx + 1, tx)):
                w = np.float32(wy * wx)
                y0, y1 = max(0, sy), min(H, H + sy)
                x0, x1 = max(0, sx), min(W, W + sx)
                if w == 0 or y0 >= y1 or x0 >= x1:
                    continue
                out[y0:y1, x0:x1] += w * a[y0 - sy:y1 - sy, x0 - sx:x1 - sx]
        # domaine valide : la position source doit tomber dans l'image
        lo, hi = int(np.ceil(dx)), int(np.floor(W - 1 + dx))
        out[:, :max(lo, 0)] = 0
        out[:, max(hi + 1, 0):] = 0
        lo, hi = int(np.ceil(dy)), int(np.floor(H - 1 + dy))
        out[:max(lo, 0), :] = 0
        out[max(hi + 1, 0):, :] = 0
        return out

    data = np.asarray(data, dtype=np.float32)
    if data.ndim == 2:
        return one(data)
    return np.stack([one(data[c]) for c in range(data.shape[0])])


def _mtf(x, m, lo, hi):
    dist = hi - lo
    if dist < 1e-9:
        return np.where(x > lo, 1.0, 0.0).astype(np.float32)
    xp = np.clip((x - lo) / dist, 0.0, 1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        y = ((m - 1.0) * xp) / ((2.0 * m - 1.0) * xp - m)
    return np.nan_to_num(y, nan=0.0, posinf=1.0, neginf=0.0).astype(np.float32)

def autostretch_lum(lum):
    x = lum.astype(np.float32)
    mn, mx = float(x.min()), float(x.max())
    x = (x - mn) / (mx - mn) if mx > mn else np.zeros_like(x)
    st = max(1, x.size // 500_000)
    samp = x.flatten()[::st]
    med = float(np.median(samp))
    mad = float(np.median(np.abs(samp - med))) * 1.4826 or 0.001
    c0 = max(0.0, med - 2.8 * mad)
    mt = float(_mtf(np.float32(med - c0), 0.25, 0.0, 1.0))
    return np.clip(_mtf(x, mt, c0, 1.0), 0, 1)

def lum_to_pixmap(lum01):
    # FITS : ligne 0 = bas → flip vertical pour afficher comme Siril.
    g = np.ascontiguousarray(np.flipud((np.clip(lum01, 0, 1) * 255).astype(np.uint8)))
    h, w = g.shape
    return QPixmap.fromImage(QImage(g.tobytes(), w, h, w, QImage.Format.Format_Grayscale8))


# ══════════════════════════════════════════════════════════════════════════════
#  CŒUR SOLEIL — alignement multi-points (corrélation de phase)
# ══════════════════════════════════════════════════════════════════════════════
MIN_RESP = 0.03   # réponse minimale de la corrélation de phase (pic normalisé)


def noise_sigma(lum):
    """Bruit robuste : 1,4826 × MAD(image − flou gaussien σ=1)."""
    hi = lum - cv2.GaussianBlur(lum, (0, 0), 1.0)
    return 1.4826 * float(np.median(np.abs(hi - np.median(hi))))


def make_aps(ref, box, step):
    """Grille de points d'ancrage sur la référence (luminance [0,1]).

    Un point est retenu si son patch a une structure au-dessus du bruit
    (σ_patch > 2,5 × σ_bruit) → exclut le ciel vide, garde granulation,
    protubérances et limbe.
    """
    H, W = ref.shape
    sig = max(noise_sigma(ref), 1e-6)
    half = box // 2
    aps = []
    for cy in range(half, H - half + 1, step):
        for cx in range(half, W - half + 1, step):
            patch = ref[cy - half:cy + half, cx - half:cx + half]
            if float(patch.std()) > 2.5 * sig:
                aps.append((cy, cx))
    return aps


def _hann(shape_wh):
    return cv2.createHanningWindow(shape_wh, cv2.CV_32F)


def global_shift(ref, mov, hann):
    """Translation globale (dx, dy) de mov par rapport à ref (sub-pixel).

    ATTENTION : ne JAMAIS passer la fenêtre à cv2.phaseCorrelate — OpenCV
    multiplierait alors ses entrées EN PLACE (corruption silencieuse).
    On pré-multiplie hors-place : résultat identique, entrées intactes.
    """
    (dx, dy), resp = cv2.phaseCorrelate(ref * hann, mov * hann)
    return float(dx), float(dy), float(resp)


def ap_shifts(ref, mov, aps, box, gdx, gdy, max_local):
    """Décalage total (global + résiduel local) à chaque point d'ancrage.
    Retourne (dxs, dys, valid) alignés sur `aps`."""
    H, W = ref.shape
    half = box // 2
    ox, oy = int(round(gdx)), int(round(gdy))
    hann_p = _hann((box, box))
    n = len(aps)
    dxs = np.zeros(n, np.float32)
    dys = np.zeros(n, np.float32)
    valid = np.zeros(n, bool)
    for i, (cy, cx) in enumerate(aps):
        rp = ref[cy - half:cy + half, cx - half:cx + half]
        # patch homologue dans mov, décalé du global (borné dans l'image)
        my0 = min(max(cy + oy - half, 0), H - box)
        mx0 = min(max(cx + ox - half, 0), W - box)
        mp_ = mov[my0:my0 + box, mx0:mx0 + box]
        # pré-multiplication hors-place (jamais de fenêtre passée à OpenCV,
        # qui modifierait rp/mp_ en place — vues sur ref/mov !)
        (ldx, ldy), resp = cv2.phaseCorrelate(rp * hann_p, mp_ * hann_p)
        tdx = (mx0 + half - cx) + ldx
        tdy = (my0 + half - cy) + ldy
        if resp >= MIN_RESP and abs(tdx - gdx) <= max_local and abs(tdy - gdy) <= max_local:
            dxs[i], dys[i], valid[i] = tdx, tdy, True
    return dxs, dys, valid


def build_maps(shape, aps, dxs, dys, valid, gdx, gdy, grid_sigma=0.75):
    """Champ de déformation dense (map_x, map_y) pour cv2.remap.

    Décalages épars posés sur leur grille, invalides comblés par moyenne
    pondérée des voisins (flou masqué), grille lissée puis interpolée
    bilinéairement en pleine résolution (extrapolation constante aux bords).
    """
    H, W = shape
    ys = sorted({cy for cy, __ in aps})
    xs = sorted({cx for __, cx in aps})
    iy = {v: i for i, v in enumerate(ys)}
    ix = {v: i for i, v in enumerate(xs)}
    gh, gw = len(ys), len(xs)
    gdx_grid = np.zeros((gh, gw), np.float32)
    gdy_grid = np.zeros((gh, gw), np.float32)
    mask = np.zeros((gh, gw), np.float32)
    for (cy, cx), dx, dy, ok in zip(aps, dxs, dys, valid):
        if ok:
            gdx_grid[iy[cy], ix[cx]] = dx
            gdy_grid[iy[cy], ix[cx]] = dy
            mask[iy[cy], ix[cx]] = 1.0
    if mask.sum() == 0:
        gdx_grid[:] = gdx
        gdy_grid[:] = gdy
    else:
        sig = max(grid_sigma, 0.6)
        wm = cv2.GaussianBlur(mask, (0, 0), sig, borderType=cv2.BORDER_REPLICATE)
        wm = np.maximum(wm, 1e-6)
        gdx_grid = cv2.GaussianBlur(gdx_grid * mask, (0, 0), sig,
                                    borderType=cv2.BORDER_REPLICATE) / wm
        gdy_grid = cv2.GaussianBlur(gdy_grid * mask, (0, 0), sig,
                                    borderType=cv2.BORDER_REPLICATE) / wm

    ys_a = np.asarray(ys, np.float32)
    xs_a = np.asarray(xs, np.float32)
    yy = np.arange(H, dtype=np.float32)
    xx = np.arange(W, dtype=np.float32)
    fy = np.interp(yy, ys_a, np.arange(gh, dtype=np.float32))
    fx = np.interp(xx, xs_a, np.arange(gw, dtype=np.float32))
    y0 = np.clip(np.floor(fy).astype(np.int32), 0, gh - 1)
    x0 = np.clip(np.floor(fx).astype(np.int32), 0, gw - 1)
    y1 = np.minimum(y0 + 1, gh - 1)
    x1 = np.minimum(x0 + 1, gw - 1)
    wy = (fy - y0).astype(np.float32)[:, None]
    wx = (fx - x0).astype(np.float32)[None, :]

    def bilin(g):
        a = g[np.ix_(y0, x0)] * (1 - wy) * (1 - wx)
        b = g[np.ix_(y0, x1)] * (1 - wy) * wx
        c = g[np.ix_(y1, x0)] * wy * (1 - wx)
        d = g[np.ix_(y1, x1)] * wy * wx
        return (a + b + c + d).astype(np.float32)

    DX = bilin(gdx_grid)
    DY = bilin(gdy_grid)
    map_x = np.arange(W, dtype=np.float32)[None, :] + DX
    map_y = np.arange(H, dtype=np.float32)[:, None] + DY
    return map_x, map_y


def warp_channels(data, map_x, map_y):
    fn = lambda ch: cv2.remap(ch.astype(np.float32), map_x, map_y,
                              cv2.INTER_CUBIC, borderMode=cv2.BORDER_REPLICATE)
    if data.ndim == 2:
        return fn(data)
    return np.stack([fn(data[c]) for c in range(data.shape[0])])


def mp_maps(ref, mov, aps, box, max_local, hann, n_pass=2, grid_sigma=0.75):
    """Cartes de déformation complètes (global + local), raffinées en n_pass.

    Chaque passe mesure le résiduel sur la luminance déjà corrigée ; les
    cartes sont COMPOSÉES → l'image finale n'est rééchantillonnée qu'une fois.
    Retourne (map_x, map_y, gdx, gdy, n_valid, n_aps)."""
    H, W = ref.shape
    gdx, gdy, __ = global_shift(ref, mov, hann)
    dxs, dys, valid = ap_shifts(ref, mov, aps, box, gdx, gdy, max_local)
    map_x, map_y = build_maps((H, W), aps, dxs, dys, valid, gdx, gdy, grid_sigma)
    n_valid = int(valid.sum())
    for __ in range(max(0, n_pass - 1)):
        mov_w = cv2.remap(mov, map_x, map_y, cv2.INTER_CUBIC,
                          borderMode=cv2.BORDER_REPLICATE)
        rdx, rdy, rvalid = ap_shifts(ref, mov_w, aps, box, 0.0, 0.0, max_local)
        if int(rvalid.sum()) == 0:
            break
        rmap_x, rmap_y = build_maps((H, W), aps, rdx, rdy, rvalid, 0.0, 0.0, grid_sigma)
        map_x = cv2.remap(map_x, rmap_x, rmap_y, cv2.INTER_LINEAR,
                          borderMode=cv2.BORDER_REPLICATE)
        map_y = cv2.remap(map_y, rmap_x, rmap_y, cv2.INTER_LINEAR,
                          borderMode=cv2.BORDER_REPLICATE)
    return map_x, map_y, gdx, gdy, n_valid, len(aps)


# ══════════════════════════════════════════════════════════════════════════════
#  CŒUR ÉCLIPSE — détection du limbe lunaire (cercle RANSAC + Kåsa)
# ══════════════════════════════════════════════════════════════════════════════
def _circumcircle(p1, p2, p3):
    ax, ay = p1; bx, by = p2; cx, cy = p3
    d = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by))
    if abs(d) < 1e-6:
        return None
    ux = ((ax*ax+ay*ay)*(by-cy) + (bx*bx+by*by)*(cy-ay) + (cx*cx+cy*cy)*(ay-by)) / d
    uy = ((ax*ax+ay*ay)*(cx-bx) + (bx*bx+by*by)*(ax-cx) + (cx*cx+cy*cy)*(bx-ax)) / d
    return ux, uy, float(np.hypot(ux - ax, uy - ay))

def _fit_circle_kasa(pts):
    x = pts[:, 0]; y = pts[:, 1]
    A = np.column_stack([x, y, np.ones(len(x))])
    b = x * x + y * y
    sol, *__ = np.linalg.lstsq(A, b, rcond=None)
    cx = sol[0] / 2.0; cy = sol[1] / 2.0
    return cx, cy, float(np.sqrt(max(sol[2] + cx * cx + cy * cy, 0.0)))

def _otsu(v):
    vmin, vmax = float(v.min()), float(v.max())
    if vmax <= vmin:
        return vmin
    hist, edges = np.histogram(v.ravel(), bins=256, range=(vmin, vmax))
    hist = hist.astype(np.float64); tot = hist.sum()
    if tot == 0:
        return (vmin + vmax) / 2
    p = hist / tot; c = (edges[:-1] + edges[1:]) / 2
    om = np.cumsum(p); mu = np.cumsum(p * c); mt = mu[-1]
    den = om * (1 - om)
    with np.errstate(divide="ignore", invalid="ignore"):
        sb = np.where(den > 1e-12, (mt * om - mu) ** 2 / den, 0.0)
    return float(c[int(np.argmax(sb))])

def _detect_disk_enclosed(a):
    """Centroïde du disque sombre **enclos** par la couronne (précis pour les
    poses lumineuses/moyennes, insensible au halo surexposé). → (cx,cy,r) ou None."""
    bright = a >= _otsu(a)
    try:
        bright = binary_closing(bright, iterations=2)
    except Exception:
        pass
    lbl, n = label(~bright)
    if n == 0:
        return None
    border = set(np.unique(np.concatenate([lbl[0, :], lbl[-1, :], lbl[:, 0], lbl[:, -1]])))
    sizes = np.bincount(lbl.ravel())
    best, bs = 0, 0
    for L in range(1, n + 1):
        if L in border:
            continue
        if sizes[L] > bs:
            best, bs = L, sizes[L]
    if best == 0 or bs < 0.005 * a.size:
        return None
    ys, xs = np.where(lbl == best)
    return float(xs.mean()), float(ys.mean()), float(np.sqrt(bs / np.pi))

def detect_moon(lum, seed=42):
    """Détecte la Lune → (cx, cy, r, confiance) en coords tableau, ou None.

    Adaptatif : disque sombre enclos par la couronne → centroïde (confiance
    1.0) ; sinon (diamant / poses faibles) → limbe par RANSAC (robuste même
    sur un arc partiel)."""
    a = gaussian_filter(lum.astype(np.float32), 2.0)
    cap = float(np.percentile(a, 99.5))     # écrête le diamant (déborde dans le disque)
    if cap > 0:
        a = np.minimum(a, cap)

    disk = _detect_disk_enclosed(a)
    if disk is not None:
        return disk[0], disk[1], disk[2], 1.0

    gy, gx = np.gradient(a)
    gmag = np.hypot(gx, gy)
    H, W = a.shape
    thr = np.percentile(gmag, 99.0)
    ys, xs = np.where(gmag >= thr)
    if len(xs) < 30:
        return None
    pts = np.column_stack([xs, ys]).astype(np.float64)
    rng = np.random.default_rng(seed)
    if len(pts) > 3000:
        pts = pts[rng.choice(len(pts), 3000, replace=False)]
    rmin, rmax = 0.04 * min(H, W), 0.49 * min(H, W)
    best_n, best = 0, None
    for __ in range(1500):
        i = rng.choice(len(pts), 3, replace=False)
        c = _circumcircle(pts[i[0]], pts[i[1]], pts[i[2]])
        if not c:
            continue
        cx, cy, r = c
        if not (rmin <= r <= rmax):
            continue
        d = np.abs(np.hypot(pts[:, 0] - cx, pts[:, 1] - cy) - r)
        nn = int(np.count_nonzero(d < 2.0))
        if nn > best_n:
            best_n, best = nn, (cx, cy, r)
    if best is None:
        return None
    cx, cy, r = best
    for __ in range(2):
        d = np.abs(np.hypot(pts[:, 0] - cx, pts[:, 1] - cy) - r)
        inl = pts[d < 3.0]
        if len(inl) < 10:
            break
        cx, cy, r = _fit_circle_kasa(inl)
    return float(cx), float(cy), float(r), float(best_n / len(pts))


# ══════════════════════════════════════════════════════════════════════════════
#  CŒUR PARTIALITÉ — séparer le limbe solaire du limbe lunaire
# ══════════════════════════════════════════════════════════════════════════════
def _ransac_circle(pts, rmin, rmax, tol=2.0, iters=2000, seed=0):
    """Cercle dominant dans un nuage de points + masque de ses inliers."""
    rng = np.random.default_rng(seed)
    best_n, best = 0, None
    n_pts = len(pts)
    for __ in range(iters):
        i = rng.choice(n_pts, 3, replace=False)
        c = _circumcircle(pts[i[0]], pts[i[1]], pts[i[2]])
        if not c or not (rmin <= c[2] <= rmax):
            continue
        d = np.abs(np.hypot(pts[:, 0] - c[0], pts[:, 1] - c[1]) - c[2])
        n = int(np.count_nonzero(d < tol))
        if n > best_n:
            best_n, best = n, c
    if best is None:
        return None, None
    c = best
    for __ in range(3):                       # affinage moindres carrés (Kåsa)
        d = np.abs(np.hypot(pts[:, 0] - c[0], pts[:, 1] - c[1]) - c[2])
        inl = pts[d < 3.0]
        if len(inl) < 10:
            break
        c = _fit_circle_kasa(inl)
    d = np.abs(np.hypot(pts[:, 0] - c[0], pts[:, 1] - c[1]) - c[2])
    return c, d < 3.0


def _edge_polarity(lum, c, inl_pts, delta=6.0):
    """Luminosité juste EN DEDANS et juste EN DEHORS du cercle, aux points du
    bord. C'est le seul discriminant fiable entre Soleil et Lune : leurs
    diamètres apparents sont quasi identiques, le rayon ne les sépare pas.
      • limbe SOLAIRE : disque brillant en dedans, ciel noir en dehors
      • limbe LUNAIRE : Lune noire en dedans, disque solaire brillant en dehors
    """
    v = inl_pts - np.array([c[0], c[1]])
    n = np.maximum(np.hypot(v[:, 0], v[:, 1]), 1e-9)
    u = v / n[:, None]
    p_in = inl_pts - u * delta
    p_out = inl_pts + u * delta
    s_in = map_coordinates(lum, [p_in[:, 1], p_in[:, 0]], order=1, mode="nearest")
    s_out = map_coordinates(lum, [p_out[:, 1], p_out[:, 0]], order=1, mode="nearest")
    return float(np.median(s_in)), float(np.median(s_out))


def detect_partial(lum, seed=42):
    """Phase PARTIELLE (images prises au filtre solaire) → (soleil, lune).

    Chaque élément vaut (cx, cy, r) ou None. Deux passes RANSAC : le cercle
    dominant, puis le second sur les points restants ; chacun est identifié
    par la polarité de son bord. La Lune n'étant visible que là où elle
    chevauche le Soleil, son arc peut être trop court en tout début ou toute
    fin de partialité — elle ressort alors None, le Soleil restant fiable.
    """
    a = gaussian_filter(lum.astype(np.float32), 2.0)
    lo = float(np.percentile(a, 1.0)); hi = float(np.percentile(a, 99.9))
    if hi <= lo:
        return None, None
    an = np.clip((a - lo) / (hi - lo), 0.0, 1.0)
    gy, gx = np.gradient(an)
    g = np.hypot(gx, gy)
    H, W = an.shape
    ys, xs = np.where(g >= np.percentile(g, 99.3))
    if len(xs) < 100:
        return None, None
    pts = np.column_stack([xs, ys]).astype(np.float64)
    rng = np.random.default_rng(seed)
    if len(pts) > 4000:
        pts = pts[rng.choice(len(pts), 4000, replace=False)]
    rmin, rmax = 0.05 * min(H, W), 0.48 * min(H, W)
    sun = moon = None
    rest = pts
    for k in range(2):
        if len(rest) < 60:
            break
        c, inl = _ransac_circle(rest, rmin, rmax, seed=seed + k)
        if c is None:
            break
        s_in, s_out = _edge_polarity(an, c, rest[inl])
        if s_in > s_out:
            if sun is None:
                sun = c
        else:
            if moon is None:
                moon = c
        rest = rest[~inl]
    return sun, moon


# ── Siril helpers ─────────────────────────────────────────────────────────────
def get_siril_sequence(siril):
    """Détecte la séquence courante de Siril → dict ou None."""
    try:
        seq = siril.get_seq()
    except Exception:
        return None
    if seq is None:
        return None
    seqname = getattr(seq, "seqname", None)
    if not seqname:
        return None
    wd = os.getcwd()
    try:
        candidates = [f for f in Path(wd).iterdir()
                      if f.is_file() and f.suffix.lower() in FITS_EXT
                      and f.stem.startswith(seqname)]
    except Exception:
        candidates = []
    candidates.sort(key=lambda p: natural_key(p.name))
    files = [str(p) for p in candidates]
    number = int(getattr(seq, "number", len(files)) or 0)
    single_file = number > 1 and len(files) <= 1
    return {"seqname": seqname, "work_dir": wd, "files": files,
            "n_total": number, "nb_layers": int(getattr(seq, "nb_layers", 1) or 1),
            "single_file": single_file}

def siril_safe_cmd(siril, *args):
    try:
        siril.cmd(*args)
        return True
    except Exception:
        return False

def siril_safe_log(siril, msg, color=None):
    try:
        siril.log(msg, color=color) if color is not None else siril.log(msg)
    except Exception:
        pass


# ══════════════════════════════════════════════════════════════════════════════
#  Workers
# ══════════════════════════════════════════════════════════════════════════════
class RefLoadWorker(QThread):
    """Soleil : choisit et charge l'image de référence de la séquence."""
    progress = pyqtSignal(int, str)
    done     = pyqtSignal(object, object, int)   # lum, stretched, idx
    error    = pyqtSignal(str)

    def __init__(self, files, mode, manual_idx, parent=None):
        super().__init__(parent)
        self.files = files
        self.mode = mode
        self.manual_idx = manual_idx
        self._abort = False

    def abort(self): self._abort = True

    def run(self):
        files = self.files
        if not files:
            self.error.emit(_("No file in the sequence."))
            return
        n = len(files)
        if self.mode == "first":
            idx = 0
        elif self.mode == "last":
            idx = n - 1
        elif self.mode == "manual":
            idx = max(0, min(self.manual_idx, n - 1))
        else:   # auto — meilleure netteté
            best, best_idx = -1.0, 0
            for i, path in enumerate(files):
                if self._abort:
                    return
                try:
                    data, __ = load_fits(path)
                    score = estimate_sharpness(to_lum(data))
                    if score > best:
                        best, best_idx = score, i
                except Exception:
                    pass
                self.progress.emit(int(100*(i+1)/n),
                                   _("Analysing {v0}/{n}  —  {name}").format(v0=i+1, n=n, name=Path(path).name))
            idx = best_idx
        path = files[idx]
        self.progress.emit(99, _("Loading reference: {name}").format(name=Path(path).name))
        try:
            data, __ = load_fits(path)
            self.done.emit(reg_lum(data), autostretch_lum(to_lum(data)), idx)
        except Exception as e:
            self.error.emit(_("Loading error: {e}").format(e=e))


class MPAlignWorker(QThread):
    """Soleil : aligne toute la séquence (global + multi-points)."""
    progress = pyqtSignal(int, str)
    done     = pyqtSignal(int, int, str, bool)   # n_ok, n_total, out_dir, aborted
    error    = pyqtSignal(str)

    def __init__(self, params, parent=None):
        super().__init__(parent)
        self.params = params
        self._abort = False

    def abort(self): self._abort = True

    def _prepare_out_dir(self, out_folder, base):
        """Crée le sous-dossier isolé et purge nos sorties d'un run précédent."""
        try:
            d = Path(out_folder)
            d.mkdir(parents=True, exist_ok=True)
            for pat in (f"{base}_*.fit*", f"{base}.fit*", f"{base}.seq"):
                for old in d.glob(pat):
                    try: old.unlink()
                    except Exception: pass
            return True
        except Exception as e:
            self.error.emit(_("Cannot create output folder: {e}").format(e=e))
            return False

    def run(self):
        p = self.params
        files = p["files"]; out_folder = p["out_folder"]; base = p["base"]
        ref = p["ref_lum"]; box = int(p["box"]); step = int(p["step"])
        max_local = float(p["max_local"]); n_pass = int(p["n_pass"])
        local_on = bool(p["local_on"])

        H, W = ref.shape
        n = len(files); n_ok = 0
        if not self._prepare_out_dir(out_folder, base):
            return

        def dst_for(i):
            return str(Path(out_folder) / f"{base}_{i+1:05d}.fit")

        hann = _hann((W, H))
        aps = []
        if local_on:
            self.progress.emit(0, _("Anchor points on the reference…"))
            aps = make_aps(ref, box, step)
            if aps:
                self.progress.emit(0, _("{v0} anchor points kept (box {box}px, step {step}px).").format(v0=len(aps), box=box, step=step))
            else:
                self.progress.emit(0, _("⚠ No anchor point (image too smooth?) → global translation only."))

        for i, path in enumerate(files):
            if self._abort:
                break
            fname = Path(path).name
            try:
                data, hdr = load_fits(path)
                lum = reg_lum(data)
                if lum.shape != (H, W):
                    raise ValueError(_("dimensions differ from the reference"))
                if local_on and aps:
                    map_x, map_y, gdx, gdy, nv, na = mp_maps(
                        ref, lum, aps, box, max_local, hann, n_pass)
                    if abs(gdx) > W / 3 or abs(gdy) > H / 3:
                        raise ValueError(_("global shift out of range ({gdx:+.0f},{gdy:+.0f})").format(gdx=gdx, gdy=gdy))
                    aligned = warp_channels(data, map_x, map_y)
                    detail = f"global ({gdx:+.1f},{gdy:+.1f}) ; {nv}/{na} pts"
                else:
                    gdx, gdy, __ = global_shift(ref, lum, hann)
                    if abs(gdx) > W / 3 or abs(gdy) > H / 3:
                        raise ValueError(_("global shift out of range ({gdx:+.0f},{gdy:+.0f})").format(gdx=gdx, gdy=gdy))
                    M = np.float32([[1, 0, gdx], [0, 1, gdy]])
                    fl = cv2.INTER_CUBIC | cv2.WARP_INVERSE_MAP
                    if data.ndim == 2:
                        aligned = cv2.warpAffine(data, M, (W, H), flags=fl,
                                                 borderMode=cv2.BORDER_REPLICATE)
                    else:
                        aligned = np.stack([
                            cv2.warpAffine(data[c], M, (W, H), flags=fl,
                                           borderMode=cv2.BORDER_REPLICATE)
                            for c in range(data.shape[0])])
                    detail = f"global ({gdx:+.1f},{gdy:+.1f})"
                save_fits(aligned, hdr, dst_for(i))
                n_ok += 1
                self.progress.emit(int(100*(i+1)/n), f"✓ {i+1}/{n}  —  {fname}  [{detail}]")
            except Exception as e:
                self.progress.emit(int(100*(i+1)/n), f"✗ {i+1}/{n}  —  {fname} : {e}")
        self.done.emit(n_ok, n, out_folder, self._abort)


class DetectWorker(QThread):
    """Éclipse : détecte la Lune sur chaque pose."""
    result = pyqtSignal(int, object)   # index, (cx,cy,r,conf) ou None
    done   = pyqtSignal()

    def __init__(self, paths, parent=None):
        super().__init__(parent)
        self.paths = paths
        self._abort = False

    def abort(self): self._abort = True

    def run(self):
        for i, p in enumerate(self.paths):
            if self._abort:
                return
            try:
                data, __ = load_fits(p)
                res = detect_moon(to_lum(data))
            except Exception:
                res = None
            self.result.emit(i, res)
        self.done.emit()


class PartialAlignWorker(QThread):
    """Partialité : deux time-lapses en une passe, l'un centré Soleil, l'autre
    centré Lune. La détection n'est faite qu'UNE fois par image."""
    progress = pyqtSignal(int, str)
    done     = pyqtSignal(int, int, int, str, str, bool)   # n_sun,n_moon,n,dS,dL,abort
    error    = pyqtSignal(str)

    def __init__(self, params, parent=None):
        super().__init__(parent)
        self.p = params
        self._abort = False

    def abort(self): self._abort = True

    def _prepare(self, folder, base):
        try:
            d = Path(folder)
            d.mkdir(parents=True, exist_ok=True)
            for pat in (f"{base}_*.fit*", f"{base}*.seq"):
                for old in d.glob(pat):
                    try: old.unlink()
                    except Exception: pass
            return True
        except Exception as e:
            self.error.emit(_("Folder {folder}: {e}").format(folder=folder, e=e))
            return False

    def run(self):
        p = self.p
        files = p["files"]
        n = len(files)
        root = Path(p["out_root"])
        b_sun, b_moon = p["base_sun"], p["base_moon"]
        dir_sun, dir_moon = root / b_sun, root / b_moon
        want_sun, want_moon = p["do_sun"], p["do_moon"]
        if want_sun and not self._prepare(dir_sun, b_sun):
            return
        if want_moon and not self._prepare(dir_moon, b_moon):
            return

        # ── Passe 1 : détecter Soleil et Lune sur chaque image ───────────────
        circles = []
        for i, path in enumerate(files):
            if self._abort:
                break
            try:
                data, __ = load_fits(path)
                sun, moon = detect_partial(to_lum(data))
            except Exception as e:
                sun = moon = None
                self.progress.emit(int(45*(i+1)/n), f"✗ {Path(path).name} : {e}")
            circles.append((sun, moon))
            if (i + 1) % 5 == 0 or i + 1 == n:
                ns = sum(1 for c in circles if c[0])
                nm = sum(1 for c in circles if c[1])
                self.progress.emit(int(45*(i+1)/n),
                                   _("Detecting {v0}/{n} — Sun {ns}, Moon {nm}").format(v0=i+1, n=n, ns=ns, nm=nm))
        if self._abort:
            self.done.emit(0, 0, n, str(dir_sun), str(dir_moon), True)
            return

        # ── Référence = position MÉDIANE : minimise le déplacement total et
        #    reste insensible à une détection isolée fausse. ─────────────────
        def median_centre(idx):
            pts = [c[idx] for c in circles if c[idx] is not None]
            if not pts:
                return None
            return (float(np.median([q[0] for q in pts])),
                    float(np.median([q[1] for q in pts])))
        ref_sun = median_centre(0)
        ref_moon = median_centre(1)
        if want_sun and ref_sun is None:
            self.progress.emit(50, _("⚠ Sun detected on no image — Sun time-lapse abandoned."))
            want_sun = False
        if want_moon and ref_moon is None:
            self.progress.emit(50, _("⚠ Moon detected on no image — Moon time-lapse abandoned. (It is only visible where "
                                     "it bites into the solar disc.)"))
            want_moon = False
        if not (want_sun or want_moon):
            self.done.emit(0, 0, n, str(dir_sun), str(dir_moon), False)
            return

        # ── Passe 2 : décaler et écrire ─────────────────────────────────────
        n_sun = n_moon = 0
        for i, path in enumerate(files):
            if self._abort:
                break
            sun, moon = circles[i]
            name = Path(path).name
            try:
                data, hdr = load_fits(path)
            except Exception as e:
                self.progress.emit(50 + int(50*(i+1)/n), f"✗ {name} : {e}")
                continue

            def ecrire(centre, ref, folder, base, cnt, tag):
                dy = ref[1] - centre[1]
                dx = ref[0] - centre[0]
                out = translate(data, dx, dy)
                dst = str(Path(folder) / f"{base}_{cnt+1:05d}.fit")
                save_fits(out, hdr, dst,
                          moon=(ref[0], ref[1], centre[2]) if tag == "Lune" else None)
                return dx, dy

            msg = []
            if want_sun and sun is not None:
                dx, dy = ecrire(sun, ref_sun, dir_sun, b_sun, n_sun, "Soleil")
                n_sun += 1
                msg.append(_("Sun Δ({dx:+.1f},{dy:+.1f})").format(dx=dx, dy=dy))
            elif want_sun:
                msg.append(_("Sun not detected"))
            if want_moon and moon is not None:
                dx, dy = ecrire(moon, ref_moon, dir_moon, b_moon, n_moon, "Lune")
                n_moon += 1
                msg.append(_("Moon Δ({dx:+.1f},{dy:+.1f})").format(dx=dx, dy=dy))
            elif want_moon:
                msg.append(_("Moon not detected"))
            self.progress.emit(50 + int(50*(i+1)/n),
                               f"{i+1}/{n}  —  {name}  [{' · '.join(msg)}]")

        self.done.emit(n_sun, n_moon, n, str(dir_sun), str(dir_moon), self._abort)


class MoonAlignWorker(QThread):
    """Éclipse : recale les poses par translation (centres → référence)."""
    progress = pyqtSignal(int, str)
    done     = pyqtSignal(int, int, str)
    error    = pyqtSignal(str)

    def __init__(self, items, ref_cx, ref_cy, out_dir, radius=0.0, parent=None):
        super().__init__(parent)
        self.items = items          # [{path, cx, cy}]
        self.ref_cx = ref_cx
        self.ref_cy = ref_cy
        self.radius = float(radius)
        self.out_dir = out_dir
        self.ok_indexes = []        # indices d'entrée des poses écrites, dans l'ordre
        self.scales = set()         # pleines échelles rencontrées (cf. fits_full_scale)
        self._abort = False

    def abort(self): self._abort = True

    def run(self):
        try:
            Path(self.out_dir).mkdir(parents=True, exist_ok=True)
        except Exception as e:
            self.error.emit(_("Output folder: {e}").format(e=e))
            return
        n = len(self.items); n_ok = 0
        for i, it in enumerate(self.items):
            if self._abort:
                break
            name = Path(it["path"]).name
            try:
                data, hdr = load_fits(it["path"])
                dy = self.ref_cy - it["cy"]
                dx = self.ref_cx - it["cx"]
                # Diviseur FIXE, tiré du format du fichier : identique d'une
                # exécution à l'autre, donc d'une vitesse à l'autre.
                fs = fits_full_scale(it["path"], float(np.max(data)))
                self.scales.add(fs)
                out = np.maximum(translate(data, dx, dy) / np.float32(fs), 0.0)
                dst = str(Path(self.out_dir) / f"aligned_{n_ok+1:05d}.fit")
                # après recalage, la Lune est au centre de référence
                save_fits(out, hdr, dst,
                          moon=(self.ref_cx, self.ref_cy, self.radius)
                          if self.radius else None)
                n_ok += 1
                self.ok_indexes.append(i)
                self.progress.emit(int(100*(i+1)/n),
                                   f"✓ {i+1}/{n}  —  {name}  (Δ {dx:+.1f},{dy:+.1f})")
            except Exception as e:
                self.progress.emit(int(100*(i+1)/n), f"✗ {i+1}/{n}  —  {name} : {e}")
        self.done.emit(n_ok, n, self.out_dir)


# ── Vue unifiée : pan/zoom, et (mode Lune) clic-glissé = centre, Maj+molette = rayon ─
class AlignView(QGraphicsView):
    center_at    = pyqtSignal(float, float)
    radius_delta = pyqtSignal(int)

    def __init__(self, scene, parent=None):
        super().__init__(scene, parent)
        self.setTransformationAnchor(QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.setResizeAnchor(QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform)
        self._pan = None
        self._dragging = False
        self._pick = False
        self.set_pick(False)

    def set_pick(self, on):
        """on=True (Lune) : clic-glissé pose le centre. on=False (Soleil) :
        clic-glissé = panoramique (ScrollHandDrag natif)."""
        self._pick = bool(on)
        self.setDragMode(QGraphicsView.DragMode.NoDrag if on
                         else QGraphicsView.DragMode.ScrollHandDrag)

    def wheelEvent(self, event):
        up = event.angleDelta().y() > 0
        if self._pick and (event.modifiers() & Qt.KeyboardModifier.ShiftModifier):
            self.radius_delta.emit(1 if up else -1)
        else:
            f = 1.15 if up else 1 / 1.15
            self.scale(f, f)

    def mousePressEvent(self, event):
        if self._pick and event.button() == Qt.MouseButton.LeftButton:
            self._dragging = True
            p = self.mapToScene(event.position().toPoint())
            self.center_at.emit(p.x(), p.y()); event.accept()
        elif event.button() == Qt.MouseButton.MiddleButton:
            self._pan = event.position().toPoint()
            self.setCursor(Qt.CursorShape.ClosedHandCursor); event.accept()
        else:
            super().mousePressEvent(event)

    def mouseMoveEvent(self, event):
        if self._dragging:
            p = self.mapToScene(event.position().toPoint())
            self.center_at.emit(p.x(), p.y()); event.accept()
        elif self._pan is not None:
            d = event.position().toPoint() - self._pan
            self._pan = event.position().toPoint()
            self.horizontalScrollBar().setValue(self.horizontalScrollBar().value() - d.x())
            self.verticalScrollBar().setValue(self.verticalScrollBar().value() - d.y())
            event.accept()
        else:
            super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton and self._dragging:
            self._dragging = False; event.accept()
        elif event.button() == Qt.MouseButton.MiddleButton:
            self._pan = None; self.setCursor(Qt.CursorShape.ArrowCursor); event.accept()
        else:
            super().mouseReleaseEvent(event)


# ══════════════════════════════════════════════════════════════════════════════
#  Fenêtre principale — deux modes
# ══════════════════════════════════════════════════════════════════════════════
# ── Boutons de zoom, à droite du journal ─────────────────────────────────────
class ZoomBar(QWidget):
    """Ajuster · 1:1 · zoom avant · zoom arrière, pour l'aperçu.

    Placés À CÔTÉ du journal, et non flottants au-dessus de l'aperçu : dès
    qu'on zoomait assez pour faire apparaître les barres de défilement de la
    vue, celles-ci passaient par-dessus les boutons, qui devenaient
    inatteignables dans le coin même où ils étaient ancrés.

    Ils doublent la molette et le clic-glissé plutôt qu'ils ne les
    remplacent — mais « Fit » et « 1:1 » n'ont, eux, pas d'équivalent à la
    souris.
    """

    STEP = 1.25
    BTN_W, BTN_H, GAP = 42, 24, 3

    def __init__(self, view, parent=None):
        super().__init__(parent)
        self._view = view
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(self.GAP)
        for txt, tip, fn in (
                ("Fit", _("Fit image to window"), self.fit),
                ("1:1", _("Actual size: one image pixel = one screen pixel"), self.actual),
                ("+", _("Zoom in"), lambda: self.zoom(self.STEP)),
                ("\u2212", _("Zoom out"), lambda: self.zoom(1.0 / self.STEP))):
            b = QPushButton(txt, self)
            b.setObjectName("BtnZoom")
            b.setFixedSize(self.BTN_W, self.BTN_H)
            b.setToolTip(tip)
            b.setFocusPolicy(Qt.FocusPolicy.NoFocus)      # ne vole pas le clavier
            b.clicked.connect(fn)
            lay.addWidget(b)
        self.setFixedWidth(self.BTN_W)

    @classmethod
    def height_for_buttons(cls):
        """Hauteur juste nécessaire aux quatre boutons — sert à caler le journal."""
        return 4 * cls.BTN_H + 3 * cls.GAP

    def fit(self):
        sc = self._view.scene()
        if sc is not None and not sc.sceneRect().isEmpty():
            self._view.fitInView(sc.sceneRect(), Qt.AspectRatioMode.KeepAspectRatio)

    def actual(self):
        self._view.resetTransform()

    def zoom(self, f):
        self._view.scale(f, f)


class AlignWindow(QMainWindow):

    # Mode « enchaînement » (piloté par EclipseHDR-1-Convert) : émis UNE fois,
    # quand l'alignement s'est terminé (True) ou a été arrêté / fermé (False).
    chain_finished = pyqtSignal(bool)

    def __init__(self, siril, autoload=True):
        super().__init__()
        self.siril = siril
        # autoload=False : ne pas charger la séquence courante de Siril à
        # l'ouverture (l'appelant fournit ses propres poses via start_chain).
        self._autoload = autoload
        self._chain = None; self._chain_ok = False; self._chain_sent = False
        self.setWindowTitle(_("EclipseHDR 2 · Align — Eclipse (Moon) & Sun — v{VERSION}").format(VERSION=VERSION))
        self.setMinimumSize(1080, 690)
        self.setStyleSheet(DARK_SS)

        self.mode = "moon"
        self._last_dir = os.getcwd()
        self._H = self._W = 0
        self._pixitem = None

        # Soleil
        self.seq_info = None
        self.ref_lum = None; self.ref_stretched = None
        self.ref_idx = 0; self.ref_fname = ""
        self._out_subdir = ""; self._out_base = "mp"; self._aps = []
        self._ref_worker = None; self._align_worker = None
        self._partial_worker = None
        self._ap_timer = QTimer(self); self._ap_timer.setSingleShot(True)
        self._ap_timer.setInterval(350); self._ap_timer.timeout.connect(self._refresh_aps)

        # Éclipse
        self._items = []; self._radius = 0.0; self._cur = -1; self._ref_idx = -1
        self._overlay = []; self._out_dir = ""
        self._detect = None; self._moon_align = None

        self._build_ui()
        self._refresh_sequence()
        # ☾ Éclipse par défaut : c'est l'usage de cette chaîne, et le script
        # y sert deux fois (empilement par vitesse, puis co-alignement des
        # masters). Le mode ☼ Soleil reste à un clic. Posé après la
        # construction : le signal currentIndexChanged fait le reste —
        # bascule de page, activation du pointage, chargement de la séquence.
        self.cmb_target.setCurrentIndex(1)

    # =========================================================================
    #  Construction de l'interface
    # =========================================================================
    def _build_ui(self):
        central = QWidget(); self.setCentralWidget(central)
        h = QHBoxLayout(central); h.setContentsMargins(6, 6, 6, 6); h.setSpacing(8)

        left = QWidget(); left.setFixedWidth(340)
        lv = QVBoxLayout(left); lv.setContentsMargins(0, 0, 0, 0); lv.setSpacing(6)

        trow = QHBoxLayout()
        trow.addWidget(QLabel(_("Target:")))
        self.cmb_target = QComboBox()
        # Le mode « ◑ Partialité — 2 time-lapses » est MASQUÉ : son code est
        # conservé (detect_partial, PartialAlignWorker, _build_partial_page) mais
        # il n'a pas donné de résultat exploitable sur images réelles — la
        # détection valide en synthétique ne tient pas sur les vraies données.
        # Pour le réactiver : rajouter "◑ Partialité — 2 time-lapses" ci-dessous.
        self.cmb_target.addItems([_("☼ Sun — surface (multi-point)"),
                                  _("☾ Eclipse — Moon (between exposures)")])
        self.cmb_target.currentIndexChanged.connect(self._on_mode_changed)
        trow.addWidget(self.cmb_target, 1)
        lv.addLayout(trow)

        self.stack = QStackedWidget()
        self.stack.addWidget(self._build_sun_page())
        self.stack.addWidget(self._build_moon_page())
        self.stack.addWidget(self._build_partial_page())
        lv.addWidget(self.stack, 1)
        h.addWidget(left)

        right = QWidget()
        rv = QVBoxLayout(right); rv.setContentsMargins(0, 0, 0, 0); rv.setSpacing(4)
        grp_prev = QGroupBox(_("Preview"))
        pv = QVBoxLayout(grp_prev)
        self._scene = QGraphicsScene()
        self._view = AlignView(self._scene)
        self._view.setMinimumHeight(360)
        self._view.center_at.connect(self._on_center_at)
        self._view.radius_delta.connect(self._on_radius_delta)
        self.lbl_ref_info = QLabel("—")
        self.lbl_ref_info.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.lbl_ref_info.setStyleSheet("color:#888; font-size:10px;")
        pv.addWidget(self._view); pv.addWidget(self.lbl_ref_info)
        rv.addWidget(grp_prev, stretch=3)
        self.prog = QProgressBar(); rv.addWidget(self.prog)
        # Le journal laisse la place aux boutons de zoom, à sa droite, et prend
        # exactement leur hauteur : la colonne ne dépasse ni ne flotte.
        self._zoombar = ZoomBar(self._view)
        log_row = QHBoxLayout(); log_row.setSpacing(4)
        self.log = QTextEdit(); self.log.setReadOnly(True)
        self.log.setFixedHeight(ZoomBar.height_for_buttons())
        log_row.addWidget(self.log, 1)
        log_row.addWidget(self._zoombar, 0, Qt.AlignmentFlag.AlignTop)
        rv.addLayout(log_row)
        h.addWidget(right, stretch=1)

        # Mesuré APRÈS rattachement à la fenêtre : tant que la table n'a pas de
        # parent, elle n'hérite pas de la feuille de style et son en-tête se
        # déclare 19 px au lieu de 25 — la table sortait alors trop courte.
        self.table.setMinimumHeight(table_height_for(self.table, 5))
        self.table.setMaximumHeight(table_height_for(self.table, 8))

        self.statusBar().showMessage(_("Ready."))

    def _build_sun_page(self):
        page = QWidget(); lv = QVBoxLayout(page)
        lv.setContentsMargins(0, 0, 0, 0); lv.setSpacing(6)

        grp_seq = QGroupBox(_("Current Siril sequence"))
        sv = QVBoxLayout(grp_seq)
        self.lbl_seq_name = QLabel("—"); self.lbl_seq_name.setObjectName("SeqInfoKO")
        self.lbl_seq_name.setWordWrap(True)
        self.lbl_seq_info = QLabel(""); self.lbl_seq_info.setWordWrap(True)
        self.lbl_seq_info.setStyleSheet("color:#999; font-size:10px;")
        sv.addWidget(self.lbl_seq_name); sv.addWidget(self.lbl_seq_info)
        b_refresh = QPushButton(_("⟳  Refresh")); b_refresh.clicked.connect(self._refresh_sequence)
        sv.addWidget(b_refresh)
        lv.addWidget(grp_seq)

        grp_ref = QGroupBox(_("Reference image"))
        rg = QGridLayout(grp_ref)
        rg.addWidget(QLabel(_("Mode:")), 0, 0)
        self.cmb_ref_mode = QComboBox()
        self.cmb_ref_mode.addItems([_("Sharpest"), _("First"), _("Last"), _("Manual")])
        self.cmb_ref_mode.currentIndexChanged.connect(
            lambda i: self.spn_ref_idx.setEnabled(i == 3))
        rg.addWidget(self.cmb_ref_mode, 0, 1)
        rg.addWidget(QLabel(_("Index:")), 1, 0)
        self.spn_ref_idx = QSpinBox(); self.spn_ref_idx.setRange(0, 99999)
        self.spn_ref_idx.setEnabled(False)
        rg.addWidget(self.spn_ref_idx, 1, 1)
        lv.addWidget(grp_ref)

        grp_mp = QGroupBox(_("Multi-point alignment"))
        mg = QGridLayout(grp_mp)
        self.chk_local = QCheckBox(_("Local correction (multi-point)"))
        self.chk_local.setChecked(True)
        self.chk_local.setToolTip(_("Unticked: global translation only."))
        self.chk_local.toggled.connect(lambda __: self._schedule_aps())
        mg.addWidget(self.chk_local, 0, 0, 1, 2)
        mg.addWidget(QLabel(_("Box (px):")), 1, 0)
        self.spn_box = QSpinBox(); self.spn_box.setRange(48, 384)
        self.spn_box.setSingleStep(16); self.spn_box.setValue(128)
        self.spn_box.setToolTip(_("Size of the measurement patch. Small = fine detail but fragile; large = robust but "
                                  "smooth."))
        self.spn_box.valueChanged.connect(lambda __: self._schedule_aps())
        mg.addWidget(self.spn_box, 1, 1)
        mg.addWidget(QLabel(_("Grid step (px):")), 2, 0)
        self.spn_step = QSpinBox(); self.spn_step.setRange(16, 256)
        self.spn_step.setSingleStep(8); self.spn_step.setValue(64)
        self.spn_step.valueChanged.connect(lambda __: self._schedule_aps())
        mg.addWidget(self.spn_step, 2, 1)
        mg.addWidget(QLabel(_("Max local shift (px):")), 3, 0)
        self.spn_maxloc = QSpinBox(); self.spn_maxloc.setRange(2, 64); self.spn_maxloc.setValue(12)
        self.spn_maxloc.setToolTip(_("Beyond this, the point is rejected (outlier guard)."))
        mg.addWidget(self.spn_maxloc, 3, 1)
        mg.addWidget(QLabel(_("Refinement passes:")), 4, 0)
        self.spn_pass = QSpinBox(); self.spn_pass.setRange(1, 4); self.spn_pass.setValue(2)
        mg.addWidget(self.spn_pass, 4, 1)
        self.lbl_aps = QLabel(_("points: —"))
        self.lbl_aps.setStyleSheet("color:#999; font-size:10px;")
        mg.addWidget(self.lbl_aps, 5, 0, 1, 2)
        lv.addWidget(grp_mp)

        grp_out = QGroupBox(_("Output & Siril integration"))
        og = QGridLayout(grp_out)
        og.addWidget(QLabel(_("Prefix:")), 0, 0)
        self.ed_prefix = QLineEdit("mp_")
        og.addWidget(self.ed_prefix, 0, 1)
        self.chk_convert = QCheckBox(_("Convert to a Siril sequence")); self.chk_convert.setChecked(True)
        og.addWidget(self.chk_convert, 1, 0, 1, 2)
        self.chk_stack = QCheckBox(_("Stack after alignment")); self.chk_stack.setChecked(True)
        self.chk_stack.toggled.connect(lambda c: c and self.chk_convert.setChecked(True))
        og.addWidget(self.chk_stack, 2, 0, 1, 2)
        og.addWidget(QLabel(_("Method:")), 3, 0)
        self.cmb_stack = QComboBox(); self.cmb_stack.addItems(["sum", "med", "rej 3 3", "max", "min"])
        og.addWidget(self.cmb_stack, 3, 1)
        self.chk_load = QCheckBox(_("Load the result in Siril")); self.chk_load.setChecked(True)
        og.addWidget(self.chk_load, 4, 0, 1, 2)
        lv.addWidget(grp_out)

        hint = QLabel(_("Surface: click-drag = pan · wheel = zoom. Anchor points (blue) are placed on the "
                        "structure of the reference."))
        hint.setWordWrap(True); hint.setStyleSheet("font-size:8pt; color:#888;")
        lv.addWidget(hint)

        lv.addStretch()
        self.btn_prep = QPushButton(_("Prepare the reference")); self.btn_prep.setObjectName("BtnPrep")
        self.btn_prep.clicked.connect(self._prepare_ref)
        lv.addWidget(self.btn_prep)
        self.btn_start = QPushButton(_("▶  Start alignment")); self.btn_start.setObjectName("BtnStart")
        self.btn_start.setEnabled(False); self.btn_start.clicked.connect(self._start_align)
        lv.addWidget(self.btn_start)
        self.btn_abort = QPushButton(_("⏹  Stop")); self.btn_abort.setEnabled(False)
        self.btn_abort.clicked.connect(self._abort_all)
        lv.addWidget(self.btn_abort)
        return page

    def _build_moon_page(self):
        page = QWidget(); lv = QVBoxLayout(page)
        lv.setContentsMargins(0, 0, 0, 0); lv.setSpacing(6)

        grp = QGroupBox(_("Exposures (brackets or masters per level)"))
        gv = QVBoxLayout(grp)
        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels([_("File"), "X", "Y", _("Conf.")])
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        for c in (1, 2, 3):
            self.table.horizontalHeader().setSectionResizeMode(c, QHeaderView.ResizeMode.ResizeToContents)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.itemSelectionChanged.connect(self._on_row_selected)
        gv.addWidget(self.table)
        b_cur = QPushButton(_("⟳ Current Siril sequence"))
        b_cur.setToolTip(_("Loads the images of the sequence currently open in Siril (done automatically when "
                           "entering this mode)."))
        b_cur.clicked.connect(lambda: self._load_current_sequence(announce=True))
        gv.addWidget(b_cur)
        add_row = QHBoxLayout(); add_row.addWidget(QLabel(_("Add:")))
        self._add_btns = []
        for txt, fn in (("FITS", self._add_files), (_("Sequence"), self._add_sequence),
                        (_("Folder"), self._add_folder)):
            b = QPushButton(txt); b.clicked.connect(fn); add_row.addWidget(b)
            self._add_btns.append(b)
        add_row.addStretch(); gv.addLayout(add_row)
        rm_row = QHBoxLayout(); rm_row.addWidget(QLabel(_("Remove:")))
        for txt, fn in ((_("Selection"), self._remove_sel), (_("All"), self._clear)):
            b = QPushButton(txt); b.clicked.connect(fn); rm_row.addWidget(b)
        rm_row.addStretch(); gv.addLayout(rm_row)
        self.btn_det = QPushButton(_("↻ Detect the Moon (all)"))
        self.btn_det.clicked.connect(self._detect_all)
        gv.addWidget(self.btn_det)
        lv.addWidget(grp)

        grp2 = QGroupBox(_("Reference & radius"))
        g2 = QGridLayout(grp2)
        g2.addWidget(QLabel(_("Lunar radius (px):")), 0, 0)
        self.spn_r = QSpinBox(); self.spn_r.setRange(0, 20000)
        self.spn_r.valueChanged.connect(self._on_radius_spin)
        g2.addWidget(self.spn_r, 0, 1)
        b_lock = QPushButton(_("Lock to the median radius")); b_lock.clicked.connect(self._lock_median_radius)
        g2.addWidget(b_lock, 1, 0, 1, 2)
        b_all = QPushButton(_("⊕ Apply the displayed centre to all exposures"))
        b_all.setToolTip(_("The Moon barely moves within a bracket: set a perfect centre on one sharp exposure, "
                           "then propagate it."))
        b_all.clicked.connect(self._apply_center_all)
        g2.addWidget(b_all, 2, 0, 1, 2)
        self.lbl_ref = QLabel(_("Reference: best confidence (auto)"))
        self.lbl_ref.setStyleSheet("font-size:9pt; color:#aaa;"); self.lbl_ref.setWordWrap(True)
        g2.addWidget(self.lbl_ref, 3, 0, 1, 2)
        b_ref = QPushButton(_("Set the displayed exposure as the reference"))
        b_ref.clicked.connect(self._set_ref_current)
        g2.addWidget(b_ref, 4, 0, 1, 2)
        lv.addWidget(grp2)

        grp3 = QGroupBox(_("Output & Siril integration"))
        g3 = QVBoxLayout(grp3)
        out_row = QHBoxLayout(); out_row.addWidget(QLabel(_("Folder:")))
        self.ed_out = QLineEdit(); self.ed_out.setPlaceholderText(_("empty = exposures folder"))
        out_row.addWidget(self.ed_out)
        b_o = QPushButton("…"); b_o.setFixedWidth(28); b_o.clicked.connect(self._browse_out)
        out_row.addWidget(b_o); g3.addLayout(out_row)
        seq_row = QHBoxLayout(); seq_row.addWidget(QLabel(_("Sequence:")))
        self.chk_seq = QCheckBox(_("Create aligned_.seq")); self.chk_seq.setChecked(True)
        seq_row.addWidget(self.chk_seq); seq_row.addStretch(); g3.addLayout(seq_row)
        lv.addWidget(grp3)

        hint = QLabel(_("Eclipse: click-drag = move the centre (committed on release) · Shift+wheel = radius "
                        "· wheel = zoom · middle click = pan. Check the blue circle, especially on the "
                        "diamond ring."))
        hint.setWordWrap(True); hint.setStyleSheet("font-size:8pt; color:#888;")
        lv.addWidget(hint)

        lv.addStretch()
        self.btn_align = QPushButton(_("▶  Align on the Moon")); self.btn_align.setObjectName("BtnGo")
        self.btn_align.clicked.connect(self._do_align)
        lv.addWidget(self.btn_align)
        self.btn_moon_abort = QPushButton(_("⏹  Stop")); self.btn_moon_abort.setEnabled(False)
        self.btn_moon_abort.clicked.connect(self._abort_all)
        lv.addWidget(self.btn_moon_abort)
        self._update_guide()
        return page

    # =========================================================================
    #  ◑  PARTIALITÉ (mode masqué — voir _build_ui)
    # =========================================================================
    def _build_partial_page(self):
        page = QWidget(); lv = QVBoxLayout(page)
        lv.setContentsMargins(0, 0, 0, 0); lv.setSpacing(6)

        grp_s = QGroupBox(_("Current Siril sequence"))
        sv = QVBoxLayout(grp_s)
        self.lbl_pseq = QLabel("—"); self.lbl_pseq.setObjectName("SeqInfoKO")
        self.lbl_pseq.setWordWrap(True)
        sv.addWidget(self.lbl_pseq)
        b_ref = QPushButton(_("⟳  Refresh"))
        b_ref.clicked.connect(self._refresh_partial_seq)
        sv.addWidget(b_ref)
        lv.addWidget(grp_s)

        grp_o = QGroupBox(_("Time-lapses to produce"))
        go = QGridLayout(grp_o)
        self.chk_tl_sun = QCheckBox(_("☼ Centred on the Sun"))
        self.chk_tl_sun.setChecked(True)
        self.chk_tl_sun.setToolTip(_("The Sun stays fixed: the Moon drifts in front of it. Reliable detection from end to "
                                     "end."))
        go.addWidget(self.chk_tl_sun, 0, 0, 1, 2)
        self.chk_tl_moon = QCheckBox(_("☾ Centred on the Moon"))
        self.chk_tl_moon.setChecked(True)
        self.chk_tl_moon.setToolTip(
            _("The Moon stays fixed: the Sun drifts behind it.\n"
              "WARNING: the Moon is visible ONLY where it bites into the solar disc.\n"
              "At the very start and end of partiality, its arc is too short\n"
              "to be fitted — those images will be missing from the time-lapse."))
        go.addWidget(self.chk_tl_moon, 1, 0, 1, 2)
        go.addWidget(QLabel(_("Sun prefix:")), 2, 0)
        self.ed_psun = QLineEdit("sun_")
        go.addWidget(self.ed_psun, 2, 1)
        go.addWidget(QLabel(_("Moon prefix:")), 3, 0)
        self.ed_pmoon = QLineEdit("moon_")
        go.addWidget(self.ed_pmoon, 3, 1)
        self.chk_pconv = QCheckBox(_("Convert to Siril sequences"))
        self.chk_pconv.setChecked(True)
        self.chk_pconv.setToolTip(_("Creates the sequence in each folder — ready for movie export from Siril."))
        go.addWidget(self.chk_pconv, 4, 0, 1, 2)
        lv.addWidget(grp_o)

        hint = QLabel(_("PARTIALITY images, taken with a solar filter (sharp disc on a black sky). Since the "
                        "Sun and the Moon have almost the same diameter, they are told apart by the polarity "
                        "of their edge — not by their size."))
        hint.setWordWrap(True); hint.setStyleSheet("font-size:8pt; color:#888;")
        lv.addWidget(hint)

        lv.addStretch()
        self.btn_pgo = QPushButton(_("▶  Align and produce the time-lapses"))
        self.btn_pgo.setObjectName("BtnStart")
        self.btn_pgo.clicked.connect(self._start_partial)
        lv.addWidget(self.btn_pgo)
        b_ab = QPushButton(_("⏹  Stop")); b_ab.clicked.connect(self._abort_all)
        lv.addWidget(b_ab)
        return page

    def _refresh_partial_seq(self):
        info = get_siril_sequence(self.siril)
        if info and info.get("single_file"):
            self.seq_info = None
            self.lbl_pseq.setObjectName("SeqInfoKO")
            self.lbl_pseq.setText(_("⚠ {seqname} — single-file sequence (FITSEQ/SER). Export to individual FITS.").format(seqname=info['seqname']))
        elif not info or not info["files"]:
            self.seq_info = None
            self.lbl_pseq.setObjectName("SeqInfoKO")
            self.lbl_pseq.setText(_("No sequence loaded. Open the partiality sequence in Siril, then ⟳ Refresh."))
        else:
            self.seq_info = info
            self.lbl_pseq.setObjectName("SeqInfoOK")
            self.lbl_pseq.setText(_("✓  {seqname} — {v1} image(s)\n"
                                    "📂 {work_dir}").format(seqname=info['seqname'], v1=len(info['files']), work_dir=info['work_dir']))
        self.lbl_pseq.style().unpolish(self.lbl_pseq)
        self.lbl_pseq.style().polish(self.lbl_pseq)

    def _start_partial(self):
        if not self.seq_info or not self.seq_info["files"]:
            self._log(_("⚠ No sequence loaded.")); return
        do_sun = self.chk_tl_sun.isChecked()
        do_moon = self.chk_tl_moon.isChecked()
        if not (do_sun or do_moon):
            self._log(_("Tick at least one time-lapse.")); return
        b_sun = (self.ed_psun.text().strip().rstrip("_") or "sun")
        b_moon = (self.ed_pmoon.text().strip().rstrip("_") or "moon")
        if b_sun == b_moon:
            self._log(_("⚠ The two prefixes must differ.")); return
        params = {
            "files": self.seq_info["files"],
            "out_root": self.seq_info["work_dir"],
            "base_sun": b_sun, "base_moon": b_moon,
            "do_sun": do_sun, "do_moon": do_moon,
        }
        self.btn_pgo.setEnabled(False); self.prog.setValue(0)
        self._log(_("━━ Partiality: {v0} image(s), {v1}{v2}").format(
            v0=len(params['files']),
            v1=_("Sun ") if do_sun else "", v2=_("Moon") if do_moon else ""))
        siril_safe_log(self.siril, _("EclipseHDR-2-Align — partiality time-lapses"))
        self._partial_worker = PartialAlignWorker(params)
        self._partial_worker.progress.connect(
            lambda v, m: (self.prog.setValue(v), self._log(m)))
        self._partial_worker.done.connect(self._on_partial_done)
        self._partial_worker.error.connect(lambda e: self._log(f"✗ {e}"))
        self._partial_worker.finished.connect(
            lambda: self.btn_pgo.setEnabled(True))
        self._partial_worker.start()

    def _on_partial_done(self, n_sun, n_moon, n, dir_sun, dir_moon, aborted):
        self.prog.setValue(100)
        if aborted:
            self._log(_("⏹ Interrupted ({n_sun} Sun, {n_moon} Moon out of {n}).").format(n_sun=n_sun, n_moon=n_moon, n=n))
            return
        self._log(_("✓ Done: {n_sun}/{n} Sun-centred images, {n_moon}/{n2} Moon-centred.").format(n_sun=n_sun, n=n, n_moon=n_moon, n2=n))
        if n_moon and n_moon < n:
            self._log(_("   ({v0} image(s) without a usable Moon — arc too short at the start/end of "
                        "partiality, this is expected.)").format(v0=n - n_moon))
        if not self.chk_pconv.isChecked():
            return
        orig = os.getcwd()
        for folder, base, cnt in ((dir_sun, self.ed_psun.text().strip().rstrip("_") or "sun", n_sun),
                                  (dir_moon, self.ed_pmoon.text().strip().rstrip("_") or "moon", n_moon)):
            if cnt <= 0:
                continue
            if siril_safe_cmd(self.siril, f'cd "{Path(folder).resolve()}"'):
                ok = siril_safe_cmd(self.siril, "convert", base, "-fitseq")
                if not ok:
                    ok = siril_safe_cmd(self.siril, "convert", base)
                self._log(_("✓ Sequence “{base}” created.").format(base=base) if ok
                          else _("⚠ convert failed in {name}.").format(name=Path(folder).name))
        siril_safe_cmd(self.siril, f'cd "{orig}"')
        self._log(_("→ In Siril: open the sequence you want, then export it as a movie."))

    # =========================================================================
    #  Bascule de mode
    # =========================================================================
    def _on_mode_changed(self, idx):
        self.mode = ("sun", "moon", "partial")[idx]
        self.stack.setCurrentIndex(idx)
        self._view.set_pick(self.mode == "moon")
        # réinitialise l'aperçu (les conventions d'affichage diffèrent)
        self._scene.clear(); self._pixitem = None; self._overlay = []
        self._H = self._W = 0
        if self.mode == "sun":
            self.lbl_ref_info.setText(_("No reference loaded."))
            self._refresh_sequence()
            msg = _("Sun mode.")
        elif self.mode == "moon":
            self.lbl_ref_info.setText(_("Select an exposure in the list."))
            if self._autoload and not self._items:  # défaut : la séquence Siril courante
                self._load_current_sequence(announce=False)
            self._refresh_table()
            msg = _("Eclipse mode.")
        else:
            self.lbl_ref_info.setText(_("Partiality — images taken WITH a solar filter."))
            self._refresh_partial_seq()
            msg = _("Partiality mode.")
        self.statusBar().showMessage(msg)

    # =========================================================================
    #  ☼  SOLEIL
    # =========================================================================
    def _refresh_sequence(self):
        info = get_siril_sequence(self.siril)
        if info and info.get("single_file"):
            self.seq_info = None
            self.lbl_seq_name.setObjectName("SeqInfoKO")
            self.lbl_seq_name.setText(_("⚠ {seqname} — single-file sequence").format(seqname=info['seqname']))
            self.lbl_seq_info.setText(
                _("FITSEQ/SER detected ({n_total} frames). This mode aligns individual FITS files.\n"
                  "Export the sequence to individual FITS, then ⟳.").format(n_total=info['n_total']))
            self.btn_prep.setEnabled(False); self.btn_start.setEnabled(False)
        elif not info or not info["files"]:
            self.seq_info = None
            self.lbl_seq_name.setObjectName("SeqInfoKO")
            self.lbl_seq_name.setText(_("No sequence loaded"))
            self.lbl_seq_info.setText(_("Load a sequence in Siril, then ⟳ Refresh."))
            self.btn_prep.setEnabled(False); self.btn_start.setEnabled(False)
        else:
            self.seq_info = info
            self.lbl_seq_name.setObjectName("SeqInfoOK")
            self.lbl_seq_name.setText(f"✓  {info['seqname']}")
            layers = "monochrome" if info["nb_layers"] == 1 else _("colour (3 channels)")
            self.lbl_seq_info.setText(_("{v0} image(s)  •  {layers}\n"
                                        "📂 {work_dir}").format(v0=len(info['files']), layers=layers, work_dir=info['work_dir']))
            self.spn_ref_idx.setRange(0, len(info["files"]) - 1)
            self.btn_prep.setEnabled(True)
            self._log(_("Sequence detected: {seqname} ({v1} images)").format(seqname=info['seqname'], v1=len(info['files'])))
        self.lbl_seq_name.style().unpolish(self.lbl_seq_name)
        self.lbl_seq_name.style().polish(self.lbl_seq_name)

    def _prepare_ref(self):
        if not self.seq_info:
            self._log(_("⚠ No sequence is loaded."))
            return
        mode = ["auto", "first", "last", "manual"][self.cmb_ref_mode.currentIndex()]
        self.btn_prep.setEnabled(False); self.btn_start.setEnabled(False)
        self.btn_abort.setEnabled(True); self.prog.setValue(0)
        self._log(_("Searching for the best reference…") if mode == "auto"
                  else _("Loading the reference…"))
        self._ref_worker = RefLoadWorker(self.seq_info["files"], mode, self.spn_ref_idx.value())
        self._ref_worker.progress.connect(lambda p, m: (self.prog.setValue(p), self._log(m)))
        self._ref_worker.done.connect(self._on_ref_done)
        self._ref_worker.error.connect(lambda e: self._log(f"✗ {e}"))
        self._ref_worker.finished.connect(self._set_idle)
        self._ref_worker.start()

    def _on_ref_done(self, lum, stretched, idx):
        self.ref_lum = lum; self.ref_stretched = stretched; self.ref_idx = idx
        self.ref_fname = Path(self.seq_info["files"][idx]).name
        self.lbl_ref_info.setText(
            _("Reference #{idx}  —  {ref_fname}  |  {v2}×{v3} px").format(idx=idx, ref_fname=self.ref_fname, v2=lum.shape[1], v3=lum.shape[0]))
        self.prog.setValue(100)
        self._log(_("✓ Reference ready: {ref_fname}").format(ref_fname=self.ref_fname))
        self.btn_start.setEnabled(True)
        self._refresh_aps()

    def _schedule_aps(self):
        if self.mode == "sun" and self.ref_lum is not None:
            self._ap_timer.start()

    def _refresh_aps(self):
        if self.ref_lum is None:
            return
        if self.chk_local.isChecked():
            self._aps = make_aps(self.ref_lum, self.spn_box.value(), self.spn_step.value())
            self.lbl_aps.setText(_("points: {v0}").format(v0=len(self._aps)))
        else:
            self._aps = []
            self.lbl_aps.setText(_("points: — (global only)"))
        self._draw_preview()

    def _draw_preview(self):
        """Référence + points d'ancrage gravés dans le pixmap (des milliers
        d'items de scène rendraient l'interface poussive)."""
        if self.ref_stretched is None:
            return
        self._H, self._W = self.ref_stretched.shape
        pm = lum_to_pixmap(self.ref_stretched)
        if self._aps:
            H = self.ref_stretched.shape[0]
            painter = QPainter(pm)
            painter.setPen(QPen(QColor("#00c8ff"), 2))
            for cy, cx in self._aps:
                sy = H - 1 - cy
                painter.drawRect(cx - 3, sy - 3, 6, 6)
            painter.end()
        if self._pixitem is None:
            self._pixitem = self._scene.addPixmap(pm)
        else:
            self._pixitem.setPixmap(pm)
        self._scene.setSceneRect(0, 0, pm.width(), pm.height())
        QTimer.singleShot(50, lambda: self._view.fitInView(
            self._scene.sceneRect(), Qt.AspectRatioMode.KeepAspectRatio))

    def _start_align(self):
        if not self.seq_info or self.ref_lum is None:
            return
        base = (self.ed_prefix.text().strip().rstrip("_") or "mp")
        out_subdir = str(Path(self.seq_info["work_dir"]) / base)
        self._out_subdir = out_subdir; self._out_base = base
        params = {"files": self.seq_info["files"], "out_folder": out_subdir, "base": base,
                  "ref_lum": self.ref_lum, "box": self.spn_box.value(),
                  "step": self.spn_step.value(), "max_local": self.spn_maxloc.value(),
                  "n_pass": self.spn_pass.value(), "local_on": self.chk_local.isChecked()}
        self.btn_start.setEnabled(False); self.btn_prep.setEnabled(False)
        self.btn_abort.setEnabled(True); self.prog.setValue(0)
        mode_txt = "multi-points" if params["local_on"] else "global seul"
        self._log(_("━━ {mode_txt} alignment → {out_subdir}").format(mode_txt=mode_txt, out_subdir=out_subdir))
        siril_safe_log(self.siril, _("EclipseHDR-2-Align — {mode_txt} alignment (sequence: {base})").format(mode_txt=mode_txt, base=base))
        self._align_worker = MPAlignWorker(params)
        self._align_worker.progress.connect(lambda p, m: (self.prog.setValue(p), self._log(m)))
        self._align_worker.done.connect(self._on_sun_done)
        self._align_worker.error.connect(lambda e: self._log(f"✗ {e}"))
        self._align_worker.finished.connect(self._set_idle)
        self._align_worker.start()

    def _on_sun_done(self, n_ok, n, out_dir, aborted):
        self.prog.setValue(100)
        if aborted:
            self._log(_("⏹ Interrupted: {n_ok}/{n} images written — Siril steps (convert/stack/load) not run.").format(n_ok=n_ok, n=n))
            return
        msg = _("✓ Alignment done: {n_ok}/{n} images.").format(n_ok=n_ok, n=n)
        self._log(msg); siril_safe_log(self.siril, msg); self.statusBar().showMessage(msg)
        if n_ok == 0:
            self._log(_("⚠ No file produced — Siril steps not run."))
            return
        if not (self.chk_convert.isChecked() or self.chk_stack.isChecked()
                or self.chk_load.isChecked()):
            return
        base = self._out_base
        subdir_abs = str(Path(out_dir).resolve())
        orig_wd = os.getcwd()
        if not siril_safe_cmd(self.siril, f'cd "{subdir_abs}"'):   # guillemets : espaces
            self._log(_("⚠ Cannot 'cd {subdir_abs}' in Siril. Steps cancelled.").format(subdir_abs=subdir_abs))
            return
        try:
            if self.chk_convert.isChecked() or self.chk_stack.isChecked():
                self._log(_("→ Converting to a Siril sequence: {base}").format(base=base))
                ok = siril_safe_cmd(self.siril, "convert", base, "-fitseq")
                if not ok:
                    ok = siril_safe_cmd(self.siril, "convert", base)
                self._log(_("✓ Sequence “{base}” created.").format(base=base) if ok else _("⚠ convert failed."))
            result_file = None
            if self.chk_stack.isChecked():
                method = self.cmb_stack.currentText()
                out_img = f"{base}_stacked"
                self._log(_("→ Stacking ({method}) → {out_img}").format(method=method, out_img=out_img))
                args = ["stack", base] + method.split() + [f"-out={out_img}"]
                if siril_safe_cmd(self.siril, *args):
                    self._log(_("✓ Stacking done: {out_img}").format(out_img=out_img)); result_file = out_img
                else:
                    self._log(_("⚠ The stack command failed."))
            if self.chk_load.isChecked():
                if result_file is None:
                    result_file = f"{base}_00001"
                self._log(_("→ Loading in Siril: {result_file}").format(result_file=result_file))
                if siril_safe_cmd(self.siril, "load", result_file):
                    self._log(_("✓ Siril display updated."))
                else:
                    self._log(_("⚠ load failed (load {result_file} manually).").format(result_file=result_file))
        finally:
            siril_safe_cmd(self.siril, f'cd "{orig_wd}"')   # guillemets : espaces

    def _set_idle(self):
        self.btn_prep.setEnabled(self.seq_info is not None)
        self.btn_abort.setEnabled(False)
        self.btn_start.setEnabled(self.ref_lum is not None)

    def _abort_all(self, wait=False):
        if self._chain is not None:
            self._chain["aborted"] = True
        for w in (self._ref_worker, self._align_worker, self._detect,
                  self._moon_align, self._partial_worker):
            if w and w.isRunning():
                w.abort()
                if wait:
                    w.wait(5000)
        if not wait:
            self._log(_("⏹ Stopped."))

    # =========================================================================
    #  ☾  ÉCLIPSE — liste des poses
    # =========================================================================
    def _load_current_sequence(self, announce=True):
        """Charge dans la table les images de la séquence ouverte dans Siril."""
        info = get_siril_sequence(self.siril)
        if info and info.get("single_file"):
            if announce:
                self._log(_("⚠ {seqname}: single-file sequence (FITSEQ/SER). Export to individual FITS, or use "
                            "“Add”.").format(seqname=info['seqname']))
            return False
        if not info or not info["files"]:
            if announce:
                self._log(_("No current Siril sequence — use “Add”."))
            return False
        self._items.clear(); self._cur = -1; self._ref_idx = -1
        self._add_paths(info["files"])
        self._log(_("Siril sequence “{seqname}” loaded ({v1} exposures). Run “Detect the Moon”.").format(seqname=info['seqname'], v1=len(info['files'])))
        return True

    def _add_paths(self, paths):
        added = 0
        for p in paths:
            try:
                data, __ = load_fits(p)
                self._items.append({"path": p, "cx": data.shape[-1] / 2.0,
                                    "cy": data.shape[-2] / 2.0, "r": 0.0, "conf": 0.0,
                                    "det": False, "shape": data.shape})
                added += 1
            except Exception as e:
                self._log(f"✗ {Path(p).name} : {e}")
        # Toujours rafraîchir : « Séquence courante » vide la liste avant d'ajouter,
        # et si tous les fichiers échouent, l'affichage (et le guide) resterait périmé.
        self._refresh_table()
        if added:
            self._log(_("+ {added} exposure(s). Run “Detect the Moon”.").format(added=added))

    def _add_files(self):
        files, __ = QFileDialog.getOpenFileNames(self, _("Add exposures"), self._last_dir,
            _("FITS (*.fit *.fits *.fts *.FIT *.FITS *.FTS)"))
        if files:
            self._last_dir = str(Path(files[0]).parent)
            self._add_paths(files)

    def _add_folder(self):
        d = QFileDialog.getExistingDirectory(self, _("Folder"), self._last_dir)
        if not d:
            return
        self._last_dir = d
        files = sorted(str(f) for f in Path(d).iterdir()
                       if f.is_file() and f.suffix.lower() in FITS_EXT)
        if files:
            self._add_paths(files)
        else:
            self._log(_("No FITS in this folder."))

    def _add_sequence(self):
        f, __ = QFileDialog.getOpenFileName(self, _("Siril sequence"), self._last_dir,
                                           _("Siril sequence (*.seq)"))
        if not f:
            return
        self._last_dir = str(Path(f).parent)
        seqname = None
        try:
            with open(f, encoding="utf-8", errors="ignore") as fh:
                for line in fh:
                    m = re.match(r"\s*S\s+'([^']*)'", line)
                    if m:
                        seqname = m.group(1); break
        except Exception as e:
            self._log(_("✗ Reading .seq: {e}").format(e=e)); return
        if not seqname:
            self._log(_("Sequence name not found in the .seq.")); return
        folder = Path(f).parent
        files = sorted(str(p) for p in folder.iterdir()
                       if p.is_file() and p.suffix.lower() in FITS_EXT
                       and p.stem.startswith(seqname))
        if files:
            self._add_paths(files)
            self._log(_("Sequence “{seqname}”: {v1} image(s) loaded.").format(seqname=seqname, v1=len(files)))
        else:
            self._log(_("No FITS “{seqname}*” (single-file FITSEQ/SER sequence?).").format(seqname=seqname))

    def _remove_sel(self):
        rows = sorted({i.row() for i in self.table.selectedIndexes()}, reverse=True)
        for r in rows:
            if 0 <= r < len(self._items):
                del self._items[r]
        self._cur = -1
        self._refresh_table()

    def _clear(self):
        self._items.clear(); self._cur = -1; self._ref_idx = -1
        self._refresh_table()

    def _refresh_table(self):
        self.table.blockSignals(True)
        self.table.setRowCount(len(self._items))
        for i, it in enumerate(self._items):
            nm = QTableWidgetItem(Path(it["path"]).name); nm.setToolTip(it["path"])
            cx = QTableWidgetItem(f"{it['cx']:.0f}")
            cy = QTableWidgetItem(f"{it['cy']:.0f}")
            cf = QTableWidgetItem(f"{it['conf']:.2f}" if it["conf"] else "—")
            if it["conf"]:
                col = QColor("#7ec77e") if it["conf"] >= 0.15 else \
                      (QColor("#d9b34a") if it["conf"] >= 0.07 else QColor("#d77"))
                cf.setForeground(col)
            for c, itm in enumerate((nm, cx, cy, cf)):
                itm.setFlags(itm.flags() & ~Qt.ItemFlag.ItemIsEditable)
                self.table.setItem(i, c, itm)
        self.table.blockSignals(False)
        self._update_guide()

    # =========================================================================
    #  ☾  ÉCLIPSE — détection
    # =========================================================================
    def _update_guide(self):
        """Colore en vert LE prochain geste attendu, et lui seul.

        Liste vide → les trois boutons « Ajouter » ;
        poses chargées, limbe pas encore cherché → « Détecter la Lune » ;
        limbe cherché sur toutes les poses → « Aligner sur la Lune ».

        « Cherché » ne veut pas dire « trouvé » : une pose où la détection échoue
        (confiance « — ») compte comme traitée, sinon le guide resterait bloqué
        sur « Détecter » pour toujours. Un centre posé à la main compte aussi
        (il fixe conf à 1.0). Aucun bouton n'est désactivé : c'est un conseil de
        parcours, pas une contrainte — on peut aligner sans avoir détecté."""
        if not hasattr(self, "_add_btns"):
            return
        n = len(self._items)
        pending = n > 0 and any(not (it.get("det") or it["conf"] > 0)
                                for it in self._items)
        for b in self._add_btns:
            self._set_guide(b, n == 0)
        self._set_guide(self.btn_det, pending)
        self._set_guide(self.btn_align, n > 0 and not pending)

    @staticmethod
    def _set_guide(btn, on):
        on = bool(on)
        if bool(btn.property("guide")) == on:
            return
        btn.setProperty("guide", on)
        # la feuille de style n'est pas réévaluée toute seule au changement
        btn.style().unpolish(btn); btn.style().polish(btn)

    def _moon_busy(self):
        return any(w is not None and w.isRunning()
                   for w in (self._detect, self._moon_align))

    def _set_moon_busy(self, on):
        """Un seul calcul à la fois : relancer une détection par-dessus la
        précédente détruirait un thread en cours d'exécution."""
        self.btn_det.setEnabled(not on)
        self.btn_align.setEnabled(not on)
        self.btn_moon_abort.setEnabled(on)

    def _detect_all(self):
        if not self._items or self._moon_busy():
            return
        self.prog.setValue(0)
        self._set_moon_busy(True)
        self._log(_("Limb detection (RANSAC)…"))
        self._detect = DetectWorker([it["path"] for it in self._items])
        self._detect.result.connect(self._on_detect_one)
        self._detect.done.connect(self._on_detect_done)
        # `finished` part aussi après un arrêt, où `done` n'est pas émis.
        self._detect.finished.connect(lambda: (self._set_moon_busy(False),
                                               self._refresh_table(),
                                               self._chain_after_detect()))
        self._detect.start()

    def _on_detect_one(self, i, res):
        if 0 <= i < len(self._items):
            self._items[i]["det"] = True      # tentée, même si le limbe est introuvable
            if res is not None:
                cx, cy, r, conf = res
                self._items[i].update(cx=cx, cy=cy, r=r, conf=conf)
        self.prog.setValue(int(100 * (i + 1) / max(len(self._items), 1)))

    def _on_detect_done(self):
        self._refresh_table()
        self._lock_median_radius()
        if self._ref_idx < 0:
            self._ref_idx = max(range(len(self._items)),
                                key=lambda k: self._items[k]["conf"], default=-1)
            self._update_ref_label()
        n_ok = sum(1 for it in self._items if it["conf"] > 0)
        self._log(_("✓ Detection: {n_ok}/{v1} exposures. Check the low confidences (orange/red) by "
                    "clicking.").format(n_ok=n_ok, v1=len(self._items)))
        if self._items and self._cur < 0:
            self._select_row(0)

    # =========================================================================
    #  ⛓  Enchaînement (appelé par EclipseHDR-1-Convert)
    # =========================================================================
    def start_chain(self, files, out_dir, pause=False):
        """Charge `files`, détecte la Lune puis aligne — sans clic.

        Si `pause` est vrai, ou si la détection est douteuse (au moins une pose
        sans limbe trouvé ou de confiance rouge), on s'arrête après la détection :
        la fenêtre reste ouverte pour vérifier / corriger, et l'alignement part
        au clic sur « Aligner sur la Lune ». Dans tous les cas `chain_finished`
        dit à l'appelant si TOUTES les poses ont été alignées."""
        self._chain = {"pause": bool(pause), "aborted": False}
        self._chain_ok = False; self._chain_sent = False
        self.setWindowTitle(self.windowTitle() + _("  —  ⛓ chain"))
        self._items.clear(); self._cur = -1; self._ref_idx = -1
        self._add_paths(files)
        self.ed_out.setText(str(out_dir))
        self.chk_seq.setChecked(True)
        if len(self._items) < 2:
            self._log(_("⛓ Fewer than two readable exposures: nothing to align."))
            self._chain_finish()
            return
        self._log(_("⛓ Chain: {v0} exposures — detection, then alignment.").format(v0=len(self._items)))
        self._detect_all()

    def _chain_after_detect(self):
        if self._chain is None or self._chain_sent:
            return
        if self._chain.get("aborted"):
            self._chain_finish(); return
        # `finished` peut précéder la fin réelle du thread : on attend qu'il soit
        # inactif, sinon _do_align() se croirait occupé et refuserait de partir.
        QTimer.singleShot(30, self._chain_decide)

    def _chain_decide(self):
        if self._chain is None or self._chain_sent:
            return
        if self._moon_busy():
            QTimer.singleShot(30, self._chain_decide); return
        if self._chain.get("aborted") or any(not it["det"] for it in self._items):
            self._log(_("⏹ Detection interrupted — chain stopped."))
            self._chain_finish(); return
        doubtful = [Path(it["path"]).name for it in self._items if it["conf"] < 0.07]
        if self._chain["pause"] or doubtful:
            why = (_("check requested") if self._chain["pause"] else
                   _("{v0} exposure(s) with low confidence or no limb found").format(v0=len(doubtful)))
            self._log(_("⏸ Pause: {why}. Check the blue circles, fix them if needed, then click “Align on "
                        "the Moon”. (Closing the window stops the chain.)").format(why=why))
            return
        self._log(_("⛓ Reliable detection on all exposures: alignment started."))
        self._do_align()

    def _chain_finish(self):
        """Prévient l'appelant, une seule fois, quand plus aucun thread ne tourne."""
        if self._chain is not None and not self._chain_sent:
            self._chain_sent = True
            self.chain_finished.emit(self._chain_ok)

    def _lock_median_radius(self):
        rs = [it["r"] for it in self._items if it["conf"] > 0 and it["r"] > 0]
        if rs:
            self._radius = float(np.median(rs))
            self.spn_r.blockSignals(True); self.spn_r.setValue(int(round(self._radius)))
            self.spn_r.blockSignals(False)
            self._draw_overlay()
            self._log(_("Lunar radius locked to {radius:.0f} px (median).").format(radius=self._radius))

    # =========================================================================
    #  ☾  ÉCLIPSE — aperçu & édition manuelle
    # =========================================================================
    def _on_row_selected(self):
        rows = [i.row() for i in self.table.selectedIndexes()]
        if rows:
            self._select_row(rows[0])

    def _select_row(self, idx):
        if not (0 <= idx < len(self._items)):
            return
        self._cur = idx
        try:
            data, __ = load_fits(self._items[idx]["path"])
        except Exception as e:
            self._log(f"✗ {e}"); return
        lum = to_lum(data)
        self._H, self._W = lum.shape
        pm = lum_to_pixmap(autostretch_lum(lum))
        if self._pixitem is None:
            self._pixitem = self._scene.addPixmap(pm)
        else:
            self._pixitem.setPixmap(pm)
        self._scene.setSceneRect(0, 0, pm.width(), pm.height())
        QTimer.singleShot(30, lambda: self._view.fitInView(
            self._scene.sceneRect(), Qt.AspectRatioMode.KeepAspectRatio))
        self._draw_overlay()

    def _draw_overlay(self):
        for it in self._overlay:
            self._scene.removeItem(it)
        self._overlay.clear()
        if self.mode != "moon" or self._cur < 0 or self._H == 0:
            return
        it = self._items[self._cur]
        sx = it["cx"]; sy = self._H - 1 - it["cy"]
        pen = QPen(QColor("#ff3333")); pen.setCosmetic(True); pen.setWidth(2)
        L = 12
        self._overlay.append(self._scene.addLine(sx - L, sy, sx + L, sy, pen))
        self._overlay.append(self._scene.addLine(sx, sy - L, sx, sy + L, pen))
        lr = self._radius if self._radius > 0 else it["r"]
        if lr > 0:
            penc = QPen(QColor("#33aaff")); penc.setCosmetic(True); penc.setWidth(2)
            self._overlay.append(self._scene.addEllipse(sx - lr, sy - lr, 2*lr, 2*lr, penc))

    def _on_center_at(self, sx, sy):
        # mode Lune uniquement (pick actif) : le centre suit la souris.
        if self.mode != "moon" or self._cur < 0 or self._H == 0:
            return
        it = self._items[self._cur]
        it["cx"] = float(sx); it["cy"] = float(self._H - 1 - sy); it["conf"] = 1.0
        self._update_guide()
        self._draw_overlay()
        self.table.blockSignals(True)
        for col, txt in ((1, f"{it['cx']:.0f}"), (2, f"{it['cy']:.0f}"), (3, "1.00")):
            cell = self.table.item(self._cur, col)
            if cell:
                cell.setText(txt)
                if col == 3:
                    cell.setForeground(QColor("#7ec77e"))
        self.table.blockSignals(False)

    def _on_radius_delta(self, direction):
        step = max(1, int(self.spn_r.value() * 0.03))
        self.spn_r.setValue(self.spn_r.value() + direction * step)

    def _on_radius_spin(self, val):
        self._radius = float(val)
        self._draw_overlay()

    # =========================================================================
    #  ☾  ÉCLIPSE — référence & alignement
    # =========================================================================
    def _apply_center_all(self):
        if self._cur < 0:
            self._log(_("Display an exposure first and set its centre."))
            return
        cx = self._items[self._cur]["cx"]; cy = self._items[self._cur]["cy"]
        for it in self._items:
            it["cx"] = cx; it["cy"] = cy; it["conf"] = 1.0
        self._refresh_table()
        self.table.selectRow(self._cur)
        self._draw_overlay()
        self._log(_("Centre ({cx:.0f}, {cy:.0f}) applied to all exposures.").format(cx=cx, cy=cy))

    def _set_ref_current(self):
        if self._cur >= 0:
            self._ref_idx = self._cur
            self._update_ref_label()

    def _update_ref_label(self):
        if 0 <= self._ref_idx < len(self._items):
            self.lbl_ref.setText(_("Reference: {name}").format(name=Path(self._items[self._ref_idx]['path']).name))

    def _do_align(self):
        if self._moon_busy():
            return
        if len(self._items) < 2:
            self._log(_("Add at least two exposures.")); return
        if self._ref_idx < 0:
            self._ref_idx = max(range(len(self._items)),
                                key=lambda k: self._items[k]["conf"], default=0)
            self._update_ref_label()
        ref = self._items[self._ref_idx]
        out = self.ed_out.text().strip() or str(Path(self._items[0]["path"]).parent)
        self._out_dir = out
        self._set_moon_busy(True); self.prog.setValue(0)
        self._log(_("━━ Alignment on the Moon → {out}  (ref: {name})").format(out=out, name=Path(ref['path']).name))
        self._moon_align = MoonAlignWorker(
            [{"path": it["path"], "cx": it["cx"], "cy": it["cy"]} for it in self._items],
            ref["cx"], ref["cy"], out,
            radius=(self._radius if self._radius > 0 else ref.get("r", 0.0)))
        self._moon_align.progress.connect(lambda v, m: (self.prog.setValue(v), self._log(m)))
        self._moon_align.done.connect(self._on_moon_done)
        self._moon_align.error.connect(lambda e: self._log(f"✗ {e}"))
        self._moon_align.finished.connect(lambda: (self._set_moon_busy(False),
                                                   self._chain_finish()))
        self._moon_align.start()

    def _on_moon_done(self, n_ok, n, out_dir):
        w = self._moon_align
        scales = sorted(getattr(w, "scales", ()))
        self._log(_("✓ {n_ok}/{n} exposures aligned → {out_dir}").format(n_ok=n_ok, n=n, out_dir=out_dir))
        if scales:
            self._log(_("   Scale: values ÷ ") + _(" and ÷ ").join(f"{v:.0f}" for v in scales)
                      + _(" (file-format constant — identical for all shutter speeds)."))
        if len(scales) > 1:
            self._log(_("⚠ Mixed formats (integers and floats): each exposure was brought back to ITS full "
                        "scale. Check that this is intended."))
        siril_safe_log(self.siril, _("EclipseHDR-2-Align — {n_ok}/{n} exposures aligned on the Moon.").format(n_ok=n_ok, n=n))
        if self.chk_seq.isChecked() and n_ok > 0:
            self._write_seq(out_dir, n_ok, list(getattr(w, "ok_indexes", [])))
        # Réussi = TOUTES les poses alignées. Un arrêt en cours de route laisse
        # n_ok < n (et un .seq partiel) : l'existence du fichier ne prouve rien.
        self._chain_ok = (n_ok == n and n_ok > 0)

    def _write_seq(self, out_dir, n_ok, ok_indexes=()):
        """Écrit aligned_.seq directement (ne référence que aligned_NNNNN.fit,
        donc aucun mélange même si d'autres FITS traînent — contrairement à convert).

        Les sorties sont numérotées dans l'ordre des poses RÉUSSIES : si l'une
        échoue, les suivantes remontent d'un rang. La référence du .seq est
        donc cherchée dans cette liste, pas reprise telle quelle de la table."""
        layers = 3 if (self._items and len(self._items[0]["shape"]) == 3) else 1
        if self._ref_idx in ok_indexes:
            ref0 = list(ok_indexes).index(self._ref_idx)
        else:
            ref0 = max(0, min(self._ref_idx, n_ok - 1))
        try:
            lines = [_("#Siril sequence file. Generated by EclipseHDR-2-Align."),
                     f"S 'aligned_' 1 {n_ok} {n_ok} 5 {ref0} 1", f"L {layers}"]
            lines += [f"I {i} 1" for i in range(1, n_ok + 1)]
            (Path(out_dir) / "aligned_.seq").write_text("\n".join(lines) + "\n")
            self._log(_("✓ Sequence “aligned_.seq” created. In Siril: Open a sequence → aligned_.seq"))
        except Exception as e:
            self._log(_("⚠ aligned_.seq: {e}").format(e=e))

    def _browse_out(self):
        d = QFileDialog.getExistingDirectory(self, _("Output folder"), self._last_dir)
        if d:
            self._last_dir = d
            self.ed_out.setText(d)

    # =========================================================================
    def _log(self, msg):
        esc = html.escape(msg)
        weight = "bold" if msg.lstrip().startswith(("⚠", "✗")) else "normal"
        self.log.append(f'<div style="white-space:pre-wrap; font-weight:{weight}">{esc}</div>')
        self.log.ensureCursorVisible()
        self.statusBar().showMessage(msg)

    def closeEvent(self, event):
        self._abort_all(wait=True)
        # Fermer avant la fin = arrêter : `_chain_ok` n'est vrai que si TOUTES les
        # poses ont été alignées (voir _on_moon_done), donc ceci émet False.
        self._chain_finish()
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
    "No file in the sequence.":
        "Aucun fichier dans la séquence.",
    "Analysing {v0}/{n}  —  {name}":
        "Analyse {v0}/{n}  —  {name}",
    "Loading reference: {name}":
        "Chargement référence : {name}",
    "Loading error: {e}":
        "Erreur chargement : {e}",
    "Cannot create output folder: {e}":
        "Création dossier sortie impossible : {e}",
    "Anchor points on the reference…":
        "Points d'ancrage sur la référence…",
    "{v0} anchor points kept (box {box}px, step {step}px).":
        "{v0} points d'ancrage retenus (boîte {box}px, pas {step}px).",
    "⚠ No anchor point (image too smooth?) → global translation only.":
        "⚠ Aucun point d'ancrage (image trop lisse ?) → translation globale seule.",
    "dimensions differ from the reference":
        "dimensions différentes de la référence",
    "global shift out of range ({gdx:+.0f},{gdy:+.0f})":
        "décalage global aberrant ({gdx:+.0f},{gdy:+.0f})",
    "Folder {folder}: {e}":
        "Dossier {folder} : {e}",
    "Detecting {v0}/{n} — Sun {ns}, Moon {nm}":
        "Détection {v0}/{n} — Soleil {ns}, Lune {nm}",
    "⚠ Sun detected on no image — Sun time-lapse abandoned.":
        "⚠ Soleil détecté sur aucune image — time-lapse Soleil abandonné.",
    "⚠ Moon detected on no image — Moon time-lapse abandoned. (It is only visible where it bites into the solar disc.)":
        "⚠ Lune détectée sur aucune image — time-lapse Lune abandonné. (Elle n'est visible que là où elle mord le disque solaire.)",
    "Sun Δ({dx:+.1f},{dy:+.1f})":
        "Soleil Δ({dx:+.1f},{dy:+.1f})",
    "Sun not detected":
        "Soleil non détecté",
    "Moon Δ({dx:+.1f},{dy:+.1f})":
        "Lune Δ({dx:+.1f},{dy:+.1f})",
    "Moon not detected":
        "Lune non détectée",
    "Output folder: {e}":
        "Dossier de sortie : {e}",
    "Fit image to window":
        "Ajuster l'image à la fenêtre",
    "Actual size: one image pixel = one screen pixel":
        "Taille réelle : un pixel image = un pixel écran",
    "Zoom in":
        "Zoom avant",
    "Zoom out":
        "Zoom arrière",
    "EclipseHDR 2 · Align — Eclipse (Moon) & Sun — v{VERSION}":
        "EclipseHDR 2 · Align — Éclipse (Lune) & Soleil — v{VERSION}",
    "Target:":
        "Cible :",
    "☼ Sun — surface (multi-point)":
        "☼ Soleil — surface (multi-points)",
    "☾ Eclipse — Moon (between exposures)":
        "☾ Éclipse — Lune (inter-poses)",
    "Preview":
        "Aperçu",
    "Ready.":
        "Prêt.",
    "Current Siril sequence":
        "Séquence Siril courante",
    "⟳  Refresh":
        "⟳  Rafraîchir",
    "Reference image":
        "Image de référence",
    "Mode:":
        "Mode :",
    "Sharpest":
        "Meilleure netteté",
    "First":
        "Première",
    "Last":
        "Dernière",
    "Manual":
        "Manuel",
    "Index:":
        "Index :",
    "Multi-point alignment":
        "Alignement multi-points",
    "Local correction (multi-point)":
        "Correction locale (multi-points)",
    "Unticked: global translation only.":
        "Décoché : translation globale seule.",
    "Box (px):":
        "Boîte (px) :",
    "Size of the measurement patch. Small = fine detail but fragile; large = robust but smooth.":
        "Taille du patch de mesure. Petit = détail fin mais fragile ; grand = robuste mais lisse.",
    "Grid step (px):":
        "Pas de grille (px) :",
    "Max local shift (px):":
        "Décalage local max (px) :",
    "Beyond this, the point is rejected (outlier guard).":
        "Au-delà, le point est rejeté (anti-aberration).",
    "Refinement passes:":
        "Passes de raffinement :",
    "points: —":
        "points : —",
    "Output & Siril integration":
        "Sortie & intégration Siril",
    "Prefix:":
        "Préfixe :",
    "Convert to a Siril sequence":
        "Convertir en séquence Siril",
    "Stack after alignment":
        "Empiler après alignement",
    "Method:":
        "Méthode :",
    "Load the result in Siril":
        "Charger le résultat dans Siril",
    "Surface: click-drag = pan · wheel = zoom. Anchor points (blue) are placed on the structure of the reference.":
        "Surface : clic-glissé = panoramique · molette = zoom. Les points d'ancrage (bleus) sont posés sur la structure de la référence.",
    "Prepare the reference":
        "Préparer la référence",
    "▶  Start alignment":
        "▶  Démarrer l'alignement",
    "⏹  Stop":
        "⏹  Arrêter",
    "Exposures (brackets or masters per level)":
        "Poses (brackets ou masters par niveau)",
    "File":
        "Fichier",
    "⟳ Current Siril sequence":
        "⟳ Séquence Siril courante",
    "Loads the images of the sequence currently open in Siril (done automatically when entering this mode).":
        "Charge les images de la séquence actuellement ouverte dans Siril (fait automatiquement en entrant dans ce mode).",
    "Add:":
        "Ajouter :",
    "Sequence":
        "Séquence",
    "Folder":
        "Dossier",
    "Remove:":
        "Retirer :",
    "Selection":
        "La sélection",
    "All":
        "Tout",
    "↻ Detect the Moon (all)":
        "↻ Détecter la Lune (toutes)",
    "Reference & radius":
        "Référence & rayon",
    "Lunar radius (px):":
        "Rayon lunaire (px) :",
    "Lock to the median radius":
        "Verrouiller au rayon médian",
    "⊕ Apply the displayed centre to all exposures":
        "⊕ Appliquer le centre affiché à toutes les poses",
    "The Moon barely moves within a bracket: set a perfect centre on one sharp exposure, then propagate it.":
        "La Lune bouge à peine dans un bracket : réglez un centre parfait sur une pose nette, puis propagez-le.",
    "Reference: best confidence (auto)":
        "Référence : meilleure confiance (auto)",
    "Set the displayed exposure as the reference":
        "Définir la pose affichée comme référence",
    "Folder:":
        "Dossier :",
    "empty = exposures folder":
        "vide = dossier des poses",
    "Sequence:":
        "Séquence :",
    "Create aligned_.seq":
        "Créer aligned_.seq",
    "Eclipse: click-drag = move the centre (committed on release) · Shift+wheel = radius · wheel = zoom · middle click = pan. Check the blue circle, especially on the diamond ring.":
        "Éclipse : clic-glissé = déplacer le centre (validé au relâchement) · Maj+molette = rayon · molette = zoom · clic milieu = déplacer la vue. Vérifiez le cercle bleu, surtout sur le diamant.",
    "▶  Align on the Moon":
        "▶  Aligner sur la Lune",
    "Time-lapses to produce":
        "Time-lapses à produire",
    "☼ Centred on the Sun":
        "☼ Centré sur le Soleil",
    "The Sun stays fixed: the Moon drifts in front of it. Reliable detection from end to end.":
        "Le Soleil reste fixe : c'est la Lune qui défile devant lui. Détection fiable de bout en bout.",
    "☾ Centred on the Moon":
        "☾ Centré sur la Lune",
    "The Moon stays fixed: the Sun drifts behind it.\nWARNING: the Moon is visible ONLY where it bites into the solar disc.\nAt the very start and end of partiality, its arc is too short\nto be fitted — those images will be missing from the time-lapse.":
        "La Lune reste fixe : c'est le Soleil qui défile derrière.\nATTENTION : la Lune n'est visible QUE là où elle mord le disque\nsolaire. En tout début et toute fin de partialité, son arc est trop\ncourt pour être ajusté — ces images seront absentes du time-lapse.",
    "Sun prefix:":
        "Préfixe Soleil :",
    "Moon prefix:":
        "Préfixe Lune :",
    "Convert to Siril sequences":
        "Convertir en séquences Siril",
    "Creates the sequence in each folder — ready for movie export from Siril.":
        "Crée la séquence dans chaque dossier — prête pour l'export en film depuis Siril.",
    "PARTIALITY images, taken with a solar filter (sharp disc on a black sky). Since the Sun and the Moon have almost the same diameter, they are told apart by the polarity of their edge — not by their size.":
        "Images de PARTIALITÉ, prises au filtre solaire (disque net sur ciel noir). Soleil et Lune ayant presque le même diamètre, ils sont distingués par la polarité de leur bord — pas par leur taille.",
    "▶  Align and produce the time-lapses":
        "▶  Aligner et produire les time-lapses",
    "⚠ {seqname} — single-file sequence (FITSEQ/SER). Export to individual FITS.":
        "⚠ {seqname} — séquence mono-fichier (FITSEQ/SER). Exportez en FITS individuels.",
    "No sequence loaded. Open the partiality sequence in Siril, then ⟳ Refresh.":
        "Aucune séquence chargée. Ouvrez la séquence de partialité dans Siril, puis ⟳ Rafraîchir.",
    "⚠ No sequence loaded.":
        "⚠ Aucune séquence chargée.",
    "Tick at least one time-lapse.":
        "Cochez au moins un time-lapse.",
    "⚠ The two prefixes must differ.":
        "⚠ Les deux préfixes doivent différer.",
    "━━ Partiality: {v0} image(s), {v1}{v2}":
        "━━ Partialité : {v0} image(s), {v1}{v2}",
    "EclipseHDR-2-Align — partiality time-lapses":
        "EclipseHDR-2-Align — time-lapses de partialité",
    "⏹ Interrupted ({n_sun} Sun, {n_moon} Moon out of {n}).":
        "⏹ Interrompu ({n_sun} Soleil, {n_moon} Lune sur {n}).",
    "✓ Done: {n_sun}/{n} Sun-centred images, {n_moon}/{n2} Moon-centred.":
        "✓ Terminé : {n_sun}/{n} images centrées Soleil, {n_moon}/{n2} centrées Lune.",
    "   ({v0} image(s) without a usable Moon — arc too short at the start/end of partiality, this is expected.)":
        "   ({v0} image(s) sans Lune exploitable — arc trop court en début/fin de partialité, c'est attendu.)",
    "✓ Sequence “{base}” created.":
        "✓ Séquence «{base}» créée.",
    "⚠ convert failed in {name}.":
        "⚠ convert a échoué dans {name}.",
    "→ In Siril: open the sequence you want, then export it as a movie.":
        "→ Dans Siril : ouvrez la séquence voulue, puis exportez en film.",
    "No reference loaded.":
        "Aucune référence chargée.",
    "Sun mode.":
        "Mode Soleil.",
    "Select an exposure in the list.":
        "Sélectionnez une pose dans la liste.",
    "Eclipse mode.":
        "Mode Éclipse.",
    "Partiality — images taken WITH a solar filter.":
        "Partialité — images prises AU FILTRE solaire.",
    "Partiality mode.":
        "Mode Partialité.",
    "⚠ {seqname} — single-file sequence":
        "⚠ {seqname} — séquence mono-fichier",
    "FITSEQ/SER detected ({n_total} frames). This mode aligns individual FITS files.\nExport the sequence to individual FITS, then ⟳.":
        "FITSEQ/SER détecté ({n_total} frames). Ce mode aligne des FITS individuels.\nExportez la séquence en FITS individuels puis ⟳.",
    "No sequence loaded":
        "Aucune séquence chargée",
    "Load a sequence in Siril, then ⟳ Refresh.":
        "Chargez une séquence dans Siril puis ⟳ Rafraîchir.",
    "colour (3 channels)":
        "couleur (3 canaux)",
    "Sequence detected: {seqname} ({v1} images)":
        "Séquence détectée : {seqname} ({v1} images)",
    "⚠ No sequence is loaded.":
        "⚠ Pas de séquence chargée.",
    "Searching for the best reference…":
        "Recherche de la meilleure référence…",
    "Loading the reference…":
        "Chargement de la référence…",
    "Reference #{idx}  —  {ref_fname}  |  {v2}×{v3} px":
        "Référence #{idx}  —  {ref_fname}  |  {v2}×{v3} px",
    "✓ Reference ready: {ref_fname}":
        "✓ Référence prête : {ref_fname}",
    "points: {v0}":
        "points : {v0}",
    "points: — (global only)":
        "points : — (global seul)",
    "━━ {mode_txt} alignment → {out_subdir}":
        "━━ Alignement {mode_txt} → {out_subdir}",
    "EclipseHDR-2-Align — {mode_txt} alignment (sequence: {base})":
        "EclipseHDR-2-Align — alignement {mode_txt} (séquence : {base})",
    "⏹ Interrupted: {n_ok}/{n} images written — Siril steps (convert/stack/load) not run.":
        "⏹ Interrompu : {n_ok}/{n} images écrites — étapes Siril (convert/stack/load) non lancées.",
    "✓ Alignment done: {n_ok}/{n} images.":
        "✓ Alignement terminé : {n_ok}/{n} images.",
    "⚠ No file produced — Siril steps not run.":
        "⚠ Aucun fichier produit — étapes Siril non lancées.",
    "⚠ Cannot 'cd {subdir_abs}' in Siril. Steps cancelled.":
        "⚠ Impossible de faire 'cd {subdir_abs}' dans Siril. Étapes annulées.",
    "→ Converting to a Siril sequence: {base}":
        "→ Conversion en séquence Siril : {base}",
    "⚠ convert failed.":
        "⚠ Échec de convert.",
    "→ Stacking ({method}) → {out_img}":
        "→ Empilement ({method}) → {out_img}",
    "✓ Stacking done: {out_img}":
        "✓ Empilement terminé : {out_img}",
    "⚠ The stack command failed.":
        "⚠ Échec de la commande stack.",
    "→ Loading in Siril: {result_file}":
        "→ Chargement dans Siril : {result_file}",
    "✓ Siril display updated.":
        "✓ Affichage dans Siril mis à jour.",
    "⚠ load failed (load {result_file} manually).":
        "⚠ Échec de load (chargez {result_file} manuellement).",
    "⏹ Stopped.":
        "⏹ Arrêté.",
    "⚠ {seqname}: single-file sequence (FITSEQ/SER). Export to individual FITS, or use “Add”.":
        "⚠ {seqname} : séquence mono-fichier (FITSEQ/SER). Exportez en FITS individuels, ou utilisez « Ajouter ».",
    "No current Siril sequence — use “Add”.":
        "Aucune séquence Siril courante — utilisez « Ajouter ».",
    "Siril sequence “{seqname}” loaded ({v1} exposures). Run “Detect the Moon”.":
        "Séquence Siril «{seqname}» chargée ({v1} poses). Lancez « Détecter la Lune ».",
    "+ {added} exposure(s). Run “Detect the Moon”.":
        "+ {added} pose(s). Lancez « Détecter la Lune ».",
    "Add exposures":
        "Ajouter des poses",
    "No FITS in this folder.":
        "Aucun FITS dans ce dossier.",
    "Siril sequence":
        "Séquence Siril",
    "Siril sequence (*.seq)":
        "Séquence Siril (*.seq)",
    "✗ Reading .seq: {e}":
        "✗ Lecture .seq : {e}",
    "Sequence name not found in the .seq.":
        "Nom de séquence introuvable dans le .seq.",
    "Sequence “{seqname}”: {v1} image(s) loaded.":
        "Séquence «{seqname}» : {v1} image(s) chargée(s).",
    "No FITS “{seqname}*” (single-file FITSEQ/SER sequence?).":
        "Aucun FITS «{seqname}*» (séquence mono-fichier FITSEQ/SER ?).",
    "Limb detection (RANSAC)…":
        "Détection du limbe (RANSAC)…",
    "✓ Detection: {n_ok}/{v1} exposures. Check the low confidences (orange/red) by clicking.":
        "✓ Détection : {n_ok}/{v1} poses. Vérifiez les faibles confiances (orange/rouge) au clic.",
    "  —  ⛓ chain":
        "  —  ⛓ enchaînement",
    "⛓ Fewer than two readable exposures: nothing to align.":
        "⛓ Moins de deux poses lisibles : rien à aligner.",
    "⛓ Chain: {v0} exposures — detection, then alignment.":
        "⛓ Enchaînement : {v0} poses — détection, puis alignement.",
    "⏹ Detection interrupted — chain stopped.":
        "⏹ Détection interrompue — enchaînement arrêté.",
    "check requested":
        "vérification demandée",
    "{v0} exposure(s) with low confidence or no limb found":
        "{v0} pose(s) à confiance faible ou sans limbe trouvé",
    "⏸ Pause: {why}. Check the blue circles, fix them if needed, then click “Align on the Moon”. (Closing the window stops the chain.)":
        "⏸ Pause : {why}. Vérifiez les cercles bleus, corrigez au besoin, puis cliquez « Aligner sur la Lune ». (Fermer la fenêtre arrête l'enchaînement.)",
    "⛓ Reliable detection on all exposures: alignment started.":
        "⛓ Détection fiable sur toutes les poses : alignement lancé.",
    "Lunar radius locked to {radius:.0f} px (median).":
        "Rayon lunaire verrouillé à {radius:.0f} px (médiane).",
    "Display an exposure first and set its centre.":
        "Affichez d'abord une pose et réglez son centre.",
    "Centre ({cx:.0f}, {cy:.0f}) applied to all exposures.":
        "Centre ({cx:.0f}, {cy:.0f}) appliqué à toutes les poses.",
    "Reference: {name}":
        "Référence : {name}",
    "Add at least two exposures.":
        "Ajoutez au moins deux poses.",
    "━━ Alignment on the Moon → {out}  (ref: {name})":
        "━━ Alignement sur la Lune → {out}  (réf : {name})",
    "✓ {n_ok}/{n} exposures aligned → {out_dir}":
        "✓ {n_ok}/{n} poses alignées → {out_dir}",
    "   Scale: values ÷ ":
        "   Échelle : valeurs ÷ ",
    " (file-format constant — identical for all shutter speeds).":
        " (constante du format de fichier — identique pour toutes les vitesses).",
    "⚠ Mixed formats (integers and floats): each exposure was brought back to ITS full scale. Check that this is intended.":
        "⚠ Formats mélangés (entiers et flottants) : chaque pose a été ramenée à SA pleine échelle. Vérifiez que c'est voulu.",
    "EclipseHDR-2-Align — {n_ok}/{n} exposures aligned on the Moon.":
        "EclipseHDR-2-Align — {n_ok}/{n} poses alignées sur la Lune.",
    "#Siril sequence file. Generated by EclipseHDR-2-Align.":
        "#Siril sequence file. Généré par EclipseHDR-2-Align.",
    "✓ Sequence “aligned_.seq” created. In Siril: Open a sequence → aligned_.seq":
        "✓ Séquence «aligned_.seq» créée. Dans Siril : Ouvrir une séquence → aligned_.seq",
    "⚠ aligned_.seq: {e}":
        "⚠ aligned_.seq : {e}",
    "Output folder":
        "Dossier de sortie",
    "Sun ":
        "Soleil ",
    "Moon":
        "Lune",
    " and ÷ ":
        " et ÷ ",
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
    win = AlignWindow(siril)
    win.show()
    app.exec()


if __name__ == "__main__":
    main()
