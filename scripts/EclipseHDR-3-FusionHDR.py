##############################################
# EclipseHDR-3-FusionHDR — zones non saturées (spatial)
# Fusion HDR radiométrique de poses bracketées
# Version 1.2.0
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
# Reprend tous les modes des versions antérieures (seuil, pondéré SNR,
# Mertens, variance minimale MLE) et ajoute « Zones non saturées »,
# qui est le mode par défaut :
#   1. masque DUR de saturation par pose (valeur ≥ seuil % pleine échelle) ;
#   2. masque ÉTENDU d'une marge (px) — la saturation contamine son
#      voisinage : bavure, halo de diffusion, haut de plage non linéaire ;
#   3. fondu SPATIAL (rampe sur la distance au masque, pas sur l'intensité)
#      → le relais entre poses se fait loin de la saturation, en pleine
#      zone linéaire où les poses concordent : pas de marche le long des
#      isophotes (anti-paliers structurel).
# Parmi les poses valides : pondération variance minimale (MLE, cf. v1.1),
# calibration croisée et coude doux conservés.
#
# Crédits
# -------
#   • Interface : PyQt6 / conventions VeraLux
#   • Méthode : fusion HDR radiométrique linéaire (échelle par temps de pose)
#   • Variance minimale : d'après Granados et al. 2010 — poids =
#     1/Var(radiance), modèle de bruit Var(I) = a + b·I estimé par pose

"""
FusionHDR — combine plusieurs poses de luminosités différentes (déjà
alignées et calibrées) en une seule image HDR linéaire 32 bits, chargée
dans Siril pour traitement ultérieur (courbes, etc.).

Usage général (pas seulement éclipse) :
  • Éclipse solaire — couronne + protubérances
  • Lunaire — clair de Terre, terminateur, éclipse de Lune
  • Planétaire — planète + satellites
  • Ciel profond — cœur brillant + extensions faibles (M42, M31…)

Principe
--------
Chaque pose est ramenée à une radiance commune (valeur / temps_de_pose),
puis combinée pixel à pixel. Cinq modes :
  • Zones non saturées (défaut, v1.2) — masque de saturation par pose,
    étendu d'une marge, puis fondu sur la DISTANCE à ce masque : le relais
    entre poses se fait loin de la saturation, en zone linéaire. Parmi les
    poses valides, pondération à variance minimale. Masque lunaire fondé
    sur le désaccord entre poses, protubérances superposées sans leur halo.
  • Variance minimale (v1.1) — poids = 1/Var(radiance) par pixel, modèle de
    bruit Var(I)=a+b·I mesuré sur chaque pose ; passe continûment de w∝t²
    (zones faibles, bruit de lecture) à w∝t (zones brillantes, photons).
  • Remplacement par seuil — la plus longue pose non saturée gagne
  • Mélange pondéré — moyenne pondérée par l'exposition (SNR), hors saturation
  • Fusion d'expositions (Mertens 2007) — rendu tone-mappé direct, sans
    temps de pose ni seuil ; la sortie n'est plus linéaire.

Les images doivent être **déjà recalées** (même cadrage) et linéaires.
L'alignement et la calibration restent à faire en amont (Siril, etc.).

Compatibilité
-------------
• Siril 1.3+   • Python 3.10+ (via sirilpy)
• Dépendances : numpy, astropy, scipy, PyQt6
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

s.ensure_installed("numpy", "astropy", "scipy", "PyQt6")

import numpy as np
from pathlib import Path
from typing import Optional

from astropy.io import fits
from scipy.ndimage import (gaussian_filter, gaussian_filter1d, laplace, zoom,
                           distance_transform_edt, label, binary_closing)

from PyQt6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGridLayout, QLabel, QPushButton, QComboBox, QCheckBox, QSpinBox,
    QDoubleSpinBox, QProgressBar, QTextEdit, QFileDialog, QGroupBox,
    QGraphicsView, QGraphicsScene, QScrollArea, QFrame,
    QTableWidget, QTableWidgetItem, QHeaderView, QAbstractItemView
)
from PyQt6.QtCore import Qt, QThread, pyqtSignal, QTimer
from PyQt6.QtGui import QImage, QPixmap, QPainter

VERSION = "1.2.0"

# ── Dark stylesheet ───────────────────────────────────────────────────────────
DARK_SS = """
QWidget            { background:#2b2b2b; color:#d4d4d4; font-size:11px; }
QMainWindow        { background:#2b2b2b; }
QPushButton        { background:#3c3c3c; color:#d4d4d4; border:1px solid #555;
                     border-radius:4px; padding:4px 10px; }
QPushButton:hover  { background:#4a4a4a; }
QPushButton:pressed{ background:#555; }
QPushButton:disabled { color:#666; border-color:#444; }
QPushButton#BtnGo  { background:#1e6b1e; color:#fff; font-weight:bold;
                     border:1px solid #2a9b2a; padding:6px 12px; }
QPushButton#BtnGo:hover    { background:#248c24; }
QPushButton#BtnGo:disabled { background:#333; color:#666; border-color:#444; }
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
QScrollArea        { border:none; }
"""

FITS_EXT = {".fit", ".fits", ".fts"}

#: Au-delà, la séquence ouverte dans Siril n'est pas chargée d'office au
#: lancement (chaque pose est lue en entier) : une fusion HDR porte sur une
#: poignée de masters, pas sur une série de sous-poses.
AUTOLOAD_MAX = 40


def table_height_for(table, n_rows):
    """Hauteur d'une table montrant `n_rows` lignes pleines, en-tête et cadre compris.

    Calculée sur les métriques réelles du widget, jamais fixée en pixels : la
    hauteur d'une ligne suit la police et la densité d'affichage du système,
    donc une constante juste sur un écran serait fausse sur un autre.
    """
    rh = table.verticalHeader().defaultSectionSize()
    hh = table.horizontalHeader().sizeHint().height()
    return hh + n_rows * rh + 2 * table.frameWidth()


def natural_key(name: str):
    return [int(c) if c.isdigit() else c.lower() for c in re.split(r"(\d+)", name)]


# ── FITS helpers ────────────────────────────────────────────────────────────────
def load_fits(path: str) -> tuple[np.ndarray, fits.Header]:
    """Charge un FITS → float32, forme (H,W) ou (C,H,W). Valeurs d'origine."""
    with fits.open(path) as hdul:
        hdr  = hdul[0].header
        data = hdul[0].data.astype(np.float32)
    if data.ndim == 3 and data.shape[2] in (3, 4) and data.shape[0] not in (3, 4):
        data = data.transpose(2, 0, 1)          # (H,W,C) → (C,H,W)
    if data.ndim == 3 and data.shape[0] == 4:    # ignore alpha éventuel
        data = data[:3]
    return data, hdr

def get_exptime(hdr: fits.Header) -> Optional[float]:
    for kw in ("EXPTIME", "EXPOSURE", "EXP", "EXPOINUS"):
        if kw in hdr:
            try:
                v = float(hdr[kw])
                if v > 0:
                    return v
            except Exception:
                pass
    return None

def stack_info(hdr: fits.Header):
    """(n_empilées, livetime) si l'image est un empilement Siril, sinon (0, None).

    Siril ADDITIONNE les temps de pose lors d'un empilement (d'où l'option
    `-nosum`) : LIVETIME et parfois EXPTIME valent la somme. Or `stack med` ou
    `rej` produit une MOYENNE, pas une somme — le temps de pose à utiliser pour
    la fusion HDR est donc la pose UNITAIRE. Si les groupes de vitesses n'ont
    pas le même nombre d'images, une confusion ici décale les masters les uns
    par rapport aux autres et refabrique des bandes."""
    n = 0
    for kw in ("STACKCNT", "NCOMBINE"):
        if kw in hdr:
            try:
                n = int(float(hdr[kw]))
                break
            except Exception:
                pass
    lt = None
    if "LIVETIME" in hdr:
        try:
            lt = float(hdr["LIVETIME"])
        except Exception:
            pass
    return n, lt


def to_channels(data: np.ndarray) -> list[np.ndarray]:
    return [data] if data.ndim == 2 else [data[i] for i in range(data.shape[0])]

def max_chan(data: np.ndarray) -> np.ndarray:
    """Valeur max par pixel sur les canaux (pour le test de saturation)."""
    return data if data.ndim == 2 else data.max(axis=0)

def moon_from_items(paths, shape):
    """Cercle lunaire commun aux poses d'entrée → (cx, cy, r) ou None.

    EclipseHDR-2-Align l'inscrit dans l'en-tête de chaque pose recalée, mesuré sur la
    donnée brute. Les poses étant co-alignées sur la Lune, elles portent toutes
    le même cercle : le transmettre au HDR évite à Corona et à EclipseHDR-5-Composite
    de le redécouvrir sur une image déjà traitée, où un « rayon max couronne »
    laisse un cercle parfait bien plus net que le limbe, sur lequel
    l'ajustement se fixe — d'où des centres et des rayons absurdes.

    Un désaccord entre poses signalerait un co-alignement raté : on s'abstient
    plutôt que de transmettre une position fausse.
    """
    found = []
    for p in paths:
        try:
            h = fits.getheader(p)
        except Exception:
            continue
        if all(k in h for k in ("MOONX", "MOONY", "MOONR")):
            try:
                found.append((float(h["MOONX"]), float(h["MOONY"]), float(h["MOONR"])))
            except (TypeError, ValueError):
                pass
    if not found:
        return None
    cx = float(np.median([c[0] for c in found]))
    cy = float(np.median([c[1] for c in found]))
    r = float(np.median([c[2] for c in found]))
    spread = max(max(abs(c[0] - cx), abs(c[1] - cy)) for c in found)
    if spread > 2.0:
        return None                     # poses en désaccord : co-alignement douteux
    H, W = shape[-2], shape[-1]
    if not (0 <= cx < W and 0 <= cy < H and 2 < r < max(H, W)):
        return None                     # hors cadre : géométrie changée depuis
    return cx, cy, r


def save_fits(data: np.ndarray, path: str, exptime=None, note=None, moon=None):
    """Écrit le FITS 32 bits, avec EXPTIME si le temps de pose a un sens.

    EXPTIME n'est écrit que lorsque toutes les poses fusionnées partagent la
    même vitesse : le résultat est alors ramené à l'échelle ADU d'origine et
    se comporte comme une pose unique de cette durée — la fusion finale des
    masters lit donc directement la bonne valeur, sans saisie manuelle."""
    out = np.asarray(data, dtype=np.float32)
    hdu = fits.PrimaryHDU(out)
    if exptime is not None and exptime > 0:
        hdu.header["EXPTIME"] = (float(exptime), "s, written by FusionHDR")
        hdu.header["EXPOSURE"] = (float(exptime), "s, alias de EXPTIME")
    if moon is not None:
        hdu.header["MOONX"] = (float(moon[0]), "px, Moon centre (EclipseHDR-2-Align)")
        hdu.header["MOONY"] = (float(moon[1]), "px, Moon centre (EclipseHDR-2-Align)")
        hdu.header["MOONR"] = (float(moon[2]), "px, Moon radius (EclipseHDR-2-Align)")
    if note:
        hdu.header["HISTORY"] = note[:70]
    hdu.writeto(path, overwrite=True)

# ── Affichage ────────────────────────────────────────────────────────────────
def _mtf(x, m, lo, hi):
    dist = hi - lo
    if dist < 1e-9:
        return np.where(x > lo, 1.0, 0.0).astype(np.float32)
    xp = np.clip((x - lo) / dist, 0.0, 1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        y = ((m - 1.0) * xp) / ((2.0 * m - 1.0) * xp - m)
    return np.nan_to_num(y, nan=0.0, posinf=1.0, neginf=0.0).astype(np.float32)

def autostretch_display(data: np.ndarray) -> np.ndarray:
    """(H,W) ou (C,H,W), échelle quelconque → affichage [0,1] étiré."""
    chans = to_channels(data)
    mx = max(float(c.max()) for c in chans) or 1.0
    chans = [np.clip(c / mx, 0.0, 1.0) for c in chans]
    lum = chans[0] if len(chans) == 1 else np.mean(chans, axis=0)
    stride = max(1, lum.size // 500_000)
    samp = lum.flatten()[::stride]
    med = float(np.median(samp))
    mad = float(np.median(np.abs(samp - med))) * 1.4826 or 0.001
    c0  = max(0.0, med - 2.8 * mad)
    mt  = float(_mtf(np.float32(med - c0), 0.25, 0.0, 1.0))
    out = np.stack([_mtf(c, mt, c0, 1.0) for c in chans])
    return out[0] if len(chans) == 1 else out

def to_pixmap(disp: np.ndarray) -> QPixmap:
    """disp [0,1], (H,W) ou (C,H,W) en orientation FITS → QPixmap (Y vers le haut)."""
    if disp.ndim == 2:
        g = np.ascontiguousarray(np.flipud((np.clip(disp, 0, 1) * 255).astype(np.uint8)))
        h, w = g.shape
        img = QImage(g.tobytes(), w, h, w, QImage.Format.Format_Grayscale8)
    else:
        rgb = np.flipud((np.clip(disp, 0, 1) * 255).astype(np.uint8).transpose(1, 2, 0))
        rgb = np.ascontiguousarray(rgb[:, :, :3])
        h, w, __ = rgb.shape
        img = QImage(rgb.tobytes(), w, h, 3 * w, QImage.Format.Format_RGB888)
    return QPixmap.fromImage(img)

def smoothstep(lo: float, hi: float, x: np.ndarray) -> np.ndarray:
    if hi - lo < 1e-12:
        return (x >= hi).astype(np.float32)
    t = np.clip((x - lo) / (hi - lo), 0.0, 1.0)
    return (t * t * (3.0 - 2.0 * t)).astype(np.float32)


def parse_exposure(text):
    """Lit un temps de pose saisi à la main → secondes, ou None si invalide.

    Accepte la virgule décimale (clavier français), la notation fractionnaire
    naturelle « 1/250 », un « s » final et les espaces : 0.004 · 0,004 ·
    1/250 · 1/1000 s · 2s · 2 s.
    """
    if text is None:
        return None
    t = str(text).strip().lower().replace("s", "").replace(" ", "")
    t = t.replace(" ", "").replace(",", ".")
    if not t:
        return None
    try:
        if "/" in t:
            num, den = t.split("/", 1)
            num = float(num) if num else 1.0
            den = float(den)
            if den == 0:
                return None
            return num / den
        return float(t)
    except ValueError:
        return None


def _linfit(x, y):
    """Régression linéaire y ≈ a·x + b, CENTRÉE avant résolution.

    np.polyfit construit la matrice de Vandermonde sur les valeurs brutes :
    avec des radiances couvrant 4 décades (couronne interne vs externe), elle
    est mal conditionnée → « RankWarning » et pente potentiellement fausse.
    En centrant, le conditionnement devient trivial et le résultat exact.
    """
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    if x.size < 2:
        return 1.0, 0.0
    xm = float(x.mean()); ym = float(y.mean())
    dx = x - xm
    den = float((dx * dx).sum())
    if not np.isfinite(den) or den <= 0.0:
        return 1.0, 0.0
    a = float((dx * (y - ym)).sum() / den)
    if not np.isfinite(a):
        return 1.0, 0.0
    return a, ym - a * xm


# ── Modèle de bruit (mode « Variance minimale ») ─────────────────────────────────
def estimate_noise_model(lum: np.ndarray, sat_level: float, tile: int = 64):
    """Modèle de bruit Var(I) ≈ a + b·I estimé de l'image elle-même.

    Courbe de transfert photonique « mono-image » : variance locale haute
    fréquence (MAD², robuste) vs intensité médiane, par tuiles ; on prend
    l'ENVELOPPE BASSE (quartile 25 %) par classe d'intensité pour ignorer la
    variance due aux vraies structures, puis on ajuste une droite.
    a ≈ bruit de lecture², b ≈ 1/gain (photons). Le facteur d'atténuation du
    filtre HF est identique pour toutes les poses → il se factorise et n'a
    aucun effet sur les poids relatifs.
    Retourne (a, b) dans l'échelle ADU² de l'image.
    """
    hp = lum - gaussian_filter(lum, 2.0)
    H, W = lum.shape
    t = max(16, int(tile))
    ms, vs = [], []
    for y0 in range(0, H - t + 1, t):
        for x0 in range(0, W - t + 1, t):
            tl = lum[y0:y0 + t, x0:x0 + t]
            m = float(np.median(tl))
            if m >= sat_level:            # tuile saturée : variance écrasée
                continue
            hh = hp[y0:y0 + t, x0:x0 + t]
            v = (1.4826 * float(np.median(np.abs(hh - np.median(hh))))) ** 2
            ms.append(m); vs.append(v)
    if len(ms) < 8:
        return 1e-12, 0.0
    ms = np.asarray(ms); vs = np.asarray(vs)
    # enveloppe basse par classe d'intensité (12 classes en quantiles)
    qs = np.quantile(ms, np.linspace(0.0, 1.0, 13))
    bx, by = [], []
    for i in range(12):
        sel = (ms >= qs[i]) & (ms <= qs[i + 1])
        if int(sel.sum()) >= 4:
            bx.append(float(np.median(ms[sel])))
            by.append(float(np.percentile(vs[sel], 25.0)))
    if len(bx) < 3:
        return max(float(np.percentile(vs, 25.0)), 1e-12), 0.0
    b, a = _linfit(bx, by)                                 # pente, ordonnée
    return max(float(a), 1e-12), max(float(b), 0.0)


# ── Détection du disque lunaire (mode Zones) — cf. Corona/EclipseHDR-2-Align ──────────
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


def _prominence_detail(rad, rr, rri, nb, r_in, r_out, sigma_lum, k_sig=3.0):
    """Extrait les PROTUBÉRANCES d'une pose : excès localisés au-dessus de la
    ligne de base azimutale (moyenne par anneau, par canal) — le halo/anneau
    de couronne interne EST la ligne de base, donc il est retiré. Le résultat
    est fenêtré en douceur au-dessus de k_sig × σ (pas de bruit boosté).

    La bande est BORNÉE À LA HAUTEUR DES PROTUBÉRANCES au-dessus du limbe
    (r_in → r_out) et s'éteint progressivement à son bord extérieur : une
    bande trop large capterait les streamers de la couronne (qui sont eux
    aussi des excès azimutaux) et une coupure franche dessinerait un cercle.
    """
    chans = [rad] if rad.ndim == 2 else [rad[i] for i in range(rad.shape[0])]
    zone = (rr > r_in) & (rr < r_out)
    if not zone.any():
        return np.zeros_like(rad)
    idx = rri[zone]
    cnt = np.bincount(idx, minlength=nb).astype(np.float64)
    good = cnt > 0
    ai = np.arange(nb)
    dets = []
    for c in chans:
        s = np.bincount(idx, weights=c[zone].astype(np.float64), minlength=nb)
        m = np.zeros(nb)
        m[good] = s[good] / cnt[good]
        if good.sum() >= 2:
            m = np.interp(ai, ai[good], m[good])
        m = gaussian_filter1d(m, 3.0)
        d = np.zeros_like(c)
        d[zone] = np.maximum(c[zone] - m[idx], 0.0)
        dets.append(d)
    det = dets[0] if len(dets) == 1 else np.stack(dets)
    dl = det if det.ndim == 2 else det.mean(axis=0)
    t = np.clip((dl - k_sig * sigma_lum)
                / np.maximum(2.0 * sigma_lum, 1e-12), 0.0, 1.0)
    g = (t * t * (3.0 - 2.0 * t)).astype(np.float32)
    # Extinction douce sur les 40 % extérieurs de la bande : plus aucun bord
    # net possible, quel que soit le réglage de hauteur.
    r_fade = r_out - 0.4 * max(r_out - r_in, 1e-6)
    g = g * (1.0 - smoothstep(r_fade, r_out, rr))
    return det * (g if det.ndim == 2 else g[None, :, :])


def moon_mask(shape, gy, gx, c):
    """Masque « je vois la Lune » d'une pose : 1 dans le disque → 0 dehors.

    Bord adouci sur 6 px et décalé de +4 px (le rayon détecté, √(aire/π),
    sous-estime un peu le bord réel). Cercle non détecté → la pose ne
    revendique rien (masque nul).
    """
    if c is None:
        return np.zeros(shape, np.float32)
    dd = np.hypot(gx - c[0], gy - c[1])
    return 1.0 - np.clip((dd - (c[2] + 4.0)) / 6.0, 0.0, 1.0).astype(np.float32)


def detect_moon_disk(lum):
    """Disque sombre enclos par la couronne → (cx, cy, r) ou None."""
    a = gaussian_filter(lum.astype(np.float32), 2.0)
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


# ── Fusion d'expositions de Mertens (2007) — pyramides laplaciennes ──────────────
#    Rendu tone-mappé direct (façon Photomatix « Naturel ») : pas de stade
#    linéaire → les hautes lumières (couronne interne) ne sont jamais cramées.
def _reduce(img):
    return gaussian_filter(img, 1.0, mode="nearest")[::2, ::2]

def _expand(img, shape):
    z = (shape[0] / img.shape[0], shape[1] / img.shape[1])
    return zoom(img, z, order=1, mode="nearest").astype(np.float32)

def _gauss_pyr(img, nlev):
    pyr = [img]
    for __ in range(nlev - 1):
        pyr.append(_reduce(pyr[-1]))
    return pyr

def _lap_pyr(img, nlev):
    g = _gauss_pyr(img, nlev)
    lap = [g[l] - _expand(g[l + 1], g[l].shape) for l in range(nlev - 1)]
    lap.append(g[-1])
    return lap

def _collapse(lap):
    out = lap[-1]
    for l in range(len(lap) - 2, -1, -1):
        out = lap[l] + _expand(out, lap[l].shape)
    return out

def _well_exposed(data, sigma):
    """Poids « bonne exposition » : max au gris moyen, → 0 vers noir ET blanc
    (c'est ce qui évite de cramer la couronne interne)."""
    e = np.exp(-((data - 0.5) ** 2) / (2.0 * sigma * sigma)).astype(np.float32)
    return e if data.ndim == 2 else np.prod(e, axis=0)


# ── HDR worker (fusion incrémentale, 1 image en mémoire à la fois) ──────────────
class HDRWorker(QThread):
    progress = pyqtSignal(int, str)
    done     = pyqtSignal(object, object)  # résultat, EXPTIME (ou None)
    error    = pyqtSignal(str)

    def __init__(self, params: dict, parent=None):
        super().__init__(parent)
        self.p = params
        self._abort = False

    def abort(self): self._abort = True

    def _radiance(self, data, exptime, bg_sub, bg_pct):
        if bg_sub:
            for c in to_channels(data):
                c -= np.percentile(c, bg_pct)
            np.clip(data, 0.0, None, out=data)
        return data / float(exptime)

    @staticmethod
    def _fit_pair(x, y):
        """Ajustement robuste y ≈ α·x + β (3 passes de sigma-clipping)."""
        sel = np.isfinite(x) & np.isfinite(y)
        alpha, beta = 1.0, 0.0
        for __ in range(3):
            if int(sel.sum()) < 100:
                break
            alpha, beta = _linfit(x[sel], y[sel])
            res = y - (alpha * x + beta)
            med = float(np.median(res[sel]))
            s = 1.4826 * float(np.median(np.abs(res[sel] - med)))
            if s <= 0:
                break
            sel = np.abs(res - med) < 3.0 * s
        return float(alpha), float(beta)

    def _cross_calibrate(self, items, fs, sat_lo, bg_sub, bg_pct):
        """Calibration croisée anti-bandes : corrections (gain, offset) par pose.

        Les zones de fusion changent de pose dominante le long des isophotes ;
        si les radiances I/t ne concordent pas exactement (EXIF arrondi,
        non-linéarité près de la saturation, fond de ciel variable), chaque
        transition laisse une MARCHE concentrique. Ici, chaque pose est
        régressée (robuste) sur la suivante plus longue, sur leurs pixels
        communs valides, puis les corrections sont chaînées vers la pose la
        plus longue (référence — meilleur SNR dans la couronne faible).
        Retourne {index: (A, B)} tel que radiance_corrigée = A·radiance + B."""
        n = len(items)
        order = sorted(range(n), key=lambda i: items[i][1])   # court → long
        corr = {i: (1.0, 0.0) for i in range(n)}
        lo_floor = 0.02 * fs                                  # au-dessus du bruit

        # ── Passe 1 : ajuster chaque paire voisine, SANS rien appliquer ──────
        fits = []                                             # (i_short, α, β, noms)
        for pos in range(len(order) - 1, 0, -1):
            i_long, i_short = order[pos], order[pos - 1]
            p_l, e_l = items[i_long]; p_s, e_s = items[i_short]
            d_l, __ = load_fits(p_l); d_s, __ = load_fits(p_s)
            v_l = max_chan(d_l); v_s = max_chan(d_s)
            valid = ((v_l > lo_floor) & (v_l < sat_lo) &
                     (v_s > lo_floor) & (v_s < sat_lo))
            r_l = self._radiance(d_l, e_l, bg_sub, bg_pct)
            r_s = self._radiance(d_s, e_s, bg_sub, bg_pct)
            rl = max_chan(r_l)[valid].ravel()
            rs = max_chan(r_s)[valid].ravel()
            if rl.size > 200_000:                             # sous-échantillonnage
                st = rl.size // 200_000
                rl = rl[::st]; rs = rs[::st]
            if rl.size < 500:
                self.progress.emit(2, _("⚠ Calibration: insufficient overlap {name} ↔ {name2} — skipped.").format(name=Path(p_s).name, name2=Path(p_l).name))
                fits.append((i_short, 1.0, 0.0, Path(p_s).name, Path(p_l).name))
                continue
            alpha, beta = self._fit_pair(rl, rs)              # court ≈ α·long + β
            if not np.isfinite(alpha) or not np.isfinite(beta) or alpha <= 0:
                alpha, beta = 1.0, 0.0
            fits.append((i_short, alpha, beta, Path(p_s).name, Path(p_l).name))

        # ── Contrôle de cohérence global ─────────────────────────────────────
        # Cette calibration corrige des écarts RÉSIDUELS (quelques %) : EXIF
        # arrondis, non-linéarité, fond de ciel. Si les écarts atteignent un
        # facteur ~2 par cran, ce ne sont pas des résidus — les temps de pose
        # eux-mêmes sont faux. Les chaîner amplifierait la pose la plus courte
        # d'un facteur énorme (×177 sur 8 crans) et brûlerait toute l'image.
        # Dans ce cas : on n'applique RIEN (comportement homogène) et on le dit.
        gains = [1.0 / a for __, a, __, __, __ in fits if a > 0]
        gmed = float(np.median(gains)) if gains else 1.0
        if not (0.8 < gmed < 1.25):
            self.progress.emit(2,
                _("⚠ Cross-calibration DISABLED: median discrepancy of ×{gmed:.2f} per step between "
                  "neighbouring exposures. This is not a residual — your exposure times are wrong "
                  "(ratio ~×{gmed2:.1f} per step). Enter the true EXIF values in the “Exp (s)” column "
                  "instead of estimating them.").format(gmed=gmed, gmed2=gmed))
            return corr

        # ── Passe 2 : chaînage vers la pose la plus longue (référence) ───────
        A_next, B_next = 1.0, 0.0
        for i_short, alpha, beta, nm_s, nm_l in fits:
            A = A_next / alpha
            B = B_next - A_next * beta / alpha
            corr[i_short] = (A, B)
            self.progress.emit(2, _("Calibration {nm_s} ↔ {nm_l}: gain {v2:.4f}, offset {v3:.3g}").format(nm_s=nm_s, nm_l=nm_l, v2=1.0/alpha, v3=-beta/alpha))
            A_next, B_next = A, B
        return corr

    def run(self):
        try:
            items   = self.p["items"]          # [(path, exptime), …]
            mode    = self.p["mode"]   # "threshold" | "weighted" | "mertens" | "mle"
            fs      = float(self.p["fs"])
            sat_hi  = self.p["sat_frac"] * fs
            sat_lo  = max(0.0, (self.p["sat_frac"] - self.p["feather"]) * fs)
            bg_sub  = self.p["bg_sub"]
            bg_pct  = self.p["bg_pct"]
            norm    = self.p["normalize"]
            n = len(items)
            if n < 2:
                self.error.emit(_("Add at least two exposures."))
                return

            # Poses en entiers 8/16 bits ? La couronne faible (~1e-3 de la
            # pleine échelle) n'y a que ~65 niveaux → postérisation (terrasses
            # le long des isophotes) impossible à rattraper en aval.
            try:
                bps = {int(fits.getheader(p).get("BITPIX", -32)) for p, __ in items}
                if any(b in (8, 16) for b in bps):
                    self.progress.emit(1,
                        _("⚠ 8/16-bit integer exposures detected. If these are masters, redo their stacking in "
                          "32 bits (stack -32b option) — otherwise the residual posterisation will persist "
                          "despite the 32-bit merge. (16-bit sub-exposures from “convert” are normal: Siril "
                          "writes them that way.)"))
            except Exception:
                pass

            # Calibration croisée anti-bandes (modes radiométriques seulement)
            corr = {i: (1.0, 0.0) for i in range(n)}
            if self.p.get("xcal", True) and mode != "mertens":
                self.progress.emit(2, _("Cross-calibrating the exposures (anti-banding)…"))
                corr = self._cross_calibrate(items, fs, sat_lo, bg_sub, bg_pct)

            if mode == "threshold":
                # Tri par exposition croissante : on part de la plus courte
                # (la moins saturée) et chaque pose plus longue remplace là où
                # elle n'est pas saturée → la plus longue non saturée gagne.
                order = sorted(range(n), key=lambda i: items[i][1])
                p0, e0 = items[order[0]]
                self.progress.emit(int(100*1/(n+1)), _("Base: {name}").format(name=Path(p0).name))
                base, __ = load_fits(p0)
                hdr = self._radiance(base, e0, bg_sub, bg_pct)
                A0, B0 = corr[order[0]]
                hdr = A0 * hdr + B0
                for k, idx in enumerate(order[1:], start=2):
                    if self._abort:
                        return
                    path, exp = items[idx]
                    data, __ = load_fits(path)
                    if data.shape != hdr.shape:
                        self.error.emit(_("Different dimensions: {name}").format(name=Path(path).name))
                        return
                    val = max_chan(data)                       # pré-radiance
                    w   = 1.0 - smoothstep(sat_lo, sat_hi, val)  # 1 si OK, 0 si saturé
                    rad = self._radiance(data, exp, bg_sub, bg_pct)
                    Ai, Bi = corr[idx]
                    rad = Ai * rad + Bi
                    if hdr.ndim == 3:
                        w = w[None, :, :]
                    hdr = w * rad + (1.0 - w) * hdr
                    self.progress.emit(int(100*(k)/(n+1)), f"{k}/{n}  —  {Path(path).name}")

            elif mode == "mertens":
                # Fusion d'expositions (Mertens 2007) : pondération « bonne
                # exposition » × contraste, mélange multi-échelle (pyramides
                # laplaciennes). N'utilise NI les temps de pose NI le seuil de
                # saturation → les hautes lumières ne sont jamais cramées.
                sigma = 0.2
                paths = [it[0] for it in items]
                d0, __ = load_fits(paths[0]); d0 = d0 / fs
                H, W = d0.shape[-2], d0.shape[-1]
                nchan = 1 if d0.ndim == 2 else d0.shape[0]
                # Pyramide quasi complète : plus de niveaux = mélange plus complet
                # = moins de halo sombre au limbe (bord très contrasté).
                nlev = max(3, min(11, int(np.log2(min(H, W)))))
                del d0
                # Passe 1 : cartes de poids + somme
                wmaps = []; wsum = None
                for j, p in enumerate(paths):
                    if self._abort:
                        return
                    data, __ = load_fits(p)
                    if data.shape[-2:] != (H, W):
                        self.error.emit(_("Different dimensions: {name}").format(name=Path(p).name))
                        return
                    data = np.clip(data / fs, 0.0, 1.0)
                    lum = data if data.ndim == 2 else data.mean(axis=0)
                    contrast = np.abs(laplace(lum.astype(np.float32)))
                    wmap = ((contrast + 1e-4) * _well_exposed(data, sigma)
                            + 1e-12).astype(np.float32)
                    wmaps.append(wmap)
                    wsum = wmap if wsum is None else wsum + wmap
                    self.progress.emit(5 + int(35*(j+1)/n), _("weights {v0}/{n}").format(v0=j+1, n=n))
                wsum = np.where(wsum <= 0, 1e-12, wsum)
                # Passe 2 : pyramide laplacienne mélangée
                blend = [[None] * nchan for __ in range(nlev)]
                for j, p in enumerate(paths):
                    if self._abort:
                        return
                    data, __ = load_fits(p); data = np.clip(data / fs, 0.0, 1.0)
                    gw = _gauss_pyr(wmaps[j] / wsum, nlev)
                    chans = to_channels(data)
                    for ci in range(nchan):
                        lp = _lap_pyr(chans[ci].astype(np.float32), nlev)
                        for l in range(nlev):
                            contrib = gw[l] * lp[l]
                            blend[l][ci] = (contrib if blend[l][ci] is None
                                            else blend[l][ci] + contrib)
                    self.progress.emit(40 + int(55*(j+1)/n), _("merging {v0}/{n}").format(v0=j+1, n=n))
                outs = [_collapse([blend[l][ci] for l in range(nlev)])
                        for ci in range(nchan)]
                hdr = np.clip(outs[0] if nchan == 1 else np.stack(outs), 0.0, 1.0)

            elif mode == "zones":
                # Zones non saturées : masque dur ≥ seuil, étendu d'une marge
                # (la saturation contamine son voisinage : bavure, halo,
                # non-linéarité du haut de plage), puis rampe de poids sur la
                # DISTANCE au masque. Le relais entre poses se fait ainsi loin
                # de la saturation, en zone linéaire → pas de marche le long
                # des isophotes. Pondération MLE parmi les poses valides.
                margin = float(self.p.get("zone_margin", 20))
                sfeather = max(float(self.p.get("zone_feather", 20)), 1e-6)
                short_i = min(range(n), key=lambda i: items[i][1])

                # ── Passe 1 : cercle lunaire de CHAQUE pose. La Lune peut
                # dériver entre poses (alignement non fait sur elle, ou
                # résidu) : ses pixels sombres — parfaitement « valides » et
                # sur-pondérés (val≈0 → 1/variance max) — écraseraient la
                # moyenne là où d'autres poses voient une protubérance →
                # taches noires au limbe. Règle : un pixel « Lune » d'une
                # pose ne vote pas ; là où TOUTES les poses voient la Lune
                # (intersection), on fusionne normalement (disque cohérent).
                circles = []
                for k, (path, exp) in enumerate(items, start=1):
                    if self._abort:
                        return
                    d0, __ = load_fits(path)
                    det = detect_moon_disk(max_chan(d0))
                    circles.append(det)
                    del d0
                    self.progress.emit(int(20*k/n),
                        _("Moon {k}/{n}: ").format(k=k, n=n) + (_("r={v0:.0f}px").format(v0=det[2]) if det else
                        _("not detected (exposure kept, median circle applied)")))
                rs_det = [c[2] for c in circles if c]
                circles_prom = list(circles)      # cercles pour les PROTUBÉRANCES
                if rs_det:
                    r_med = float(np.median(rs_det))
                    circles = [c if (c and abs(c[2] - r_med) < 0.2 * r_med) else None
                               for c in circles]
                    # Cercle médian pour les poses non détectées — mais UNIQUEMENT
                    # pour l'extraction des protubérances, qui a juste besoin d'un
                    # centre et dont l'apport est additif (donc sans risque).
                    # PAS pour le masque lunaire : celui-ci arbitre le DÉSACCORD
                    # entre poses ; donner un cercle à une pose qui n'en revendique
                    # pas change qui vote à l'intérieur du disque, et donc le
                    # niveau du disque lui-même.
                    ok = [c for c in circles if c]
                    if ok and len(ok) < len(circles):
                        cx_m = float(np.median([c[0] for c in ok]))
                        cy_m = float(np.median([c[1] for c in ok]))
                        r_m = float(np.median([c[2] for c in ok]))
                        n_fill = sum(1 for c in circles if c is None)
                        circles_prom = [c if c else (cx_m, cy_m, r_m) for c in circles]
                        self.progress.emit(20,
                            _("Moon: median circle ({cx_m:.0f},{cy_m:.0f}) r={r_m:.0f}px applied to {n_fill} "
                              "exposure(s) for the prominences only (lunar mask unchanged).").format(cx_m=cx_m, cy_m=cy_m, r_m=r_m, n_fill=n_fill))
                if not any(circles):
                    self.progress.emit(20, _("⚠ Moon detected on no exposure: lunar mask disabled."))
                H0 = W0 = None
                moon_grid = None
                all_moon = None        # min des masques : toutes les poses d'accord
                limbM = None
                limb_on = bool(self.p.get("limb_mono", False))
                prom_on = bool(self.p.get("prom_overlay", True))
                prom_n = max(1, min(int(self.p.get("prom_n", 3)), n))
                prom_h = max(0.02, float(self.p.get("prom_h", 0.15)))
                order_exp = sorted(range(n), key=lambda i: items[i][1])
                short_set = set(order_exp[:prom_n])   # les N poses les plus courtes
                detail_union = None            # union (max) des protubérances extraites

                num = den = None
                den2d = pot2d = rmax = None    # repli « tout saturé »
                has_allowed = None             # ≥1 pose non masquée à ce pixel
                for k, (path, exp) in enumerate(items, start=1):
                    if self._abort:
                        return
                    data, __ = load_fits(path)
                    if num is not None and data.shape != num.shape:
                        self.error.emit(_("Different dimensions: {name}").format(name=Path(path).name))
                        return
                    val = max_chan(data)                   # pré-radiance (ADU)
                    satm = val >= (self.p["sat_frac"] * fs)
                    if satm.any():
                        dist = distance_transform_edt(~satm)
                        wsp = np.clip((dist - margin) / sfeather,
                                      0.0, 1.0).astype(np.float32)
                    else:
                        wsp = np.ones(val.shape, np.float32)
                    # Masques lunaires : préparés une fois pour toutes les poses.
                    if moon_grid is None:
                        H0, W0 = val.shape
                        # Grille par diffusion (une colonne × une ligne) : les
                        # distances se calculent sans matérialiser deux plans
                        # d'indices — 1,1 Go de pic en moins à 45 Mpx.
                        gy = np.arange(H0, dtype=np.float32)[:, None]
                        gx = np.arange(W0, dtype=np.float32)[None, :]
                        moon_grid = (gy, gx)
                        # Seule l'intersection est conservée ; le masque de
                        # chaque pose est recalculé à son tour (0,1 s) au lieu
                        # de garder un plan par pose en mémoire.
                        all_moon = moon_mask((H0, W0), gy, gx, circles[0])
                        for c in circles[1:]:
                            all_moon = np.minimum(all_moon,
                                                  moon_mask((H0, W0), gy, gx, c))
                        limbM = np.zeros((H0, W0), np.float32)
                        if limb_on and any(c is not None for c in circles):
                            mband = np.zeros((H0, W0), bool)
                            for c in circles:
                                if c is not None:
                                    dd = np.hypot(gx - c[0], gy - c[1])
                                    mband |= np.abs(dd - c[2]) < (margin + 8.0)
                            de = distance_transform_edt(~mband)
                            limbM = np.clip(1.0 - de / 10.0, 0.0, 1.0).astype(np.float32)
                            self.progress.emit(22, _("Single-exposure limb: {v0} px band taken from the shortest exposure.").format(v0=int(mband.sum())))
                    # Masque lunaire CONTINU, fondé sur le DÉSACCORD entre poses :
                    #   • toutes les poses voient la Lune  → toutes votent
                    #     (disque cohérent et sombre, aucune zone sans poids) ;
                    #   • cette pose voit la Lune mais une autre voit la couronne
                    #     → cette pose se tait (c'est elle qui créait les taches) ;
                    #   • cette pose ne voit pas la Lune → elle vote pleinement.
                    m_k = moon_mask((H0, W0), moon_grid[0], moon_grid[1],
                                    circles[k - 1])
                    allow = (1.0 - m_k + m_k * all_moon).astype(np.float32)
                    if limb_on and limbM is not None and (k - 1) != short_i:
                        allow = allow * (1.0 - limbM)
                    a_i, b_i = estimate_noise_model(val, sat_lo)
                    var = a_i + b_i * np.maximum(val, 0.0)
                    w2 = ((float(exp) ** 2) / np.maximum(var, 1e-12)).astype(np.float32)
                    w = w2 * wsp * allow
                    rad = self._radiance(data, exp, bg_sub, bg_pct)
                    Ai, Bi = corr[k - 1]
                    rad = Ai * rad + Bi
                    # Repli là où TOUT est saturé : le maximum des radiances
                    # calibrées. Pour un pixel saturé, valeur/t est une borne
                    # inférieure, et la plus serrée vient de la pose la plus
                    # courte — or au seuil de saturation cette borne ÉGALE la
                    # vraie valeur : le max se raccorde donc en continu au
                    # régime normal (une moyenne pondérée, elle, privilégierait
                    # la pose longue = borne lâche → marche visible).
                    # rmax ne retient que les poses autorisées ici : sinon, dans
                    # le disque lunaire, la lueur résiduelle divisée par une pose
                    # très courte remonte et dessine un anneau gris.
                    pw = w2 * allow
                    den2d = w.copy() if den2d is None else den2d + w
                    pot2d = pw.copy() if pot2d is None else pot2d + pw
                    am = allow > 0.01
                    amb = am if rad.ndim == 2 else am[None, :, :]
                    cand = np.where(amb, rad, -np.inf)
                    rmax = cand if rmax is None else np.maximum(rmax, cand)
                    has_allowed = am.copy() if has_allowed is None else (has_allowed | am)
                    if prom_on and (k - 1) in short_set:
                        c_k = circles_prom[k - 1]   # cercle comblé (voir passe 1)
                        if c_k is None:
                            self.progress.emit(int(100*k/(n+1)),
                                _("⚠ Prominences: lunar circle not detected on {name} — exposure ignored for the union.").format(name=Path(path).name))
                        else:
                            rr = np.hypot(moon_grid[1] - c_k[0], moon_grid[0] - c_k[1])
                            nb_r = int(rr.max()) + 1
                            rri = np.clip(rr.astype(np.int32), 0, nb_r - 1)
                            r_in = c_k[2] - 4.0
                            r_out = c_k[2] * (1.0 + prom_h)   # hauteur physique
                            sig = (np.sqrt(np.maximum(var, 0.0))
                                   / max(float(exp), 1e-9)).astype(np.float32)
                            det = _prominence_detail(rad, rr, rri, nb_r,
                                                     r_in, r_out, sig, 3.0)
                            detail_union = det if detail_union is None \
                                else np.maximum(detail_union, det)
                    if (k - 1) == short_i:
                        w = np.maximum(w, 1e-12)   # plancher où tout sature
                    if data.ndim == 3:
                        w = w[None, :, :]
                    contrib_n = w * rad
                    if num is None:
                        num = contrib_n
                        den = np.broadcast_to(w, rad.shape).astype(np.float32).copy()
                    else:
                        num += contrib_n
                        den += w
                    pc_sat = 100.0 * float(satm.mean())
                    self.progress.emit(int(100*k/(n+1)),
                                       _("{k}/{n}  —  {name}  [saturated area {pc_sat:.1f} % + margin {margin:.0f}px]").format(k=k, n=n, name=Path(path).name, pc_sat=pc_sat, margin=margin))
                den = np.where(den <= 0, 1e-12, den)
                hdr = num / den
                # Comblement là où la saturation a tout retiré (et seulement
                # là où une pose voyait autre chose que la Lune, sinon anneau
                # gris autour du disque).
                ok2d = has_allowed if has_allowed is not None \
                    else np.ones(hdr.shape[-2:], bool)
                rmax = np.where(np.isfinite(rmax), rmax, 0.0)
                rho = den2d / np.maximum(pot2d, 1e-12)
                fb = np.clip(1.0 - rho / 0.05, 0.0, 1.0) * ok2d
                if fb.max() > 0:
                    n_px = int((fb > 0.5).sum())
                    if hdr.ndim == 3:
                        fb = fb[None, :, :]
                    hdr = (1.0 - fb) * hdr + fb * np.maximum(rmax, 0.0)
                    self.progress.emit(int(100*n/(n+1)),
                        _("Saturated everywhere: {n_px} px on the lower bound (shortest exposure).").format(n_px=n_px))
                # ── Superposition des protubérances SANS halo (proposition
                # utilisateur) : de chaque pose courte on n'extrait QUE les
                # excès localisés au-dessus de sa ligne de base azimutale (=
                # ses protubérances ; le halo/anneau EST la ligne de base,
                # donc retiré), puis UNION (max) des N époques — toutes les
                # protubérances apparaissent, aucune n'est érodée par un vote,
                # et les halos d'époques différentes ne se mélangent jamais.
                if prom_on and detail_union is not None:
                    du_lum = detail_union if detail_union.ndim == 2 \
                        else detail_union.mean(axis=0)
                    n_boost = int((du_lum > 0).sum())
                    if n_boost:
                        hdr = hdr + detail_union
                        self.progress.emit(int(100*n/(n+1)),
                            _("Prominences: union of {prom_n} short exposure(s), {n_boost} px added (no halo).").format(prom_n=prom_n, n_boost=n_boost))

            elif mode == "mle":
                # Variance minimale (Granados 2010) : poids pixel = 1/Var(radiance)
                # = t² / (a + b·I). Le modèle (a, b) est mesuré sur chaque pose.
                # Optimal continûment : w∝t² en zone faible (bruit de lecture),
                # w∝t en zone brillante (bruit de photons). Sans réglage.
                short_i = min(range(n), key=lambda i: items[i][1])
                num = den = None
                for k, (path, exp) in enumerate(items, start=1):
                    if self._abort:
                        return
                    data, __ = load_fits(path)
                    if num is not None and data.shape != num.shape:
                        self.error.emit(_("Different dimensions: {name}").format(name=Path(path).name))
                        return
                    val = max_chan(data)                       # pré-radiance (ADU)
                    a_i, b_i = estimate_noise_model(val, sat_lo)
                    var = a_i + b_i * np.maximum(val, 0.0)
                    # Poids en CLOCHE (triangle de Debevec) au lieu du seuil :
                    # chaque pixel est un mélange de plusieurs poses sur TOUTE
                    # la dynamique → les désaccords résiduels entre poses se
                    # fondent en dégradés au lieu de faire des marches
                    # localisées (anti-paliers), et la pose la plus adaptée
                    # domine naturellement (bruit réduit en zone faible).
                    hat = (np.maximum(val, 0.0)
                           * np.maximum(1.0 - val / max(sat_hi, 1e-9), 0.0))
                    w = ((float(exp) ** 2) / np.maximum(var, 1e-12)) * hat
                    if (k - 1) == short_i:
                        w = np.maximum(w, 1e-12)   # anti-trou où tout sature
                    rad = self._radiance(data, exp, bg_sub, bg_pct)
                    Ai, Bi = corr[k - 1]
                    rad = Ai * rad + Bi
                    if data.ndim == 3:
                        w = w[None, :, :]
                    contrib_n = w * rad
                    if num is None:
                        num = contrib_n
                        den = np.broadcast_to(w, rad.shape).astype(np.float32).copy()
                    else:
                        num += contrib_n
                        den += w
                    self.progress.emit(int(100*k/(n+1)),
                                       _("{k}/{n}  —  {name}  [σ² = {a_i:.3g} + {b_i:.3g}·I]").format(k=k, n=n, name=Path(path).name, a_i=a_i, b_i=b_i))
                den = np.where(den <= 0, 1e-12, den)
                hdr = num / den

            else:  # weighted — moyenne pondérée par l'exposition, hors saturation
                # La pose la plus courte reçoit un poids plancher : là où TOUTES
                # les poses saturent, le résultat retombe sur elle (pas de trou noir).
                short_i = min(range(n), key=lambda i: items[i][1])
                num = den = None
                for k, (path, exp) in enumerate(items, start=1):
                    if self._abort:
                        return
                    data, __ = load_fits(path)
                    if num is not None and data.shape != num.shape:
                        self.error.emit(_("Different dimensions: {name}").format(name=Path(path).name))
                        return
                    val = max_chan(data)
                    w   = float(exp) * (1.0 - smoothstep(sat_lo, sat_hi, val))
                    if (k - 1) == short_i:
                        w = np.maximum(w, 1e-6)
                    rad = self._radiance(data, exp, bg_sub, bg_pct)
                    Ai, Bi = corr[k - 1]
                    rad = Ai * rad + Bi
                    if data.ndim == 3:
                        w = w[None, :, :]
                    contrib_n = w * rad
                    if num is None:
                        num = contrib_n
                        den = np.broadcast_to(w, rad.shape).astype(np.float32).copy()
                    else:
                        num += contrib_n
                        den += w
                    self.progress.emit(int(100*k/(n+1)), f"{k}/{n}  —  {Path(path).name}")
                den = np.where(den <= 0, 1e-12, den)
                hdr = num / den

            # Normalisation de sortie — par un haut percentile (robuste aux
            # pixels chauds / pixels saturés jusque dans la pose la plus courte,
            # qui sinon, via le max brut, assombriraient toute l'image).
            # (Sauté pour Mertens, dont la sortie est déjà équilibrée dans [0,1].)
            #
            # v1.1 : au-dessus du COUDE, compression douce (tanh) au lieu de
            # l'écrêtage dur. La couronne interne dépasse largement 0,01 % des
            # pixels : l'ancien clip la coupait net (cœur cramé) alors que le
            # modelé existait. knee=1.0 → écrêtage (ancien comportement).
            # ── Poses toutes à la MÊME vitesse ────────────────────────────────
            # Le résultat n'est alors pas un « HDR » mais une simple combinaison.
            # On le remet à l'échelle ADU d'origine (× t) et on NE normalise PAS :
            # le master reste ainsi proportionnel à t × luminance, seule condition
            # pour que la fusion finale des masters soit juste. EXPTIME est écrit
            # dans l'en-tête → plus aucune saisie manuelle ensuite.
            exps = [float(e) for __, e in items if e and e > 0]
            uniform_t = None
            if len(exps) == len(items) and exps:
                if max(exps) <= 1.005 * min(exps):
                    uniform_t = float(np.median(exps))
            out_exptime = None
            if uniform_t is not None and mode != "mertens":
                hdr = hdr * uniform_t                    # retour à l'échelle ADU
                mx = float(np.max(hdr))
                s = mx if mx > 1.0 else 1.0              # tenir dans [0,1]
                if s > 1.0:
                    hdr = hdr / s
                out_exptime = uniform_t / s              # EXPTIME effectif
                hdr = np.maximum(hdr, 0.0).astype(np.float32)
                self.progress.emit(99,
                    _("All exposures at {uniform_t:g} s: radiometric scale preserved, "
                      "EXPTIME={out_exptime:.6g} s written to the header.").format(uniform_t=uniform_t, out_exptime=out_exptime))
                if abs(uniform_t - 1.0) < 1e-9:
                    self.progress.emit(99,
                        _("⚠ The exposure time is 1 — if it comes from “Estimate exposures” it is a RELATIVE "
                          "value, unusable for the final merge. Enter the true shutter speed."))
            elif norm and mode != "mertens":
                m = float(np.percentile(hdr, 99.99))
                if m <= 0:
                    m = float(np.max(hdr))
                if m > 0:
                    v = hdr / m
                    k = float(self.p.get("knee", 0.85))
                    if k >= 0.999:
                        hdr = np.clip(v, 0.0, 1.0)
                    else:
                        hdr = np.where(
                            v <= k, v,
                            k + (1.0 - k) * np.tanh((v - k) / (1.0 - k)))
                    hdr = np.maximum(hdr, 0.0).astype(np.float32)
            self.progress.emit(100, _("Merge finished."))
            self.done.emit(hdr.astype(np.float32), out_exptime)
        except Exception as e:
            self.error.emit(str(e))


# ── Zoom view ────────────────────────────────────────────────────────────────
class ZoomView(QGraphicsView):
    def __init__(self, scene, parent=None):
        super().__init__(scene, parent)
        self.setTransformationAnchor(QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.setResizeAnchor(QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.setDragMode(QGraphicsView.DragMode.ScrollHandDrag)
        self.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform)

    def wheelEvent(self, event):
        f = 1.15 if event.angleDelta().y() > 0 else 1 / 1.15
        self.scale(f, f)


# ── Main window ────────────────────────────────────────────────────────────────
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


class FusionHDRWindow(QMainWindow):

    def __init__(self, siril):
        super().__init__()
        self.siril = siril
        self.setWindowTitle(_("EclipseHDR 3 · FusionHDR — unsaturated zones — v{VERSION}").format(VERSION=VERSION))
        self.setMinimumSize(1000, 660)
        self.setStyleSheet(DARK_SS)

        # items : liste de dict {path, exptime, datamax, shape}
        self._items: list[dict] = []
        self._result: Optional[np.ndarray] = None
        self._result_exptime: Optional[float] = None
        self._worker: Optional[HDRWorker] = None
        self._pixitem = None
        # Dossier par défaut = dossier de travail de Siril, mémorisé/modifiable.
        self._last_dir = os.getcwd()

        self._build_ui()
        self._on_mode_changed(self.cmb_mode.currentIndex())
        # Comme EclipseHDR-2-Align : la séquence ouverte dans Siril est l'entrée par
        # défaut. Différé pour que la fenêtre s'affiche avant la lecture.
        QTimer.singleShot(150, lambda: self._load_current_sequence(announce=False,
                                                                   auto=True))

    # =========================================================================
    def _build_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        h = QHBoxLayout(central)
        h.setContentsMargins(6, 6, 6, 6)
        h.setSpacing(8)

        # ── Panneau gauche ───────────────────────────────────────────────────
        # Les réglages défilent ; les boutons d'action restent hors de la zone
        # défilante, donc toujours atteignables même sur un petit écran (le
        # panneau complet demandait 869 px de haut, sans défilement).
        left = QWidget(); left.setFixedWidth(330)
        ov = QVBoxLayout(left); ov.setContentsMargins(0, 0, 0, 0); ov.setSpacing(6)
        scroll = QScrollArea(); scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        inner = QWidget()
        lv = QVBoxLayout(inner); lv.setContentsMargins(0, 0, 6, 0); lv.setSpacing(6)

        grp = QGroupBox(_("Exposures (already aligned, linear)"))
        gv = QVBoxLayout(grp)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels([_("File"), _("Exp (s)"), _("Max")])
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(2, QHeaderView.ResizeMode.ResizeToContents)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.itemChanged.connect(self._on_item_edited)
        gv.addWidget(self.table)
        b_cur = QPushButton(_("⟳ Current Siril sequence"))
        b_cur.setToolTip(_("Loads the images of the sequence currently open in Siril (done automatically at "
                           "launch)."))
        b_cur.clicked.connect(lambda: self._load_current_sequence(announce=True))
        gv.addWidget(b_cur)
        add_row = QHBoxLayout()
        add_row.addWidget(QLabel(_("Add:")))
        for txt, fn in (("FITS", self._add_files), (_("Sequence"), self._add_sequence),
                        (_("Folder"), self._add_folder)):
            b = QPushButton(txt); b.clicked.connect(fn); add_row.addWidget(b)
        add_row.addStretch()
        gv.addLayout(add_row)
        rm_row = QHBoxLayout()
        rm_row.addWidget(QLabel(_("Remove:")))
        for txt, fn in ((_("Selection"), self._remove_sel), (_("All"), self._clear)):
            b = QPushButton(txt); b.clicked.connect(fn); rm_row.addWidget(b)
        rm_row.addStretch()
        gv.addLayout(rm_row)
        b_est = QPushButton(_("Estimate exposures (overlap)"))
        b_est.setToolTip(_("Computes relative exposure ratios from the common\n"
                           "unsaturated pixels — useful if the exposure times are\n"
                           "unknown or identical."))
        b_est.clicked.connect(self._estimate_exposures)
        gv.addWidget(b_est)
        lv.addWidget(grp)

        grp2 = QGroupBox(_("Merge"))
        g2 = QGridLayout(grp2)
        g2.addWidget(QLabel(_("Mode:")), 0, 0)
        self.cmb_mode = QComboBox()
        self.cmb_mode.addItems([_("Threshold replacement"), _("Weighted blend (SNR)"),
                                _("Exposure fusion (Mertens)"),
                                _("Minimum variance (MLE)"),
                                _("Unsaturated zones (spatial)")])
        self.cmb_mode.setCurrentIndex(4)          # v1.2 : zones par défaut
        self.cmb_mode.currentIndexChanged.connect(self._on_mode_changed)
        self.cmb_mode.setToolTip(
            _("Unsaturated zones: hard saturation mask per exposure, extended\n"
              "by a margin (saturation contaminates its neighbourhood), SPATIAL\n"
              "fade over the distance to the mask → hand-over between exposures\n"
              "within the fully linear zone, no step along the isophotes. MLE\n"
              "weighting among the valid exposures."))
        g2.addWidget(self.cmb_mode, 0, 1)
        g2.addWidget(QLabel(_("Full scale:")), 1, 0)
        self.cmb_fs = QComboBox()
        self.cmb_fs.addItems([_("Auto (max of exposures)"), _("1.0 (normalised)"), _("65535 (16 bits)")])
        g2.addWidget(self.cmb_fs, 1, 1)
        g2.addWidget(QLabel(_("Saturation threshold:")), 2, 0)
        self.spn_sat = QDoubleSpinBox()
        self.spn_sat.setRange(0.50, 1.0); self.spn_sat.setSingleStep(0.01)
        self.spn_sat.setDecimals(2); self.spn_sat.setValue(0.85)
        g2.addWidget(self.spn_sat, 2, 1)
        g2.addWidget(QLabel(_("Transition (× scale):")), 3, 0)
        self.spn_feather = QDoubleSpinBox()
        self.spn_feather.setRange(0.0, 0.5); self.spn_feather.setSingleStep(0.02)
        self.spn_feather.setDecimals(2); self.spn_feather.setValue(0.20)
        g2.addWidget(self.spn_feather, 3, 1)
        self.grp_zone = QGroupBox(_("Unsaturated zones"))
        gz = QGridLayout(self.grp_zone)
        gz.addWidget(QLabel(_("Saturated-zone margin (px):")), 0, 0)
        self.spn_margin = QSpinBox()
        self.spn_margin.setRange(0, 500); self.spn_margin.setValue(20)
        self.spn_margin.setToolTip(_("Zones mode: extended exclusion of N px around each saturated zone (smear, halo, "
                                     "non-linearity)."))
        gz.addWidget(self.spn_margin, 0, 1)
        gz.addWidget(QLabel(_("Spatial fade (px):")), 1, 0)
        self.spn_sfeather = QSpinBox()
        self.spn_sfeather.setRange(1, 500); self.spn_sfeather.setValue(20)
        self.spn_sfeather.setToolTip(_("Zones mode: weight ramp over the distance to the mask (0 at the edge of the margin "
                                       "→ 1 at N px)."))
        gz.addWidget(self.spn_sfeather, 1, 1)
        self.chk_prom = QCheckBox(_("Prominences: halo-free overlay"))
        self.chk_prom.setChecked(True)
        self.chk_prom.setToolTip(
            _("Zones mode: from each short exposure, only the localised excesses\n"
              "above the azimuthal baseline (= the prominences,\n"
              "without the halo) are extracted, then the N epochs are combined by\n"
              "UNION (max): all prominences appear, no halo mixing,\n"
              "no more holes or half-holes."))
        gz.addWidget(self.chk_prom, 2, 0, 1, 2)
        gz.addWidget(QLabel(_("   …union of N short ones:")), 3, 0)
        self.spn_promn = QSpinBox()
        self.spn_promn.setRange(1, 5); self.spn_promn.setValue(3)
        self.spn_promn.setToolTip(
            _("Number of short exposures whose prominences are overlaid.\n"
              "3 = covers several epochs (prominences on both limbs).\n"
              "The union (max) erodes nothing, unlike a median."))
        gz.addWidget(self.spn_promn, 3, 1)
        gz.addWidget(QLabel(_("   …height (× Moon radius):")), 4, 0)
        self.spn_promh = QDoubleSpinBox()
        self.spn_promh.setRange(0.02, 1.00); self.spn_promh.setSingleStep(0.05)
        self.spn_promh.setDecimals(2); self.spn_promh.setValue(0.15)
        self.spn_promh.setToolTip(
            _("Height of the band above the limb where prominences are\n"
              "searched for, as a fraction of the lunar radius. 0.15 comfortably covers\n"
              "real prominences.\n"
              "WARNING: beyond ~0.3 the band picks up the corona streamers\n"
              "(also azimuthal excesses) and boosts the whole inner corona\n"
              "instead of the prominences alone."))
        gz.addWidget(self.spn_promh, 4, 1)
        self.chk_limb = QCheckBox(_("Single-exposure limb (rarely useful)"))
        self.chk_limb.setChecked(False)
        self.chk_limb.setToolTip(
            _("Zones mode: the limb band is taken from the SHORTEST EXPOSURE\n"
              "only. It is a zone with a different rule: its boundary can\n"
              "show up as a circle. The continuous lunar mask makes this option\n"
              "unnecessary in most cases — enable it only as a last resort."))
        gz.addWidget(self.chk_limb, 5, 0, 1, 2)
        g2.addWidget(QLabel(_("Highlight knee:")), 4, 0)
        self.spn_knee = QDoubleSpinBox()
        self.spn_knee.setRange(0.50, 1.0); self.spn_knee.setSingleStep(0.05)
        self.spn_knee.setDecimals(2); self.spn_knee.setValue(0.85)
        self.spn_knee.setToolTip(
            _("Output: purely linear below the knee, soft compression\n"
              "above (never clipped) → the core keeps its modelling.\n"
              "Lower = core more protected. 1.00 = hard clipping (old\n"
              "behaviour). No effect in Mertens mode."))
        g2.addWidget(self.spn_knee, 4, 1)
        lv.addWidget(grp2)
        # les deux sous-réglages n'ont de sens que si la superposition est active
        self.chk_prom.toggled.connect(
            lambda on: (self.spn_promn.setEnabled(on), self.spn_promh.setEnabled(on)))
        lv.addWidget(self.grp_zone)

        grp3 = QGroupBox(_("Options"))
        g3 = QGridLayout(grp3)
        self.chk_bg = QCheckBox(_("Subtract the background (deep sky)"))
        g3.addWidget(self.chk_bg, 0, 0, 1, 2)
        g3.addWidget(QLabel(_("Background percentile:")), 1, 0)
        self.spn_bg = QDoubleSpinBox()
        self.spn_bg.setRange(0.0, 50.0); self.spn_bg.setValue(5.0); self.spn_bg.setDecimals(1)
        self.spn_bg.setEnabled(False)
        self.chk_bg.toggled.connect(self.spn_bg.setEnabled)
        g3.addWidget(self.spn_bg, 1, 1)
        self.chk_norm = QCheckBox(_("Normalise the output to [0,1]"))
        self.chk_norm.setChecked(True)
        g3.addWidget(self.chk_norm, 2, 0, 1, 2)
        self.chk_xcal = QCheckBox(_("Cross-calibrate the exposures (anti-banding)"))
        self.chk_xcal.setChecked(True)
        self.chk_xcal.setToolTip(
            _("Fits the gain + offset of each exposure to the next longer one\n"
              "(robust regression on their common valid pixels). Removes\n"
              "the concentric steps at the transitions between exposures (rounded\n"
              "EXIF, non-linearity near saturation, varying sky).\n"
              "No effect in Mertens mode."))
        g3.addWidget(self.chk_xcal, 3, 0, 1, 2)
        lv.addWidget(grp3)

        lv.addStretch()
        scroll.setWidget(inner)
        ov.addWidget(scroll, 1)
        self.btn_merge = QPushButton(_("▶  Merge"))
        self.btn_merge.setObjectName("BtnGo")
        self.btn_merge.clicked.connect(self._merge)
        ov.addWidget(self.btn_merge)
        self.btn_abort = QPushButton(_("⏹  Stop")); self.btn_abort.setEnabled(False)
        self.btn_abort.clicked.connect(self._abort)
        ov.addWidget(self.btn_abort)
        self.btn_save = QPushButton(_("Save + load in Siril"))
        self.btn_save.setEnabled(False)
        self.btn_save.clicked.connect(self._save_load)
        ov.addWidget(self.btn_save)
        h.addWidget(left)

        # ── Panneau droit ────────────────────────────────────────────────────
        right = QWidget()
        rv = QVBoxLayout(right); rv.setContentsMargins(0, 0, 0, 0); rv.setSpacing(4)
        grp_p = QGroupBox(_("HDR preview (autostretch)"))
        pv = QVBoxLayout(grp_p)
        self._scene = QGraphicsScene()
        self._view = ZoomView(self._scene)
        pv.addWidget(self._view)
        rv.addWidget(grp_p, stretch=3)
        self.prog = QProgressBar()
        rv.addWidget(self.prog)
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

        # Sans hauteur minimale, la table se réduisait à son minimum (0,4 ligne :
        # l'en-tête et un liseré), quel que soit le nombre de poses chargées.
        # Mesuré APRÈS rattachement à la fenêtre : tant que la table n'a pas de
        # parent, elle n'hérite pas de la feuille de style et son en-tête se
        # déclare 19 px au lieu de 25 — la table sortait alors trop courte.
        self.table.setMinimumHeight(table_height_for(self.table, 5))
        self.table.setMaximumHeight(table_height_for(self.table, 12))

        self.statusBar().showMessage(_("Add the (already aligned) exposures to merge."))

    @staticmethod
    def _set_primary(button, on):
        """Met (ou retire) le vert d'action principale sur un bouton.

        L'action qui compte se déplace : tant que rien n'est fusionné, c'est
        « Fusionner » ; une fois le résultat affiché, c'est « Enregistrer »,
        sans quoi un HDR calculé peut se perdre en fermant la fenêtre.

        Qt ne réévalue pas la feuille de style quand le nom d'objet change :
        il faut dépolir puis repolir, comme pour les libellés de séquence de
        EclipseHDR-2-Align.
        """
        button.setObjectName("BtnGo" if on else "")
        button.style().unpolish(button)
        button.style().polish(button)

    def _on_mode_changed(self, idx):
        """N'affiche que les réglages qui agissent dans le mode choisi.

        Le groupe « Zones non saturées » n'existe que pour ce mode. Mertens,
        lui, ignore temps de pose, seuil, coude, fond et calibration : ces
        réglages y sont grisés plutôt que laissés actifs sans effet."""
        is_mertens = idx == 2
        self.grp_zone.setVisible(idx == 4)
        for w in (self.spn_sat, self.spn_feather, self.spn_knee,
                  self.chk_bg, self.chk_norm, self.chk_xcal):
            w.setEnabled(not is_mertens)
        self.spn_bg.setEnabled(not is_mertens and self.chk_bg.isChecked())

    # =========================================================================
    #  Gestion des poses
    # =========================================================================
    def _load_current_sequence(self, announce=True, auto=False):
        """Remplace la liste par les images de la séquence ouverte dans Siril."""
        try:
            seq = self.siril.get_seq()
        except Exception:
            seq = None
        name = getattr(seq, "seqname", None) if seq is not None else None
        if not name:
            if announce:
                self._log(_("No current Siril sequence — use “Add”."))
            return False
        try:
            files = sorted((str(p) for p in Path(os.getcwd()).iterdir()
                            if p.is_file() and p.suffix.lower() in FITS_EXT
                            and p.stem.startswith(name)), key=natural_key)
        except OSError:
            files = []
        if not files:
            if announce:
                self._log(_("No FITS “{name}*” in Siril's folder (single-file FITSEQ/SER sequence?).").format(name=name))
            return False
        if auto and len(files) > AUTOLOAD_MAX:
            self._log(_("Siril sequence “{name}”: {v1} images — not loaded automatically (more than "
                        "{AUTOLOAD_MAX}). “⟳ Current Siril sequence” to load it anyway.").format(name=name, v1=len(files), AUTOLOAD_MAX=AUTOLOAD_MAX))
            return False
        self._items.clear()
        self._log(_("Siril sequence “{name}”: {v1} image(s).").format(name=name, v1=len(files)))
        self._add_paths(files)
        return True

    def _add_paths(self, paths):
        added = 0
        stacked = []
        for k, p in enumerate(paths, start=1):
            # chaque pose est lue en entier (pour son maximum) : on garde
            # l'interface vivante pendant ce temps
            self.statusBar().showMessage(_("Reading {k}/{v1} — {name}").format(k=k, v1=len(paths), name=Path(p).name))
            QApplication.processEvents()
            try:
                data, hdr = load_fits(p)
                exp = get_exptime(hdr) or 0.0
                n_st, lt = stack_info(hdr)
                if n_st > 1:
                    stacked.append((Path(p).name, exp, n_st, lt))
                self._items.append({
                    "path": p, "exptime": exp,
                    "datamax": float(np.max(data)), "shape": data.shape,
                })
                added += 1
            except Exception as e:
                self._log(f"✗ {Path(p).name} : {e}")
        if added:
            self._items.sort(key=lambda d: (d["exptime"], d["path"]))
            self._refresh_table()
            self._log(_("+ {added} exposure(s) added ({v1} in total).").format(added=added, v1=len(self._items)))
        if stacked:
            self._log(_("ℹ {v0} stacked master(s) detected:").format(v0=len(stacked)))
            for nm, exp, n_st, lt in stacked:
                lts = f", LIVETIME={lt:g}" if lt else ""
                self._log(_("   {nm}: EXPTIME={exp:g}, {n_st} stacked images{lts}").format(nm=nm, exp=exp, n_st=n_st, lts=lts))
            # Siril additionne les temps de pose (cf. -nosum) alors que med/rej
            # produit une MOYENNE : le temps à utiliser ici est la pose UNITAIRE.
            susp = [s for s in stacked if s[3] and abs(s[1] - s[3]) < 1e-9 and s[2] > 1]
            if susp:
                self._log(_("⚠ EXPTIME = LIVETIME on these masters: it is the CUMULATIVE exposure time. A "
                            "med/rej stack gives an AVERAGE — enter the UNIT exposure (EXPTIME ÷ number of "
                            "images), otherwise the masters will be offset from one another and the bands will "
                            "come back."))

    def _add_files(self):
        files, __ = QFileDialog.getOpenFileNames(
            self, _("Add exposures"), self._last_dir,
            _("FITS (*.fit *.fits *.fts *.FIT *.FITS *.FTS)"))
        if files:
            self._last_dir = str(Path(files[0]).parent)
            self._add_paths(files)

    def _add_folder(self):
        d = QFileDialog.getExistingDirectory(self, _("Exposures folder"), self._last_dir)
        if not d:
            return
        self._last_dir = d
        files = [str(f) for f in Path(d).iterdir()
                 if f.is_file() and f.suffix.lower() in FITS_EXT]
        if files:
            self._add_paths(sorted(files))
        else:
            self._log(_("No FITS in this folder."))

    def _add_sequence(self):
        """Charge toutes les images d'une séquence Siril (.seq) : lit le nom de
        base puis ajoute les FITS individuels correspondants (ex. aligned_.seq)."""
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
        files = sorted(str(p) for p in Path(f).parent.iterdir()
                       if p.is_file() and p.suffix.lower() in FITS_EXT
                       and p.stem.startswith(seqname))
        if files:
            self._add_paths(files)
        else:
            self._log(_("No FITS “{seqname}*” (single-file FITSEQ/SER sequence?).").format(seqname=seqname))

    def _remove_sel(self):
        rows = sorted({i.row() for i in self.table.selectedIndexes()}, reverse=True)
        for r in rows:
            if 0 <= r < len(self._items):
                del self._items[r]
        self._refresh_table()

    def _clear(self):
        self._items.clear()
        self._refresh_table()

    def _refresh_table(self):
        self.table.blockSignals(True)
        self.table.setRowCount(len(self._items))
        for i, it in enumerate(self._items):
            name = QTableWidgetItem(Path(it["path"]).name)
            name.setFlags(name.flags() & ~Qt.ItemFlag.ItemIsEditable)
            name.setToolTip(it["path"])
            exp = QTableWidgetItem(f"{it['exptime']:.4g}" if it["exptime"] else "")
            exp.setFlags(exp.flags() | Qt.ItemFlag.ItemIsEditable)
            mx = QTableWidgetItem(f"{it['datamax']:.4g}")
            mx.setFlags(mx.flags() & ~Qt.ItemFlag.ItemIsEditable)
            self.table.setItem(i, 0, name)
            self.table.setItem(i, 1, exp)
            self.table.setItem(i, 2, mx)
        self.table.blockSignals(False)

    def _on_item_edited(self, item):
        if item.column() != 1:
            return
        r = item.row()
        if not (0 <= r < len(self._items)):
            return
        raw = item.text()
        val = parse_exposure(raw)
        if val is None or val <= 0:
            # Ne JAMAIS revenir en arrière en silence : une saisie refusée sans
            # message laisse croire que la valeur est prise en compte, et toute
            # la fusion part alors sur de faux temps de pose.
            old = self._items[r]["exptime"]
            self.table.blockSignals(True)
            item.setText(f"{old:.6g}" if old else "")
            self.table.blockSignals(False)
            self._log(_("⚠ “{raw}” is not a valid exposure time — value unchanged ({old:.6g} s). Accepted "
                        "formats: 0.004 · 0,004 · 1/250 · 2s").format(raw=raw, old=old))
            return
        self._items[r]["exptime"] = val
        self.table.blockSignals(True)
        item.setText(f"{val:.6g}")
        self.table.blockSignals(False)
        self._log(_("Exposure {name}: {val:.6g} s").format(name=Path(self._items[r]['path']).name, val=val))

    # =========================================================================
    #  Estimation des expositions par recouvrement
    # =========================================================================
    def _estimate_exposures(self):
        if len(self._items) < 2:
            self._log(_("Add at least two exposures."))
            return
        try:
            fs = self._full_scale()
            sat = self.spn_sat.value() * fs
            # Référence = pose médiane (par datamax) ; échelle ref = 1
            order = sorted(range(len(self._items)), key=lambda i: self._items[i]["datamax"])
            ref_idx = order[len(order) // 2]
            ref, __ = load_fits(self._items[ref_idx]["path"])
            ref_l = max_chan(ref)
            st = max(1, ref_l.size // 300_000)
            ref_s = ref_l.flatten()[::st]
            for i, it in enumerate(self._items):
                if i == ref_idx:
                    it["exptime"] = 1.0
                    continue
                data, __ = load_fits(it["path"])
                cur_s = max_chan(data).flatten()[::st]
                m = (ref_s > 0.02 * fs) & (ref_s < sat) & (cur_s < sat)
                if m.sum() < 50:
                    it["exptime"] = it["exptime"] or 1.0
                    continue
                k = float(np.sum(cur_s[m] * ref_s[m]) / np.sum(ref_s[m] ** 2))
                it["exptime"] = max(k, 1e-6)   # cur ≈ k·ref  →  expo relative = k
            self._items.sort(key=lambda d: (d["exptime"], d["path"]))
            self._refresh_table()
            self._log(_("✓ Exposures estimated (relative, ref. = 1)."))
        except Exception as e:
            self._log(_("✗ Estimation: {e}").format(e=e))

    # =========================================================================
    #  Fusion
    # =========================================================================
    def _full_scale(self) -> float:
        idx = self.cmb_fs.currentIndex()
        if idx == 1:
            return 1.0
        if idx == 2:
            return 65535.0
        return max((it["datamax"] for it in self._items), default=1.0) or 1.0

    def _merge(self):
        if len(self._items) < 2:
            self._log(_("Add at least two exposures."))
            return
        is_mertens = self.cmb_mode.currentIndex() == 2
        # Mertens est basé sur le contenu (bonne exposition) → pas besoin des
        # temps de pose ; les modes radiométriques, eux, en ont besoin.
        if not is_mertens and any(it["exptime"] <= 0 for it in self._items):
            self._log(_("⚠ Missing exposures — enter the exposure times or click “Estimate exposures” (not "
                        "needed in Mertens mode)."))
            return
        shapes = {it["shape"] for it in self._items}
        if len(shapes) > 1:
            self._log(_("⚠ Heterogeneous dimensions: {shapes}. The exposures must be registered to the same "
                        "framing.").format(shapes=shapes))
            return
        params = {
            "items":    [(it["path"], it["exptime"]) for it in self._items],
            "mode":     ("threshold", "weighted", "mertens",
                         "mle", "zones")[self.cmb_mode.currentIndex()],
            "zone_margin":  self.spn_margin.value(),
            "zone_feather": self.spn_sfeather.value(),
            "limb_mono":    self.chk_limb.isChecked(),
            "prom_overlay": self.chk_prom.isChecked(),
            "prom_n":       self.spn_promn.value(),
            "prom_h":       self.spn_promh.value(),
            "fs":       self._full_scale(),
            "sat_frac": self.spn_sat.value(),
            "feather":  self.spn_feather.value(),
            "bg_sub":   self.chk_bg.isChecked(),
            "bg_pct":   self.spn_bg.value(),
            "normalize": self.chk_norm.isChecked(),
            "knee":     self.spn_knee.value(),
            "xcal":     self.chk_xcal.isChecked(),
        }
        self.btn_merge.setEnabled(False)
        self.btn_save.setEnabled(False)
        self._set_primary(self.btn_merge, True)
        self._set_primary(self.btn_save, False)
        self.btn_abort.setEnabled(True)
        self.prog.setValue(0)
        self._log(_("━━ Merge ({v0}, scale {fs:.4g}) on {v2} exposures").format(v0=self.cmb_mode.currentText(), fs=params['fs'], v2=len(self._items)))
        self._worker = HDRWorker(params)
        self._worker.progress.connect(lambda p, m: (self.prog.setValue(p), self._log(m)))
        self._worker.done.connect(self._on_done)
        self._worker.error.connect(lambda e: self._log(f"✗ {e}"))
        # `finished` part dans tous les cas (fin, erreur, arrêt) : c'est lui
        # qui rend la main, sinon un arrêt laisserait « Fusionner » grisé.
        self._worker.finished.connect(self._on_worker_finished)
        self._worker.start()

    def _abort(self):
        if self._worker and self._worker.isRunning():
            self._worker.abort()
            self.btn_abort.setEnabled(False)
            self._log(_("⏹ Stop requested — finishing the current exposure…"))

    def _on_worker_finished(self):
        self.btn_merge.setEnabled(True)
        self.btn_abort.setEnabled(False)
        if self._worker is not None and getattr(self._worker, "_abort", False):
            self._log(_("⏹ Merge interrupted."))

    def _on_done(self, result, out_exptime=None):
        self._result = result
        self._result_exptime = out_exptime
        self.btn_save.setEnabled(True)
        self._set_primary(self.btn_merge, False)
        self._set_primary(self.btn_save, True)
        disp = autostretch_display(result)
        pm = to_pixmap(disp)
        if self._pixitem is None:
            self._pixitem = self._scene.addPixmap(pm)
        else:
            self._pixitem.setPixmap(pm)
        self._scene.setSceneRect(0, 0, pm.width(), pm.height())
        QTimer.singleShot(50, lambda: self._view.fitInView(
            self._scene.sceneRect(), Qt.AspectRatioMode.KeepAspectRatio))
        kind = _("colour") if result.ndim == 3 else "monochrome"
        self._log(_("✓ HDR {v0}×{v1} px ({kind}). Ready to save.").format(v0=pm.width(), v1=pm.height(), kind=kind))
        self.statusBar().showMessage(_("Merge finished."))

    def _save_load(self):
        if self._result is None:
            return
        # Par défaut : le répertoire de travail de Siril (os.getcwd() = dossier
        # courant de Siril), et NON le dernier dossier des poses d'entrée — sinon
        # le HDR atterrit ailleurs et on recharge le mauvais fichier dans Corona.
        default = str(Path(os.getcwd()) / "hdr_merge.fit")
        f, __ = QFileDialog.getSaveFileName(self, _("Save the HDR"), default,
                                           _("FITS (*.fit *.fits)"))
        if not f:
            return
        try:
            moon = moon_from_items([it["path"] for it in self._items],
                                   self._result.shape)
            save_fits(self._result, f, exptime=self._result_exptime,
                      note=_("FusionHDR: single-speed combination")
                           if self._result_exptime else None,
                      moon=moon)
            self._log(_("✓ Saved: {f}").format(f=f))
            if moon:
                self._log(_("   Lunar circle written to the header: ({v0:.0f}, {v1:.0f}) r={v2:.0f} px — Corona "
                            "and EclipseHDR-5-Composite will reuse it without re-detection.").format(v0=moon[0], v1=moon[1], v2=moon[2]))
            else:
                self._log(_("   ⚠ No lunar circle in the exposures' header (or exposures disagree): Corona will "
                            "have to detect it. Realign with Align ☾ to get it."))
            stem = str(Path(f).with_suffix(""))
            try:
                # Siril en 16 bits requantifierait le HDR au chargement → la
                # couronne faible (~1e-3 de la pleine échelle) n'aurait que
                # ~65 niveaux = postérisation. On force le 32 bits d'abord.
                try:
                    self.siril.cmd("set32bits")
                    self._log(_("→ set32bits: Siril switched to 32 bits (go back with set16bits if needed)."))
                except Exception:
                    pass
                self.siril.cmd(f'load "{stem}"')   # guillemets : chemins avec espaces
                self.siril.log(_("FusionHDR — result loaded: {name}").format(name=Path(f).name))
                self._log(_("✓ Loaded in Siril."))
            except Exception:
                self._log(_("✓ Saved (load it manually in Siril)."))
        except Exception as e:
            self._log(f"✗ {e}")

    # =========================================================================
    def _log(self, msg: str):
        # même présentation que EclipseHDR-2-Align : texte échappé (un nom de fichier
        # contenant « & » ou « < » ne casse plus l'affichage), alertes en gras
        weight = "bold" if msg.lstrip().startswith(("⚠", "✗")) else "normal"
        self.log.append(f'<div style="white-space:pre-wrap; font-weight:{weight}">'
                        f'{html.escape(msg)}</div>')
        self.log.ensureCursorVisible()
        self.statusBar().showMessage(msg)

    def closeEvent(self, event):
        if self._worker and self._worker.isRunning():
            self._worker.abort()
            self._worker.wait(4000)
        super().closeEvent(event)


# ── Entry point ───────────────────────────────────────────────────────────────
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
    "⚠ Calibration: insufficient overlap {name} ↔ {name2} — skipped.":
        "⚠ Calibration : recouvrement insuffisant {name} ↔ {name2} — ignorée.",
    "⚠ Cross-calibration DISABLED: median discrepancy of ×{gmed:.2f} per step between neighbouring exposures. This is not a residual — your exposure times are wrong (ratio ~×{gmed2:.1f} per step). Enter the true EXIF values in the “Exp (s)” column instead of estimating them.":
        "⚠ Calibration croisée DÉSACTIVÉE : écart médian de ×{gmed:.2f} par cran entre poses voisines. Ce n'est pas un résidu — vos temps de pose sont faux (rapport ~×{gmed2:.1f} par cran). Saisissez les vraies valeurs EXIF dans la colonne « Expo (s) » plutôt que de les estimer.",
    "Calibration {nm_s} ↔ {nm_l}: gain {v2:.4f}, offset {v3:.3g}":
        "Calibration {nm_s} ↔ {nm_l} : gain {v2:.4f}, offset {v3:.3g}",
    "Add at least two exposures.":
        "Ajouter au moins deux poses.",
    "⚠ 8/16-bit integer exposures detected. If these are masters, redo their stacking in 32 bits (stack -32b option) — otherwise the residual posterisation will persist despite the 32-bit merge. (16-bit sub-exposures from “convert” are normal: Siril writes them that way.)":
        "⚠ Poses en entiers 8/16 bits détectées. Si ce sont des masters, refaites leur empilement en 32 bits (option -32b de stack) — sinon la postérisation résiduelle persistera malgré la fusion 32 bits. (Des sous-poses 16 bits sorties de « convert » sont normales : Siril les écrit ainsi.)",
    "Cross-calibrating the exposures (anti-banding)…":
        "Calibration croisée des poses (anti-bandes)…",
    "Base: {name}":
        "Base : {name}",
    "Different dimensions: {name}":
        "Dimensions différentes : {name}",
    "weights {v0}/{n}":
        "poids {v0}/{n}",
    "merging {v0}/{n}":
        "fusion {v0}/{n}",
    "Moon {k}/{n}: ":
        "Lune {k}/{n} : ",
    "not detected (exposure kept, median circle applied)":
        "non détectée (pose conservée, cercle médian appliqué)",
    "Moon: median circle ({cx_m:.0f},{cy_m:.0f}) r={r_m:.0f}px applied to {n_fill} exposure(s) for the prominences only (lunar mask unchanged).":
        "Lune : cercle médian ({cx_m:.0f},{cy_m:.0f}) r={r_m:.0f}px appliqué à {n_fill} pose(s) pour les protubérances seulement (masque lunaire inchangé).",
    "⚠ Moon detected on no exposure: lunar mask disabled.":
        "⚠ Lune détectée sur aucune pose : masque lunaire désactivé.",
    "Single-exposure limb: {v0} px band taken from the shortest exposure.":
        "Limbe mono-pose : bande de {v0} px prise de la pose la plus courte.",
    "⚠ Prominences: lunar circle not detected on {name} — exposure ignored for the union.":
        "⚠ Protubérances : cercle lunaire non détecté sur {name} — pose ignorée pour l'union.",
    "{k}/{n}  —  {name}  [saturated area {pc_sat:.1f} % + margin {margin:.0f}px]":
        "{k}/{n}  —  {name}  [zone saturée {pc_sat:.1f} % + marge {margin:.0f}px]",
    "Saturated everywhere: {n_px} px on the lower bound (shortest exposure).":
        "Zones saturées partout : {n_px} px sur la borne inférieure (pose la plus courte).",
    "Prominences: union of {prom_n} short exposure(s), {n_boost} px added (no halo).":
        "Protubérances : union de {prom_n} pose(s) courte(s), {n_boost} px ajoutés (sans halo).",
    "All exposures at {uniform_t:g} s: radiometric scale preserved, EXPTIME={out_exptime:.6g} s written to the header.":
        "Poses toutes à {uniform_t:g} s : échelle radiométrique conservée, EXPTIME={out_exptime:.6g} s écrit dans l'en-tête.",
    "⚠ The exposure time is 1 — if it comes from “Estimate exposures” it is a RELATIVE value, unusable for the final merge. Enter the true shutter speed.":
        "⚠ Le temps de pose vaut 1 — s'il vient de « Estimer les expositions » c'est une valeur RELATIVE, inutilisable pour la fusion finale. Saisissez la vraie vitesse.",
    "Merge finished.":
        "Fusion terminée.",
    "Fit image to window":
        "Ajuster l'image à la fenêtre",
    "Actual size: one image pixel = one screen pixel":
        "Taille réelle : un pixel image = un pixel écran",
    "Zoom in":
        "Zoom avant",
    "Zoom out":
        "Zoom arrière",
    "EclipseHDR 3 · FusionHDR — unsaturated zones — v{VERSION}":
        "EclipseHDR 3 · FusionHDR — zones non saturées — v{VERSION}",
    "Exposures (already aligned, linear)":
        "Poses (déjà alignées, linéaires)",
    "File":
        "Fichier",
    "Exp (s)":
        "Expo (s)",
    "⟳ Current Siril sequence":
        "⟳ Séquence Siril courante",
    "Loads the images of the sequence currently open in Siril (done automatically at launch).":
        "Charge les images de la séquence actuellement ouverte dans Siril (fait automatiquement au lancement).",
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
    "Estimate exposures (overlap)":
        "Estimer les expositions (recouvrement)",
    "Computes relative exposure ratios from the common\nunsaturated pixels — useful if the exposure times are\nunknown or identical.":
        "Calcule des rapports d'exposition relatifs à partir des\npixels non saturés communs — utile si les temps de pose\nsont inconnus ou identiques.",
    "Merge":
        "Fusion",
    "Mode:":
        "Mode :",
    "Threshold replacement":
        "Remplacement par seuil",
    "Weighted blend (SNR)":
        "Mélange pondéré (SNR)",
    "Exposure fusion (Mertens)":
        "Fusion d'expositions (Mertens)",
    "Minimum variance (MLE)":
        "Variance minimale (MLE)",
    "Unsaturated zones (spatial)":
        "Zones non saturées (spatial)",
    "Unsaturated zones: hard saturation mask per exposure, extended\nby a margin (saturation contaminates its neighbourhood), SPATIAL\nfade over the distance to the mask → hand-over between exposures\nwithin the fully linear zone, no step along the isophotes. MLE\nweighting among the valid exposures.":
        "Zones non saturées : masque dur de saturation par pose, étendu\nd'une marge (la saturation contamine son voisinage), fondu SPATIAL\nsur la distance au masque → relais entre poses en pleine zone\nlinéaire, pas de marche le long des isophotes. Pondération MLE\nparmi les poses valides.",
    "Full scale:":
        "Pleine échelle :",
    "Auto (max of exposures)":
        "Auto (max des poses)",
    "1.0 (normalised)":
        "1.0 (normalisé)",
    "Saturation threshold:":
        "Seuil saturation :",
    "Transition (× scale):":
        "Transition (× éch.) :",
    "Unsaturated zones":
        "Zones non saturées",
    "Saturated-zone margin (px):":
        "Marge zone saturée (px) :",
    "Zones mode: extended exclusion of N px around each saturated zone (smear, halo, non-linearity).":
        "Mode Zones : exclusion étendue de N px autour de chaque zone saturée (bavure, halo, non-linéarité).",
    "Spatial fade (px):":
        "Fondu spatial (px) :",
    "Zones mode: weight ramp over the distance to the mask (0 at the edge of the margin → 1 at N px).":
        "Mode Zones : rampe de poids sur la distance au masque (0 au bord de la marge → 1 à N px).",
    "Prominences: halo-free overlay":
        "Protubérances : superposition sans halo",
    "Zones mode: from each short exposure, only the localised excesses\nabove the azimuthal baseline (= the prominences,\nwithout the halo) are extracted, then the N epochs are combined by\nUNION (max): all prominences appear, no halo mixing,\nno more holes or half-holes.":
        "Mode Zones : de chaque pose courte, seuls les excès localisés\nau-dessus de la ligne de base azimutale (= les protubérances,\nsans le halo) sont extraits, puis UNION (max) des N époques :\ntoutes les protubérances apparaissent, aucun mélange de halos,\nplus de trous ni de demi-trous.",
    "   …union of N short ones:":
        "   …union des N courtes :",
    "Number of short exposures whose prominences are overlaid.\n3 = covers several epochs (prominences on both limbs).\nThe union (max) erodes nothing, unlike a median.":
        "Nombre de poses courtes dont les protubérances sont superposées.\n3 = couvre plusieurs époques (protubérances des deux bords).\nL'union (max) n'érode rien, contrairement à une médiane.",
    "   …height (× Moon radius):":
        "   …hauteur (× rayon Lune) :",
    "Height of the band above the limb where prominences are\nsearched for, as a fraction of the lunar radius. 0.15 comfortably covers\nreal prominences.\nWARNING: beyond ~0.3 the band picks up the corona streamers\n(also azimuthal excesses) and boosts the whole inner corona\ninstead of the prominences alone.":
        "Hauteur de la bande au-dessus du limbe où les protubérances sont\ncherchées, en fraction du rayon lunaire. 0,15 couvre largement les\nprotubérances réelles.\nATTENTION : au-delà de ~0,3 la bande capte les streamers de la\ncouronne (eux aussi des excès azimutaux) et rehausse toute la\ncouronne interne au lieu des seules protubérances.",
    "Single-exposure limb (rarely useful)":
        "Limbe mono-pose (rarement utile)",
    "Zones mode: the limb band is taken from the SHORTEST EXPOSURE\nonly. It is a zone with a different rule: its boundary can\nshow up as a circle. The continuous lunar mask makes this option\nunnecessary in most cases — enable it only as a last resort.":
        "Mode Zones : la bande du limbe est prise de la POSE LA PLUS COURTE\nseule. C'est une zone à règle différente : sa frontière peut se\nvoir comme un cercle. Le masque lunaire continu rend cette option\ninutile dans la plupart des cas — ne l'activez qu'en dernier recours.",
    "Highlight knee:":
        "Coude hautes lumières :",
    "Output: purely linear below the knee, soft compression\nabove (never clipped) → the core keeps its modelling.\nLower = core more protected. 1.00 = hard clipping (old\nbehaviour). No effect in Mertens mode.":
        "Sortie : linéaire pur en dessous du coude, compression douce\nau-dessus (jamais d'écrêtage) → le cœur garde son modelé.\nPlus bas = cœur plus protégé. 1,00 = écrêtage dur (ancien\ncomportement). Sans effet en mode Mertens.",
    "Subtract the background (deep sky)":
        "Soustraire le fond (ciel profond)",
    "Background percentile:":
        "Percentile fond :",
    "Normalise the output to [0,1]":
        "Normaliser la sortie à [0,1]",
    "Cross-calibrate the exposures (anti-banding)":
        "Calibration croisée des poses (anti-bandes)",
    "Fits the gain + offset of each exposure to the next longer one\n(robust regression on their common valid pixels). Removes\nthe concentric steps at the transitions between exposures (rounded\nEXIF, non-linearity near saturation, varying sky).\nNo effect in Mertens mode.":
        "Ajuste gain + offset de chaque pose sur la suivante plus longue\n(régression robuste sur leurs pixels communs valides). Supprime\nles marches concentriques aux transitions entre poses (EXIF\narrondis, non-linéarité près de la saturation, ciel variable).\nSans effet en mode Mertens.",
    "▶  Merge":
        "▶  Fusionner",
    "⏹  Stop":
        "⏹  Arrêter",
    "Save + load in Siril":
        "Enregistrer + charger dans Siril",
    "HDR preview (autostretch)":
        "Aperçu HDR (autostretch)",
    "Add the (already aligned) exposures to merge.":
        "Ajouter les poses (déjà alignées) à fusionner.",
    "No current Siril sequence — use “Add”.":
        "Aucune séquence Siril courante — utilisez « Ajouter ».",
    "No FITS “{name}*” in Siril's folder (single-file FITSEQ/SER sequence?).":
        "Aucun FITS «{name}*» dans le dossier de Siril (séquence mono-fichier FITSEQ/SER ?).",
    "Siril sequence “{name}”: {v1} images — not loaded automatically (more than {AUTOLOAD_MAX}). “⟳ Current Siril sequence” to load it anyway.":
        "Séquence Siril «{name}» : {v1} images — non chargée d'office (plus de {AUTOLOAD_MAX}). « ⟳ Séquence Siril courante » pour la charger quand même.",
    "Siril sequence “{name}”: {v1} image(s).":
        "Séquence Siril «{name}» : {v1} image(s).",
    "Reading {k}/{v1} — {name}":
        "Lecture {k}/{v1} — {name}",
    "+ {added} exposure(s) added ({v1} in total).":
        "+ {added} pose(s) ajoutée(s) ({v1} au total).",
    "ℹ {v0} stacked master(s) detected:":
        "ℹ {v0} master(s) empilé(s) détecté(s) :",
    "   {nm}: EXPTIME={exp:g}, {n_st} stacked images{lts}":
        "   {nm} : EXPTIME={exp:g}, {n_st} images empilées{lts}",
    "⚠ EXPTIME = LIVETIME on these masters: it is the CUMULATIVE exposure time. A med/rej stack gives an AVERAGE — enter the UNIT exposure (EXPTIME ÷ number of images), otherwise the masters will be offset from one another and the bands will come back.":
        "⚠ EXPTIME = LIVETIME sur ces masters : c'est le temps de pose CUMULÉ. Or un empilement med/rej donne une MOYENNE — saisissez la pose UNITAIRE (EXPTIME ÷ nombre d'images), sinon les masters seront décalés entre eux et les bandes reviendront.",
    "Add exposures":
        "Ajouter des poses",
    "Exposures folder":
        "Dossier de poses",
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
    "No FITS “{seqname}*” (single-file FITSEQ/SER sequence?).":
        "Aucun FITS «{seqname}*» (séquence mono-fichier FITSEQ/SER ?).",
    "⚠ “{raw}” is not a valid exposure time — value unchanged ({old:.6g} s). Accepted formats: 0.004 · 0,004 · 1/250 · 2s":
        "⚠ « {raw} » n'est pas un temps de pose valide — valeur inchangée ({old:.6g} s). Formats acceptés : 0.004 · 0,004 · 1/250 · 2s",
    "Exposure {name}: {val:.6g} s":
        "Pose {name} : {val:.6g} s",
    "✓ Exposures estimated (relative, ref. = 1).":
        "✓ Expositions estimées (relatives, réf. = 1).",
    "✗ Estimation: {e}":
        "✗ Estimation : {e}",
    "⚠ Missing exposures — enter the exposure times or click “Estimate exposures” (not needed in Mertens mode).":
        "⚠ Expositions manquantes — saisir les temps de pose ou cliquer « Estimer les expositions » (inutile en mode Mertens).",
    "⚠ Heterogeneous dimensions: {shapes}. The exposures must be registered to the same framing.":
        "⚠ Dimensions hétérogènes : {shapes}. Les poses doivent être recalées au même cadrage.",
    "━━ Merge ({v0}, scale {fs:.4g}) on {v2} exposures":
        "━━ Fusion ({v0}, échelle {fs:.4g}) sur {v2} poses",
    "⏹ Stop requested — finishing the current exposure…":
        "⏹ Arrêt demandé — fin de la pose en cours…",
    "⏹ Merge interrupted.":
        "⏹ Fusion interrompue.",
    "colour":
        "couleur",
    "✓ HDR {v0}×{v1} px ({kind}). Ready to save.":
        "✓ HDR {v0}×{v1} px ({kind}). Prêt à enregistrer.",
    "Save the HDR":
        "Enregistrer le HDR",
    "FusionHDR: single-speed combination":
        "FusionHDR : combinaison a vitesse unique",
    "✓ Saved: {f}":
        "✓ Enregistré : {f}",
    "   Lunar circle written to the header: ({v0:.0f}, {v1:.0f}) r={v2:.0f} px — Corona and EclipseHDR-5-Composite will reuse it without re-detection.":
        "   Cercle lunaire transmis à l'en-tête : ({v0:.0f}, {v1:.0f}) r={v2:.0f} px — Corona et EclipseHDR-5-Composite le reprendront sans redétection.",
    "   ⚠ No lunar circle in the exposures' header (or exposures disagree): Corona will have to detect it. Realign with Align ☾ to get it.":
        "   ⚠ Aucun cercle lunaire dans l'en-tête des poses (ou poses en désaccord) : Corona devra le détecter. Réalignez avec Align ☾ pour l'obtenir.",
    "→ set32bits: Siril switched to 32 bits (go back with set16bits if needed).":
        "→ set32bits : Siril passé en 32 bits (revenir avec set16bits si besoin).",
    "FusionHDR — result loaded: {name}":
        "FusionHDR — résultat chargé : {name}",
    "✓ Loaded in Siril.":
        "✓ Chargé dans Siril.",
    "✓ Saved (load it manually in Siril).":
        "✓ Enregistré (chargez-le manuellement dans Siril).",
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
    win = FusionHDRWindow(siril)
    win.show()
    app.exec()


if __name__ == "__main__":
    main()
