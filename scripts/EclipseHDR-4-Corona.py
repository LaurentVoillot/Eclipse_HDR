##############################################
# EclipseHDR-4-Corona — détail tangentiel (ACHF)
# Rehaussement de couronne solaire (éclipse)
# Version 1.1.0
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
# Trois méthodes : « Détail tangentiel » (ACHF simplifié, par défaut), FNRGF et MGN.
#
# Crédits
# -------
#   • Détail tangentiel — masque flou le long des arcs de cercle, ACHF
#     simplifié (d'après Druckmüller, Contrib. Astron. Obs. Skalnaté
#     Pleso 2006 — méthode de ses images d'éclipse de référence)
#   • FNRGF — Fourier Normalizing Radial-Graded Filter
#     (Druckmüllerová, Morgan & Habbal, ApJ 2011)
#   • MGN — Multi-Scale Gaussian Normalization
#     (Morgan & Druckmüller, Solar Physics 2014)
#   • Interface : PyQt6 / conventions VeraLux

"""
Corona — révèle la structure de la couronne solaire (streamers, jets,
boucles). Trois méthodes : deux filtres éprouvés (références sunkit-image /
SunPy) et le détail tangentiel, propre à cette version :

FNRGF — Fourier Normalizing Radial-Graded Filter (Druckmüllerová 2011)
    (I − moyenne) / écart-type, où moyenne ET écart-type locaux sont
    approchés par une série de Fourier azimutale d'ordre n → l'« attendu »
    suit les streamers (pas de lobes sombres du NRGF simple). `ordre`
    faible = grandes structures (naturel) ; élevé = très aplati.

MGN — Multi-Scale Gaussian Normalization (Morgan & Druckmüller 2014)
    détail = arctan(k · (image − C_σ) / S_σ) moyenné sur plusieurs σ,
    mélangé à une tonalité globale (gamma) pondérée par h. Purement local,
    sans centre ni masque : rien à pointer, rien à régler pour démarrer.
    C'est le repli naturel quand le centre n'est pas fiable.

Détail tangentiel — ACHF simplifié (Druckmüller 2006) [défaut]
    Masque flou calculé LE LONG des arcs de cercle (jamais en radial),
    soustrait de l'image : seules les structures RADIALES (streamers,
    jets, plumes polaires) ressortent, le gradient radial reste intact.
    Exploite la géométrie connue de la couronne — ce que les filtres
    statistiques ne font pas. Il exige un centre juste : le cercle est repris
    de l'en-tête (écrit par EclipseHDR-2-Align, transmis par FusionHDR).

Entrée : l'image courante de Siril (typiquement le HDR de FusionHDR) ou
un fichier FITS. Données supposées linéaires.

Compatibilité
-------------
• Siril 1.3+   • Python 3.10+ (via sirilpy)
• Dépendances : numpy, astropy, scipy, PyQt6
"""

import sys
import os
import html
import tempfile

try:
    import sirilpy as s
except ImportError:
    print("Error: sirilpy module not found.")
    sys.exit(1)

s.ensure_installed("numpy", "astropy", "scipy", "PyQt6")

import numpy as np
from pathlib import Path

from astropy.io import fits
from scipy.ndimage import (gaussian_filter, gaussian_filter1d, label,
                           binary_closing, map_coordinates)

from PyQt6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGridLayout, QLabel, QPushButton, QComboBox, QCheckBox, QDoubleSpinBox,
    QSpinBox, QProgressBar, QTextEdit, QFileDialog, QGroupBox,
    QGraphicsView, QGraphicsScene
)
from PyQt6.QtCore import Qt, QThread, pyqtSignal, QTimer
from PyQt6.QtGui import QImage, QPixmap, QPainter, QColor, QPen

VERSION = "1.1.0"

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
QComboBox          { background:#3c3c3c; border:1px solid #555; border-radius:3px;
                     padding:3px 6px; color:#d4d4d4; }
QComboBox QAbstractItemView { background:#2b2b2b; color:#d4d4d4;
                               selection-background-color:#555; }
QDoubleSpinBox     { background:#1e1e1e; border:1px solid #555; border-radius:3px;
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
QScrollBar:vertical   { background:#2b2b2b; width:10px; }
QScrollBar::handle:vertical { background:#555; border-radius:5px; }
"""

# ── Helpers ──────────────────────────────────────────────────────────────────
def _mtf(x, m, lo, hi):
    dist = hi - lo
    if dist < 1e-9:
        return np.where(x > lo, 1.0, 0.0).astype(np.float32)
    xp = np.clip((x - lo) / dist, 0.0, 1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        y = ((m - 1.0) * xp) / ((2.0 * m - 1.0) * xp - m)
    return np.nan_to_num(y, nan=0.0, posinf=1.0, neginf=0.0).astype(np.float32)

def to_channels(d):
    return [d] if d.ndim == 2 else [d[i] for i in range(d.shape[0])]

def autostretch_display(data):
    chans = to_channels(data)
    mx = max(float(c.max()) for c in chans) or 1.0
    chans = [np.clip(c / mx, 0, 1) for c in chans]
    lum = chans[0] if len(chans) == 1 else np.mean(chans, axis=0)
    st = max(1, lum.size // 500_000)
    samp = lum.flatten()[::st]
    med = float(np.median(samp))
    mad = float(np.median(np.abs(samp - med))) * 1.4826 or 0.001
    c0 = max(0.0, med - 2.8 * mad)
    mt = float(_mtf(np.float32(med - c0), 0.25, 0.0, 1.0))
    out = np.stack([_mtf(c, mt, c0, 1.0) for c in chans])
    return out[0] if len(chans) == 1 else out

def to_pixmap(disp):
    if disp.ndim == 2:
        g = np.ascontiguousarray(np.flipud((np.clip(disp, 0, 1) * 255).astype(np.uint8)))
        h, w = g.shape
        return QPixmap.fromImage(QImage(g.tobytes(), w, h, w, QImage.Format.Format_Grayscale8))
    rgb = np.flipud((np.clip(disp, 0, 1) * 255).astype(np.uint8).transpose(1, 2, 0))
    rgb = np.ascontiguousarray(rgb[:, :, :3])
    h, w, __ = rgb.shape
    return QPixmap.fromImage(QImage(rgb.tobytes(), w, h, 3 * w, QImage.Format.Format_RGB888))

def neutralize_corona(img, amount, balance=True):
    """Désature la couronne en préservant le rouge Hα des protubérances.

    Corona ne CRÉE pas de saturation — elle multiplie les trois canaux par le
    même facteur, donc les rapports R:V:B sont conservés. Mais en remontant la
    couronne faible à pleine luminosité, elle RÉVÈLE une dominante jusque-là
    invisible. Or la couronne K est de la lumière photosphérique diffusée par
    les électrons : elle est physiquement BLANCHE, sa teinte est un artefact.

    La neutraliser maximise le RAPPORT de saturation avec les protubérances —
    la saturation absolue, elle, se remonte ensuite d'un curseur.
    Aucun centre n'est requis (fonctionne donc aussi en mode MGN).
    amount : 0 = inchangé, 1 = couronne parfaitement neutre.
    """
    # La balance des blancs doit s'appliquer même si la désaturation est à 0 :
    # ce sont deux réglages indépendants (retirer la dominante ≠ désaturer).
    if img.ndim != 3 or img.shape[0] < 3 or (amount <= 1e-6 and not balance):
        return img.astype(np.float32), (1.0, 1.0, 1.0)
    out = img.astype(np.float32).copy()
    lum = out.mean(axis=0)
    # Zone de référence : la moitié la plus lumineuse (exclut disque et ciel
    # vide, dont les rapports de couleur sont dominés par le bruit).
    thr = float(np.percentile(lum, 50.0))
    zone = lum > max(thr, 1e-9)
    if int(zone.sum()) < 500:
        zone = lum > 0

    def _ratio(im):
        """R / max(V, B) — critère ABSOLU de « vraiment rouge ».

        Un seuil relatif (rougeur au-dessus de la médiane) protège tout ce qui
        est un peu plus chaud que la moyenne : une dominante jaune passe pour
        du Hα, garde sa saturation pendant que le reste est désaturé, et
        ressort donc en taches jaunes au lieu de disparaître.
        Le rapport R/max(V,B) tranche sans ambiguïté : une couronne neutre vaut
        ~1,0 · une dominante jaune ~1,1 · une protubérance Hα de 3 à 10."""
        return im[0] / np.maximum(np.maximum(im[1], im[2]), 1e-12)

    def _hw(im):
        t = np.clip((_ratio(im) - 1.15) / (1.35 - 1.15), 0.0, 1.0)
        return (t * t * (3.0 - 2.0 * t)).astype(np.float32)

    # Poids Hα calculé sur l'image D'ORIGINE, avant toute balance : celle-ci
    # remonte le canal le plus faible (souvent le bleu) pour neutraliser la
    # couronne, ce qui écrase le rapport R/max(V,B) des protubérances et leur
    # ferait perdre leur protection.
    hw = _hw(out)

    gains = (1.0, 1.0, 1.0)
    if balance:
        neutral = zone & (hw < 0.2)                  # exclut les protubérances
        ref = neutral if int(neutral.sum()) > 500 else zone
        meds = [float(np.median(out[c][ref])) for c in range(3)]
        tgt = float(np.mean(meds))
        if all(m > 1e-9 for m in meds):
            gains = tuple(tgt / m for m in meds)
            for c in range(3):
                out[c] = out[c] * gains[c]
    s = (1.0 - float(amount) * (1.0 - hw)).astype(np.float32)
    lum = out.mean(axis=0)
    out = np.maximum(lum[None, :, :] + (out - lum[None, :, :]) * s[None, :, :], 0.0)
    return out.astype(np.float32), gains


def save_fits(data, path):
    fits.PrimaryHDU(np.asarray(data, dtype=np.float32)).writeto(path, overwrite=True)


# ── MGN — Multi-Scale Gaussian Normalization ────────────────────────────────────
class Aborted(Exception):
    """Interruption demandée par l'utilisateur — ce n'est PAS une erreur.

    Levée par `_ck()`, remontée jusqu'au worker qui termine en silence : rien
    n'est affiché comme un échec, et aucun résultat partiel n'est publié."""


def _ck(abort):
    """Point de contrôle d'interruption.

    LIMITE RÉELLE, à ne pas enjoliver : les filtres ci-dessous sont
    entièrement vectorisés (numpy / scipy), sans boucle Python sur les
    pixels. On ne peut donc PAS sortir du milieu d'un appel — un seul
    `map_coordinates` ou `gaussian_filter` à 45 Mpx peut durer plusieurs
    secondes. L'interruption n'est examinée qu'ENTRE deux opérations : le
    délai de réponse vaut donc la durée de l'opération en cours, pas zéro.
    C'est tout de même sans comparaison avec l'attente du filtre entier
    (11 à 34 s à 45 Mpx mesurés), qu'on ne pouvait pas couper du tout.

    `mgn` et `fnrgf` bouclent en Python (échelles, ordres de Fourier) : pour
    ces deux-là la granularité est fine."""
    if abort is not None and abort():
        raise Aborted()


def mgn(lum, scales=(1.25, 2.5, 5, 10, 20, 40), k=0.7, gamma=3.2, h=0.7,
        denoise=2.0, progress=None, abort=None):
    """Normalisation gaussienne multi-échelle (Morgan & Druckmüller 2014).

    lum : luminance 2-D. Retourne une image rehaussée ~[0,1].
    denoise : plancher de bruit (× σ bruit estimé) sur l'écart-type local —
    empêche d'amplifier le grain dans les zones plates/faibles. 0 = désactivé."""
    a = lum.astype(np.float32)
    amin, amax = float(a.min()), float(a.max())
    g = ((a - amin) / (amax - amin + 1e-9)) ** (1.0 / max(gamma, 1e-3))  # tonalité globale

    # Plancher = denoise × σ_bruit (MAD du résidu haute fréquence). Dans les
    # zones plates, std ≈ bruit ; sans plancher, MGN divise par le bruit et le
    # remonte à plein contraste (grain). Avec plancher, ces zones sont calmées
    # tandis que la vraie structure (std ≫ plancher) reste normalisée.
    floor = 0.0
    if denoise > 0:
        hi = a - gaussian_filter(a, 1.0, truncate=3.0)
        sigma_n = 1.4826 * float(np.median(np.abs(hi - np.median(hi))))
        floor = float(denoise) * sigma_n

    detail = np.zeros_like(a)
    n = len(scales)
    for i, sgm in enumerate(scales):
        _ck(abort)                                # une échelle = 3 filtres gaussiens
        mean = gaussian_filter(a, sgm, truncate=3.0)
        var = gaussian_filter((a - mean) ** 2, sgm, truncate=3.0)
        std = np.sqrt(np.maximum(var, 0.0))
        std = np.maximum(std, floor)              # plancher de bruit
        std = np.where(std < 1e-6, 1e-6, std)
        detail += np.arctan(k * (a - mean) / std)
        if progress:
            progress(20 + int(60 * (i + 1) / n), _("MGN — scale {sgm:g} px").format(sgm=sgm))
    detail /= n
    # détail arctan ∈ [-π/2, π/2] ramené en ~[0,1], mélangé à la tonalité globale
    return (h * g + (1.0 - h) * (0.5 + detail / np.pi)).astype(np.float32)


# ── Détection du disque (centroïde du disque sombre enclos) ──────────────────────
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

def detect_disk(lum):
    """Centroïde du disque sombre enclos par la couronne → (cx, cy, r) ou None.
    Fiable ici car Corona traite le HDR fusionné (couronne brillante tout autour)."""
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


# ── Méthodes radiales — bruit, FNRGF ───────────────────────────────────────
def _noise_sigma(a):
    """Estimation robuste du bruit : 1,4826 × MAD(I − gaussien(I, 1))."""
    hi = a - gaussian_filter(a, 1.0, truncate=3.0)
    return 1.4826 * float(np.median(np.abs(hi - np.median(hi))))


def fnrgf(lum, cx, cy, lunar_r=0.0, order=8, smooth=8.0, denoise=2.0, rmax_px=0.0,
          abort=None):
    """FNRGF — Fourier Normalizing Radial-Graded Filter (Druckmüllerová, Morgan &
    Habbal 2011). Moyenne ET écart-type locaux approchés par une série de Fourier
    azimutale d'ordre `order` → l'« attendu » suit les streamers : pas de lobes
    sombres. order faible = grandes structures (naturel) ; order élevé = très
    aplati. Retourne [0,1] ; disque + au-delà → sombre."""
    a = lum.astype(np.float32)
    H, W = a.shape
    yy = np.arange(H, dtype=np.float32)[:, None]     # grille par diffusion :
    xx = np.arange(W, dtype=np.float32)[None, :]     # pas de plans d'indices
    r = np.hypot(xx - cx, yy - cy)
    th = np.arctan2(yy - cy, xx - cx)
    rmax = float(rmax_px) if rmax_px and rmax_px > 0 else float(r.max())
    nb = int(r.max()) + 1
    ri = np.clip(r.astype(np.int32), 0, nb - 1)
    keep = (r >= lunar_r) & (r <= rmax) & np.isfinite(a)
    order = max(1, int(order))

    idx = ri[keep]
    val = a[keep].astype(np.float64)
    ang = th[keep]
    cnt = np.bincount(idx, minlength=nb).astype(np.float64)
    good = cnt > 0
    allidx = np.arange(nb)

    def binmean(w):
        s = np.bincount(idx, weights=w, minlength=nb)
        m = np.zeros(nb)
        m[good] = s[good] / cnt[good]
        if good.sum() >= 2:
            m = np.interp(allidx, allidx[good], m[good])
        return gaussian_filter1d(m, max(1.0, smooth))

    # coefficients de Fourier (en azimut) par anneau, pour I et pour I²
    a0  = binmean(val)
    a02 = binmean(val * val)
    cs, sn, cs2, sn2 = [], [], [], []
    for k in range(1, order + 1):
        _ck(abort)
        ck = np.cos(k * ang); sk = np.sin(k * ang)
        cs.append(2.0 * binmean(val * ck));  sn.append(2.0 * binmean(val * sk))
        cs2.append(2.0 * binmean(val * val * ck)); sn2.append(2.0 * binmean(val * val * sk))

    # reconstruction des séries au niveau de chaque pixel
    meanI  = a0[ri].copy()
    meanI2 = a02[ri].copy()
    for k in range(1, order + 1):
        _ck(abort)
        ck = np.cos(k * th); sk = np.sin(k * th)
        meanI  += cs[k - 1][ri]  * ck + sn[k - 1][ri]  * sk
        meanI2 += cs2[k - 1][ri] * ck + sn2[k - 1][ri] * sk

    std = np.sqrt(np.maximum(meanI2 - meanI ** 2, 0.0))
    if denoise > 0:
        std = np.maximum(std, denoise * _noise_sigma(a))
    std = np.maximum(std, 1e-6)
    field = (a - meanI) / std
    v = field[keep]
    lo = float(np.percentile(v, 0.5)); hiq = float(np.percentile(v, 99.5))
    if hiq <= lo:
        hiq = lo + 1e-6
    out = np.clip((field - lo) / (hiq - lo), 0.0, 1.0)
    out[~keep] = 0.0
    return out.astype(np.float32)


# ── Détail tangentiel — ACHF simplifié (Druckmüller 2006) ─────────────────────────
def tangential_detail(lum, cx, cy, lunar_r=0.0, arc_deg=8.0, strength=1.0,
                      denoise=2.0, rmax_px=0.0, abort=None):
    """Masque flou LE LONG des arcs de cercle, soustrait de l'image.

    En espace polaire (r, θ), on floute uniquement selon θ (arc de `arc_deg`
    degrés) : le flou suit les cercles, jamais les rayons. La différence
    I − flou_θ(I) ne contient donc QUE les structures radiales (streamers,
    jets, plumes) — le gradient radial est intact. Coring anti-bruit :
    |détail| < denoise·σ_n → 0. Seul le DÉTAIL est rééchantillonné
    (polaire aller-retour) ; l'image de base reste nette au pixel près.
    Retour : image + force × détail (échelle d'origine, ≥ 0)."""
    a = lum.astype(np.float32)
    H, W = a.shape
    yy = np.arange(H, dtype=np.float32)[:, None]     # grille par diffusion :
    xx = np.arange(W, dtype=np.float32)[None, :]     # pas de plans d'indices
    r = np.hypot(xx - cx, yy - cy)
    maxR = float(r.max())
    nr = int(maxR) + 2
    na = int(min(4096, max(720, 2.0 * np.pi * maxR)))
    th = (2.0 * np.pi * np.arange(na, dtype=np.float32) / na)[:, None]
    rr = np.arange(nr, dtype=np.float32)[None, :]
    Y = cy + rr * np.sin(th)
    X = cx + rr * np.cos(th)
    _ck(abort)                      # aller en polaire : rééchantillonnage lourd
    P = map_coordinates(a, [Y, X], order=1, mode="nearest").astype(np.float32)
    sig_th = max(1.0, na * float(arc_deg) / 360.0)
    _ck(abort)
    Pb = gaussian_filter1d(P, sig_th, axis=0, mode="wrap")   # flou angulaire pur
    _ck(abort)
    d = P - Pb
    if denoise > 0:   # coring : sous le plancher de bruit → 0 (pas de grain remonté)
        floor = float(denoise) * _noise_sigma(a)
        d = np.sign(d) * np.maximum(np.abs(d) - floor, 0.0)
    # fenêtre radiale : rien sous le limbe, extinction douce au rayon max
    ramp = np.clip((rr - max(float(lunar_r), 0.0)) / 20.0, 0.0, 1.0)
    if rmax_px and rmax_px > 0:
        ramp = ramp * (1.0 - np.clip((rr - float(rmax_px)) / 20.0, 0.0, 1.0))
    d *= ramp
    # retour en cartésien : couture angulaire 0 = 2π par duplication de ligne
    dp = np.vstack([d, d[:1]])
    ang = np.arctan2(yy - cy, xx - cx)
    ang = np.where(ang < 0, ang + 2.0 * np.pi, ang) * (na / (2.0 * np.pi))
    _ck(abort)                      # retour cartésien : second rééchantillonnage
    det = map_coordinates(dp, [ang, r], order=1, mode="nearest").astype(np.float32)
    return np.maximum(a + float(strength) * det, 0.0)


# ── Image loader ──────────────────────────────────────────────────────────────
class ImageLoadWorker(QThread):
    done  = pyqtSignal(object, int, int)
    error = pyqtSignal(str)

    def __init__(self, siril, path=None):
        super().__init__()
        self.siril = siril
        self.path = path
        self.bitpix = None            # profondeur du FITS reçu (postérisation ?)
        self.moon = None              # cercle lunaire inscrit par EclipseHDR-2-Align

    def run(self):
        tmp_path = None
        try:
            if self.path:
                src = self.path
            else:
                tmp = tempfile.mktemp(prefix="corona_")
                tmp_path = src = tmp + ".fit"
                with self.siril.image_lock():
                    self.siril.cmd(f'save "{tmp.replace(os.sep, "/")}"')
            with fits.open(src) as hdul:
                hdr = hdul[0].header
                self.bitpix = int(hdr.get("BITPIX", -32))
                # Cercle lunaire mesuré par EclipseHDR-2-Align sur la donnée BRUTE,
                # puis transmis par FusionHDR. Bien plus sûr qu'une détection
                # sur cette image-ci, déjà traitée. Siril préserve ces mots-clés
                # au chargement/enregistrement : la voie « ⟳ Image Siril »
                # les conserve donc aussi.
                if all(k in hdr for k in ("MOONX", "MOONY", "MOONR")):
                    try:
                        self.moon = (float(hdr["MOONX"]), float(hdr["MOONY"]),
                                     float(hdr["MOONR"]))
                    except (TypeError, ValueError):
                        self.moon = None
                raw = hdul[0].data.astype(np.float32)
            if raw.ndim == 3 and raw.shape[2] in (3, 4) and raw.shape[0] not in (3, 4):
                raw = raw.transpose(2, 0, 1)
            if raw.ndim == 3 and raw.shape[0] == 4:
                raw = raw[:3]
            mx = float(np.max(raw))
            if mx > 1.0:
                raw = raw / (65535.0 if mx <= 65535.0 else mx)
            if raw.ndim == 3 and raw.shape[0] == 3:
                if np.array_equal(raw[0], raw[1]) and np.array_equal(raw[1], raw[2]):
                    raw = raw[0]
            H, W = raw.shape[-2], raw.shape[-1]
            self.done.emit(raw, W, H)
        except Exception as e:
            self.error.emit(str(e))
        finally:
            if tmp_path and os.path.exists(tmp_path):
                try: os.remove(tmp_path)
                except Exception: pass


# ── Worker de traitement (les trois méthodes) ──────────────────────────────────
class CoronaWorker(QThread):
    progress = pyqtSignal(int, str)
    done     = pyqtSignal(object)
    error    = pyqtSignal(str)

    def __init__(self, data, params, parent=None):
        super().__init__(parent)
        self.data = data
        self.p = params
        self._abort = False

    def abort(self): self._abort = True

    def _aborted(self): return self._abort

    def run(self):
        try:
            p = self.p
            ab = self._aborted
            chans = to_channels(self.data)
            lum = chans[0] if len(chans) == 1 else np.mean(chans, axis=0).astype(np.float32)

            if p["method"] == "fnrgf":
                self.progress.emit(20, _("FNRGF — azimuthal Fourier series…"))
                L = fnrgf(lum, p["cx"], p["cy"], p["lunar_r"], p["order"],
                          p["smooth"], p["denoise"], p["rmax"], abort=ab)
                self.progress.emit(85, _("FNRGF — done."))
            elif p["method"] == "tangential":
                self.progress.emit(20, _("Tangential detail — polar space…"))
                L = tangential_detail(lum, p["cx"], p["cy"], p["lunar_r"],
                                      p["arc"], p["strength"], p["denoise"],
                                      p["rmax"], abort=ab)
                self.progress.emit(85, _("Tangential detail — done."))
            else:
                self.progress.emit(15, _("MGN…"))
                L = mgn(lum, p["scales"], p["k"], p["gamma"], p["h"], p["denoise"],
                        progress=lambda v, m: self.progress.emit(v, m), abort=ab)

            _ck(ab)
            if len(chans) == 1 or not p["color"]:
                stacked = L
            else:
                # Couleur préservée : on applique la nouvelle luminance comme
                # facteur (la teinte R:G:B d'origine est conservée).
                ratio = np.clip(L / np.maximum(lum, 1e-6), 0.0, 20.0)
                stacked = np.stack([c * ratio for c in chans]).astype(np.float32)

            if (stacked.ndim == 3 and (p.get("neutral", 0.0) > 1e-6
                                     or p.get("neutral_wb", False))):
                self.progress.emit(90, _("Neutralising the corona…"))
                stacked, g = neutralize_corona(stacked, p["neutral"],
                                               p.get("neutral_wb", True))
                self.progress.emit(91, _("Corona neutralised (R/G/B balance ×{v0:.3f}/{v1:.3f}/{v2:.3f}).").format(v0=g[0], v1=g[1], v2=g[2]))

            _ck(ab)
            self.progress.emit(92, _("Normalising…"))
            if p["method"] == "tangential":
                # Tonalité du HDR PRÉSERVÉE : division par le max, aucune
                # remontée du point noir → le fond reste sombre et l'image
                # part telle quelle au GHS (seul le détail a été ajouté).
                hi = float(stacked.max())
                out = np.clip(stacked / max(hi, 1e-6), 0.0, 1.0).astype(np.float32)
            else:
                # Étirement et coude appliqués à la LUMINANCE seule, puis le même
                # facteur à tous les canaux : les rapports R:V:B sont conservés.
                # Appliqués canal par canal, un décalage de point noir ou un coude
                # (tanh) inégal d'un canal à l'autre fausse la teinte, surtout là où
                # un canal dépasse le coude avant les deux autres.
                Ls = stacked if stacked.ndim == 2 else stacked.mean(axis=0)
                lo = float(np.percentile(Ls, 0.25))
                hi = float(np.percentile(Ls, 99.75))
                if hi <= lo:
                    hi = lo + 1e-6
                v = (Ls - lo) / (hi - lo)
                # La sortie de MGN/FNRGF est déjà bornée : le cramage vient
                # UNIQUEMENT de cet étirement sur P99,75, qui écrête tout ce qui
                # dépasse — et ce qui dépasse est justement la couronne interne.
                # Coude doux (tanh) au lieu de l'écrêtage : le modelé est conservé.
                k = float(p.get("knee", 0.85))
                if k >= 0.999:
                    Lo = np.clip(v, 0.0, 1.0)
                else:
                    Lo = np.clip(np.where(v <= k, v,
                                          k + (1.0 - k) * np.tanh((v - k) / (1.0 - k))),
                                 0.0, 1.0)
                if stacked.ndim == 2:
                    out = Lo.astype(np.float32)
                else:
                    f = np.where(Ls > 1e-9, Lo / np.maximum(Ls, 1e-9), 0.0)
                    out = stacked * f[None, :, :]
                    # Hors gamut : on réduit les trois canaux ensemble (la teinte
                    # reste) au lieu d'écrêter chacun séparément (blanchiment).
                    out = out / np.maximum(out.max(axis=0), 1.0)[None, :, :]
                    out = np.clip(out, 0.0, 1.0).astype(np.float32)
            # ── Disque lunaire : image d'origine, gris du fond de ciel ou noir ──
            # Les méthodes radiales forcent le disque à 0. Un noir absolu au
            # milieu d'un fond gris devient le point le plus contrasté de
            # l'image : l'œil y va au lieu d'aller à la couronne.
            #  « orig » : le traitement ne touche que l'extérieur du disque ;
            #             l'intérieur garde le HDR, à l'échelle de la sortie.
            #  « fond »  : le disque est rempli au niveau du fond de ciel.
            #  « noir »  : noir pur (comportement des méthodes radiales).
            lr = float(p.get("lunar_r", 0.0))
            mode = p.get("disc_mode", "orig")
            if mode != "noir" and lr > 4:
                H0, W0 = out.shape[-2], out.shape[-1]
                gy = np.arange(H0, dtype=np.float32)[:, None]
                gx = np.arange(W0, dtype=np.float32)[None, :]
                rr = np.hypot(gx - p["cx"], gy - p["cy"])
                lum_o = out if out.ndim == 2 else out.mean(axis=0)
                # Bord net, sur le cercle validé : un seul pixel d'anticrénelage.
                # Un fondu plus large mélange l'intérieur avec le pied (flou) du
                # limbe et dessine une bande collée au disque.
                w = (1.0 - np.clip(rr - (lr - 1.0), 0.0, 1.0)).astype(np.float32)
                ww = w if out.ndim == 2 else w[None, :, :]
                if mode == "fond":
                    ref = (rr > lr * 1.05) & (lum_o > 0)
                    if ref.any():
                        lvl = float(np.percentile(lum_o[ref], 20.0))   # fond de ciel
                        out = (out * (1.0 - ww) + lvl * ww).astype(np.float32)
                        self.progress.emit(97, _("Lunar disc brought back to the sky-background level ({lvl:.4f}).").format(lvl=lvl))
                elif p["method"] != "tangential":
                    # Le détail tangentiel est nul sous le limbe : son disque EST
                    # déjà l'image d'origine. Les autres méthodes l'ont écrasé ;
                    # on le restitue, mis à l'échelle de la sortie sur l'anneau
                    # juste à l'extérieur du limbe (raccord continu).
                    ring = (rr >= lr) & (rr <= lr + 10.0) & (lum >= 1e-6)
                    if ring.any():
                        g = float(np.median(lum_o[ring] / lum[ring]))
                        src = (np.stack(chans) if out.ndim == 3 else lum)
                        out = (out * (1.0 - ww) + np.clip(src * g, 0.0, 1.0) * ww
                               ).astype(np.float32)
                        self.progress.emit(97, _("Lunar disc left as is (original image)."))
            self.progress.emit(100, _("Done."))
            self.done.emit(out)
        except Aborted:
            # Sortie volontaire : ni `done` ni `error`. On ne publie AUCUN
            # résultat partiel — une couronne à demi traitée ressemble à une
            # image valable, et serait enregistrée comme telle par erreur.
            # C'est `finished` qui rend la main à l'interface.
            pass
        except Exception as e:
            self.error.emit(str(e))


# ── Vue : clic-glissé gauche = centre (méthodes radiales), molette = zoom, Maj+molette =
#         rayon lunaire, clic milieu glissé = déplacer la vue ──────────────────
class CenterView(QGraphicsView):
    center_at        = pyqtSignal(float, float)
    radius_delta     = pyqtSignal(int)
    radius_max_delta = pyqtSignal(int)

    def __init__(self, scene, parent=None):
        super().__init__(scene, parent)
        self.setTransformationAnchor(QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.setResizeAnchor(QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.setDragMode(QGraphicsView.DragMode.NoDrag)
        self.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform)
        self._pan = None
        self._dragging = False
        self.pick_enabled = False          # n'agit que pour les méthodes radiales

    def wheelEvent(self, event):
        up = event.angleDelta().y() > 0
        mods = event.modifiers()
        if self.pick_enabled and (mods & Qt.KeyboardModifier.ShiftModifier):
            self.radius_delta.emit(1 if up else -1)
        elif self.pick_enabled and (mods & Qt.KeyboardModifier.ControlModifier):
            self.radius_max_delta.emit(1 if up else -1)
        else:
            f = 1.15 if up else 1 / 1.15
            self.scale(f, f)

    def mousePressEvent(self, event):
        if self.pick_enabled and event.button() == Qt.MouseButton.LeftButton:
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


# ── Presets d'échelles ───────────────────────────────────────────────────────
SCALE_PRESETS = {
    "Fine (tight detail)":        (1.25, 2.5, 5, 10),
    "Standard":                   (1.25, 2.5, 5, 10, 20, 40),
    "Wide (large structures)":    (2.5, 5, 10, 20, 40, 80),
}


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


class CoronaWindow(QMainWindow):

    def __init__(self, siril):
        super().__init__()
        self.siril = siril
        self.setWindowTitle(_("EclipseHDR 4 · Corona — tangential detail — v{VERSION}").format(VERSION=VERSION))
        self.setMinimumSize(980, 660)
        self.setStyleSheet(DARK_SS)

        self.data = None
        self.result = None
        self._loader = None
        self._worker = None
        self._pixitem = None
        self.cx = self.cy = 0.0       # centre (coords tableau), pour FNRGF/tangentiel
        self._H = self._W = 0
        self._overlay = []

        self._build_ui()
        self._load_image()

    # =========================================================================
    def _build_ui(self):
        central = QWidget(); self.setCentralWidget(central)
        h = QHBoxLayout(central); h.setContentsMargins(6, 6, 6, 6); h.setSpacing(8)

        left = QWidget(); left.setFixedWidth(250)
        lv = QVBoxLayout(left); lv.setContentsMargins(0, 0, 0, 0); lv.setSpacing(6)

        row0 = QHBoxLayout()
        b_reload = QPushButton(_("⟳ Siril image")); b_reload.clicked.connect(self._load_image)
        b_open = QPushButton(_("File…")); b_open.clicked.connect(self._open_file)
        row0.addWidget(b_reload); row0.addWidget(b_open)
        lv.addLayout(row0)
        self.lbl_img = QLabel("—")
        self.lbl_img.setStyleSheet("font-size:9pt; color:#aaa;")
        lv.addWidget(self.lbl_img)

        mrow = QHBoxLayout()
        mrow.addWidget(QLabel(_("Method:")))
        self.cmb_method = QComboBox()
        self.cmb_method.addItems([_("FNRGF (adjustable)"),
                                  _("MGN (multi-scale)"),
                                  _("Tangential detail (ACHF)")])
        self.cmb_method.currentIndexChanged.connect(self._on_method_changed)
        mrow.addWidget(self.cmb_method)
        lv.addLayout(mrow)

        # ── Groupe centre (méthodes radiales : FNRGF / tangentiel) ─────
        self.grp_center = QGroupBox(_("Centre — FNRGF / tangential"))
        gn = QGridLayout(self.grp_center)
        b_auto = QPushButton(_("◎ Detect the centre"))
        b_auto.setToolTip(_("First reads the circle written to the header by EclipseHDR-2-Align (via FusionHDR); "
                            "failing that, detects it on the image."))
        b_auto.clicked.connect(
            lambda: self._center_from_header() or self._auto_center())
        gn.addWidget(b_auto, 0, 0, 1, 2)
        self.lbl_center = QLabel(_("centre: —"))
        self.lbl_center.setStyleSheet("font-size:9pt; color:#aaa;")
        gn.addWidget(self.lbl_center, 1, 0, 1, 2)
        gn.addWidget(QLabel(_("Lunar radius (px):")), 2, 0)
        self.spn_lunar = QSpinBox(); self.spn_lunar.setRange(0, 20000)
        self.spn_lunar.valueChanged.connect(self._draw_overlay)
        gn.addWidget(self.spn_lunar, 2, 1)
        gn.addWidget(QLabel(_("Max corona radius (px):")), 3, 0)
        self.spn_rmax = QSpinBox(); self.spn_rmax.setRange(0, 40000)
        self.spn_rmax.setSingleStep(10)
        self.spn_rmax.setToolTip(_("0 = no limit. Otherwise everything beyond this radius goes black (removes the noisy "
                                   "corners)."))
        self.spn_rmax.valueChanged.connect(self._draw_overlay)
        gn.addWidget(self.spn_rmax, 3, 1)
        lv.addWidget(self.grp_center)

        # ── Groupe FNRGF ──────────────────────────────────────────────────────
        self.grp_fnrgf = QGroupBox(_("FNRGF — azimuthal Fourier series"))
        gf = QGridLayout(self.grp_fnrgf)
        gf.addWidget(QLabel(_("Fourier order:")), 0, 0)
        self.spn_order = QSpinBox(); self.spn_order.setRange(1, 40)
        self.spn_order.setValue(8)
        self.spn_order.setToolTip(_("Low (2–4) = large structures, natural look; high (12–20) = very flattened, fine "
                                    "detail, removes the lobes."))
        gf.addWidget(self.spn_order, 0, 1)
        gf.addWidget(QLabel(_("Radial smoothing:")), 1, 0)
        self.spn_rsmooth = QDoubleSpinBox(); self.spn_rsmooth.setRange(1.0, 200.0)
        self.spn_rsmooth.setValue(8.0)
        gf.addWidget(self.spn_rsmooth, 1, 1)
        self.grp_fnrgf.setVisible(False)
        lv.addWidget(self.grp_fnrgf)

        # ── Groupe Détail tangentiel ──────────────────────────────────────────
        self.grp_tang = QGroupBox(_("Tangential detail — simplified ACHF"))
        gt = QGridLayout(self.grp_tang)
        gt.addWidget(QLabel(_("Blur arc (°):")), 0, 0)
        self.spn_arc = QDoubleSpinBox(); self.spn_arc.setRange(1.0, 45.0)
        self.spn_arc.setSingleStep(1.0); self.spn_arc.setValue(8.0)
        self.spn_arc.setToolTip(_("Arc length of the circular blur. Small = fine detail; large = wide radial "
                                  "structures."))
        gt.addWidget(self.spn_arc, 0, 1)
        gt.addWidget(QLabel(_("Strength:")), 1, 0)
        self.spn_tstrength = QDoubleSpinBox(); self.spn_tstrength.setRange(0.1, 5.0)
        self.spn_tstrength.setSingleStep(0.1); self.spn_tstrength.setValue(1.0)
        gt.addWidget(self.spn_tstrength, 1, 1)
        self.grp_tang.setVisible(False)
        lv.addWidget(self.grp_tang)

        # ── Groupe MGN ────────────────────────────────────────────────────────
        self.grp_mgn = QGroupBox(_("MGN — Multi-Scale Gaussian Normalization"))
        g = QGridLayout(self.grp_mgn)
        g.addWidget(QLabel(_("Scales:")), 0, 0)
        self.cmb_scales = QComboBox()
        self.cmb_scales.addItems([_(k) for k in SCALE_PRESETS])
        self.cmb_scales.setCurrentIndex(1)
        g.addWidget(self.cmb_scales, 0, 1)
        g.addWidget(QLabel(_("Contrast k:")), 1, 0)
        self.spn_k = QDoubleSpinBox(); self.spn_k.setRange(0.1, 3.0)
        self.spn_k.setSingleStep(0.1); self.spn_k.setValue(0.7)
        g.addWidget(self.spn_k, 1, 1)
        g.addWidget(QLabel(_("Global gamma:")), 2, 0)
        self.spn_gamma = QDoubleSpinBox(); self.spn_gamma.setRange(1.0, 6.0)
        self.spn_gamma.setSingleStep(0.1); self.spn_gamma.setValue(3.2)
        g.addWidget(self.spn_gamma, 2, 1)
        g.addWidget(QLabel(_("Global ↔ detail (h):")), 3, 0)
        self.spn_h = QDoubleSpinBox(); self.spn_h.setRange(0.0, 1.0)
        self.spn_h.setSingleStep(0.05); self.spn_h.setValue(0.7)
        g.addWidget(self.spn_h, 3, 1)
        self.grp_mgn.setVisible(False)
        lv.addWidget(self.grp_mgn)

        # ── Commun ────────────────────────────────────────────────────────────
        grp_com = QGroupBox(_("Common"))
        gco = QGridLayout(grp_com)
        gco.addWidget(QLabel(_("Noise reduction:")), 0, 0)
        self.spn_denoise = QDoubleSpinBox(); self.spn_denoise.setRange(0.0, 10.0)
        self.spn_denoise.setSingleStep(0.5); self.spn_denoise.setValue(2.0)
        self.spn_denoise.setToolTip(_("Noise floor (× estimated σ). 0 = none; higher = less grain in flat areas."))
        gco.addWidget(self.spn_denoise, 0, 1)
        gco.addWidget(QLabel(_("Highlight knee:")), 1, 0)
        self.spn_knee = QDoubleSpinBox(); self.spn_knee.setRange(0.50, 1.0)
        self.spn_knee.setSingleStep(0.05); self.spn_knee.setDecimals(2)
        self.spn_knee.setValue(0.85)
        self.spn_knee.setToolTip(
            _("Soft compression of the highlights instead of clipping.\n"
              "Lower = inner corona less burnt (0.75 removes\n"
              "clipping altogether). 1.00 = old behaviour.\n"
              "No effect in Tangential detail mode (tone already preserved)."))
        gco.addWidget(self.spn_knee, 1, 1)
        gco.addWidget(QLabel(_("Neutralise the corona:")), 2, 0)
        self.spn_neutral = QDoubleSpinBox(); self.spn_neutral.setRange(0.0, 1.0)
        self.spn_neutral.setSingleStep(0.1); self.spn_neutral.setValue(0.0)
        self.spn_neutral.setToolTip(
            _("0 = the image colours are kept (default setting).\n"
              "Beyond that, the corona — physically WHITE — is desaturated while\n"
              "preserving the Hα red: this maximises the saturation CONTRAST with the\n"
              "prominences, but erases any other nuance of the corona.\n"
              "1 = perfectly neutral corona."))
        gco.addWidget(self.spn_neutral, 2, 1)
        self.chk_wb = QCheckBox(_("Remove the colour cast (white balance)"))
        self.chk_wb.setChecked(True)
        self.chk_wb.setToolTip(_("Equalises the channels on the corona, excluding red pixels so as not to whiten the "
                                 "prominences."))
        gco.addWidget(self.chk_wb, 3, 0, 1, 2)
        self.cmb_disc = QComboBox()
        self.cmb_disc.addItem(_("Disc: original image (untouched)"), "orig")
        self.cmb_disc.addItem(_("Disc: at background level"), "fond")
        self.cmb_disc.addItem(_("Disc: pure black"), "noir")
        self.cmb_disc.setToolTip(
            _("What the inside of the lunar disc becomes (sharp edge on the circle).\n"
              "• Original image: the processing applies only outside;\n"
              "  the disc keeps the HDR, with nothing added.\n"
              "• Background level: uniform grey — the Moon is silhouetted.\n"
              "• Pure black: raw behaviour of the radial methods; this\n"
              "  absolute black draws the eye at the expense of the corona."))
        gco.addWidget(self.cmb_disc, 4, 0, 1, 2)
        self.chk_color = QCheckBox(_("Preserve colour"))
        self.chk_color.setChecked(True)
        gco.addWidget(self.chk_color, 5, 0, 1, 2)
        lv.addWidget(grp_com)

        hint = QLabel(_("Centre = click-drag · Shift+wheel = lunar radius · Ctrl+wheel = max radius. "
                        "Tangential = sharpen the radial structures."))
        hint.setWordWrap(True); hint.setStyleSheet("font-size:8pt; color:#888;")
        lv.addWidget(hint)

        lv.addStretch()
        self.btn_apply = QPushButton(_("▶  Apply")); self.btn_apply.setObjectName("BtnGo")
        self.btn_apply.clicked.connect(self._apply)
        lv.addWidget(self.btn_apply)
        self.btn_save = QPushButton(_("Save + load in Siril"))
        self.btn_save.setEnabled(False); self.btn_save.clicked.connect(self._save_load)
        lv.addWidget(self.btn_save)
        self.btn_abort = QPushButton(_("⏹  Stop")); self.btn_abort.setEnabled(False)
        self.btn_abort.setToolTip(_("Interrupts the filter in progress. The response is not\n"
                                    "instantaneous: the filters are vectorised, the stop is\n"
                                    "checked between two operations, not in the middle of one."))
        self.btn_abort.clicked.connect(self._abort)
        lv.addWidget(self.btn_abort)
        h.addWidget(left)

        right = QWidget()
        rv = QVBoxLayout(right); rv.setContentsMargins(0, 0, 0, 0); rv.setSpacing(4)
        self._scene = QGraphicsScene()
        self._view = CenterView(self._scene)
        self._view.pick_enabled = True            # défaut radial : centre utilisé
        self._view.center_at.connect(self._on_center_at)
        self._view.radius_delta.connect(self._on_radius_delta)
        self._view.radius_max_delta.connect(self._on_radius_max_delta)
        rv.addWidget(self._view, stretch=1)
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

        # Détail tangentiel par défaut : c'est lui qui donne les meilleurs
        # résultats ; son centre est repris de l'en-tête.
        # Posé ici, une fois tous les groupes construits : le signal
        # currentIndexChanged déclenche alors _on_method_changed, qui affiche
        # les réglages du tangentiel et le groupe « Centre ».
        self.cmb_method.setCurrentIndex(2)

        self.statusBar().showMessage(_("Loading…"))

    # =========================================================================
    #  Image
    # =========================================================================
    def _load_image(self, path=None):
        self.statusBar().showMessage(_("Loading the image…"))
        self._loader = ImageLoadWorker(self.siril, path if isinstance(path, str) else None)
        self._loader.done.connect(self._on_image)
        self._loader.error.connect(lambda e: self._log(f"✗ {e}"))
        self._loader.start()

    def _open_file(self):
        f, __ = QFileDialog.getOpenFileName(self, _("Open a FITS"), os.getcwd(),
                                           _("FITS (*.fit *.fits *.fts *.FIT *.FITS *.FTS)"))
        if f:
            self._load_image(f)

    def _on_image(self, data, W, H):
        self.data = data
        self.result = None
        self._H, self._W = H, W
        self.btn_save.setEnabled(False)
        self._show(autostretch_display(data))
        kind = _("colour") if data.ndim == 3 else "mono"
        self.lbl_img.setText(_("{W}×{H} px · {kind}").format(W=W, H=H, kind=kind))
        self._log(_("Image {W}×{H} ({kind}) loaded.").format(W=W, H=H, kind=kind))
        if not self._center_from_header():
            self._auto_center()
        bp = getattr(self._loader, "bitpix", None)
        if bp in (8, 16):
            self._log(_("⚠ Image received as 16-bit integers: the faint corona has few levels → possible "
                        "posterisation. Switch Siril to 32 bits (set32bits command) then reload, or open "
                        "FusionHDR's 32-bit FITS directly via “File…”."))

    def _show(self, disp):
        pm = to_pixmap(disp)
        if self._pixitem is None:
            self._pixitem = self._scene.addPixmap(pm)
        else:
            self._pixitem.setPixmap(pm)
        self._scene.setSceneRect(0, 0, pm.width(), pm.height())
        QTimer.singleShot(50, lambda: self._view.fitInView(
            self._scene.sceneRect(), Qt.AspectRatioMode.KeepAspectRatio))
        self._draw_overlay()

    # =========================================================================
    #  Méthode & centre (FNRGF / tangentiel)
    # =========================================================================
    def _on_method_changed(self, idx):
        # 0 = FNRGF, 1 = MGN, 2 = Détail tangentiel
        is_radial = idx in (0, 2)             # méthodes qui exigent le centre
        self.grp_center.setVisible(is_radial)
        self.grp_fnrgf.setVisible(idx == 0)
        self.grp_mgn.setVisible(idx == 1)
        self.grp_tang.setVisible(idx == 2)
        self._view.pick_enabled = is_radial
        self._draw_overlay()

    def _center_from_header(self):
        """Reprend le cercle inscrit dans l'en-tête par EclipseHDR-2-Align. → True si pris.

        C'est la source la plus sûre : il a été mesuré sur la pose brute, au
        moment du recalage. La détection sur cette image-ci échoue souvent —
        elle est déjà traitée, et un « rayon max couronne » y laisse un cercle
        parfait, bien plus net que le limbe, sur lequel l'ajustement se fixe.
        """
        m = getattr(self._loader, "moon", None)
        if not m or self.data is None:
            return False
        cx, cy, r = m
        if not (0 <= cx < self._W and 0 <= cy < self._H and 2 < r < max(self._H, self._W)):
            self._log(_("⚠ Header circle outside the frame ({cx:.0f},{cy:.0f} r={r:.0f}) — image cropped "
                        "since the alignment? Detection started.").format(cx=cx, cy=cy, r=r))
            return False
        self.cx, self.cy = float(cx), float(cy)
        self.spn_lunar.blockSignals(True)
        self.spn_lunar.setValue(int(round(r)))
        self.spn_lunar.blockSignals(False)
        self.lbl_center.setText(_("centre: ({cx:.0f}, {cy:.0f})  ·  header").format(cx=self.cx, cy=self.cy))
        self._log(_("✓ Lunar circle read from the header (EclipseHDR-2-Align): ({cx:.0f}, {cy:.0f}), "
                    "radius {r:.0f} px. No detection needed.").format(cx=self.cx, cy=self.cy, r=r))
        self._draw_overlay()
        return True

    def _auto_center(self):
        if self.data is None:
            return
        lum = self.data if self.data.ndim == 2 else np.mean(self.data, axis=0)
        d = detect_disk(lum)
        if d is not None:
            self.cx, self.cy, r = d
            self.spn_lunar.blockSignals(True)
            self.spn_lunar.setValue(int(round(r)))
            self.spn_lunar.blockSignals(False)
            self._log(_("Centre detected: ({cx:.0f}, {cy:.0f}), radius {r:.0f} px.").format(cx=self.cx, cy=self.cy, r=r))
        else:
            self.cx, self.cy = self._W / 2.0, self._H / 2.0
            self._log(_("⚠ Disc not detected — centre placed in the middle. Adjust with click-drag and "
                        "Shift+wheel, or better: run the HDR through Align ☾ then FusionHDR again, which "
                        "write the circle to the header."))
        self.lbl_center.setText(_("centre: ({cx:.0f}, {cy:.0f})").format(cx=self.cx, cy=self.cy))
        self._draw_overlay()

    def _on_center_at(self, sx, sy):
        if self.data is None:
            return
        self.cx = float(sx); self.cy = float(self._H - 1 - sy)
        self.lbl_center.setText(_("centre: ({cx:.0f}, {cy:.0f})").format(cx=self.cx, cy=self.cy))
        self._draw_overlay()

    def _on_radius_delta(self, direction):
        step = max(1, int(self.spn_lunar.value() * 0.03))
        self.spn_lunar.setValue(self.spn_lunar.value() + direction * step)

    def _on_radius_max_delta(self, direction):
        cur = self.spn_rmax.value()
        if cur == 0:                      # premier cran : démarre à une valeur visible
            if direction < 0:
                return
            cur = max(int(self.spn_lunar.value() * 2.5),
                      int(min(self._W, self._H) * 0.4), 50)
            self.spn_rmax.setValue(cur)
            return
        step = max(5, int(cur * 0.03))
        self.spn_rmax.setValue(max(0, cur + direction * step))

    def _draw_overlay(self):
        for it in self._overlay:
            self._scene.removeItem(it)
        self._overlay.clear()
        if self.data is None or self.cmb_method.currentIndex() not in (0, 2):
            return
        sx = self.cx; sy = self._H - 1 - self.cy
        pen = QPen(QColor("#ff3333")); pen.setCosmetic(True); pen.setWidth(2)
        L = 12
        self._overlay.append(self._scene.addLine(sx - L, sy, sx + L, sy, pen))
        self._overlay.append(self._scene.addLine(sx, sy - L, sx, sy + L, pen))
        lr = self.spn_lunar.value()
        if lr > 0:
            penc = QPen(QColor("#33aaff")); penc.setCosmetic(True); penc.setWidth(2)
            self._overlay.append(self._scene.addEllipse(sx - lr, sy - lr, 2*lr, 2*lr, penc))
        rm = self.spn_rmax.value()
        if rm > 0:
            penm = QPen(QColor("#ffaa33")); penm.setCosmetic(True); penm.setWidth(2)
            penm.setStyle(Qt.PenStyle.DashLine)
            self._overlay.append(self._scene.addEllipse(sx - rm, sy - rm, 2*rm, 2*rm, penm))

    # =========================================================================
    #  Traitement
    # =========================================================================
    def _apply(self):
        if self.data is None:
            self._log(_("No image."))
            return
        method = ("fnrgf", "mgn", "tangential")[self.cmb_method.currentIndex()]
        params = {
            "method":  method,
            "denoise": self.spn_denoise.value(),
            "knee":    self.spn_knee.value(),
            "neutral":    self.spn_neutral.value(),
            "neutral_wb": self.chk_wb.isChecked(),
            "disc_mode":  self.cmb_disc.currentData(),
            "color":   self.chk_color.isChecked(),
            # MGN
            "scales": list(SCALE_PRESETS.values())[self.cmb_scales.currentIndex()],
            "k":      self.spn_k.value(),
            "gamma":  self.spn_gamma.value(),
            "h":      self.spn_h.value(),
            # FNRGF / tangentiel
            "cx": self.cx, "cy": self.cy,
            "lunar_r": float(self.spn_lunar.value()),
            "order":   self.spn_order.value(),
            "smooth":  self.spn_rsmooth.value(),
            "rmax":    float(self.spn_rmax.value()),
            # tangentiel
            "arc":      self.spn_arc.value(),
            "strength": self.spn_tstrength.value(),
        }
        self.btn_apply.setEnabled(False)
        self.btn_save.setEnabled(False)
        self.prog.setValue(0)
        if method == "fnrgf":
            self._log(_("━━ FNRGF (centre {cx:.0f},{cy:.0f}, radius {v2}, order {v3}, smoothing {v4:.0f})").format(cx=self.cx, cy=self.cy, v2=self.spn_lunar.value(), v3=self.spn_order.value(), v4=self.spn_rsmooth.value()))
        elif method == "tangential":
            self._log(_("━━ Tangential detail (centre {cx:.0f},{cy:.0f}, arc {v2:.0f}°, strength {v3:.1f})").format(cx=self.cx, cy=self.cy, v2=self.spn_arc.value(), v3=self.spn_tstrength.value()))
        else:
            self._log(_("━━ MGN (scales {v0}, k={k:.2g}, γ={gamma:.2g}, h={h:.2g})").format(v0=self.cmb_scales.currentText(), k=params['k'], gamma=params['gamma'], h=params['h']))
        self.btn_abort.setEnabled(True)
        self._worker = CoronaWorker(self.data, params)
        self._worker.progress.connect(lambda v, m: (self.prog.setValue(v), self._log(m)))
        self._worker.done.connect(self._on_done)
        self._worker.error.connect(lambda e: self._log(f"✗ {e}"))
        # `finished` part dans tous les cas (fin, erreur, arrêt) : c'est lui qui
        # rend la main, sinon un arrêt laisserait « Appliquer » grisé.
        self._worker.finished.connect(self._on_worker_finished)
        self._worker.start()

    def _abort(self):
        if self._worker and self._worker.isRunning():
            self._worker.abort()
            self.btn_abort.setEnabled(False)
            self._log(_("⏹ Stop requested — finishing the current operation…"))

    def _on_worker_finished(self):
        self.btn_apply.setEnabled(True)
        self.btn_abort.setEnabled(False)
        if self._worker is not None and getattr(self._worker, "_abort", False):
            self.prog.setValue(0)
            self._log(_("⏹ Processing interrupted — the previous image is kept."))

    def _on_done(self, result):
        self.result = result
        self.btn_apply.setEnabled(True)
        self.btn_save.setEnabled(True)
        self._show(autostretch_display(result))
        self._log(_("✓ Processing applied. Adjust or save (then GHS in Siril)."))

    def _save_load(self):
        if self.result is None:
            return
        default = str(Path(os.getcwd()) / "corona.fit")   # répertoire de travail de Siril
        f, __ = QFileDialog.getSaveFileName(self, _("Save"), default, _("FITS (*.fit *.fits)"))
        if not f:
            return
        try:
            save_fits(self.result, f)
            self._log(_("✓ Saved: {f}").format(f=f))
            try:
                self.siril.cmd(f'load "{Path(f).with_suffix("")}"')   # guillemets : espaces
                self.siril.log(_("Corona — result loaded: {name}").format(name=Path(f).name))
                self._log(_("✓ Loaded in Siril."))
            except Exception:
                self._log(_("✓ Saved (load it manually)."))
        except Exception as e:
            self._log(f"✗ {e}")

    # =========================================================================
    def _log(self, msg):
        # même présentation que EclipseHDR-2-Align : texte échappé, alertes en gras
        weight = "bold" if msg.lstrip().startswith(("⚠", "✗")) else "normal"
        self.log.append(f'<div style="white-space:pre-wrap; font-weight:{weight}">'
                        f'{html.escape(msg)}</div>')
        self.log.ensureCursorVisible()
        self.statusBar().showMessage(msg)

    def closeEvent(self, event):
        # On ne détruit JAMAIS la fenêtre avec un thread encore vivant derrière
        # elle. On demande l'arrêt, on masque tout de suite pour que la
        # fermeture paraisse immédiate, puis on attend la fin réelle.
        #
        # L'attente n'est pas nulle : les filtres sont vectorisés et l'arrêt
        # n'est examiné qu'entre deux opérations (voir `_ck`). Elle vaut donc
        # l'opération en cours, là où il fallait avant subir le filtre entier
        # (11 à 34 s à 45 Mpx mesurés).
        busy = [w for w in (self._loader, self._worker) if w and w.isRunning()]
        if busy:
            for w in busy:
                if hasattr(w, "abort"):
                    w.abort()
            self.hide()
            for w in busy:
                w.wait()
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
    "MGN — scale {sgm:g} px":
        "MGN — échelle {sgm:g} px",
    "FNRGF — azimuthal Fourier series…":
        "FNRGF — séries de Fourier azimutales…",
    "FNRGF — done.":
        "FNRGF — fini.",
    "Tangential detail — polar space…":
        "Détail tangentiel — espace polaire…",
    "Tangential detail — done.":
        "Détail tangentiel — fini.",
    "Neutralising the corona…":
        "Neutralisation de la couronne…",
    "Corona neutralised (R/G/B balance ×{v0:.3f}/{v1:.3f}/{v2:.3f}).":
        "Couronne neutralisée (balance R/V/B ×{v0:.3f}/{v1:.3f}/{v2:.3f}).",
    "Normalising…":
        "Normalisation…",
    "Lunar disc brought back to the sky-background level ({lvl:.4f}).":
        "Disque lunaire ramené au niveau du fond de ciel ({lvl:.4f}).",
    "Lunar disc left as is (original image).":
        "Disque lunaire laissé tel quel (image d'origine).",
    "Done.":
        "Terminé.",
    "Fit image to window":
        "Ajuster l'image à la fenêtre",
    "Actual size: one image pixel = one screen pixel":
        "Taille réelle : un pixel image = un pixel écran",
    "Zoom in":
        "Zoom avant",
    "Zoom out":
        "Zoom arrière",
    "EclipseHDR 4 · Corona — tangential detail — v{VERSION}":
        "EclipseHDR 4 · Corona — détail tangentiel — v{VERSION}",
    "⟳ Siril image":
        "⟳ Image Siril",
    "File…":
        "Fichier…",
    "Method:":
        "Méthode :",
    "FNRGF (adjustable)":
        "FNRGF (réglable)",
    "MGN (multi-scale)":
        "MGN (multi-échelle)",
    "Tangential detail (ACHF)":
        "Détail tangentiel (ACHF)",
    "Centre — FNRGF / tangential":
        "Centre — FNRGF / tangentiel",
    "◎ Detect the centre":
        "◎ Détecter le centre",
    "First reads the circle written to the header by EclipseHDR-2-Align (via FusionHDR); failing that, detects it on the image.":
        "Reprend d'abord le cercle inscrit dans l'en-tête par EclipseHDR-2-Align (via FusionHDR) ; à défaut, le détecte sur l'image.",
    "centre: —":
        "centre : —",
    "Lunar radius (px):":
        "Rayon lunaire (px) :",
    "Max corona radius (px):":
        "Rayon max couronne (px) :",
    "0 = no limit. Otherwise everything beyond this radius goes black (removes the noisy corners).":
        "0 = pas de limite. Sinon, tout au-delà de ce rayon passe en noir (supprime les coins bruités).",
    "FNRGF — azimuthal Fourier series":
        "FNRGF — séries de Fourier azimutales",
    "Fourier order:":
        "Ordre Fourier :",
    "Low (2–4) = large structures, natural look; high (12–20) = very flattened, fine detail, removes the lobes.":
        "Faible (2–4) = grandes structures, rendu naturel ; élevé (12–20) = très aplati, détail fin, supprime les lobes.",
    "Radial smoothing:":
        "Lissage radial :",
    "Tangential detail — simplified ACHF":
        "Détail tangentiel — ACHF simplifié",
    "Blur arc (°):":
        "Arc de flou (°) :",
    "Arc length of the circular blur. Small = fine detail; large = wide radial structures.":
        "Longueur d'arc du flou circulaire. Petit = détail fin ; grand = structures radiales larges.",
    "Strength:":
        "Force :",
    "Scales:":
        "Échelles :",
    "Contrast k:":
        "Contraste k :",
    "Global gamma:":
        "Gamma global :",
    "Global ↔ detail (h):":
        "Global ↔ détail (h) :",
    "Common":
        "Commun",
    "Noise reduction:":
        "Réduction du bruit :",
    "Noise floor (× estimated σ). 0 = none; higher = less grain in flat areas.":
        "Plancher de bruit (× σ estimé). 0 = aucun ; plus haut = moins de grain dans les zones plates.",
    "Highlight knee:":
        "Coude hautes lumières :",
    "Soft compression of the highlights instead of clipping.\nLower = inner corona less burnt (0.75 removes\nclipping altogether). 1.00 = old behaviour.\nNo effect in Tangential detail mode (tone already preserved).":
        "Compression douce des hautes lumières au lieu de l'écrêtage.\nPlus bas = couronne interne moins cramée (0,75 supprime\ntotalement l'écrêtage). 1,00 = ancien comportement.\nSans effet en mode Détail tangentiel (tonalité déjà préservée).",
    "Neutralise the corona:":
        "Neutraliser la couronne :",
    "0 = the image colours are kept (default setting).\nBeyond that, the corona — physically WHITE — is desaturated while\npreserving the Hα red: this maximises the saturation CONTRAST with the\nprominences, but erases any other nuance of the corona.\n1 = perfectly neutral corona.":
        "0 = les couleurs de l'image sont conservées (réglage par défaut).\nAu-delà, on désature la couronne, physiquement BLANCHE, en préservant\nle rouge Hα : cela maximise le RAPPORT de saturation avec les\nprotubérances, mais efface toute autre nuance de la couronne.\n1 = couronne parfaitement neutre.",
    "Remove the colour cast (white balance)":
        "Retirer la dominante (balance des blancs)",
    "Equalises the channels on the corona, excluding red pixels so as not to whiten the prominences.":
        "Égalise les canaux sur la couronne, en excluant les pixels rouges pour ne pas blanchir les protubérances.",
    "Disc: original image (untouched)":
        "Disque : image d'origine (non traité)",
    "Disc: at background level":
        "Disque : au niveau du fond",
    "Disc: pure black":
        "Disque : noir pur",
    "What the inside of the lunar disc becomes (sharp edge on the circle).\n• Original image: the processing applies only outside;\n  the disc keeps the HDR, with nothing added.\n• Background level: uniform grey — the Moon is silhouetted.\n• Pure black: raw behaviour of the radial methods; this\n  absolute black draws the eye at the expense of the corona.":
        "Ce que devient l'intérieur du disque lunaire (bord net sur le cercle).\n• Image d'origine : le traitement ne s'applique qu'à l'extérieur ;\n  le disque garde le HDR, sans rien d'ajouté.\n• Au niveau du fond : gris uniforme — la Lune est silhouettée.\n• Noir pur : comportement brut des méthodes radiales ; ce noir\n  absolu capte le regard au détriment de la couronne.",
    "Preserve colour":
        "Préserver la couleur",
    "Centre = click-drag · Shift+wheel = lunar radius · Ctrl+wheel = max radius. Tangential = sharpen the radial structures.":
        "Centre = clic-glissé · Maj+molette = rayon lunaire · Ctrl+molette = rayon max. Tangentiel = affûter les structures radiales.",
    "▶  Apply":
        "▶  Appliquer",
    "Save + load in Siril":
        "Enregistrer + charger dans Siril",
    "⏹  Stop":
        "⏹  Arrêter",
    "Interrupts the filter in progress. The response is not\ninstantaneous: the filters are vectorised, the stop is\nchecked between two operations, not in the middle of one.":
        "Interrompt le filtre en cours. La réponse n'est pas\ninstantanée : les filtres sont vectorisés, l'arrêt est\nexaminé entre deux opérations, pas au milieu de l'une.",
    "Loading…":
        "Chargement…",
    "Loading the image…":
        "Chargement de l'image…",
    "Open a FITS":
        "Ouvrir un FITS",
    "colour":
        "couleur",
    "Image {W}×{H} ({kind}) loaded.":
        "Image {W}×{H} ({kind}) chargée.",
    "⚠ Image received as 16-bit integers: the faint corona has few levels → possible posterisation. Switch Siril to 32 bits (set32bits command) then reload, or open FusionHDR's 32-bit FITS directly via “File…”.":
        "⚠ Image reçue en entiers 16 bits : la couronne faible n'a que peu de niveaux → postérisation possible. Passez Siril en 32 bits (commande set32bits) puis rechargez, ou ouvrez directement le FITS 32 bits de FusionHDR via « Fichier… ».",
    "⚠ Header circle outside the frame ({cx:.0f},{cy:.0f} r={r:.0f}) — image cropped since the alignment? Detection started.":
        "⚠ Cercle de l'en-tête hors cadre ({cx:.0f},{cy:.0f} r={r:.0f}) — image recadrée depuis l'alignement ? Détection lancée.",
    "centre: ({cx:.0f}, {cy:.0f})  ·  header":
        "centre : ({cx:.0f}, {cy:.0f})  ·  en-tête",
    "✓ Lunar circle read from the header (EclipseHDR-2-Align): ({cx:.0f}, {cy:.0f}), radius {r:.0f} px. No detection needed.":
        "✓ Cercle lunaire lu dans l'en-tête (EclipseHDR-2-Align) : ({cx:.0f}, {cy:.0f}), rayon {r:.0f} px. Aucune détection nécessaire.",
    "Centre detected: ({cx:.0f}, {cy:.0f}), radius {r:.0f} px.":
        "Centre détecté : ({cx:.0f}, {cy:.0f}), rayon {r:.0f} px.",
    "⚠ Disc not detected — centre placed in the middle. Adjust with click-drag and Shift+wheel, or better: run the HDR through Align ☾ then FusionHDR again, which write the circle to the header.":
        "⚠ Disque non détecté — centre placé au milieu. Ajustez au clic-glissé et Maj+molette, ou mieux : refaites passer le HDR par Align ☾ puis FusionHDR, qui inscrivent le cercle dans l'en-tête.",
    "centre: ({cx:.0f}, {cy:.0f})":
        "centre : ({cx:.0f}, {cy:.0f})",
    "No image.":
        "Aucune image.",
    "━━ FNRGF (centre {cx:.0f},{cy:.0f}, radius {v2}, order {v3}, smoothing {v4:.0f})":
        "━━ FNRGF (centre {cx:.0f},{cy:.0f}, rayon {v2}, ordre {v3}, lissage {v4:.0f})",
    "━━ Tangential detail (centre {cx:.0f},{cy:.0f}, arc {v2:.0f}°, strength {v3:.1f})":
        "━━ Détail tangentiel (centre {cx:.0f},{cy:.0f}, arc {v2:.0f}°, force {v3:.1f})",
    "━━ MGN (scales {v0}, k={k:.2g}, γ={gamma:.2g}, h={h:.2g})":
        "━━ MGN (échelles {v0}, k={k:.2g}, γ={gamma:.2g}, h={h:.2g})",
    "⏹ Stop requested — finishing the current operation…":
        "⏹ Arrêt demandé — fin de l'opération en cours…",
    "⏹ Processing interrupted — the previous image is kept.":
        "⏹ Traitement interrompu — l'image précédente est conservée.",
    "✓ Processing applied. Adjust or save (then GHS in Siril).":
        "✓ Traitement appliqué. Ajustez ou enregistrez (puis GHS dans Siril).",
    "Save":
        "Enregistrer",
    "✓ Saved: {f}":
        "✓ Enregistré : {f}",
    "Corona — result loaded: {name}":
        "Corona — résultat chargé : {name}",
    "✓ Loaded in Siril.":
        "✓ Chargé dans Siril.",
    "✓ Saved (load it manually).":
        "✓ Enregistré (chargez-le manuellement).",
    "Fine (tight detail)":
        "Fin (détail serré)",
    "Standard":
        "Standard",
    "Wide (large structures)":
        "Large (grandes structures)",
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
    win = CoronaWindow(siril)
    win.show()
    app.exec()


if __name__ == "__main__":
    main()
