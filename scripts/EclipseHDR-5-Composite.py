##############################################
# EclipseHDR-5-Composite — couches expérimentales
# Lune (clair de Terre) · Protubérances · Étoiles
# Version 0.1.0 — outil exploratoire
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
# Composition ASSUMÉE comme esthétique (plus radiométrique) : on injecte
# dans le HDR des couches issues des poses alignées, chacune avec son
# niveau relatif. C'est la méthode des grands composites d'éclipse
# (lumière cendrée dans le disque, protubérances colorées, étoiles).
#
# Crédits
# -------
#   • Détection du disque : Otsu + composante sombre enclose (cf. Corona)
#   • Interface : PyQt6 / conventions VeraLux

"""
EclipseHDR-5-Composite — ajoute au HDR fusionné trois couches optionnelles :

☾ Lune (clair de Terre)
    Empilement médian des N poses les PLUS LONGUES restreint au disque
    lunaire (les poses sont alignées sur la Lune → empilement net), avec
    retrait du halo interne (diffusion de la couronne qui déborde sur le
    bord du disque). Niveau réglable en % de la couronne interne.

🔥 Protubérances
    Anneau au limbe pris des N poses les PLUS COURTES (non saturées là),
    couleur préservée. Évite les protubérances cramées en blanc.

🌟 Couronne interne (pose de référence)
    Une pose choisie à la main, qui rend bien la couronne proche du limbe,
    est superposée au résultat de Corona. Son propre contenu fait le masque :
    fenêtre radiale à partir du limbe, zones saturées exclues, signal
    au-dessus du bruit, et seuil de luminosité (le sombre n'est pas repris). Sa luminance est recalée rayon par rayon sur la base :
    on lui emprunte la structure et la couleur, pas le niveau.

✶ Étoiles
    Détection de sources ponctuelles (DoG + seuil kσ + forme PSF) sur
    l'empilement des poses longues, HORS de la couronne, avec option de
    confirmation croisée (présence dans deux demi-empilements) pour
    éliminer les pics de bruit. Rehaussement local uniquement.

Entrées : le HDR (image courante de Siril ou fichier) + les poses
alignées (celles données à FusionHDR, avec EXPTIME dans les en-têtes).
Sortie : FITS 32 bits linéaire, à finir au GHS dans Siril.
"""

import sys
import os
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
                           binary_closing, maximum_filter)

from PyQt6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QGridLayout,
    QLabel, QPushButton, QCheckBox, QSpinBox, QDoubleSpinBox, QProgressBar,
    QTextEdit, QFileDialog, QGroupBox, QGraphicsView, QGraphicsScene,
    QScrollArea, QFrame, QComboBox, QTableWidget, QTableWidgetItem, QHeaderView, QAbstractItemView
)
from PyQt6.QtCore import Qt, QThread, pyqtSignal, QTimer
from PyQt6.QtGui import QImage, QPixmap, QPainter, QColor, QPen

VERSION = "0.1.0"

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
QSpinBox, QDoubleSpinBox { background:#1e1e1e; border:1px solid #555;
                            border-radius:3px; padding:2px 4px; color:#d4d4d4; }
QCheckBox::indicator { width:14px; height:14px; border:1px solid #666;
                        border-radius:2px; background:#1e1e1e; }
QCheckBox::indicator:checked { background:#4caf50; border-color:#4caf50; }
QGroupBox::indicator { width:14px; height:14px; border:1px solid #888;
                       border-radius:2px; background:#1e1e1e; }
QGroupBox::indicator:checked { background:#4caf50; border-color:#4caf50; }
QSpinBox:disabled, QDoubleSpinBox:disabled, QComboBox:disabled
                   { background:#252525; color:#666; border:1px solid #3a3a3a; }
QLabel:disabled, QCheckBox:disabled { color:#666; }
QGroupBox { border:1px solid #555; border-radius:4px;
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


def table_height_for(table, n_rows):
    """Hauteur d'une table montrant `n_rows` lignes pleines, en-tête et cadre compris.

    Calculée sur les métriques réelles du widget, jamais fixée en pixels : la
    hauteur d'une ligne suit la police et la densité d'affichage du système,
    donc une constante juste sur un écran serait fausse sur un autre.
    """
    rh = table.verticalHeader().defaultSectionSize()
    hh = table.horizontalHeader().sizeHint().height()
    return hh + n_rows * rh + 2 * table.frameWidth()

FITS_EXT = {".fit", ".fits", ".fts"}


# ── FITS / affichage ──────────────────────────────────────────────────────────
def load_fits(path):
    """FITS → (data float32 valeurs d'origine, header). Couleur → (C,H,W)."""
    with fits.open(path) as hdul:
        hdr = hdul[0].header
        data = hdul[0].data.astype(np.float32)
    if data.ndim == 3 and data.shape[2] in (3, 4) and data.shape[0] not in (3, 4):
        data = data.transpose(2, 0, 1)
    if data.ndim == 3 and data.shape[0] == 4:
        data = data[:3]
    return data, hdr

def get_exptime(hdr):
    for k in ("EXPTIME", "EXPOSURE", "EXPO"):
        if k in hdr:
            try:
                v = float(hdr[k])
                if v > 0:
                    return v
            except Exception:
                pass
    return 0.0

def to_lum(d):
    return d if d.ndim == 2 else d.mean(axis=0)

def save_fits(data, path):
    fits.PrimaryHDU(np.asarray(data, dtype=np.float32)).writeto(path, overwrite=True)

def _mtf(x, m, lo, hi):
    dist = hi - lo
    if dist < 1e-9:
        return np.where(x > lo, 1.0, 0.0).astype(np.float32)
    xp = np.clip((x - lo) / dist, 0.0, 1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        y = ((m - 1.0) * xp) / ((2.0 * m - 1.0) * xp - m)
    return np.nan_to_num(y, nan=0.0, posinf=1.0, neginf=0.0).astype(np.float32)

def autostretch_display(data):
    chans = [data] if data.ndim == 2 else [data[i] for i in range(data.shape[0])]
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

def smoothstep(lo, hi, x):
    t = np.clip((x - lo) / max(hi - lo, 1e-9), 0.0, 1.0)
    return t * t * (3.0 - 2.0 * t)


# ── Détection du disque lunaire — détecteur ADAPTATIF (repris de EclipseHDR-2-Align)
#    Disque sombre enclos par la couronne → centroïde (le plus précis).
#    Sinon (couronne faible dans une direction, le disque « fuit » vers le
#    fond) → ajustement du limbe par RANSAC + Kåsa, qui n'exige qu'un ARC.
#    L'ancien détecteur n'avait que le premier cas et abandonnait souvent.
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


def detect_disk(lum):
    """→ (cx, cy, r) ou None. Conserve la signature d'origine."""
    res = detect_moon(lum)
    return None if res is None else (res[0], res[1], res[2])


# ══════════════════════════════════════════════════════════════════════════════
#  Cœur des couches (fonctions pures, testables hors Qt)
# ══════════════════════════════════════════════════════════════════════════════
class Aborted(Exception):
    """Interruption demandée par l'utilisateur — ce n'est PAS une erreur.

    Levée par `_ck()`, remontée jusqu'au worker qui termine en silence : aucun
    composite partiel n'est publié. Une composition inachevée ressemble à une
    image valable et serait enregistrée comme telle par erreur."""


def _ck(abort):
    """Point de contrôle d'interruption.

    La composition est une suite d'une quinzaine d'étapes (empilement, couche
    Lune, protubérances, étoiles, neutralisation, disque), chacune jalonnée
    par un `progress`. On contrôle l'arrêt entre elles, et à chaque pose dans
    l'empilement — qui est la phase la plus longue, puisqu'elle lit un FITS
    par pose. Les étapes elles-mêmes sont vectorisées : on ne peut pas sortir
    du milieu d'un appel numpy, donc le délai de réponse vaut l'étape en
    cours, pas zéro."""
    if abort is not None and abort():
        raise Aborted()


def median_stack_radiance(paths_exps, abort=None):
    """Empilement MÉDIAN des radiances (valeur/EXPTIME) d'une liste de poses.
    Retourne (stack, shape) — mono (H,W) ou couleur (C,H,W)."""
    rads = []
    shape = None
    for p, e in paths_exps:
        _ck(abort)                     # une itération = un FITS lu du disque
        d, __ = load_fits(p)
        if shape is None:
            shape = d.shape
        if d.shape != shape:
            raise ValueError(_("different dimensions: {name}").format(name=Path(p).name))
        rads.append(d / max(e, 1e-9))
    return np.median(np.stack(rads), axis=0).astype(np.float32)


def remove_inner_halo(layer, cx, cy, R):
    """Retire, À L'INTÉRIEUR du disque, la composante radiale montante vers le
    limbe (diffusion de la couronne qui déborde). Le piédestal de lumière
    cendrée (plat) et les mers (albédo) sont conservés. Par canal."""
    chans = [layer] if layer.ndim == 2 else [layer[i] for i in range(layer.shape[0])]
    H, W = chans[0].shape
    yy, xx = np.indices((H, W)).astype(np.float32)
    r = np.hypot(xx - cx, yy - cy)
    inside = r < R
    nb = max(int(R) + 1, 2)
    ri = np.clip(r.astype(np.int32), 0, nb - 1)
    idx = ri[inside].ravel()
    out = []
    for c in chans:
        vals = c[inside].ravel().astype(np.float64)
        cnt = np.bincount(idx, minlength=nb).astype(np.float64)
        ssum = np.bincount(idx, weights=vals, minlength=nb)
        good = cnt > 0
        prof = np.zeros(nb)
        prof[good] = ssum[good] / cnt[good]
        if good.sum() >= 2:
            ai = np.arange(nb)
            prof = np.interp(ai, ai[good], prof[good])
        prof = gaussian_filter1d(prof, 3.0)
        inner = float(np.median(prof[: max(int(0.5 * R), 1)]))   # piédestal cendré
        halo = np.maximum(prof - inner, 0.0)                     # excès montant au limbe
        corr = halo[ri].astype(np.float32)
        cc = c.copy()
        cc[inside] = np.maximum(c[inside] - corr[inside], 0.0)
        out.append(cc)
    return out[0] if layer.ndim == 2 else np.stack(out)


def blend_moon(base, layer, cx, cy, R, level_frac):
    """Injecte la couche disque dans base, bord doux à l'intérieur du limbe.
    level_frac : médiane du disque amenée à level_frac × P99,9(base)."""
    H, W = (base.shape[-2], base.shape[-1])
    yy, xx = np.indices((H, W)).astype(np.float32)
    r = np.hypot(xx - cx, yy - cy)
    w = 1.0 - smoothstep(max(R - 12.0, 0.0), max(R - 3.0, 1.0), r)   # 1 au centre → 0 au limbe
    lum_l = to_lum(layer)
    inside = r < 0.8 * R
    ref_l = float(np.percentile(lum_l[inside], 90.0)) if inside.any() else 0.0
    ref_b = float(np.percentile(to_lum(base), 99.9))
    gain = (level_frac * ref_b / ref_l) if ref_l > 1e-12 else 0.0
    lay = layer * gain
    if base.ndim == 3 and lay.ndim == 2:
        lay = np.stack([lay] * base.shape[0])
    if base.ndim == 3:
        w = w[None, :, :]
    return (base * (1.0 - w) + lay * w).astype(np.float32), gain


def _recolor_clipped(pose, clipped, w_sat, w_r, bg, top):
    """Rend leur COULEUR aux cœurs saturés de la pose (blanc écrêté).

    Le cœur d'une protubérance saturé sur les trois canaux est blanc dans la
    pose : l'information de teinte y est perdue, alors que la protubérance est
    rouge (Hα). On la reprend des pixels NON saturés voisins : rapports de
    canaux normalisés par le plus fort, propagés vers l'intérieur par
    convolution normalisée à échelles croissantes (3 → 45 px). Le canal le plus
    fort est remis au plafond de la pose, la teinte est celle du pourtour.
    Un cœur dont le pourtour est NEUTRE (couronne blanche écrêtée) reste
    blanc : son poids de masque reste ~0 et la base est conservée.
    Retourne (pose, w_sat, nombre de pixels recolorés)."""
    H, W = clipped.shape
    zone = (w_sat < 0.5) & (w_r > 0.05)
    if not zone.any():
        return pose, w_sat, 0
    ys, xs = np.where(zone)
    pad = 60
    y0, y1 = max(int(ys.min()) - pad, 0), min(int(ys.max()) + pad + 1, H)
    x0, x1 = max(int(xs.min()) - pad, 0), min(int(xs.max()) + pad + 1, W)
    sub = pose[:, y0:y1, x0:x1]
    big = (w_sat[y0:y1, x0:x1] < 0.5)                  # saturé + marge
    clp = clipped[y0:y1, x0:x1]
    pc = np.maximum(sub - bg, 0.0)
    mxs = pc.max(axis=0)
    Vf = ((~big) & (mxs > 0)).astype(np.float32)       # pixels non saturés, avec signal
    ch = pc / np.maximum(mxs, 1e-12)[None, :, :]
    filled = np.zeros_like(ch)
    got = np.zeros(big.shape, bool)
    for sg in (3.0, 8.0, 20.0, 45.0):
        den = gaussian_filter(Vf, sg)
        ok = (den > 0.05) & ~got & big
        if not ok.any():
            continue
        for k in range(3):
            filled[k][ok] = gaussian_filter(ch[k] * Vf, sg)[ok] / den[ok]
        got |= ok
        if bool(got[big].all()):
            break
    fm = filled.max(axis=0)
    sat_f = (fm - filled.min(axis=0)) / np.maximum(fm, 1e-9)
    w_col = (smoothstep(0.12, 0.35, sat_f) * got).astype(np.float32)
    fn = filled / np.maximum(fm, 1e-9)[None, :, :]
    new_pose = pose.copy()
    fix = clp & got
    for k in range(3):
        blk = new_pose[k, y0:y1, x0:x1]
        blk[fix] = bg + (top - bg) * fn[k][fix]
    new_w = w_sat.copy()
    wblk = new_w[y0:y1, x0:x1]
    wblk[big] = w_col[big]
    return new_pose, new_w, int((fix & (w_col > 0.5)).sum())


def blend_reference(base, pose, cx, cy, R, reach_frac, opacity=1.0, lum_thr=0.10):
    """Superpose à `base` (typiquement le résultat de Corona) la couronne interne
    d'une pose de référence, avec un masque tiré de la pose elle-même.

    Masque = fenêtre radiale (du limbe jusqu'à R·(1 + reach_frac), bords doux)
           × validité (pas de zone saturée de la pose)
           × signal (au-dessus du bruit, pour ne pas coller du grain)
           × luminosité : seul ce qui est assez LUMINEUX dans la pose est repris.
             `lum_thr` est un seuil en fraction du maximum de la pose dans la
             fenêtre (P99,5) ; transition douce de 0,5 à 1,5 × le seuil. Le noir
             et le sombre de la pose n'écrasent donc jamais la base.
    Le niveau est recalé RAYON PAR RAYON : à chaque rayon, la pose est
    multipliée par le rapport (somme de la base) / (somme de la pose) sur les
    pixels valides. On emprunte donc à la pose sa structure et sa couleur,
    mais pas son niveau : aucun saut de luminosité aux bords du masque.
    Retourne (image, info) — info = couverture du masque ou None si rien."""
    lum = to_lum(pose).astype(np.float32)
    H, W = lum.shape
    yy, xx = np.indices((H, W)).astype(np.float32)
    r = np.hypot(xx - cx, yy - cy)
    reach = max(float(reach_frac) * R, 4.0)
    feather = max(0.5 * reach, 4.0)
    w_r = smoothstep(R - 2.0, R + 1.0, r) * (1.0 - smoothstep(R + reach - feather,
                                                              R + reach, r))
    # zones saturées de la pose : plateau au maximum, écarté avec une marge
    # Saturé = TOUS les canaux au plafond (blanc écrêté : aucune information).
    # Un canal seul écrêté, typiquement le rouge d'une protubérance Hα, laisse
    # une couleur exploitable : ces pixels-là sont justement ceux qu'on veut.
    mx = pose if pose.ndim == 2 else pose.max(axis=0)
    mn = pose if pose.ndim == 2 else pose.min(axis=0)
    top = float(mx.max())
    clipped = (mn >= 0.995 * top)
    if int(clipped.sum()) > 30:
        w_sat = 1.0 - np.clip(gaussian_filter(clipped.astype(np.float32), 2.0) * 4.0,
                              0.0, 1.0)
    else:
        w_sat = np.ones_like(lum)
    far = r > R + reach
    bg = float(np.percentile(lum[far], 5.0)) if far.any() else float(np.percentile(lum, 5.0))
    # cœurs saturés : on leur rend la couleur de leur pourtour (voir plus haut)
    w_sat0 = w_sat
    recol = 0
    if pose.ndim == 3 and int(clipped.sum()) > 30:
        pose, w_sat, recol = _recolor_clipped(pose, clipped, w_sat0, w_r, bg, top)
    # signal au-dessus du bruit (mesuré après le même lissage que le signal)
    noise = 1.4826 * float(np.median(np.abs((lum - gaussian_filter(lum, 1.0))
                                            - np.median(lum - gaussian_filter(lum, 1.0)))))
    sm = gaussian_filter(lum, 2.0) - bg
    sig_sm = max(noise / (2.0 * 2.0 * np.sqrt(np.pi)), 1e-9)
    w_sig = smoothstep(4.0 * sig_sm, 12.0 * sig_sm, sm)
    # luminosité relative au plus lumineux de la pose dans la fenêtre non saturée
    win = (w_r > 0.5) & (w_sat0 > 0.5)
    ref = float(np.percentile(sm[win], 99.5)) if win.any() else 0.0
    if lum_thr > 1e-6 and ref > 1e-12:
        sm1 = gaussian_filter(lum, 1.5) - bg
        w_lum = smoothstep(0.5 * lum_thr, 1.5 * lum_thr, sm1 / ref)
    else:
        w_lum = np.ones_like(lum)
    M = (w_r * w_sat * w_sig * w_lum).astype(np.float32)
    valid = (w_r > 0.5) & (w_sat0 > 0.5) & (w_sig > 0.5) & (w_lum > 0.5)
    if int(valid.sum()) < 200:
        return base.astype(np.float32), None
    # niveau radial : rapport des sommes base / pose, lissé
    lb = to_lum(base).astype(np.float64)
    lp = np.maximum(lum - bg, 0.0).astype(np.float64)
    nb = int(r.max()) + 2
    ri = np.clip(r.astype(np.int32), 0, nb - 1)
    cnt = np.bincount(ri[valid], minlength=nb).astype(np.float64)
    num = np.bincount(ri[valid], weights=lb[valid], minlength=nb)
    den = np.bincount(ri[valid], weights=lp[valid], minlength=nb)
    ok = (cnt >= 20) & (den > 1e-12)
    if ok.sum() < 3:
        return base.astype(np.float32), None
    g = np.zeros(nb)
    g[ok] = num[ok] / den[ok]
    ai = np.arange(nb)
    g = np.interp(ai, ai[ok], g[ok])
    g = gaussian_filter1d(g, 3.0).astype(np.float32)
    lay = (np.maximum(pose - bg, 0.0) * g[ri]).astype(np.float32)
    # Plafond : la pose ne doit jamais dépasser le maximum de la base. Sinon la
    # normalisation finale (division par le max) assombrirait TOUTE l'image, y
    # compris le noir et ce que la couche ne touche pas. Réduction commune aux
    # trois canaux : la teinte reste.
    ceil = max(float(base.max()), 1e-6)
    top_l = lay if lay.ndim == 2 else lay.max(axis=0)
    f = np.minimum(1.0, ceil / np.maximum(top_l, 1e-12)).astype(np.float32)
    lay = lay * (f if lay.ndim == 2 else f[None, :, :])
    if base.ndim == 3 and lay.ndim == 2:
        lay = np.stack([lay] * base.shape[0])
    if base.ndim == 2 and lay.ndim == 3:
        lay = to_lum(lay)
    Mo = M * float(opacity)
    if base.ndim == 3:
        Mo = Mo[None, :, :]
    out = (base * (1.0 - Mo) + lay * Mo).astype(np.float32)
    return out, {"cover": float((M > 0.5).mean() * 100.0),
                 "gain": float(np.median(g[ok])), "sat": int(clipped.sum()), "recol": recol}


def halpha_weight(rgb, ring, softness=1.0):
    """Poids « rougeur Hα » : 1 sur les protubérances, 0 sur la couronne.

    La couronne K est BLANCHE (diffusion Thomson de la photosphère) alors que
    les protubérances émettent en Hα (656 nm) : leur excès de rouge est le
    discriminant le plus sûr, bien meilleur que l'intensité — c'est pourquoi
    elles se voient sur le disque sombre mais se noient dans la couronne
    brillante, où leur contraste d'intensité est négligeable.
    Retourne un poids [0,1] de même forme que la luminance."""
    if rgb.ndim != 3 or rgb.shape[0] < 3:
        return np.ones(rgb.shape[-2:], np.float32)
    r_, g_, b_ = rgb[0], rgb[1], rgb[2]
    lum = np.maximum((r_ + g_ + b_) / 3.0, 1e-12)
    exc = (r_ - np.maximum(g_, b_)) / lum          # excès de rouge relatif
    v = exc[ring]
    if v.size < 50:
        return np.ones(rgb.shape[-2:], np.float32)
    # seuil robuste : au-dessus de la dispersion du fond (couronne neutre)
    med = float(np.median(v))
    sig = 1.4826 * float(np.median(np.abs(v - med))) or 1e-6
    t = (exc - (med + 1.5 * sig)) / max(2.0 * sig * float(softness), 1e-9)
    t = np.clip(t, 0.0, 1.0)
    return (t * t * (3.0 - 2.0 * t)).astype(np.float32)


def neutralize_corona(img, cx, cy, R, amount, balance=True):
    """Désature la COURONNE en laissant les protubérances rouges intactes.

    La couronne K est de la lumière photosphérique diffusée par les électrons :
    elle est BLANCHE. Toute teinte qu'elle porte est un artefact (balance des
    blancs, dématriçage, étirement). La neutraliser maximise le RAPPORT de
    saturation entre couronne et protubérances — c'est lui qui compte, la
    saturation absolue se remontant ensuite d'un curseur.

    amount : 0 = inchangé, 1 = couronne parfaitement neutre.
    balance : égalise d'abord les canaux sur la couronne (retire la dominante).
    """
    # balance et désaturation sont deux réglages indépendants
    if img.ndim != 3 or img.shape[0] < 3 or (amount <= 1e-6 and not balance):
        return img.astype(np.float32), (1.0, 1.0, 1.0)
    H, W = img.shape[-2], img.shape[-1]
    yy, xx = np.indices((H, W)).astype(np.float32)
    r = np.hypot(xx - cx, yy - cy)
    zone = (r > R + 6.0)                       # couronne, hors disque lunaire
    out = img.astype(np.float32).copy()
    gains = (1.0, 1.0, 1.0)
    if balance and zone.any():
        # Balance des blancs mesurée sur la couronne SEULE, en excluant les
        # pixels rouges (protubérances) pour ne pas les blanchir.
        hw0 = halpha_weight(out, zone)
        neutral = zone & (hw0 < 0.2)
        ref = neutral if int(neutral.sum()) > 500 else zone
        meds = [float(np.median(out[c][ref])) for c in range(3)]
        tgt = float(np.mean(meds))
        if all(m > 1e-9 for m in meds):
            gains = tuple(tgt / m for m in meds)
            for c in range(3):
                out[c] = out[c] * gains[c]
    # Désaturation pondérée : pleine sur le neutre, nulle sur le rouge Hα.
    hw = halpha_weight(out, zone)
    s = (1.0 - float(amount) * (1.0 - hw)).astype(np.float32)
    lum = out.mean(axis=0)
    out = np.maximum(lum[None, :, :] + (out - lum[None, :, :]) * s[None, :, :], 0.0)
    return out.astype(np.float32), gains


def purify_red(img, amount):
    """Rouge pur : retire le VERT des pixels chauds (jaune/orange → rouge).

    Les protubérances émettent en Hα (656 nm), donc essentiellement dans le
    canal R. Le vert qu'on y voit est une fuite : débordement dans les photo-
    sites verts et étalement au dématriçage. Le résultat vire au jaune/orange.

    Critère : la dominance du rouge sur le BLEU — et non sur max(V,B), car
    pour un pixel jaune R ≈ V et un tel test ne le détecterait pas. Là où le
    rouge domine, le vert est ramené vers le bleu : la teinte devient un rouge
    franc, le blanc et le bleu ne bougent pas.

    amount : 0 = inchangé, 1 = vert entièrement ramené au niveau du bleu.
    """
    if img.ndim != 3 or img.shape[0] < 3 or amount <= 1e-6:
        return img.astype(np.float32)
    out = img.astype(np.float32).copy()
    r_, g_, b_ = out[0], out[1], out[2]
    warm = np.clip((r_ - b_) / np.maximum(r_, 1e-12), 0.0, 1.0)
    w = (warm * warm * (3.0 - 2.0 * warm)).astype(np.float32)   # transition douce
    excess = np.maximum(g_ - b_, 0.0)            # vert au-dessus du neutre
    out[1] = g_ - float(amount) * w * excess
    return np.maximum(out, 0.0).astype(np.float32)


def blend_prominences(base, short_rad, cx, cy, R, thickness, level_frac,
                      chroma=1.0, ha_sel=0.0, purify=0.0):
    """AJOUTE uniquement les protubérances de la pose courte (couleur préservée).

    Dans l'anneau, la pose courte contient partout la couronne interne : la
    remplacer en bloc créerait un anneau blanc uniforme. On extrait donc le
    DÉTAIL au-dessus de la ligne de base azimutale (médiane par rayon, par
    canal) : les protubérances sont des excès localisés au-dessus de cette
    ligne ; là où il n'y en a pas, rien n'est ajouté.

    `ha_sel` (0→1) pondère en plus ce détail par la ROUGEUR Hα : à 1, seules
    les structures rouges sont rehaussées, la couronne blanche est ignorée —
    c'est ce qui fait ressortir les protubérances là où la couronne est
    brillante et les noyait."""
    H, W = (base.shape[-2], base.shape[-1])
    yy, xx = np.indices((H, W)).astype(np.float32)
    r = np.hypot(xx - cx, yy - cy)
    w = smoothstep(R - 4.0, R + 2.0, r) * (1.0 - smoothstep(R + thickness,
                                                            R + thickness + 8.0, r))
    r_lo, r_hi = max(R - 4.0, 0.0), R + thickness + 8.0
    ring = (r >= r_lo) & (r <= r_hi)
    if not ring.any():
        return base.astype(np.float32), 0.0
    chans = [short_rad] if short_rad.ndim == 2 else \
            [short_rad[i] for i in range(short_rad.shape[0])]
    ri = r.astype(np.int32)
    ri_sel = ri[ring]
    bins = range(int(r_lo), int(r_hi) + 1)
    detail = []
    for c in chans:
        vals = c[ring]
        base_line = np.zeros(int(r_hi) + 2, np.float32)
        for b in bins:
            m = ri_sel == b
            if m.any():
                base_line[b] = float(np.median(vals[m]))   # attendu azimutal
        d = np.zeros((H, W), np.float32)
        d[ring] = np.maximum(vals - base_line[ri_sel], 0.0)  # excès = protubérance
        detail.append(d * w)
    det = detail[0] if len(detail) == 1 else np.stack(detail)
    # Sélection chromatique Hα : ne garde que ce qui est réellement rouge.
    if ha_sel > 1e-6 and short_rad.ndim == 3:
        hw = halpha_weight(short_rad, ring)
        mix = (1.0 - ha_sel) + ha_sel * hw          # ha_sel=0 → inchangé
        det = det * (mix if det.ndim == 2 else mix[None, :, :])
    # Purifier AVANT de saturer : le renfut ci-dessous amplifie la teinte
    # présente. Sur un détail déjà un peu jaune (V ≈ R), il écrase le bleu et
    # laisse V ≈ R → il FABRIQUE du jaune franc et baveux. En retirant d'abord
    # la fuite de vert, on ne sature plus qu'un rouge.
    if purify > 1e-6 and det.ndim == 3:
        det = purify_red(det, purify)
    # Renfort de saturation couleur : l'étirement final (GHS) écrase la
    # chrominance près du blanc ; pré-amplifier la couleur fait survivre le
    # rose des éruptions au stretch. Version MULTIPLICATIVE (puissance sur
    # les ratios canal/luminance) : saturation accrue en douceur, teinte
    # préservée, aucun canal annulé. chroma=1 → inchangé.
    if det.ndim == 3 and abs(chroma - 1.0) > 1e-6:
        dl = np.maximum(to_lum(det), 1e-12)[None, :, :]
        det = (dl * (np.maximum(det, 0.0) / dl) ** float(chroma)).astype(np.float32)
    det_lum = to_lum(det)
    pos = det_lum[det_lum > 0]
    ref_d = float(np.percentile(pos, 99.5)) if pos.size > 50 else 0.0
    ref_b = float(np.percentile(to_lum(base), 99.9))
    gain = (level_frac * ref_b / ref_d) if ref_d > 1e-12 else 0.0
    lay = det * gain
    if base.ndim == 3 and lay.ndim == 2:
        lay = np.stack([lay] * base.shape[0])
    if base.ndim == 2 and lay.ndim == 3:
        lay = to_lum(lay)
    return (base + lay).astype(np.float32), gain


def detect_stars(lum, cx, cy, r_min, k_sigma=6.0, max_stars=400):
    """Sources ponctuelles hors couronne : DoG, seuil kσ, maxima locaux,
    forme PSF (taille + rondeur). Retourne [(y, x)] triés par flux décroissant."""
    a = lum.astype(np.float32)
    H, W = a.shape
    yy, xx = np.indices((H, W)).astype(np.float32)
    r = np.hypot(xx - cx, yy - cy)
    zone = (r >= r_min)
    zone[:8, :] = False; zone[-8:, :] = False
    zone[:, :8] = False; zone[:, -8:] = False
    dog = gaussian_filter(a, 1.0) - gaussian_filter(a, 3.0)
    v = dog[zone]
    if v.size < 100:
        return []
    med = float(np.median(v))
    sig = 1.4826 * float(np.median(np.abs(v - med))) or 1e-12
    peaks = (dog == maximum_filter(dog, size=5)) & (dog > med + k_sigma * sig) & zone
    ys, xs = np.where(peaks)
    if len(ys) == 0:
        return []
    order = np.argsort(dog[ys, xs])[::-1][: max_stars * 3]
    stars = []
    for i in order:
        y, x = int(ys[i]), int(xs[i])
        if y < 6 or y >= H - 6 or x < 6 or x >= W - 6:
            continue
        p = a[y - 5:y + 6, x - 5:x + 6].astype(np.float64)
        bgv = float(np.median(np.concatenate([p[0, :], p[-1, :], p[:, 0], p[:, -1]])))
        q = np.maximum(p - bgv, 0.0)
        tot = q.sum()
        if tot <= 0:
            continue
        gy, gx = np.indices(q.shape)
        my = (q * gy).sum() / tot; mx = (q * gx).sum() / tot
        vy = (q * (gy - my) ** 2).sum() / tot
        vx = (q * (gx - mx) ** 2).sum() / tot
        sy, sx = np.sqrt(max(vy, 1e-9)), np.sqrt(max(vx, 1e-9))
        size = 0.5 * (sy + sx)
        round_ = abs(sy - sx) / max(sy, sx)
        if 0.4 <= size <= 3.0 and round_ <= 0.5:      # ponctuel et rond = étoile
            stars.append((y, x))
        if len(stars) >= max_stars:
            break
    return stars


def match_stars(list_a, list_b, tol=3.0):
    """Confirmation croisée : garde les détections présentes dans les deux
    listes à `tol` px près (élimine les pics de bruit)."""
    if not list_a or not list_b:
        return []
    b = np.asarray(list_b, np.float32)
    keep = []
    for (y, x) in list_a:
        d = np.hypot(b[:, 0] - y, b[:, 1] - x)
        if float(d.min()) <= tol:
            keep.append((y, x))
    return keep


def boost_stars(base, stack_rad, stars, level_frac):
    """Ajoute, à chaque étoile détectée, son motif PSF (fond local soustrait,
    fenêtré gaussien) pris dans l'empilement, amené à level_frac × P99,9(base).
    Seules les positions détectées sont touchées — le bruit n'est pas amplifié."""
    out = base.copy()
    lum = to_lum(stack_rad)
    H, W = lum.shape
    ref_b = float(np.percentile(to_lum(base), 99.9))
    gy, gx = np.indices((13, 13))
    win = np.exp(-(((gy - 6) ** 2 + (gx - 6) ** 2) / (2 * 2.2 ** 2))).astype(np.float32)
    # niveau : le pic médian des étoiles détectées est amené à level_frac×ref_b
    peaks = []
    for (y, x) in stars:
        if 6 <= y < H - 6 and 6 <= x < W - 6:
            p = lum[y - 6:y + 7, x - 6:x + 7]
            bgv = float(np.median(np.concatenate([p[0, :], p[-1, :], p[:, 0], p[:, -1]])))
            peaks.append(max(float(p[6, 6]) - bgv, 0.0))
    med_peak = float(np.median([p for p in peaks if p > 0] or [0.0]))
    if med_peak <= 1e-12:
        return out, 0.0
    gain = level_frac * ref_b / med_peak
    for (y, x) in stars:
        if not (6 <= y < H - 6 and 6 <= x < W - 6):
            continue
        p = lum[y - 6:y + 7, x - 6:x + 7]
        bgv = float(np.median(np.concatenate([p[0, :], p[-1, :], p[:, 0], p[:, -1]])))
        patch = np.maximum(p - bgv, 0.0) * win * gain
        if out.ndim == 2:
            out[y - 6:y + 7, x - 6:x + 7] += patch
        else:
            out[:, y - 6:y + 7, x - 6:x + 7] += patch[None, :, :]
    return out, gain


# ══════════════════════════════════════════════════════════════════════════════
#  Workers
# ══════════════════════════════════════════════════════════════════════════════
class BaseLoadWorker(QThread):
    done  = pyqtSignal(object, int, int)
    error = pyqtSignal(str)

    def __init__(self, siril, path=None):
        super().__init__()
        self.siril = siril
        self.path = path

    def run(self):
        tmp_path = None
        try:
            if self.path:
                src = self.path
            else:
                tmp = tempfile.mktemp(prefix="ecomp_")
                tmp_path = src = tmp + ".fit"
                with self.siril.image_lock():
                    self.siril.cmd(f'save "{tmp.replace(os.sep, "/")}"')
            raw, __ = load_fits(src)
            mx = float(np.max(raw))
            if mx > 1.0:
                raw = raw / (65535.0 if mx <= 65535.0 else mx)
            if raw.ndim == 3 and np.array_equal(raw[0], raw[1]) and \
               np.array_equal(raw[1], raw[2]):
                raw = raw[0]
            self.done.emit(raw, raw.shape[-1], raw.shape[-2])
        except Exception as e:
            self.error.emit(str(e))
        finally:
            if tmp_path and os.path.exists(tmp_path):
                try: os.remove(tmp_path)
                except Exception: pass


class ComposeWorker(QThread):
    progress = pyqtSignal(int, str)
    done     = pyqtSignal(object, object)      # résultat, étoiles [(y,x)]
    error    = pyqtSignal(str)

    def __init__(self, params, parent=None):
        super().__init__(parent)
        self.p = params
        self._abort = False

    def abort(self): self._abort = True

    def _aborted(self): return self._abort

    def run(self):
        try:
            p = self.p
            ab = self._aborted
            base = p["base"].copy()
            cx, cy, R = p["cx"], p["cy"], p["R"]
            items = sorted(p["items"], key=lambda it: it[1])   # court → long
            stars_found = []

            stack_long = None
            if (p["moon_on"] or p["stars_on"]) and items:
                n = min(int(p["n_long"]), len(items))
                sel = items[-n:]
                self.progress.emit(10, _("Stacking the {n} long exposures ({v1})…").format(n=n, v1=', '.join(f'{e:g}s' for __, e in sel)))
                stack_long = median_stack_radiance(sel, abort=ab)
                if to_lum(stack_long).shape != (base.shape[-2], base.shape[-1]):
                    raise ValueError(_("exposures and HDR have different dimensions"))

            if p["moon_on"] and stack_long is not None:
                _ck(ab)
                self.progress.emit(35, _("Moon layer — removing the inner halo…"))
                # Y a-t-il vraiment de la lumière cendrée enregistrée ? On compare
                # la structure DANS le disque au bruit : sans signal, amplifier ne
                # fait que remonter du grain — mieux vaut le dire franchement.
                lum_l = to_lum(stack_long)
                yy0, xx0 = np.indices(lum_l.shape).astype(np.float32)
                rr0 = np.hypot(xx0 - cx, yy0 - cy)
                inside = rr0 < 0.8 * R
                skip = False
                if inside.any():
                    hi = lum_l - gaussian_filter(lum_l, 2.0)
                    sig = 1.4826 * float(np.median(np.abs(hi - np.median(hi)))) or 1e-12
                    # La structure est mesurée sur l'image LISSÉE : il faut donc
                    # la comparer au bruit APRÈS ce même lissage, pas au bruit
                    # brut — sinon on rejette de la vraie lumière cendrée.
                    s_sm = 4.0
                    red = max(2.0 * s_sm * np.sqrt(np.pi), 1.0)   # réduction du bruit
                    struct = float(np.std(gaussian_filter(lum_l, s_sm)[inside]))
                    snr = struct / max(sig / red, 1e-12)
                    med_in = float(np.median(lum_l[inside]))
                    vide = med_in <= 2.0 * sig          # disque littéralement noir
                    if snr < 3.0 or vide:
                        raison = (_("black disc (no signal)") if vide
                                  else _("no structure above the noise (SNR {snr:.2f})").format(snr=snr))
                        if p.get("moon_skip_dark", True):
                            skip = True
                            self.progress.emit(36,
                                _("Moon layer SKIPPED: {raison}. No earthshine was recorded — amplifying it would only "
                                  "add grain. Use “Disc floor” for a cosmetic rendering.").format(raison=raison))
                        else:
                            self.progress.emit(36,
                                _("⚠ Lunar disc: {raison}. The layer will amplify noise — tick “Skip if disc is empty”.").format(raison=raison))
                    else:
                        self.progress.emit(36, _("Lunar disc: structure detected (SNR {snr:.1f}) — usable earthshine.").format(snr=snr))
                if not skip:
                    layer = remove_inner_halo(stack_long, cx, cy, R) \
                        if p["moon_dehalo"] else stack_long
                    base, g = blend_moon(base, layer, cx, cy, R, p["moon_level"])
                    self.progress.emit(45, _("Moon layer injected (level {v0:.1f} %, gain ×{g:.3g}).").format(v0=100*p['moon_level'], g=g))
            # Plancher uniforme : relève le disque à un gris sombre constant.
            # Purement cosmétique et assumé comme tel — cela n'invente aucun
            # détail, mais le disque cesse de lire comme un trou dans l'image.
            if p.get("moon_floor", 0.0) > 1e-6:
                yy0, xx0 = np.indices(base.shape[-2:]).astype(np.float32)
                rr0 = np.hypot(xx0 - cx, yy0 - cy)
                w = 1.0 - smoothstep(max(R - 10.0, 0.0), max(R - 2.0, 1.0), rr0)
                lvl = p["moon_floor"] * float(np.percentile(to_lum(base), 99.9))
                fl = (w * lvl).astype(np.float32)
                base = np.maximum(base, fl if base.ndim == 2 else fl[None, :, :])
                self.progress.emit(47, _("Disc floor: {lvl:.4g} ({v1:.2f} % of the corona).").format(lvl=lvl, v1=100*p['moon_floor']))

            if p["prom_on"] and items:
                n = min(int(p["n_short"]), len(items))
                sel = items[:n]
                _ck(ab)
                self.progress.emit(55, _("Prominence layer — {n} short exposure(s)…").format(n=n))
                short = median_stack_radiance(sel)
                base, g = blend_prominences(base, short, cx, cy, R,
                                            float(p["prom_thick"]), p["prom_level"],
                                            p.get("prom_chroma", 1.0),
                                            p.get("prom_ha", 0.0),
                                            p.get("purify", 0.0))
                self.progress.emit(65, _("Prominences injected (level {v0:.0f} %, gain ×{g:.3g}).").format(v0=100*p['prom_level'], g=g))

            if p["stars_on"] and stack_long is not None:
                _ck(ab)
                self.progress.emit(75, _("Detecting stars (outside the corona)…"))
                lum = to_lum(stack_long)
                stars = detect_stars(lum, cx, cy, p["star_rmin"], p["star_ksig"])
                if p["star_confirm"] and len(items) >= 2:
                    n = min(int(p["n_long"]), len(items))
                    sel = items[-n:]
                    half = max(1, len(sel) // 2)
                    sa = detect_stars(to_lum(median_stack_radiance(sel[:half])),
                                      cx, cy, p["star_rmin"], p["star_ksig"])
                    sb = detect_stars(to_lum(median_stack_radiance(sel[half:])),
                                      cx, cy, p["star_rmin"], p["star_ksig"])
                    confirmed = match_stars(sa, sb)
                    stars = match_stars(stars, confirmed, tol=3.0) if confirmed else []
                self.progress.emit(85, _("{v0} star(s) kept.").format(v0=len(stars)))
                if stars:
                    base, g = boost_stars(base, stack_long, stars, p["star_level"])
                    self.progress.emit(90, _("Stars boosted (gain ×{g:.3g}).").format(g=g))
                stars_found = stars

            if (base.ndim == 3 and (p.get("neutral", 0.0) > 1e-6
                                     or p.get("neutral_wb", False))):
                _ck(ab)
                self.progress.emit(94, _("Neutralising the corona…"))
                base, g = neutralize_corona(base, cx, cy, R, p["neutral"],
                                            p.get("neutral_wb", True))
                self.progress.emit(95, _("Corona neutralised (R/G/B balance ×{v0:.3f}/{v1:.3f}/{v2:.3f}).").format(v0=g[0], v1=g[1], v2=g[2]))

            if p.get("purify", 0.0) > 1e-6 and base.ndim == 3:
                before = base.copy()
                base = purify_red(base, p["purify"])
                touched = int((np.abs(before[1] - base[1]) > 1e-6).sum())
                self.progress.emit(96, _("Pure red: green removed on {touched} hot px (yellow/orange → red).").format(touched=touched))

            # ── Garantie finale : le disque ne doit jamais ressortir noir ─────
            # Quoi qu'aient fait les couches en amont (la couche Lune remplace
            # le disque par l'empilement des poses longues, noir s'il n'y a pas
            # de clair de Terre), on le ramène ici au niveau du fond de ciel.
            # Idempotent : si Corona l'a déjà fait, rien ne change.
            if p.get("disc_grey", True) and R > 4:
                yy0, xx0 = np.indices(base.shape[-2:]).astype(np.float32)
                rr0 = np.hypot(xx0 - cx, yy0 - cy)
                lum_b = to_lum(base)
                # Fond de ciel estimé sur TOUTE l'image, indépendamment du rayon :
                # un anneau défini à partir de R sort du cadre si le rayon saisi
                # est trop grand, et la référence devient alors introuvable.
                # Le DÉCILE des pixels positifs donne le plancher de ciel :
                # un percentile plus haut (25 %) retombe encore dans la
                # couronne, très étendue, et le disque ressortirait trop clair.
                sky = lum_b > 0
                inside = rr0 < R * 0.9
                if sky.any() and inside.any():
                    lvl = float(np.percentile(lum_b[sky], 10.0))
                    cur = float(np.median(lum_b[inside]))
                    # Toujours appliqué : np.maximum ne peut qu'ÉCLAIRCIR ce qui
                    # est sous le niveau du fond. Un pixel déjà plus clair (y
                    # compris de la couronne, si le rayon saisi est trop grand)
                    # n'est pas touché — l'ancienne condition de déclenchement
                    # empêchait justement l'application dans ce cas.
                    w = (1.0 - smoothstep(R - 8.0, R - 1.0, rr0)).astype(np.float32)
                    ww = w if base.ndim == 2 else w[None, :, :]
                    base = np.maximum(base, lvl * ww).astype(np.float32)
                    new = float(np.median(to_lum(base)[inside]))
                    self.progress.emit(97, _("Disc: {cur:.5g} → {new:.5g} (sky background {lvl:.5g}).").format(cur=cur, new=new, lvl=lvl))
                else:
                    self.progress.emit(97, _("⚠ Disc: no usable sky-background area — level unchanged."))
            elif p.get("disc_grey", True):
                self.progress.emit(97, _("⚠ Disc: radius {R:.0f} px too small — background levelling not applied.").format(R=R))

            # ── Couronne interne : superposée EN DERNIER ─────────────────────────
            # Neutralisation, balance, rouge pur et disque agissent sur toute
            # l'image ; la pose de référence passe après eux, pour que sa
            # couleur (le rouge Hα en tête) ne soit pas retouchée, et que ni
            # elle ni ces réglages ne se brouillent mutuellement.
            if p.get("ref_on") and p.get("ref_path"):
                _ck(ab)
                self.progress.emit(50, _("Inner corona layer — reference exposure {name}…").format(name=Path(p['ref_path']).name))
                pose, __ = load_fits(p["ref_path"])
                if pose.shape[-2:] != base.shape[-2:]:
                    raise ValueError(_("reference exposure and base have different dimensions"))
                base, info = blend_reference(base, pose, cx, cy, R,
                                             p["ref_reach"], p["ref_opacity"],
                                             p.get("ref_thr", 0.10))
                if info is None:
                    self.progress.emit(52, _("⚠ Inner corona layer skipped: too few valid pixels (saturated or below the noise)."))
                else:
                    self.progress.emit(52, _("Inner corona overlaid: mask over {cover:.1f} % of the image, {sat} saturated px of "
                                             "which {recol} recoloured from their surroundings, level re-matched per radius "
                                             "(median gain ×{gain:.3g}).").format(cover=info['cover'], sat=info['sat'], recol=info['recol'], gain=info['gain']))

            # sortie [0,1] : échelle préservée (division par le max seulement)
            _ck(ab)
            mx = float(np.max(base))
            if mx > 1.0:
                base = base / mx
            self.progress.emit(100, _("Composition finished."))
            self.done.emit(np.maximum(base, 0.0).astype(np.float32), stars_found)
        except Aborted:
            # Sortie volontaire : ni `done` ni `error`. C'est `finished` qui
            # rend la main à l'interface.
            pass
        except Exception as e:
            self.error.emit(str(e))


# ── Vue (pan/zoom, clic-glissé = centre, Maj+molette = rayon) ─────────────────────
class NoWheelComboBox(QComboBox):
    """Liste déroulante insensible à la molette.

    Le panneau de réglages défile : en le faisant défiler à la molette, le
    pointeur passe sur la liste, qui consomme les crans et saute en silence sur
    le dernier élément. La molette est donc transmise au panneau ; le clic et
    le clavier, eux, fonctionnent normalement."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)

    def wheelEvent(self, event):
        event.ignore()


class CenterView(QGraphicsView):
    center_at    = pyqtSignal(float, float)
    radius_delta = pyqtSignal(int)

    def __init__(self, scene, parent=None):
        super().__init__(scene, parent)
        self.setTransformationAnchor(QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.setResizeAnchor(QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.setDragMode(QGraphicsView.DragMode.NoDrag)
        self.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform)
        self._pan = None
        self._dragging = False

    def wheelEvent(self, event):
        up = event.angleDelta().y() > 0
        if event.modifiers() & Qt.KeyboardModifier.ShiftModifier:
            self.radius_delta.emit(1 if up else -1)
        else:
            f = 1.15 if up else 1 / 1.15
            self.scale(f, f)

    def mousePressEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton:
            self._dragging = True
            pt = self.mapToScene(event.position().toPoint())
            self.center_at.emit(pt.x(), pt.y()); event.accept()
        elif event.button() == Qt.MouseButton.MiddleButton:
            self._pan = event.position().toPoint()
            self.setCursor(Qt.CursorShape.ClosedHandCursor); event.accept()
        else:
            super().mousePressEvent(event)

    def mouseMoveEvent(self, event):
        if self._dragging:
            pt = self.mapToScene(event.position().toPoint())
            self.center_at.emit(pt.x(), pt.y()); event.accept()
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
#  Fenêtre principale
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


class CompositeWindow(QMainWindow):

    def __init__(self, siril):
        super().__init__()
        self.siril = siril
        self.setWindowTitle(_("EclipseHDR 5 · Composite — Moon, prominences, stars — v{VERSION}").format(VERSION=VERSION))
        self.setMinimumSize(1100, 700)
        self.setStyleSheet(DARK_SS)

        self.base = None
        self.result = None
        self.cx = self.cy = 0.0
        self._H = self._W = 0
        self._items = []            # [(path, exptime)]
        self._pixitem = None
        self._overlay = []
        self._stars = []
        self._last_dir = os.getcwd()
        self._loader = None
        self._worker = None

        self._build_ui()
        self._load_base()

    # =========================================================================
    def _build_ui(self):
        central = QWidget(); self.setCentralWidget(central)
        h = QHBoxLayout(central); h.setContentsMargins(6, 6, 6, 6); h.setSpacing(8)

        # Les réglages défilent, à leur taille naturelle. Sans cela, Qt les
        # comprimait pour tout faire tenir : libellés rognés, valeurs des
        # champs coupées en deux — le panneau réclame environ 1200 px de haut,
        # qu'aucun écran ne donne. Les boutons d'action restent HORS de la zone
        # défilante, donc toujours atteignables sans faire défiler.
        left = QWidget(); left.setFixedWidth(348)   # 330 + la barre de défilement
        ov = QVBoxLayout(left); ov.setContentsMargins(0, 0, 0, 0); ov.setSpacing(6)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        scroll.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOn)
        inner = QWidget()
        lv = QVBoxLayout(inner); lv.setContentsMargins(0, 0, 4, 0); lv.setSpacing(6)

        # Base HDR
        grp_b = QGroupBox(_("Base image (merged HDR)"))
        gb = QHBoxLayout(grp_b)
        b_cur = QPushButton(_("⟳ Siril image")); b_cur.clicked.connect(self._load_base)
        b_file = QPushButton(_("File…")); b_file.clicked.connect(self._open_base)
        gb.addWidget(b_cur); gb.addWidget(b_file)
        lv.addWidget(grp_b)

        # Poses alignées
        grp_p = QGroupBox(_("Aligned exposures (the ones from FusionHDR)"))
        gp = QVBoxLayout(grp_p)
        self.table = QTableWidget(0, 2)
        self.table.setHorizontalHeaderLabels([_("File"), _("Exp (s)")])
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        gp.addWidget(self.table)
        row = QHBoxLayout()
        row.addWidget(QLabel(_("Add:")))
        for txt, fn in (("FITS", self._add_files), (_("Folder"), self._add_folder)):
            b = QPushButton(txt); b.clicked.connect(fn); row.addWidget(b)
        row.addStretch()
        b_clr = QPushButton(_("Remove all")); b_clr.clicked.connect(self._clear_items)
        row.addWidget(b_clr)
        gp.addLayout(row)
        lv.addWidget(grp_p)

        # Géométrie
        grp_g = QGroupBox(_("Lunar disc"))
        gg = QGridLayout(grp_g)
        b_auto = QPushButton(_("◎ Detect the centre")); b_auto.clicked.connect(self._auto_center)
        gg.addWidget(b_auto, 0, 0, 1, 2)
        self.lbl_center = QLabel(_("centre: —"))
        self.lbl_center.setStyleSheet("font-size:9pt; color:#aaa;")
        gg.addWidget(self.lbl_center, 1, 0, 1, 2)
        gg.addWidget(QLabel(_("Radius (px):")), 2, 0)
        self.spn_r = QSpinBox(); self.spn_r.setRange(0, 20000)
        self.spn_r.valueChanged.connect(self._draw_overlay)
        gg.addWidget(self.spn_r, 2, 1)
        lv.addWidget(grp_g)

        # Couche Lune
        self.grp_moon = QGroupBox(_("☾ Moon — earthshine"))
        self.grp_moon.setCheckable(True); self.grp_moon.setChecked(True)
        gm = QGridLayout(self.grp_moon)
        gm.addWidget(QLabel(_("Long exposures (N):")), 0, 0)
        self.spn_nlong = QSpinBox(); self.spn_nlong.setRange(1, 50); self.spn_nlong.setValue(3)
        gm.addWidget(self.spn_nlong, 0, 1)
        self.chk_dehalo = QCheckBox(_("Remove the inner halo"))
        self.chk_dehalo.setChecked(True)
        gm.addWidget(self.chk_dehalo, 1, 0, 1, 2)
        gm.addWidget(QLabel(_("Level (% corona):")), 2, 0)
        self.spn_mlevel = QDoubleSpinBox(); self.spn_mlevel.setRange(0.1, 50.0)
        self.spn_mlevel.setSingleStep(0.5); self.spn_mlevel.setValue(3.0)
        self.spn_mlevel.setToolTip(_("The median of the earthshine disc is brought to this % of the inner corona (P99.9 "
                                     "of the HDR). Cosmetic: adjust."))
        gm.addWidget(self.spn_mlevel, 2, 1)
        gm.addWidget(QLabel(_("Disc floor (%):")), 3, 0)
        self.spn_mfloor = QDoubleSpinBox(); self.spn_mfloor.setRange(0.0, 5.0)
        self.spn_mfloor.setSingleStep(0.05); self.spn_mfloor.setDecimals(2)
        self.spn_mfloor.setValue(0.0)
        self.spn_mfloor.setToolTip(
            _("Raises the disc to a uniform dark grey, as a % of the corona.\n"
              "Invents no detail — purely cosmetic — but the disc stops\n"
              "reading as a black hole in the image. Use it when your long\n"
              "exposures contain NO earthshine (the log says so).\n"
              "0.10 to 0.30 % is generally enough."))
        gm.addWidget(self.spn_mfloor, 3, 1)
        self.chk_skip_dark = QCheckBox(_("Skip if disc is empty (no earthshine)"))
        self.chk_skip_dark.setChecked(True)
        self.chk_skip_dark.setToolTip(
            _("Measures the structure present in the disc and compares it with the noise.\n"
              "If the long exposures are black there — the usual case: earthshine\n"
              "needs several seconds of exposure — the layer is simply skipped,\n"
              "instead of amplifying grain. The log gives the reason.\n"
              "The “Disc floor” is still applied."))
        gm.addWidget(self.chk_skip_dark, 4, 0, 1, 2)
        lv.addWidget(self.grp_moon)

        # Couche couronne interne : une pose de référence superposée à la base
        self.grp_ref = QGroupBox(_("🌟 Inner corona — reference exposure"))
        self.grp_ref.setCheckable(True); self.grp_ref.setChecked(True)
        gq = QGridLayout(self.grp_ref)
        gq.addWidget(QLabel(_("Exposure:")), 0, 0)
        self.cmb_ref = NoWheelComboBox()
        self.cmb_ref.setToolTip(
            _("The exposure (among those in the list) that renders the corona\n"
              "near the limb best. It is overlaid on Corona's result; its\n"
              "content makes the mask: radial window, saturated zones excluded,\n"
              "signal above the noise. Its level is re-matched radius by radius\n"
              "to the base: only its structure and colour are taken."))
        gq.addWidget(self.cmb_ref, 0, 1)
        gq.addWidget(QLabel(_("Reach (% of radius):")), 1, 0)
        self.spn_rreach = QSpinBox(); self.spn_rreach.setRange(5, 300); self.spn_rreach.setValue(40)
        self.spn_rreach.setToolTip(_("How far the exposure replaces the base, from the limb. The outer edge of the mask "
                                     "is a fade."))
        gq.addWidget(self.spn_rreach, 1, 1)
        gq.addWidget(QLabel(_("Min. brightness (% of max):")), 2, 0)
        self.spn_rthr = QSpinBox(); self.spn_rthr.setRange(0, 90); self.spn_rthr.setValue(10)
        self.spn_rthr.setToolTip(
            _("Overlays only what is BRIGHT enough in the exposure: black and\n"
              "dark areas are left to the base. Threshold as a % of the brightest\n"
              "point of the exposure in the zone; soft transition from 0.5× to 1.5× the\n"
              "threshold. 0 = no threshold (only the noise is discarded)."))
        gq.addWidget(self.spn_rthr, 2, 1)
        gq.addWidget(QLabel(_("Opacity (%):")), 3, 0)
        self.spn_ropac = QSpinBox(); self.spn_ropac.setRange(5, 100); self.spn_ropac.setValue(100)
        gq.addWidget(self.spn_ropac, 3, 1)
        lv.addWidget(self.grp_ref)

        # Couche Protubérances
        self.grp_prom = QGroupBox(_("🔥 Prominences — short exposures"))
        self.grp_prom.setCheckable(True); self.grp_prom.setChecked(True)
        gr = QGridLayout(self.grp_prom)
        gr.addWidget(QLabel(_("Short exposures (N):")), 0, 0)
        self.spn_nshort = QSpinBox(); self.spn_nshort.setRange(1, 20); self.spn_nshort.setValue(1)
        gr.addWidget(self.spn_nshort, 0, 1)
        gr.addWidget(QLabel(_("Ring thickness (px):")), 1, 0)
        self.spn_thick = QSpinBox(); self.spn_thick.setRange(2, 2000); self.spn_thick.setValue(4)
        self.spn_thick.setToolTip(_("Thin (2–8 px) = limb prominences only; wide = risk of boosting the roots of the "
                                    "streamers."))
        gr.addWidget(self.spn_thick, 1, 1)
        gr.addWidget(QLabel(_("Level (% corona):")), 2, 0)
        self.spn_plevel = QDoubleSpinBox(); self.spn_plevel.setRange(1.0, 200.0)
        self.spn_plevel.setSingleStep(5.0); self.spn_plevel.setValue(80.0)
        gr.addWidget(self.spn_plevel, 2, 1)
        gr.addWidget(QLabel(_("Colour saturation (×):")), 3, 0)
        self.spn_chroma = QDoubleSpinBox(); self.spn_chroma.setRange(1.0, 5.0)
        self.spn_chroma.setSingleStep(0.5); self.spn_chroma.setValue(2.0)
        self.spn_chroma.setToolTip(_("Pre-amplifies the colour of the prominences so that it survives the GHS stretch "
                                     "(which crushes chrominance near white)."))
        gr.addWidget(self.spn_chroma, 3, 1)
        gr.addWidget(QLabel(_("Hα (red) selectivity:")), 4, 0)
        self.spn_ha = QDoubleSpinBox(); self.spn_ha.setRange(0.0, 1.0)
        self.spn_ha.setSingleStep(0.1); self.spn_ha.setValue(0.7)
        self.spn_ha.setToolTip(
            _("Boosts only what is truly RED (Hα). The corona is white,\n"
              "the prominences red: it is the most reliable discriminant\n"
              "where they drown in a bright corona.\n"
              "0 = any local excess; 1 = red only."))
        gr.addWidget(self.spn_ha, 4, 1)
        lv.addWidget(self.grp_prom)

        # Couche Étoiles
        self.grp_star = QGroupBox(_("✶ Stars — detection + boost"))
        self.grp_star.setCheckable(True); self.grp_star.setChecked(False)
        gs = QGridLayout(self.grp_star)
        gs.addWidget(QLabel(_("Threshold (σ):")), 0, 0)
        self.spn_ksig = QDoubleSpinBox(); self.spn_ksig.setRange(3.0, 20.0)
        self.spn_ksig.setSingleStep(0.5); self.spn_ksig.setValue(6.0)
        gs.addWidget(self.spn_ksig, 0, 1)
        gs.addWidget(QLabel(_("Min radius (× Moon R):")), 1, 0)
        self.spn_rmin = QDoubleSpinBox(); self.spn_rmin.setRange(1.2, 20.0)
        self.spn_rmin.setSingleStep(0.1); self.spn_rmin.setValue(2.5)
        self.spn_rmin.setToolTip(_("Below this, the corona dominates: no detection."))
        gs.addWidget(self.spn_rmin, 1, 1)
        self.chk_confirm = QCheckBox(_("Cross-confirmation (2 half-stacks)"))
        self.chk_confirm.setChecked(True)
        gs.addWidget(self.chk_confirm, 2, 0, 1, 2)
        gs.addWidget(QLabel(_("Level (% corona):")), 3, 0)
        self.spn_slevel = QDoubleSpinBox(); self.spn_slevel.setRange(1.0, 100.0)
        self.spn_slevel.setSingleStep(5.0); self.spn_slevel.setValue(25.0)
        gs.addWidget(self.spn_slevel, 3, 1)
        lv.addWidget(self.grp_star)

        grp_neu = QGroupBox(_("Corona — colour"))
        gn = QGridLayout(grp_neu)
        gn.addWidget(QLabel(_("Neutralise (Hα preserved):")), 0, 0)
        self.spn_neutral = QDoubleSpinBox(); self.spn_neutral.setRange(0.0, 1.0)
        self.spn_neutral.setSingleStep(0.1); self.spn_neutral.setValue(0.0)
        self.spn_neutral.setToolTip(
            _("The K corona is physically WHITE: any tint is an\n"
              "artefact. Desaturating it maximises the saturation CONTRAST with the\n"
              "red prominences — the absolute saturation can then be raised\n"
              "with a slider in any photo software.\n"
              "0 = unchanged · 1 = perfectly neutral corona."))
        gn.addWidget(self.spn_neutral, 0, 1)
        self.chk_wb = QCheckBox(_("Remove the colour cast (balance on the corona)"))
        self.chk_wb.setChecked(True)
        self.chk_wb.setToolTip(_("Equalises the channels on the corona alone, excluding red pixels so as not to "
                                 "whiten the prominences."))
        gn.addWidget(self.chk_wb, 1, 0, 1, 2)
        gn.addWidget(QLabel(_("Pure red (removes green):")), 2, 0)
        self.spn_purify = QDoubleSpinBox(); self.spn_purify.setRange(0.0, 1.0)
        self.spn_purify.setSingleStep(0.1); self.spn_purify.setValue(0.0)
        self.spn_purify.setToolTip(
            _("On pixels where red dominates blue, pulls green towards\n"
              "blue: yellow/orange becomes a true red again. White and\n"
              "blue do not move.\n"
              "More aggressive than Siril's SCNR, which merely caps\n"
              "green at the neutral level. 0 = unchanged."))
        gn.addWidget(self.spn_purify, 2, 1)
        self.chk_disc = QCheckBox(_("Disc at background level (never black)"))
        self.chk_disc.setChecked(True)
        self.chk_disc.setToolTip(
            _("Final guarantee: if a layer left the disc darker than the sky\n"
              "background (the Moon layer replaces it with the stack of the long\n"
              "exposures, black if there is no earthshine), it is brought back\n"
              "to the background level. No effect if Corona already did it."))
        gn.addWidget(self.chk_disc, 3, 0, 1, 2)
        lv.addWidget(grp_neu)

        hint = QLabel(_("Click-drag = centre · Shift+wheel = radius · wheel = zoom. Cosmetic composite: "
                        "adjust the levels by eye, then GHS in Siril."))
        hint.setWordWrap(True); hint.setStyleSheet("font-size:8pt; color:#888;")
        lv.addWidget(hint)

        lv.addStretch()
        scroll.setWidget(inner)
        ov.addWidget(scroll, 1)
        self.btn_go = QPushButton(_("▶  Compose")); self.btn_go.setObjectName("BtnGo")
        self.btn_go.clicked.connect(self._compose)
        ov.addWidget(self.btn_go)
        self.btn_save = QPushButton(_("Save + load in Siril"))
        self.btn_save.setEnabled(False); self.btn_save.clicked.connect(self._save_load)
        ov.addWidget(self.btn_save)
        self.btn_abort = QPushButton(_("⏹  Stop")); self.btn_abort.setEnabled(False)
        self.btn_abort.setToolTip(_("Interrupts the composition in progress. The response is not\n"
                                    "instantaneous: the stop is checked between two\n"
                                    "steps, and at each exposure during stacking."))
        self.btn_abort.clicked.connect(self._abort)
        ov.addWidget(self.btn_abort)
        h.addWidget(left)

        right = QWidget()
        rv = QVBoxLayout(right); rv.setContentsMargins(0, 0, 0, 0); rv.setSpacing(4)
        self._scene = QGraphicsScene()
        self._view = CenterView(self._scene)
        self._view.center_at.connect(self._on_center_at)
        self._view.radius_delta.connect(self._on_radius_delta)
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

        # Cinq lignes, exactement : la table se réduisait à 20 px — son propre
        # en-tête rogné — et lui laisser enfler mangerait la place des autres
        # groupes, que ce panneau affiche tous à la fois.
        # Mesuré APRÈS rattachement à la fenêtre : tant que la table n'a pas de
        # parent, elle n'hérite pas de la feuille de style et son en-tête se
        # déclare 19 px au lieu de 25.
        self.table.setFixedHeight(table_height_for(self.table, 5))

        self.statusBar().showMessage(_("Loading…"))

    # =========================================================================
    #  Base & poses
    # =========================================================================
    def _load_base(self, path=None):
        self.statusBar().showMessage(_("Loading the base image…"))
        self._loader = BaseLoadWorker(self.siril, path if isinstance(path, str) else None)
        self._loader.done.connect(self._on_base)
        self._loader.error.connect(lambda e: self._log(f"✗ {e}"))
        self._loader.start()

    def _open_base(self):
        f, __ = QFileDialog.getOpenFileName(self, _("Open the HDR"), os.getcwd(),
                                           _("FITS (*.fit *.fits *.fts *.FIT *.FITS *.FTS)"))
        if f:
            self._load_base(f)

    def _on_base(self, data, W, H):
        self.base = data
        self.result = None
        self._H, self._W = H, W
        self.btn_save.setEnabled(False)
        self._show(autostretch_display(data))
        self._log(_("Base {W}×{H} ({v2}) loaded.").format(W=W, H=H, v2=_("colour") if data.ndim == 3 else "mono"))
        self._auto_center()

    def _add_paths(self, paths):
        added = 0
        for p in paths:
            try:
                hdr = fits.getheader(p)
                e = get_exptime(hdr)
                self._items.append((p, e))
                added += 1
            except Exception as ex:
                self._log(f"✗ {Path(p).name} : {ex}")
        if added:
            self._items.sort(key=lambda it: it[1])
            self._refresh_table()
            miss = sum(1 for __, e in self._items if e <= 0)
            if miss:
                self._log(_("⚠ {miss} exposure(s) without EXPTIME — they will be treated as the shortest.").format(miss=miss))
            self._log(_("+ {added} exposure(s), sorted by exposure.").format(added=added))

    def _add_files(self):
        files, __ = QFileDialog.getOpenFileNames(self, _("Add exposures"),
            self._last_dir, _("FITS (*.fit *.fits *.fts *.FIT *.FITS *.FTS)"))
        if files:
            self._last_dir = str(Path(files[0]).parent)
            self._add_paths(files)

    def _add_folder(self):
        d = QFileDialog.getExistingDirectory(self, _("Exposures folder"), self._last_dir)
        if not d:
            return
        self._last_dir = d
        files = sorted(str(f) for f in Path(d).iterdir()
                       if f.is_file() and f.suffix.lower() in FITS_EXT)
        if files:
            self._add_paths(files)
        else:
            self._log(_("No FITS in this folder."))

    def _clear_items(self):
        self._items.clear()
        self._refresh_table()

    def _refresh_table(self):
        prev = self.cmb_ref.currentData()
        self.cmb_ref.clear()
        for p_, e_ in self._items:
            self.cmb_ref.addItem(f"{Path(p_).name} — {e_:g} s" if e_ > 0
                                 else Path(p_).name, p_)
        k = self.cmb_ref.findData(prev) if prev else -1
        if k >= 0:
            self.cmb_ref.setCurrentIndex(k)
        self.table.setRowCount(len(self._items))
        for i, (p, e) in enumerate(self._items):
            nm = QTableWidgetItem(Path(p).name); nm.setToolTip(p)
            ex = QTableWidgetItem(f"{e:g}" if e > 0 else "—")
            for c, itm in enumerate((nm, ex)):
                itm.setFlags(itm.flags() & ~Qt.ItemFlag.ItemIsEditable)
                self.table.setItem(i, c, itm)

    # =========================================================================
    #  Géométrie
    # =========================================================================
    def _auto_center(self):
        if self.base is None:
            return
        d, src = None, ""

        # 1) Cercle écrit par EclipseHDR-2-Align dans l'en-tête des poses : c'est la
        #    source la plus sûre, mesurée sur la donnée brute au moment du
        #    recalage. (Absent des fichiers alignés avant cette version.)
        for path, _e in self._items:
            try:
                h = fits.getheader(path)
                if all(k in h for k in ("MOONX", "MOONY", "MOONR")):
                    d = (float(h["MOONX"]), float(h["MOONY"]), float(h["MOONR"]))
                    src = _("header of {name}").format(name=Path(path).name)
                    break
            except Exception:
                continue

        # 2) Détection sur les POSES, jamais sur l'image de base : celle-ci est
        #    déjà traitée (Corona), et un « rayon max couronne » y laisse un
        #    cercle parfait — bien plus net que le limbe — sur lequel
        #    l'ajustement se fixe, d'où des rayons absurdes.
        #    Consensus par MÉDIANE sur plusieurs poses : une détection isolée
        #    aberrante est ainsi écartée d'office.
        if d is None and self._items:
            self._log(_("Searching for the disc on the exposures (most reliable source)…"))
            found = []
            for path, _e in sorted(self._items, key=lambda it: -it[1])[:6]:
                try:
                    data, __ = load_fits(path)
                    if data.shape[-2:] != (self._H, self._W):
                        continue
                    c = detect_disk(to_lum(data))
                    if c is not None:
                        found.append(c)
                except Exception:
                    continue
            if found:
                rs = np.array([c[2] for c in found])
                r_med = float(np.median(rs))
                keep = [c for c in found if abs(c[2] - r_med) < 0.15 * r_med]
                if not keep:
                    keep = found
                d = (float(np.median([c[0] for c in keep])),
                     float(np.median([c[1] for c in keep])),
                     float(np.median([c[2] for c in keep])))
                src = _("median of {v0}/{v1} exposure(s)").format(v0=len(keep), v1=len(found))
                if len(found) > len(keep):
                    self._log(_("   {v0} outlier detection(s) discarded.").format(v0=len(found)-len(keep)))

        # 3) En dernier recours seulement : l'image de base.
        if d is None:
            c = detect_disk(to_lum(self.base))
            if c is not None:
                d, src = c, _("base image (to be checked)")

        if d is not None:
            self.cx, self.cy, r = d
            self.spn_r.blockSignals(True)
            self.spn_r.setValue(int(round(r)))
            self.spn_r.blockSignals(False)
            self._log(_("Disc detected ({src}): centre ({cx:.0f}, {cy:.0f}), radius {r:.0f} px.").format(src=src, cx=self.cx, cy=self.cy, r=r))
        else:
            self.cx, self.cy = self._W / 2.0, self._H / 2.0
            self._log(_("⚠ Disc not detected, even on the exposures — centre in the middle. Set it by "
                        "click-drag, and the radius with Shift+wheel."))
        self.lbl_center.setText(_("centre: ({cx:.0f}, {cy:.0f})").format(cx=self.cx, cy=self.cy))
        self._draw_overlay()

    def _on_center_at(self, sx, sy):
        if self.base is None:
            return
        self.cx = float(sx); self.cy = float(self._H - 1 - sy)
        self.lbl_center.setText(_("centre: ({cx:.0f}, {cy:.0f})").format(cx=self.cx, cy=self.cy))
        self._draw_overlay()

    def _on_radius_delta(self, direction):
        step = max(1, int(self.spn_r.value() * 0.03))
        self.spn_r.setValue(self.spn_r.value() + direction * step)

    def _draw_overlay(self):
        for it in self._overlay:
            self._scene.removeItem(it)
        self._overlay.clear()
        if self.base is None:
            return
        sx = self.cx; sy = self._H - 1 - self.cy
        pen = QPen(QColor("#ff3333")); pen.setCosmetic(True); pen.setWidth(2)
        L = 12
        self._overlay.append(self._scene.addLine(sx - L, sy, sx + L, sy, pen))
        self._overlay.append(self._scene.addLine(sx, sy - L, sx, sy + L, pen))
        R = self.spn_r.value()
        if R > 0:
            penc = QPen(QColor("#33aaff")); penc.setCosmetic(True); penc.setWidth(2)
            self._overlay.append(self._scene.addEllipse(sx - R, sy - R, 2*R, 2*R, penc))
        # étoiles retenues (après composition)
        pens = QPen(QColor("#ffe066")); pens.setCosmetic(True); pens.setWidth(1)
        for (y, x) in self._stars[:400]:
            syy = self._H - 1 - y
            self._overlay.append(self._scene.addEllipse(x - 6, syy - 6, 12, 12, pens))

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
    #  Composition
    # =========================================================================
    def _compose(self):
        if self.base is None:
            self._log(_("No base image.")); return
        R = float(self.spn_r.value())
        if R <= 0:
            self._log(_("⚠ Lunar radius is zero — click “Detect the centre”.")); return
        needs = (self.grp_moon.isChecked() or self.grp_prom.isChecked()
                 or self.grp_star.isChecked() or self.grp_ref.isChecked())
        if not needs:
            self._log(_("No layer enabled.")); return
        if not self._items:
            self._log(_("⚠ Add the aligned exposures (FITS or Folder).")); return

        params = {
            "base": self.base, "items": list(self._items),
            "cx": self.cx, "cy": self.cy, "R": R,
            "moon_on":  self.grp_moon.isChecked(),
            "n_long":   self.spn_nlong.value(),
            "moon_dehalo": self.chk_dehalo.isChecked(),
            "moon_level":  self.spn_mlevel.value() / 100.0,
            "moon_floor":  self.spn_mfloor.value() / 100.0,
            "moon_skip_dark": self.chk_skip_dark.isChecked(),
            "ref_on":   self.grp_ref.isChecked(),
            "ref_path": self.cmb_ref.currentData(),
            "ref_reach": self.spn_rreach.value() / 100.0,
            "ref_opacity": self.spn_ropac.value() / 100.0,
            "ref_thr": self.spn_rthr.value() / 100.0,
            "prom_on":  self.grp_prom.isChecked(),
            "n_short":  self.spn_nshort.value(),
            "prom_thick": float(self.spn_thick.value()),
            "prom_level": self.spn_plevel.value() / 100.0,
            "prom_chroma": self.spn_chroma.value(),
            "prom_ha":     self.spn_ha.value(),
            "neutral":     self.spn_neutral.value(),
            "neutral_wb":  self.chk_wb.isChecked(),
            "purify":      self.spn_purify.value(),
            "disc_grey":   self.chk_disc.isChecked(),
            "stars_on": self.grp_star.isChecked(),
            "star_ksig": self.spn_ksig.value(),
            "star_rmin": self.spn_rmin.value() * R,
            "star_confirm": self.chk_confirm.isChecked(),
            "star_level": self.spn_slevel.value() / 100.0,
        }
        self.btn_go.setEnabled(False)
        self.btn_save.setEnabled(False)
        self._set_primary(self.btn_go, True)
        self._set_primary(self.btn_save, False)
        self.prog.setValue(0)
        self.btn_abort.setEnabled(True)
        self._log(_("━━ Composing…"))
        self._worker = ComposeWorker(params)
        self._worker.progress.connect(lambda v, m: (self.prog.setValue(v), self._log(m)))
        self._worker.done.connect(self._on_done)
        self._worker.error.connect(lambda e: self._log(f"✗ {e}"))
        # `finished` part dans tous les cas (fin, erreur, arrêt) : c'est lui qui
        # rend la main, sinon un arrêt laisserait « Composer » grisé.
        self._worker.finished.connect(self._on_worker_finished)
        self._worker.start()

    def _abort(self):
        if self._worker and self._worker.isRunning():
            self._worker.abort()
            self.btn_abort.setEnabled(False)
            self._log(_("⏹ Stop requested — finishing the current step…"))

    def _on_worker_finished(self):
        self.btn_go.setEnabled(True)
        self.btn_abort.setEnabled(False)
        if self._worker is not None and getattr(self._worker, "_abort", False):
            self.prog.setValue(0)
            # Le vert reste sur « Composer » : rien de nouveau n'est à
            # enregistrer, et `btn_save` n'a pas été réactivé.
            self._log(_("⏹ Composition interrupted — nothing was produced."))

    @staticmethod
    def _set_primary(button, on):
        """Met (ou retire) le vert d'action principale sur un bouton.

        L'action qui compte se déplace : tant que rien n'est composé, c'est
        « Composer » ; une fois le résultat affiché, c'est « Enregistrer »,
        sans quoi une composition peut se perdre en fermant la fenêtre.

        Qt ne réévalue pas la feuille de style quand le nom d'objet change :
        il faut dépolir puis repolir.
        """
        button.setObjectName("BtnGo" if on else "")
        button.style().unpolish(button)
        button.style().polish(button)

    def _on_done(self, result, stars):
        self.result = result
        self._stars = list(stars)
        self.btn_go.setEnabled(True)
        self.btn_save.setEnabled(True)
        self._set_primary(self.btn_go, False)
        self._set_primary(self.btn_save, True)
        self._show(autostretch_display(result))
        self._log(_("✓ Composition ready (autostretch preview). Adjust the levels or save, then GHS in "
                    "Siril."))

    def _save_load(self):
        if self.result is None:
            return
        default = str(Path(os.getcwd()) / "hdr_composite.fit")   # dossier Siril
        f, __ = QFileDialog.getSaveFileName(self, _("Save the composite"),
                                           default, _("FITS (*.fit *.fits)"))
        if not f:
            return
        try:
            save_fits(self.result, f)
            self._log(_("✓ Saved: {f}").format(f=f))
            try:
                try:
                    self.siril.cmd("set32bits")
                except Exception:
                    pass
                self.siril.cmd(f'load "{Path(f).with_suffix("")}"')
                self.siril.log(_("EclipseHDR-5-Composite — loaded: {name}").format(name=Path(f).name))
                self._log(_("✓ Loaded in Siril (32 bits)."))
            except Exception:
                self._log(_("✓ Saved (load it manually)."))
        except Exception as e:
            self._log(f"✗ {e}")

    # =========================================================================
    def _log(self, msg):
        self.log.append(msg)
        self.log.ensureCursorVisible()
        self.statusBar().showMessage(msg)

    def closeEvent(self, event):
        # On ne détruit JAMAIS la fenêtre avec un thread encore vivant derrière
        # elle : il écrit dans des tableaux que la fenêtre détient.
        # `wait(4000)` rendait la main au bout de 4 s même si le thread
        # tournait encore — et `requestInterruption()` n'était vérifié nulle
        # part, donc ne hâtait rien. On demande maintenant un vrai arrêt, on
        # masque la fenêtre pour que la fermeture paraisse immédiate, et on
        # attend la fin réelle.
        busy = [w for w in (self._loader, self._worker) if w and w.isRunning()]
        if busy:
            for w in busy:
                if hasattr(w, "abort"):
                    w.abort()
                else:
                    w.requestInterruption()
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
    "different dimensions: {name}":
        "dimensions différentes : {name}",
    "Stacking the {n} long exposures ({v1})…":
        "Empilement des {n} poses longues ({v1})…",
    "exposures and HDR have different dimensions":
        "poses et HDR de dimensions différentes",
    "Moon layer — removing the inner halo…":
        "Couche Lune — retrait du halo interne…",
    "black disc (no signal)":
        "disque noir (aucun signal)",
    "no structure above the noise (SNR {snr:.2f})":
        "aucune structure au-dessus du bruit (SNR {snr:.2f})",
    "Moon layer SKIPPED: {raison}. No earthshine was recorded — amplifying it would only add grain. Use “Disc floor” for a cosmetic rendering.":
        "Couche Lune IGNORÉE : {raison}. Aucune lumière cendrée n'a été enregistrée — l'amplifier n'ajouterait que du grain. Utilisez « Plancher du disque » pour un rendu.",
    "⚠ Lunar disc: {raison}. The layer will amplify noise — tick “Skip if disc is empty”.":
        "⚠ Disque lunaire : {raison}. La couche va amplifier du bruit — cochez « Ignorer si disque vide ».",
    "Lunar disc: structure detected (SNR {snr:.1f}) — usable earthshine.":
        "Disque lunaire : structure détectée (SNR {snr:.1f}) — clair de Terre exploitable.",
    "Moon layer injected (level {v0:.1f} %, gain ×{g:.3g}).":
        "Couche Lune injectée (niveau {v0:.1f} %, gain ×{g:.3g}).",
    "Disc floor: {lvl:.4g} ({v1:.2f} % of the corona).":
        "Plancher du disque : {lvl:.4g} ({v1:.2f} % de la couronne).",
    "Prominence layer — {n} short exposure(s)…":
        "Couche protubérances — {n} pose(s) courte(s)…",
    "Prominences injected (level {v0:.0f} %, gain ×{g:.3g}).":
        "Protubérances injectées (niveau {v0:.0f} %, gain ×{g:.3g}).",
    "Detecting stars (outside the corona)…":
        "Détection des étoiles (hors couronne)…",
    "{v0} star(s) kept.":
        "{v0} étoile(s) retenue(s).",
    "Stars boosted (gain ×{g:.3g}).":
        "Étoiles rehaussées (gain ×{g:.3g}).",
    "Neutralising the corona…":
        "Neutralisation de la couronne…",
    "Corona neutralised (R/G/B balance ×{v0:.3f}/{v1:.3f}/{v2:.3f}).":
        "Couronne neutralisée (balance R/V/B ×{v0:.3f}/{v1:.3f}/{v2:.3f}).",
    "Pure red: green removed on {touched} hot px (yellow/orange → red).":
        "Rouge pur : vert retiré sur {touched} px chauds (jaune/orange → rouge).",
    "Disc: {cur:.5g} → {new:.5g} (sky background {lvl:.5g}).":
        "Disque : {cur:.5g} → {new:.5g} (fond de ciel {lvl:.5g}).",
    "⚠ Disc: no usable sky-background area — level unchanged.":
        "⚠ Disque : pas de zone de fond de ciel exploitable — niveau inchangé.",
    "⚠ Disc: radius {R:.0f} px too small — background levelling not applied.":
        "⚠ Disque : rayon {R:.0f} px trop petit — mise au niveau du fond non appliquée.",
    "Inner corona layer — reference exposure {name}…":
        "Couche couronne interne — pose de référence {name}…",
    "reference exposure and base have different dimensions":
        "pose de référence et base de dimensions différentes",
    "⚠ Inner corona layer skipped: too few valid pixels (saturated or below the noise).":
        "⚠ Couche couronne interne ignorée : trop peu de pixels valides (saturés ou sous le bruit).",
    "Inner corona overlaid: mask over {cover:.1f} % of the image, {sat} saturated px of which {recol} recoloured from their surroundings, level re-matched per radius (median gain ×{gain:.3g}).":
        "Couronne interne superposée : masque sur {cover:.1f} % de l'image, {sat} px saturés dont {recol} recolorés d'après leur pourtour, niveau recalé par rayon (gain médian ×{gain:.3g}).",
    "Composition finished.":
        "Composition terminée.",
    "Fit image to window":
        "Ajuster l'image à la fenêtre",
    "Actual size: one image pixel = one screen pixel":
        "Taille réelle : un pixel image = un pixel écran",
    "Zoom in":
        "Zoom avant",
    "Zoom out":
        "Zoom arrière",
    "EclipseHDR 5 · Composite — Moon, prominences, stars — v{VERSION}":
        "EclipseHDR 5 · Composite — Lune, protubérances, étoiles — v{VERSION}",
    "Base image (merged HDR)":
        "Image de base (HDR fusionné)",
    "⟳ Siril image":
        "⟳ Image Siril",
    "File…":
        "Fichier…",
    "Aligned exposures (the ones from FusionHDR)":
        "Poses alignées (celles de FusionHDR)",
    "File":
        "Fichier",
    "Exp (s)":
        "Expo (s)",
    "Add:":
        "Ajouter :",
    "Folder":
        "Dossier",
    "Remove all":
        "Tout retirer",
    "Lunar disc":
        "Disque lunaire",
    "◎ Detect the centre":
        "◎ Détecter le centre",
    "centre: —":
        "centre : —",
    "Radius (px):":
        "Rayon (px) :",
    "☾ Moon — earthshine":
        "☾ Lune — clair de Terre",
    "Long exposures (N):":
        "Poses longues (N) :",
    "Remove the inner halo":
        "Retirer le halo interne",
    "Level (% corona):":
        "Niveau (% couronne) :",
    "The median of the earthshine disc is brought to this % of the inner corona (P99.9 of the HDR). Cosmetic: adjust.":
        "La médiane du disque cendré est amenée à ce % de la couronne interne (P99,9 du HDR). Esthétique : ajustez.",
    "Disc floor (%):":
        "Plancher du disque (%) :",
    "Raises the disc to a uniform dark grey, as a % of the corona.\nInvents no detail — purely cosmetic — but the disc stops\nreading as a black hole in the image. Use it when your long\nexposures contain NO earthshine (the log says so).\n0.10 to 0.30 % is generally enough.":
        "Relève le disque à un gris sombre uniforme, en % de la couronne.\nN'invente aucun détail — purement cosmétique — mais le disque cesse\nde lire comme un trou noir dans l'image. À utiliser quand vos poses\nlongues ne contiennent PAS de lumière cendrée (le journal le dit).\n0,10 à 0,30 % suffit généralement.",
    "Skip if disc is empty (no earthshine)":
        "Ignorer si disque vide (pas de clair de Terre)",
    "Measures the structure present in the disc and compares it with the noise.\nIf the long exposures are black there — the usual case: earthshine\nneeds several seconds of exposure — the layer is simply skipped,\ninstead of amplifying grain. The log gives the reason.\nThe “Disc floor” is still applied.":
        "Mesure la structure présente dans le disque et la compare au bruit.\nSi les poses longues y sont noires — cas courant : le clair de Terre\ndemande plusieurs secondes de pose — la couche est simplement passée,\nau lieu d'amplifier du grain. Le journal indique la raison.\nLe « Plancher du disque » reste appliqué, lui.",
    "🌟 Inner corona — reference exposure":
        "🌟 Couronne interne — pose de référence",
    "Exposure:":
        "Pose :",
    "The exposure (among those in the list) that renders the corona\nnear the limb best. It is overlaid on Corona's result; its\ncontent makes the mask: radial window, saturated zones excluded,\nsignal above the noise. Its level is re-matched radius by radius\nto the base: only its structure and colour are taken.":
        "La pose (parmi celles de la liste) qui rend le mieux la couronne\nproche du limbe. Elle est superposée au résultat de Corona ; son\ncontenu fait le masque : fenêtre radiale, zones saturées exclues,\nsignal au-dessus du bruit. Son niveau est recalé rayon par rayon\nsur la base : seules sa structure et sa couleur sont reprises.",
    "Reach (% of radius):":
        "Portée (% du rayon) :",
    "How far the exposure replaces the base, from the limb. The outer edge of the mask is a fade.":
        "Jusqu'où la pose remplace la base, depuis le limbe. Le bord extérieur du masque est un fondu.",
    "Min. brightness (% of max):":
        "Luminosité min. (% du max) :",
    "Overlays only what is BRIGHT enough in the exposure: black and\ndark areas are left to the base. Threshold as a % of the brightest\npoint of the exposure in the zone; soft transition from 0.5× to 1.5× the\nthreshold. 0 = no threshold (only the noise is discarded).":
        "Ne superpose que ce qui est assez LUMINEUX dans la pose : le noir et\nle sombre sont laissés à la base. Seuil en % du point le plus clair\nde la pose dans la zone ; transition douce de 0,5× à 1,5× le seuil.\n0 = aucun seuil (seul le bruit est écarté).",
    "Opacity (%):":
        "Opacité (%) :",
    "🔥 Prominences — short exposures":
        "🔥 Protubérances — poses courtes",
    "Short exposures (N):":
        "Poses courtes (N) :",
    "Ring thickness (px):":
        "Épaisseur anneau (px) :",
    "Thin (2–8 px) = limb prominences only; wide = risk of boosting the roots of the streamers.":
        "Fin (2–8 px) = protubérances du limbe seulement ; large = risque de booster les racines des streamers.",
    "Colour saturation (×):":
        "Saturation couleur (×) :",
    "Pre-amplifies the colour of the prominences so that it survives the GHS stretch (which crushes chrominance near white).":
        "Pré-amplifie la couleur des protubérances pour qu'elle survive à l'étirement GHS (qui écrase la chrominance près du blanc).",
    "Hα (red) selectivity:":
        "Sélectivité Hα (rouge) :",
    "Boosts only what is truly RED (Hα). The corona is white,\nthe prominences red: it is the most reliable discriminant\nwhere they drown in a bright corona.\n0 = any local excess; 1 = red only.":
        "Ne rehausse que ce qui est réellement ROUGE (Hα). La couronne est\nblanche, les protubérances rouges : c'est le discriminant le plus\nsûr là où elles se noient dans une couronne brillante.\n0 = tout excès local ; 1 = uniquement le rouge.",
    "✶ Stars — detection + boost":
        "✶ Étoiles — détection + rehaussement",
    "Threshold (σ):":
        "Seuil (σ) :",
    "Min radius (× Moon R):":
        "Rayon min (× R lune) :",
    "Below this, the corona dominates: no detection.":
        "En deçà, la couronne domine : pas de détection.",
    "Cross-confirmation (2 half-stacks)":
        "Confirmation croisée (2 demi-empilements)",
    "Corona — colour":
        "Couronne — couleur",
    "Neutralise (Hα preserved):":
        "Neutraliser (Hα préservé) :",
    "The K corona is physically WHITE: any tint is an\nartefact. Desaturating it maximises the saturation CONTRAST with the\nred prominences — the absolute saturation can then be raised\nwith a slider in any photo software.\n0 = unchanged · 1 = perfectly neutral corona.":
        "La couronne K est physiquement BLANCHE : toute teinte est un\nartefact. La désaturer maximise le RAPPORT de saturation avec les\nprotubérances rouges — la saturation absolue se remonte ensuite\nd'un curseur dans n'importe quel logiciel photo.\n0 = inchangé · 1 = couronne parfaitement neutre.",
    "Remove the colour cast (balance on the corona)":
        "Retirer la dominante (balance sur la couronne)",
    "Equalises the channels on the corona alone, excluding red pixels so as not to whiten the prominences.":
        "Égalise les canaux sur la couronne seule, en excluant les pixels rouges pour ne pas blanchir les protubérances.",
    "Pure red (removes green):":
        "Rouge pur (retire le vert) :",
    "On pixels where red dominates blue, pulls green towards\nblue: yellow/orange becomes a true red again. White and\nblue do not move.\nMore aggressive than Siril's SCNR, which merely caps\ngreen at the neutral level. 0 = unchanged.":
        "Sur les pixels où le rouge domine le bleu, ramène le vert vers le\nbleu : le jaune/orange redevient un rouge franc. Le blanc et le\nbleu ne bougent pas.\nPlus agressif que le SCNR de Siril, qui se contente de plafonner\nle vert au niveau neutre. 0 = inchangé.",
    "Disc at background level (never black)":
        "Disque au niveau du fond (jamais noir)",
    "Final guarantee: if a layer left the disc darker than the sky\nbackground (the Moon layer replaces it with the stack of the long\nexposures, black if there is no earthshine), it is brought back\nto the background level. No effect if Corona already did it.":
        "Garantie finale : si une couche a laissé le disque plus sombre que\nle fond de ciel (la couche Lune le remplace par l'empilement des\nposes longues, noir s'il n'y a pas de clair de Terre), il est\nramené au niveau du fond. Sans effet si Corona l'a déjà fait.",
    "Click-drag = centre · Shift+wheel = radius · wheel = zoom. Cosmetic composite: adjust the levels by eye, then GHS in Siril.":
        "Clic-glissé = centre · Maj+molette = rayon · molette = zoom. Composite esthétique : niveaux à ajuster à l'œil, puis GHS dans Siril.",
    "▶  Compose":
        "▶  Composer",
    "Save + load in Siril":
        "Enregistrer + charger dans Siril",
    "⏹  Stop":
        "⏹  Arrêter",
    "Interrupts the composition in progress. The response is not\ninstantaneous: the stop is checked between two\nsteps, and at each exposure during stacking.":
        "Interrompt la composition en cours. La réponse n'est\npas instantanée : l'arrêt est examiné entre deux\nétapes, et à chaque pose lors de l'empilement.",
    "Loading…":
        "Chargement…",
    "Loading the base image…":
        "Chargement de l'image de base…",
    "Open the HDR":
        "Ouvrir le HDR",
    "Base {W}×{H} ({v2}) loaded.":
        "Base {W}×{H} ({v2}) chargée.",
    "⚠ {miss} exposure(s) without EXPTIME — they will be treated as the shortest.":
        "⚠ {miss} pose(s) sans EXPTIME — elles seront traitées comme les plus courtes.",
    "+ {added} exposure(s), sorted by exposure.":
        "+ {added} pose(s), triées par exposition.",
    "Add exposures":
        "Ajouter des poses",
    "Exposures folder":
        "Dossier des poses",
    "No FITS in this folder.":
        "Aucun FITS dans ce dossier.",
    "header of {name}":
        "en-tête de {name}",
    "Searching for the disc on the exposures (most reliable source)…":
        "Recherche du disque sur les poses (source la plus fiable)…",
    "median of {v0}/{v1} exposure(s)":
        "médiane de {v0}/{v1} pose(s)",
    "   {v0} outlier detection(s) discarded.":
        "   {v0} détection(s) aberrante(s) écartée(s).",
    "base image (to be checked)":
        "image de base (à vérifier)",
    "Disc detected ({src}): centre ({cx:.0f}, {cy:.0f}), radius {r:.0f} px.":
        "Disque détecté ({src}) : centre ({cx:.0f}, {cy:.0f}), rayon {r:.0f} px.",
    "⚠ Disc not detected, even on the exposures — centre in the middle. Set it by click-drag, and the radius with Shift+wheel.":
        "⚠ Disque non détecté, même sur les poses — centre au milieu. Réglez au clic-glissé, et le rayon à Maj+molette.",
    "centre: ({cx:.0f}, {cy:.0f})":
        "centre : ({cx:.0f}, {cy:.0f})",
    "No base image.":
        "Aucune image de base.",
    "⚠ Lunar radius is zero — click “Detect the centre”.":
        "⚠ Rayon lunaire nul — cliquez « Détecter le centre ».",
    "No layer enabled.":
        "Aucune couche activée.",
    "⚠ Add the aligned exposures (FITS or Folder).":
        "⚠ Ajoutez les poses alignées (FITS ou Dossier).",
    "━━ Composing…":
        "━━ Composition…",
    "⏹ Stop requested — finishing the current step…":
        "⏹ Arrêt demandé — fin de l'étape en cours…",
    "⏹ Composition interrupted — nothing was produced.":
        "⏹ Composition interrompue — rien n'a été produit.",
    "✓ Composition ready (autostretch preview). Adjust the levels or save, then GHS in Siril.":
        "✓ Composition prête (aperçu autostretch). Ajustez les niveaux ou enregistrez, puis GHS dans Siril.",
    "Save the composite":
        "Enregistrer le composite",
    "✓ Saved: {f}":
        "✓ Enregistré : {f}",
    "EclipseHDR-5-Composite — loaded: {name}":
        "EclipseHDR-5-Composite — chargé : {name}",
    "✓ Loaded in Siril (32 bits).":
        "✓ Chargé dans Siril (32 bits).",
    "✓ Saved (load it manually).":
        "✓ Enregistré (chargez-le manuellement).",
    "colour":
        "couleur",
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
    win = CompositeWindow(siril)
    win.show()
    app.exec()


if __name__ == "__main__":
    main()
