#!/usr/bin/env python3
"""
Visualisation d'une image Sentinel-2 produite par extract_Sentinel2.py : couleurs naturelles,
fausses couleurs infrarouges et NDVI. Avec --mnh, ajoute le MNH LiDAR HD agrégé sur la grille
Sentinel-2 (hauteur moyenne par pixel de 10 m) et le nuage de points NDVI / hauteur.

La figure est enregistrée en PNG dans visual_<dossier de données>/ à la racine du projet
(ex. sentinel2_bsa/S2_2026-06-23_30TXQ.tif -> visual_sentinel2_bsa/S2_2026-06-23_30TXQ.png).

Exemples :
  python visual_Sentinel2.py sentinel2_bsa/S2_2026-06-23_30TXQ.tif
  python visual_Sentinel2.py sentinel2_bsa/S2_2026-06-23_30TXQ.tif --mnh lidar_bsa/mnh_wms_0.5m.tif --show
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.plot import plotting_extent
from rasterio.warp import reproject

PROJET = Path(__file__).resolve().parent


def etirer(rgb, p=(2, 98)):
    """Étirement de contraste par percentiles, bande par bande, pour l'affichage."""
    out = np.empty_like(rgb)
    for i in range(3):
        lo, hi = np.nanpercentile(rgb[i], p)
        out[i] = np.clip((rgb[i] - lo) / (hi - lo + 1e-9), 0, 1)
    return np.nan_to_num(np.moveaxis(out, 0, -1))


def mnh_sur_grille(mnh_path, profil, shape):
    """Agrège le MNH (0,5 m, Lambert-93) sur la grille Sentinel-2 : moyenne et taux de couvert > 5 m."""
    with rasterio.open(mnh_path) as src:
        h = src.read(1).astype("float32")
        if src.nodata is not None:
            h[h == src.nodata] = np.nan
        res = {}
        for nom, data in (("hauteur", h), ("couvert", (h > 5).astype("float32") * 100)):
            dst = np.full(shape, np.nan, dtype="float32")
            reproject(data, dst, src_transform=src.transform, src_crs=src.crs,
                      dst_transform=profil["transform"], dst_crs=profil["crs"],
                      resampling=Resampling.average, src_nodata=np.nan, dst_nodata=np.nan)
            res[nom] = dst
    return res


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("image", help="GeoTIFF multibande S2_<date>_<tuile>.tif")
    p.add_argument("--mnh", help="MNH LiDAR HD (GeoTIFF) à agréger sur la grille Sentinel-2")
    p.add_argument("-o", "--out", help="dossier de sortie (défaut visual_<dossier de données>)")
    p.add_argument("--show", action="store_true", help="afficher aussi la figure")
    a = p.parse_args()

    img = Path(a.image)
    with rasterio.open(img) as src:
        cube = src.read().astype("float32")
        b = {d: cube[i] for i, d in enumerate(src.descriptions)}
        profil = dict(transform=src.transform, crs=src.crs)
        ext = plotting_extent(src)
    with np.errstate(invalid="ignore", divide="ignore"):
        ndvi = (b["B08"] - b["B04"]) / (b["B08"] + b["B04"])

    n = 5 if a.mnh else 3
    fig, ax = plt.subplots(1, n, figsize=(4.6 * n, 4.6), constrained_layout=True)
    ax[0].imshow(etirer(np.stack([b["B04"], b["B03"], b["B02"]])), extent=ext)
    ax[0].set_title("Couleurs naturelles (B4-B3-B2)")
    ax[1].imshow(etirer(np.stack([b["B08"], b["B04"], b["B03"]])), extent=ext)
    ax[1].set_title("Fausses couleurs IR (B8-B4-B3)")
    im = ax[2].imshow(ndvi, extent=ext, cmap="RdYlGn", vmin=0, vmax=1)
    ax[2].set_title("NDVI")
    fig.colorbar(im, ax=ax[2], shrink=0.8)

    if a.mnh:
        m = mnh_sur_grille(a.mnh, profil, ndvi.shape)
        im = ax[3].imshow(m["hauteur"], extent=ext, cmap="viridis", vmin=0)
        ax[3].set_title("MNH LiDAR HD moyen par pixel (m)")
        fig.colorbar(im, ax=ax[3], shrink=0.8)
        ok = np.isfinite(ndvi) & np.isfinite(m["hauteur"])
        sc = ax[4].scatter(m["hauteur"][ok], ndvi[ok], c=m["couvert"][ok], cmap="Greens", s=14,
                           edgecolor="k", linewidth=0.2, vmin=0, vmax=100)
        r = np.corrcoef(m["hauteur"][ok], ndvi[ok])[0, 1]
        ax[4].set(xlabel="Hauteur moyenne LiDAR HD (m)", ylabel="NDVI Sentinel-2",
                  title=f"NDVI / hauteur, {ok.sum()} pixels, r = {r:.2f}")
        fig.colorbar(sc, ax=ax[4], shrink=0.8, label="couvert > 5 m (%)")
    for x in ax[:4 if a.mnh else 3]:
        x.set_xticks([]), x.set_yticks([])
    fig.suptitle(f"Sentinel-2 {img.stem}  (pixels de 10 m, {profil['crs']})")

    out = Path(a.out) if a.out else PROJET / f"visual_{img.parent.name}"
    out.mkdir(parents=True, exist_ok=True)
    chemin = out / f"{img.stem}{'_mnh' if a.mnh else ''}.png"
    fig.savefig(chemin, dpi=130)
    print(f"Figure enregistrée : {chemin}")
    if a.show:
        plt.show()


if __name__ == "__main__":
    main()
