#!/usr/bin/env python3
"""
Extraction d'images Sentinel-2 L2A (réflectance de surface, corrigée de l'atmosphère) sur une
emprise, sans compte ni clé : catalogue STAC public Earth Search (Element84) et images COG
hébergées sur AWS. Seuls les pixels de l'emprise sont téléchargés (lecture par fenêtre).

Pour chaque date retenue, écrit dans <dossier>/ :
  S2_<date>_<tuile>.tif  GeoTIFF multibande, réflectance (0-1), grille NATIVE de Sentinel-2
                         (UTM, 10 m, sans rééchantillonnage). Bandes, dans l'ordre :
                         B02 bleu, B03 vert, B04 rouge, B05-B07 red-edge, B08 PIR, B8A PIR étroit,
                         B11 SWIR1, B12 SWIR2 (les bandes à 20 m sont ramenées à 10 m au plus proche)
  S2_<date>_<tuile>_ndvi.tif  NDVI = (B08 - B04) / (B08 + B04)
  S2_<date>_<tuile>_scl.tif   classification de scène ESA (4 = végétation, 8/9 = nuages, 3 = ombre)
  S2_dates.csv           date, tuile, couverture nuageuse de la scène et part de pixels clairs sur l'emprise

Exemples :
  # Zone de 200 m autour du scan BSA (Gradignan), un mois autour de la date du scan
  python extract_Sentinel2.py --lonlat -0.61404 44.79122 -0.61151 44.79302 \\
      --debut 2026-06-01 --fin 2026-07-10 -o sentinel2_bsa

  # Même zone élargie à 1 km (une emprise de 200 m ne fait que 20 x 20 pixels)
  python extract_Sentinel2.py --bbox 413859 6416366 414859 6417366 \\
      --debut 2026-06-01 --fin 2026-07-10 -o sentinel2_bsa_1km
"""

import argparse
import csv
import sys
from pathlib import Path

import numpy as np
import rasterio
import requests
from rasterio.enums import Resampling
from rasterio.warp import transform_bounds
from rasterio.windows import from_bounds

from ign_commun import CRS, ajouter_emprise, emprise_l93

STAC = "https://earth-search.aws.element84.com/v1/search"
BANDES = [("B02", "blue"), ("B03", "green"), ("B04", "red"), ("B05", "rededge1"),
          ("B06", "rededge2"), ("B07", "rededge3"), ("B08", "nir"), ("B8A", "nir08"),
          ("B11", "swir16"), ("B12", "swir22")]
SCL_CLAIR = {4, 5, 6, 7, 11}   # végétation, sol nu, eau, non classé, neige


def chercher_scenes(bbox_wgs84, debut, fin, nuages_max):
    corps = {"collections": ["sentinel-2-l2a"], "bbox": list(bbox_wgs84),
             "datetime": f"{debut}T00:00:00Z/{fin}T23:59:59Z",
             "query": {"eo:cloud_cover": {"lt": nuages_max}}, "limit": 100}
    scenes = []
    while True:
        r = requests.post(STAC, json=corps, timeout=60)
        r.raise_for_status()
        js = r.json()
        scenes += js["features"]
        suivant = [l for l in js.get("links", []) if l.get("rel") == "next"]
        if not suivant:
            break
        corps = suivant[0].get("body", corps)
    # Une scène par (date, tuile) : on garde le traitement le plus récent
    uniques = {}
    for s in scenes:
        cle = (s["properties"]["datetime"][:10], s["properties"]["s2:mgrs_tile"]
               if "s2:mgrs_tile" in s["properties"] else s["id"].split("_")[1])
        uniques[cle] = s
    return [uniques[k] for k in sorted(uniques)]


def lire_bande(asset, bbox_l93, ref=None):
    """Lit la fenêtre de l'emprise dans un COG distant et applique échelle/décalage."""
    with rasterio.open(asset["href"]) as src:
        b = transform_bounds(CRS, src.crs, *bbox_l93, densify_pts=21)
        if ref is None:
            win = from_bounds(*b, transform=src.transform).round_offsets().round_lengths()
            data = src.read(1, window=win, boundless=True, fill_value=0)
            profil = dict(crs=src.crs, transform=src.window_transform(win),
                          width=data.shape[1], height=data.shape[0])
        else:   # bande à 20 m : lue directement sur la grille 10 m de référence
            win = from_bounds(*rasterio.transform.array_bounds(ref["height"], ref["width"], ref["transform"]),
                              transform=src.transform)
            data = src.read(1, window=win, out_shape=(ref["height"], ref["width"]), boundless=True,
                            fill_value=0, resampling=Resampling.nearest)
            profil = ref
    rb = (asset.get("raster:bands") or [{}])[0]
    # Le catalogue annonce offset = -0.1 (décalage BOA_ADD_OFFSET des produits ESA depuis 2022),
    # mais les COG Earth Search sont DÉJÀ corrigés : on trouve des valeurs brutes < 1000 en forêt
    # (rouge ~300 = 3 %). Appliquer ce décalage donnerait des réflectances négatives et un NDVI
    # hors de [-1, 1]. On n'applique donc que le facteur d'échelle (0.0001).
    return data, profil, rb.get("scale", 1.0), 0.0, rb.get("nodata", 0)


def ecrire(path, arr, profil, noms=None, dtype="float32", nodata=np.nan):
    arr = arr if arr.ndim == 3 else arr[None]
    with rasterio.open(path, "w", driver="GTiff", count=arr.shape[0], dtype=dtype, nodata=nodata,
                       compress="deflate", **profil) as dst:
        dst.write(arr.astype(dtype))
        for i, n in enumerate(noms or [], 1):
            dst.set_band_description(i, n)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ajouter_emprise(p)
    p.add_argument("--debut", required=True, help="AAAA-MM-JJ")
    p.add_argument("--fin", required=True, help="AAAA-MM-JJ")
    p.add_argument("--nuages-max", type=float, default=40, help="couverture nuageuse max de la scène (%%)")
    p.add_argument("--clair-min", type=float, default=90, help="part min de pixels clairs sur l'emprise (%%)")
    p.add_argument("-o", "--out", default="sentinel2")
    a = p.parse_args()

    bbox = emprise_l93(a)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    scenes = chercher_scenes(transform_bounds(CRS, "EPSG:4326", *bbox, densify_pts=21),
                             a.debut, a.fin, a.nuages_max)
    print(f"{len(scenes)} scène(s) avec moins de {a.nuages_max:g} % de nuages entre {a.debut} et {a.fin}")

    lignes = []
    for s in scenes:
        date = s["properties"]["datetime"][:10]
        tuile = s["id"].split("_")[1]
        nom = f"S2_{date}_{tuile}"

        # Masque de nuages d'abord : on n'écrit pas les dates nuageuses sur la zone
        _, ref, _, _, _ = lire_bande(s["assets"]["red"], bbox)   # grille 10 m de référence
        scl, _, _, _, _ = lire_bande(s["assets"]["scl"], bbox, ref)
        clair = 100 * np.isin(scl, list(SCL_CLAIR)).mean()
        lignes.append(dict(date=date, tuile=tuile, nuages_scene=round(s["properties"]["eo:cloud_cover"], 1),
                           clair_emprise=round(clair, 1), retenue=clair >= a.clair_min))
        if clair < a.clair_min:
            print(f"  {date} {tuile} : {clair:5.1f} % de pixels clairs -> ignorée")
            continue

        cube = []
        for code, cle in BANDES:
            data, _, ech, dec, nd = lire_bande(s["assets"][cle], bbox, ref)
            refl = data.astype("float32") * ech + dec
            refl[data == nd] = np.nan
            cube.append(refl)
        cube = np.stack(cube)
        ecrire(out / f"{nom}.tif", cube, ref, [c for c, _ in BANDES])
        rouge, pir = cube[2], cube[6]
        with np.errstate(invalid="ignore", divide="ignore"):
            ndvi = (pir - rouge) / (pir + rouge)
        ecrire(out / f"{nom}_ndvi.tif", ndvi, ref, ["NDVI"])
        ecrire(out / f"{nom}_scl.tif", scl, ref, ["SCL"], dtype="uint8", nodata=0)
        print(f"  {date} {tuile} : {clair:5.1f} % clairs, {ref['width']} x {ref['height']} px, "
              f"NDVI moyen {np.nanmean(ndvi):.2f} -> {nom}.tif")

    with open(out / "S2_dates.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(lignes[0]) if lignes else ["date"])
        w.writeheader()
        w.writerows(lignes)
    if not any(l["retenue"] for l in lignes):
        sys.exit("Aucune date assez claire : élargir la période ou baisser --clair-min.")
    print(f"\nRésultats dans {out}/ (grille Sentinel-2 native, {ref['crs']})")


if __name__ == "__main__":
    main()
