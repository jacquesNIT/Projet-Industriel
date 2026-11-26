#!/usr/bin/env python3
"""
Téléchargement sélectif du jeu de données « Harmonized European TLS forest dataset »
(FU Berlin, Zenodo, CC BY 4.0, DOI 10.5281/zenodo.18670608).

Chaque campagne est publiée sous forme d'un unique zip de 10 à 25 Go. Ce script lit le zip
À DISTANCE (requêtes HTTP partielles) et n'extrait que les fichiers demandés : README,
tableau récapitulatif, shapefiles et le nuage de points des placettes choisies.

Campagnes disponibles (code : région, identifiant Zenodo) :
  ES : Galice, Espagne (pin sylvestre)       18846019
  BB : Brandebourg, Allemagne                18670636
  CZ : Tchéquie                              18670739
  LP : La Palma, Canaries (pin des Canaries) 18847411
  NO : Østlandet, Norvège                    18847503

Exemples :
  # Liste des placettes et de leurs caractéristiques (quelques Ko téléchargés)
  python telecharger_placettes.py --campagne ES --liste

  # Placette ES_12 (la plus légère : 0,57 Go) dans ./donnees/
  python telecharger_placettes.py --campagne ES --placettes ES_12

  # Métadonnées + arbres de référence de toutes les placettes, sans les nuages
  python telecharger_placettes.py --campagne ES --sans-nuage

Citer en cas d'utilisation : le record de la campagne, le record 10.5281/zenodo.18670608 et
l'article de données (Data in Brief, 10.1016/j.dib.2026.113024).
"""

import argparse
import csv
import io
import sys
import time
import zipfile
import zlib
from pathlib import Path

import requests

CAMPAGNES = {"ES": 18846019, "BB": 18670636, "CZ": 18670739, "LP": 18847411, "NO": 18847503}
DOSSIER_DEFAUT = Path(__file__).resolve().parent / "donnees"
BLOC = 8 << 20  # 8 Mo par morceau lors du téléchargement
ESSAIS = 10     # nombre de reprises si la connexion est coupée


class FichierHTTP:
    """Fichier distant en lecture seule, accessible par requêtes HTTP « Range »."""

    def __init__(self, url, session):
        self.s = session
        r = self.s.head(url, allow_redirects=True, timeout=60)
        r.raise_for_status()
        self.url = r.url
        self.size = int(r.headers["Content-Length"])
        self.pos = 0

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = offset if whence == 0 else self.pos + offset if whence == 1 else self.size + offset
        return self.pos

    def read(self, n=-1):
        if n is None or n < 0:
            n = self.size - self.pos
        if n == 0 or self.pos >= self.size:
            return b""
        fin = min(self.size, self.pos + n) - 1
        r = self.s.get(self.url, headers={"Range": f"bytes={self.pos}-{fin}"}, timeout=120)
        if r.status_code != 206:
            raise RuntimeError(f"Le serveur refuse les requêtes partielles (HTTP {r.status_code})")
        self.pos += len(r.content)
        return r.content


def url_zip(session, record):
    r = session.get(f"https://zenodo.org/api/records/{record}", timeout=60)
    r.raise_for_status()
    zips = [f for f in r.json()["files"] if f["key"].endswith(".zip")]
    if len(zips) != 1:
        sys.exit(f"Record {record} : {len(zips)} zip trouvés, 1 attendu")
    return zips[0]["links"]["self"], zips[0]["size"]


def extraire(fh, info, dest, session):
    """Extrait une entrée du zip en UNE requête HTTP (en flux), avec contrôle CRC."""
    if dest.exists() and dest.stat().st_size == info.file_size:
        print(f"  déjà présent : {dest.name}")
        return
    dest.parent.mkdir(parents=True, exist_ok=True)

    # En-tête local : 30 octets fixes + nom + champ « extra » (longueurs lues dans l'en-tête)
    fh.seek(info.header_offset)
    entete = fh.read(30)
    if entete[:4] != b"PK\x03\x04":
        raise RuntimeError(f"En-tête local invalide pour {info.filename}")
    n_nom = int.from_bytes(entete[26:28], "little")
    n_extra = int.from_bytes(entete[28:30], "little")
    debut = info.header_offset + 30 + n_nom + n_extra
    fin = debut + info.compress_size - 1

    if info.compress_type not in (zipfile.ZIP_DEFLATED, zipfile.ZIP_STORED):
        raise RuntimeError(f"Compression {info.compress_type} non gérée ({info.filename})")

    # a) Téléchargement des octets bruts (compressés), avec REPRISE si la connexion coupe :
    #    on relance la requête à partir de la taille déjà écrite dans le fichier .part
    brut = dest.with_suffix(dest.suffix + ".part")
    gros = info.compress_size > 50 << 20
    for essai in range(1, ESSAIS + 1):
        deja = brut.stat().st_size if brut.exists() else 0
        if deja >= info.compress_size:
            break
        try:
            with session.get(fh.url, headers={"Range": f"bytes={debut + deja}-{fin}"},
                             stream=True, timeout=120) as r:
                if r.status_code != 206:
                    raise RuntimeError(f"HTTP {r.status_code}")
                with open(brut, "ab") as out:
                    for morceau in r.iter_content(BLOC):
                        out.write(morceau)
                        deja += len(morceau)
                        if gros:
                            print(f"\r  {dest.name} : {deja / 1e9:5.2f} / {info.compress_size / 1e9:.2f} Go",
                                  end="", flush=True)
        except (requests.RequestException, RuntimeError) as e:
            print(f"\n  connexion interrompue ({type(e).__name__}), reprise {essai}/{ESSAIS}...")
            time.sleep(min(60, 5 * essai))
    if gros:
        print()
    if brut.stat().st_size != info.compress_size:
        raise RuntimeError(f"Téléchargement incomplet : {info.filename} (relancer la commande pour reprendre)")

    # b) Décompression locale (si besoin) et contrôle CRC
    if info.compress_type == zipfile.ZIP_STORED:
        crc = 0
        with open(brut, "rb") as f:
            while data := f.read(BLOC):
                crc = zlib.crc32(data, crc)
        final = brut
    else:
        final = dest.with_suffix(dest.suffix + ".dezip")
        dec, crc = zlib.decompressobj(-15), 0
        with open(brut, "rb") as f, open(final, "wb") as out:
            while morceau := f.read(BLOC):
                data = dec.decompress(morceau)
                out.write(data)
                crc = zlib.crc32(data, crc)
            data = dec.flush()
            out.write(data)
            crc = zlib.crc32(data, crc)
    if final.stat().st_size != info.file_size or crc != info.CRC:
        brut.unlink()
        final.unlink(missing_ok=True)
        raise RuntimeError(f"Fichier corrompu : {info.filename} (taille ou CRC incorrects)")
    final.rename(dest)
    brut.unlink(missing_ok=True)
    if not gros:
        print(f"  {dest.name}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--campagne", default="ES", choices=CAMPAGNES)
    p.add_argument("--placettes", nargs="*", default=[], help="ex. ES_12 ES_08 (défaut : aucune)")
    p.add_argument("--sans-nuage", action="store_true",
                   help="arbres de référence de TOUTES les placettes, sans nuage de points")
    p.add_argument("--liste", action="store_true", help="affiche les placettes disponibles")
    p.add_argument("-o", "--dossier", type=Path, default=DOSSIER_DEFAUT)
    a = p.parse_args()

    s = requests.Session()
    url, taille = url_zip(s, CAMPAGNES[a.campagne])
    fh = FichierHTTP(url, s)
    z = zipfile.ZipFile(fh)
    print(f"Campagne {a.campagne} : zip de {taille / 1e9:.1f} Go, {len(z.infolist())} fichiers")

    entrees = {i.filename: i for i in z.infolist() if not i.is_dir()}
    racine = a.dossier / a.campagne

    # Toujours : README, tableau récapitulatif, emprises et positions des stations
    communs = [n for n in entrees
               if n.endswith((".txt", ".csv")) or "/shapefiles/plot_areas" in n
               or "/shapefiles/Scanpositions" in n]
    print("Métadonnées :")
    for n in communs:
        extraire(fh, entrees[n], racine / Path(n).relative_to(Path(n).parts[0]), s)

    if a.liste:
        tab = next(racine.glob("overview_table_*.csv"))
        with open(tab, newline="") as f:
            lignes = list(csv.DictReader(f))
        print(f"\n{'placette':8} {'Go':>5} {'date':>9} {'arbres':>6} {'DHP moy':>7} {'H moy':>6}  espèce")
        for l in lignes:
            print(f"{l['plot']:8} {float(l['A_filesize_GB']):5.2f} {l['B_aquisition_date_YYYYMMDD']:>9} "
                  f"{l['C_trees_n']:>6} {float(l['C_dbh_mean_m']) * 100:6.0f}cm {float(l['C_height_mean_m']):5.1f}m"
                  f"  {l['C_tree_species_main']}")
        return

    voulues = set(a.placettes)
    if a.sans_nuage:
        voulues |= {n.split("tree_positions_")[1].split(".")[0] for n in entrees if "tree_positions_" in n}
    for pl in sorted(voulues):
        fichiers = [n for n in entrees if f"tree_positions_{pl}." in n]
        if pl in a.placettes:
            fichiers += [n for n in entrees if f"/cloud_{pl}_" in n or n.endswith(f"/{pl}.png")]
        if not fichiers:
            print(f"Placette {pl} introuvable dans la campagne {a.campagne}")
            continue
        print(f"Placette {pl} :")
        for n in sorted(fichiers):
            extraire(fh, entrees[n], racine / Path(n).relative_to(Path(n).parts[0]), s)

    print(f"\nDonnées dans {racine}")


if __name__ == "__main__":
    main()
