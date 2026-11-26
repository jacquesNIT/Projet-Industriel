# Fusion multi-échelle pour l'inventaire forestier — TER CHP ENSEIRB-MATMECA

Chaîne de traitement pour estimer la hauteur, la densité et la structure des arbres en croisant
trois échelles d'observation (voir `details_synthese_TER_CHP_ENSEIRB-2.pdf`) :

```
LiDAR sol (TLS)  ──calibre──►  LiDAR aérien (LiDAR HD IGN)  ──calibre──►  Satellite (Sentinel-2)
placette ~1 ha                 parcelle → massif                           massif → région
troncs, DHP, branches          hauteur, houppiers                          NDVI, réflectances
```

Ce dépôt contient :
- des scripts **Python** (racine) pour télécharger et visualiser les données IGN (LiDAR HD,
  BD ORTHO) et Sentinel-2 sur une emprise, et pour détecter les arbres sur le MNH ;
- des scripts **R** (`Lidar_sol/`) pour traiter les nuages LiDAR terrestres avec
  [arbor](https://r-lidar.github.io/arbor_book/) et valider la chaîne sur un jeu de données ouvert.

---

## 1. Organisation du dépôt

| Chemin | Contenu |
|---|---|
| `ign_commun.py` | fonctions partagées (emprise, requêtes HTTP, lecture et affichage de rasters) |
| `extract_LidarHD.py`, `extract_BDortho.py`, `extract_Sentinel2.py` | téléchargement des données sur une emprise |
| `visual_LidarHD.py`, `visual_BDortho.py`, `visual_Sentinel2.py` | figures PNG |
| `detect_houppier.py` | détection des arbres et des houppiers sur un MNH |
| `Lidar_sol/GrosFichiers - Moreau/` | scan TLS « BSA » et scripts arbor (`Arbor_BSA.R`, `Branches_BSA.R`) |
| `Lidar_sol/Galice/` | téléchargement et validation sur le jeu TLS européen ouvert |
| `lidar_<zone>/`, `landes_pissos/`, `ortho_<zone>/`, `sentinel2_<zone>/` | données téléchargées (non suivies par git) |
| `visual_<dossier de données>/` | figures et tables produites par les scripts `visual_*` et `detect_houppier.py` |

Conventions :
- toutes les emprises se donnent en **Lambert-93** (`--bbox XMIN YMIN XMAX YMAX`, en mètres) ou
  en **WGS84** (`--lonlat LONMIN LATMIN LONMAX LATMAX`, en degrés) ;
- les données IGN sont en Lambert-93 (EPSG:2154), Sentinel-2 reste sur sa grille native
  (UTM 30N, EPSG:32630, 10 m), la campagne Galice est en UTM 29N (EPSG:25829) ;
- une figure tirée de `<dossier>/fichier.tif` est enregistrée dans `visual_<dossier>/` ;
- les rasters, nuages `.laz` et téléchargements partiels sont exclus de git (`.gitignore`) :
  on les régénère avec les scripts d'extraction.

---

## 2. Scripts Python

### `ign_commun.py` — fonctions communes
Pas exécutable seul. Fournit :
- `ajouter_emprise` / `emprise_l93` : options `--bbox` / `--lonlat` et conversion en Lambert-93 ;
- `http_get` : requêtes HTTP avec nouvelles tentatives ;
- `lire`, `en_rgb`, `nom_crs`, `enregistrer_figure`, `deviner_produit` : lecture d'un GeoTIFF ou
  d'un dossier de dalles (assemblé à la volée), conversion RVB, enregistrement des figures dans
  `visual_<dossier>/`.

### `extract_LidarHD.py` — LiDAR HD IGN
Deux modes :

| Mode | Usage | Produits | Sortie |
|---|---|---|---|
| `dalles` | grandes zones ; dalles officielles 1 km × 1 km, sans rééchantillonnage | `mnh` (hauteur de canopée), `mnt` (sol), `mns` (surface), `npl` (nuage de points LAZ) | `<dossier>/<produit>/LHD_FXX_*.tif`, + `mosaique_<produit>_0.5m.tif` avec `--mosaic` |
| `wms` | petites zones ; grille découpée exactement sur l'emprise | `mnh`, `mnt` | `<dossier>/<produit>_wms_<res>m.tif` |

Options : `--bbox`/`--lonlat`, `--produits` (dalles) ou `--produit` + `--res` (wms), `-o`, `--mosaic`.

### `extract_BDortho.py` — orthophotos IGN
Télécharge la BD ORTHO par tuiles (limite serveur de 5010 px), reprend là où il s'est arrêté,
assemble avec `--mosaic`. Options : `--res` (défaut 0,2 m), `--layer rvb | rvb50 | irc`
(`irc` = infrarouge couleur, la végétation apparaît en rouge), `-o`.
Sortie : `<dossier>/tuiles/*.tif`, `<dossier>/mosaique_<couche>_<res>m.tif`.

### `extract_Sentinel2.py` — Sentinel-2 L2A
Cherche les scènes dans le catalogue STAC public Earth Search, écarte celles qui sont nuageuses
**sur l'emprise** (masque SCL), et ne télécharge que les pixels de la zone.

Options : `--debut`, `--fin` (AAAA-MM-JJ), `--nuages-max` (couverture nuageuse max de la scène,
défaut 40 %), `--clair-min` (part min de pixels clairs sur l'emprise, défaut 90 %), `-o`.

Sorties par date retenue :
- `S2_<date>_<tuile>.tif` : 10 bandes en réflectance (0–1) — B02, B03, B04, B05, B06, B07, B08,
  B8A, B11, B12 (les bandes à 20 m sont ramenées sur la grille 10 m) ;
- `S2_<date>_<tuile>_ndvi.tif`, `S2_<date>_<tuile>_scl.tif` (classification de scène ESA) ;
- `S2_dates.csv` : toutes les dates trouvées, avec leur part de pixels clairs.

Les images Earth Search sont déjà corrigées du décalage `BOA_ADD_OFFSET` des produits ESA : seul
le facteur 0,0001 est appliqué (le décalage −0,1 annoncé par le catalogue n'est pas utilisé).

### `visual_LidarHD.py` — figures LiDAR HD
MNH, MNT ou MNS, depuis une mosaïque ou un dossier de dalles. Options : `--zoom` (emprise
Lambert-93), `--ortho` (orthophoto à côté, zoom synchronisé), `--ombrage` (relief), `--hist`
(histogramme des hauteurs), `--vmin`/`--vmax`, `--show`, `-o`.

### `visual_BDortho.py` — figures orthophoto
Options : `--zoom`, `--show`, `-o`.

### `visual_Sentinel2.py` — figures Sentinel-2
Couleurs naturelles, fausses couleurs infrarouges et NDVI. Avec `--mnh <MNH LiDAR HD>`, ajoute le
MNH agrégé sur les pixels de 10 m (moyenne) et le nuage de points NDVI face à la hauteur, coloré
par le taux de couvert > 5 m, avec le coefficient de corrélation. C'est un premier aperçu de
l'étape LiDAR → satellite. Options : `--show`, `-o`.

### `detect_houppier.py` — arbres sur le MNH
1. lissage gaussien du MNH ;
2. sommets = maxima locaux dans une fenêtre dont la taille suit la largeur de houppier attendue
   pour la hauteur (Popescu & Wynne 2004, pins) : `largeur = 3,75105 − 0,17919 h + 0,01241 h²` ;
3. houppiers par ligne de partage des eaux (watershed), un marqueur par sommet.

Options : `--zoom`, `--ortho`, `--hist`, `--hmin` (hauteur minimale d'un arbre, défaut 2 m),
`--lissage` (σ du lissage), `--facteur` (taille des fenêtres ; < 1 pour un peuplement dense ou
jeune), `--seuil-houppier` (fraction de la hauteur de l'arbre en dessous de laquelle un pixel
n'appartient plus au houppier, défaut 0,5), `--show`, `-o`.

Sorties dans `visual_<dossier>/` : PNG (MNH + contours + sommets) et CSV (un arbre par ligne :
`x_l93`, `y_l93`, `hauteur_m`, `surface_houppier_m2`, `diametre_houppier_m`).

### `Lidar_sol/Galice/telecharger_placettes.py` — jeu TLS européen ouvert
Jeu « Harmonized European TLS forest dataset » (FU Berlin, Zenodo 10.5281/zenodo.18670608,
CC BY 4.0) : 121 placettes de 50 m × 50 m scannées au RIEGL VZ-400i, en 5 campagnes
(`ES` Galice, `BB` Brandebourg, `CZ` Tchéquie, `LP` La Palma, `NO` Norvège).

Chaque campagne est un zip de 10 à 25 Go : le script le lit **à distance** (requêtes HTTP
partielles) et n'extrait que les fichiers voulus, avec reprise automatique si la connexion coupe
et contrôle d'intégrité (CRC).

Options : `--campagne`, `--placettes ES_12 ES_08 …`, `--liste` (tableau des placettes),
`--sans-nuage` (arbres de référence de toutes les placettes, sans les nuages), `-o`.
Sortie : `Lidar_sol/Galice/donnees/<campagne>/`.

---

## 3. Scripts R (`Lidar_sol/`)

| Script | Rôle | Entrées | Sorties |
|---|---|---|---|
| `GrosFichiers - Moreau/Arbor_BSA.R` | chaîne arbor complète en interactif : sol + MNT, segmentation bois/feuillage, segmentation des arbres, QSM (modèles cylindriques), bois marchand ; 8 fenêtres 3D | `BSA_2026_06_18.laz` | objets R `BSA`, `dtm`, `qsf`, `goodtrees`, `tm` |
| `GrosFichiers - Moreau/Branches_BSA.R` | insertions de branches sur la **zone marchande** du tronc (souche → découpe 20 cm) : hauteur, diamètre, azimut, inclinaison, fiabilité | objets `goodtrees`, `dtm` (lancer `Arbor_BSA.R` avant) | `BSA_branches_marchand.csv`, `BSA_zone_marchande.csv` |
| `Galice/Validation_Galice.R` | même chaîne arbor sans affichage, puis appariement avec les arbres de référence | placette téléchargée | `resultats/<placette>_arbres_arbor.gpkg`, `_appariement.csv`, `_bilan.csv`, `_validation.png` |

Paramètres utiles :
- `Arbor_BSA.R` est réglé pour BSA (arbres > 15 m, zone tampon de 15 m). Pour une placette de
  Galice, lire avec `filter = "-keep_random_fraction 0.25"` et passer à
  `flag_small_trees(..., max_height = 2)` et `flag_buffer(..., -2)` ;
- `Branches_BSA.R` : `H_SOUCHE` (0,15 m), `DIAM_DECOUPE_CM` (20 cm ; 7 pour inclure le bois
  d'industrie), critères de fiabilité des branches en tête de fichier ;
- `Validation_Galice.R` : `FRACTION` (part des points lus, 0,25 par défaut, ~2 min et ~15 M points),
  `DIST_APPARIEMENT` (1 m), `BORDURE` (2 m exclus des scores de détection).

Premier résultat sur ES_12 : DHP RMSE 1,2 cm, hauteur biais −0,56 m, mais rappel de 66 % (densité
de tiges sous-estimée d'un tiers). La référence est produite par 3DFin à partir du même nuage :
c'est une comparaison entre méthodes, pas une vérité terrain.
