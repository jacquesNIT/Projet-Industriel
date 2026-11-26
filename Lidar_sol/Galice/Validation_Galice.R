# Validation de la chaîne arbor sur une placette du jeu de données TLS européen harmonisé
# (FU Berlin, Zenodo 10.5281/zenodo.18670608, CC BY 4.0), campagne Galice (pin sylvestre).
#
# La référence fournie (position, DHP, hauteur de chaque arbre de DHP >= 7 cm) a été obtenue
# avec 3DFin à partir du même nuage, et non par des mesures terrain : on compare donc deux
# méthodes de traitement (arbor face à 3DFin), pas arbor face à la « vérité ».
#
# Préalable (télécharge la placette dans ./donnees/ES/) :
#   python telecharger_placettes.py --campagne ES --placettes ES_12
#
# Lancement, depuis le dossier Lidar_sol/Galice :
#   Rscript Validation_Galice.R ES_12            (ou, dans R : source("Validation_Galice.R"))
#
# Sorties dans ./resultats/ :
#   <placette>_arbres_arbor.gpkg  arbres détectés par arbor (position à 1,30 m, DHP, hauteur)
#   <placette>_appariement.csv    une ligne par arbre (référence et/ou arbor) avec les écarts
#   <placette>_bilan.csv          indicateurs par arbre et par placette
#   <placette>_validation.png     graphiques DHP, hauteur et carte des appariements

suppressMessages({
  library(lidR)
  library(arbor)
  library(sf)
})

# ---------------------------------------------------------------------------------------
# Paramètres
# ---------------------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
PLACETTE   <- if (length(args) >= 1) args[1] else if (exists("PLACETTE")) PLACETTE else "ES_12"
CAMPAGNE   <- sub("_.*", "", PLACETTE)
DOSSIER    <- file.path("donnees", CAMPAGNE)
SORTIE     <- "resultats"

FRACTION        <- 0.25  # part des points gardés à la lecture (1 = tout ; ~60 M points à 1 cm)
DHP_MIN         <- 0.07  # m : seuil d'inventaire de la référence
DIST_APPARIEMENT <- 1.0  # m : distance maximale entre deux positions à 1,30 m pour apparier
BORDURE         <- 2     # m : arbres à moins de BORDURE du bord exclus des scores de détection
N_DOMINANTS_HA  <- 100   # hauteur dominante = moyenne des N_DOMINANTS_HA plus gros arbres / ha

dir.create(SORTIE, showWarnings = FALSE)
t0 <- Sys.time()
etape <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ..., "\n")

# ---------------------------------------------------------------------------------------
# 1. Données : nuage, emprise de la placette, arbres de référence
# ---------------------------------------------------------------------------------------
fichier_las <- Sys.glob(file.path(DOSSIER, "pointclouds", paste0("cloud_", PLACETTE, "_*.laz")))
fichier_ref <- file.path(DOSSIER, "shapefiles", "trees_per_plot", paste0("tree_positions_", PLACETTE, ".shp"))
if (length(fichier_las) != 1 || !file.exists(fichier_ref))
  stop("Données absentes : lancer d'abord  python telecharger_placettes.py --campagne ",
       CAMPAGNE, " --placettes ", PLACETTE)

emprise <- st_read(file.path(DOSSIER, "shapefiles", paste0("plot_areas_", CAMPAGNE, ".shp")), quiet = TRUE)
emprise <- emprise[emprise$plot == PLACETTE, ]
crs_ref <- st_crs(emprise)
surface_ha <- as.numeric(st_area(emprise)) / 1e4
interieur  <- st_buffer(emprise, -BORDURE)

ref <- st_read(fichier_ref, quiet = TRUE)
ref <- ref[ref$DBH_m >= DHP_MIN, ]
etape("Référence (3DFin) :", nrow(ref), "arbres sur", round(surface_ha, 3), "ha")

filtre <- if (FRACTION < 1) paste("-keep_random_fraction", FRACTION) else ""
las <- readLAS(fichier_las, filter = filtre)
if (is.na(st_crs(las))) st_crs(las) <- crs_ref
etape("Nuage lu :", format(npoints(las), big.mark = " "), "points")

# ---------------------------------------------------------------------------------------
# 2. Chaîne arbor (identique à Arbor_BSA.R, sans affichage)
# ---------------------------------------------------------------------------------------
params <- arbor_parameters_default
params$global$cut_above_ground <- 0.25

las <- hybrid_homogeneization(las)
las <- segment_ground(las, params)
etape("Sol segmenté")
las <- wood_likelihood(las, params)
las <- segment_semantic(las, params)
etape("Segmentation sémantique (bois / feuillage) faite")
seeds <- find_seeds(las, params)
las   <- segment_instance(las, seeds, params)
etape("Segmentation des arbres faite :", length(unique(las$treeID[las$treeID > 0])), "arbres segmentés")

# Pas de filtre de hauteur ni de zone tampon : on veut tous les arbres pour le comptage.
# La bordure est traitée plus bas, à l'évaluation.
qs <- qsf(las, params = params)
etape("QSF :", length(qs), "QSM")
rm(las); invisible(gc())

# ---------------------------------------------------------------------------------------
# 3. Table des arbres arbor : position et DHP à 1,30 m, hauteur
# ---------------------------------------------------------------------------------------
arbres <- do.call(rbind, lapply(seq_along(qs), function(i) {
  q <- qs[[i]]
  st <- tryCatch(qsm_stats(q)$stats_global, error = function(e) NULL)
  if (is.null(st) || nrow(st) == 0) return(NULL)
  data.frame(arbor_id = qsm_treeid(q), x = st$X_bh, y = st$Y_bh,
             x_pied = st$X_root, y_pied = st$Y_root,
             dhp = st$DBH, hauteur = st$H,
             message = qsm_message(q, TRUE)[1])
}))
# Unités : arbor travaille en mètres ; sécurité si le DHP sortait en cm
if (median(arbres$dhp, na.rm = TRUE) > 3) arbres$dhp <- arbres$dhp / 100
# Si la position à 1,30 m manque (arbre trop petit), on prend le pied
manque <- is.na(arbres$x) | is.na(arbres$y)
arbres$x[manque] <- arbres$x_pied[manque]
arbres$y[manque] <- arbres$y_pied[manque]
arbres$message[is.na(arbres$message)] <- ""

arbres <- st_as_sf(arbres, coords = c("x", "y"), crs = crs_ref, remove = FALSE)
arbres <- arbres[lengths(st_intersects(arbres, emprise)) > 0, ]        # dans la placette
arbres <- arbres[!is.na(arbres$dhp) & arbres$dhp >= DHP_MIN, ]          # même seuil que la référence
st_write(arbres, file.path(SORTIE, paste0(PLACETTE, "_arbres_arbor.gpkg")), delete_dsn = TRUE, quiet = TRUE)
etape("Arbor :", nrow(arbres), "arbres de DHP >=", DHP_MIN * 100, "cm dans la placette")

# ---------------------------------------------------------------------------------------
# 4. Appariement un-à-un (plus proches voisins, glouton par distance croissante)
# ---------------------------------------------------------------------------------------
D <- st_distance(ref, arbres)
units(D) <- NULL
paires <- which(D <= DIST_APPARIEMENT, arr.ind = TRUE)
paires <- paires[order(D[paires]), , drop = FALSE]
pris_r <- rep(FALSE, nrow(ref)); pris_a <- rep(FALSE, nrow(arbres))
garde <- logical(nrow(paires))
for (k in seq_len(nrow(paires))) {
  r <- paires[k, 1]; a <- paires[k, 2]
  if (!pris_r[r] && !pris_a[a]) { garde[k] <- TRUE; pris_r[r] <- TRUE; pris_a[a] <- TRUE }
}
paires <- paires[garde, , drop = FALSE]

cr <- st_coordinates(ref); ca <- st_coordinates(arbres)
in_r <- lengths(st_intersects(ref, interieur)) > 0
in_a <- lengths(st_intersects(arbres, interieur)) > 0

app <- rbind(
  data.frame(statut = rep("apparie", nrow(paires)),
             ref_id = ref$tree_id[paires[, 1]], arbor_id = arbres$arbor_id[paires[, 2]],
             x = cr[paires[, 1], 1], y = cr[paires[, 1], 2],
             dist_m = D[paires],
             dhp_ref_cm = ref$DBH_m[paires[, 1]] * 100, dhp_arbor_cm = arbres$dhp[paires[, 2]] * 100,
             h_ref_m = ref$height_m[paires[, 1]], h_arbor_m = arbres$hauteur[paires[, 2]],
             interieur = in_r[paires[, 1]], message_arbor = arbres$message[paires[, 2]]),
  data.frame(statut = rep("omis", sum(!pris_r)),              # arbre de référence non retrouvé par arbor
             ref_id = ref$tree_id[!pris_r], arbor_id = rep(NA, sum(!pris_r)),
             x = cr[!pris_r, 1], y = cr[!pris_r, 2], dist_m = rep(NA, sum(!pris_r)),
             dhp_ref_cm = ref$DBH_m[!pris_r] * 100, dhp_arbor_cm = rep(NA, sum(!pris_r)),
             h_ref_m = ref$height_m[!pris_r], h_arbor_m = rep(NA, sum(!pris_r)),
             interieur = in_r[!pris_r], message_arbor = rep("", sum(!pris_r))),
  data.frame(statut = rep("en_trop", sum(!pris_a)),           # arbre arbor sans correspondant dans la référence
             ref_id = rep(NA, sum(!pris_a)), arbor_id = arbres$arbor_id[!pris_a],
             x = ca[!pris_a, 1], y = ca[!pris_a, 2], dist_m = rep(NA, sum(!pris_a)),
             dhp_ref_cm = rep(NA, sum(!pris_a)), dhp_arbor_cm = arbres$dhp[!pris_a] * 100,
             h_ref_m = rep(NA, sum(!pris_a)), h_arbor_m = arbres$hauteur[!pris_a],
             interieur = in_a[!pris_a], message_arbor = arbres$message[!pris_a])
)
app$ecart_dhp_cm <- app$dhp_arbor_cm - app$dhp_ref_cm
app$ecart_h_m    <- app$h_arbor_m - app$h_ref_m
write.csv(app, file.path(SORTIE, paste0(PLACETTE, "_appariement.csv")), row.names = FALSE)

# ---------------------------------------------------------------------------------------
# 5. Indicateurs
# ---------------------------------------------------------------------------------------
stats_ecart <- function(e, r) {
  e <- e[!is.na(e)]; r <- r[!is.na(r)]
  c(biais = mean(e), rmse = sqrt(mean(e^2)), rmse_rel_pct = 100 * sqrt(mean(e^2)) / mean(r))
}
peuplement <- function(dhp_m, h_m) {
  n_dom <- max(1, round(N_DOMINANTS_HA * surface_ha))
  dom <- order(dhp_m, decreasing = TRUE)[seq_len(min(n_dom, length(dhp_m)))]
  c(densite_tiges_ha = length(dhp_m) / surface_ha,
    surface_terriere_m2_ha = sum(pi * dhp_m^2 / 4) / surface_ha,
    dhp_moyen_cm = mean(dhp_m) * 100,
    hauteur_moyenne_m = mean(h_m, na.rm = TRUE),
    hauteur_dominante_m = mean(h_m[dom], na.rm = TRUE))
}

ai <- app[app$interieur, ]                  # scores de détection hors bordure
vp <- sum(ai$statut == "apparie"); fn <- sum(ai$statut == "omis"); fp <- sum(ai$statut == "en_trop")
rappel <- vp / (vp + fn); precision <- vp / (vp + fp)
m <- app[app$statut == "apparie", ]

bilan <- rbind(
  data.frame(niveau = "detection", indicateur = c("vrais_positifs", "omis", "en_trop", "rappel", "precision", "F1"),
             valeur = c(vp, fn, fp, rappel, precision, 2 * rappel * precision / (rappel + precision))),
  data.frame(niveau = "arbre_dhp_cm", indicateur = names(stats_ecart(0, 1)),
             valeur = stats_ecart(m$ecart_dhp_cm, m$dhp_ref_cm)),
  data.frame(niveau = "arbre_hauteur_m", indicateur = names(stats_ecart(0, 1)),
             valeur = stats_ecart(m$ecart_h_m, m$h_ref_m)),
  data.frame(niveau = "placette_reference", indicateur = names(peuplement(1, 1)),
             valeur = peuplement(ref$DBH_m, ref$height_m)),
  data.frame(niveau = "placette_arbor", indicateur = names(peuplement(1, 1)),
             valeur = peuplement(arbres$dhp, arbres$hauteur))
)
bilan$placette <- PLACETTE
rownames(bilan) <- NULL
write.csv(bilan, file.path(SORTIE, paste0(PLACETTE, "_bilan.csv")), row.names = FALSE)

cat("\n================ Placette", PLACETTE, "================\n")
cat(sprintf("Détection (hors bordure de %g m) : rappel %.0f %%, précision %.0f %%  (%d appariés, %d omis, %d en trop)\n",
            BORDURE, 100 * rappel, 100 * precision, vp, fn, fp))
s <- stats_ecart(m$ecart_dhp_cm, m$dhp_ref_cm)
cat(sprintf("DHP      : biais %+.1f cm, RMSE %.1f cm (%.0f %%)\n", s[1], s[2], s[3]))
s <- stats_ecart(m$ecart_h_m, m$h_ref_m)
cat(sprintf("Hauteur  : biais %+.2f m, RMSE %.2f m (%.0f %%)\n", s[1], s[2], s[3]))
pr <- peuplement(ref$DBH_m, ref$height_m); pa <- peuplement(arbres$dhp, arbres$hauteur)
cat("\nPeuplement               référence    arbor\n")
for (k in names(pr)) cat(sprintf("%-24s %9.1f %9.1f\n", k, pr[k], pa[k]))
etape("Terminé. Résultats dans", SORTIE)

# ---------------------------------------------------------------------------------------
# 6. Graphiques
# ---------------------------------------------------------------------------------------
png(file.path(SORTIE, paste0(PLACETTE, "_validation.png")), width = 1800, height = 600, res = 120)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
lim <- range(c(m$dhp_ref_cm, m$dhp_arbor_cm), na.rm = TRUE)
plot(m$dhp_ref_cm, m$dhp_arbor_cm, xlim = lim, ylim = lim, pch = 19, col = "#2a6f97aa",
     xlab = "DHP référence 3DFin (cm)", ylab = "DHP arbor (cm)", main = paste(PLACETTE, "- DHP"))
abline(0, 1, lty = 2)
lim <- range(c(m$h_ref_m, m$h_arbor_m), na.rm = TRUE)
plot(m$h_ref_m, m$h_arbor_m, xlim = lim, ylim = lim, pch = 19, col = "#2a6f97aa",
     xlab = "Hauteur référence 3DFin (m)", ylab = "Hauteur arbor (m)", main = paste(PLACETTE, "- hauteur"))
abline(0, 1, lty = 2)
couleurs <- c(apparie = "#2a6f97", omis = "#d1495b", en_trop = "#edae49")
plot(st_geometry(emprise), main = paste(PLACETTE, "- appariement"), border = "grey40")
plot(st_geometry(interieur), add = TRUE, lty = 3, border = "grey60")
taille <- ifelse(is.na(app$dhp_ref_cm), app$dhp_arbor_cm, app$dhp_ref_cm)
points(app$x, app$y, pch = 19, col = couleurs[app$statut], cex = 0.4 + taille / 25)
legend("bottomleft", legend = c("apparié", "omis par arbor", "en trop (arbor)"), col = couleurs,
       pch = 19, bg = "white", cex = 0.9)
invisible(dev.off())
