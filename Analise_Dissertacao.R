# ═══════════════════════════════════════════════════════════════
# Análise de Pressões Climáticas e Territoriais — Península Ibérica
# Dissertação de Mestrado em Biologia da Conservação
# Universidade de Évora, 2026
# ═══════════════════════════════════════════════════════════════

library(terra)
library(ggplot2)
library(dplyr)
library(tidyr)
library(gridExtra)
library(grid)
library(corrplot)
library(ggrepel)
library(fmsb)

pasta <- "C:/Users/mafar/OneDrive/Documentos/dissertacao/New"
pasta_especies <- file.path(pasta, "especies_raster")
pasta_analises <- file.path(pasta, "Análises")

setwd(pasta)

dir.create(file.path(pasta, "Hotspots"),                  showWarnings = FALSE)
dir.create(file.path(pasta, "Distribuicao_Especies_PAs"), showWarnings = FALSE)
dir.create(file.path(pasta_analises, "AUC_4_Metricas"),   showWarnings = FALSE)
dir.create(file.path(pasta, "PCA"),                       showWarnings = FALSE)
dir.create(file.path(pasta, "Graficos"),                  showWarnings = FALSE)
dir.create(file.path(pasta_analises, "Exposicao_Dual"),   showWarnings = FALSE)


# ───────────────────────────────────────────────────────────────
# SECÇÃO 1: DADOS CLIMÁTICOS
# ───────────────────────────────────────────────────────────────

# Carregar dados climáticos passados e futuros
temp_passado <- rast(file.path(pasta, "wc21_1970-2000_tp.tif"))
prec_passado <- rast(file.path(pasta, "wc21_1970-2000_pr.tif"))

arquivos_futuros <- list.files(
  path    = pasta,
  pattern = "wc21_(EC-Earth3-Veg|MPI-ESM1-2-HR|MRI-ESM2-0).*2041-2060.*\\.tif$",
  full.names = TRUE
)
arquivos_futuros <- arquivos_futuros[!grepl("\\.aux", arquivos_futuros)]

temp_ssp370 <- mean(rast(grep("ssp370.*_tp\\.tif$", arquivos_futuros, value = TRUE)))
prec_ssp370 <- mean(rast(grep("ssp370.*_pr\\.tif$", arquivos_futuros, value = TRUE)))
temp_ssp585 <- mean(rast(grep("ssp585.*_tp\\.tif$", arquivos_futuros, value = TRUE)))
prec_ssp585 <- mean(rast(grep("ssp585.*_pr\\.tif$", arquivos_futuros, value = TRUE)))

writeRaster(temp_ssp370, file.path(pasta, "wc21_ensemble_ssp370_2041-2060_tp.tif"), overwrite = TRUE)
writeRaster(prec_ssp370, file.path(pasta, "wc21_ensemble_ssp370_2041-2060_pr.tif"), overwrite = TRUE)
writeRaster(temp_ssp585, file.path(pasta, "wc21_ensemble_ssp585_2041-2060_tp.tif"), overwrite = TRUE)
writeRaster(prec_ssp585, file.path(pasta, "wc21_ensemble_ssp585_2041-2060_pr.tif"), overwrite = TRUE)


# ───────────────────────────────────────────────────────────────
# SECÇÃO 2: MÉTRICAS CLIMÁTICAS
# ───────────────────────────────────────────────────────────────

# 2.1 Velocidade das alterações climáticas

stack_passado <- c(prec_passado, temp_passado)
names(stack_passado) <- c("prec", "temp")

stack_ssp370 <- c(prec_ssp370, temp_ssp370)
names(stack_ssp370) <- c("prec", "temp")

stack_ssp585 <- c(prec_ssp585, temp_ssp585)
names(stack_ssp585) <- c("prec", "temp")

ny <- 65.5

vel_ssp370 <- dVelocity(
  x  = c(stack_passado, stack_ssp370),
  t1 = c(1, 2),
  t2 = c(3, 4),
  ny = ny
)

vel_ssp585 <- dVelocity(
  x  = c(stack_passado, stack_ssp585),
  t1 = c(1, 2),
  t2 = c(3, 4),
  ny = ny
)

writeRaster(abs(vel_ssp370), file.path(pasta, "velocidade_climatica_ssp370_final.tif"), overwrite = TRUE)
writeRaster(abs(vel_ssp585), file.path(pasta, "velocidade_climatica_ssp585_final.tif"), overwrite = TRUE)

# 2.2 Distância ao análogo climático

all_temp <- c(values(temp_passado), values(temp_ssp370), values(temp_ssp585))
all_prec <- c(values(prec_passado), values(prec_ssp370), values(prec_ssp585))

temp_breaks <- seq(min(all_temp, na.rm = TRUE), max(all_temp, na.rm = TRUE), by = 3)
prec_breaks <- seq(min(all_prec,  na.rm = TRUE), max(all_prec,  na.rm = TRUE), by = 50)

classificar_raster <- function(r, breaks) {
  classify(r,
           rcl = cbind(breaks[-length(breaks)], breaks[-1], seq_along(breaks[-1])),
           include.lowest = TRUE)
}

temp_bins_present  <- classificar_raster(temp_passado, temp_breaks)
prec_bins_present  <- classificar_raster(prec_passado, prec_breaks)
temp_bins_ssp370   <- classificar_raster(temp_ssp370,  temp_breaks)
prec_bins_ssp370   <- classificar_raster(prec_ssp370,  prec_breaks)
temp_bins_ssp585   <- classificar_raster(temp_ssp585,  temp_breaks)
prec_bins_ssp585   <- classificar_raster(prec_ssp585,  prec_breaks)

climate_present    <- temp_bins_present * 100 + prec_bins_present
climate_future_370 <- temp_bins_ssp370  * 100 + prec_bins_ssp370
climate_future_585 <- temp_bins_ssp585  * 100 + prec_bins_ssp585

corrigir_classes <- function(present, future) {
  missing_future  <- setdiff(unique(values(present)), unique(values(future)))
  missing_present <- setdiff(unique(values(future)),  unique(values(present)))
  if (length(missing_future)  > 0) present <- classify(present, cbind(missing_future,  NA))
  if (length(missing_present) > 0) future  <- classify(future,  cbind(missing_present, NA))
  list(present = present, future = future)
}

cor_370 <- corrigir_classes(climate_present, climate_future_370)
cor_585 <- corrigir_classes(climate_present, climate_future_585)

agg_present_370 <- aggregate(cor_370$present, fact = 3, fun = "modal")
agg_future_370  <- aggregate(cor_370$future,  fact = 3, fun = "modal")
agg_present_585 <- aggregate(cor_585$present, fact = 3, fun = "modal")
agg_future_585  <- aggregate(cor_585$future,  fact = 3, fun = "modal")

dist_370 <- daClimateC(c1 = agg_present_370, c2 = agg_future_370)
dist_585 <- daClimateC(c1 = agg_present_585, c2 = agg_future_585)

ref <- rast(file.path(pasta, "iberian.tif"))

dist_370_km <- resample(dist_370 / 1000, ref, method = "bilinear")
dist_585_km <- resample(dist_585 / 1000, ref, method = "bilinear")

writeRaster(dist_370_km, file.path(pasta, "distancia_analogo_ssp370_final.tif"), overwrite = TRUE)
writeRaster(dist_585_km, file.path(pasta, "distancia_analogo_ssp585_final.tif"), overwrite = TRUE)


# ───────────────────────────────────────────────────────────────
# SECÇÃO 3: NORMALIZAÇÃO E CORREÇÃO
# ───────────────────────────────────────────────────────────────

normalizar <- function(r) {
  r_min <- global(r, "min", na.rm = TRUE)[1, 1]
  r_max <- global(r, "max", na.rm = TRUE)[1, 1]
  (r - r_min) / (r_max - r_min)
}

vel_370 <- normalizar(rast(file.path(pasta, "velocidade_climatica_ssp370_final.tif")))
vel_585 <- normalizar(rast(file.path(pasta, "velocidade_climatica_ssp585_final.tif")))

dist_370_orig <- normalizar(rast(file.path(pasta, "distancia_analogo_ssp370_final.tif")))
dist_585_orig <- normalizar(rast(file.path(pasta, "distancia_analogo_ssp585_final.tif")))

# Substituir NAs (climas sem análogo) pelo valor máximo de pressão
converter_na_para_max <- function(r) {
  vals <- values(abs(r))
  vals[is.na(vals)] <- 1
  values(r) <- vals
  abs(r)
}

dist_370_corr <- converter_na_para_max(dist_370_orig)
dist_585_corr <- converter_na_para_max(dist_585_orig)

writeRaster(dist_370_corr, file.path(pasta, "distancia_analogo_ssp370_norm_CORRIGIDA.tif"), overwrite = TRUE)
writeRaster(dist_585_corr, file.path(pasta, "distancia_analogo_ssp585_norm_CORRIGIDA.tif"), overwrite = TRUE)

writeRaster(vel_370, file.path(pasta, "velocidade_climatica_ssp370_norm.tif"), overwrite = TRUE)
writeRaster(vel_585, file.path(pasta, "velocidade_climatica_ssp585_norm.tif"), overwrite = TRUE)
writeRaster(dist_370_orig, file.path(pasta, "distancia_analogo_ssp370_norm.tif"), overwrite = TRUE)
writeRaster(dist_585_orig, file.path(pasta, "distancia_analogo_ssp585_norm.tif"), overwrite = TRUE)


# ───────────────────────────────────────────────────────────────
# SECÇÃO 4: MÉTRICAS TERRITORIAIS
# ───────────────────────────────────────────────────────────────

uso_1990 <- rast(file.path(pasta, "uso_1990_aligned.tif"))
uso_2018 <- rast(file.path(pasta, "uso_2018_aligned.tif"))

# 4.1 Estabilidade de uso do solo

matriz_natural  <- matrix(c(0, .25, .5, 0, .5, .75, 0, .5, 1),   nrow = 3, byrow = TRUE)
matriz_agricola <- matrix(c(0, .25, .5, .5, 1, .5,  .5, .75, .75), nrow = 3, byrow = TRUE)

calcular_estabilidade_local <- function(uso_t1, uso_t2, matriz) {
  out  <- uso_t1
  v1   <- values(uso_t1)
  v2   <- values(uso_t2)
  vals <- numeric(length(v1))
  for (i in seq_along(vals)) {
    if (!is.na(v1[i]) && !is.na(v2[i])) vals[i] <- matriz[v1[i], v2[i]]
    else vals[i] <- NA
  }
  values(out) <- vals
  out
}

estab_local_nat <- calcular_estabilidade_local(uso_1990, uso_2018, matriz_natural)
estab_local_agr <- calcular_estabilidade_local(uso_1990, uso_2018, matriz_agricola)

calcular_estabilidade_regional <- function(estab_local, win_size = 7) {
  half <- floor(win_size / 2)
  coords <- expand.grid(x = -half:half, y = -half:half)
  d  <- matrix(sqrt(coords$x^2 + coords$y^2), nrow = win_size, byrow = FALSE)
  d[d == 0] <- 1e-6
  w  <- exp(-d^2)
  w  <- w / sum(w)
  focal(estab_local, w = w, fun = "mean", na.rm = TRUE, fillvalue = NA)
}

for (win in c(7, 11, 15)) {
  writeRaster(calcular_estabilidade_regional(estab_local_nat, win),
              file.path(pasta, sprintf("estabilidade_regional_natural_%dx%d.tif",  win, win)),
              overwrite = TRUE, datatype = "FLT4S")
  writeRaster(calcular_estabilidade_regional(estab_local_agr, win),
              file.path(pasta, sprintf("estabilidade_regional_agricola_%dx%d.tif", win, win)),
              overwrite = TRUE, datatype = "FLT4S")
}

# 4.2 Turnover espacial

calcular_turnover <- function(uso_t1, uso_t2, win) {
  w <- matrix(1, nrow = win, ncol = win)
  c1990 <- focal(uso_t1, w = w, fun = function(x) tabulate(factor(x[x %in% 1:3], levels = 1:3), nbins = 3), na.policy = "all")
  c2018 <- focal(uso_t2, w = w, fun = function(x) tabulate(factor(x[x %in% 1:3], levels = 1:3), nbins = 3), na.policy = "all")
  app(c(c1990, c2018), fun = function(v) {
    h <- length(v) / 2
    sum(abs(v[1:h] - v[(h+1):length(v)])) / (2 * win^2)
  })
}

for (win in c(7, 11, 15)) {
  writeRaster(calcular_turnover(uso_1990, uso_2018, win),
              file.path(pasta, sprintf("turnover_uso_solo_%dx%d.tif", win, win)),
              overwrite = TRUE, datatype = "FLT4S")
}

estab_nat <- normalizar(rast(file.path(pasta, "estabilidade_regional_natural_7x7.tif")))
estab_agr <- normalizar(rast(file.path(pasta, "estabilidade_regional_agricola_7x7.tif")))
turnover  <- normalizar(rast(file.path(pasta, "turnover_uso_solo_7x7.tif")))


# ───────────────────────────────────────────────────────────────
# SECÇÃO 5: PROCESSAMENTO DAS DISTRIBUIÇÕES DAS ESPÉCIES
# ───────────────────────────────────────────────────────────────

pasta_especies_orig <- "C:/Users/mafar/OneDrive/Documentos/dissertacao/species range"

pastas_sp <- list.dirs(pasta_especies_orig, full.names = TRUE, recursive = FALSE)
nomes_sp  <- basename(pastas_sp)

processar_especie <- function(pasta_sp, nome_sp, ref_raster) {
  shp <- list.files(pasta_sp, pattern = "\\.shp$", full.names = TRUE, recursive = TRUE)
  if (length(shp) == 0) return(FALSE)
  tryCatch({
    v <- vect(shp[1])
    if ("PRESENCE" %in% names(v)) v <- v[v$PRESENCE == 1, ]
    if (nrow(v) == 0) return(FALSE)
    if (!same.crs(v, ref_raster)) v <- project(v, crs(ref_raster))
    r <- mask(rasterize(v, ref_raster, field = 1, background = 0, touches = FALSE), ref_raster)
    nome_limpo <- gsub("[^A-Za-z0-9_]", "", gsub(" ", "_", nome_sp))
    writeRaster(r, file.path(pasta_especies, paste0(nome_limpo, ".tif")),
                overwrite = TRUE, datatype = "INT1U")
    TRUE
  }, error = function(e) FALSE)
}

for (i in seq_along(pastas_sp)) {
  if (i %% 10 == 1) cat(sprintf("[%d/%d]\n", i, length(pastas_sp)))
  processar_especie(pastas_sp[i], nomes_sp[i], ref)
}


# ───────────────────────────────────────────────────────────────
# SECÇÃO 6: HOTSPOTS E SOBREPOSIÇÃO
# ───────────────────────────────────────────────────────────────

iberian <- rast(file.path(pasta, "iberian.tif"))

definir_spots_clima <- function(vel, dist_corr, dist_orig) {
  mask_an  <- !is.na(values(dist_orig))
  p10_vel  <- quantile(values(vel)[mask_an],       0.10, na.rm = TRUE)
  p90_vel  <- quantile(values(vel)[mask_an],       0.90, na.rm = TRUE)
  p10_dist <- quantile(values(dist_corr)[mask_an], 0.10, na.rm = TRUE)
  p90_dist <- quantile(values(dist_corr)[mask_an], 0.90, na.rm = TRUE)
  list(
    cold = (vel <= p10_vel) & (dist_corr <= p10_dist),
    hot  = ((vel >= p90_vel) & (dist_corr >= p90_dist)) | is.na(dist_orig)
  )
}

definir_spots_uso <- function(turn, estab) {
  p10_turn  <- quantile(values(turn),  0.10, na.rm = TRUE)
  p90_turn  <- quantile(values(turn),  0.90, na.rm = TRUE)
  p10_estab <- quantile(values(estab), 0.10, na.rm = TRUE)
  p90_estab <- quantile(values(estab), 0.90, na.rm = TRUE)
  list(
    cold = (turn <= p10_turn) & (estab >= p90_estab),
    hot  = (turn >= p90_turn) & (estab <= p10_estab)
  )
}

criar_mapa_sobreposicao <- function(sp_clima, sp_uso, mask) {
  mapa         <- rast(sp_clima$cold)
  values(mapa) <- NA
  dentro       <- values(mask) == 1 & !is.na(values(mask))
  hc           <- values(sp_clima$hot)
  hu           <- values(sp_uso$hot)
  values(mapa)[dentro & !hc & !hu] <- 4
  values(mapa)[dentro &  hc & !hu] <- 2
  values(mapa)[dentro & !hc &  hu] <- 3
  values(mapa)[dentro &  hc &  hu] <- 1
  mapa
}

spots_370 <- definir_spots_clima(vel_370, dist_370_corr, dist_370_orig)
spots_585 <- definir_spots_clima(vel_585, dist_585_corr, dist_585_orig)
spots_nat <- definir_spots_uso(turnover, estab_nat)
spots_agr <- definir_spots_uso(turnover, estab_agr)

mapa_370_nat <- criar_mapa_sobreposicao(spots_370, spots_nat, iberian)
mapa_370_agr <- criar_mapa_sobreposicao(spots_370, spots_agr, iberian)
mapa_585_nat <- criar_mapa_sobreposicao(spots_585, spots_nat, iberian)
mapa_585_agr <- criar_mapa_sobreposicao(spots_585, spots_agr, iberian)

writeRaster(mapa_370_nat, file.path(pasta, "Hotspots", "Sobreposicao_SSP370_Natural.tif"),  overwrite = TRUE)
writeRaster(mapa_370_agr, file.path(pasta, "Hotspots", "Sobreposicao_SSP370_Agricola.tif"), overwrite = TRUE)
writeRaster(mapa_585_nat, file.path(pasta, "Hotspots", "Sobreposicao_SSP585_Natural.tif"),  overwrite = TRUE)
writeRaster(mapa_585_agr, file.path(pasta, "Hotspots", "Sobreposicao_SSP585_Agricola.tif"), overwrite = TRUE)

# Figura 2: Mapa de sobreposição
cores_mapa <- c("#8B0000", "orange2", "gold2", "gray90")

png(file.path(pasta, "Hotspots", "Sobreposicao_Hotspots_4Categorias_FINAL.png"),
    width = 5000, height = 3800, res = 300)

layout(matrix(c(1,1, 2,2, 3,4, 5,6), nrow = 4, byrow = TRUE),
       heights = c(0.08, 0.10, 0.41, 0.41))

par(mar = c(0,0,0,0)); plot.new()
text(0.5, 0.5, "Sobreposição de Hotspots de Pressão Climática e Territorial",
     cex = 2.5, font = 2, adj = 0.5)

par(mar = c(0,0,0,0)); plot.new()
legend("center",
       legend = c("Pressão Dupla (++)", "Pressão Climática (+-)",
                  "Pressão de Uso (-+)", "Baixa Pressão (--)"),
       fill = cores_mapa, horiz = TRUE, cex = 1.6, bty = "n", xpd = NA,
       title = "Categorias de Pressão")

par(mar = c(1, 0.2, 3, 0.2))
for (m in list(mapa_370_nat, mapa_370_agr, mapa_585_nat, mapa_585_agr)) {
  titulo <- switch(which(sapply(list(mapa_370_nat, mapa_370_agr, mapa_585_nat, mapa_585_agr),
                                identical, m)),
                   "A) SSP3-7.0 | Preferência Natural",
                   "B) SSP3-7.0 | Preferência Agrícola",
                   "C) SSP5-8.5 | Preferência Natural",
                   "D) SSP5-8.5 | Preferência Agrícola")
  plot(m, main = titulo, col = cores_mapa, legend = FALSE,
       axes = TRUE, cex.main = 1.8, cex.axis = 1.3)
}
dev.off()


# ───────────────────────────────────────────────────────────────
# SECÇÃO 7: DISTRIBUIÇÃO DAS ESPÉCIES E PAs NAS 4 CATEGORIAS
# ───────────────────────────────────────────────────────────────

PAs      <- rast(file.path(pasta, "PAs.tif"))
ficheiros <- list.files(pasta_especies, pattern = "\\.tif$", full.names = FALSE)

calcular_distribuicao <- function(sp_raster, mapa, nome, cenario) {
  vals_sp   <- values(sp_raster)
  presenca  <- vals_sp == 1 & !is.na(vals_sp)
  n         <- sum(presenca)
  if (n == 0) return(NULL)
  vals_m    <- values(mapa)[presenca]
  data.frame(
    Nome               = nome,
    Cenario            = cenario,
    Pressao_Dupla_pp   = 100 * sum(vals_m == 1, na.rm = TRUE) / n,
    Pressao_Climatica_pm = 100 * sum(vals_m == 2, na.rm = TRUE) / n,
    Pressao_Uso_mp     = 100 * sum(vals_m == 3, na.rm = TRUE) / n,
    Baixa_Pressao_mm   = 100 * sum(vals_m == 4, na.rm = TRUE) / n,
    N_pixels_total     = n
  )
}

cenarios_mapas <- list(
  "SSP370-Natural"   = mapa_370_nat,
  "SSP370-Agricola"  = mapa_370_agr,
  "SSP585-Natural"   = mapa_585_nat,
  "SSP585-Agricola"  = mapa_585_agr
)

resultados_dist <- data.frame()

for (cn in names(cenarios_mapas)) {
  res <- calcular_distribuicao(PAs, cenarios_mapas[[cn]], "Areas_Protegidas", cn)
  if (!is.null(res)) resultados_dist <- rbind(resultados_dist, res)
}

for (i in seq_along(ficheiros)) {
  if (i %% 10 == 1) cat(sprintf("[%d/%d]\n", i, length(ficheiros)))
  sp   <- rast(file.path(pasta_especies, ficheiros[i]))
  nome <- gsub("_", " ", gsub("\\.tif$", "", ficheiros[i]))
  for (cn in names(cenarios_mapas)) {
    res <- calcular_distribuicao(sp, cenarios_mapas[[cn]], nome, cn)
    if (!is.null(res)) resultados_dist <- rbind(resultados_dist, res)
  }
}

write.csv(resultados_dist,
          file.path(pasta, "Distribuicao_Especies_PAs", "Distribuicao_Especies_PAs_4Categorias.csv"),
          row.names = FALSE)


# ───────────────────────────────────────────────────────────────
# SECÇÃO 8: CÁLCULO DOS 4 ÍNDICES AUC
# ───────────────────────────────────────────────────────────────

calcular_auc_individual <- function(valores) {
  n                  <- length(valores)
  if (n == 0) return(NA)
  ord                <- sort(valores)
  cum                <- cumsum(ord) / sum(ord)
  fx                 <- seq(0, 1, length.out = n)
  dx                 <- diff(fx)
  y_med              <- (cum[-1] + cum[-n]) / 2
  sum(dx * y_med)
}

calcular_4_aucs <- function(sp_raster, vel, dist, turn, estab, nome, ssp, uso) {
  vals_sp  <- values(sp_raster)
  presenca <- vals_sp == 1 & !is.na(vals_sp)
  n        <- sum(presenca)
  if (n == 0) return(NULL)
  data.frame(
    Especie        = nome,
    SSP            = ssp,
    Cenario_Uso    = uso,
    AUC_Velocidade = calcular_auc_individual(values(vel)[presenca]),
    AUC_Distancia  = calcular_auc_individual(values(dist)[presenca]),
    AUC_Turnover   = calcular_auc_individual(values(turn)[presenca]),
    AUC_Instabilidade = calcular_auc_individual(1 - values(estab)[presenca]),
    N_pixels       = n
  )
}

resultados_auc <- data.frame()

for (cn in list(
  list(ssp = "SSP370", uso = "Natural",  vel = vel_370, dist = dist_370_corr, estab = estab_nat),
  list(ssp = "SSP370", uso = "Agricola", vel = vel_370, dist = dist_370_corr, estab = estab_agr),
  list(ssp = "SSP585", uso = "Natural",  vel = vel_585, dist = dist_585_corr, estab = estab_nat),
  list(ssp = "SSP585", uso = "Agricola", vel = vel_585, dist = dist_585_corr, estab = estab_agr)
)) {
  res <- calcular_4_aucs(PAs, cn$vel, cn$dist, turnover, cn$estab,
                         "Areas_Protegidas", cn$ssp, cn$uso)
  if (!is.null(res)) resultados_auc <- rbind(resultados_auc, res)
}

for (i in seq_along(ficheiros)) {
  if (i %% 10 == 1) cat(sprintf("[%d/%d]\n", i, length(ficheiros)))
  tryCatch({
    sp   <- rast(file.path(pasta_especies, ficheiros[i]))
    nome <- gsub("_", " ", gsub("\\.tif$", "", ficheiros[i]))
    for (cn in list(
      list(ssp = "SSP370", uso = "Natural",  vel = vel_370, dist = dist_370_corr, estab = estab_nat),
      list(ssp = "SSP370", uso = "Agricola", vel = vel_370, dist = dist_370_corr, estab = estab_agr),
      list(ssp = "SSP585", uso = "Natural",  vel = vel_585, dist = dist_585_corr, estab = estab_nat),
      list(ssp = "SSP585", uso = "Agricola", vel = vel_585, dist = dist_585_corr, estab = estab_agr)
    )) {
      res <- calcular_4_aucs(sp, cn$vel, cn$dist, turnover, cn$estab, nome, cn$ssp, cn$uso)
      if (!is.null(res)) resultados_auc <- rbind(resultados_auc, res)
    }
  }, error = function(e) cat(sprintf("Erro: %s\n", ficheiros[i])))
}

resultados_auc$Cenario  <- paste0(resultados_auc$SSP, "-", resultados_auc$Cenario_Uso)
resultados_auc$AUC_Medio <- rowMeans(
  resultados_auc[, c("AUC_Velocidade", "AUC_Distancia", "AUC_Turnover", "AUC_Instabilidade")],
  na.rm = TRUE
)

write.csv(resultados_auc,
          file.path(pasta_analises, "AUC_4_Metricas", "AUC_4_Metricas_Todas_Especies.csv"),
          row.names = FALSE)


# ───────────────────────────────────────────────────────────────
# SECÇÃO 9: ANÁLISE DE COMPONENTES PRINCIPAIS
# ───────────────────────────────────────────────────────────────

cenarios      <- unique(resultados_auc$Cenario)
lista_pca     <- list()

for (cenario in cenarios) {
  dados <- resultados_auc %>%
    filter(Cenario == cenario, Especie != "Areas_Protegidas") %>%
    select(Especie, AUC_Velocidade, AUC_Distancia, AUC_Turnover, AUC_Instabilidade)

  rownames(dados) <- dados$Especie
  matriz          <- na.omit(dados[, -1])
  if (nrow(matriz) < 3) next

  pca           <- prcomp(matriz, scale. = TRUE)
  var_exp       <- summary(pca)$importance[2, ] * 100
  lista_pca[[cenario]] <- list(pca = pca, var_exp = var_exp)

  scores        <- as.data.frame(pca$x);  scores$Especie  <- rownames(scores)
  loadings      <- as.data.frame(pca$rotation); loadings$Variavel <- rownames(loadings)

  write.csv(scores,   file.path(pasta, "PCA", paste0("PCA_Scores_",   cenario, ".csv")), row.names = FALSE)
  write.csv(loadings, file.path(pasta, "PCA", paste0("PCA_Loadings_", cenario, ".csv")), row.names = FALSE)

  cat(sprintf("%s: PC1=%.1f%% PC2=%.1f%%\n", cenario, var_exp[1], var_exp[2]))
}

# Figura 13: Scree plots
png(file.path(pasta, "PCA", "PCA_Scree_Plots.png"), width = 6000, height = 4000, res = 300)
par(mfrow = c(2, 2), mar = c(5, 5, 4, 2))
for (cenario in names(lista_pca)) {
  ve <- lista_pca[[cenario]]$var_exp
  barplot(ve[1:4], main = cenario, xlab = "Componente Principal",
          ylab = "% Variância", col = "steelblue",
          names.arg = paste0("PC", 1:4), ylim = c(0, 100),
          cex.main = 1.2, cex.lab = 1.1)
  text(seq_along(ve[1:4]) * 1.2 - 0.5, ve[1:4] + 3,
       sprintf("%.1f%%", ve[1:4]), cex = 0.9)
}
dev.off()

# Figura 14: Biplots
png(file.path(pasta, "PCA", "PCA_Biplots_4Cenarios_MELHORADOS.png"),
    width = 8000, height = 8000, res = 300)
par(mfrow = c(2, 2), mar = c(6, 6, 5, 3), mgp = c(4.5, 1.2, 0))

for (cenario in names(lista_pca)) {
  pca_obj  <- lista_pca[[cenario]]$pca
  ve       <- lista_pca[[cenario]]$var_exp
  scores   <- pca_obj$x[, 1:2]
  loadings <- pca_obj$rotation[, 1:2] * 3.5

  xlim <- range(c(scores[,1], loadings[,1])) * 1.15
  ylim <- range(c(scores[,2], loadings[,2])) * 1.15

  plot(scores[,1], scores[,2], type = "n",
       xlim = xlim, ylim = ylim,
       xlab = sprintf("PC1 (%.1f%%)", ve[1]),
       ylab = sprintf("PC2 (%.1f%%)", ve[2]),
       main = paste("PCA Biplot -", cenario),
       cex.main = 2.2, cex.lab = 1.8, cex.axis = 1.5,
       font.main = 2, font.lab = 2)

  abline(h = 0, v = 0, col = "gray70", lty = 2, lwd = 1)
  points(scores[,1], scores[,2], pch = 19,
         col = rgb(0.4, 0.4, 0.4, 0.5), cex = 0.7)

  arrows(0, 0, loadings[,1], loadings[,2],
         col = "#e74c3c", lwd = 4, length = 0.15, angle = 20)

  text(loadings[,1] * 1.18, loadings[,2] * 1.18,
       labels = c("Velocidade", "Distância", "Turnover", "Instabilidade"),
       col = "#c0392b", cex = 1.8, font = 2)

  top8 <- order(sqrt(scores[,1]^2 + scores[,2]^2), decreasing = TRUE)[1:8]
  text(scores[top8, 1], scores[top8, 2],
       labels = rownames(scores)[top8],
       cex = 1.2, pos = 3, col = "black", font = 3)
}
dev.off()


# ───────────────────────────────────────────────────────────────
# SECÇÃO 10: CORRELAÇÕES ENTRE OS 4 AUCs
# ───────────────────────────────────────────────────────────────

resultados_cor <- list()

for (cenario in cenarios) {
  dados <- resultados_auc %>%
    filter(Cenario == cenario, Especie != "Areas_Protegidas") %>%
    select(AUC_Velocidade, AUC_Distancia, AUC_Turnover, AUC_Instabilidade)

  resultados_cor[[cenario]] <- cor(dados, use = "complete.obs")
  write.csv(resultados_cor[[cenario]],
            file.path(pasta_analises, sprintf("Correlacoes_%s.csv", gsub("-", "_", cenario))),
            row.names = TRUE)
}

# Figura 12: Matrizes de correlação
png(file.path(pasta_analises, "Matrizes_Correlacao_4_Cenarios.png"),
    width = 4000, height = 4000, res = 300)
par(mfrow = c(2, 2), mar = c(4, 4, 3, 2))
for (cenario in names(resultados_cor)) {
  corrplot(resultados_cor[[cenario]],
           method = "color", type = "lower",
           addCoef.col = "black", number.cex = 1.2,
           tl.col = "black", tl.srt = 45, tl.cex = 1.0,
           col = colorRampPalette(c("blue", "white", "red"))(200),
           title = cenario, mar = c(0, 0, 2, 0))
}
dev.off()


# ───────────────────────────────────────────────────────────────
# SECÇÃO 11: ANÁLISE DE EXPOSIÇÃO DUAL (AUC_terr vs AUC_clim)
# ───────────────────────────────────────────────────────────────

pasta_dual <- file.path(pasta_analises, "Exposicao_Dual")

dados_exp <- resultados_auc %>%
  filter(Especie != "Areas_Protegidas") %>%
  mutate(
    AUC_terr = (AUC_Turnover    + AUC_Instabilidade) / 2,
    AUC_clim = (AUC_Distancia   + AUC_Velocidade)    / 2
  )

for (cenario in cenarios) {
  dc <- dados_exp %>% filter(Cenario == cenario)

  med_terr <- median(dc$AUC_terr, na.rm = TRUE)
  med_clim <- median(dc$AUC_clim, na.rm = TRUE)

  dc <- dc %>%
    mutate(Quadrante = case_when(
      AUC_terr >= med_terr & AUC_clim >= med_clim ~ "Q1: Dupla Exposição",
      AUC_terr <  med_terr & AUC_clim >= med_clim ~ "Q2: Clima Dominante",
      AUC_terr <  med_terr & AUC_clim <  med_clim ~ "Q3: Baixa Exposição",
      TRUE                                         ~ "Q4: Territorial Dominante"
    ))

  q1 <- dc %>%
    filter(Quadrante == "Q1: Dupla Exposição") %>%
    mutate(Dist = sqrt(AUC_terr^2 + AUC_clim^2)) %>%
    arrange(desc(Dist))

  labels_q1 <- if (grepl("Natural", cenario)) head(q1, 10) else q1

  p <- ggplot(dc, aes(x = AUC_terr, y = AUC_clim)) +
    geom_vline(xintercept = med_terr, linetype = "dashed", color = "gray50", linewidth = 0.5) +
    geom_hline(yintercept = med_clim, linetype = "dashed", color = "gray50", linewidth = 0.5) +
    geom_point(aes(color = Quadrante), size = 3, alpha = 0.7) +
    geom_text_repel(data = labels_q1, aes(label = Especie),
                    size = 3, max.overlaps = 30, box.padding = 0.5,
                    point.padding = 0.3, segment.color = "gray30",
                    segment.size = 0.3, force = 2, min.segment.length = 0) +
    scale_color_manual(values = c("Q1: Dupla Exposição"       = "#e74c3c",
                                  "Q2: Clima Dominante"       = "#f39c12",
                                  "Q3: Baixa Exposição"       = "#95a5a6",
                                  "Q4: Territorial Dominante" = "#3498db")) +
    labs(title = sprintf("Exposição Dual: Territorial vs Climático\n%s", cenario),
         x = "AUC_terr (Pressão Territorial: Turnover + Instabilidade)",
         y = "AUC_clim (Pressão Climática: Distância + Velocidade)",
         color = "Perfil de Exposição") +
    theme_bw(base_size = 14) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
          legend.position = "bottom") +
    annotate("text", x = max(dc$AUC_terr) * 0.95, y = max(dc$AUC_clim) * 0.95,
             label = "Q1\nPRIORITÁRIO", color = "#e74c3c",
             fontface = "bold", size = 5, hjust = 1, vjust = 1)

  ggsave(file.path(pasta_dual, sprintf("Exposicao_Dual_%s.png", gsub("-", "_", cenario))),
         plot = p, width = 12, height = 10, dpi = 300)

  write.csv(dc %>% select(Especie, SSP, Cenario_Uso, AUC_terr, AUC_clim,
                           AUC_Turnover, AUC_Instabilidade, AUC_Distancia, AUC_Velocidade),
            file.path(pasta_dual, sprintf("Exposicao_Dual_%s.csv", gsub("-", "_", cenario))),
            row.names = FALSE)
}


# ───────────────────────────────────────────────────────────────
# SECÇÃO 12: FIGURAS SUMÁRIAS
# ───────────────────────────────────────────────────────────────

# Figura 3: Comparação PAs vs Espécies

comp <- resultados_dist %>%
  mutate(Tipo = ifelse(Nome == "Areas_Protegidas", "Áreas Protegidas", "Espécies")) %>%
  group_by(Cenario, Tipo) %>%
  summarise(across(c(Pressao_Dupla_pp, Pressao_Climatica_pm,
                     Pressao_Uso_mp, Baixa_Pressao_mm), mean, na.rm = TRUE),
            .groups = "drop") %>%
  pivot_longer(cols = c(Baixa_Pressao_mm, Pressao_Uso_mp,
                         Pressao_Climatica_pm, Pressao_Dupla_pp),
               names_to = "Categoria", values_to = "Percentagem") %>%
  mutate(Categoria = factor(Categoria,
    levels = c("Baixa_Pressao_mm", "Pressao_Uso_mp",
               "Pressao_Climatica_pm", "Pressao_Dupla_pp"),
    labels = c("Baixa Pressão (−−)", "Pressão Uso (−+)",
               "Pressão Climática (+−)", "Pressão Dupla (++)")))

p_comp <- ggplot(comp, aes(x = Tipo, y = Percentagem, fill = Categoria)) +
  geom_bar(stat = "identity", position = "stack", alpha = 0.85) +
  facet_wrap(~Cenario, ncol = 2) +
  geom_text(aes(label = sprintf("%.1f%%", Percentagem)),
            position = position_stack(vjust = 0.5), size = 3, fontface = "bold") +
  scale_fill_manual(values = c("gray90", "gold2", "orange2", "#8B0000")) +
  labs(title = "Distribuição em Hotspots: Áreas Protegidas vs Espécies",
       x = NULL, y = "Percentagem Média (%)", fill = "Categoria") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))

ggsave(file.path(pasta, "Graficos", "Comparacao_PAs_vs_Especies.png"),
       p_comp, width = 23.33, height = 16.67, units = "in", dpi = 300)

# Figura 4: Distribuição média das espécies em hotspots

dist_media <- resultados_dist %>%
  filter(Nome != "Areas_Protegidas") %>%
  group_by(Cenario) %>%
  summarise(across(c(Baixa_Pressao_mm, Pressao_Uso_mp,
                     Pressao_Climatica_pm, Pressao_Dupla_pp), mean, na.rm = TRUE),
            .groups = "drop") %>%
  pivot_longer(cols = -Cenario, names_to = "Categoria", values_to = "Percentagem") %>%
  mutate(Categoria = factor(Categoria,
    levels = c("Baixa_Pressao_mm", "Pressao_Uso_mp",
               "Pressao_Climatica_pm", "Pressao_Dupla_pp"),
    labels = c("Baixa Pressão (−−)", "Pressão Uso (−+)",
               "Pressão Climática (+−)", "Pressão Dupla (++)")))

p_dist <- ggplot(dist_media, aes(x = Cenario, y = Percentagem, fill = Categoria)) +
  geom_bar(stat = "identity", alpha = 0.85) +
  geom_text(aes(label = sprintf("%.1f%%", Percentagem)),
            position = position_stack(vjust = 0.5), size = 3.5, fontface = "bold") +
  scale_fill_manual(values = c("gray90", "gold2", "orange2", "#8B0000")) +
  labs(title = "Distribuição Média das Espécies em Hotspots",
       x = "Cenário", y = "Percentagem Média (%)", fill = "Categoria") +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5))

ggsave(file.path(pasta, "Graficos", "Sumario_Distribuicao_Hotspots.png"),
       p_dist, width = 20, height = 13.33, units = "in", dpi = 300)

# Figura 5: Boxplot dos 4 AUCs com estrela das Áreas Protegidas

png(file.path(pasta, "Graficos", "Boxplot_4_Metricas_Separadas_com_PAs.png"),
    width = 7000, height = 6000, res = 300)
par(mfrow = c(2, 2), mar = c(9, 5, 4, 2))

for (metrica in c("AUC_Velocidade", "AUC_Distancia", "AUC_Turnover", "AUC_Instabilidade")) {
  especies <- resultados_auc %>% filter(Especie != "Areas_Protegidas") %>%
    select(Cenario, all_of(metrica)) %>% rename(Valor = 2)
  pas <- resultados_auc %>% filter(Especie == "Areas_Protegidas") %>%
    select(Cenario, all_of(metrica)) %>% rename(Valor_PA = 2)

  boxplot(Valor ~ Cenario, data = especies,
          main = gsub("AUC_", "", metrica), xlab = "", ylab = "Valor AUC",
          col = c("lightblue", "lightcoral", "lightgreen", "lightyellow"),
          las = 2, cex.main = 1.4, cex.lab = 1.2, cex.axis = 0.9)
  abline(h = 0.5, col = "gray50", lty = 2, lwd = 1.5)

  for (i in seq_along(unique(especies$Cenario))) {
    cn  <- unique(especies$Cenario)[i]
    vpa <- pas$Valor_PA[pas$Cenario == cn]
    if (length(vpa) > 0 && !is.na(vpa)) {
      points(i, vpa, pch = 8, col = "red", cex = 2.5, lwd = 2)
      text(i + 0.15, vpa, "PA", cex = 1.1, font = 2, col = "red", pos = 4)
    }
  }
  if (metrica == "AUC_Velocidade")
    legend("topright",
           legend = c("Espécies", "Áreas Protegidas"),
           pch = c(NA, 8), col = c("black", "red"),
           lwd = c(1, 2), pt.cex = c(1, 2), lty = c(1, NA),
           cex = 0.9, bty = "n")
}
dev.off()

# Figura 6: Médias de AUC por cenário e métrica

medias_auc <- resultados_auc %>%
  filter(Especie != "Areas_Protegidas") %>%
  group_by(Cenario) %>%
  summarise(Velocidade    = mean(AUC_Velocidade,    na.rm = TRUE),
            Distancia     = mean(AUC_Distancia,     na.rm = TRUE),
            Turnover      = mean(AUC_Turnover,       na.rm = TRUE),
            Instabilidade = mean(AUC_Instabilidade,  na.rm = TRUE),
            .groups = "drop") %>%
  pivot_longer(-Cenario, names_to = "Metrica", values_to = "Media_AUC")

p_med <- ggplot(medias_auc, aes(x = Cenario, y = Media_AUC, fill = Metrica)) +
  geom_bar(stat = "identity", position = "dodge", alpha = 0.8) +
  geom_text(aes(label = sprintf("%.3f", Media_AUC)),
            position = position_dodge(width = 0.9), vjust = -0.5, size = 3) +
  scale_fill_brewer(palette = "Set1") +
  labs(title = "Valores Médios de AUC por Cenário e Métrica",
       x = "Cenário", y = "AUC Médio", fill = "Métrica") +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5)) +
  ylim(0, max(medias_auc$Media_AUC) * 1.15)

ggsave(file.path(pasta, "Graficos", "Sumario_Medias_Por_Cenario.png"),
       p_med, width = 5000 / 300, height = 4000 / 300, dpi = 300)

# Figura 11: Top 10 espécies por categoria de pressão (barras empilhadas)

get_legend <- function(p) {
  g <- ggplot_gtable(ggplot_build(p))
  leg <- which(sapply(g$grobs, function(x) x$name) == "guide-box")
  g$grobs[[leg]]
}

plots_stacked <- lapply(cenarios, function(cenario) {
  dp <- resultados_dist %>%
    filter(Cenario == cenario, Nome != "Areas_Protegidas") %>%
    mutate(Pressao_Total = Pressao_Dupla_pp + Pressao_Climatica_pm + Pressao_Uso_mp) %>%
    arrange(desc(Pressao_Total)) %>%
    head(10)

  dp$Nome <- factor(dp$Nome, levels = rev(dp$Nome))

  dl <- dp %>%
    select(Nome, Baixa_Pressao_mm, Pressao_Uso_mp, Pressao_Climatica_pm, Pressao_Dupla_pp) %>%
    pivot_longer(-Nome, names_to = "Categoria", values_to = "Percentagem") %>%
    mutate(Categoria = factor(Categoria,
      levels = c("Baixa_Pressao_mm","Pressao_Uso_mp","Pressao_Climatica_pm","Pressao_Dupla_pp"),
      labels = c("−−","−+","+−","++")))

  ggplot(dl, aes(x = Nome, y = Percentagem, fill = Categoria)) +
    geom_bar(stat = "identity", alpha = 0.9) +
    coord_flip() +
    labs(title = cenario, x = NULL, y = NULL, fill = NULL) +
    theme_minimal(base_size = 9) +
    theme(plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
          axis.text.y = element_text(size = 7, face = "italic"),
          legend.position = "none") +
    scale_fill_manual(values = c("gray85", "gold2", "orange2", "#8B0000")) +
    scale_y_continuous(expand = c(0, 0))
})

p_leg <- ggplot(data.frame(x=1,y=1,z=factor("−−",levels=c("−−","−+","+−","++"))),
                aes(x,y,fill=z)) +
  geom_bar(stat="identity") +
  scale_fill_manual(values = c("gray85","gold2","orange2","#8B0000"),
                    labels = c("Baixa Pressão (−−)","Pressão Uso (−+)",
                               "Pressão Climática (+−)","Pressão Dupla (++)")) +
  theme_minimal() + theme(legend.position = "bottom")

png(file.path(pasta, "Graficos", "Barras_Top10_Stacked_Grid_4Cenarios.png"),
    width = 7000, height = 7000, res = 300)
grid.arrange(plots_stacked[[1]], plots_stacked[[2]],
             plots_stacked[[3]], plots_stacked[[4]],
             get_legend(p_leg), ncol = 2, heights = c(1, 1, 0.15),
             top = textGrob("Top 10 Espécies Mais Afetadas por Cenário",
                            gp = gpar(fontsize = 18, fontface = "bold")))
dev.off()

# Figura 12b: Scatter matrix dos 4 AUCs

png(file.path(pasta, "Graficos", "Scatter_4AUCs_Grid_4Cenarios.png"),
    width = 8000, height = 8000, res = 300)
par(mfrow = c(2, 2), mar = c(1,1,3,1), oma = c(0,0,3,0))
for (cenario in cenarios) {
  d <- resultados_auc %>%
    filter(Cenario == cenario, Especie != "Areas_Protegidas") %>%
    select(AUC_Velocidade, AUC_Distancia, AUC_Turnover, AUC_Instabilidade)
  pairs(d, main = cenario, pch = 19, col = rgb(0,0.2,0.8,0.4), cex = 0.6,
        labels = c("Vel","Dist","Turn","Inst"), cex.main = 1.3, cex.labels = 1.0)
}
mtext("Correlações entre os 4 AUCs — Todos os Cenários",
      outer = TRUE, cex = 1.8, font = 2)
dev.off()

# Heatmaps (Anexo V): Top 15 espécies por cenário

for (cenario in cenarios) {
  top15 <- resultados_auc %>%
    filter(Cenario == cenario, Especie != "Areas_Protegidas") %>%
    arrange(desc(AUC_Medio)) %>% head(15)

  m <- as.matrix(top15 %>%
    select(AUC_Velocidade, AUC_Distancia, AUC_Turnover, AUC_Instabilidade, AUC_Medio))
  rownames(m) <- top15$Especie
  colnames(m) <- c("Velocidade", "Distância", "Turnover", "Instabilidade", "Média")

  png(file.path(pasta, "Graficos", paste0("Heatmap_4AUCs_", cenario, ".png")),
      width = 6000, height = 7000, res = 300)
  par(mar = c(8, 12, 4, 4))
  image(t(m[nrow(m):1, ]),
        col = colorRampPalette(c("white", "yellow", "orange", "red"))(100),
        axes = FALSE,
        main = paste("Heatmap 4 AUCs + Média — Top 15 Espécies —", cenario),
        cex.main = 1.4)
  axis(1, at = seq(0, 1, length.out = 5), labels = colnames(m), las = 2, cex.axis = 1.1)
  axis(2, at = seq(0, 1, length.out = nrow(m)), labels = rev(rownames(m)), las = 1, cex.axis = 0.9)
  for (i in 1:nrow(m)) for (j in 1:ncol(m))
    text((j-1)/(ncol(m)-1), 1-(i-1)/(nrow(m)-1),
         sprintf("%.3f", m[i,j]), cex = 1.1, font = ifelse(j==5, 2, 1), col = "black")
  dev.off()
}

cat("\nAnálise concluída.\n")
