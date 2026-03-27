

############################################################
# RANDOM FOREST PARA d13C DO SOLO
# Fluxo completo com:
# 1) simulação de banco
# 2) curadoria/QC
# 3) split estratificado
# 4) seleção de variáveis
# 5) RF geral e RF hierarquizado por cobertura do solo
# 6) validação cruzada e teste independente
# 7) LOGO por grupamento
# 8) autocorrelação espacial dos resíduos (Moran's I)
# 9) interpolação/predição espacial em raster
# 10) PDPs e importância de variáveis
############################################################

rm(list = ls())

############################
# 0. PACOTES
############################
packs <- c(
  "tidyverse",
  "caret",
  "ranger",
  "VSURF",
  "terra",
  "sf",
  "spdep",
  "pdp",
  "vip",
  "ggplot2",
  "patchwork"
)

to_install <- packs[!packs %in% installed.packages()[, "Package"]]
if(length(to_install) > 0) install.packages(to_install)

lapply(packs, library, character.only = TRUE)

set.seed(123)

############################
# 1. SIMULAÇÃO DO BANCO DE DADOS
############################
# - resposta: d13C_soil
# - cobertura do solo: floresta, savana, pastagem
# - variáveis pedológicas, climáticas, ambientais
# - coordenadas e grupamento regional

n <- 1200

dados <- tibble(
  id = 1:n,
  group_id = sample(paste0("G", 1:6), n, replace = TRUE),
  land_cover = sample(c("forest", "savanna", "pasture"), n, replace = TRUE,
                      prob = c(0.40, 0.30, 0.30)),
  x = runif(n, -74, -44),   # longitude aproximada Amazônia ampliada
  y = runif(n, -18,   6),   # latitude aproximada
  clay = pmin(pmax(rnorm(n, 38, 15), 5), 85),
  sand = pmin(pmax(rnorm(n, 42, 18), 5), 90),
  soc = pmax(rnorm(n, 22, 9), 1),              # carbono orgânico do solo
  ph = pmin(pmax(rnorm(n, 5.3, 0.8), 3.5), 7.5),
  cec = pmax(rnorm(n, 12, 5), 1),
  bd = pmax(rnorm(n, 1.25, 0.18), 0.7),
  map = pmax(rnorm(n, 2200, 500), 700),        # precipitação anual
  mat = rnorm(n, 26, 2.0),                     # temperatura média anual
  pet = pmax(rnorm(n, 1450, 180), 800),
  vpd = pmax(rnorm(n, 1.5, 0.45), 0.2),
  elev = pmax(rnorm(n, 180, 120), 0),
  ndvi = pmin(pmax(rnorm(n, 0.63, 0.12), 0.15), 0.92)
)

# Introduz alguma correlação plausível
dados <- dados %>%
  mutate(
    sand = sand + (50 - clay) * 0.25,
    pet  = pet + (mat - mean(mat)) * 55,
    vpd  = vpd + (mat - mean(mat)) * 0.08 - (map - mean(map)) * 0.00012,
    ndvi = ndvi + ifelse(land_cover == "forest",  0.08,
                         ifelse(land_cover == "savanna", -0.02, -0.08))
  ) %>%
  mutate(
    ndvi = pmin(pmax(ndvi, 0.10), 0.95),
    sand = pmin(pmax(sand, 5), 90),
    pet  = pmax(pet, 800),
    vpd  = pmax(vpd, 0.15)
  )

# Efeito de cobertura e efeito regional
efeito_land <- c(forest = -1.8, savanna = 0.2, pasture = 1.1)
efeito_group <- c(G1 = -0.6, G2 = 0.1, G3 = 0.4, G4 = -0.2, G5 = 0.7, G6 = -0.3)

# Resposta simulada: d13C do solo
# Faixa aproximada esperada: entre -30 e -12
dados <- dados %>%
  mutate(
    d13C_soil =
      -26.5 +
      efeito_land[land_cover] +
      0.010 * clay -
      0.018 * soc +
      0.0008 * pet +
      0.75 * vpd +
      0.020 * mat -
      0.00055 * map -
      0.90 * ndvi +
      0.008 * ph +
      efeito_group[group_id] +
      0.00003 * x * y +
      rnorm(n, 0, 1.4)
  )

summary(dados$d13C_soil)

# Inserindo alguns outliers artificiais
set.seed(321)
idx_out <- sample(1:n, 12)
dados$d13C_soil[idx_out[1:6]]  <- runif(6, -38, -31)
dados$d13C_soil[idx_out[7:12]] <- runif(6,  -10, -6)

############################
# 2. CURADORIA / CONTROLE DE QUALIDADE
############################
# Inspeção de faixa plausível para d13C do solo
# Faixa esperada ~ -30 a -12‰
# Marcar e remover registros fora dessa faixa. :contentReference[oaicite:2]{index=2}

# Estatísticas descritivas antes da curadoria
summary(dados$d13C_soil)
sd(dados$d13C_soil, na.rm = TRUE)

# Visualização inicial
p_hist_before <- ggplot(dados, aes(d13C_soil)) +
  geom_histogram(bins = 35) +
  theme_minimal() +
  labs(title = "Histograma antes da curadoria")

p_box_before <- ggplot(dados, aes(y = d13C_soil)) +
  geom_boxplot() +
  theme_minimal() +
  labs(title = "Boxplot antes da curadoria")

print(p_hist_before + p_box_before)

# Marcação de possíveis inconsistências
dados <- dados %>%
  mutate(flag_range = ifelse(d13C_soil < -30 | d13C_soil > -12, 1, 0))

table(dados$flag_range)

# Remoção dos registros fora da faixa plausível
dados_qc <- dados %>%
  filter(flag_range == 0) %>%
  select(-flag_range)

# Estatísticas após curadoria
summary(dados_qc$d13C_soil)
sd(dados_qc$d13C_soil, na.rm = TRUE)

p_hist_after <- ggplot(dados_qc, aes(d13C_soil)) +
  geom_histogram(bins = 35) +
  theme_minimal() +
  labs(title = "Histograma após curadoria")

p_box_after <- ggplot(dados_qc, aes(y = d13C_soil)) +
  geom_boxplot() +
  theme_minimal() +
  labs(title = "Boxplot após curadoria")

print(p_hist_after + p_box_after)

############################
# 3. PREPARAÇÃO DAS VARIÁVEIS
############################
dados_qc <- dados_qc %>%
  mutate(
    land_cover = factor(land_cover, levels = c("forest", "savanna", "pasture")),
    group_id   = factor(group_id)
  )

# Três níveis de complexidade:
# M1 = apenas cobertura do solo
# M2 = cobertura + pedológicas
# M3 = cobertura + pedológicas + climáticas/ambientais :contentReference[oaicite:3]{index=3}

vars_land <- c("land_cover")

vars_soil <- c("clay", "sand", "soc", "ph", "cec", "bd")

vars_clim_env <- c("map", "mat", "pet", "vpd", "elev", "ndvi")

vars_m1 <- vars_land
vars_m2 <- c(vars_land, vars_soil)
vars_m3 <- c(vars_land, vars_soil, vars_clim_env)

############################
# 4. SPLIT ESTRATIFICADO 80/20
############################
# Estratificando pela cobertura do solo. :contentReference[oaicite:4]{index=4}

set.seed(456)
train_idx <- createDataPartition(dados_qc$land_cover, p = 0.80, list = FALSE)

train_dat <- dados_qc[train_idx, ]
test_dat  <- dados_qc[-train_idx, ]

prop.table(table(train_dat$land_cover))
prop.table(table(test_dat$land_cover))

############################
# 5. FILTRO DE CORRELAÇÃO ENTRE PREDITORES NUMÉRICOS
############################
# Spearman entre covariáveis candidatas :contentReference[oaicite:5]{index=5}

num_vars_all <- c(vars_soil, vars_clim_env)

cor_mat <- cor(train_dat[, num_vars_all], method = "spearman", use = "pairwise.complete.obs")
print(round(cor_mat, 2))

# Remoção opcional de variáveis altamente correlacionadas
high_cor_idx <- findCorrelation(cor_mat, cutoff = 0.80, names = TRUE, exact = TRUE)
high_cor_idx

vars_num_filtered <- setdiff(num_vars_all, high_cor_idx)
vars_num_filtered

# Reconstruindo conjuntos após filtro
vars_m2_f <- c(vars_land, intersect(vars_soil, vars_num_filtered))
vars_m3_f <- c(vars_land, vars_num_filtered)

############################
# 6. FUNÇÕES AUXILIARES
############################

calc_metrics <- function(obs, pred) {
  tibble(
    RMSE = sqrt(mean((obs - pred)^2, na.rm = TRUE)),
    MAE  = mean(abs(obs - pred), na.rm = TRUE),
    R2   = cor(obs, pred, use = "complete.obs")^2
  )
}

fit_rf_ranger <- function(formula, data, seed = 123) {
  set.seed(seed)
  ranger(
    formula = formula,
    data = data,
    importance = "permutation",
    num.trees = 700,
    mtry = NULL,              # ranger escolhe padrão, mas podemos tunar via caret
    min.node.size = 5,
    splitrule = "variance",
    respect.unordered.factors = "partition",
    seed = seed
  )
}

predict_rf <- function(model, newdata) {
  predict(model, data = newdata)$predictions
}

make_formula <- function(response, predictors) {
  as.formula(
    paste(response, "~", paste(predictors, collapse = " + "))
  )
}

############################
# 7. TUNING COM CARET (RF VIA RANGER)
############################
# Tuning simples dos modelos RF com CV repetida.
# Isso substitui a ideia de "ajuste de hiperparâmetros por validação cruzada". :contentReference[oaicite:6]{index=6}

fit_rf_caret <- function(data, predictors, response = "d13C_soil", seed = 123) {
  set.seed(seed)
  
  form <- make_formula(response, predictors)
  
  # grid de tuning
  p <- length(predictors)
  mtry_grid <- unique(pmax(1, floor(c(sqrt(p), p/3, p/2))))
  min_node_grid <- c(3, 5, 10)
  
  grid <- expand.grid(
    mtry = mtry_grid,
    splitrule = "variance",
    min.node.size = min_node_grid
  )
  
  ctrl <- trainControl(
    method = "repeatedcv",
    number = 5,
    repeats = 3
  )
  
  train(
    form,
    data = data,
    method = "ranger",
    trControl = ctrl,
    tuneGrid = grid,
    importance = "permutation",
    num.trees = 700,
    metric = "RMSE"
  )
}

############################
# 8. MODELOS GERAIS: M1, M2, M3
############################
# Modelo geral sem hierarquização explícita. :contentReference[oaicite:7]{index=7}

rf_m1 <- fit_rf_caret(train_dat, vars_m1, seed = 101)
rf_m2 <- fit_rf_caret(train_dat, vars_m2_f, seed = 102)
rf_m3 <- fit_rf_caret(train_dat, vars_m3_f, seed = 103)

rf_m1
rf_m2
rf_m3

# Predições no teste independente
pred_m1 <- predict(rf_m1, newdata = test_dat)
pred_m2 <- predict(rf_m2, newdata = test_dat)
pred_m3 <- predict(rf_m3, newdata = test_dat)

met_m1 <- calc_metrics(test_dat$d13C_soil, pred_m1) %>% mutate(model = "General_M1_landcover")
met_m2 <- calc_metrics(test_dat$d13C_soil, pred_m2) %>% mutate(model = "General_M2_land_soil")
met_m3 <- calc_metrics(test_dat$d13C_soil, pred_m3) %>% mutate(model = "General_M3_land_soil_clim")

metrics_general <- bind_rows(met_m1, met_m2, met_m3) %>%
  relocate(model)

metrics_general

############################
# 9. SELEÇÃO DE VARIÁVEIS POR RFE
############################
# Aplicando RFE em cima do conjunto mais completo.
# Para simplificar, codificamos fatores com dummy variables.
# Isso segue a ideia de RFE/VSURF. :contentReference[oaicite:8]{index=8}

# Preparando design matrix
x_train_full <- model.matrix(
  make_formula("d13C_soil", vars_m3_f),
  data = train_dat
)[, -1]

y_train_full <- train_dat$d13C_soil

ctrl_rfe <- rfeControl(functions = rfFuncs, method = "cv", number = 5)

set.seed(222)
rfe_fit <- rfe(
  x = x_train_full,
  y = y_train_full,
  sizes = seq(2, min(ncol(x_train_full), 12), by = 2),
  rfeControl = ctrl_rfe
)

rfe_fit
predictors(rfe_fit)

# VSURf (opcional porque pode ser mais pesado)

# set.seed(333)
# vsurf_fit <- VSURF(x = as.data.frame(x_train_full), y = y_train_full, ntree = 500)
# vsurf_fit$varselect.pred

############################
# 10. MODELO FINAL GERAL COM VARIÁVEIS SELECIONADAS
############################
# Aqui vamos usar as variáveis escolhidas pelo RFE.
# Como RFE opera sobre a matrix com dummies, a fórmula abaixo será feita
# a partir do modelo matricial com ranger diretamente.

train_x_rfe <- as.data.frame(x_train_full[, predictors(rfe_fit), drop = FALSE])
train_x_rfe$d13C_soil <- y_train_full

set.seed(444)
rf_final_general <- ranger(
  d13C_soil ~ .,
  data = train_x_rfe,
  importance = "permutation",
  num.trees = 900,
  min.node.size = 5,
  splitrule = "variance",
  seed = 444
)

# Preparando conjunto de teste equivalente
x_test_full <- model.matrix(
  make_formula("d13C_soil", vars_m3_f),
  data = test_dat
)[, -1]

test_x_rfe <- as.data.frame(x_test_full[, predictors(rfe_fit), drop = FALSE])

pred_final_general <- predict(rf_final_general, data = test_x_rfe)$predictions

metrics_final_general <- calc_metrics(test_dat$d13C_soil, pred_final_general) %>%
  mutate(model = "General_final_RFE")

metrics_final_general

############################
# 11. MODELOS HIERARQUIZADOS POR COBERTURA
############################
# Agora a segunda estrutura: submodelos específicos por classe
# (forest, savanna, pasture). :contentReference[oaicite:9]{index=9}

# Nos submodelos hierarquizados, não incluímos land_cover como preditora,
# porque cada modelo já é ajustado dentro da própria classe.

vars_hier <- vars_num_filtered

fit_hier_model <- function(train_data_subset, seed = 123) {
  fit_rf_caret(
    data = train_data_subset,
    predictors = vars_hier,
    response = "d13C_soil",
    seed = seed
  )
}

train_forest  <- train_dat %>% filter(land_cover == "forest")
train_savanna <- train_dat %>% filter(land_cover == "savanna")
train_pasture <- train_dat %>% filter(land_cover == "pasture")

rf_forest  <- fit_hier_model(train_forest,  seed = 501)
rf_savanna <- fit_hier_model(train_savanna, seed = 502)
rf_pasture <- fit_hier_model(train_pasture, seed = 503)

# Predição no teste, roteando cada amostra ao modelo da sua classe
test_hier <- test_dat

pred_hier <- rep(NA, nrow(test_hier))

idx_forest  <- which(test_hier$land_cover == "forest")
idx_savanna <- which(test_hier$land_cover == "savanna")
idx_pasture <- which(test_hier$land_cover == "pasture")

pred_hier[idx_forest]  <- predict(rf_forest,  newdata = test_hier[idx_forest, ])
pred_hier[idx_savanna] <- predict(rf_savanna, newdata = test_hier[idx_savanna, ])
pred_hier[idx_pasture] <- predict(rf_pasture, newdata = test_hier[idx_pasture, ])

metrics_hier <- calc_metrics(test_hier$d13C_soil, pred_hier) %>%
  mutate(model = "Hierarchical_RF")

metrics_hier

############################
# 12. COMPARAÇÃO: GERAL vs HIERÁRQUICO
############################
comparison_models <- bind_rows(
  metrics_general,
  metrics_final_general,
  metrics_hier
) %>%
  arrange(RMSE)

comparison_models

############################
# 13. IMPORTÂNCIA DE VARIÁVEIS
############################
# Modelo geral M3 (caret) e modelo final geral (ranger com RFE)

vip_general_m3 <- vip::vip(rf_m3$finalModel, num_features = 15) +
  ggtitle("Importância das variáveis - RF geral M3")
print(vip_general_m3)

vip_final <- vip::vip(rf_final_general, num_features = 15) +
  ggtitle("Importância das variáveis - RF final com RFE")
print(vip_final)

############################
# 14. PDPs (Partial Dependence Plots)
############################
# Para PDP com ranger, vamos usar o modelo final geral ajustado sobre matrix.
# Escolhendo até 4 variáveis se existirem.

vars_for_pdp <- head(predictors(rfe_fit), 4)

for(v in vars_for_pdp) {
  pd <- partial(
    object = rf_final_general,
    pred.var = v,
    train = train_x_rfe
  )
  
  p <- autoplot(pd, contour = FALSE) +
    theme_minimal() +
    labs(
      title = paste("PDP -", v),
      x = v,
      y = "d13C_soil predito"
    )
  
  print(p)
}

############################
# 15. GRÁFICO OBSERVADO vs PREDITO
############################
plot_obs_pred <- tibble(
  obs = test_dat$d13C_soil,
  pred_general = pred_final_general,
  pred_hier = pred_hier
)

p1 <- ggplot(plot_obs_pred, aes(obs, pred_general)) +
  geom_point(alpha = 0.5) +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  theme_minimal() +
  labs(title = "Observado vs Predito - RF geral final",
       x = "Observado", y = "Predito")

p2 <- ggplot(plot_obs_pred, aes(obs, pred_hier)) +
  geom_point(alpha = 0.5) +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  theme_minimal() +
  labs(title = "Observado vs Predito - RF hierarquizado",
       x = "Observado", y = "Predito")

print(p1 + p2)

############################
# 16. LOGO (Leave-One-Group-Out) POR GRUPAMENTO
############################
# Avaliar extrapolação regional. :contentReference[oaicite:10]{index=10}

logo_results <- list()

for(g in levels(dados_qc$group_id)) {
  
  train_logo <- dados_qc %>% filter(group_id != g)
  test_logo  <- dados_qc %>% filter(group_id == g)
  
  # Garante que haja todas as classes no treino
  if(length(unique(train_logo$land_cover)) < 3) next
  
  # Modelo geral M3 filtrado
  rf_logo <- fit_rf_caret(train_logo, vars_m3_f, seed = 600 + as.numeric(gsub("G", "", g)))
  
  pred_logo <- predict(rf_logo, newdata = test_logo)
  
  logo_results[[g]] <- calc_metrics(test_logo$d13C_soil, pred_logo) %>%
    mutate(group_left_out = g)
}

logo_metrics <- bind_rows(logo_results) %>%
  relocate(group_left_out)

logo_metrics

# Resumo LOGO
logo_summary <- logo_metrics %>%
  summarise(
    RMSE_mean = mean(RMSE, na.rm = TRUE),
    MAE_mean  = mean(MAE, na.rm = TRUE),
    R2_mean   = mean(R2, na.rm = TRUE)
  )

logo_summary

############################
# 17. AUTOCORRELAÇÃO ESPACIAL DOS RESÍDUOS
############################
# Decidir se basta a predição RF ou se seria necessária
# correção espacial adicional com base nos resíduos. Aqui fazemos a checagem
# simples com Moran's I. :contentReference[oaicite:11]{index=11}

test_resid <- test_dat %>%
  mutate(
    pred_rf = pred_final_general,
    resid_rf = d13C_soil - pred_rf
  )

# Construindo vizinhança por k-nearest neighbors
coords <- as.matrix(test_resid[, c("x", "y")])
knn <- knearneigh(coords, k = 8)
nb <- knn2nb(knn)
lw <- nb2listw(nb, style = "W")

moran_res <- moran.test(test_resid$resid_rf, lw)
moran_res

# Interpretação simples
if(moran_res$p.value < 0.05) {
  message("Há evidência de autocorrelação espacial residual. Em aplicação real, vale considerar RF + krigagem dos resíduos.")
} else {
  message("Não há evidência forte de autocorrelação espacial residual. A predição puramente por RF pode ser suficiente.")
}

############################
# 18. GERAÇÃO DE RASTERS DE COVARIÁVEIS (SIMULADOS)
############################
# Agora vamos simular camadas raster para toda a área de estudo
# e aplicar o RF final para produzir uma 'isoscape'. :contentReference[oaicite:12]{index=12}

# Extensão e resolução
r0 <- rast(
  xmin = -74, xmax = -44,
  ymin = -18, ymax = 6,
  resolution = 0.25
)

# Coordenadas dos pixels
xy <- crds(r0, df = TRUE)

# Simulando camadas raster com gradientes espaciais plausíveis
r_clay <- setValues(r0, pmin(pmax(35 + 0.15 * xy$y - 0.10 * xy$x + rnorm(nrow(xy), 0, 6), 5), 85))
r_sand <- setValues(r0, pmin(pmax(55 - values(r_clay) + rnorm(nrow(xy), 0, 5), 5), 90))
r_soc  <- setValues(r0, pmax(20 + 0.30 * xy$y + rnorm(nrow(xy), 0, 4), 1))
r_ph   <- setValues(r0, pmin(pmax(5.2 + 0.02 * xy$y + rnorm(nrow(xy), 0, 0.25), 3.8), 7.2))
r_cec  <- setValues(r0, pmax(11 + 0.08 * values(r_clay) + rnorm(nrow(xy), 0, 2), 1))
r_bd   <- setValues(r0, pmax(1.25 - 0.003 * values(r_soc) + rnorm(nrow(xy), 0, 0.06), 0.7))
r_map  <- setValues(r0, pmax(2300 + 20 * xy$y - 8 * xy$x + rnorm(nrow(xy), 0, 120), 700))
r_mat  <- setValues(r0, 27 - 0.04 * xy$y + rnorm(nrow(xy), 0, 0.6))
r_pet  <- setValues(r0, pmax(1400 + 18 * values(r_mat) - 0.06 * values(r_map) + rnorm(nrow(xy), 0, 60), 800))
r_vpd  <- setValues(r0, pmax(1.4 + 0.05 * values(r_mat) - 0.00025 * values(r_map) + rnorm(nrow(xy), 0, 0.08), 0.15))
r_elev <- setValues(r0, pmax(150 + 2 * xy$y + rnorm(nrow(xy), 0, 60), 0))
r_ndvi <- setValues(r0, pmin(pmax(0.60 + 0.00008 * values(r_map) - 0.00018 * values(r_pet) + rnorm(nrow(xy), 0, 0.03), 0.1), 0.95))

# Cobertura do solo categórica simulada
land_num <- ifelse(values(r_ndvi) > 0.70, 1,
                   ifelse(values(r_ndvi) > 0.52, 2, 3))
r_land <- setValues(r0, land_num)

# Empilhando
covs <- c(r_land, r_clay, r_sand, r_soc, r_ph, r_cec, r_bd,
          r_map, r_mat, r_pet, r_vpd, r_elev, r_ndvi)

names(covs) <- c("land_cover", "clay", "sand", "soc", "ph", "cec", "bd",
                 "map", "mat", "pet", "vpd", "elev", "ndvi")

############################
# 19. PREDIÇÃO ESPACIAL COM O MODELO GERAL M3
############################
# Como o modelo caret com ranger aceita data.frame, vamos extrair os pixels.

pred_df <- as.data.frame(covs, xy = FALSE, na.rm = FALSE)

# Ajustando codificação de land_cover
pred_df$land_cover <- factor(
  c("forest", "savanna", "pasture")[pred_df$land_cover],
  levels = c("forest", "savanna", "pasture")
)

# Predição com modelo geral M3
pred_vals_general_m3 <- predict(rf_m3, newdata = pred_df)

r_pred_general <- r0
values(r_pred_general) <- pred_vals_general_m3

plot(r_pred_general, main = expression("Isoscape predita de " * delta^13 * "C do solo"))

############################
# 20. PREDIÇÃO ESPACIAL COM O MODELO HIERARQUIZADO
############################
pred_hier_spatial <- rep(NA, nrow(pred_df))

ii_f <- which(pred_df$land_cover == "forest")
ii_s <- which(pred_df$land_cover == "savanna")
ii_p <- which(pred_df$land_cover == "pasture")

if(length(ii_f) > 0) pred_hier_spatial[ii_f] <- predict(rf_forest,  newdata = pred_df[ii_f, ])
if(length(ii_s) > 0) pred_hier_spatial[ii_s] <- predict(rf_savanna, newdata = pred_df[ii_s, ])
if(length(ii_p) > 0) pred_hier_spatial[ii_p] <- predict(rf_pasture, newdata = pred_df[ii_p, ])

r_pred_hier <- r0
values(r_pred_hier) <- pred_hier_spatial

plot(r_pred_hier, main = expression("Isoscape predita - RF hierarquizado"))

############################
# 21. INCERTEZA ESPACIAL SIMPLES
############################
# Random Forest padrão não dá intervalo de predição diretamente de forma tão
# elegante aqui. Uma alternativa simples é usar o desvio-padrão entre árvores
# quando disponível por abordagem específica, ou bootstrapping.
# Aqui vamos ilustrar um mapa de incerteza via ensembles simples.

set.seed(777)
n_ens <- 10
pred_ens <- matrix(NA, nrow = nrow(pred_df), ncol = n_ens)

for(i in 1:n_ens) {
  samp_idx <- sample(1:nrow(train_dat), replace = TRUE)
  train_boot <- train_dat[samp_idx, ]
  
  mod_boot <- ranger(
    formula = make_formula("d13C_soil", vars_m3_f),
    data = train_boot,
    importance = "none",
    num.trees = 400,
    min.node.size = 5,
    splitrule = "variance",
    respect.unordered.factors = "partition",
    seed = 1000 + i
  )
  
  pred_ens[, i] <- predict(mod_boot, data = pred_df)$predictions
}

pred_sd <- apply(pred_ens, 1, sd, na.rm = TRUE)

r_unc <- r0
values(r_unc) <- pred_sd

plot(r_unc, main = "Incerteza espacial simples (SD entre ensembles)")

############################
# 22. EXPORTAÇÃO DOS RASTERS
############################
writeRaster(r_pred_general, "isoscape_d13C_RF_general.tif", overwrite = TRUE)
writeRaster(r_pred_hier,   "isoscape_d13C_RF_hierarchical.tif", overwrite = TRUE)
writeRaster(r_unc,         "isoscape_d13C_RF_uncertainty_sd.tif", overwrite = TRUE)

############################
# 23. RESULTADOS FINAIS RESUMIDOS
############################
cat("\n=============================\n")
cat("MÉTRICAS - MODELOS GERAIS\n")
print(metrics_general)

cat("\n=============================\n")
cat("MÉTRICA - MODELO FINAL GERAL (RFE)\n")
print(metrics_final_general)

cat("\n=============================\n")
cat("MÉTRICA - MODELO HIERARQUIZADO\n")
print(metrics_hier)

cat("\n=============================\n")
cat("COMPARAÇÃO FINAL\n")
print(comparison_models)

cat("\n=============================\n")
cat("LOGO POR GRUPAMENTO\n")
print(logo_metrics)

cat("\n=============================\n")
cat("RESUMO LOGO\n")
print(logo_summary)

cat("\n=============================\n")
cat("MORAN'S I DOS RESÍDUOS\n")
print(moran_res)



