# =========================================================
# SELEÇÃO DE MODELOS (LM + LMM) - VERSÃO DIDÁTICA
# REDUZIDA PARA 10 VARIÁVEIS CONTÍNUAS
# =========================================================

# ---------------------------------------------------------
# NOTAS SOBRE MULTICOLINEARIDADE
# ---------------------------------------------------------

# Antes do ajuste dos modelos, a multicolinearidade entre os
# preditores deve ser avaliada para evitar redundância e
# instabilidade nas estimativas.

# 1) Correlação de Pearson
#    - Variáveis com |r| >= 0.8 não devem permanecer juntas
#      no mesmo modelo.
#    - Nesses casos, uma das variáveis deve ser removida com base
#      em relevância ecológica e interpretabilidade.

# 2) VIF
#    - O VIF pode ser usado como controle adicional.
#    - Critérios usuais:
#         VIF < 5   -> aceitável
#         VIF 5-10  -> atenção
#         VIF > 10  -> problemático

# ---------------------------------------------------------
# 0) PACOTES
# ---------------------------------------------------------
library(tidyverse)
library(MASS)
library(MuMIn)
library(lme4)
library(lmerTest)
library(broom)
library(broom.mixed)
library(car)

options(na.action = "na.fail")

# ---------------------------------------------------------
# 1) GERAR BANCO DE DADOS FICTÍCIO
# ---------------------------------------------------------
set.seed(42)

n <- 1000

# gerar 10 variáveis contínuas correlacionadas
Sigma <- matrix(0.30, 10, 10)
diag(Sigma) <- 1

Sigma[1,2] <- Sigma[2,1] <- 0.75
Sigma[3,4] <- Sigma[4,3] <- 0.70
Sigma[5,6] <- Sigma[6,5] <- 0.65

X <- MASS::mvrnorm(n = n, mu = rep(0, 10), Sigma = Sigma)
X <- as.data.frame(X)
colnames(X) <- paste0("var", 4:13)

# criar banco
df <- data.frame(
  uso_do_solo = sample(c("Floresta", "Pastagem", "Cerrado"),
                       size = n, replace = TRUE,
                       prob = c(0.45, 0.35, 0.20)),
  geologia = sample(c("Sedimentar", "Basalto", "Metamorfica"),
                    size = n, replace = TRUE,
                    prob = c(0.45, 0.30, 0.25)),
  nucleo = sample(c("N1", "N2", "N3", "N4", "N5"),
                  size = n, replace = TRUE)
)

df <- bind_cols(df, X)

# criar resposta fictícia
efeito_nucleo <- c(N1 = 0.0, N2 = 0.8, N3 = -0.6, N4 = 1.1, N5 = -0.5)

df$d13C <- -28 +
  1.2 * df$var4 -
  1.0 * df$var5 +
  0.7 * df$var6 +
  0.5 * df$var8 -
  0.8 * df$var11 +
  0.6 * df$var13 +
  ifelse(df$uso_do_solo == "Pastagem", 1.2, 0) +
  ifelse(df$uso_do_solo == "Cerrado", 0.7, 0) +
  ifelse(df$geologia == "Basalto", 0.9, 0) +
  ifelse(df$geologia == "Metamorfica", -0.8, 0) +
  efeito_nucleo[df$nucleo] +
  rnorm(n, mean = 0, sd = 1.5)

# ---------------------------------------------------------
# 2) PREPARAÇÃO DOS DADOS
# ---------------------------------------------------------

# transformar variáveis categóricas em fator
df$uso_do_solo <- as.factor(df$uso_do_solo)
df$geologia    <- as.factor(df$geologia)
df$nucleo      <- as.factor(df$nucleo)

# padronizar contínuas
df <- df %>%
  mutate(
    var4_z  = as.numeric(scale(var4)),
    var5_z  = as.numeric(scale(var5)),
    var6_z  = as.numeric(scale(var6)),
    var7_z  = as.numeric(scale(var7)),
    var8_z  = as.numeric(scale(var8)),
    var9_z  = as.numeric(scale(var9)),
    var10_z = as.numeric(scale(var10)),
    var11_z = as.numeric(scale(var11)),
    var12_z = as.numeric(scale(var12)),
    var13_z = as.numeric(scale(var13))
  )

# ---------------------------------------------------------
# 3) AVALIAR CORRELAÇÃO ENTRE PREDITORES CONTÍNUOS
# ---------------------------------------------------------

cor_mat <- cor(
  df %>% dplyr::select(var4_z, var5_z, var6_z, var7_z, var8_z,
                       var9_z, var10_z, var11_z, var12_z, var13_z),
  use = "pairwise.complete.obs"
)

# mostrar pares com correlação forte
cor_alta <- which(abs(cor_mat) >= 0.8 & abs(cor_mat) < 1, arr.ind = TRUE)

if (nrow(cor_alta) > 0) {
  cat("\nPares com |r| >= 0.8:\n")
  print(data.frame(
    var_a = rownames(cor_mat)[cor_alta[,1]],
    var_b = colnames(cor_mat)[cor_alta[,2]],
    r = cor_mat[cor_alta]
  ))
} else {
  cat("\nNenhum par com |r| >= 0.8 encontrado.\n")
}

# ---------------------------------------------------------
# 4) MODELO GLOBAL CHEIO (LM)
# ---------------------------------------------------------

mod_global <- lm(
  d13C ~ uso_do_solo +
    geologia +
    var4_z +
    var5_z +
    var6_z +
    var7_z +
    var8_z +
    var9_z +
    var10_z +
    var11_z +
    var12_z +
    var13_z,
  data = df
)

summary(mod_global)

# ---------------------------------------------------------
# 5) VIF DO MODELO GLOBAL
# ---------------------------------------------------------
car::vif(mod_global)

# ---------------------------------------------------------
# 6) SELEÇÃO DE MODELOS - GLOBAL
# ---------------------------------------------------------

tab_AICc <- dredge(mod_global, rank = "AICc")
best_AICc <- get.models(tab_AICc, subset = 1)[[1]]

tab_AIC <- dredge(mod_global, rank = "AIC")
best_AIC <- get.models(tab_AIC, subset = 1)[[1]]

tab_BIC <- dredge(mod_global, rank = "BIC")
best_BIC <- get.models(tab_BIC, subset = 1)[[1]]

cat("\n========================\n")
cat("MELHOR MODELO GLOBAL - AICc\n")
cat("========================\n")
print(formula(best_AICc))
print(AICc(best_AICc))

cat("\n========================\n")
cat("MELHOR MODELO GLOBAL - AIC\n")
cat("========================\n")
print(formula(best_AIC))
print(AIC(best_AIC))

cat("\n========================\n")
cat("MELHOR MODELO GLOBAL - BIC\n")
cat("========================\n")
print(formula(best_BIC))
print(BIC(best_BIC))

# ---------------------------------------------------------
# 7) MODELOS POR NÚCLEO
# ---------------------------------------------------------

lista_nucleos <- levels(df$nucleo)
resultados_nucleo <- list()

for (nuc in lista_nucleos) {
  
  df_sub <- df %>% dplyr::filter(nucleo == nuc)
  
  mod_sub <- lm(
    d13C ~ uso_do_solo +
      geologia +
      var4_z +
      var5_z +
      var6_z +
      var7_z +
      var8_z +
      var9_z +
      var10_z +
      var11_z +
      var12_z +
      var13_z,
    data = df_sub
  )
  
  tab_sub_AICc <- dredge(mod_sub, rank = "AICc")
  best_sub_AICc <- get.models(tab_sub_AICc, subset = 1)[[1]]
  
  resultados_nucleo[[nuc]] <- best_sub_AICc
  
  cat("\n========================\n")
  cat("MELHOR MODELO -", nuc, "\n")
  cat("========================\n")
  print(formula(best_sub_AICc))
  print(AICc(best_sub_AICc))
}

# ---------------------------------------------------------
# 8) MODELO MISTO (LMM)
# ---------------------------------------------------------

mod_misto <- lmer(
  d13C ~ uso_do_solo + geologia +
    var4_z + var5_z + var6_z + var7_z + var8_z +
    var9_z + var10_z + var11_z + var12_z + var13_z +
    (1 | nucleo),
  data = df,
  REML = FALSE,
  control = lmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 100000)
  )
)

summary(mod_misto)


# m.lim = c(1, 6) - É um argumento do MuMIn::dredge() que limita o número de variáveis em cada modelo.
dredge(mod_misto, m.lim = c(1, 6))
best_misto <- get.models(tab_misto, subset = 1)[[1]]
summary(best_misto)
isSingular(best_misto)

cat("\n========================\n")
cat("MELHOR MODELO MISTO - AICc\n")
cat("========================\n")
print(formula(best_misto))
print(AICc(best_misto))

# ---------------------------------------------------------
# 9) IMPORTÂNCIA DAS VARIÁVEIS
# ---------------------------------------------------------
cat("\n========================\n")
cat("IMPORTÂNCIA DAS VARIÁVEIS\n")
cat("========================\n")
print(sw(tab_AICc))

# ---------------------------------------------------------
# 10) MODELOS PLAUSÍVEIS
# ---------------------------------------------------------
cat("\n========================\n")
cat("MODELOS COM DELTA AICc < 2\n")
cat("========================\n")
print(subset(tab_AICc, delta < 2))

tab_delta <- subset(tab_AICc, delta < 2)

# ---------------------------------------------------------
# 11) COEFICIENTES
# ---------------------------------------------------------
coef_lm  <- broom::tidy(best_AICc)
coef_lmm <- broom.mixed::tidy(best_misto, effects = "fixed")

cat("\n========================\n")
cat("COEFICIENTES - MELHOR LM\n")
cat("========================\n")
print(coef_lm)

cat("\n========================\n")
cat("COEFICIENTES - MELHOR LMM\n")
cat("========================\n")
print(coef_lmm)

# ---------------------------------------------------------
# 12) R2
# ---------------------------------------------------------
cat("\n========================\n")
cat("R2 AJUSTADO - MELHOR LM\n")
cat("========================\n")
print(summary(best_AICc)$adj.r.squared)

cat("\n========================\n")
cat("R2 MARGINAL E CONDICIONAL - MELHOR LMM\n")
cat("========================\n")
print(r.squaredGLMM(best_misto))

# ---------------------------------------------------------
# 13) DIAGNÓSTICOS
# ---------------------------------------------------------
par(mfrow = c(2, 2))
plot(best_AICc)
par(mfrow = c(1, 1))

