library(ordinal)
library(tidyverse)
library(caret)

#### codigo de PREVISAO COM EFEITO ALEATORIO ##### 

## Utilitário: CDF conforme funcao de ligacao (link)
.link_cdf <- function(link) {
  switch(tolower(link),
         "logit"  = plogis,
         "probit" = pnorm,
         stop("Link não suportado."))
}

#### Previsão CLMM (com efeito aleatório) ####
predict_classe_clmm <- function(modelo_clmm, dados_novos, grupo = "Genotipo", link = c("logit","probit")) {
  link <- match.arg(link)
  Fcdf <- .link_cdf(link)
  
  # thresholds e categorias
  limiares <- as.numeric(modelo_clmm$Theta)
  n_cats   <- length(limiares) + 1
  betas    <- modelo_clmm$beta
  
  # Ajustar fatores
  if (!is.null(modelo_clmm$xlevels)) {
    for (v in names(modelo_clmm$xlevels)) {
      if (v %in% names(dados_novos)) {
        dados_novos[[v]] <- factor(dados_novos[[v]], levels = modelo_clmm$xlevels[[v]])
      }
    }
  }
  
  # Matriz de design
  X <- model.matrix(delete.response(terms(modelo_clmm)), data = dados_novos)
  common <- intersect(colnames(X), names(betas))
  X     <- X[, common, drop = FALSE]
  betas <- betas[common]
  
  # Efeito fixo
  eta_fixo <- as.vector(X %*% betas)
  
  # Acrescentar efeito aleatório
  if (!(grupo %in% names(dados_novos))) stop("Coluna do grupo de RE não encontrada em newdata.")
  re <- ranef(modelo_clmm)[[grupo]]
  b  <- re[as.character(dados_novos[[grupo]]), "(Intercept)"]
  b[is.na(b)] <- 0
  eta <- eta_fixo + b
  
  # Probabilidades e classe prevista
  yhat_num <- sapply(seq_along(eta), function(i) {
    probs <- sapply(seq_len(n_cats), function(j) {
      t_j   <- if (j <= length(limiares)) limiares[j] - eta[i] else Inf
      t_j_1 <- if (j == 1) -Inf else limiares[j - 1] - eta[i]
      Fcdf(t_j) - Fcdf(t_j_1)
    })
    which.max(probs)
  })
  
  rotulos <- levels(modelo_clmm$model[[1L]])
  dados_novos$nota_prevista <- factor(yhat_num, levels = seq_len(n_cats), labels = rotulos)
  dados_novos
}



### Codigo de avaliacao de modelo com todas as variaveis no banco de dados
avaliar_modelo_repetido <- function(dados, link_fun, n_folds = 5, n_repeticoes = 6) {
  
  # Cria data.frame para armazenar os resultados de TODAS as repetições
  resultados_totais <- data.frame(
    Repeticao = integer(),
    Fold = integer(),
    MSE = numeric(),
    Acuracia = numeric(),
    stringsAsFactors = FALSE
  )
  
  matrizes_conf_totais <- list()
  
  # LOOP EXTERNO para as REPETIÇÕES
  for (r in 1:n_repeticoes) {
    cat(paste0("Repetição ", r, "...\n"))
    
    # Gerar novos folds aleatórios a CADA REPETIÇÃO
    set.seed(r) # Usar uma seed diferente para cada repetição
    folds <- createFolds(dados$notas, k = n_folds, list = TRUE, returnTrain = FALSE)
    
    # LOOP INTERNO para os FOLDS 
    for (i in seq_along(folds)) {
      teste_idx <- folds[[i]]
      treino <- dados[-teste_idx, ]
      teste <- dados[teste_idx, ]
      
      # Ajuste do modelo CLMM
      modelo <- clmm(
        notas ~ bloco + ano + quant_relativa + (1|Genotipo),
        data = treino,
        link = link_fun
      )
      
      # Medidas BIC
      bic_model <- BIC(modelo)
      
      
      # Previsões (probabilidades por classe)
      pred_probs <- predict_classe_clmm(modelo, teste, link = link_fun)
      pred_class <- pred_probs$nota_prevista
      
      # MSE
      y_true_num <- as.numeric(teste$notas)
      y_pred_num <- as.numeric(pred_class)
      mse <- mean((y_true_num - y_pred_num)^2)
      
      # Acurácia
      acc <- mean(pred_class == as.character(teste$notas))
      
      # Matriz de confusão
      niv_resp <- levels(dados$notas)
      cm <- confusionMatrix(
        factor(pred_class, levels = niv_resp),
        factor(teste$notas, levels = niv_resp)
      )
      
      # Guardar resultados no data.frame total
      resultados_totais <- rbind(resultados_totais, data.frame(
        Repeticao = r,
        Fold = i,
        MSE = mse,
        Acuracia = acc,
        BIC = bic_model
      ))
      
      # Salvar matriz de confusão por fold
      matrizes_conf_totais[[paste0("Rep_", r, "_Fold_", i)]] <- cm$table
    }
  }
  
  # Resumo Final com todos os dados
  list(
    media_MSE = mean(resultados_totais$MSE),
    sd_MSE = sd(resultados_totais$MSE),
    media_ACC = mean(resultados_totais$Acuracia),
    sd_ACC = sd(resultados_totais$Acuracia),
    matrizes_conf = matrizes_conf_totais,
    resultados_por_repeticao = resultados_totais,
    media_BIC = mean(resultados_totais$BIC),
    sd_BIC = sd(resultados_totais$BIC)
  )
}


### Codigo de avaliacao de modelo sem uma das variaveis no banco de dados(sem quant_relativa)

avaliar_modelo_repetido2 <- function(dados, link_fun, n_folds = 5, n_repeticoes = 6) {
  
  # Cria um data.frame para armazenar os resultados de TODAS as repetições
  resultados_totais <- data.frame(
    Repeticao = integer(),
    Fold = integer(),
    MSE = numeric(),
    Acuracia = numeric(),
    stringsAsFactors = FALSE
  )
  
  matrizes_conf_totais <- list()
  
  # LOOP EXTERNO para as REPETIÇÕES 
  for (r in 1:n_repeticoes) {
    cat(paste0("Repetição ", r, "...\n"))
    
    # Gerar novos folds aleatórios a CADA REPETIÇÃO
    set.seed(r) # Usar uma seed diferente para cada repetição 
    folds <- createFolds(dados$notas, k = n_folds, list = TRUE, returnTrain = FALSE)
    
    # LOOP INTERNO para os FOLDS  
    for (i in seq_along(folds)) {
      teste_idx <- folds[[i]]
      treino <- dados[-teste_idx, ]
      teste <- dados[teste_idx, ]
      
      # Ajuste do modelo CLMM
      modelo <- clmm(
        notas ~ bloco + ano + (1|Genotipo),
        data = treino,
        link = link_fun
      )
      
      # BIC
      bic_model <- BIC(modelo)
      
      
      
      # Previsões (probabilidades por classe)
      pred_probs <- predict_classe_clmm(modelo, teste, link = link_fun)
      pred_class <- pred_probs$nota_prevista
      
      # MSE
      y_true_num <- as.numeric(teste$notas)
      y_pred_num <- as.numeric(pred_class)
      mse <- mean((y_true_num - y_pred_num)^2)
      
      # Acurácia
      acc <- mean(pred_class == as.character(teste$notas))
      
      # Matriz de confusão
      niv_resp <- levels(dados$notas)
      cm <- confusionMatrix(
        factor(pred_class, levels = niv_resp),
        factor(teste$notas, levels = niv_resp)
      )
      
      # Guardar resultados no data.frame total
      resultados_totais <- rbind(resultados_totais, data.frame(
        Repeticao = r,
        Fold = i,
        MSE = mse,
        Acuracia = acc,
        BIC = bic_model
      ))
      
      # Salvar matriz de confusão por fold 
      matrizes_conf_totais[[paste0("Rep_", r, "_Fold_", i)]] <- cm$table
    }
  }
  
  # Resumo Final com todos os dados 
  list(
    media_MSE = mean(resultados_totais$MSE),
    sd_MSE = sd(resultados_totais$MSE),
    media_ACC = mean(resultados_totais$Acuracia),
    sd_ACC = sd(resultados_totais$Acuracia),
    matrizes_conf = matrizes_conf_totais,
    resultados_por_repeticao = resultados_totais,
    media_BIC = mean(resultados_totais$BIC),
    sd_BIC = sd(resultados_totais$BIC)
  )
}