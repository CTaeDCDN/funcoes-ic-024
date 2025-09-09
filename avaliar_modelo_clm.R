library(ordinal)
library(tidyverse)
library(caret)

#### codigo de PREVISAO SEM EFEITO ALEATORIO ##### 

## Utilitário: CDF conforme link
.link_cdf <- function(link) {
  switch(tolower(link),
         "logit"  = plogis,
         "probit" = pnorm,
         stop("Link não suportado."))
}

#### Previsão CLM (sem efeito aleatório) ####
predict_classe_clm <- function(modelo_clm, dados_novos, link = c("logit","probit")) {
  link <- match.arg(link)
  Fcdf <- .link_cdf(link)
  
  # thresholds e categorias
  limiares <- as.numeric(modelo_clm$Theta)
  n_cats   <- length(limiares) + 1
  betas    <- modelo_clm$beta
  
  # Ajustar fatores para os níveis do modelo
  if (!is.null(modelo_clm$xlevels)) {
    for (v in names(modelo_clm$xlevels)) {
      if (v %in% names(dados_novos)) {
        dados_novos[[v]] <- factor(dados_novos[[v]], levels = modelo_clm$xlevels[[v]])
      }
    }
  }
  
  # Matriz de design
  X <- model.matrix(delete.response(terms(modelo_clm)), data = dados_novos)
  common <- intersect(colnames(X), names(betas))
  X     <- X[, common, drop = FALSE]
  betas <- betas[common]
  
  # Preditor linear
  eta <- as.vector(X %*% betas)
  
  # Probabilidades e classe prevista
  yhat_num <- sapply(seq_along(eta), function(i) {
    probs <- sapply(seq_len(n_cats), function(j) {
      t_j   <- if (j <= length(limiares)) limiares[j] - eta[i] else Inf
      t_j_1 <- if (j == 1) -Inf else limiares[j - 1] - eta[i]
      Fcdf(t_j) - Fcdf(t_j_1)
    })
    which.max(probs)
  })
  
  rotulos <- levels(modelo_clm$model[[1L]])
  dados_novos$nota_prevista <- factor(yhat_num, levels = seq_len(n_cats), labels = rotulos)
  dados_novos
}

### Codigo de avaliacao de modelo com todas variaveis no banco de dados(sem efeito aleatorio)

#### Função de avaliação repetida 
avaliar_modelo_repetido3 <- function(dados, link_fun, n_folds = 5, n_repeticoes = 6) {
  
  resultados_totais <- data.frame(
    Repeticao = integer(),
    Fold = integer(),
    MSE = numeric(),
    Acuracia = numeric(),
    stringsAsFactors = FALSE
  )
  
  matrizes_conf_totais <- list()
  
  # Converte para fator
  dados$notas <- factor(dados$notas, levels = levels(dados$notas), ordered = FALSE)
  
  # Níveis da variável resposta que devem ser usados para a matriz de confusão
  niv_resp_final <- levels(dados$notas)
  
  for (r in 1:n_repeticoes) {
    cat(paste0("Repetição ", r, "...\n"))
    
    set.seed(r)
    folds <- createFolds(dados$notas, k = n_folds, list = TRUE, returnTrain = FALSE)
    
    for (i in seq_along(folds)) {
      teste_idx <- folds[[i]]
      treino <- dados[-teste_idx, ]
      teste <- dados[teste_idx, ]
      
      # Ajuste do modelo CLM (sem efeito aleatório)
      modelo <- clm(
        notas ~ bloco + ano + quant_relativa,
        data = treino,
        link = link_fun
      )
      
      # BIC
      bic_model <- BIC(modelo)
      
      # Previsão
      pred_df <- predict_classe_clm(modelo, teste, link = link_fun)
      pred_class <- pred_df$nota_prevista
      
      # MSE
      y_true_num <- as.numeric(as.character(teste$notas))
      y_pred_num <- as.numeric(as.character(pred_class))
      mse <- mean((y_true_num - y_pred_num)^2)
      
      # Acurácia
      acc <- mean(pred_class == teste$notas)
      
      # Matriz de confusão
      # Coloca os níveis dos fatores para a matriz de confusão
      cm <- confusionMatrix(
        factor(pred_class, levels = niv_resp_final),
        factor(teste$notas, levels = niv_resp_final)
      )
      
      # Guardar resultados
      resultados_totais <- rbind(resultados_totais, data.frame(
        Repeticao = r,
        Fold = i,
        MSE = mse,
        Acuracia = acc,
        BIC = bic_model
      ))
      
      matrizes_conf_totais[[paste0("Rep_", r, "_Fold_", i)]] <- cm$table
    }
  }
  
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