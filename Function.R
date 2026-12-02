# Fonction récursive pour PETTITT
pettitt_test <- function(data, index_offset, alpha, min_seg) {
  result <- list()
  
  # Vérifier que le segment est assez long
  if (length(data) < min_seg) {
    result$change_points <- NULL
    return(result)
  }
  
  # Appliquer le test de Pettitt
  test <- pettitt.test(data)
  
  # Si le test est significatif, un point de rupture est détecté
  if (test$p.value < alpha) {
    cp <- test$estimate
    cp_global <- cp + index_offset
    
    # Appliquer récursivement la fonction aux segments gauche et droit
    left <- pettitt_test(data[1:cp], index_offset = index_offset, alpha = alpha, min_seg = min_seg)
    right <- pettitt_test(data[(cp + 1):length(data)], index_offset = cp_global, alpha = alpha, min_seg = min_seg)
    
    # Combiner les points de rupture trouvés
    result$change_points <- c(left$change_points, cp_global, right$change_points)
  } else {
    result$change_points <- NULL
  }
  
  return(result)
}

# Fonction récursive pour BUISHANDS U test
buishand_U_test <- function(data, index_offset, alpha, min_seg) {
  result <- list()
  
  # Vérifier que le segment est assez long
  n <- length(data)
  if (n < min_seg) {
    result$change_points <- NULL
    return(result)
  }
  
  # Appliquer le test de Buishand
  test <- bu.test(data)
  
  # Si le test est significatif, un point de rupture est détecté
  if (test$p.value < alpha) {
    cp <- test$estimate
    cp_global <- cp + index_offset - 1  # Ajuster pour l'indice global
    
    # Éviter de détecter des points de rupture aux extrémités
    if (cp <= min_seg || (n - cp) < min_seg) {
      result$change_points <- NULL
      return(result)
    }
    
    # Appliquer récursivement la fonction aux segments gauche et droit
    left <- buishand_U_test(data[1:cp], index_offset = index_offset, alpha = alpha, min_seg = min_seg)
    right <- buishand_U_test(data[(cp + 1):n], index_offset = cp_global + 1, alpha = alpha, min_seg = min_seg)
    
    # Combiner les points de rupture trouvés
    result$change_points <- c(left$change_points, cp_global, right$change_points)
  } else {
    result$change_points <- NULL
  }
  
  return(result)
}

# Fonction récursive pour Buishands Range test
buishand_range_test <- function(data, index_offset = 1, alpha = 0.05, min_seg = 10) {
  result <- list()
  
  # Vérifier que le segment est assez long
  n <- length(data)
  if (n < min_seg) {
    result$change_points <- NULL
    return(result)
  }
  
  # Appliquer le test de Buishand avec 'br.test'
  test <- br.test(data)
  
  # Si le test est significatif, un point de rupture est détecté
  if (test$p.value < alpha) {
    cp <- test$estimate
    cp_global <- cp + index_offset - 1  # Ajuster pour l'indice global
    
    # Éviter de détecter des points de rupture aux extrémités
    if (cp <= min_seg || (n - cp) < min_seg) {
      result$change_points <- NULL
      return(result)
    }
    
    # Appliquer récursivement la fonction aux segments gauche et droit
    left <- buishand_range_test(data[1:cp], index_offset = index_offset, alpha = alpha, min_seg = min_seg)
    right <- buishand_range_test(data[(cp + 1):n], index_offset = cp_global + 1, alpha = alpha, min_seg = min_seg)
    
    # Combiner les points de rupture trouvés
    result$change_points <- c(left$change_points, cp_global, right$change_points)
  } else {
    result$change_points <- NULL
  }
  
  return(result)
}

# Fonction récursive pour SNHT
compute_snht <- function(data) {
  n <- length(data)
  mean_total <- mean(data)
  sigma2 <- var(data)
  T_values <- numeric(n)
  
  for (k in 2:(n - 2)) {
    n1 <- k
    n2 <- n - k
    mean1 <- mean(data[1:k])
    mean2 <- mean(data[(k + 1):n])
    T_values[k] <- n1 * (mean1 - mean_total)^2 / sigma2 + n2 * (mean2 - mean_total)^2 / sigma2
  }
  
  return(T_values)
}
snht_test <- function(data, index_offset, alpha, min_seg) {
  result <- list()
  
  # Vérifier que le segment est assez long
  n <- length(data)
  if (n < (2 * min_seg)) {  # Besoin d'au moins 2*min_seg pour diviser le segment
    result$change_points <- NULL
    return(result)
  }
  
  # Calculer les statistiques SNHT
  T_values <- compute_snht(data)
  
  # Trouver la position du maximum de la statistique de test
  T_max <- max(T_values, na.rm = TRUE)
  cp <- which.max(T_values)
  
  # Calculer la valeur critique pour le niveau de signification
  # La distribution de T sous H0 est approximativement une distribution du chi-deux à 1 degré de liberté
  critical_value <- qchisq(1 - alpha, df = 1)
  
  # Vérifier si la statistique dépasse la valeur critique
  if (T_max > critical_value) {
    cp_global <- cp + index_offset - 1  # Ajuster pour l'indice global
    
    # Éviter de détecter des points de rupture aux extrémités
    if (cp <= min_seg || (n - cp) < min_seg) {
      result$change_points <- NULL
      return(result)
    }
    
    # Appliquer récursivement la fonction aux segments gauche et droit
    left <- snht_test(data[1:cp], index_offset = index_offset, alpha = alpha, min_seg = min_seg)
    right <- snht_test(data[(cp + 1):n], index_offset = cp_global + 1, alpha = alpha, min_seg = min_seg)
    
    # Combiner les points de rupture trouvés
    result$change_points <- c(left$change_points, cp_global, right$change_points)
  } else {
    result$change_points <- NULL
  }
  
  return(result)
}



