# Required packages
library(deSolve)
library(data.table)
library(tidyverse)



############## Rate functions ############################

# Función beta_t
beta_t <- function(t_years, N, args) {
  return(args$beta0 * N * (1 + args$sigma * cos(2 * pi * (t_years - 0.5))))
}

# Función gamma_t
gamma_t <- function(t_years, args) {
  return(args$gamma0)
}

# Función matQ_t
matQ_t <- function(t, N, args) {
  # Note: t in years
  matQ <- matrix(0, nrow = N + 1, ncol = N + 1)
  
  beta_t_value  <- beta_t(t, N, args)
  gamma_t_value <- gamma_t(t, args)
  
  for (i in 2:N) {
    matQ[i, i - 1] <- (i - 1) * gamma_t_value
    matQ[i, i + 1] <- beta_t_value * (i - 1) * (N - (i - 1)) / N
    matQ[i, i] <- -(matQ[i, i - 1] + matQ[i, i + 1])
  }
  
  matQ[N + 1, N] <- N * gamma_t_value
  matQ[N + 1, N + 1] <- -matQ[N + 1, N]
  
  return(matQ)
}

# Función matQ_t_vec (vectorized)
matQ_t_vec <- function(t, N, args) {
  # Note: t in years
  matQ <- matrix(0, nrow = N + 1, ncol = N + 1)
  
  beta_t_value  <- beta_t(t, N, args)
  gamma_t_value <- gamma_t(t, args)
  
  idx <- 1:(N - 1)                  # index: number of infected people
  idx_matrix <- idx + 1         # index in R (in R, indices starts with 1, not with 0)
  
  # Subdiagonal
  matQ[cbind(idx_matrix, idx_matrix - 1)] <- idx * gamma_t_value
  
  # Superdiagonal
  matQ[cbind(idx_matrix, idx_matrix + 1)] <- beta_t_value * idx * (N - idx) / N
  
  # Diagonal
  matQ[cbind(idx_matrix, idx_matrix)] <- -(
    matQ[cbind(idx_matrix, idx_matrix - 1)] +
      matQ[cbind(idx_matrix, idx_matrix + 1)]
  )
  
  # last row (i = N)
  matQ[N + 1, N] <- N * gamma_t_value
  matQ[N + 1, N + 1] <- -matQ[N + 1, N]
  
  return(matQ)
}

# Función matQ_t_element_ij
matQ_t_element_ij <- function(iR, jR, t, N, args) {
  i <- iR - 1
  j <- jR - 1
  
  beta_value  <- beta_t(t, N, args)
  gamma_value <- gamma_t(t, args)
  
  if (i == j) {
    if (i == 0) {
      return(0)
    } else if (i == N) {
      return(-N * gamma_value)
    } else {
      return(-(i * gamma_value + beta_value * i * (N - i) / N))
    }
    
  } else if (j == i - 1) {
    return(i * gamma_value)
    
  } else if (j == i + 1) {
    return(beta_value * i * (N - i) / N)
    
  } else {
    return(0)
  }
}

################# System of equations #################

dalpha_dt_SIR <- function(t, alpha, parms) {
  
  N <- parms$N
  args = parms$args
  N_I <- parms$Infectados_iniciales
  N_S <- parms$Susceptibles_iniciales
  
  alpha <- matrix(alpha, nrow = N+1, ncol = N+1)
  
  dalpha <- matrix(numeric((N+1)*(N+1)), nrow = N+1, ncol = N+1)
  
  beta_val  <- beta_t(t, N, args)
  gamma_val <- gamma_t(t, args)
  
  for (susceptibles in 0:N) {
    idx_s <- susceptibles + 1  # R index start from 1
    for (infectados in 0:(N_I + N_S - susceptibles)){
      idx_i = infectados + 1 # R indexa desde 1
      
      # diagonal term alpha_{i,s}
      dalpha[idx_i, idx_s] <- dalpha[idx_i, idx_s] - (
        beta_val * infectados * susceptibles / N + 
           gamma_val * infectados) * alpha[idx_i, idx_s]
      
      # term  alpha_{i-1,s+1}
      dalpha[idx_i, idx_s] <- dalpha[idx_i, idx_s] + ifelse(
        (infectados > 0) && (susceptibles  < N_S),
        (beta_val * (infectados - 1) * (susceptibles +1) / N) * alpha[idx_i-1, idx_s+1],
        0)   
      
      # term  alpha_{i+1,s}
      dalpha[idx_i, idx_s] <- dalpha[idx_i, idx_s] + ifelse(
        (infectados + susceptibles) < (N_I +N_S),
        (gamma_val * (infectados + 1)) * alpha[idx_i+1, idx_s],
        0)
    }
  }
    
  list(as.vector(dalpha))
}


dalpha_dt_SIR_vector <- function(t, alpha, parms) {
  N <- parms$N
  args <- parms$args
  
  idx_map <- parms$idx_map
  mapeo_inverso <- parms$mapeo_inverso
  
  # alpha is a vector of length (N+1)*(N+2)/2
  # Reconstruct it as an upper triangular matrix
  dalpha <- numeric(length(alpha))
  
  beta_val <- beta_t(t, N, args)
  gamma_val <- gamma_t(t, args)
  
  # Loop over all indices
  for (idx in 1:length(alpha)){
    # obtain (i, s) from current index (0-based)
    i <- mapeo_inverso[idx, 1]
    s <- mapeo_inverso[idx, 2]
    
    # Infection rate
    lambda <- if (i > 0 && s > 0) beta_val * i * s / N else 0
    
    # recovery rate
    mu <- gamma_val * i
    
    # out rate from current state
    dalpha[idx] <- dalpha[idx] - (lambda + mu) * alpha[idx]
    
    # INPUT: from the state with one less infected and one more susceptible (infection event)
	# Source state: (i-1, s+1) -> must be valid: i>0 and s+1 <= N-(i-1)
    if (i > 0 && (i-1) + (s+1) <= N) {
      idx_from <- idx_map[i, s+2]  # i-1 in 0-based -> i in 1-based;  s+1 in 0-based -> s+2 in 1-based
      if (!is.na(idx_from)) {
        lambda_prev <- beta_val * (i-1) * (s+1) / N
        dalpha[idx] <- dalpha[idx] + lambda_prev * alpha[idx_from]
      }
    }
    
    # INPUT: from the state with one additional infected individual (recovery event)
    # Source state: (i+1, s) -> must be valid: (i+1) + s <= N
    if ((i+1) + s <= N) {
      idx_from <- idx_map[i+2, s+1]  # i+1 in 0-based -> i+2 in 1-based; s in 0-based -> s+1 in 1-based
      if (!is.na(idx_from)) {
        mu_next <- gamma_val * (i+1)
        dalpha[idx] <- dalpha[idx] + mu_next * alpha[idx_from]
      }
    }
    
  }
  
  list(dalpha)
}

indices_SIR <- function(N) {
  # Total number of states: sum of (N - s + 1) for s = 0..N
  total_estados <- sum((N:0) + 1)  # o sum(1:(N+1))
  
  # Index matrix (using 1-based indexing for i and s)
  indices <- matrix(NA_integer_, nrow = N+1, ncol = N+1)
  
  # DataFrame with all valid states
  estados <- data.frame(
    i = integer(),
    s = integer(),
    idx = integer()
  )
  
  idx_actual <- 1
  for (s in 0:N) {
    for (i in 0:(N-s)) {
      # store in the matrix (using 1-based indexing)
      indices[i+1, s+1] <- idx_actual
      
      # store in the dataframe
      estados <- rbind(estados, data.frame(
        i = i,
        s = s,
        idx = idx_actual
      ))
      
      idx_actual <- idx_actual + 1
    }
  }
  
  # Create inverse mapping: from index to (i,s)
  mapeo_inverso <- matrix(NA_integer_, nrow = total_estados, ncol = 2)
  colnames(mapeo_inverso) <- c("i", "s")
  for (k in 1:nrow(estados)) {
    mapeo_inverso[estados$idx[k], ] <- c(estados$i[k], estados$s[k])
  }
  
  return(list(
    indices = indices,
    mapeo_inverso = mapeo_inverso,
    estados = estados,
    total_estados = total_estados
  ))
}


#####################################################




N <- 20

mapas <- indices_SIR(N)

T_days <- 365  # days
T_years <- T_days / 365  # years

i_gamma0_day <- 7  # days
i_gamma0 <- i_gamma0_day / 365  # years

gamma0 <- 1 / i_gamma0  # 1/years

resultados_tbl <- tibble(
  t = double(),
  R0 = double(),
  beta0 = double(),
  gamma0 = double(),
  sigma = double(),
  I = integer(),
  S = integer(),
  sol_P = double()
)

Infectados_iniciales = 1
Susceptibles_iniciales = N - 1

for (R0 in c(0.75, 1.0, 1.5, 2.5, 4.5)) {  # c(0.75, 1.0, 1.5, 2.5, 4.5)
  
  beta0 <- R0 * gamma0 / N  # 1/days
  
  for (sigma in c(0, 0.02, 0.2, 0.5)) { 
    args <- list(
      i_gamma0 = i_gamma0,
      gamma0   = 1 / i_gamma0,
      beta0    = beta0,
      sigma    = sigma,
      T_years  = T_years
    )
    print(sigma)
    
    
    alpha0 <- numeric(mapas$total_estados)
    idx_inicial <- mapas$indices[Infectados_iniciales + 1, Susceptibles_iniciales + 1]
    alpha0[idx_inicial] <- 1
    
    
    
    t_span <- c(0, T_years)
    t_eval <- seq(t_span[1], t_span[2], length.out = 2^12 + 1)
    
    parms = list(N = N, args = args, 
                 idx_map = mapas$indices,
                 mapeo_inverso = mapas$mapeo_inverso)

    
    
    sol <- ode(
      y = as.vector(alpha0),
      times = t_eval,
      func = dalpha_dt_SIR_vector,
      parms = parms,
      method = "lsoda",
      rtol = 1e-6,
      atol = 1e-9
    )
    
    sol_P = sol[nrow(sol), -1]
    
    
    # final: t=T
    resultados_tbl <- resultados_tbl %>%
      add_row(
        t = sol[nrow(sol), 1],
        R0 = R0,
        beta0 = beta0,
        gamma0 = gamma0,
        sigma = sigma,
        I = (mapas$mapeo_inverso)[, "i"],
        S = (mapas$mapeo_inverso)[, "s"],
        sol_P = sol[nrow(sol), -1]
      )
    
  }
  
}

write_csv2(resultados_tbl, "soliciones_sir_exacto_lsoda.csv")





