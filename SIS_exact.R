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
  
  # Last row (i = N)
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

dalpha_dt <- function(t, alpha, parms) {
  
  N <- parms$N
  args = parms$args
  
  dalpha <- numeric(length(alpha))
  
  beta_val  <- beta_t(t, N, args)
  gamma_val <- gamma_t(t, args)
  
  for (m in 0:N) {
    idx <- m + 1  # R index start from 1
    
    # subdiagonal alpha_{m-1} term
    if (m > 0) {
      dalpha[idx] <- dalpha[idx] +
        beta_val * (m - 1) * (N - m + 1) / N * alpha[idx - 1]
    }
    
    # diagonal alpha_m term
    dalpha[idx] <- dalpha[idx] -
      (beta_val * m * (N - m) / N + gamma_val * m) * alpha[idx]
    
    # superdiagona alpha_{m+1} term
    if (m < N) {
      dalpha[idx] <- dalpha[idx] +
        gamma_val * (m + 1) * alpha[idx + 1]
    }
  }
  
  list(dalpha)
}




N <- 100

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
  sol_P = double()
)

for (R0 in c(0.75, 1.0, 1.5, 2.5, 4.5)) {  # c(0.75, 1.0, 1.5, 2.5, 4.5)
  
  beta0 <- R0 * gamma0 / N  # 1/days
  
  for (sigma in c(0, 0.02, 0.2, 0.5)) { 
    args <- list(
      i_gamma0 = i_gamma0,
      gamma0   = 1 / i_gamma0,
      beta0    = beta0,
      sigma    = sigma,
      T_years        = T_years
    )
    print(sigma)
    
    
    alpha0 <- numeric(N + 1)
    alpha0[2] <- 1.0   # alpha_1(0) = 1
    
    t_span <- c(0, T_years)
    t_eval <- seq(t_span[1], t_span[2], length.out = 2^12 + 1)
    
    parms = list(N = N, args = args)
    
    sol <- ode(
      y = alpha0,
      times = t_eval,
      func = dalpha_dt,
      parms = parms,
      method = "lsoda",
      rtol = 1e-6,
      atol = 1e-9
    )
    

    
    # # initial: t=0
    # resultados_tbl <- resultados_tbl %>%
    #   add_row(
    #     t = sol[1, 1],
    #     R0 = R0,
    #     beta0 = beta0,
    #     gamma0 = gamma0,
    #     sigma = sigma,
    #     I = 0:N,
    #     sol_P = sol[1, -1]
    #   )
    # 
    # # T/4
    # resultados_tbl <- resultados_tbl %>%
    #   add_row(
    #     t = sol[nrow(sol)/4 + 1, 1],
    #     R0 = R0,
    #     beta0 = beta0,
    #     gamma0 = gamma0,
    #     sigma = sigma,
    #     I = 0:N,
    #     sol_P = sol[nrow(sol)/4 + 1, -1]
    #   )
    # 
    # 
    # # T/2
    # resultados_tbl <- resultados_tbl %>%
    #   add_row(
    #     t = sol[nrow(sol)/2 + 1, 1],
    #     R0 = R0,
    #     beta0 = beta0,
    #     gamma0 = gamma0,
    #     sigma = sigma,
    #     I = 0:N,
    #     sol_P = sol[nrow(sol)/2 + 1, -1]
    #   )
    # 
    # # 3T/4
    # resultados_tbl <- resultados_tbl %>%
    #   add_row(
    #     t = sol[3*nrow(sol)/4 + 1, 1],
    #     R0 = R0,
    #     beta0 = beta0,
    #     gamma0 = gamma0,
    #     sigma = sigma,
    #     I = 0:N,
    #     sol_P = sol[3*nrow(sol)/4 + 1, -1]
    #   )
    
    
    # final: t=T
    resultados_tbl <- resultados_tbl %>%
      add_row(
        t = sol[nrow(sol), 1],
        R0 = R0,
        beta0 = beta0,
        gamma0 = gamma0,
        sigma = sigma,
        I = 0:N,
        sol_P = sol[nrow(sol), -1]
      )
    
  }
  
}

write_csv2(resultados_tbl, "soliciones_sis_exacto.csv")