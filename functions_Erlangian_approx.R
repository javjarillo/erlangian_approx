library(Matrix)    
library(tidyverse)
library(tibble)

library(pracma)    # To use integrate.quad and other numerical functions
library(statmod) # to use gaussLegendre
library(expm)  


############# Hellinger distance function ##################

# Function dist_Hellinger
dist_Hellinger <- function(vecA, vecB) {
  (1/sqrt(2)) * sqrt(sum((sqrt(vecA) - sqrt(vecB))^2))
}

################ Time-dependent beta and gamma rates #####################

# Function beta_t
beta_t <- function(t_years, N, args) {
  args$beta0 * N * (1 + args$sigma * cos(2 * pi * (t_years - 0.5)))
}

# Function gamma_t
gamma_t <- function(t_years, args) {
  args$gamma0
}

############################ Matrix Qbar_{L,l} ##########################
###### Computation of matrix Qbar_{L,l}, only valid for constant recovery rates gamma
###### and time-dependent beta rates with the form beta0*N*(1 + sigma*cos(2π(t-0.5)))
######################################################################

# Analytical intergral of beta_t
integral_beta_t <- function(lower, upper, args, N) {
  # ∫ beta0*N*(1 + sigma*cos(2π(t-0.5))) dt
  # = beta0*N*[t + sigma/(2π)*sin(2π(t-0.5))] evaluated in lower and upper
  
  term1 <- upper - lower
  term2 <- (args$sigma/(2*pi)) * (sin(2*pi*(upper-0.5)) - sin(2*pi*(lower-0.5)))
  
  return(args$beta0 * N * (term1 + term2))
}

# Analytical integral of gamma_t
integral_gamma_t <- function(lower, upper, args, N) {
  # ∫ gamma0*dt = gamma0*t
  
  return(args$gamma0 * (upper - lower))
}

# Q-matrix (with analytical integral of beta_t and gamma_t)
matQbar_L_l_analytical_SIS <- function(N, L, l, args) {
  out <- matrix(0, nrow = N + 1, ncol = N + 1)
  
  lower <- (l - 1) * args$T_years / L
  upper <- l * args$T_years / L
  factor <- L / args$T_years
  
  # Integral of beta
  int_beta <- integral_beta_t(lower, upper, args, N)
  gamma_val <- args$gamma0
  
  # For all i
  for (i in 1:(N-1)) {
    i_R <- i + 1
    
    # Subdiagonal: ∫ i*gamma dt = i*gamma*(upper-lower)
    out[i_R, i_R - 1] <- factor * (i * gamma_val * (upper - lower))
    
    # Superdiagonal: ∫ beta*i*(N-i)/N dt = (i*(N-i)/N) * ∫ beta dt
    out[i_R, i_R + 1] <- factor * (i * (N - i) / N) * int_beta
    
    # Diagonal
    out[i_R, i_R] <- -(out[i_R, i_R - 1] + out[i_R,  i_R + 1])
  }
  
  # Last row
  out[N + 1, N] <- factor * (N * gamma_val * (upper - lower))
  out[N + 1, N + 1] <- -out[N + 1, N]
  
  return(out)
}


matQbar_L_l_analytical_SIR <- function(N, L, l, N_I, N_S, args) {
  # out <- matrix(0, nrow = (N+1)*(N + 1), ncol = (N+1)*(N + 1))
  
  
  lower <- (l - 1) * args$T_years / L
  upper <- l * args$T_years / L
  
  factor <- L / args$T_years
  
  # integral of betta in the interval
  int_beta <- integral_beta_t(lower, upper, args, N)
  gamma_val <- args$gamma0
  
  gamma_val_factor_upper_minus_lower <- gamma_val * factor * (upper - lower)
  int_beta_per_N_factor <- (int_beta / N) * factor
  
  
  
  listQ_x_xm1 = list() #Q_{i, i-1}
  listQ_x_xp1 = list() # Q_{i, i+1}
  listQ_x_x = list() # Q_{i, i}
  
  
  # Elements Q_{i,i}
  ########################
  
  # Q_{0,0}
  listQ_x_x[[0+1]] <- Matrix(0, nrow = N, ncol= N)
  
  #Q_{i,i} for i= 1, 2, ..., N
  for (i_x in 1:N){
    listQ_x_x[[i_x+1]] <- Diagonal( x = -1 * (gamma_val_factor_upper_minus_lower * i_x + int_beta_per_N_factor * i_x * (0:(N - i_x))))
  }
  
  # Elements Q_{i, i+1}
  ######################
  
  # Q_{0, 1}
  listQ_x_xp1[[0+1]] <- Matrix(0, nrow = N, ncol= N) 
  
  #Q_{i, i+1}, for i = 1,2,..., N-1
  for (i_x in 1:(N-1)){
    listQ_x_xp1[[ i_x + 1 ]] <- bandSparse(
      n = N - i_x + 1, # nrow
      m = N-i_x, # ncol
      k = -1,
      diagonals = list(int_beta_per_N_factor * i_x * seq_len(N - i_x))
    )
  }
  
  # Elements Q_{i, i-1}
  ######################
  
  # Q_{1,0}
  listQ_x_xm1[[1]] <- gamma_val_factor_upper_minus_lower * Diagonal(N)
  
  # Q_{i, i+1} for i = 2, 3, ..., N
  for (i_x in 2:(N)){
    listQ_x_xm1[[ i_x ]] <- gamma_val_factor_upper_minus_lower * i_x * cbind(Diagonal(N - i_x + 1), Matrix(0, nrow = N - i_x + 1, ncol = 1, sparse = TRUE))
  }
  
  
  # Full Q matrix
  #####################
  
  row_sizes = c(N, N:1)
  col_sizes = c(N, N:1)
  
  elements_fila = list()
  # row i=0: Q_{0,0}, Q_{0,1}
  elements_fila[[1]] <- cbind(listQ_x_x[[1]], 
                              listQ_x_xp1[[1]],  
                              Matrix(0, nrow = row_sizes[1], ncol = sum(col_sizes[3:(N+1)]), sparse = TRUE))
  
  # row  i=1
  elements_fila[[2]] <- cbind(
    listQ_x_xm1[[1]], listQ_x_x[[2]], listQ_x_xp1[[2]], 
    Matrix(0, nrow = row_sizes[2], ncol = sum(col_sizes[4:(N+1)]), sparse = TRUE))
  
  # rows from i=2 to i=(N-2)
  for (i_x in 2:(N-2)){
    elements_fila[[i_x + 1]] <- cbind(
      Matrix(0, nrow = row_sizes[i_x + 1], ncol = sum(col_sizes[1:(i_x - 1)]), sparse = TRUE), 
      listQ_x_xm1[[i_x]], listQ_x_x[[i_x + 1]], listQ_x_xp1[[i_x + 1]],
      Matrix(0, nrow = row_sizes[i_x + 1], ncol = sum(col_sizes[(3+i_x):(N+1)]), sparse = TRUE)
    )
  }
  
  # row i = N-1
  elements_fila[[N]] <- cbind(
    Matrix(0, nrow = row_sizes[N], ncol = sum(col_sizes[1:(N - 2)]), sparse = TRUE), 
    listQ_x_xm1[[N-1]], listQ_x_x[[N]], listQ_x_xp1[[N]]
  )
  # row i= N
  elements_fila[[N+1]] <- cbind(
    Matrix(0, nrow = row_sizes[N+1], ncol = sum(col_sizes[1:(N - 1)]), sparse = TRUE),
    listQ_x_xm1[[N]], listQ_x_x[[N+1]])
  
  
  Q_full <- do.call(rbind, elements_fila)
  return(Q_full)
}



############# Functions to compute M_T ##########################

g_within_M_T <- function(x, N, args){
  return(x * args$gamma0 + x * (N-x) * args$beta0 * (1+args$sigma))    
}

M_T_SIS <- function(N, args){
  R0 = N * args$beta0 / args$gamma0
  if (R0 <= 1/(1+args$sigma)){
    MT <- 2 * N * args$gamma0
  } else {
    xv <- (args$gamma0 + args$beta0 * (1 + args$sigma)) / (
      2 * args$beta0 * (1 + args$sigma)
    )
    MT <- 2 * max(c(g_within_M_T(floor(xv), N, args), 
                    g_within_M_T(floor(xv) + 1, N, args)))
  }
  return(MT)
}


M_T_SIR <- function(N, args){
  return(M_T_SIS(N, args))
}



############## Functions to compute E_{L,T} ########################

estimator_E_LT <- function(N, L, args) {
  
  l_array <-  1:L
  
  term1 <- (
    cos(2 * pi * (l_array * args$T_years / L - 0.5)) 
    - L/(2 * pi * args$T_years) * (
      sin(2 * pi * (l_array *  args$T_years / L - 0.5)) - sin(2 * pi * ((l_array-1) *  args$T_years / L - 0.5))
    )
  )
  
  return(
    max(
      args$beta0 * (N^2) * args$sigma / 2 * abs(term1)
    )
  )
}


############### SIR-index ################################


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


