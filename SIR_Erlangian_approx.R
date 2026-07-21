library(Matrix)    
library(tidyverse)
library(tibble)

library(pracma)    # To use integrate.quad and other numerical functions
library(statmod) # to use gaussLegendre
library(expm)  

# Libraries for the plots
library(patchwork)
library(latex2exp)
library(ggtext)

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

matQbar_L_l_analytical <- function(N, L, l, N_I, N_S, args) {
  out <- matrix(0, nrow = (N+1)*(N + 1), ncol = (N+1)*(N + 1))
  
  
  lower <- (l - 1) * args$T_years / L
  upper <- l * args$T_years / L
  
  factor <- L / args$T_years
  
  # Integral de beta en el intervalo
  int_beta <- integral_beta_t(lower, upper, args, N)
  gamma_val <- args$gamma0
  
  gamma_val_factor_upper_minus_lower <- gamma_val * factor * (upper - lower)
  int_beta_per_N <- int_beta / N
  
  
  listQ_x_xm1 = list() #Q_{i, i-1}
  listQ_x_xp1 = list() # Q_{i, i+1}
  listQ_x_x = list() # Q_{i, i}
  
  
  # Elements Q_{i,i}
  ########################
  
  # Q_{0,0}
  listQ_x_x[[0+1]] <- Matrix(0, nrow = N, ncol= N)
  
  #Q_{i,i} para i= 1, 2, ..., N
  for (i_x in 1:N){
    listQ_x_x[[i_x+1]] <- Diagonal( x = -1 * (gamma_val_factor_upper_minus_lower * i_x + int_beta_per_N * i_x * (0:(N - i_x))))
  }
  
  # Elementos Q_{i, i+1}
  ######################
  
  # Q_{0, 1}
  listQ_x_xp1[[0+1]] <- Matrix(0, nrow = N, ncol= N) 
  
  #Q_{i, i+1}, para i = 1,2,..., N-1
  for (i_x in 1:(N-1)){
    listQ_x_xp1[[ i_x + 1 ]] <- bandSparse(
      n = N - i_x + 1, # nrow
      m = N-i_x, # ncol
      k = -1,
      diagonals = list(int_beta_per_N * i_x * seq_len(N - i_x))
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
  
  # row i=1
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

# M_T_SIS

g_within_M_T <- function(x, N, args){
  return(x * args$gamma0 + x * (N-x) * args$beta0 * (1+args$sigma))    ##gamma0 or beta0??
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




############## Simulations ########################

set.seed(1234)

N <- 20
N_I <- 1
N_S <- N - N_I


indices <- subset(
  expand.grid(S = 0:(N-1), I = 0:N),
  S <= N - I
)

estado_inicial = which(indices$I == 1 & indices$S == N - 1) # N + N = 2*N

T_days <- 365  # days
T_years <- T_days / 365  # years

i_gamma0_day <- 7  # days
i_gamma0 <- i_gamma0_day / 365  # years

gamma0 <- 1 / i_gamma0  # 1/years

sol_exacto = read_csv2("soliciones_sir_exacto_lsoda.csv")

contador <- 1

df_resultados <- list()


start <- proc.time()[[3]]  # elapsed time


for (R0 in  c(0.75, 1.5, 4.5)) {  # c(0.75, 1.0, 1.5, 2.5, 4.5)
  
  beta0 <- R0 * gamma0 / N  # 1/days
  
  for (sigma in c(0, 0.02, 0.2, 0.5)) {  # c(0, 0.02, 0.2, 0.5)
    
    args <- list(
      i_gamma0 = i_gamma0,
      gamma0   = 1 / i_gamma0,
      beta0    = beta0,
      sigma    = sigma,
      T_years        = T_years
    )
    
    M_max <- M_T_SIR(N, args)
    
    for (m in 0:7) {
      L <- 2^m
      ELT <- estimator_E_LT(N, L, args)
      print(c(R0, sigma, L, ELT))
      
      #### PZL
      #########################
      
      start <- proc.time()[[3]]
      
      # Initialization of identity matrices
      P_ZL_0T   <- diag((N + 1)*(N + 2) / 2 - 1) # = N + N*(N+1)/2
      # 
      for (l in 1:L) {
        Qbar_L_l <- as.matrix(matQbar_L_l_analytical_SIR(N,L,l, N_I, N_S, args)) #matQbar_L_l_fast(N, L, l, args)  #N, L, l, N_I, N_S, args
        P_ZL_0T <- P_ZL_0T %*% expm((args$T_years / L) * Qbar_L_l)
      }
      
      # P_XcalL_Y may occasionally contain very small negative values due to
      # floating-point precision errors. The smallest (most negative) value observed so far is
      # -6.658137289195424e-17. Since the distance computation involves taking
      # square roots, these values are clamped to zero.
      
      P_ZL_0T[(abs(P_ZL_0T) < 1e-13)] <- 0
      
      df_resultados[[length(df_resultados) + 1]] <- data.frame(
        R0 = R0, beta0 = beta0, gamma0 = gamma0,
        sigma = sigma, L=L, ELT = ELT, M_max = M_max,
        time = proc.time()[[3]] - start, 
        I = indices$I, S = indices$S, #sol_P_ZL = P_ZL_0T[estado_inicial,],
        method = 'Z_L', sol_P_approx = P_ZL_0T[estado_inicial,]
      ) 
      
      #### PXcalL
      #########################
      
      start <- proc.time()[[3]]
      
      
      
      # Initialization of identity matrices
      
      P_XcalL_0Y <- diag((N + 1)*(N + 2) / 2 - 1)

      
      for (l in 1:L) {
        Qbar_L_l <- as.matrix(matQbar_L_l_analytical_SIR(N,L,l, N_I, N_S, args)) #matQbar_L_l_fast(N, L, l, args)  #N, L, l, N_I, N_S, args
        P_XcalL_0Y <- P_XcalL_0Y %*% solve(diag((N + 1)*(N + 2) / 2 - 1) - (args$T_years / L) * Qbar_L_l)
      }
      
      # P_XcalL_Y may occasionally contain very small negative values due to
      # floating-point precision errors. The smallest (most negative) value observed so far is
      # -6.658137289195424e-17. Since the distance computation involves taking
      # square roots, these values are clamped to zero.
      
      P_XcalL_0Y[(abs(P_XcalL_0Y) < 1e-13)] <- 0
      
      df_resultados[[length(df_resultados) + 1]] <- data.frame(
        R0 = R0, beta0 = beta0, gamma0 = gamma0,
        sigma = sigma, L=L,  ELT = ELT, M_max = M_max,
        time = proc.time()[[3]] - start, 
        I = indices$I, S = indices$S, #sol_P_XcalL = P_XcalL_0Y[estado_inicial,]
        method = 'Xcal_L', sol_P_approx = P_XcalL_0Y[estado_inicial,]
      )
      
    }
  }
}

df_resultados_final <- dplyr::bind_rows(df_resultados)
sol_exacto_filter <- sol_exacto %>% filter(!(I == 0 & S == N))


df_summary <- list()
for (R0 in unique(df_resultados_final$R0)){
  for (sigma in unique(df_resultados_final$sigma)){
    for (L in unique(df_resultados_final$L)){
      for (method in unique(df_resultados_final$method)){
        df0 <- df_resultados_final %>% filter(
          R0 == .env$R0, sigma == .env$sigma,
          L == .env$L, method == .env$method)
        
        df0_exacto <- sol_exacto_filter %>% filter(
          R0 == .env$R0, sigma == .env$sigma
        )
        
        df_comp <- df0 %>%
          left_join(
            df0_exacto,
            by = c("R0", "sigma", "I", "S")
          )
        
        dH <- dist_Hellinger(df_comp$sol_P, df_comp$sol_P_approx)
        
        df_summary[[length(df_summary)+1]] <- data.frame(
          R0 = R0, beta0 = mean(df0$beta0), gamma0 = mean(df0$gamma0),
          sigma = sigma, L = L, 
          ELT = mean(df0$ELT), M_max = mean(df0$M_max),
          method = method,
          time = mean(df0$time), dist_Hellinger_exacto_approx = dH
        )
      }
    }
  }
}
df_summary_final <- dplyr::bind_rows(df_summary)


##### NEW GRAPHS ######################
#######################################


df_plot <- df_summary_final %>%
  filter(sigma > 0) %>%
  mutate(
    sigma = factor(sigma),
    R0 = factor(R0),
    ratio = ELT / M_max
  ) %>%
  select(R0, sigma, ratio, L,
         method,
         dist_Hellinger_exacto_approx, time
  )

umbral = 1e-2

df_required <- df_plot %>% group_by(R0, sigma, method) %>% 
  filter(dist_Hellinger_exacto_approx <= umbral) %>% 
  slice_min(L, n = 1, with_ties = FALSE) %>% 
  mutate(L_required = L, ratio_required = ratio) %>% 
  transmute(
    R0,
    sigma,
    L_required = L,
    ratio_required = ratio
  )

df_plot <- df_plot %>% 
  left_join(df_required, by = c("R0", "sigma", "method"))


######## Figure 3: Hellinger distance vs ratio E_{L,T}/M_T ##########



lims <- range(c(df_plot$ratio, df_plot$dist_Hellinger_exacto_approx), na.rm = TRUE) # limites del eje x y del eje y




ggplot(df_plot %>% filter(R0 %in% c(0.75, 1.5, 4.5)) %>% filter(L>1) %>%
         mutate( method  = factor(method) , 
                 sigma_label = paste0("sigma==", sigma), 
                 R0_label = paste0("R[0]==", R0)) %>%
         mutate(
           method = factor(method, levels = c("Z_L", "Xcal_L"),
                           labels = c("Piecewise const. aprox. Z_L", "Erlangian aprox. X_L"))
         ),
       aes(x = ratio, y = dist_Hellinger_exacto_approx, color = method, shape = factor(method))) +
  geom_abline(slope = 1, intercept = 0, color = "gray", linetype = "dotted", linewidth = 0.8) + #dotdash
  geom_point(size = 3) +
  geom_line(linewidth = 1) +
  facet_grid(sigma_label~R0_label, 
             labeller = labeller(
               sigma_label = label_parsed,
               R0_label    = label_parsed
             ), 
             scales = 'fixed') + #, scales = "free"
  scale_x_log10(#breaks = scales::breaks_log(n = 6),
    limits = lims,
    labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  scale_y_log10(#breaks = scales::breaks_log(n = 6),
    limits = lims,
    labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  # coord_cartesian(xlim = c(1e-4, 1)) +
  # scale_x_log10() + scale_y_log10() + 
  scale_color_brewer(
    palette = 'Dark2', 
    name = NULL,
    labels = c(
      "Piecewise const. approx.",
      "Erlangian approx."
    )
  ) +
  scale_shape_manual(
    values = c(
      "Piecewise const. aprox. Z_L" = 16, "Erlangian aprox. X_L" = 1
    ),
    name = NULL,
    labels = c(
      "Piecewise const. approx.",
      "Erlangian approx."
    )
  ) +
  labs(
    x = TeX('$M_T^{-1} \\, E_{L,T}$'),,
    y = "Hellinger distances for SIR-like epidemics",
    color = "Approx method"
  ) +
  theme_bw() +
  theme(
    text = element_text(size = 14),
    axis.title = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.position = "top",
    # Rotate vertical facet labels so that they appear horizontally
    strip.text.y = element_text(angle = 0),
    # White facets without borders
    strip.background = element_blank(),
    strip.text = element_text(face = "plain"),
    # To display calligraphic X symbols correctly in the legend
    legend.text = element_markdown()
  ) 





######## Figure 5: computation time vs ratio E_{L,T}/M_T ##########


ggplot(df_plot %>% filter(R0 %in% c(0.75, 1.5, 4.5)) %>% filter(L>1) %>%
         mutate( method  = factor(method) , 
                 sigma_label = paste0("sigma==", sigma), 
                 R0_label = paste0("R[0]==", R0)) %>%
         mutate(
           method = factor(method, levels = c("Z_L", "Xcal_L"),
                           labels = c("Piecewise const. aprox. Z_L", "Erlangian aprox. X_L"))
         ),
       aes(x = ratio, y = time, color = method, shape = method)) +
  geom_point(size = 3) +
  geom_line(linewidth = 1) +
  facet_grid(sigma_label~R0_label, 
             labeller = labeller(
               sigma_label = label_parsed,
               R0_label    = label_parsed
             ), 
             scales = 'fixed') + #, scales = "free"
  scale_x_log10(#breaks = scales::breaks_log(n = 6),
    labels = scales::trans_format("log10", scales::math_format(10^.x)),
    limits = lims) +
  scale_y_continuous(trans='log10') +
  # coord_cartesian(xlim = c(1e-4, 1)) +
  # scale_x_log10() + scale_y_log10() + 
  scale_color_brewer(
    palette = 'Dark2', 
    name = NULL,
    labels = c(
      "Piecewise const. approx.",
      "Erlangian approx."
    )
  ) +
  scale_shape_manual(
    values = c(
      "Piecewise const. aprox. Z_L" = 16, "Erlangian aprox. X_L" = 1
    ),
    name = NULL,
    labels = c(
      "Piecewise const. approx.",
      "Erlangian approx."
    )
  ) +
  labs(
    x = TeX('$M_T^{-1} \\, E_{L,T}$'),,
    y = "Computation times for SIR-like epidemics",
    color = "Approx method"
  ) +
  theme_bw() +
  theme(
    text = element_text(size = 14),
    axis.title = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.position = "top",
    # Rotate vertical facet labels so that they appear horizontally
    strip.text.y = element_text(angle = 0),
    # White facets without borders
    strip.background = element_blank(),
    strip.text = element_text(face = "plain"),
    # To display calligraphic X symbols correctly in the legend
    legend.text = element_markdown()
  ) 



######## Figure 6: computation time vs Hellinger distance ##########



ggplot(df_plot %>% filter(R0 %in% c(0.75, 1.5, 4.5)) %>% filter(L>1) %>%
         mutate( method  = factor(method) , 
                 sigma_label = paste0("sigma==", sigma), 
                 R0_label = paste0("R[0]==", R0)) %>%
         mutate(
           method = factor(method, levels = c("Z_L", "Xcal_L"),
                           labels = c("Piecewise const. aprox. Z_L", "Erlangian aprox. X_L"))
         ),
       aes(x = dist_Hellinger_exacto_approx, y = time, color = method, shape = method)) +
  geom_point(size = 3) +
  geom_line(linewidth = 1) +
  facet_grid(sigma_label~R0_label, 
             labeller = labeller(
               sigma_label = label_parsed,
               R0_label    = label_parsed
             ), 
             scales = 'fixed') + #, scales = "free"
  scale_x_log10(#breaks = scales::breaks_log(n = 6),
    labels = scales::trans_format("log10", scales::math_format(10^.x)),
    limits = lims) +
  scale_y_continuous(trans='log10') +
  # coord_cartesian(xlim = c(1e-4, 1)) +
  # scale_x_log10() + scale_y_log10() + 
  scale_color_brewer(
    palette = 'Dark2', 
    name = NULL,
    labels = c(
      "Piecewise const. approx.",
      "Erlangian approx."
    )
  ) +
  scale_shape_manual(
    values = c(
      "Piecewise const. aprox. Z_L" = 16, "Erlangian aprox. X_L" = 1
    ),
    name = NULL,
    labels = c(
      "Piecewise const. approx.",
      "Erlangian approx."
    )
  ) +
  labs(
    x = "Hellinger distances",
    y = "Computation times for SIR-like epidemics",
    color = "Approx method"
  ) +
  theme_bw() +
  theme(
    text = element_text(size = 14),
    axis.title = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.position = "top",
    # Rotate vertical facet labels so that they appear horizontally
    strip.text.y = element_text(angle = 0),
    # White facets without borders
    strip.background = element_blank(),
    strip.text = element_text(face = "plain"),
    # To display calligraphic X symbols correctly in the legend
    legend.text = element_markdown()
  ) 

