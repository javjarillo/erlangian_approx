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

############# Functions to compute M_T ##########################

# M_T_SIS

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

N <- 100

T_days <- 365  # days
T_years <- T_days / 365  # years

i_gamma0_day <- 7  # days
i_gamma0 <- i_gamma0_day / 365  # years

gamma0 <- 1 / i_gamma0  # 1/years

sol_exacto = read_csv2("soliciones_sis_exacto.csv")

resultados_lista <- list()  # Initialize an empty list
contador <- 1
for (R0 in c(0.75, 1.5, 4.5)) {  # c(0.75, 1.0, 1.5, 2.5, 4.5)
  
  beta0 <- R0 * gamma0 / N  # 1/days
  
  for (sigma in c(0, 0.02, 0.2, 0.5)) {  # c(0, 0.02, 0.2, 0.5)
    
    args <- list(
      i_gamma0 = i_gamma0,
      gamma0   = 1 / i_gamma0,
      beta0    = beta0,
      sigma    = sigma,
      T_years        = T_years
    )
    
    for (m in 0:10) { # 11
      L <- 2^m
      ELT <- estimator_E_LT(N, L, args)
      print(c(R0, sigma, L, ELT))
      
      #### PZL
      #########################
      
      start <- proc.time()[[3]]  # elapsed time (similar to time.perf_counter)
      
      
      # Initialization of identity matrices
      P_ZL_0T <- diag(N + 1)
      
      
      for (l in 1:L) {
        Qbar_L_l <- matQbar_L_l_analytical_SIS(N,L,l,args) #matQbar_L_l_fast(N, L, l, args)
        P_ZL_0T <- P_ZL_0T %*% expm((args$T_years / L) * Qbar_L_l)
      }
      
      est_ini = 2 # 2-1 infected = 1 infected
      vec_p_ZL = P_ZL_0T[est_ini,]
      Tiempo_ZL = proc.time()[[3]] - start
      
      #### PXcal_L
      #########################
      
      start <- proc.time()[[3]]  # elapsed time (similar to time.perf_counter)
      P_XcalL_0Y <- diag(N + 1)
      
      for (l in 1:L) {
        Qbar_L_l <- matQbar_L_l_analytical_SIS(N,L,l,args) #matQbar_L_l_fast(N, L, l, args)
        P_XcalL_0Y <- P_XcalL_0Y %*% solve(diag(N + 1) - (args$T_years / L) * Qbar_L_l)
      }
      
      est_ini = 2 # 2-1 infected = 1 infected
      vec_p_XcalL = P_XcalL_0Y[est_ini,] 
      
      Tiempo_XcalL = proc.time()[[3]] - start
      
      ## Exact
      
      vec_p_exacto = sol_exacto[(sol_exacto$sigma == sigma) & (sol_exacto$R0 == R0),]$sol_P
      
      # P_XcalL_Y may occasionally contain very small negative values due to
	    # floating-point precision errors. The smallest (most negative) value observed so far is
	    # -6.658137289195424e-17. Since the distance computation involves taking
	    # square roots, these values are clamped to zero.
      
      vec_p_XcalL[(abs(vec_p_XcalL) < 1e-13)] <- 0
      
      H_pXcalL_pExacto = dist_Hellinger(vec_p_exacto, vec_p_XcalL)
      H_pZL_pExacto = dist_Hellinger(vec_p_exacto, vec_p_ZL)
      H_pZL_pXcalL = dist_Hellinger(vec_p_ZL, vec_p_XcalL)
      
      M_max <- M_T_SIS(N, args)
      
      # Add to results
      resultados_lista[[contador]] <- data.frame(
        R0 = R0,
        beta0 = beta0,
        gamma0 = gamma0,
        sigma = sigma,
        m = m,
        L = L,
        H_pXcalL_pExacto = H_pXcalL_pExacto,
        H_pZL_pExacto = H_pZL_pExacto,
        H_pZL_pXcalL = H_pZL_pXcalL,
        t_ZL = Tiempo_ZL,
        t_XcalL = Tiempo_XcalL,
        ELT = ELT,
        M_max = M_max
      )
      contador = contador + 1
      
      
    }
  }
}
resultados_tbl <- do.call(rbind, resultados_lista)

# end <- proc.time()[3]


df_summary_final <- rbind(
  resultados_tbl %>% mutate(method = 'Xcal_L', time = t_XcalL, dist_Hellinger_exacto_approx = H_pXcalL_pExacto) %>% 
    select(R0, beta0, gamma0, sigma, L, ELT, M_max, method , time, dist_Hellinger_exacto_approx),
  resultados_tbl %>% mutate(method = 'Z_L', time = t_ZL, dist_Hellinger_exacto_approx = H_pZL_pExacto) %>% 
    select(R0, beta0, gamma0, sigma, L, ELT, M_max, method , time, dist_Hellinger_exacto_approx)
)

# Sometimes the measured computation time is 0 due to timing precision limits.
# In those cases, it is set to 0.01 s.

df_summary_final <- df_summary_final %>%
  mutate(time_corr = pmax(time, 0.01))



######### Figure 1 - rato E_{L,T}/M_T vs L  ###########


ggplot(df_summary_final %>% filter(sigma >0, method=='Xcal_L') %>% 
         mutate(sigma_label =paste0("sigma==", sigma), 
                R0_label = paste0("R[0]==", R0)) %>%
         mutate(sigma_label = as.factor(sigma_label), R0_label = as.factor(R0_label)) %>%
         group_by(sigma_label, R0_label),
       aes(x=L, y = ELT / M_max, color = sigma_label, shape = sigma_label)) + 
  facet_grid(~R0_label, labeller = labeller(R0_label    = label_parsed)) +
  geom_line(linewidth = 1) + geom_point(size = 3) + 
  labs(x = TeX('$L$'), y = TeX('$M_T^{-1} \\,  E_{{L,T}}$')) + 
  scale_x_continuous() + 
  scale_y_log10(#breaks = scales::breaks_log(n = 6),
    labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  scale_color_brewer(name = NULL, labels = scales::label_parse(), palette = 'Dark2') + #name = expression(sigma)
  scale_shape_discrete(name =NULL, labels = scales::label_parse()) + # name = expression(sigma)
  theme_bw() + 
  theme(
    text = element_text(size = 14),
    axis.title = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.position = "top",
    # White facets without borders
    strip.background = element_blank(),
    strip.text = element_text(face = "plain")
  )





######### Figure 2 - H(exact,approx) vs ratio   ###########


df_plot <- df_summary_final %>%
  filter(sigma > 0) %>%
  mutate(
    sigma = factor(sigma),
    R0 = factor(R0),
    ratio = ELT / M_max
  ) %>%
  select(R0, sigma, ratio, L,
         method,
         dist_Hellinger_exacto_approx, time, time_corr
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

#df_plot <- df_plot %>% filter(L>=2, L <=128)

lims <- range(c(df_plot$ratio, df_plot$dist_Hellinger_exacto_approx), na.rm = TRUE) # limites del eje x y del eje y
if (lims[1] <= 1e-7){lims[1] = 1e-7}

#lims <- range(1e-8, 0.975)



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
    labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  scale_y_log10(#breaks = scales::breaks_log(n = 6),
    labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  coord_cartesian(xlim = lims, ylim = lims) +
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
    x = TeX('$M_T^{-1} \\, E_{{L,T}}$'),,
    y = "Hellinger distances for SIS-like epidemics",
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



  

######### Figure 4 - Mass function of number of infectives  ###########



ggplot(sol_exacto %>% 
         filter(R0 %in% c(0.75, 1.5, 4.5), 
                sigma %in% c(0.02, 0.2, 0.5)) %>% 
         group_by(R0, sigma) %>% 
         mutate(sigma = factor(sigma), R0 = factor(R0), 
                sigma_label = paste0("sigma==", sigma), 
                R0_label = paste0("R[0]==", R0)),
       aes(x = I, y = sol_P)) + 
  facet_grid(sigma_label~R0_label, 
             labeller = labeller(
               sigma_label = label_parsed,
               R0_label    = label_parsed
             ), 
             scales = 'fixed') + #, scales = "free"
  geom_col(color = 'Darkred', fill = "#FF9999") + 
  labs(
    x = "Number x of infectives at time T",
    y = "Mass function in SIS-like epidemics",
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


