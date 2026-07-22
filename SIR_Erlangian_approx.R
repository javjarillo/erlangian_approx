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


############## Simulations ########################


source('functions_Erlangian_approx.R')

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

sol_exacto = read_csv2("solution_sir_exact.csv")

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

