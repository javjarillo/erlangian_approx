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

set.seed(1234)

source('functions_Erlangian_approx.R')


N <- 100

T_days <- 365  # days
T_years <- T_days / 365  # years

i_gamma0_day <- 7  # days
i_gamma0 <- i_gamma0_day / 365  # years

gamma0 <- 1 / i_gamma0  # 1/years

sol_exacto = read_csv2("solution_sis_exact.csv")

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


