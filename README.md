# Erlangian Approximations of time-inhomogeneous CTMC with finite state space

This repository contains the R Code  and data required to reproduce the numerical results and figures from the manuscript 

> **Erlangian approximations of time-inhomogeneous continuous-time Markov chains with finite state space**
> 
> *Antonio Gómez-Corral & Javier Jarillo*

## Repository structure

* `SIS_exact.R` and `SIR_exact.R`.
  R scripts that compute the theoretical probability mass functions for the time-inhomogeneous SIS and SIR models. 
  Outputs are saved as `solution_sis_exact.csv` and `solution_sir_exact.csv`, respectively.

* `SIS_Erlangian_approx.R` and `SIR_Erlangian_approx.R`.
  R scripts that compare the theoretical mass functions with the obtained employing the constant-piecewise and the Erlangian approximations, for different values of $L$. 
  
  * For all the cases, the Hellinger distances between the mass funcitons are computed, together with the computation times and the ratio $M_{T}^{-1} E_{L,T}$. 
  * Finally, we write the code to reproduce the figures of the manuscript.
  
  **Note**: These scripts require the functions defined within the file **`functions_Erlangian_approx.R`**
  
## How to run

1. Ensure all `.R` files are located in the same working directory.
2. Run `SIS_exact.R` or `SIR_exact.R` to generate the exact solution `.csv` files, with the probability mass functions. (They can also be directly downloaded from the repository)
3. Run `SIS_Erlangian_approx.R` or `SIR_Erlangian_approx.R` to compute the approximations and generate the manuscript figures.