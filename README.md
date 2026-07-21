# Erlangian approximations of time-inhomogeneous continuous-time Markov chains with finite state space

Code (.R files) and data to reproduce the results in "Erlangian approximations of time-inhomogeneous continuous-time Markov chains with finite state space"', by Antonio Gómez-Corral & Javier Jarillo.


* `SIS_exact.R` and `SIR_exact.R`
  R scripts to compute the theoretical mass functions for the time-inhomogeneous SIS and SIR models. The obtained results are saved as `solution_sis_exact.csv` and `solution_sir_exact.csv`, respectively.

* `SIS_Erlangian_approx.R` and `SIR_Erlangian_approx.R`
  R scripts that compate the theoretical mass functions with the obtained employing the constant-piecewise and the Erlangian approximations, for different values of $L$. 
  * For all the cases, the Hellinger distances between the mass funcitons are computed, together with the computation times and the ratio $M_{T}^{-1} E_{L,T}$. 
  * Finally, we write the code to reproduce the figures of the manuscript.