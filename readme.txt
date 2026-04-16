Replication Code for "Explained Covariance Heterogeneity"
==========================================================
by Guorong Dai and Lingxuan Shao


This repository contains R code for reproducing all numerical results
(simulations and real data analysis) in the paper.


Files
-----

1. simu1.R — Point Estimation (Section 4.1)

   Compares the debiased estimator theta_hat(s) with the naive estimator
   theta_NAI(s) under three nuisance estimation settings:
     (i)   all nuisance functions correctly specified
     (ii)  d-hat misspecified as constant 1
     (iii) both d-hat and mu-hat misspecified as constant 1
   Evaluation metrics: Bias, ESD, RMSE.
   Sample sizes: N_{Y cap Z} = 500, 1000, 2000; dimensions p = 5, 10, 20.
   Output: PE_results.xlsx (Tables 2–4 in the paper).


2. simu2.R — Confidence Interval Construction (Section 4.2)

   Evaluates the 95% confidence interval from Theorem 1 under two scenarios:
     (a) all nuisance functions correctly specified
     (b) d misspecified via a varying coefficient model (kappa = 0.7)
   Evaluation metrics: Coverage Rate (CR) and Average Width (AW).
   Sample sizes and dimensions: same as simu1.R.
   Output: CI_results.xlsx (Table 5 in the paper).


3. simu3.R — Semi-supervised Inference (Appendix A.6.2)

   Investigates efficiency gains from incorporating unlabeled data.
   Fixed labeled sample: N_{Y cap Z} = N_{Y\Z} = N_{Z\Y} = 1000.
   Unlabeled sample sizes: N_X = 0, 1000, 2000, 4000, 8000, 12000.
   Nuisance estimation: scenario (i) only.
   Output:
     - semi_supervised_point_estimation.xlsx (Table 6 in the paper)
     - semi_supervised_confidence_intervals.xlsx (Table 7 in the paper)


4. realdata.R — Real Data Analysis (Section 5)

   Analyzes the explained covariance and explained correlation coefficient
   between the S&P 500 and Dow Jones indices using financial data from the
   R package FusionLearn (N = 696 observations, 49 financial indices).
   Characteristic variable S = VIX (market-implied volatility).
   Evaluation points: 19 quantiles of VIX (5%, 10%, ..., 95%).
   Output: realdata_results.xlsx (Table 8 in the paper).


Dependencies
------------

R packages required:
  SuperLearner, glmnet, MASS, gam, nnet, doParallel, foreach,
  tvReg (simu2.R only), openxlsx

All simulations use 100-core parallel computing via doParallel/foreach.
Each script runs independently and produces its own Excel output file.


Reproducibility
---------------

All scripts use fixed random seeds (set.seed) to ensure reproducibility.
simu3.R adopts a two-phase seed strategy to guarantee that its results
with N_X = 0 exactly match those of simu1.R and simu2.R.
