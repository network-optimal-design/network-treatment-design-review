library(igraph)

# Load the proposed two-treatment design algorithm from the repository
source("optimal_design_t=2.R")

# Simulation settings
n_sim = 250
n = 250
p_edge = 0.02



# Outcome model and causal effect estimators

simulate_outcome_hetero = function(z, g, alpha, beta, gamma_matrix, noise_sd = 1)
{
  n = length(z)
  Y = numeric(n)
  
  for (i in 1:n)
  {
    neighbor_ids = as.integer(neighbors(g, i))
    if (length(neighbor_ids) > 0)
    {
      interference = sum(gamma_matrix[neighbor_ids, i] * z[neighbor_ids])
    } else {
      interference = 0
    }
    Y[i] = alpha[i] + beta[i] * z[i] + interference + rnorm(1, 0, noise_sd)
  }
  
  return(Y)
}

clamp01 = function(x, eps = 1e-6)
{
  y = x
  idx = is.finite(y)
  y[idx] = pmin(pmax(y[idx], eps), 1 - eps)
  y
}

edge_pairs = function(g)
{
  el = as_edgelist(g)
  data.frame(k = c(el[, 1], el[, 2]),
             i = c(el[, 2], el[, 1]))
}

# rho = P(t(i)=1 | t(k)=1): among ordered edges (k,i) with k treated, share with i treated
compute_rho_ATE = function(z, g)
{
  ep = edge_pairs(g)
  idx = z[ep$k] == 1
  clamp01(mean(z[ep$i][idx]))
}


estimate_ATE = function(z, Y_obs, alpha, rho_i, p)
{
  n = length(z)
  term1 = (z / p) - ((1 - z) * rho_i / (p * (1 - rho_i)))
  ATE_est = sum(term1 * (Y_obs - alpha))/n
  return(ATE_est)
}

# rho = P(t(k)=1 | t(i)=0): among ordered edges (k,i) with i control, share with k treated
compute_rho_AIE = function(z, g)
{
  ep = edge_pairs(g)
  idx = z[ep$i] == 0
  clamp01(mean(z[ep$k][idx]))
}

estimate_AIE = function(z, Y_obs, alpha, rho_i, p)
{
  n = length(z)
  term2 = (1 - z) / (rho_i * (1 - p))
  AIE_est = sum(term2 * (Y_obs - alpha))/n
  return(AIE_est)
}


# Simulation 

results = data.frame(
  sim = integer(n_sim),
  true_TTE = numeric(n_sim),
  est_TTE = numeric(n_sim),
  true_ATE = numeric(n_sim),
  est_ATE = numeric(n_sim),
  true_AIE = numeric(n_sim),
  est_AIE = numeric(n_sim),
  opt_criterion = numeric(n_sim),
  p = numeric(n_sim),
  best_treatment = character(n_sim),
  stringsAsFactors = FALSE
)

assignments = vector("list", n_sim)

for (sim in seq_len(n_sim))
{
  set.seed(100 + sim)
  
  # Generate a network
  g = sample_gnp(n, p_edge, directed = FALSE, loops = FALSE)
  edges_num = as_edgelist(g, names = FALSE)


  # Outcome model parameters
  alpha = rnorm(n, mean = 1, sd = 0.5)
  beta = rnorm(n, mean = 5, sd = 0.5)
  gamma_matrix = matrix(0, nrow = n, ncol = n)
  
  for (e in seq_len(nrow(edges_num)))
  {
    k = edges_num[e, 1]
    i = edges_num[e, 2]
    gamma_matrix[k, i] = rnorm(1, mean = 5, sd = 0.5)
    gamma_matrix[i, k] = rnorm(1, mean = 5, sd = 0.5)
  }
  
  # Compute the true causal effects for this network and its parameters
  z_all_1 = rep(1, n)
  z_all_0 = rep(0, n)
  Y1 = simulate_outcome_hetero(z_all_1, g, alpha, beta, gamma_matrix, noise_sd = 0)
  Y0 = simulate_outcome_hetero(z_all_0, g, alpha, beta, gamma_matrix, noise_sd = 0)
  
  ## True TTE
  TTE_true = mean(Y1 - Y0)
  
  ## True ATE
  ATE_diffs = numeric(n)
  Y0_all = simulate_outcome_hetero(rep(0, n), g, alpha, beta, gamma_matrix, noise_sd = 0)
  for (i in 1:n)
  {
    z_treated_i = rep(0, n)
    z_treated_i[i] = 1
    Y1_i = simulate_outcome_hetero(z_treated_i, g, alpha, beta, gamma_matrix, noise_sd = 0)[i]
    Y0_i = Y0_all[i]
    ATE_diffs[i] = Y1_i - Y0_i
  }
  ATE_true = mean(ATE_diffs)
  
  ## True AIE
  AIE_diffs = numeric(n)
  for (i in 1:n)
  {
    z_others_treated = rep(1, n)
    z_others_treated[i] = 0
    Y1_i = simulate_outcome_hetero(z_others_treated, g, alpha, beta, gamma_matrix, noise_sd = 0)[i]
    Y0_i = Y0_all[i]
    AIE_diffs[i] = Y1_i - Y0_i
  }
  AIE_true = mean(AIE_diffs)
  
  # Obtain the proposed treatment assignment
  optim_result = best_design(g, edges_num, R = 20)
  optim_t = optim_result$best_treatment
  z_opt = ifelse(optim_t == 2, 1, 0)
  
  
  Y_obs_opt = simulate_outcome_hetero(z_opt, g, alpha, beta, gamma_matrix, noise_sd = 1)
  p = clamp01(mean(z_opt))
  
  TTE_est_opt = (1 / p) * (mean(Y_obs_opt) - mean(alpha))
  
  rho_ATE_opt = compute_rho_ATE(z_opt, g)
  ATE_est_opt = estimate_ATE(z_opt, Y_obs_opt, alpha, rho_ATE_opt, p)
  
  rho_AIE_opt = compute_rho_AIE(z_opt, g)
  AIE_est_opt = estimate_AIE(z_opt, Y_obs_opt, alpha, rho_AIE_opt, p)
  
  assignments[[sim]] = optim_t
  
  results[sim, ] = list(sim, 
                        TTE_true,
                        TTE_est_opt,
                        ATE_true,
                        ATE_est_opt,
                        AIE_true,
                        AIE_est_opt,
                        optim_result$best_criterion,
                        p,
                        paste(optim_t, collapse = ","))
  print(sim)
  
  
  
}

# Since true effects change with the network, calculate paired errors
TTE_error = results$est_TTE - results$true_TTE
ATE_error = results$est_ATE - results$true_ATE
AIE_error = results$est_AIE - results$true_AIE


# Estimated bias and its standard error
summary_stats = data.frame(
  metric = c("TTE", "ATE", "AIE"),
  Bias = c(mean(TTE_error), mean(ATE_error), mean(AIE_error)),
  SE = c(
    sd(TTE_error) / sqrt(n_sim),
    sd(ATE_error) / sqrt(n_sim),
    sd(AIE_error) / sqrt(n_sim)
  )
)

print(summary_stats)
