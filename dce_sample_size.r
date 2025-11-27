# Sample size calculation for DCE using R

# =================================================
# Part 1: to obtain design matrix from array
# =================================================
data <- c(
    1, 0, 0, 3, 1, 2, 1, 1, 0, 2,
    3, 0, 1, 2, 3, 0, 1, 0, 3, 0,
    0, 2, 1, 3, 2, 1, 3, 0, 0, 3,
    2, 2, 0, 2, 0, 3, 3, 1, 3, 1,
    0, 1, 1, 2, 1, 1, 2, 0, 3, 2,
    0, 3, 0, 1, 3, 1, 0, 1, 2, 0,
    2, 0, 1, 1, 2, 3, 1, 0, 2, 3,
    3, 2, 0, 1, 1, 0, 3, 1, 2, 2,
    1, 3, 0, 2, 2, 2, 0, 1, 3, 3,
    3, 1, 0, 0, 2, 0, 2, 1, 1, 3,
    0, 0, 0, 0, 0, 1, 1, 1, 1, 1,
    1, 2, 1, 0, 3, 2, 3, 0, 1, 0,
    1, 1, 1, 1, 0, 2, 2, 0, 2, 1,
    3, 3, 1, 3, 0, 0, 0, 0, 0, 1,
    2, 3, 1, 0, 1, 3, 0, 0, 1, 2,
    2, 1, 0, 3, 3, 3, 2, 1, 0, 0
)

# To create initial matrix
mat_1 <- matrix(data, nrow = 32, ncol = 5, byrow = TRUE)
# To map factor levels to actual values
map_effect <- c("0" = 5, "1" = 10, "2" = 25, "3" = 50)
map_duration <- c("0" = 1, "1" = 2, "2" = 5, "3" = 10)
map_cost <- c("0" = 0, "1" = 120, "2" = 240, "3" = 720)
mat_1[, 2] <- map_effect[as.character(mat_1[, 2])]
mat_1[, 4] <- map_duration[as.character(mat_1[, 4])]
mat_1[, 5] <- map_cost[as.character(mat_1[, 5])]

# To create dummy columns for first column
drug_adm_col <- mat_1[, 1]
create_dummy_cols <- function(x) {
    # To initialize new matrix with zeros
    new_mat <- matrix(0, nrow = length(x), ncol = max(x))
    # To insert 1s in the appropriate columns
    for (i in 1:length(x)) {
        if (x[i] != 0) {
            new_mat[i, x[i]] <- 1
        }
    }
    return(new_mat)
}
dummy_cols <- create_dummy_cols(drug_adm_col)
# To combine dummy columns with initial matrix excluding first column
mat_2 <- cbind(dummy_cols, mat_1[, 2:5])

# To create new matrix with every third row as zeros (for opt-out)
mat_3 <- matrix(0, nrow = 16 * 3, ncol = ncol(mat_2))
mat_3[seq(1, nrow(mat_3), by = 3), ] <- mat_2[seq(1, nrow(mat_2), by = 2), ]
mat_3[seq(2, nrow(mat_3), by = 3), ] <- mat_2[seq(2, nrow(mat_2), by = 2), ]

# To create column for alternative specific constant (ASC)
asc_col <- matrix(rep(c(1, 1, 0), times = 16), ncol = 1)
# To combine ASC with factor columns to obtain design matrix
design <- cbind(asc_col, mat_3)
factor_colnames <- c("asc", "tab_q1wk", "inj_q4mth", "inj_q1mth", "effect", "nausea", "duration", "cost")
colnames(design) <- factor_colnames
print("DCE design matrix")
print(design)

# =================================================
# Part 2: to calculate sample size
# =================================================

# Other parameters related to DCE design
n_coeff <- 8 # 4 categorical (incl ASC) + 4 continuous variables
val_coeff <- c(1.23, -0.31, -0.21, -0.44, 0.028, -1.10, -0.04, -0.0015)
n_alt <- 3 # No. of alternatives per choice task
n_tasks <- 16 # No. of choice tasks per respondent

# To create matrix to hold values for alpha, power & sample size for each coeff
sample_size_mat <- matrix(0, nrow = 16, ncol = n_coeff + 2)
colnames(sample_size_mat) <- c("alpha", "power", factor_colnames)
alphas <- rep(c(0.1, 0.05, 0.025, 0.01), times = 4)
sample_size_mat[, 1] <- alphas
for (i in 1:nrow(sample_size_mat)) {
    sample_size_mat[i, 2] <- ((i - 1) %/% 4 * 0.1) + 0.6
}

# To calculate information matrix
info_mat <- matrix(0, nrow = n_coeff, ncol = n_coeff)
exp_util <- exp(design %*% val_coeff)
for (i in 1:n_tasks) {
    idx_start <- (i - 1) * n_alt + 1
    idx_end <- i * n_alt
    idx_alt <- idx_start:idx_end
    p_s <- exp_util[idx_alt] / sum(exp_util[idx_alt])
    p_diag <- diag(p_s) # Matrix of zeros with p_s on its diagonal
    mid_term <- p_diag - (p_s %o% p_s) # VC matrix for alternatives in a task
    full_term <- t(design[idx_alt, ]) %*% mid_term %*% design[idx_alt, ]
    info_mat <- info_mat + full_term
}
# To obtain asymptotic variance-covariance (AVC) matrix
avc_mat <- solve(info_mat, diag(n_coeff))

# To obtain a vector of variances for hypothesis tests
variance <- diag(avc_mat)
# To calculate sample size for each coeff
effect_size <- val_coeff
for (i in 1:nrow(sample_size_mat)) {
    alpha <- sample_size_mat[i, 1]
    z_one_minus_alpha <- qnorm(1 - alpha)
    power <- sample_size_mat[i, 2]
    z_one_minus_beta <- qnorm(power)
    sample_size <- ((z_one_minus_alpha + z_one_minus_beta) * sqrt(variance) / abs(effect_size))^2
    sample_size_mat[i, 3:(n_coeff + 2)] <- round(sample_size)
}
print("Minimum sample size for each coefficient")
print(sample_size_mat)

# =================================================
# References
# =================================================
# 2015 de Bekker-Grob et al (Patient)
# 2008 de Bekker-Grob et al (Osteoporos Int)
