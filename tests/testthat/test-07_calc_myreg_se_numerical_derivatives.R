################################################################################
### Tests for the standard errors with effect measure modification
################################################################################

###
### Delta method with numerical derivatives of the point estimates
################################################################################

describe("calc_myreg_*_se with effect measure modification by covariates", {

    beta  <- c(0.3, 0.5, -0.2, 0.4, 0.25, -0.3)
    theta <- c(-0.5, 0.4, 0.6, 0.3, 0.1, -0.2, 0.35, 0.15, -0.25, 0.2)
    c_cond <- c(1, -0.5)
    unpack <- function(p, sigma_sq) {
        out <- list(beta0 = p[1], beta1 = p[2], beta2 = p[3:4], beta3 = p[5:6],
                    theta0 = p[7], theta1 = p[8], theta2 = p[9], theta3 = p[10],
                    theta4 = p[11:12], theta5 = p[13:14], theta6 = p[15:16])
        if (sigma_sq) out$sigma_sq <- p[17]
        out
    }

    check <- function(name, sigma_sq = FALSE) {
        calc_est <- get(paste0("calc_myreg_", name, "_est"))
        calc_se <- get(paste0("calc_myreg_", name, "_se"))
        p <- c(beta, theta, if (sigma_sq) 1.2)
        v <- seq(0.01, 0.05, length.out = length(p))
        est <- function(p) do.call(calc_est, unpack(p, sigma_sq))(0.5, 2, 1, c_cond)
        deriv <- sapply(seq_along(p), function(j) {
            h <- replace(numeric(length(p)), j, 1e-5)
            (est(p + h) - est(p - h)) / 2e-5
        })
        args <- c(unpack(p, sigma_sq),
                  list(Sigma_beta = diag(v[1:6]), Sigma_theta = diag(v[7:16])))
        if (sigma_sq) args$Sigma_sigma_sq <- matrix(v[17])
        se <- do.call(calc_se, args)(0.5, 2, 1, c_cond)
        expect_equal(unname(se), unname(sqrt(drop(deriv^2 %*% v))), tolerance = 1e-5)
    }

    it("matches numerical derivatives for linear mreg and linear yreg", {
        check("mreg_linear_yreg_linear")
    })
    it("matches numerical derivatives for linear mreg and logistic yreg", {
        check("mreg_linear_yreg_logistic", sigma_sq = TRUE)
    })
    it("matches numerical derivatives for logistic mreg and linear yreg", {
        check("mreg_logistic_yreg_linear")
    })
    it("matches numerical derivatives for logistic mreg and logistic yreg", {
        check("mreg_logistic_yreg_logistic")
    })
})
