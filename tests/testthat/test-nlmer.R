testLevel <- if (nzchar(s <- Sys.getenv("LME4_TEST_LEVEL"))) as.numeric(s) else 1

#context("lower/upper bounds on nlmer models")
test_that("nlmer", {
    startvec <- c(Asym = 200, xmid = 725, scal = 350)
    nm1 <- nlmer(circumference ~ SSlogis(age, Asym, xmid, scal) ~ Asym|Tree,
                 Orange, start = startvec,
                 control=nlmerControl(optCtrl=list(lower=c(0,200,-Inf,-Inf))))
    expect_equal(unname(fixef(nm1)[1]),200)
})

test_that("nlmer Hessian standard errors agree with the Gaussian likelihood", {
    d <- nlme::Soybean
    fit <- nlmer(weight ~ SSlogis(Time, Asym, xmid, scal) ~
                     (Asym + xmid + scal) + (Asym | Plot),
                 d, start = c(Asym = 19.81, xmid = 56.24, scal = 8.72))
    ## The mean is linear in each plot's random asymptote. Integrating it
    ## out gives covariance sigma^2 * (I + theta^2 * z %*% t(z)) per plot,
    ## where z = plogis((Time - xmid) / scal).
    se <- sqrt(2 * diag(solve(fit@optinfo$derivs$Hessian))[-1])
    expect_equal(unname(se), c(0.63463, 0.45778, 0.28745), tolerance = 1e-3)
})

test_that("nlmer evaluates the mean and factorization at the final predictor", {
    d <- nlme::Soybean
    dev <- nlmer(weight ~ SSlogis(Time, Asym, xmid, scal) ~
                     (Asym + xmid + scal) + (xmid | Plot),
                 d, start = c(Asym = 19.81, xmid = 56.24, scal = 8.72),
                 control = nlmerControl(optimizer = "bobyqa"), devFunOnly = TRUE)
    pars <- c(2.95, 19.14, 55.54, 8.9)
    dev(pars)
    rho <- environment(dev)
    lp <- matrix(rho$pp$linPred(1), ncol = 3)
    Asym <- lp[, 1]
    xmid <- lp[, 2]
    scal <- lp[, 3]
    mu <- SSlogis(d$Time, Asym, xmid, scal)
    grad <- attr(mu, "gradient")[, "xmid"]
    expect_equal(rho$resp$mu, as.numeric(mu), tolerance = 1e-10)
    expect_equal(rho$pp$ldL2(), sum(log1p(pars[1]^2 * rowsum(grad^2, d$Plot))),
                 tolerance = 1e-10)
})
