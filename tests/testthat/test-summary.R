try(detach("package:lmerTest"), silent = TRUE)

testLevel <- if (nzchar(s <- Sys.getenv("LME4_TEST_LEVEL"))) as.numeric(s) else 1

#context("summarizing/printing models")
test_that("lmer", {
  set.seed(0)
  J <- 8
  n <- 10
  N <- J * n
  beta <- c(5, 2, 4)
  u <- matrix(rnorm(J * 3), J, 3)
  
  x.1 <- rnorm(N)
  x.2 <- rnorm(N)
  g <- rep(1:J, rep(n, J))
  
  y <- 1   * (beta[1] + u[g,1]) +
       x.1 * (beta[2] + u[g,2]) +
       x.2 * (beta[3] + u[g,3]) +
       rnorm(N)

  tmpf <- function(x) capture.output(print(summary(x),digits=1))
  tfun <- function(cc) {
      w <- grep("Fixed effects:", cc)
      cc[w:length(cc)]
  }
  C1 <- lmerControl(optimizer="nloptwrap",
                    optCtrl=list(xtol_abs=1e-6, ftol_abs=1e-6))
  m1 <- lmer(y ~ x.1 + x.2 + (1 + x.1 | g), control=C1)
  m2 <- lmer(y ~ x.1 + x.2 + (1 + x.1 + x.2 | g), control=C1)
  cc1 <- tmpf(m1)
  cc2 <- tmpf(m2)
  ## FIXME: correlation of fixed effects printed inconsistently.
  ## If (1) LME4_TEST_LEVEL == 100 *and* after running all of prior
  ##   tests, something (package load? options setting?) changes
  ##   so that the fixed-effect correlations are no longer printed
  ##   out, and this test fails
  ## would like to sort this out but realistically not sure it's worth it?
  t1 <- tfun(cc1)
  ## set LME4_SAVE_TEST_SUMMARY=true to save objects for debugging the above
  if (isTRUE(as.logical(Sys.getenv("LME4_SAVE_TEST_SUMMARY")))) {
      vv <- vcov(m1)
      ss <- sessionInfo()
      save(m1, vv, ss, file = sprintf("test-summary_testlevel_%d.rda", testLevel))
  }
  expect_equal(t1,
               c("Fixed effects:",
                 "            Estimate Std. Error t value", 
                 "(Intercept)      5.4        0.5      12",
                 "x.1              1.9        0.4       5", 
                 "x.2              4.0        0.1      28",
                 "",
                 "Correlation of Fixed Effects:", 
                 "    (Intr) x.1   ",
                 "x.1 -0.019       ",
                 "x.2  0.029 -0.043"
                 ))

  expect_equal(tfun(cc2),
               c("Fixed effects:",
                 "            Estimate Std. Error t value", 
                 "(Intercept)      5.4        0.4      12",
                 "x.1              2.0        0.4       5", 
                 "x.2              4.0        0.3      15",
                 "",
                 "Correlation of Fixed Effects:",
                 "    (Intr) x.1   ",
                 "x.1 -0.069       ",
                 "x.2  0.136 -0.103"
                 ))
})

## Tests with regards to auto-scaling; making sure we get expected behaviours.

set.seed(1)
sleepstudy$var1 = runif(nrow(sleepstudy), 1e6, 1e7)

form <- Reaction ~ var1 + Days + (Days | Subject)

scf1 <- lmer(form, control = lmerControl(autoscale = TRUE), sleepstudy)
scf2 <- suppressWarnings(
  update(scf1, control = lmerControl(autoscale = FALSE))
  )

test_that("lmer(): ensuring we get the internal scale for X with getME", {
  res1 <- getME(scf1, "X")[180, ]
  valtest1 <- c(1, 1.456867279040504, 1.562340900990911)
  expect_equal(res1, valtest1, check.attributes = FALSE, tolerance =1e-10)
})

test_that("lmer(): ensuring we get the internal scale for beta with getME", {
  res2 <- getME(scf1, "beta")
  valtest2 <- c(298.507891666666751, 1.621716753196637, 30.161580776828778)
  expect_equal(res2, valtest2, tolerance =1e-10)
})

test_that("lmer(): model.matrix should provide unscaled version at default", {
  res3 <- model.matrix.merMod(scf1)[180, ]
  valtest3 <- c(1, 9127734.503475949, 9)
  expect_equal(res3, valtest3,  check.attributes = FALSE, tolerance =1e-6)
  
  res4 <- model.matrix.merMod(scf1, noScale = TRUE)[180, ]
  valtest4 <- c(1, 1.45686727904050395, 1.5623409009909106)
  expect_equal(res4, valtest4, check.attributes = FALSE, tolerance =1e-6)
})

test_that("lmer(): fixef.merMod() should provide unscaled version at default", {
  res5 <- fixef.merMod(scf1)
  valtest5 <- fixef.merMod(scf2)
  expect_equal(res5, valtest5, check.attributes = FALSE, tolerance =1e-10)
  
  res6 <- fixef.merMod(scf1, noScale = TRUE)
  valtest6 <- c(298.507891666666751, 1.621716753196637, 30.161580776828778) 
  expect_equal(res6, valtest6, check.attributes = FALSE, tolerance =1e-10)
})

test_that("lmer(): vcov.merMod() should provide unscaled version at default", {
  res7 <- vcov.merMod(scf1)
  valtest7 <- vcov.merMod(scf2)
  expect_true(all.equal(res7, valtest7, check.attributes = FALSE,
                        tolerance =1e-6))
  
  res8 <- vcov.merMod(scf1, noScale = TRUE)
  valtest8 <- as(
    matrix(c(8.12278783645280e+01, -3.24525171154812e-15, 26.5884231100835215,
            -3.24525171154812e-15, 4.39230297872591e+00, 0.0344711252408276,
             2.65884231100835e+01, 3.44711252408276e-02, 19.7018459306493092), 
           nrow = 3, byrow = TRUE), "dpoMatrix")
  expect_true(all.equal(res8, valtest8, check.attributes = FALSE, 
                        tolerance =1e-10))
})

## Doing autoscaling tests with glmer instead.

set.seed(1)
cbpp$var1 = runif(nrow(cbpp), 1e3, 1e5)
form <- cbind(incidence, size - incidence) ~  var1 + period + (1 | herd)
gfit1 <- glmer(form, control = glmerControl(autoscale = TRUE),
               data = cbpp, family = binomial)
gfit2 <- suppressWarnings(
  update(gfit1, control = glmerControl(autoscale = FALSE))
  )

test_that("glmer(): back transform matches similar model", {
  gres1 <- fixef.merMod(gfit1)
  og1 <- fixef.merMod(gfit2)
  expect_equal(gres1, og1, tolerance = 1e-5)
  
  ## using use.hessian=FALSE for comparability because Hessian is
  ## non-pos-def without autoscaling
  gres2 <- suppressWarnings(vcov.merMod(gfit1, use.hessian = FALSE))
  og2 <- suppressWarnings(vcov.merMod(gfit2, use.hessian = FALSE))
  expect_true(all.equal(gres2, og2, check.attributes = FALSE,
                        tolerance = 1e-4))
})


test_that("autoscale with a single predictor column (GH #1077)", {
  m0 <- lmer(Reaction ~ Days + (Days | Subject), sleepstudy)
  m1 <- update(m0, control = lmerControl(autoscale = TRUE))
  nd <- data.frame(Days = c(0, 9), Subject = "308")
  expect_equal(fixef(m1), fixef(m0), tolerance = 1e-6)
  expect_equal(coef(summary(m1)), coef(summary(m0)), tolerance = 1e-5)
  expect_equal(predict(m1, nd), predict(m0, nd), tolerance = 1e-6)
  expect_equal(simulate(m1, newdata = nd, seed = 1),
               simulate(m0, newdata = nd, seed = 1), tolerance = 1e-5)
})

test_that("autoscale with rank deficiency or without an intercept", {
  set.seed(20270101)
  dd <- transform(sleepstudy, x = runif(nrow(sleepstudy), 1, 100),
                  z = 0)
  forms <- list(
    ## rank-deficient (including an all-zero column)
    Reaction ~ Days + I(2 * Days) + x + z + (1 | Subject),
    ## no intercept
    Reaction ~ 0 + Days + (1 | Subject),
    Reaction ~ 0 + Days + x + (1 | Subject),
    ## intercept only
    Reaction ~ 1 + (1 | Subject))
  for (f in forms) {
    m0 <- suppressMessages(lmer(f, dd))
    m1 <- suppressMessages(update(m0, control = lmerControl(autoscale = TRUE)))
    expect_equal(fixef(m1), fixef(m0), tolerance = 1e-5)
    ## explicit methods: merDeriv (loaded by other tests) overrides vcov()
    v0 <- lme4:::vcov.merMod(m0)
    v1 <- lme4:::vcov.merMod(m1)
    expect_equal(as.matrix(v1), as.matrix(v0), tolerance = 1e-5)
    expect_equal(v1@factors$correlation, v0@factors$correlation,
                 tolerance = 1e-5)
    expect_equal(model.matrix(m1), model.matrix(m0), check.attributes = FALSE)
    expect_equal(predict(m1, dd[1:3, ]), predict(m0, dd[1:3, ]),
                 tolerance = 1e-5)
  }
})

test_that("autoscaled fits agree with unscaled fits in downstream methods", {
  set.seed(20270101)
  dd <- transform(sleepstudy, x = runif(nrow(sleepstudy), 1, 100))
  nd <- dd[c(1, 50, 100), ]
  same <- function(f, m1, m0, ..., tolerance = 1e-4)
    expect_equal(f(m1, ...), f(m0, ...), tolerance = tolerance)
  for (form in list(Reaction ~ Days + (1 | Subject),
                    Reaction ~ Days + x + (Days | Subject),
                    Reaction ~ 0 + Days + x + (1 | Subject))) {
    m0 <- lmer(form, dd)
    m1 <- update(m0, control = lmerControl(autoscale = TRUE))
    same(predict, m1, m0)
    same(predict, m1, m0, re.form = NA)
    same(predict, m1, m0, newdata = nd, re.form = NA)
    same(function(m, ...) predict(m, ...)$se.fit, m1, m0, se.fit = TRUE)
    same(function(m, ...) predict(m, ...)$se.fit, m1, m0,
         newdata = nd, se.fit = TRUE)
    same(simulate, m1, m0, seed = 1)
    ## setParams() warns that theta is not specified
    suppressWarnings(same(simulate, m1, m0, seed = 1,
                          newparams = list(beta = fixef(m0))))
    same(function(m) as.matrix(lme4:::vcov.merMod(m, full = TRUE)), m1, m0)
    same(function(m) fixef(refit(m, dd$Reaction + 10 * dd$Days)), m1, m0)
    same(function(m) suppressMessages(confint(m, parm = "beta_",
                                              quiet = TRUE)), m1, m0,
         tolerance = 1e-3)
  }
})

test_that("autoscaled glmer fits agree in downstream methods", {
  set.seed(20270101)
  cb <- transform(cbpp, v = runif(nrow(cbpp), 10, 100))
  m0 <- glmer(cbind(incidence, size - incidence) ~ v + (1 | herd),
              data = cb, family = binomial)
  m1 <- update(m0, control = glmerControl(autoscale = TRUE))
  expect_equal(predict(m1), predict(m0), tolerance = 1e-3)
  expect_equal(simulate(m1, seed = 1), simulate(m0, seed = 1),
               tolerance = 1e-3)
  y <- simulate(m0, seed = 2)[[1]]
  expect_equal(fixef(refit(m1, y)), fixef(refit(m0, y)), tolerance = 1e-3)
  s <- update(m1, start = list(theta = getME(m0, "theta"), fixef = fixef(m0)))
  expect_equal(fixef(s), fixef(m0), tolerance = 1e-3)
  ci <- function(m) suppressWarnings(suppressMessages(
    confint(m, parm = "beta_", quiet = TRUE)))
  expect_equal(ci(m1), ci(m0), tolerance = 1e-2)
})

test_that("getME(, 'unscaleMat') maps scaled quantities to the original scale", {
  m0 <- lmer(Reaction ~ Days + (1 | Subject), sleepstudy)
  m1 <- update(m0, control = lmerControl(autoscale = TRUE))
  M <- getME(m1, "unscaleMat")
  expect_equal(drop(M %*% getME(m1, "beta")), fixef(m0), tolerance = 1e-6)
  expect_equal(getME(m1, "X") %*% solve(M), getME(m0, "X"),
               check.attributes = FALSE)
  expect_equal(getME(m0, "unscaleMat"), diag(2), check.attributes = FALSE)
  expect_identical(dimnames(M), dimnames(getME(m0, "unscaleMat")))
})
