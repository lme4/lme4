(testLevel <- if (nzchar(s <- Sys.getenv("LME4_TEST_LEVEL"))) as.numeric(s) else 1)

## use old (<=3.5.2) sample() algorithm if necessary
if ("sample.kind" %in% names(formals(RNGkind)))
  suppressWarnings(RNGkind("Mersenne-Twister", "Inversion", "Rounding"))

L <- load(system.file("testdata", "lme-tst-fits.rda",
                      package="lme4", mustWork=TRUE))

nosingcheck_lmer <- lmerControl(check.conv.singular = "ignore")
nosingcheck_glmer <- glmerControl(check.conv.singular = "ignore")
## FIXME: should test for old R versions, skip reloading test data in that
## case?
fm0 <- fit_sleepstudy_0
fm1 <- fit_sleepstudy_1
fm2 <- fit_sleepstudy_2
gm1 <- fit_cbpp_1
gm2 <- fit_cbpp_2
gm3 <- fit_cbpp_3
## More objects to use in all contexts :
set.seed(101)
dNA <- data.frame(
    xfac= sample(letters[1:10], 100, replace=TRUE),
    xcov= runif(100),
    resp= rnorm(100))
dNA[sample(1:100, 10), "xcov"] <- NA

CI.boot <- function(fm, nsim=10, seed=101, ...) {
  suppressMessages(
    suppressWarnings(confint(fm, method="boot", nsim=nsim,
                             quiet=TRUE, seed=seed, ...))
  )
}

##
rSimple <- function(rep = 2, m.u = 2, kinds = c('fun', 'boring', 'meh')) {
  stopifnot(is.numeric(rep), rep >= 1,
            is.numeric(m.u), m.u >= 1,
            is.character(kinds), (nk <- length(kinds)) >= 1)
  nobs <- rep * m.u * nk
  data.frame(kind= rep(kinds, each=rep*m.u),
             unit = gl(m.u, 1, nobs), y = round(50*rnorm(nobs)))
}
d12 <- rSimple()

data("Pixel", package="nlme")
nPix <- nrow(Pixel)
fmPix <- lmer(pixel ~ day + I(day^2) + (day | Dog) + (1 | Side/Dog), data = Pixel)


test_that("summary", {
  ## test for multiple-correlation-warning bug and other 'correlation = *' variants
  ## Have 2 summary() versions, each with 3 print(.) ==> 6 x capture.output(.)
  sf.aa <- summary(fit_agridat_archbold)
  msg1 <- "Correlation.* not shown by default"
  ## message => *not* part of capture.*(.)
  expect_message(c1 <- capture.output(sf.aa), msg1)
                                        # correlation = NULL - default
  cF <- capture.output(print(sf.aa, correlation=FALSE))
  ## TODO? ensure the above gives *no* message/warning/error
  expect_identical(c1, cF)
  expect_message(
      cT <- capture.output(print(sf.aa, correlation=TRUE))
    , "Correlation.* could have been required in summary()")
  expect_identical(cF, cT[seq_along(cF)])
  sfT.aa <- summary(fit_agridat_archbold, correlation=TRUE)
  ## no message any more
  ## expect_message(cT2 <- capture.output(sfT.aa), msg1)
  ## expect_identical(cF, cT2)
  cT3 <- capture.output(print(sfT.aa, correlation=TRUE))
  expect_identical(cT, cT3)
  cF2 <- capture.output(print(sfT.aa, correlation=FALSE))
  expect_identical(cF, cF2)
})

test_that("lmer anova", {
  aa <- suppressMessages(anova(fm0,fm1))
  expect_that(aa, is_a("anova"))
  expect_equal(names(aa),
               c("npar", "AIC", "BIC", "logLik", "-2*log(L)", "Chisq", "Df",
                 "Pr(>Chisq)"))
  expect_warning(suppressMessages(do.call(anova,list(fm0,fm1))), "assigning generic names")
  ##
  dat <- data.frame(y = 1:5,
                    u = c(rep("A",2), rep("B",3)),
                    t = c(rep("A",3), rep("B",2)))
  datfun <- function(x) dat
  aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa <-  dat
  expect_is(stats::anova(lmer(y ~ u + (1 | t),
                              dat = aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa,
                              REML=FALSE),
                         lmer(y ~ 1 + (1 | t),
                              dat = aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa,
                              REML=FALSE)), "anova")
  expect_equal(rownames(stats::anova(lmer(y ~ u + (1 | t),
                                          dat = aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa,
                                          REML=FALSE),
                                     lmer(y ~ 1 + (1 | t),
                                          dat = aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa,
                                          REML=FALSE),
                                     model.names=c("a","b"))),
               c("b","a"))
  ff <- function(form) {
    lmer(form, dat=dat, REML=FALSE, control=nosingcheck_lmer)
  }
  expect_error(rownames(stats::anova(ff(y ~ u + (1 | t)),
                                     ff(y ~ 1 + (1 | t)),
                                     model.names=c("a","b","c"))),
               "different lengths")
  z <- 1
  ## output not tested (but shouldn't fail)
  ss <- stats::anova(lmer(y ~ u + (1 | t), data = datfun(z), REML=FALSE),
                     lmer(y ~ 1 + (1 | t), data = datfun(z), REML=FALSE))
  ##
  ## from Roger Mundry via Roman Lustrik
  full <- lmer(resp ~ xcov + (1|xfac), data=dNA)
  null <- lmer(resp ~  1   + (1|xfac), data=dNA)
  expect_error(anova(null,full),
               "models were not all fitted to the same size of dataset")
})

if (requireNamespace("merDeriv")) {
    test_that("summary with merDeriv", {
        library(merDeriv)
        cc <- capture.output(print(summary(fm1)))
        expect_true(any(grepl("Correlation of Fixed Effects", cc)))
        ## WARNING, this will detach package but may not undo
        ##  method loading ...
        detach("package:merDeriv")
    })
}


## Github issue #256  from Jonas Lindeløv -- issue is *not* specific for this dataset
test_that("Two models with subset() within lmer()", {
    full3 <- lmer(y ~ kind + (1|unit), subset(d12, kind != 'boring'), REML=FALSE)
    null3 <- update(full3, .~. - kind)
    op <- options(warn = 2) # no warnings!
    ano3 <- anova(full3, null3)## issue #256: had warning in data != data[[1]] : ...
    o3 <- capture.output(ano3) # now prints with only one 'Data:'
    expect_equal(1, grep("^Data:", o3))
    d12sub <- subset(d12, kind != 'boring')
    expect_is(full3s <- lmer(y ~ kind + (1|unit), d12sub, REML=FALSE), "lmerMod")
    expect_is(null3s <- update(full3s, .~. - kind), "lmerMod")
    expect_is(ano3s <- anova(full3s, null3s), "anova")
    expect_equal(ano3, ano3s, check.attributes=FALSE)
    options(op)
})



test_that("anova() of glmer+glm models", {
  dat <<- data.frame(y = 1:5,
                    u = c(rep("A",2), rep("B",3)),
                    t = c(rep("A",3), rep("B",2)))
  cs <- glmerControl(check.conv.singular = "ignore") ## ignore singular fits
  gm1 <- glmer(y~(1|u), data=dat[1:4,], family=poisson, control = cs)
  gm0 <- glm(y~1, data=dat[1:4,], family=poisson)
  gm2 <- glmer(y~(1|u), data=dat[1:4,], family=poisson,nAGQ=2, control = cs)
  aa <- anova(gm1,gm0)
  expect_equal(aa[2,"Chisq"],0)
  ## nAGQ>1 logLik is now commensurate with glm() (see
  ## misc/Gamma_GLMM/README_Gamma_GLMMs.md), so this should no longer error
  aa2 <- anova(gm2,gm0)
  expect_equal(aa2[2,"Chisq"],0)
})

  test_that("anova() of lmer+glm models", {
    dat2 <- dat
    set.seed(101)
    dat2$y <- rnorm(5)
    fm1 <- lmer(y~(1|u),data=dat2,REML=FALSE)
    fm0 <- lm(y~1,data=dat2)
    aa2 <- anova(fm1,fm0)
    expect_equal(aa2[2,"Chisq"],0)
    expect_warning(anova(fm1,type="III"),"additional arguments ignored")
  })

  test_that("set p-values to NA for equivalent models: #583", {
    fm0B <- fm0
    aa <- suppressMessages(anova(fm0B,fm0))
    expect_true(all(is.na(aa[["Pr(>Chisq)"]])))
  })

  test_that("warn when logLik decreases as npar increases: #1033", {
    m_small <- lmer(Reaction ~ Days + (1 | Subject), sleepstudy, REML = FALSE)
    ## m_worse is not nested with m_small, but its lower logLik suffices for testing
    m_worse <- lmer(Reaction ~ I(Days == 0) + I(Days == 1) + (1 | Subject),
                    sleepstudy, REML = FALSE)
    expect_warning(
      anova(m_small, m_worse),
      "m_worse has a lower logLik.*despite having 1 additional parameter.*if models are nested.*likelihood ratio tests\\)\\.$"
    )

    ## plural "parameters" and REML note when refit = FALSE on REML models
    m_small_reml <- update(m_small, REML = TRUE)
    m_worse_reml <- lmer(Reaction ~ I(Days == 0) + I(Days == 1) + I(Days == 2) + (1 | Subject),
                         sleepstudy, REML = TRUE)
    expect_warning(
      anova(m_small_reml, m_worse_reml, refit = FALSE),
      "m_worse_reml has a lower logLik.*despite having 2 additional parameters.*if models are nested.*REML-fitted"
    )

    ## multiple failing comparisons in a single anova() call
    m_good_big <- lmer(Reaction ~ Days + I(Days^2) + I(Days^3) + (1 | Subject),
                       sleepstudy, REML = FALSE)
    m_worse_big <- lmer(
      Reaction ~ I(Days == 0) + I(Days == 1) + I(Days == 2) + I(Days == 3) + I(Days == 4) + (1 | Subject),
      sleepstudy, REML = FALSE
    )
    expect_warning(
      anova(m_small, m_worse, m_good_big, m_worse_big),
      "m_worse has a lower logLik.*despite having 1 additional parameter; m_worse_big has a lower logLik.*despite having 2 additional parameters.*Check model convergences"
    )

    ## no warning for properly nested models or equal-npar comparisons (even if logLik drops)
    expect_no_warning(suppressMessages(anova(fm0, fm1)))
    m_eq_worse <- lmer(Reaction ~ I(Days == 0) + (1 | Subject),
                       sleepstudy, REML = FALSE)
    expect_no_warning(anova(m_small, m_eq_worse))
  })

  test_that("long names", {
    ## GH
    names(sleepstudy) <- c("Reaction", "Days", "Subject_xxxxxxxxxxxxxxxxxxxxxxxxxxx")
    fm1 <- lmer(Reaction ~ Days + (Days | Subject_xxxxxxxxxxxxxxxxxxxxxxxxxxx), sleepstudy)
    fm2 <- lmer(Reaction ~ Days + (Days || Subject_xxxxxxxxxxxxxxxxxxxxxxxxxxx), sleepstudy)
    expect_equal(length(attributes(suppressMessages(anova(fm1,fm2)))$heading),4)
  })

if (testLevel>1) {
  #context("bootMer confint()")
  set.seed(47)
  test_that("bootMer", {
    ## testing bug-fix for ordering of sd/cor components in sd/cor matrix with >2 rows
    dd <- expand.grid(A=factor(1:3), B=factor(1:10), rep=1:20)
    dd$y <- suppressMessages(simulate(~1 + (A|B),
                                      newdata=dd,
                                      newparams=list(beta=1,theta=rep(1,6),
                                                     sigma=1),
                                      family=gaussian,
                                      seed=101))[[1]]
    m1 <- lmer(y ~ 1 + (A|B), data=dd, control=lmerControl(calc.deriv=FALSE))
    ci <- CI.boot(m1, seed=101, signames = FALSE)
    ci2 <- CI.boot(m1, seed = 101, signames = FALSE)
    expect_equal(ci, ci2)
    ci_50 <- CI.boot(m1,level=0.5,seed=101)
    expect_true(all(ci_50[,"25 %"]>ci[,"2.5 %"]))
    expect_true(all(ci_50[,"75 %"]<ci[,"97.5 %"]))
    corvals <- ci[grep("^cor_", rownames(ci)),]
    expect_true(all(abs(corvals) <= 1))
    ## test bootMer with GLMM, multiple RE
    ci1 <- CI.boot(gm2, nsim=5, seed = 101)
    ci2  <- CI.boot(gm2, nsim=5, parm=3:6, seed = 101)
    ci2B <- CI.boot(gm2, nsim=5, parm="beta_", seed = 101)
    ## previously tested with nsim=5 vs nsim=3
    expect_true(nrow(ci2) == 4)
    expect_equal(ci2, ci2B)
    expect_equal(ci1[3:6,], ci2) ## , tolerance = 0.4)# 0.361
    ## bootMer with NA values
    ddNA <- dd
    ddNA$A[1:3] <- NA
    m2 <- update(m1, data=ddNA)
    ci3 <- CI.boot(m2, signames = FALSE)
    expect_equal(ci, ci3, tolerance=0.2)
    sleepstudyNA <- sleepstudy
    sleepstudyNA$Days[1:3] <- NA
    m4 <- update(fm2, data = sleepstudyNA,
                 control=lmerControl(check.conv.grad = .makeCC("warning",tol=4e-3)))
    expect_true(nrow(ci4 <- CI.boot(m4)) == 6) # could check more
    ##
    ## semipar bootstrapping
    m5 <- lmer(Yield ~ 1|Batch, Dyestuff)
    set.seed(1)
    suppressPackageStartupMessages(require(boot))
    boo01.sp <- bootMer(m5, fixef, nsim = 100, use.u = TRUE,
                        type = "semiparametric")
    expect_equal(sd(boo01.sp$t), 8.215586, tolerance = 1e-4)
    ## passing FUN to confint: Torbjørn Håkan Ergon
    testFun <- function(fit) fixef(fit)[1]
    expect_equal(c(unclass(
        suppressWarnings(confint(fm1, method="boot", FUN=testFun, nsim=10,
                                 quiet=TRUE)))),
        c(243.7551,256.9104),tolerance=1e-3)

    ## passing re.form to bootMer
    ## FUN <- function(.) predict(., type="response")
    fm3 <- lmer(strength ~ (1|batch/cask), Pastes)
    expect_is(bootMer(fm3, predict, nsim=3),"boot")
    expect_is(bootMer(fm3, predict, re.form=NULL, nsim=3),"boot")
    expect_is(bootMer(fm3, predict, re.form=~(1|batch)+(1|cask:batch), nsim=3),
              "boot")
    expect_is(b3 <- bootMer(fm3, predict, re.form=~(1|batch), nsim=3),
              "boot")

    FUN_name <- function(.) getME(.,"theta")
    FUN_noname <- function(.) unname(getME(.,"theta"))

    c_name <- suppressWarnings(
        confint(fm3, method="boot", FUN=FUN_name, nsim=3, seed=101))

    c_noname <- suppressWarnings(
        confint(fm3, method="boot", FUN=FUN_noname, nsim=3, seed=101))

    expect_equal(unname(c_name),unname(c_noname))

    ## example from @Mark
    ## bootstrapping etc. on GLMMs with scale
    ## SO 37466771:
    ## https://stackoverflow.com/questions/37466771/using-profile-and-boot-method-within-confint-option-with-glmer-model
    df2 <- data.frame(
        prop1 = c(0.46, 0.471, 0.458, 0.764, 0.742, 0.746,
                  0.569, 0.45,    0.491,    0.467, 0.464,
                  0.556, 0.584, 0.478, 0.456, 0.46, 0.493, 0.704, 0.693, 0.651),
        prop2 = c(0.458, 0.438, 0.453, 0.731, 0.738, 0.722, 0.613,
                  0.498, 0.452, 0.451, 0.447,
                  0.48, 0.576, 0.484, 0.473, 0.467, 0.467, 0.722, 0.707, 0.709),
        site = factor(rep(1:8,c(2,1,3,5,3,2,1,3))))

    gaussmodel <- glmer(prop2 ~ prop1 + (1|site),
                        data=df2, family=gaussian(link="logit"))

    ## parametric bootstrap:
    ## reference refreshed: gaussian fit via glmer() with a non-identity
    ## link now also gets the free-dispersion phi-profiling fix
    ## (previously Gamma-only), and disp_dof_correction=TRUE (now the
    ## default) applies an n-qEff degrees-of-freedom correction to sigma
    ## -- see misc/Gamma_GLMM/README_Gamma_GLMMs.md, Gamma_GLMM branch
    boot_res <- matrix(
      c(
        0, 0.034361786616178, -2.61757496650457, 3.73664214983603,
        0.00529946962093008, 0.0558814899485592, -1.82356951909793,
        5.09845277221458
      ), nrow = 4L, ncol = 2L,
      dimnames = list(c(".sig01", ".sigma", "(Intercept)", "prop1"),
                      c("2.5 %", "97.5 %"))
    )

    set.seed(101)
    bci <- suppressMessages(suppressWarnings(confint(gaussmodel,method="boot",nsim=10,quiet=TRUE)))
    expect_equal(bci, boot_res, tolerance=1e-5)

  })
} ## testLevel>1

test_that("change in deviance name for anova", {
    cc <- suppressMessages(capture.output(anova(fm0,fm1)))
    expect_identical(sum(grepl("deviance", cc)), 0L)
    expect_identical(sum(grepl("-2*log(L)", cc, fixed = TRUE)), 1L)
})

test_that("confint", {
  skip_on_cran()
  load(system.file("testdata", "gotway_hessianfly.rda", package = "lme4"))
  ## generated via:
  ## gotway_hessianfly_fit <- glmer(cbind(y, n-y) ~ gen + (1|block),
  ##              data=gotway.hessianfly, family=binomial,
  ##              control=glmerControl(check.nlev.gtreq.5="ignore"))
  ## gotway_hessianfly_prof <- profile(gotway_hessianfly_fit,which=1)
  ## save(list=ls(pattern="gotway"),file="gotway_hessianfly.rda")
  expect_equal(confint(gotway_hessianfly_prof)[1,1],0)
  ## FIXME: should add tests for {-1,1} bounds on correlations as well
  expect_equal(c(confint(fm1,method="Wald",parm="beta_")),
               c(232.301892,8.891041,270.508318,12.043531),
               tolerance=1e-5)
  ## Wald gives NA for theta values
  expect_true(all(is.na(confint(fm1,method="Wald",parm="theta_"))))

  ## check names
  ci1.p <- suppressWarnings(confint(fm1,quiet=TRUE))
  ci1.w <- confint(fm1,method="Wald")
  ci1.b <- CI.boot(fm1, nsim=2)
  expect_equal(dimnames(ci1.p),
               list(c(".sig01", ".sigma", "(Intercept)", "Days"),
                    c("2.5 %", "97.5 %")))
  expect_equal(dimnames(ci1.p),dimnames(ci1.w))
  expect_equal(dimnames(ci1.p),dimnames(ci1.b))
  ci1.p.n <- suppressWarnings(confint(fm1, quiet=TRUE, signames=FALSE))
  ci1.w.n <- confint(fm1, method="Wald", signames=FALSE)
  ci1.b.n <- CI.boot(fm1, nsim=2, signames=FALSE)
  expect_equal(dimnames(ci1.p.n),
               list(c("sd_(Intercept)|Subject", "sigma", "(Intercept)", "Days"),
                    c("2.5 %", "97.5 %")))
  expect_equal(dimnames(ci1.p.n),dimnames(ci1.w.n))
  expect_equal(dimnames(ci1.p.n),dimnames(ci1.b.n))
})

test_that("monotonic profile but bad spline",
{
  ## doesn't produce warnings on Solaris, or win-builder, or M1mac ...
  skip_on_os("windows")
  skip_on_os("solaris")
  skip_on_os("mac", arch = "aarch64")
  ## test case of slightly wonky (spline fit fails) but monotonic profiles:
  ##
  simfun <- function(J,n_j,g00,g10,g01,g11,sig2_0,sig01,sig2_1){
    N <- sum(rep(n_j,J))
    x <- rnorm(N)
    z <- rnorm(J)
    mu <- c(0,0)
    sig <- matrix(c(sig2_0,sig01,sig01,sig2_1),ncol=2)
    u   <- MASS::mvrnorm(J,mu=mu,Sigma=sig)
    b_0j <- g00 + g01*z + u[,1]
    b_1j <- g10 + g11*z + u[,2]
    y <- rep(b_0j,each=n_j)+rep(b_1j,each=n_j)*x + rnorm(N,0,sqrt(0.5))
    sim_data <- data.frame(Y=y,X=x,Z=rep(z,each=n_j),
                           group=rep(1:J,each=n_j))
  }
  set.seed(102)
  dat <- simfun(10,5,1,.3,.3,.3,(1/18),0,(1/18))
  fit <- lmer(Y~X+Z+X:Z+(X||group),data=dat,
              control = lmerControl(check.conv.singular = "ignore"))
  expect_warning(pp <- profile(fit,"theta_"), "non-monotonic profile")
  expect_warning(cc <- confint(pp),"falling back to linear interpolation")
  ## very small/unstable problem, needs large tolerance
  expect_equal(unname(cc[2,]), c(0, 0.509), tolerance=0.09) # "bobyqa" had 0.54276
})

test_that("confint with bad profile", {
  badprof <- readRDS(system.file("testdata","badprof.rds",
                                 package="lme4"))
  expect_warning(cc <- confint(badprof), "falling back to linear")
  expect_equal(cc,
               array(c(0, -1, 2.50856219044636, 48.8305727797906, NA, NA,
                       33.1204478717389, 1, 7.33374326592662, 68.7254711217912, -6.90462047196017, NA),
                     dim = c(6L, 2L),
                     dimnames = list(c(".sig01", ".sig02", ".sig03", ".sigma", "(Intercept)", "cYear"),
                                     c("2.5 %", "97.5 %"))),
               tolerance=1e-3)
})

test_that("monotone profile splines (GH #834)", {
  ## profile points for a correlation parameter: monotone, but the
  ## natural interpolating spline has a negative slope at one knot
  pp <- data.frame(
    .sig03 = c(-1, -0.9419788, -0.7712586, -0.5406735, -0.283924, -0.03107754,
               0.1966026, 0.4020445, 0.4467161, 0.4511833, 0.4958549,
               0.6916766, 0.8531035, 0.9558708, 1),
    .zeta = c(-5.537997, -3.829926, -2.803105, -2.110852, -1.540167, -1.03543,
              -0.5739137, -0.1114451, 0, 0.01221793, 0.1291381, 0.7508699,
              1.55595, 2.642026, 4.739299))
  form <- .zeta ~ .sig03
  isp <- splines::interpSpline(form, pp)
  expect_false(lme4:::isMonotoneSpline(isp))
  ## exact check agrees with a fine grid
  xx <- seq(-1, 1, length.out = 10001)
  expect_true(any(predict(isp, xx, deriv = 1)$y < 0))

  spl <- lme4:::profSplines(form, pp)
  expect_true(lme4:::isMonotoneSpline(spl$forward))
  expect_true(lme4:::isMonotoneSpline(spl$backward))
  expect_true(all(predict(spl$forward, xx, deriv = 1)$y >= 0))
  ## both splines interpolate the profile points
  expect_equal(lme4:::predy(spl$forward, pp$.sig03), pp$.zeta)
  expect_equal(lme4:::predy(spl$backward, pp$.zeta), pp$.sig03)
  ## CI stays inside [-1, 1]; backSpline() gave (-0.491, 1.172)
  ci <- lme4:::predy(spl$backward, qnorm(c(0.025, 0.975)))
  expect_equal(ci, c(-0.4788, 0.9026), tolerance = 1e-3)
  expect_true(all(abs(ci) < 1))

  ## well-behaved profiles keep the natural spline
  p0 <- profile(fm1, which = 1)
  expect_s3_class(attr(p0, "forward")[[1]], "npolySpline")
})

test_that("near-flat profile steps count as non-monotone", {
  ## .sig03 profile of 'f2' below as computed on macOS x86_64: the first
  ## two points are the same fit (.sig01 = 0), so the profile is flat
  ## there, but their zeta values differ by rounding error (exact tie on
  ## Linux). Either way there should be no monotone fallback.
  pp <- data.frame(
    .sig03 = c(-1, -0.436368102883447406, -0.037236366751181638,
               0.305483580634138552, 0.565706254340606285,
               0.746605195339861361, 0.863974827056775307,
               0.934273985257923489, 0.974980583988875327,
               0.989999999999999991, 1),
    .zeta = c(-2.90026877591850640, -2.90026877591850418,
              -2.65218789639033847, -2.21209794372775770,
              -1.82294162661934056, -1.46664704156102665,
              -1.13411151530026499, -0.82712965393363802,
              -0.53035075182900437, -0.34124420560930957, 0))
  expect_true(all(diff(pp$.zeta) > 0))
  form <- .zeta ~ .sig03
  expect_s3_class(lme4:::profSplines(form, pp)$backward, "error")
  pp$.zeta[2] <- pp$.zeta[1]
  expect_s3_class(lme4:::profSplines(form, pp)$backward, "error")
  ## a genuine (if small) step still gets the monotone fallback
  pp$.zeta[2] <- pp$.zeta[1] + 1e-6
  expect_false(inherits(lme4:::profSplines(form, pp)$backward, "error"))
})

test_that("profiling fixed effects uses the prior weights", {
  ## constant weights only rescale sigma: same fixed-effect profile
  fu <- lmer(Reaction ~ Days + (Days | Subject), sleepstudy)
  f2 <- lmer(Reaction ~ Days + (Days | Subject), sleepstudy,
             weights = rep(2, nrow(sleepstudy)))
  expect_equal(confint(f2, parm = "beta_", quiet = TRUE),
               confint(fu, parm = "beta_", quiet = TRUE), tolerance = 1e-5)
  ## varying weights: zeta at each profiled intercept value equals the
  ## signed root deviance difference of a refit with the intercept fixed
  ## through an offset
  set.seed(101)
  d <- sleepstudy
  d$w <- runif(nrow(d), 0.5, 2)
  fw <- lmer(Reaction ~ Days + (Days | Subject), d, weights = w, REML = FALSE)
  pr <- profile(fw, which = "(Intercept)")
  pr <- pr[pr$.par == "(Intercept)", ]
  b <- pr[["(Intercept)"]][c(2, nrow(pr) - 1)]
  zeta <- vapply(b, function(bb) {
    fo <- lmer(Reaction ~ 0 + Days + (Days | Subject), d, weights = w,
               REML = FALSE, offset = rep(bb, nrow(d)))
    sign(bb - fixef(fw)[[1]]) * sqrt(deviance(fo) - deviance(fw))
  }, 0)
  expect_equal(pr$.zeta[c(2, nrow(pr) - 1)], zeta, tolerance = 1e-4)
})

if (testLevel>1) {
## slow (~40 s): profiling the correlation
test_that("confint.thpr uses the right bounds for a subset of parameters", {
  ## sd (lower 0, upper Inf) and correlation (lower -1, upper 1);
  ## a very high level runs past the profile, so NA limits are
  ## replaced by the parameter's bounds
  p <- profile(fm2, which = c(1, 3))
  lev <- 0.99999
  ci_all <- confint(p, level = lev)
  ci_cor <- confint(p, parm = ".sig03", level = lev)
  expect_equal(ci_cor[".sig03", 2], 1)
  expect_equal(ci_cor[".sig03", ], ci_all[".sig03", ])
  expect_equal(confint(p, parm = 2, level = lev), ci_cor)
})
} ## testLevel>1

test_that("profiling correlations near or on the boundary", {
  ctrl <- lmerControl(check.conv.singular = "ignore")
  ## estimate above 1/1.01, so the default first step (1.01 times the
  ## estimate) would fall outside [-1, 1]
  set.seed(20261010)
  dd <- data.frame(g = factor(rep(1:30, each = 20)), x = rnorm(600))
  dd$y <- simulate(~ x + (x | g), newdata = dd, family = gaussian,
                   newparams = list(beta = c(0, 1),
                                    theta = c(1, 0.995, 0.05), sigma = 1),
                   seed = 3)[[1]]
  fit <- lmer(y ~ x + (x | g), dd, control = ctrl)
  expect_gt(attr(VarCorr(fit)$g, "correlation")[1, 2], 1/1.01)
  p <- profile(fit, which = 3)
  pts <- p$.sig03[p$.par == ".sig03"]
  expect_gt(length(pts), 5)
  expect_true(all(abs(pts) <= 1))
  ci <- confint(p)
  expect_true(ci[1, 1] > 0.85 && ci[1, 1] < 0.97)
  expect_equal(ci[1, 2], 1)

  ## estimate exactly on the boundary, with both sds positive
  set.seed(101)
  d2 <- data.frame(g = factor(rep(1:6, each = 5)), x = rnorm(30))
  d2$y <- rnorm(30) + rep(rnorm(6), each = 5) * (1 + d2$x)
  f2 <- lmer(y ~ x + (x | g), d2, control = ctrl)
  th <- getME(f2, "theta")
  skip_if_not(th[3] == 0 && th[2] != 0, "correlation estimate not on boundary")
  ## the profile is flat for strongly negative correlations, so it is not
  ## strictly monotone and confint() falls back to linear interpolation
  expect_warning(p2 <- profile(f2, which = 3), "non-monotonic profile")
  ci2 <- suppressWarnings(confint(p2))
  expect_true(ci2[1, 1] > 0 && ci2[1, 1] < 1)
  expect_equal(ci2[1, 2], 1)
})

test_that("refit", {
  s1 <- simulate(fm1)
  expect_is(refit(fm1,s1), "merMod")
  s2 <- simulate(fm1,2)
  expect_error(refit(fm1,s2), "refit not implemented .* lists")
  data(Orthodont,package = "nlme")
  fmOrth <- fm <- lmer(distance ~ I(age - 11) + (I(age - 11) | Subject),
                       data = Orthodont)
  expect_equal(s1 <- simulate(fm,newdata = Orthodont,seed = 101),
               s2 <- simulate(fm,seed = 101))


  ## works *without* offset ...
  m5 <- glmer(round(Reaction) ~ Days + (1|Subject),
              data = sleepstudy, family=poisson,
              offset=rep(0,nrow(sleepstudy)))
  m5R <- refit(m5)
  ## lots of fussy details make expect_equal() on the whole object difficult
  expect_equal(coef(m5),coef(m5R),tolerance=3e-6)
  expect_equal(VarCorr(m5),VarCorr(m5R),tolerance=1e-6)
  expect_equal(logLik(m5),logLik(m5R))
})

test_that("refit GLMM with multiple RE no length-mismatch warning (GH #975)", {
  ## upper bound vector was not extended for fixed effects when n_RE > 1,
  ## causing recycling warning in checkConv when n_beta %% n_theta != 0
  cbpp2 <- transform(cbpp, prop = incidence/size, obs = factor(seq(nrow(cbpp))))
  m <- glmer(prop ~ herd + (1|period) + (1|obs), weights = size,
             family = binomial, data = cbpp2,
             control = glmerControl(calc.derivs = FALSE))
  expect_no_warning(refit(m, newresp = cbpp2$prop),
                    message = "not a multiple")
})

if (testLevel>1) {
  #context("predict method")
  test_that("predict", {
    ## when running via source(), cbpp has been corrupted at this point
    ## (replaced by a single empty factor obs()
    d1 <- expand.grid(period = unique(cbpp$period), herd = unique(cbpp$herd))
    d2 <- data.frame(period = "1", herd = unique(cbpp$herd))
    d3 <- expand.grid(period = as.character(1:3),
                      herd = unique(cbpp$herd))
    p0 <- predict(gm1)
    p1 <- predict(gm1,d1)
    p2 <- predict(gm1,d2)
    p3 <- predict(gm1,d3)
    expect_equal(p0[1], p1[1])
    expect_equal(p0[1], p2[1])
    expect_equal(p0[1], p3[1])
    expect_error(predict(gm1, ReForm=NA))
    ## matrix-valued predictors: Github #201 from Fabian S.
    sleepstudy$X <- cbind(1, sleepstudy$Days)
    m <- lmer(Reaction ~ -1 + X  + (Days | Subject), sleepstudy)
    pm <- predict(m, newdata=sleepstudy)
    expect_is(pm, "numeric")
    expect_equal(quantile(pm, names = FALSE),
                 c(211.0108, 260.9496, 296.873, 328.6378, 458.1584), tol=1e-5)
    op <- options(warn = 2) # there should be no warnings!
    if (require("MEMSS",quietly=TRUE)) {
      ## test spurious warning with factor as response variable
      data("Orthodont", package = "MEMSS") # (differently "coded" from the 'default' "nlme" one)
      silly <- glmer(Sex ~ distance + (1|Subject),
                     data = Orthodont, family = binomial)
      sillypred <- data.frame(distance = c(20, 25))
      ps <- predict(silly, sillypred, re.form=NA, type = "response")
      expect_is(ps, "numeric")
      expect_equal(unname(ps), c(0.999989632, 0.999997201), tolerance=1e-6)
      detach("package:MEMSS")
    }
    ## a case with interactions (failed in one temporary version):
    expect_warning(fmPixS <<- update(fmPix, .~. + Side),
                   "nearly unidentifiable|unable to evaluate scaled gradient|failed to converge")
    ## (1|2|3); 2 and 3 seen (as Error??) on CRAN's Windows 32bit
    options(op)

    set.seed(1); ii <- sample(nrow(Pixel), 16)
    expect_equal(predict(fmPix,  newdata = Pixel[ii,]), fitted(fmPix )[ii])
    expect_equal(predict(fmPixS, newdata = Pixel[ii,]), fitted(fmPixS)[ii])

    set.seed(7); n <- 100; y <- rnorm(n)
    dd <- data.frame(id = factor(sample(10, n, replace = TRUE)),
                     x1 = 1, y = y, x2 = rnorm(n, mean = sign(y)))
    expect_message(m <- lmer(y ~ x1 + x2 + (1 | id), data = dd),
                   "fixed-effect model matrix is rank deficient")
    expect_is(summary(m),"summary.merMod")
    ii <- sample(n, 16)
    expect_equal(predict(m, newdata = dd[ii,]), fitted(m)[ii])
    ## predict(*, new..) gave Error in X %*% fixef(object) - now also drops col.

    ## predict(*, new..) with NA in data {and non-simple model}, issue #246:
    m1 <- lmer(Reaction ~ Days + (Days|Subject), sleepstudy)
    sleepst.NA <- sleepstudy ; sleepst.NA$Days[2] <- NA
    m2 <- update(fm1, data = sleepst.NA)
    ## maybe tricky for evaluation; fm1 was defined elsewhere, so data
    expect_equal(length(predict(m2, sleepst.NA[1:4,])),4)

    ## Wrong 'b' constructed in mkNewReTrms() -- issue #257
    data(Orthodont,package="nlme")
    Orthodont <- within(Orthodont, nsex <- as.numeric(Sex == "Male"))
    m3 <- lmer(distance ~ age + (age|Subject) + (0 + Sex |Subject),
               data=Orthodont,
               control=lmerControl(check.conv.hess="ignore",
                                   check.conv.grad="ignore"))
    m4 <- lmer(distance ~ age + (age|Subject) + (0 + nsex|Subject), data=Orthodont)
    expect_equal(p3 <- predict(m3, Orthodont), fitted(m3), tolerance=1e-14)
    expect_equal(p4 <- predict(m4, Orthodont), fitted(m4), tolerance=1e-14)

    ## related to GH #275 (*passes*),
    ss <- sleepstudy
    set.seed(1)
    ss$noiseChar <- ifelse(runif(nrow(sleepstudy)) > 0.8, "Yes", "No")
    ss$noiseFactor <- factor(ss$noiseChar)
    fm4 <- lmer(Reaction ~ Days + noiseChar + (Days | Subject), ss)
    expect_equal(predict(fm4, newdata = model.frame(fm4)[2:3, ])[2],
                 predict(fm4, newdata = model.frame(fm4)[3, ]))
    fm3 <- lmer(Reaction ~ Days + noiseFactor + (Days | Subject), ss)
    expect_equal(predict(fm3, newdata = model.frame(fm3)[2:3, ])[2],
                 predict(fm3, newdata = model.frame(fm3)[3, ]))

    ## complex-basis functions in RANDOM effect
    fm5 <- lmer(Reaction~Days+(poly(Days,2)|Subject),sleepstudy)
    expect_equal(predict(fm5,sleepstudy[1,]),fitted(fm5)[1])
    ## complex-basis functions in FIXED effect
    fm6 <- lmer(Reaction~poly(Days,2)+(1|Subject),sleepstudy)
    expect_equal(predict(fm6,sleepstudy[1,]),fitted(fm6)[1])

    ## GH #414: no warning about dropping contrasts on random effects
    op <- options(warn = 2) # there should be no warnings!
    set.seed(1)
    dat <- data.frame(
        fac = factor(rep(c("a", "b"), 100)),
        grp = rep(1:25, each = 4))
    dat$y <- 0
    contr <- 0.5 * contr.sum(2)
    rownames(contr) <- c("a", "b")
    colnames(contr) <- "a"
    contrasts(dat$fac) <- contr
    m1_contr <- lmer(y~fac+(fac|grp),dat)
    pp <- predict(m1_contr,newdata=dat)
    options(op)

  })

  ## testLevel>1
  test_that("simulate", {
    ## simulate() will look for data in environment of formula, find
    ##   unmodified version of cbpp -- need to re-add observation-level factor.
    ## ee is .GlobalEnv; ee$cbpp$obs<-... would create a corrupted list in
    ## .GlobalEnv shadowing lme4's cbpp, breaking later tests.
    ## Fix: assign a proper data frame with obs added, restore on exit.
    ee <- environment(formula(gm2))
    on.exit(rm(list = intersect("cbpp", ls(envir = ee)), envir = ee),
            add = TRUE)
    ee$cbpp <- transform(cbpp, obs = factor(seq(nrow(cbpp))))
    expect_is(simulate(gm2), "data.frame")
    p1 <- simulate(gm2, re.form = NULL, seed = 101)
    p2 <- simulate(gm2, re.form = ~0, seed = 101)
    p3 <- simulate(gm2, re.form = NA, seed = 101)
    p4 <- simulate(gm2, re.form = NULL, seed = 101)
    ## p5 was: sim with ReForm
    p6 <- simulate(gm2, re.form = NA, seed = 101)
    ## p7 was: sim with ReForm
    p8 <- simulate(gm2, re.form = ~0, seed = 101)
    p9 <- simulate(gm2, re.form = NA, seed = 101)
    p10 <- simulate(gm2,use.u = FALSE, seed = 101)
    p11 <- simulate(gm2,use.u = TRUE, seed = 101)
    ## minimal check of content:
    expect_identical(colSums(p1[,1]), c(incidence =  95, 747))
    expect_identical(colSums(p2[,1]), c(incidence = 109, 733))
    ## equivalences:
    ## group ~0:
    expect_equal(p2,p3)
    expect_equal(p2,p6)
    expect_equal(p2,p8)
    expect_equal(p2,p9)
    expect_equal(p2,p10)
    ## group 1:
    expect_equal(p1,p4)
    expect_equal(p1,p11)
    expect_error(simulate(gm2,use.u = TRUE, re.form = NA), "should specify only one")
    ##
    ## hack: test with three REs
    p1 <- lmer(diameter ~ (1|plate) + (1|plate) + (1|sample), Penicillin,
               control = lmerControl(check.conv.hess = "ignore",
                                     check.conv.grad = "ignore"))
    expect_is(sp1 <- simulate(p1, seed=123), "data.frame")
    expect_identical(dim(sp1), c(nrow(Penicillin), 1L))
    expect_equal(fivenum(sp1[,1]),
                 c(20.864, 22.587, 23.616, 24.756, 28.599), tolerance=0.01)
    ## Pixel example

    expect_identical(dim(simulate(fmPixS)), c(nPix, 1L))
    expect_identical(dim(simulate(fmPix )), c(nPix, 1L))

    ## simulation with newdata smaller/larger different from original
    fm <- lmer(diameter ~ 1 + (1|plate) + (1|sample), Penicillin)
    expect_is(simulate(fm,newdata=Penicillin[1:10,],allow.new.levels=TRUE),"data.frame")
    expect_is(simulate(fm,newdata=do.call(rbind,replicate(4,Penicillin,simplify=FALSE))),"data.frame")

    ## negative binomial sims
    set.seed(101)
    dd <- data.frame(f=factor(rep(1:10,each=20)),
                     x=runif(200),
                     y=rnbinom(200,size=2,mu=2))
    g1 <- glmer.nb(y ~ x + (1|f), data=dd)
    th.g1 <- getME(g1, "glmer.nb.theta")
    ## changed to setting seed internally
    ts1 <- table(s1 <- simulate(g1,seed=101)[,1])
    ## ts1B <- table(s1 <- simulate(g1,seed=101)[,1])
    expect_equal(fixef(g1),
                 c("(Intercept)" = 0.630067, x = -0.0167248),
                 tolerance = 1e-4)
    ## ?? Travis is getting hung up here/ignoring tolerance spec??
    expect_equal(th.g1, 2.013, tolerance = 1e-4)
    expect_equal(th.g1, g1@call$family[["theta"]])# <- important for pkg{effects} eval(<call>)
    expect_identical(sum(s1), 413)
    expect_identical(as.vector(ts1[as.character(0:5)]),
                     ##                     c(51L, 54L, 36L, 21L, 14L, 9L))
                     c(49L,56L,32L,25L,11L,9L))

    ## de novo NB simulation ...
    s2 <- simulate(~x + (1|f),seed=101,
                   family=MASS::negative.binomial(theta=th.g1),
                   newparams=getME(g1,c("theta","beta")),
                   newdata=dd)[,1]
    expect_equal(s1,s2)

    ## Simulate with newdata with *new* RE levels:
    d <- sleepstudy[-1] # droping the response ("Reaction")
    ## d$Subject <- factor(rep(1:18, each=10))
    ## Add 18 new subjects:
    d <- rbind(d, d)
    d$Subject <- factor(rep(1:36, each=10))
    d$simulated <- simulate(fm1, seed=1, newdata = d,
                            re.form=NULL,
                            allow.new.levels = TRUE)[,1]
    expect_equal(mean(d$simulated), 299.9384608)

    ## Simulate with weights:

    newdata <- with(cbpp, expand.grid(period=unique(period),
                                      herd=unique(herd)))
    ss <- simulate(gm1, newdata=newdata[1:3,],
                   weights=20, seed=101)[[1]]
    expect_equal(ss,
                 matrix(c(4,2,0,16,18,20),nrow=3,
                        dimnames=list(NULL,c("incidence",""))))
    ss <- simulate(gm3, newdata=newdata[1:3,],
                   weights=20, seed=101)[[1]]
    expect_equal(ss,c(0.2,0.1,0.0))
    ss <- simulate(gm1, newdata=newdata[1,],
                   weights=20, seed=101)[[1]]
    expect_equal(unname(ss),matrix(c(4,16),nrow=1))

    ## simulate Gamma, from function and de novo
    set.seed(102)
    dd <- data.frame(x=rep(seq(-2,2,length=15),10),
                     f=factor(rep(1:10,each=15)))
    u <- rnorm(10)
    dd$y <- with(dd,
                 rgamma(nrow(dd),shape=2,
                        scale=exp(2+1*x+u[as.numeric(f)])/2))
    g1 <- glmer(y~x+(1|f),family=Gamma(link="log"),dd)
    s1 <- simulate(g1,seed=101)
    s2 <- suppressMessages(simulate(~x+(1|f), family=Gamma(link="log"),
                                    seed=101,
                                    newdata=dd,
                                    newparams=getME(g1,c("theta","beta","sigma"))))
    expect_equal(s1, s2)
    dd$y2 <- s2[[1]]
    g2 <- glmer(y2~x+(1|f), family=Gamma(link="log"),dd)
    ## reference refreshed: getME(g1, "sigma") now reports the correct
    ## dispersion (fixing a bug where sigma() for Gamma GLMMs used a
    ## generic pwrss/n formula inconsistent with the phi actually
    ## converged to internally), and again for disp_dof_correction=TRUE
    ## (now the default), which applies an n-qEff degrees-of-freedom
    ## correction on top -- see misc/Gamma_GLMM/README_Gamma_GLMMs.md,
    ## Gamma_GLMM branch -- so the simulated y2 (and hence g2) shifts too
    ## platform differences (BLAS, 32-bit) reach ~1e-6; switching optimizer
    ## moves the estimates by ~1e-5
    expect_equal(fixef(g2), tolerance = 1e-5,
                 c(`(Intercept)` = 2.97872455138837, x = 1.05320649158952))
##                 c("(Intercept)" = 2.81887136759369, x= 1.06543222163626))

    ## simulate with re.form = NULL and derived/offset components in formula
    fm7 <- lmer(Reaction ~ Days + offset(Days) + (1|Subject), sleepstudy)
    s7 <- simulate(fm7, seed = 101, re.form = NULL)
    ## thought this would break but it doesn't ???
    f_wrap <- function() { Reaction ~ Days + offset(Days) + (1|Subject) }
    fm8 <- lmer(f_wrap(), sleepstudy)
    s8 <- simulate(fm8, seed = 101, re.form = NULL)
    expect_identical(s7, s8)

    ## harder: insert NA values in the offset and see if it handles this OK??

  })

  #context("misc")
  test_that("misc", {
    expect_equal(df.residual(fm1),176)
    if (suppressWarnings(require(ggplot2))) {
      ## ggplot calls sample() [for silly start-up messages
      ## throws warning because we're using backward-compatible RNGkind
      expect_is(fortify.merMod(fm1), "data.frame")
      expect_is(fortify.merMod(gm1), "data.frame")
    }
    expect_is(as.data.frame(VarCorr(fm1)), "data.frame")
  })
} ## testLevel>1

#context("plot")
test_that("plot", {
  ## test getData() within plot function: reported by Dieter Menne
  doFit <- function(){
    data(Orthodont,package = "nlme")
    data1 <- Orthodont
    lmer(distance ~ age + (age|Subject), data = data1)
  }
  data(Orthodont, package = "nlme")
  fm0 <- lmer(distance ~ age + (age|Subject), data = Orthodont)
  expect_is(plot(fm0), "trellis")
  suppressWarnings(rm("Orthodont"))
  fm <- doFit()
  pp <- plot(fm, resid(., scaled = TRUE) ~ fitted(.) | Sex, abline = 0)
  expect_is(pp, "trellis")

  ## test qqmath/getIDLabels()
  expect_is(q1 <- lattice::qqmath(fm,id=0.05),"trellis")
})

## GH#808: getData.merMod should give informative errors when the data object
## cannot be retrieved from the formula environment
test_that("getData gives informative errors (GH#808)", {
  form <- Reaction ~ Days + (1|Subject)

  ## case 1: data name not found (object lives only in the function's local env)
  fit_notfound <- local({
    dd <- sleepstudy
    lmer(form, data = dd)
  })
  expect_error(getData(fit_notfound),
               "not found.*re-load it into the current environment",
               perl = TRUE)

  ## case 2: name resolves to wrong type (shadows a built-in, e.g. 'data')
  fit_masked <- local({
    data <- sleepstudy          # shadows utils::data
    lmer(form, data = data)
  })
  expect_error(getData(fit_masked),
               "is not a data frame or matrix.*masked by a built-in",
               perl = TRUE)
})

test_that("plot (continued)", {

  cake2 <- transform(cake,replicate=as.numeric(replicate),
                     recipe=as.numeric(recipe))
  fm2 <- lmer(angle ~ recipe + temp        +
                (1|recipe:replicate), cake2, REML= FALSE)
  expect_is(lattice::qqmath(fm2, id=0.05), "trellis")
  expect_is(lattice::qqmath(fm2, id=0.05, idLabels=~recipe), "trellis")
  expect_warning(lattice::qqmath(fm2, 0.05, ~recipe), "please specify")
  expect_warning(lattice::qqmath(fm2, 0.05),          "please specify")
})

#context("misc")
test_that("summary", {
  ## test that family() works when $family element is weird
  ## FIXME: is convergence warning here a false positive?
  gnb <- suppressWarnings(glmer(TICKS~1+(1|BROOD),
                                family=MASS::negative.binomial(theta=2),
                                data=grouseticks))
  expect_is(family(gnb),"family")
})

test_that("profile with switched optimizer does not warn (GH #913)", {
    ## fm1 was fit with the default optimizer (nloptwrap); profiling with a
    ## different optimizer must not pass nloptwrap's stored control args (e.g.
    ## 'print_level') to the new optimizer, which would warn "unused control
    ## arguments ignored".
    expect_no_warning(profile(fm1, which = 1, optimizer = "bobyqa"),
                      message = "unused control arguments")
})


if (testLevel>1) {
  #context("profile")
  test_that("profile", {
    ## FIXME: can we deal with convergence warning messages here ... ?
    ## fit profile on default sd/cor scale ...
    p1 <- suppressWarnings(profile(fm1,which="theta_"))
    ## and now on var/cov scale ...
    p2 <- suppressWarnings(profile(fm1,which="theta_",
                                   prof.scale="varcov"))
    ## because there are no correlations, squaring the sd results
    ## gives the same result as profiling on the variance scale
    ## in the first place
    expect_equal(confint(p1)^2,confint(p2),
                 tolerance=1e-5)
    ## or via built-in varianceProf() function
    expect_equal(unname(confint(varianceProf(p1))),
                 unname(confint(p2)),
                 tolerance=1e-5)
    s_inds <- c(1,2,4) ## variance terms
    p3 <- profile(fm2, which=s_inds)
    p4 <- suppressWarnings(profile(fm2,
                                   which = "theta_",
                                   prof.scale="varcov",
                                   signames=FALSE))
    ## compare only for sd/var components, not corr component
    ## FAILS on r-patched-solaris-x86 2018-03-30 ???
    ##    2/6 mismatches (average diff: 4.62)
    ##    [1] 207 - 216 == -9.23697
    ##    [4] 1422 - 1422 == -0.00301

    if (Sys.info()["sysname"] != "SunOS") {
      expect_equal(unname(confint(p3)^2),
                   unname(confint(p4)[s_inds,]),
                   tolerance=5e-3)
    }

    ## check naming convention properly adjusted
    expect_equal(as.character(unique(p4$.par)),
                 c("var_(Intercept)|Subject", 
                   "var_Days|Subject",
                   "cov_Days.(Intercept)|Subject", "sigma"))
  })

  test_that("profile name/value order consistency",
             ## can use parallel comp since testLevel > 1, won't
             ##  be tried on CRAN
             ## use snow instead of multicore for Windows safety
  {
    ## GitHub actions complains about >2 cores ...
    pp <- profile(fm2, parallel = "snow", ncpus = 2,
                  signames = FALSE)
    ci_pp <- confint(pp)
    expect_all_true(abs(ci_pp["cor_Days.(Intercept)|Subject",]) < 1)

    ci_bb <- suppressWarnings(
      suppressMessages(
        confint(fm2, method = "boot", nsim = 10, signames = FALSE)
      ))
    expect_all_true(abs(ci_bb["cor_Days.(Intercept)|Subject",]) <= 1)
  })
    
  test_that("densityplot is robust", {
    p <- readRDS(system.file("testdata","harmel_profile.rds",
                             package="lme4"))
    expect_warning(lattice::densityplot(p),
                   "unreliable profiles for some variables")
  })

  

} ## testLevel>1

#context("model.frame")
test_that("model.frame", {
  ## non-syntactic names
  d <- sleepstudy
  names(d)[1] <- "Reaction Time"
  ee <- function(m,nm) {
    expect_equal(names(model.frame(m, fixed.only=TRUE)),nm)
  }
  m <- lmer(Reaction ~ 1 + (1 | Subject), sleepstudy)
  ee(m,"Reaction")
  m2 <- lmer(Reaction ~ Days + (1 | Subject), sleepstudy)
  ee(m2,c("Reaction","Days"))
  m3 <- lmer(`Reaction Time` ~ Days + (1 | Subject), d)
  ee(m3, c("Reaction Time","Days"))
  m4 <- lmer(Reaction ~ log(1+Days) + (1 | Subject), sleepstudy)
  ee(m4, c("Reaction","log(1 + Days)"))
})


#context("influence measures")

d <- as.data.frame(ChickWeight)
colnames(d) <- c("y", "x", "subj", "tx")
dNAs <- d
dNAs$y[c(1, 3, 5)] <- NA
fitNAs <- lmer(y ~ tx*x + (x | subj), data = dNAs,
               na.action=na.exclude)

test_that("influence/hatvalues works", {
  ifm1 <- influence(fm1, do.coef=FALSE)
  expect_equal(unname(head(ifm1$hat)),
               c(0.107483311203734, 0.102096105816528,
                 0.0980557017761242, 0.0953620990825215,
                 0.0940152977357202, 0.0940152977357202),
               tolerance=1e-6)
  expect_equal(nrow(dNAs),length(hatvalues(fitNAs)))
})

test_that("binomial GLMM hatvalues use the working weights", {
  parts <- getME(gm1, c("X", "Z", "Lambda"))
  design <- as.matrix(cbind(parts$Z %*% parts$Lambda, parts$X))
  weighted_design <- design * sqrt(weights(gm1, type = "working"))
  penalty <- diag(c(rep(1, ncol(parts$Z)), rep(0, ncol(parts$X))))
  expected <- weighted_design %*%
    solve(crossprod(weighted_design) + penalty, t(weighted_design))

  expect_no_warning(hat <- hatvalues(gm1))
  expect_equal(unname(hat), unname(diag(expected)), tolerance = 1e-8)
  expect_no_warning(full_hat <- hatvalues(gm1, fullHatMatrix = TRUE))
  expect_equal(unname(as.matrix(full_hat)), unname(expected), tolerance = 1e-8)
})

test_that("influence OK with tibbles", {
  if (requireNamespace("tibble")) {
    ## make small data set/example so influence() isn't too slow ...
    ss <- tibble::as_tibble(sleepstudy[1:60,])
    smallfit <- lmer(Reaction ~ 1 + (1 | Subject),
                     data = ss)
    i1 <- influence(smallfit, ncpus = 1)
    expect_equal(head(i1[["fixed.effects[-case]"]]),
                 structure(c(286.35044481665, 286.179896199062,
                             286.327301507498, 285.014692121823,
                             284.36060419176, 283.297551183126),
                           dim = c(6L, 1L),
                           dimnames = list(c("1", "2", "3", "4", "5", "6"),
                                           "(Intercept)")),
                 tolerance = 1e-6)
  }
})

test_that("rstudent", {
  rfm1 <- rstudent(fm1)
  expect_equal(unname(head(rfm1)),
               c(-1.45598270922089, -1.49664543508657, -2.11747425025103,
                 -0.0729690066951975, 0.772716397142335, 2.37859408861768),
               tolerance=1e-6)
  expect_equal(nrow(dNAs),length(rstudent(fitNAs)))
})

test_that("cooks distance", {
  expect_equal(
      unname(head(cooks.distance(fm1))),
      c(0.127645976734753, 0.127346548123793, 0.243724627125036, 0.000280638917214881,
        0.0309804642689636, 0.293554225380831),
      tolerance=1e-6)
  expect_equal(nrow(dNAs),length(cooks.distance(fitNAs)))
})

test_that("cooks distance on subject-level influence", {
  ifm1S <- influence(fm1, "Subject", ncpus=1)
  expect_equal(
      unname(head(cooks.distance(ifm1S),2)),
      c(0.33921460279262, 0.290309061006305),
      tolerance = 1e-6)
})

test_that("cooks distance on glmer models", {
  skip_on_cran()
  inf <- influence(gm1)
  inf.h <- influence(gm1, "herd", ncpus=1)
  ## each value comes from a refit, so it carries the optimizer's convergence
  ## error: values differ by ~5e-5 (relative) between BLAS implementations
  cook <- cooks.distance(inf)
  expect_equal(unname(head(cook, 3)),
               c(0.0524063139071626, 0.0396850631091166, 0.246678190526733),
               tolerance = 1e-4)
  cook.h <- cooks.distance(inf.h)
  expect_equal(unname(head(cook.h, 3)),
               c(0.251033719710455, 0.00519895610205458, 0.101113708827459),
               tolerance = 1e-4)
})

## tweaked example so estimated var = 0
zerodat <- data.frame(x=seq(0,1,length.out=120),
                      f=rep(1:3,each=40))
zerodat$y1 <- simulate(~x+(1|f),
                       family=gaussian,
                       seed=102,
                       newparams=list(beta=c(1,1),
                                      theta=c(0.001),
                                      sigma=1),
                       newdata=zerodat)[[1]]
zerodat$y2 <- simulate(~x+(1|f),
                       family=poisson,
                       seed=102,
                       newparams=list(beta=c(1,1),
                                      theta=c(0.001)),
                       newdata=zerodat)[[1]]

test_that("rstudent matches for zero-var cases",
{

  skip_if(getRversion() < "4.6.0") ## methods have changed to match r-devel
  lmer_zero <- lmer(y1~x+(1|f), data=zerodat, control = nosingcheck_lmer)
  glmer_zero <- glmer(y2~x+(1|f),family=poisson, data=zerodat, control = nosingcheck_glmer)
  lm_zero <- lm(y1~x, data=zerodat)
  glm_zero <- glm(y2~x,family=poisson, data=zerodat)
  expect_equal(rstudent(glmer_zero),
               rstudent(glm_zero),
               tolerance=0.01)
  expect_equal(suppressWarnings(rstudent(lmer_zero)),
               rstudent(lm_zero),tolerance=0.01)
  expect_equal(rstandard(glmer_zero), rstandard(glm_zero),
          tolerance = 0.01)

})

if (testLevel>1) {
  ## n.b. influence() doesn't work under system.time();
  ##  weird evaluation stuff ?
  ## FIXME: work on timing some more
  i1 <- influence(fm1, ncpus=1)
  test_that("full version of influence", {
    expect_equal(c(head(i1[["fixed.effects[-case]"]],1)),
                 c(252.323536264131, 10.3222704729148))
  })
  cd <- cooks.distance(i1)
  expect_equal(unname(head(cd,2)),
               c(0.016503344184025, 0.0106634053477361))
  if (max(parallel::detectCores(), 1L, na.rm = TRUE) > 1) {
    test_that("parallel influence", {
        ## function.evals can legitimately differ by 1 across parallel backends
        ## (optimizer non-determinism); compare all components except that one.
        cmp_influence <- function(a, b) {
            drop <- "function.evals"
            expect_equal(a[setdiff(names(a), drop)],
                         b[setdiff(names(b), drop)])
        }

        # ncores = 2 (deprecated)
        expect_warning(
            i2 <- influence(fm1, ncores=2),
            "argument 'ncores' is deprecated"
        )
        i3 <- influence(fm1, parallel = "snow", ncpus = 2)
        cmp_influence(i1, i2)
        cmp_influence(i1, i3)

        if (.Platform$OS.type != "windows") {
            i4 <- influence(fm1, parallel = "multicore", ncpus = 2)
            cmp_influence(i1, i4)
        }

        # provide cl
        cl <- parallel::makeCluster(2)
        on.exit(parallel::stopCluster(cl))
        parallel::clusterEvalQ(cl, library(lme4))
        i5 <- influence(fm1, parallel = "snow", ncpus = length(cl), cl = cl)
        cmp_influence(i1, i5)

        if (require("future.apply", quietly = TRUE)) {
            plan(sequential)
            i6 <- influence(fm1, parallel = "future")
            cmp_influence(i1, i6)
            plan(multisession)
            i7 <- influence(fm1, parallel = "future")
            cmp_influence(i1, i7)
            plan(sequential)
        }
    })
  }
}

## car method testing: influence timing with ncores > 1 ...
##  car version 3.0.10.
## L <- load(system.file("testdata", "lme-tst-fits.rda",
##                       package="lme4", mustWork=TRUE))
## data("sleepstudy", package="lme4")
## library(lme4)
## library(car) ## WANT warning about S3 method overwrite ...
## fm1 <- fit_sleepstudy_1
## library(pracma)  ## because system.time() is weird
## tic(); i1 <- influence(fm1); toc()  ## 2+ seconds
## tic(); i2 <- influence(fm1, ncores=8); toc() ## 3.4 seconds


test_that("influence with nAGQ=0", {
  gm1Q0 <- update(gm1, nAGQ=0)
  expect_is(influence(gm1Q0), "influence.merMod")
})

test_that("getME now has npar", {
  fm1 <- fit_sleepstudy_2
  expect_equal(getME(fm1, "npar"),
               length(getReCovs(fm1)[[1]]@par))
  expect_equal(getME(fm1, "npar"),
               length(getLower(fm1)))
})

if (testLevel > 1) withAutoprint({
  test_that("cook's distance comparison", {
  ## generate data with zero variance
  set.seed(101)
  n <- 50
  dd <- data.frame(x = rnorm(n),
                   f = factor(rep(1:2, each = n/2)))
  suppressMessages(dd$y <- simulate(~ x + (1|f),
                                  newdata = dd,
                                  newparams = list(beta = c(2,2),
                                                   theta = 0,
                                                   sigma = 5),
                                  family = gaussian)[[1]])
  (fm2  <- lmer(y~x + (1|f), dd, REML = FALSE))
  (fm2L <- lm(y~x , dd))
  i2 <- influence(fm2)
  ## hatvalues version does **not** match exactly ...
  expect_equal(cooks.distance(i2), cooks.distance(fm2L))
  expect_equal(cooks.distance(fm2), cooks.distance(fm2L), tolerance = 1e-2)
  })

  test_that("oldNames warning in confint", {
    fm1 <- fit_sleepstudy_2
    expect_warning(confint(fm1, parm = 1, oldNames = TRUE, quiet = TRUE))
  })

}) ## testLevel > 1



test_that("getME(., 'ST') is consistent with 'Tlist' for structured terms (GH #1070)", {
    ## L = T S, with T unit lower triangular and S diagonal; ST packs
    ## T (below the diagonal) and S (on the diagonal) into one matrix
    ST2L <- function(ST) {
        Tm <- ST
        diag(Tm) <- 1
        Tm[upper.tri(Tm)] <- 0
        Tm %*% diag(diag(ST), nrow(ST))
    }
    check_ST <- function(m) {
        ST <- getME(m, "ST")
        Tl <- getME(m, "Tlist")
        expect_equal(names(ST), names(Tl))
        for (i in seq_along(ST))
            expect_equal(ST2L(ST[[i]]), Tl[[i]], ignore_attr = TRUE)
    }
    expect_no_warning(
        m_us <- lmer(Reaction ~ Days + (Days | Subject), sleepstudy))
    check_ST(m_us)
    expect_no_warning(
        m_diag <- lmer(Reaction ~ Days + diag(Days | Subject), sleepstudy))
    check_ST(m_diag)
    th <- unname(getME(m_diag, "theta"))
    expect_equal(unname(diag(getME(m_diag, "ST")$Subject)), th)
    expect_equal(getME(m_diag, "ST")$Subject[2, 1], 0)

    ## homogeneous cs() and ar1() with three levels
    dd <- transform(sleepstudy, Dayf = factor(Days %in% c(0, 1, 2, 3) * 1 +
                                              Days %in% c(4, 5, 6) * 2))
    for (cov in c("cs", "ar1")) {
        form <- as.formula(sprintf("Reaction ~ Dayf + %s(0 + Dayf | Subject, hom = TRUE)", cov))
        m <- suppressWarnings(lmer(form, dd))
        expect_no_warning(check_ST(m))
    }
})

test_that("getME(., 'ST') follows theta after setParams() (GH #1070)", {
    m_us <- lmer(Reaction ~ Days + (Days | Subject), sleepstudy)
    th <- unname(getME(m_us, "theta")) * c(1.5, 0.5, 2)
    m_us2 <- lme4:::setParams(m_us, list(theta = th, beta = fixef(m_us)))
    expect_equal(unname(getME(m_us2, "theta")), th)
    expect_equal(getME(m_us2, "ST")$Subject,
                 lme4:::vec2STlist(th, n = 2)[[1]])
    expect_false(isTRUE(all.equal(getME(m_us2, "ST"), getME(m_us, "ST"))))

    m_diag <- lmer(Reaction ~ Days + diag(Days | Subject), sleepstudy)
    th <- unname(getME(m_diag, "theta")) * c(2, 0.5)
    m_diag2 <- lme4:::setParams(m_diag, list(theta = th, beta = fixef(m_diag)))
    expect_equal(unname(diag(getME(m_diag2, "ST")$Subject)), th)
})

test_that("chol2ST() handles zero diagonal elements (GH #1070)", {
    ## singular case: zero variance for one random effect, so a zero
    ## column in the Cholesky factor; the result must not contain NaN
    expect_equal(lme4:::chol2ST(diag(c(0, 1))), diag(c(0, 1)))
    expect_equal(lme4:::chol2ST(diag(c(1, 0))), diag(c(1, 0)))
    L <- matrix(c(1, 0.5, 0, 0), 2)   # zero final diagonal element
    expect_equal(lme4:::chol2ST(L), L)
    expect_equal(lme4:::chol2ST(matrix(0, 1, 1)), matrix(0, 1, 1))
    L3 <- matrix(c(2, 1, 0.5,  0, 0, 0,  0, 0, 3), 3)  # zero middle column
    ST3 <- lme4:::chol2ST(L3)
    expect_false(anyNA(ST3))
    expect_equal(diag(ST3), diag(L3))
    ## a regular factor round-trips: L = T S
    L4 <- matrix(c(1, .5, .25,  0, .2, .1,  0, 0, .3), 3)
    ST4 <- lme4:::chol2ST(L4)
    Tm <- ST4; diag(Tm) <- 1; Tm[upper.tri(Tm)] <- 0
    expect_equal(Tm %*% diag(diag(ST4)), L4)

    ## a singular diag() fit gives finite ST factors
    set.seed(20261226)
    dd <- data.frame(g = gl(20, 6), x = rnorm(120))
    dd$y <- rnorm(120)
    m <- suppressMessages(suppressWarnings(
        lmer(y ~ x + diag(x | g), dd, control = lmerControl(check.conv.singular = "ignore"))))
    expect_true(isSingular(m))
    expect_false(anyNA(getME(m, "ST")$g))
    expect_equal(unname(diag(getME(m, "ST")$g)), unname(getME(m, "theta")))
})
