## read system file 
other_mod <- readRDS(
  system.file("testdata", "test-covariance_structures_data.rds", package = "lme4")
)
Contraception <- readRDS(
  system.file("testdata", "Contraception.rds", package = "lme4")
)

######################################################################
# Below is code frequently used for testing
# see: test-covariance_structures.R and test-covariance_nlmer.R

all.equal.nocheck <- function(x, y, ..., check.attributes = FALSE, check.class = FALSE) {
  require("Matrix", quietly = TRUE)
  ## working around mode-matching headaches
  if (is(x, "Matrix")) x <- matrix(x)
  if (is(y, "Matrix")) y <- matrix(y)
  all.equal(x, y, ..., check.attributes = check.attributes, check.class = check.class)
}

## set default tolerance to 5e-5 since we mostly use that
## 'tolerance' must be written out in full since it comes after ...
expect_equal_nocheck <- function(...,  tolerance = 5e-5) {
    aa <- all.equal.nocheck(..., tolerance = tolerance)
    if (!isTRUE(aa)) cat("tolerance: ", tolerance, "\n", aa, "\n")
    expect_true(isTRUE(aa))
}

## Getting all equal as a number (in the all.equal examples documentation;
## don't know why they didn't make an argument instead!?)
all.eqNum <- function(...) {
  an <- all.equal.nocheck(...)
  if (isTRUE(an)) return(0)
  ## if check is less than tolerance all.equal returns TRUE, so sub() coerces to "TRUE"
  ##  and as.numeric() returns NA ...
  as.numeric(sub(".*:", '', an))
}

test_that("unit test for unstructured covariances", {
  
  for (nc in c(0:4, 16L, 64L, 256L)){
    
    x.us <- new("Covariance.us", nc = nc, simulate = TRUE)
    
    ## Basic sanity tests
    expect_s4_class(x.us, "Covariance.us")
    expect_true(validObject(x.us))
    
    ## par should be the same as theta
    expect_equal(getPar(x.us), getTheta(x.us))
    
    ## checking for specific par/theta lengths
    expect_equal(getParLength(x.us), (nc * (nc+1)/2))
    expect_equal(getParLength(x.us), getThetaLength(x.us))
    expect_equal(length(getThetaIndex(x.us)), 
                 getThetaIndexLength(x.us))
    expect_equal(getLambdat.dp(x.us), seq_len(nc))
    
    ## Testing getUpper() and getLower() in a different manner
    expect_equal(getUpper(x.us),
                 rep(Inf, getThetaIndexLength(x.us)))
    
    if(nc > 1L){
      test_low <- rep(-Inf, nc * (nc + 1) / 2)
      diag_positions <- c(1, cumsum(nc:2) + 1)
      test_low[diag_positions] <- 0
    } else if (nc == 1L){
      test_low <- 0
    } else if (nc == 0L){
      test_low <- numeric(0)
    }
    expect_equal(getLower(x.us), test_low)
    
    ## Testing getLambdat.i in a different manner
    expect_equal(getLambdat.i(x.us),
      (row(matrix(0, nc, nc)) - 1)[upper.tri(matrix(0, nc, nc), diag = TRUE)])
    
    ## Testing getLambda in a different manner
    mat <- matrix(0, nc, nc)
    mat[upper.tri(mat, diag = TRUE)] <- getTheta(x.us)[getThetaIndex(x.us)]
    expect_equal(getLambda(x.us), t(mat))
   
    ## This is quite similar to what is in setMethod("getVC", ...) but using
    ## getPar() to make sure everything is working as planned
    ## TODO: think of a more creative method?
    if (nc <= 1L) {
      vcomp_test <- getPar(x.us)
      ccomp_test <- double(0L)
    } else {
      ii <- seq.int(from = 1L, by = nc + 1L, length.out = nc)
      i0 <- sequence.default(from = seq.int(from = 2L, by = nc + 1L, length.out = nc - 1L),
                             by = 1L,
                             nvec = (nc - 1L):1L)
      i1 <- sequence.default(from = ii,
                             by = 1L,
                             nvec = nc:1L)
      L <- matrix(0, nc, nc)
      L[i1] <- getPar(x.us)
      S <- tcrossprod(L)
      vcomp_test <- sqrt(S[ii])
      ccomp_test <- (S/vcomp_test/rep(vcomp_test, each = nc))[i0]
    }
    vc <- getVC(x.us)
    expect_equal(vc$vcomp, vcomp_test)
    expect_equal(vc$ccomp, ccomp_test)
    
    # Testing getProfPar
    expect_equal(c(vcomp_test, ccomp_test), getProfPar(x.us))
    expect_equal(c(vcomp_test*2, ccomp_test), getProfPar(x.us, sc = 2))
    expect_equal(c(rep(0, length(vc$vcomp)), rep(-1, length(vc$ccomp))), 
                   getProfLower(x.us))
    expect_equal(c(rep(Inf, length(vc$vcomp)), rep(1, length(vc$ccomp))), 
                 getProfUpper(x.us))
  }
})

test_that("unit tests for diagonal covariances", {
  
  for (nc in c(0:4, 16L, 64L, 256L)){
    for(hom_test in c(TRUE, FALSE)){
      x.di <- new("Covariance.diag", nc = nc, hom = hom_test, simulate = TRUE)
      
      ## Basic sanity tests
      expect_s4_class(x.di, "Covariance.diag")
      expect_true(validObject(x.di))
      
      ## par should be the same as theta
      expect_equal(getPar(x.di), getTheta(x.di))
      
      ## checking for specific par/theta lengths
      if(hom_test){
        expect_equal(getParLength(x.di), if (nc > 0L) 1 else 0)
      } else {
        expect_equal(getParLength(x.di), if (nc > 0L) nc else 0)
      }
      
      expect_equal(getParLength(x.di), getThetaLength(x.di))
      expect_equal(length(getThetaIndex(x.di)), 
                   getThetaIndexLength(x.di))
      
      expect_equal(getLambdat.dp(x.di), rep(1L, nc))
      
      ## Testing getUpper() and getLower() in a different manner
      if(hom_test){
        expect_equal(getUpper(x.di), if(nc > 0L) Inf else numeric(0))
        expect_equal(getLower(x.di), if(nc > 0L) 0 else numeric(0))
      } else {
        expect_equal(getUpper(x.di), if(nc > 0L) rep(Inf, nc) else numeric(0))
        expect_equal(getLower(x.di), if(nc > 0L) rep(0, nc) else numeric(0))
      }
      
      ## Testing getLambdat.i in a different manner
      expect_equal(getLambdat.i(x.di), 
                   if(nc > 0L) 0:(nc-1) else integer(0))
      
      ## Testing getLambda in a different manner
      expect_equal(getLambda(x.di),
                   diag(nc) * getPar(x.di))
      
      ## Testing getVC
      vc <- getVC(x.di)
      expect_equal(vc$ccomp, numeric(0))
      expect_equal(vc$vcomp, getPar(x.di))
      
      # Testing getProfPar
      expect_equal(vc$vcomp, getProfPar(x.di))
      expect_equal(vc$vcomp*2, getProfPar(x.di, sc = 2))
      expect_equal(vc$vcomp^2, getProfPar(x.di, profscale = "varcov"))
      
      expect_equal(rep(0, length(vc$vcomp)), getProfLower(x.di))
      expect_equal(rep(Inf, length(vc$vcomp)), getProfUpper(x.di))
      
    }
  }
})

test_that("unit tests for compound symmetry covariances", {
  
  for (nc in c(0:4, 16L, 64L, 256L)){
    for(hom_test in c(TRUE, FALSE)){
      x.cs <- new("Covariance.cs", nc = nc, hom = hom_test, simulate = TRUE)
      
      ## Basic sanity tests
      expect_s4_class(x.cs, "Covariance.cs")
      expect_true(validObject(x.cs))
      
      ## par should be the same as vcomp and ccomp from getVC
      expect_equal(getPar(x.cs), c(getVC(x.cs)$vcomp, getVC(x.cs)$ccomp))
      
      ## testing for getTheta via the structure of getLambda
      ## (odd way of looking at things, but it nicely compares the relationship
      ## between these two functions.)
      lam_mat <- getLambda(x.cs)
      collected <- 1
      if(nc > 0L){
        if(hom_test){ ## for homogenous structures only
          collect <- numeric(nc*2-1)
          collected <- 1
          for(i in 1:nc){
            if(i != nc){
              collect[collected:(collected+1)] <- lam_mat[i:(i+1),i]
            } else {
              collect[collected:collected] <- lam_mat[i,i]
            }
            collected = collected + 2
          }
        } else { ## for non-homogenous structures
          grab <- nc
          collect <- numeric((nc * (nc+1)/2))
          for(i in 1:nc){
            if(i != nc){
              collect[collected:(collected + (nc-i))] <- lam_mat[i:nc,i]
            } else {
              collect[collected:collected] <- lam_mat[i,i]
            }
            collected = collected + (nc - i + 1)
          }
        }
      } else {
        collect = numeric(0)
      }
      expect_equal(getTheta(x.cs), collect)
      
      ## Testing getParLength
      if(hom_test){ ## for homogenous, should be no more than 2
        if(nc <= 2L){
          expect_equal(getParLength(x.cs), nc)
        } else {
          expect_equal(getParLength(x.cs), 2L)
        }
      } else { ## Comparing length to vcomp and ccomp 
        expect_equal(getParLength(x.cs),
                     sum(lengths(getVC(x.cs)[c("vcomp", "ccomp")])))
      }
      
      expect_equal(getParLength(x.cs), length(getPar(x.cs)))
      expect_equal(getThetaLength(x.cs), length(getTheta(x.cs)))
      
      ## Testing getThetaLength
      expect_equal(length(getThetaIndex(x.cs)), 
                   getThetaIndexLength(x.cs))
      if(hom_test){
        expect_equal(getThetaLength(x.cs), if(nc > 0L) (nc*2 - 1) else 0)
      } else {
        expect_equal(getThetaLength(x.cs), (nc * (nc+1)/2))
      }
      
      expect_equal(getLambdat.dp(x.cs), if(nc > 0L) 1:nc else integer(0))
      
      ## Testing getUpper() and getLower()
      if(nc > 1L){
        if(hom_test) {
          expect_equal(getUpper(x.cs), c(Inf, 1))
          expect_equal(getLower(x.cs), c(0.0, -1/(nc-1)))
        } else {
          expect_equal(getUpper(x.cs), c(rep(Inf, nc), 1))
          expect_equal(getLower(x.cs), c(rep(0.0, nc), -1/(nc-1)))
        }
      } else if (nc == 1L) {
        expect_equal(getUpper(x.cs), Inf)
        expect_equal(getLower(x.cs), 0)
      } else {
        expect_equal(getUpper(x.cs), numeric(0))
        expect_equal(getLower(x.cs), numeric(0))
      }
      
      ## Testing getLambdat.i in a different manner
      expect_equal(getLambdat.i(x.cs), 
                   (row(matrix(0, nc, nc)) - 1)[upper.tri(matrix(0, nc, nc), diag = TRUE)])
      
      ## Testing getProfPar
      expect_equal(getPar(x.cs), getProfPar(x.cs))
      vc.cs <- getVC(x.cs)
      expect_equal(c(vc.cs$vcomp*2, vc.cs$ccomp), getProfPar(x.cs, sc = 2))
      
      expect_equal(c(rep(0, length(vc.cs$vcomp)), rep(-1/(nc-1), length(vc.cs$ccomp))), 
                   getProfLower(x.cs))
      expect_equal(c(rep(Inf, length(vc.cs$vcomp)), rep(1, length(vc.cs$ccomp))), 
                   getProfUpper(x.cs))
    }
  }
})

test_that("compound symmetry factors are finite at the correlation limits", {
  for (nc in c(2L, 6L)) {
    for (hom in c(TRUE, FALSE)) {
      sds <- if (hom) rep(1.5, nc) else seq(0.5, 1.5, length.out = nc)
      sd_par <- if (hom) sds[1L] else sds
      cov <- new("Covariance.cs", nc = nc, hom = hom)
      for (rho in c(-1 / (nc - 1L), 1)) {
        cov <- setPar(cov, c(sd_par, rho))
        expected <- rho * tcrossprod(sds)
        diag(expected) <- sds^2

        expect_true(all(is.finite(getTheta(cov))))
        expect_equal(tcrossprod(getLambda(cov)), expected, tolerance = 1e-10)
      }
    }
  }
})

test_that("the compound symmetry upper limit gives finite deviance and ML refit", {
  dat <- transform(sleepstudy, Dayf = factor(Days))
  fit <- suppressWarnings(suppressMessages(
    lmer(Reaction ~ Days + cs(0 + Dayf | Subject, hom = TRUE), data = dat)
  ))
  devfun <- update(fit, REML = FALSE, devFunOnly = TRUE)
  interior <- devfun(c(1.5, 0.5))

  expect_true(is.finite(devfun(c(1.5, 1))))
  expect_equal(devfun(c(1.5, 0.5)), interior)
  expect_true(is.finite(sigma(suppressWarnings(refitML(fit)))))
})

test_that("unit tests for autoregressive covariances", {
  
  for (nc in c(0:4, 16L, 64L, 256L)){
    for(hom_test in c(TRUE, FALSE)){
      x.ar1 <- new("Covariance.ar1", nc = nc, hom = hom_test, simulate = TRUE)
      
      ## Basic sanity tests
      expect_s4_class(x.ar1, "Covariance.ar1")
      expect_true(validObject(x.ar1))
      
      getVC_t <- getVC(x.ar1); vcomp_t <- getVC_t$vcomp; ccomp_t <- getVC_t$ccomp
      ## par should be the same as vcomp and ccomp from getVC
      expect_equal(getPar(x.ar1), c(vcomp_t, ccomp_t))
      
      ## getTheta test by relating to getVC
      v1 <- ccomp_t^(0L:(nc - 1L))
      v2 <- ccomp_t^(0L:(nc - 2L)) * sqrt(1 - ccomp_t^2)
      if(hom_test){
        if(nc > 1L){
          theta_test <- vcomp_t * c(v1, v2)
        } else {
          theta_test <- vcomp_t
        }
      } else {
        if(nc > 1L){
          theta_test <- vcomp_t[sequence.default(from = 1L:nc, nvec = nc:1L)] *
            c(v1, v2[sequence.default(from = 1L, nvec = (nc - 1L):1L)])
        } else {
          theta_test <- vcomp_t
        }
      }
      expect_equal(getTheta(x.ar1), theta_test)
      
      ## Testing for theta and par lengths
      expect_equal(getThetaLength(x.ar1), length(getTheta(x.ar1)))
      expect_equal(getParLength(x.ar1), length(getPar(x.ar1)))
      expect_equal(getParLength(x.ar1),
                   sum(lengths(getVC(x.ar1)[c("vcomp", "ccomp")])))
      
      lam_test <- matrix(0, nc, nc)
      if(nc > 0L){
        lam_test[lower.tri(lam_test, diag = TRUE)] <-
          if(hom_test){
            theta_test[sequence.default(from = rep(c(1L, nc + 1L), 
                                                   c(1L, nc - 1L)), nvec = nc:1L)]
          } else {
            theta_test
          }
      }
      expect_equal(getLambda(x.ar1), lam_test)
      
      expect_equal(getLambdat.dp(x.ar1), if(nc > 0L) 1:nc else integer(0))
      
      ## Testing getUpper and getLower
      if(nc > 1L){
        if(hom_test) {
          expect_equal(getUpper(x.ar1), c(Inf, 1))
          expect_equal(getLower(x.ar1), c(0, -1))
        } else {
          expect_equal(getUpper(x.ar1), c(rep(Inf, nc), 1))
          expect_equal(getLower(x.ar1), c(rep(0.0, nc), -1))
        }
      } else if (nc == 1L) {
        expect_equal(getUpper(x.ar1), Inf)
        expect_equal(getLower(x.ar1), 0)
      } else {
        expect_equal(getUpper(x.ar1), numeric(0))
        expect_equal(getLower(x.ar1), numeric(0))
      }
      
      ## Testing getLambdat.i in a different manner
      expect_equal(getLambdat.i(x.ar1), 
                   (row(matrix(0, nc, nc)) - 1)[upper.tri(matrix(0, nc, nc), diag = TRUE)])
      
      ## Testing getProfPar
      expect_equal(unname(unlist(getVC(x.ar1))), getProfPar(x.ar1))
      vc.ar1 <- getVC(x.ar1)
      expect_equal(c(vc.ar1$vcomp*2, vc.ar1$ccomp), getProfPar(x.ar1, sc = 2))
      
      expect_equal(c(rep(0, length(vc.ar1$vcomp)), rep(-1, length(vc.ar1$ccomp))), 
                   getProfLower(x.ar1))
      expect_equal(c(rep(Inf, length(vc.ar1$vcomp)), rep(1, length(vc.ar1$ccomp))), 
                   getProfUpper(x.ar1))
    }
  }
})

test_that("setTheta correlation fallback: cs and ar1 unidentifiable/degenerate rho", {
  make_value <- function(cls, nc, sigma, rho) {
    getTheta(new(cls, nc = as.integer(nc), hom = FALSE, par = c(sigma, rho)))
  }
  fresh <- function(cls, nc) new(cls, nc = as.integer(nc), hom = FALSE, par = rep(NA_real_, nc + 1L))

  for (rho in c(-0.2, 0.4)) {
    value <- make_value("Covariance.cs", 4, c(2, 0, 3, 5), rho)
    res <- setTheta(fresh("Covariance.cs", 4), value)
    expect_equal(res@par, c(2, 0, 3, 5, rho))
  }

  for (rho in c(-0.7, 0.7)) {
    value <- make_value("Covariance.ar1", 4, c(2, 0, 3, 5), rho)
    res <- setTheta(fresh("Covariance.ar1", 4), value)
    expect_equal(res@par, c(2, 0, 3, 5, rho))
  }
  for (rho in c(-0.7, 0.7)) {
    value <- make_value("Covariance.ar1", 4, c(2, 0, 0, 5), rho)
    res <- setTheta(fresh("Covariance.ar1", 4), value)
    expect_equal(res@par, c(2, 0, 0, 5, rho))
  }
  for (rho in c(-0.7, 0.7)) {
    value <- make_value("Covariance.ar1", 5, c(0, 0, 2, 0, 5), rho)
    res <- setTheta(fresh("Covariance.ar1", 5), value)
    expect_equal(res@par, c(0, 0, 2, 0, 5, abs(rho)))
  }

  for (cls in c("Covariance.cs", "Covariance.ar1")) {
    value <- make_value(cls, 4, c(0, 0, 5, 0), 0.5)
    expect_warning(res <- setTheta(fresh(cls, 4), value), "not identifiable")
    rho_out <- res@par[length(res@par)]
    expect_true(is.na(rho_out) && is.double(rho_out))
    expect_equal(res@par[1:4], c(0, 0, 5, 0))

    value0 <- make_value(cls, 4, c(0, 0, 0, 0), 0.5)
    expect_warning(res0 <- setTheta(fresh(cls, 4), value0), "not identifiable")
    expect_true(is.na(res0@par[length(res0@par)]))
  }
})

test_that("restart_edge check survives sigma = 0 with unidentifiable rho", {
  ## stub optimizer returning all sigmas on their lower bound: theta is then
  ## all zeros, so rho cannot be recovered from theta and must come from opt$par
  stubopt <- function(fn, par, lower, upper, control) {
    p <- c(rep(0, length(par) - 1L), 0.5)
    list(par = p, fval = fn(p), conv = 0, message = "stub")
  }
  ss <- subset(sleepstudy, Days < 3)
  ss$fDays <- factor(ss$Days)
  forms <- list(ar1 = Reaction ~ 1 + ar1(0 + fDays | Subject),
                cs  = Reaction ~ 1 + cs(0 + fDays | Subject))
  for (form in forms) {
    fit <- suppressWarnings(suppressMessages(
      lmer(form, data = ss,
           control = lmerControl(optimizer = stubopt, calc.derivs = FALSE))))
    expect_false(anyNA(getME(fit, "theta")))
    par <- getME(fit, "par")
    expect_equal(unname(par[-length(par)]), rep(0, length(par) - 1L))
  }
})

test_that("glmer stage 2 starts from stage-1 par when rho is unidentifiable (GH #999)", {
  ## stub stage-1 optimizer returning sigma = 0: theta is then all zeros,
  ## so the stage-2 starting value of rho must come from opt$par
  stubopt <- function(fn, par, lower, upper, control) {
    p <- c(rep(0, length(par) - 1L), 0.5)
    list(par = p, fval = fn(p), conv = 0, message = "stub")
  }
  forms <- list(ar1 = cbind(incidence, size - incidence) ~ period +
                  ar1(0 + period | herd),
                cs  = cbind(incidence, size - incidence) ~ period +
                  cs(0 + period | herd))
  for (form in forms) {
    fit <- suppressWarnings(
      glmer(form, family = binomial, data = cbpp,
            control = glmerControl(optimizer = list(stubopt, "bobyqa"),
                                   calc.derivs = FALSE)))
    expect_false(anyNA(getME(fit, "theta")))
    expect_false(anyNA(fixef(fit)))
  }
})

test_that("use.last.params restores the last evaluated par for structured covariances", {
  ## stub optimizer: evaluates the deviance at 'p_last' after 'p_opt',
  ## then reports 'p_opt' as the optimum
  mkstub <- function(p_opt, p_last) {
    function(fn, par, lower, upper, control) {
      fval <- fn(p_opt)
      fn(p_last)
      list(par = p_opt, fval = fval, conv = 0, message = "stub")
    }
  }
  ss <- subset(sleepstudy, Days < 3)
  ss$fDays <- factor(ss$Days)
  p_opt <- c(1, 0.3)
  p_last <- c(0.8, 0.5)
  fit_last <- function(optimizer, use.last.params) {
    suppressWarnings(
      lmer(Reaction ~ 1 + ar1(0 + fDays | Subject), data = ss,
           control = lmerControl(optimizer = optimizer,
                                 use.last.params = use.last.params,
                                 calc.derivs = TRUE)))
  }
  ref_last <- fit_last(mkstub(p_last, p_last), FALSE)
  ref_opt  <- fit_last(mkstub(p_opt, p_opt), FALSE)
  expect_equal(getME(fit_last(mkstub(p_opt, p_last), TRUE), "theta"),
               getME(ref_last, "theta"))
  expect_equal(getME(fit_last(mkstub(p_opt, p_last), FALSE), "theta"),
               getME(ref_opt, "theta"))
})

## lme4 linear mixed models

fm1 <- lmer(Reaction ~ Days + (Days | Subject), sleepstudy, REML = FALSE)
fm1.us <- lmer(Reaction ~ Days + us(Days | Subject), sleepstudy, REML = FALSE)
fm1.cs <- lmer(Reaction ~ Days + cs(Days | Subject), sleepstudy, REML = FALSE)
fm1.diag <- lmer(Reaction ~ Days + diag(Days | Subject), 
                 sleepstudy, REML = FALSE)
sleepstudy$Daysf <- factor(sleepstudy$Days, ordered = TRUE)
fm1.ar1 <- lmer(Reaction ~ Daysf + ar1(0 + Daysf | Subject, hom = TRUE), 
                sleepstudy, REML = FALSE)
fm1.ar1A <- lmer(Reaction ~ Daysf + ar1(0 + Daysf | Subject), 
                sleepstudy, REML = FALSE)
test_that("AR1 homogeneous by default", {
  expect_equal(getME(fm1.ar1A, "par"), getME(fm1.ar1, "par"))
})

fm1.REML <- lmer(Reaction ~ Days + (Days | Subject), sleepstudy)
fm1.us.REML <- lmer(Reaction ~ Days + us(Days | Subject), sleepstudy)
fm1.cs.REML <- lmer(Reaction ~ Days + cs(Days | Subject), sleepstudy)
fm1.diag.REML <- lmer(Reaction ~ Days + diag(Days | Subject), 
                      sleepstudy)
fm1.ar1.REML <- lmer(Reaction ~ Daysf + ar1(0 + Daysf | Subject, hom = TRUE), 
                sleepstudy)

## lme4 generalized linear mixed models
gm <- glmer(use ~ age + urban + (1 + urban | district),
            data = Contraception,
            family = binomial)
# unstructured
gm.us <- glmer(use ~ age + urban + us(1 + urban | district),
               data = Contraception,
               family = binomial)
# compound symmetry
gm.cs <- glmer(use ~ age + urban + cs(1 + urban | district),
               data = Contraception,
               family = binomial)
# diagonal
gm.diag <- glmer(use ~ age + urban + diag(1 + urban | district),
                 data = Contraception,
                 family = binomial)

test_that("integration tests for coef and fixef", {
  ## Ensuring unstructured covariance results are the same as default
  expect_equal(coef(fm1), coef(fm1.us))
  expect_equal(coef(fm1.REML), coef(fm1.us.REML))
  expect_equal(fixef(fm1), fixef(fm1.us))
  expect_equal(fixef(fm1.REML), fixef(fm1.us.REML))
  expect_equal(coef(gm), coef(gm.us))
  expect_equal(fixef(gm), fixef(gm.us))
  
  ## One of the expected summaries
  opt <- options(useFancyQuotes = FALSE)
  tmpf <- function(x) capture.output(print(summary(x),digits=1))
  tfun <- function(cc) {
    w <- grep("Fixed effects:", cc)
    cc[w:length(cc)]
  }
  expected_summary <- c("Fixed effects:",                         
                        "            Estimate Std. Error t value",
                        "(Intercept)      251          7      38",
                        "Days              10          2       7",
                        "",                                       
                        "Correlation of Fixed Effects:",          
                        "     (Intr)",                            
                        "Days -0.138")  
  expect_equal(tfun(tmpf(fm1)), expected_summary)
  
  expected_sum2 <- c("Fixed effects:",                                             
                     "            Estimate Std. Error z value Pr(>|z|)    ",       
                     "(Intercept)   -0.720      0.103      -7    3e-12 ***",       
                     "age            0.009      0.006       2     0.09 .  ",
                     "urbanY         0.742      0.169       4    1e-05 ***",       
                     "---",      
                     "Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1",
                     "",                                  
                     "Correlation of Fixed Effects:",      
                     "       (Intr) age   ",            
                     "age    -0.023       ",
                     "urbanY -0.649  0.006")
  expect_equal(tfun(tmpf(gm.us)), expected_sum2)
  options(opt)
})

test_that("integration tests for sigma", {
  ## Ensuring unstructured covariance results are the same as default
  expect_equal(sigma(fm1), sigma(fm1.us))
  expect_equal(sigma(fm1.REML), sigma(fm1.us.REML))
  expect_equal(sigma(gm), sigma(gm.us))
  
  ## Ensuring computing sigma is consistent for lme4 
  ## against other packages
  expect_equal_nocheck(sigma(fm1), other_mod$fm1.glmmTMB_sigma)
  expect_equal_nocheck(sigma(fm1.cs), other_mod$fm1.glmmTMB.cs_sigma)
  expect_equal_nocheck(sigma(fm1.diag), other_mod$fm1.glmmTMB.diag_sigma)
  expect_equal_nocheck(sigma(fm1.ar1), other_mod$fm1.glmmTMB.ar1_sigma)
  expect_equal_nocheck(sigma(fm1), other_mod$fm1.nlme_sigma)
  expect_equal_nocheck(sigma(fm1.cs), other_mod$fm1.nlme.cs_sigma)
  expect_equal_nocheck(sigma(fm1.REML), other_mod$fm1.nlme.REML_sigma)
  expect_equal_nocheck(sigma(fm1.cs.REML), other_mod$fm1.nlme.cs.REML_sigma)
  ## Tests for glmer
  expect_true(all.equal(sigma(gm.us), other_mod$gm.glmmTMB_sigma))
  expect_true(all.equal(sigma(gm.cs), other_mod$gm.glmmTMB.cs_sigma))
  expect_true(all.equal(sigma(gm.diag), other_mod$gm.glmmTMB.diag_sigma))
})

test_that("Log likelihood tests", {
  ## Note: when it comes to more complicated models such as GLMMs
  ## we see that the mean relative difference between fitted models from 
  ## different packages will be quite large.
  ## Idea: if log likelihoods are the same, then we're okay.
  expect_equal(logLik(fm1), logLik(fm1.us))
  expect_equal(logLik(fm1.REML), logLik(fm1.us.REML))
  expect_equal(logLik(gm), logLik(gm.us))
  
  ## comparing against glmmTMB
  expect_true(all.equal.nocheck(as.numeric(logLik(fm1)), 
                                other_mod$fm1.glmmTMB_logLik))
  expect_true(all.equal.nocheck(as.numeric(logLik(fm1.cs)), 
                                other_mod$fm1.glmmTMB.cs_logLik))
  expect_true(all.equal.nocheck(as.numeric(logLik(fm1.diag)), 
                                other_mod$fm1.glmmTMB.diag_logLik))
  expect_true(all.equal.nocheck(as.numeric(logLik(fm1.ar1)), 
                                other_mod$fm1.glmmTMB.ar1_logLik))
  
  ## comparing against nlme
  expect_true(all.equal.nocheck(logLik(fm1), other_mod$fm1.nlme_logLik))
  expect_true(all.equal.nocheck(logLik(fm1.cs), other_mod$fm1.nlme.cs_logLik))
  expect_true(all.equal.nocheck(logLik(fm1.REML), 
                                other_mod$fm1.nlme.REML_logLik))
  expect_true(all.equal.nocheck(logLik(fm1.cs.REML), 
                                other_mod$fm1.nlme.cs.REML_logLik))
  
  ## glmer
  expect_equal_nocheck(as.numeric(logLik(gm.us)), other_mod$gm.glmmTMB_logLik)
  expect_equal_nocheck(as.numeric(logLik(gm.cs)), other_mod$gm.glmmTMB.cs_logLik)
  expect_equal_nocheck(as.numeric(logLik(gm.diag)), other_mod$gm.glmmTMB.diag_logLik)
})

test_that("integration tests for vcov", {
  ## Ensuring unstructured covariance results are the same as default
  expect_equal(vcov(fm1), vcov(fm1.us))
  expect_equal(vcov(fm1.REML), vcov(fm1.us.REML))
  expect_equal(vcov(gm), vcov(gm.us))
  
  ## Ensuring variance-covariance matrix are consistent between lme4 
  ## and other packages
  expect_equal_nocheck(vcov(fm1), other_mod$fm1.glmmTMB_vcov)
  
  expect_equal_nocheck(vcov(fm1.cs), other_mod$fm1.glmmTMB.cs_vcov)
  expect_equal_nocheck(vcov(fm1.diag), other_mod$fm1.glmmTMB.diag_vcov)
  expect_equal_nocheck(vcov(fm1.ar1), other_mod$fm1.glmmTMB.ar1_vcov)
  expect_equal_nocheck(vcov(fm1), other_mod$fm1.nlme_vcov)
  expect_equal_nocheck(vcov(fm1.cs), other_mod$fm1.nlme.cs_vcov)
  expect_equal_nocheck(vcov(fm1.REML), other_mod$fm1.nlme.REML_vcov)
  ## larger tolerance; likelihood matched fairly well
  expect_equal_nocheck(as.numeric(vcov(fm1.cs.REML)), 
                         as.numeric(other_mod$fm1.nlme.cs.REML_vcov), tolerance = 2e-4)
  
  ## Tests for glmer
  ## The differences are somewhat large, however, the log likelihoods are
  ## quite similar... Leaving these with a larger tolerance.
  expect_equal_nocheck(vcov(gm.us), other_mod$gm.glmmTMB_vcov, tolerance = 3e-3)
  expect_equal_nocheck(vcov(gm.cs), other_mod$gm.glmmTMB.cs_vcov, tolerance = 3e-3)
  expect_equal_nocheck(vcov(gm.diag), other_mod$gm.glmmTMB.diag_vcov, tolerance = 3e-3)
})

test_that("integration tests for VarCorr", {
  ## Ensuring unstructured covariance results are the same as default
  expect_equal(VarCorr(fm1), VarCorr(fm1.us))
  expect_equal(VarCorr(fm1.REML), VarCorr(fm1.us.REML))
  expect_equal(VarCorr(gm), VarCorr(gm.us))
  
  ## Ensuring variance components are consistent for lme4 
  ## against other packages
  x1 <- c(as.matrix(VarCorr(fm1)[[1]]))
  x2 <- c(as.matrix(VarCorr(fm1.us)[[1]]))
  
  ## Testing unstructured
  expect_equal_nocheck(x1, c(other_mod$fm1.glmmTMB_var))
  expect_equal_nocheck(x2, c(other_mod$fm1.glmmTMB.us_var))
  expect_equal_nocheck(c(as.matrix(VarCorr(fm1.REML)[[1]])), 
                         c(other_mod$fm1.nlme.REML_var))
  
  expect_equal_nocheck(x2, c(other_mod$fm1.nlme_var), tolerance = 5e-4)
  
  ## Testing cs (compound symmetry)
  x3 <- c(as.matrix(VarCorr(fm1.cs)[[1]]))
  expect_equal_nocheck(x3, c(other_mod$fm1.glmmTMB.cs_var), tolerance = 5e-4)
  expect_equal_nocheck(x3, c(other_mod$fm1.nlme.cs_var), tolerance = 5e-4)
  
  x3.REML <- c(as.matrix(VarCorr(fm1.cs.REML)[[1]]))
  z3.REML <- c(other_mod$fm1.nlme.cs.REML_var)
  expect_equal_nocheck(x3.REML, z3.REML, tolerance = 5e-4)
  
  ## Testing diag
  expect_equal_nocheck(c(as.matrix(VarCorr(fm1.diag)[[1]])), 
                         c(other_mod$fm1.glmmTMB.diag_var))
  ## Testing ar1
  expect_equal_nocheck(c(as.matrix(VarCorr(fm1.ar1)[[1]])), 
                         c(other_mod$fm1.glmmTMB.ar1_var))
  
  ## glmer
  ## Similar to before; likelihoods are quite similar, so leaving these
  ## with a higher tolerance...
  expect_equal_nocheck(c(as.matrix(VarCorr(gm.us)[[1]])), 
                         c(other_mod$gm.glmmTMB_var), tolerance = 5e-4)
  expect_equal_nocheck(c(as.matrix(VarCorr(gm.cs)[[1]])), 
                         c(other_mod$gm.glmmTMB.cs_var), tolerance = 5e-4)
  expect_equal_nocheck(c(as.matrix(VarCorr(gm.us)[[1]])), 
                         c(other_mod$gm.glmmTMB_var), tolerance = 5e-4)
})

test_that("integration tests for ranef", {
  ## Ensuring unstructured covariance results are the same as default
  expect_equal(ranef(fm1), ranef(fm1.us))
  expect_equal(ranef(fm1.REML), ranef(fm1.us.REML))
  expect_equal(ranef(gm), ranef(gm.us))
  
  ## Ensuring extracting random modes of the random effects 
  ## are consistent for lme4 against other packages
  expect_true(all.equal.nocheck(other_mod$fm1.glmmTMB_ranef$cond$Subject,
                        ranef(fm1)$Subject))
  expect_true(all.equal.nocheck(other_mod$fm1.glmmTMB.cs_ranef$cond$Subject,
                        ranef(fm1.cs)$Subject))
  expect_true(all.equal.nocheck(other_mod$fm1.glmmTMB.diag_ranef$cond$Subject,
                        ranef(fm1.diag)$Subject))
  expect_true(all.equal.nocheck(other_mod$fm1.glmmTMB.ar1_ranef$cond$Subject,
                        ranef(fm1.ar1)$Subject))

  expect_equal_nocheck(as.matrix(other_mod$fm1.nlme_ranef), 
                         as.matrix(ranef(fm1)$Subject))
  expect_equal_nocheck(as.matrix(other_mod$fm1.nlme.REML_ranef), 
                         as.matrix(ranef(fm1.REML)$Subject))
  expect_equal_nocheck(as.matrix(other_mod$fm1.nlme.cs_ranef), 
                         as.matrix(ranef(fm1.cs)$Subject))
  expect_equal_nocheck(as.matrix(other_mod$fm1.nlme.cs.REML_ranef), 
                         as.matrix(ranef(fm1.cs.REML)$Subject))
  
  ## glmer
  expect_true(all.equal.nocheck(other_mod$gm.glmmTMB_ranef$cond$district,
                         ranef(gm.us)$district))
  expect_true(all.equal.nocheck(other_mod$gm.glmmTMB.cs_ranef$cond$district,
                         ranef(gm.cs)$district))
  expect_true(all.equal.nocheck(other_mod$gm.glmmTMB.diag_ranef$cond$district,
                         ranef(gm.diag)$district))

})

test_that("integration tests for predict", {
  ## Ensuring unstructured covariance results are the same as default
  expect_equal(predict(fm1), predict(fm1.us))
  expect_equal(predict(fm1.REML), predict(fm1.us.REML))
  expect_equal(predict(gm), predict(gm.us))
  ## Ensuring extracting predictions are consistent for 
  ## lme4 against other packages
  
  expect_equal_nocheck(other_mod$fm1.glmmTMB_predict, predict(fm1))
  expect_equal_nocheck(other_mod$fm1.glmmTMB.cs_predict, predict(fm1.cs))
  expect_equal_nocheck(other_mod$fm1.glmmTMB.diag_predict, predict(fm1.diag))
  expect_equal_nocheck(other_mod$fm1.glmmTMB.ar1_predict, predict(fm1.ar1))
  expect_equal_nocheck(other_mod$fm1.nlme_predict, predict(fm1))
  expect_equal_nocheck(other_mod$fm1.nlme.REML_predict, predict(fm1.REML))
  expect_equal_nocheck(other_mod$fm1.nlme.cs_predict, predict(fm1.cs))
  expect_equal_nocheck(other_mod$fm1.nlme.cs.REML_predict, predict(fm1.cs.REML))
  
  ## glmer
  expect_equal_nocheck(other_mod$gm.glmmTMB_predict, predict(gm.us))
  expect_equal_nocheck(other_mod$gm.glmmTMB.cs_predict, predict(gm.cs))
  expect_equal_nocheck(other_mod$gm.glmmTMB.diag_predict, predict(gm.diag))
})

simfun_gamma <- function(ngrp = 50, nrep = 50, shape_gam = 2, intercept = 1, 
                         theta_val = 2, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  dd <- expand.grid(group = 1:ngrp, rep = 1:nrep)
  dd$y <- simulate(~ 1 + (1 | group), newdata = dd, 
                   family = Gamma(link = "log"), 
                   newparams = list(
                     theta = theta_val, beta = 1, 
                     sigma = 1/sqrt(shape_gam)))[[1]]
  dd
}

simfun_pois <- function(ngrp = 50, nrep = 50, intercept = 1,
                        theta_val = 1, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  dd <- expand.grid(group = 1:ngrp, rep = 1:nrep)
  
  dd$y <- simulate(~ 1 + (1 | group), newdata = dd,
                   family = poisson(link = "log"), 
                   newparams = list(theta = theta_val, beta = intercept))[[1]]
  dd
}

dd2 <- simfun_gamma(seed = 101)

dd3 <- simfun_pois(seed = 101)

glmer1 <- glmer(y ~ 1 + (1|group), family = Gamma(link = "log"), data = dd2)
lme4_v1 <- VarCorr(glmer1)$group

glmer2 <- glmer(y ~ 1 + (1|group), family = poisson(link = "log"), data = dd3)
lme4_v2 <- VarCorr(glmer2)$group

test_that("correct stdevs for glmm", {
  # high tolerance, but the numbers are relatively similar.
  expect_equal_nocheck(lme4_v1, other_mod$TMB_v1, tolerance = 1e-2)
  expect_equal_nocheck(attr(lme4_v1, 'stddev'), 
                       attr(other_mod$TMB_v1, 'stddev'), tolerance = 5e-3)
  expect_equal_nocheck(attr(lme4_v1, 'correlation'), 
                       attr(other_mod$TMB_v1, 'correlation'))
})

test_that("'xst' length matches objective function argument length", {
    m <- glmer(incidence/size ~ 1 + ar1(0 + period | herd),
               weights = size,
               data = cbpp,
               family = binomial,
               control = glmerControl(check.nobs.vs.nRE = "ignore"))
    ## Error ....: length(xst <- as.numeric(xst)) == n is not TRUE
    expect_s4_class(m, "glmerMod")
})

test_that("stop on unspecified sigma", {
    expect_error(simulate( ~ 1 + (1 | Subject),
             newdata = sleepstudy,
             newparams = list(beta = 0, theta = 1)),
             "must specify sigma")
})
test_that("stop on unspecified sigma, two-sided formula + family=gaussian", {
    expect_error(simulate(Reaction ~ Days + (Days | Subject),
             newdata = sleepstudy,
             family = gaussian,
             newparams = list(beta = c(250, 10), theta = 1)),
             "must specify sigma")
})
test_that("predict() on an already-fitted object may omit sigma from newparams", {
    ## unlike de novo simulation from a formula (above), setParams()
    ## should *not* require sigma when modifying an already-fitted
    ## object's parameters: the existing sigma is retained. This is
    ## relied upon by glmertree's internal backfitting, which calls
    ## predict(lme, newdata=data, newparams=list(beta=b)) without sigma.
    fm1 <- lmer(Reaction ~ Days + (Days | Subject), sleepstudy)
    b <- fixef(fm1)
    b[] <- 0
    expect_no_error(
        suppressWarnings(suppressMessages(
            predict(fm1, newdata = sleepstudy, newparams = list(beta = b))
        ))
    )
})
test_that("correct ordering of cov strucs", {
    set.seed(101)
    dd <- expand.grid(f1 = 1:10, f2 = 1:20, rep = 1:10)
    dd$f <- factor(sample(1:4, size = nrow(dd), replace = TRUE))
    form <- y ~ 1 + cs(f | f1, hom = TRUE) + diag(f | f2)
    dd$y <- simulate( form[-2],
                     newdata = dd,
                     newparams = list(beta = 0,
                                      theta = rep(0.5, 11),
                                      sigma = 1))[[1]]
    fit <- lmer(form, data = dd)
    vv <- VarCorr(fit)
    expect_equal(class(vv[["f1"]]), c("vcmat_homcs", "matrix", "array"))
    expect_equal(class(vv[["f2"]]), c("vcmat_diag", "matrix", "array"))
})

test_that("unit tests for Toeplitz covariances", {
  for (hom in c(TRUE, FALSE)) {
    for (nc in c(0:5, 12L)) {
      set.seed(101 + nc)
      x <- new("Covariance.toep", nc = nc, hom = hom, simulate = TRUE)
      expect_s4_class(x, "Covariance.toep")
      expect_true(validObject(x))
      ns <- if (hom) as.integer(nc > 0) else nc
      expect_equal(getParLength(x), ns + max(nc - 1L, 0L))
      expect_equal(getThetaLength(x), nc * (nc + 1) / 2)
      expect_equal(getThetaLength(x), length(getTheta(x)))
      expect_equal(length(getThetaIndex(x)), getThetaIndexLength(x))
      vc <- getVC(x)
      expect_equal(getPar(x), c(vc$vcomp, vc$ccomp))
      expect_equal(getLower(x), c(rep(0, ns), rep(-1, max(nc - 1L, 0L))))
      expect_equal(getUpper(x), c(rep(Inf, ns), rep(1, max(nc - 1L, 0L))))
      expect_equal(getLambdat.dp(x), seq_len(nc))
      expect_equal(getProfPar(x), unname(unlist(vc)))
      if (nc == 0L) next
      ## covariance is Toeplitz in the correlations, with the right variances
      L <- getLambda(x)
      S <- tcrossprod(L)
      sd <- sqrt(diag(S))
      expect_equal(unname(sd), if (hom) rep(vc$vcomp, nc) else unname(vc$vcomp))
      R <- S / outer(sd, sd)
      if (nc > 1L) expect_equal(R, toeplitz(R[1L, ]))
      ## setTheta inverts getTheta
      y <- setTheta(new("Covariance.toep", nc = nc, hom = hom), getTheta(x))
      expect_equal(getPar(y), getPar(x))
      ## the box [-1, 1] is the PSD region: boundary values stay finite
      if (nc > 1L) {
          z <- x
          z@par[length(z@par) - 0:(min(2, nc - 1L) - 1L)] <- c(1, -1)[seq_len(min(2, nc - 1L))]
          expect_true(all(is.finite(getTheta(z))))
          expect_true(isSingular(z))
      }
    }
  }
  ## agrees with a direct Cholesky factorization
  x <- new("Covariance.toep", nc = 4L, hom = TRUE, par = c(2, 0.6, -0.2, 0.3))
  rho <- lme4:::.toepChol(c(0.6, -0.2, 0.3))$rho
  expect_equal(getLambda(x), 2 * t(chol(toeplitz(c(1, rho)))))
  expect_equal(lme4:::.toepRhoToPacf(rho), c(0.6, -0.2, 0.3))
  ## nc = 2 coincides with cs/ar1/us
  x2 <- new("Covariance.toep", nc = 2L, hom = FALSE, par = c(1, 2, 0.5))
  c2 <- new("Covariance.cs", nc = 2L, hom = FALSE, par = c(1, 2, 0.5))
  expect_equal(getLambda(x2), getLambda(c2))
})

test_that("toep() terms can be fitted", {
  set.seed(1)
  ss <- sleepstudy[sleepstudy$Days < 4, ]
  ## replicate observations (with noise) so the residual variance is identifiable
  ss <- rbind(ss, transform(ss, Reaction = Reaction + rnorm(nrow(ss), sd = 10)))
  ss$f <- factor(ss$Days)
  ## the toep() fit's max|grad| is close to the default tolerance (2e-3)
  ## and exceeds it on some platforms
  ctl <- lmerControl(check.conv.grad = .makeCC("warning", tol = 5e-3))
  m1 <- lmer(Reaction ~ 1 + toep(0 + f | Subject), ss, REML = FALSE, control = ctl)
  expect_s4_class(getReCovs(m1)[[1]], "Covariance.toep")
  expect_equal(getParLength(m1), 4L + 3L)
  expect_equal(length(getME(m1, "theta")), 10L)
  ## nested between ar1 (het) and us
  m.ar1 <- lmer(Reaction ~ 1 + ar1(0 + f | Subject, hom = FALSE), ss,
                REML = FALSE, control = ctl)
  m.us <- lmer(Reaction ~ 1 + us(0 + f | Subject), ss, REML = FALSE,
               control = ctl)
  expect_lte(c(logLik(m1)), c(logLik(m.us)) + 1e-4)
  expect_gte(c(logLik(m1)), c(logLik(m.ar1)) - 1e-3)
  ## VarCorr reports Toeplitz correlations
  vc <- VarCorr(m1)$Subject
  expect_s3_class(vc, "vcmat_toep")
  R <- attr(vc, "correlation")
  expect_equal(R, toeplitz(R[1, ]), check.attributes = FALSE)
  ## homogeneous variant: common sd
  m2 <- lmer(Reaction ~ 1 + toep(0 + f | Subject, hom = TRUE), ss,
             REML = FALSE, control = ctl)
  expect_equal(length(unique(round(attr(VarCorr(m2)$Subject, "stddev"), 8))), 1L)
  ## GLMM
  g1 <- suppressWarnings(
      glmer(cbind(incidence, size - incidence) ~ period + toep(0 + period | herd),
            cbpp, family = binomial))
  expect_s4_class(getReCovs(g1)[[1]], "Covariance.toep")
})

## profile() and confint() for toep() terms: slow, so only at testLevel > 1
## (profile once, then reuse the profile object for confint())
testLevel <- if (nzchar(s <- Sys.getenv("LME4_TEST_LEVEL"))) as.numeric(s) else 1
if (testLevel > 1) {
  test_that("profile() and confint() work for toep() terms", {
    set.seed(1)
    ss <- sleepstudy[sleepstudy$Days < 3, ]
    ss <- rbind(ss, transform(ss, Reaction = Reaction + rnorm(nrow(ss), sd = 10)))
    ss$f <- factor(ss$Days)
    m <- lmer(Reaction ~ 1 + toep(0 + f | Subject, hom = TRUE), ss,
              REML = FALSE)
    p <- suppressWarnings(profile(m, signames = TRUE))
    expect_s3_class(p, "thpr")
    ## 1 sd + 2 partial autocorrelations + sigma + 1 fixed effect
    expect_equal(sort(unique(as.character(p$.par))),
                 sort(c(".sig01", ".sig02", ".sig03", ".sigma", "(Intercept)")))
    ci <- confint(p)
    expect_equal(rownames(ci), c(".sig01", ".sig02", ".sig03", ".sigma", "(Intercept)"))
    expect_true(all(is.finite(ci)))
    expect_true(all(ci[, 1] < ci[, 2]))
    ## intervals bracket the MLE (the zeta == 0 point of each profile);
    ## partial autocorrelations stay in [-1, 1]
    mle <- function(p, ci) vapply(rownames(ci), function (nm) {
        d <- p[p$.par == nm, ]
        d[[nm]][which.min(abs(d$.zeta))]
    }, 0)
    expect_true(all(ci[, 1] <= mle(p, ci) & mle(p, ci) <= ci[, 2]))
    expect_true(all(abs(ci[2:3, ]) <= 1))
    ## the heterogeneous model profiles too, and its intervals also bracket the MLE
    m2 <- lmer(Reaction ~ 1 + toep(0 + f | Subject), ss, REML = FALSE)
    p2 <- suppressWarnings(profile(m2, signames = TRUE))
    ci2 <- confint(p2)
    expect_equal(nrow(ci2), getParLength(m2) + 2L)
    expect_true(all(ci2[, 1] <= mle(p2, ci2) & mle(p2, ci2) <= ci2[, 2]))
  })
}
