library("lattice")
testLevel <- if (nzchar(s <- Sys.getenv("LME4_TEST_LEVEL"))) as.numeric(s) else 1

## use old (<=3.5.2) sample() algorithm if necessary
if ("sample.kind" %in% names(formals(RNGkind))) {
    suppressWarnings(RNGkind("Mersenne-Twister", "Inversion", "Rounding"))
}

do.plots <- TRUE

L <- load(system.file("testdata/lme-tst-fits.rda",
                      package="lme4", mustWork=TRUE))

if (getRversion() > "3.0.0") {
    ## saved fits are not safe with old R versions
    gm1 <- fit_cbpp_1
    fm1 <- fit_sleepstudy_1
    fm2 <- fit_sleepstudy_2
    fm3 <- fit_penicillin_1
    fm4 <- fit_cake_1
} else {
    gm1 <- glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
                 data = cbpp, family = binomial)
    fm1 <- lmer(Reaction ~ Days + (1|Subject), sleepstudy)
    fm2 <- lmer(Reaction ~ Days + (Days|Subject), sleepstudy)
    fm3 <- lmer(diameter ~ (1|plate) + (1|sample), Penicillin)
    fm4 <- lmer(angle ~ temp + recipe + (1 | replicate), data=cake)
}

if (testLevel>1) {
#context("predict")
test_that("fitted values", {
    p0 <- predict(gm1)
    p0B <- predict(gm1, newdata=cbpp)
    expect_equal(p0, p0B, tolerance=2e-5) ## ? not sure why high tolerance necessary ? works OK on Linux/R 3.5.0

    ## fitted values, unconditional (level-0)
    p1 <- predict(gm1, re.form=NA)
    expect_true(length(unique(p1))==length(unique(cbpp$period)))

    ## fitted values, random-only
    p1R <- predict(gm1, random.only=TRUE)
    expect_equal(p1+p1R,p0)

    if (do.plots) matplot(cbind(p0,p1),col=1:2,type="b")

    ## neither fixed nor random -- all zero
    expect_equal(unique(predict(gm1,re.form=NA,random.only=TRUE)),0)

})

test_that("predict with newdata", {

    newdata <- with(cbpp, expand.grid(period=unique(period),herd=unique(herd)))
    ## new data, all RE
    p2 <- predict(gm1,newdata)
    ## new data, level-0
    p3 <- predict(gm1,newdata, re.form=NA)
    p3R <- predict(gm1,newdata, random.only=TRUE)
    expect_equal(p3+p3R,p2)

    if (do.plots) matplot(cbind(p2,p3),col=1:2,type="b")

})

test_that("predict on response scale", {
    p0 <- predict(gm1)
    p5 <- predict(gm1,type="response")
    expect_equal(p5, plogis(p0))
})

test_that("predict with newdata and RE", {

    newdata <- with(cbpp,expand.grid(period=unique(period),herd=unique(herd)))
    ## explicitly specify RE
    p2 <- predict(gm1,newdata)
    p4 <- predict(gm1,newdata, re.form=~(1|herd))
    expect_equal(p2, p4)

})

test_that("effects of new RE levels", {

    newdata <- with(cbpp, expand.grid(period=unique(period), herd=unique(herd)))
    newdata2 <- rbind(newdata,
                      data.frame(period=as.character(1:4), herd=rep("new",4)))
    expect_error(predict(gm1, newdata2), "new levels detected in newdata: new")

    newdata3 <- rbind(newdata,
                      data.frame(period=as.character(1),
                                 herd = paste0("new", 1:50)))

    expect_error(predict(gm1, newdata3),
                 "new levels detected in newdata: new1, new2,")


    p2 <- predict(gm1, newdata)
    p6 <- predict(gm1, newdata2, allow.new.levels=TRUE)
    expect_equal(p2, p6[1:length(p2)])  ## original values should match
    ## last 4 values should match unconditional values
    expect_true(all(tail(p6,4) ==
                        predict(gm1, newdata=data.frame(period=factor(1:4)), re.form=NA)))
})

test_that("multi-group model", {

    ## fitted values
    p0 <- predict(fm3)
    expect_equal(head(round(p0,4)),
                 c(`1` = 25.9638, `2` = 22.7663, `3` = 25.7147, `4` = 23.6799,
                   `5` = 23.7629, `6` = 20.773))
    ## fitted values, unconditional (level-0)
    p1 <- predict(fm3, re.form=NA)
    expect_equal(unique(p1),22.9722222222251)

    if (do.plots) matplot(cbind(p0,p1),col=1:2,type="b")
})

test_that("multi-group model with new data", {

    newdata <- with(Penicillin,expand.grid(plate=unique(plate),sample=unique(sample)))
    ## new data, all RE
    p2 <- predict(fm3, newdata)
    ## new data, level-0
    p3 <- predict(fm3, newdata, re.form=NA)
    ## explicitly specify RE
    p4 <-  predict(fm3, newdata, re.form= ~(1|plate)+(~1|sample))
    p4B <- predict(fm3, newdata, re.form= ~(1|sample)+(~1|plate)) ## ****
    expect_equal(p2,p4)
    expect_equal(p4,p4B)

    p5 <- predict(fm3,newdata, re.form=~(1|sample))
    p6 <- predict(fm3,newdata, re.form=~(1|plate))
    if (do.plots) matplot(cbind(p2,p3,p5,p6),type="b",lty=1,pch=16)
})

test_that("random-slopes model", {
    p0 <- predict(fm2)
    p1 <- predict(fm2, re.form=NA)
    ## linear model, so results should be identical patterns but smaller --
    ##   not including intermediate days
    newdata <- with(sleepstudy,expand.grid(Days=range(Days),Subject=unique(Subject)))
    newdata$p2 <- predict(fm2,newdata)
    newdata$p3 <- predict(fm2,newdata, re.form=NA)
    newdata$p4 <- predict(fm2,newdata, re.form=~(0+Days|Subject))
    newdata$p5 <- predict(fm2,newdata, re.form=~(1|Subject))

    ## reference values from an apparently-working run
    refval <- structure(
        list(Days = c(0, 9, 0, 9, 0, 9),
             Subject = structure(c(1L, 1L, 2L, 2L, 3L, 3L),
                                 levels = c("308", "309", "310", "330", "331", "332",
                                            "333", "334", "335", "337", "349", "350",
                                            "351", "352", "369", "370", "371", "372"), class = "factor"),
             p2 = c(253.663652396798, 430.66001930835, 211.006415533628, 227.634788908917, 212.444742696829, 257.61053840953),
             p3 = c(251.405104848485, 345.610678484848, 251.405104848485, 345.610678484848, 251.405104848485, 345.610678484848),
             p4 = c(251.405104848485, 428.401471760037, 251.405104848485, 268.033478223774, 251.405104848485, 296.570900561186),
             p5 = c(253.663652396798, 347.869226033161, 211.006415533628, 305.211989169991, 212.444742696829, 306.650316333193)),
        out.attrs =
            list(dim = c(Days = 2L, Subject = 18L),
                 dimnames = list(
                     Days = c("Days=0", "Days=9"),
                     Subject = c("Subject=308", "Subject=309", "Subject=310", "Subject=330", "Subject=331", "Subject=332",
                                 "Subject=333", "Subject=334", "Subject=335", "Subject=337", "Subject=349", "Subject=350",
                                 "Subject=351", "Subject=352", "Subject=369", "Subject=370", "Subject=371", "Subject=372")) ),
        row.names = c(NA, 6L), class = "data.frame")

    expect_equal(head(newdata), refval, tol=5e-7)
})

test_that("predict and plot random slopes", {

    tmpf <- function(data,...) {
        data$Reaction <- predict(fm2,data,...)
        if (do.plots) xyplot(Reaction~Days,group=Subject,data=data,type="l")
        return(unname(head(round(data$Reaction,3))))
    }
    expect_equal(tmpf(sleepstudy),c(253.664, 273.33, 292.996, 312.662, 332.329, 351.995))
    expect_equal(tmpf(sleepstudy, re.form=NA), c(251.405, 261.872, 272.34, 282.807, 293.274, 303.742))
    expect_equal(tmpf(sleepstudy, re.form= ~(0+Days|Subject)),
                 c(251.405, 271.071, 290.738, 310.404, 330.07, 349.736))
    expect_equal(tmpf(sleepstudy, re.form= ~(1|Subject)),
                 c(253.664, 264.131, 274.598, 285.066, 295.533, 306))

})

test_that("fewer random effect levels than original", {
    ## from 'Colonel Triq'
    summary(fm4)

    ## replicate 1 only appears in rows 1:18.
    ## rownames(cake[cake$replicate==1,])

    predict(fm4, newdata=cake[-1:-17,], re.form=~ (1 | replicate))
    predict(fm4, newdata=cake[-1:-18,], re.form=NA)
    predict(fm4, newdata=cake[-1:-18,], re.form=~ (1 | replicate))
    predict(fm4, newdata=cake[-1:-18,], re.form=~ (1 | replicate), allow.new.levels=TRUE)
    ##

    p0 <- predict(fm1,newdata=data.frame(Days=6,Subject=c("308","309")))
    p1 <- predict(fm1,newdata=data.frame(Days=rep(6,4),
                      Subject=c("308","309")))
    expect_equal(rep(unname(p0),2),unname(p1))
    p2 <- predict(fm1,newdata=data.frame(Days=6,Subject="308"))
    nd <- data.frame(Days=6,
                     Subject=factor("308",levels=levels(sleepstudy$Subject)))
    p3 <- predict(fm1,newdata=nd)
    expect_equal(p2,p3)
    expect_equal(p2,p0[1])
})

test_that("only drop columns when using new data", {
    ## Stack Overflow 34221564:
    ##  should only drop columns from model matrix when using *new* data
    ## NB: Fit depends on optimizer somewhat: "nloptwrap" is really better than "bobyqa"
    library(splines)
    sleep <- sleepstudy  #get the sleep data
    set.seed(1234567)
    sleep$age <- as.factor(sample(1:3,length(sleep),rep=TRUE))
    form1 <- Reaction ~ Days + ns(Days, df=4) +
        age + Days:age + (Days | Subject)
    m4 <- lmer(form1, sleep) # fixed-effect model matrix is rank deficient so dropping 1 column / coefficient
    expect_lte(REMLcrit(m4), 1713.171) # FIXME !? why this regression??  had 1700.6431;  "bobyqa" gave  1713.171
    expect_equal(unname(head(predict(m4, re.form=NA))),
                 c(255.203, 259.688, 265.71, 282.583, 294.784, 304.933),
                 tolerance = 0.008)
})

test_that("only look for columns that exist in re.form", {
    ## GH 457
    set.seed(101)
    n <- 200
    dd <- data.frame(x=1:n,
                     f=factor(rep(1:10,n/10)),
                     g=factor(rep(1:20,each=n/20)),
                     h=factor(rep(1:5,n/5)),
                     y=rnorm(n))
    m1 <- lmer(y~1 + f + (1|h/f) + (poly(x,2)|g), data=dd, control=lmerControl(calc.derivs=FALSE))
    expect_equal(unname(predict(m1,re.form= ~1 | h/f,       newdata=dd[1,])), 0.14786, tolerance=1e-4)
    expect_equal(unname(predict(m1,re.form= ~poly(x,2) | g, newdata=dd[1,])),
                 0.1533, tolerance=.001)
    ## *last* RE not included (off-by-one error)
    m1B <- lmer(y~1 + f + (1|g) + (1|h), data=dd, control=lmerControl(calc.derivs=FALSE, check.conv.singular = "ignore"))
    expect_equal(unname(predict(m1B,re.form=~(1|g),newdata=data.frame(f="1",g="2"))),0.1512895,tolerance=1e-5)
    set.seed(101)
    n <- 100
    xx <- c("r1", "r2", "r3", "r4", "r5")
    xxx <- c("e1", "e2", "e3")
    p <- 0.3
    School <- factor(sample(xxx, n, replace=TRUE), levels=xxx, ordered=FALSE)
    Rank <-   factor(sample(xx,  n, replace=TRUE), levels=xx,  ordered=FALSE)
    df1 <- data.frame(
        ID = as.integer(runif(n, min = 1, max = n/7)),
        xx1 = runif(n, min = 0, max = 10),
        xx2 = runif(n, min = 0, max = 10),
        xx3 = runif(n, min = 0, max = 10),
        School,
        Rank,
        yx = as.factor(rbinom(n, size = 1, prob = p))
    )
    df1 <- df1[order(df1$ID, decreasing=FALSE),]
    mm2 <- glmer(yx ~ xx1 + xx2 + xx3 + Rank +  (1 | ID) + (1 | School / Rank),
                 data = df1,
                 family = "binomial",control = glmerControl(calc.derivs =FALSE))
    n11 <-  data.frame(School= factor("e1", levels = levels(df1$School),ordered=FALSE),
                       Rank  = factor("r1", levels = levels(df1$Rank),  ordered=FALSE),
                       xx1=8.58, xx2=8.75, xx3=7.92)

    expect_equal(unname(predict(mm2, n11, type="response",re.form= ~(1 | School / Rank))),
                 0.1174628,tolerance=1e-5)

    ## bad factor levels
    mm3 <- update(mm2, . ~ . - (1|ID))
    n12 = data.frame(School="e3",Rank="r2",xx1=8.58,xx2=8.75,xx3=7.92)
    expect_equal(unname(predict(mm3, n12, type="response")),0.1832894,tolerance=1e-5)

    ## GH #452
    ## FIXME: would like to find a smaller/faster example that would test the same warning (10+ seconds)
    set.seed(101)
    n <- 300
    df2 <- data.frame(
        xx1 = runif(n, min = 0, max = 10),
        xx2 = runif(n, min = 0, max = 10),
        xx3 = runif(n, min = 0, max = 10),
        School = factor(sample(xxx, n,replace=TRUE)),
        Rank = factor(sample(xx, n, replace=TRUE)),
        yx = as.factor(rbinom(n, size = 1, prob = p))
    )
    mm4 <- suppressWarnings(glmer(yx ~ xx1 + xx2 + xx3 + Rank +  (Rank|School),
                 data = df2,
                 family = "binomial",control = glmerControl(calc.derivs =FALSE)))

    ## set tolerance to 0.1 (!) to pass win-builder on R-devel/i386 (only:
    ## tolerance = 3e-5 is OK for other combinations of (R-release, R-devel) x (i386,x64)
    expect_equal(unname(predict(mm4, n11, type="response")), 0.2675081, tolerance=0.1)
})

test_that("simulation works with non-factor", {

    set.seed(12345)
    dd <- data.frame(a=gl(10,100), b = rnorm(1000))
    test2 <- suppressMessages(simulate(~1+(b|a), newdata=dd, family=poisson,
                                       newparams= list(beta = c("(Intercept)" = 1),
                                                       theta = c(1,1,1))))
    expect_is(test2,"data.frame")
})


set.seed(666)
n <- 500
df <- data.frame(y=statmod::rinvgauss(n, mean=1, shape=2),
                 id=factor(1:20))
model_fit <- glmer(y ~ 1 + (1|id),
                   family = inverse.gaussian(link = "inverse"),
                   data = df,
                   control=glmerControl(check.conv.singular="ignore"))

test_that("simulation works for inverse gaussian", {
    ## reference value updated for the dispersion-profiling fix (phi is now
    ## profiled rather than fixed at 1 for free-dispersion families), and
    ## again for disp_dof_correction=TRUE (now the default), which applies
    ## an n-qEff degrees-of-freedom correction on top -- see
    ## misc/Gamma_GLMM/README_Gamma_GLMMs.md -- and again for the corrected
    ## inverse Gaussian shape parameter (GH #1059)
    expect_equal(mean(simulate(model_fit)[[1]]), 1.005699577486,
                 tolerance=1e-5)
})

test_that("simulation complains appropriately about bad family", {
    ig <- inverse.gaussian()
    ig$family <- "junk"
    model_fit2 <- glmer(y ~ 1 + (1|id),
                        family = ig,
                        data = df,
                        control=glmerControl(check.conv.singular="ignore"))
    expect_error(simulate(model_fit2),"simulation not implemented for family")
})

test_that("glmer warns (once) about a family with no way to tell if dispersion is free", {
    ## unrecognized family *name*, and (unlike the "junk" case above) no
    ## $dispersion component either -- lme4 can't tell whether dispersion
    ## should be profiled, so it assumes free dispersion and warns
    badfam <- poisson()
    badfam$family <- "junk"
    badfam$dispersion <- NULL
    msgs <- character(0)
    fit <- withCallingHandlers(
        glmer(y ~ 1 + (1|id),
              family = badfam,
              data = df,
              control = glmerControl(check.conv.singular = "ignore")),
        warning = function(w) {
            msgs <<- c(msgs, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    nodisp <- grepl("family junk has no 'dispersion' component", msgs, fixed = TRUE)
    expect_equal(sum(nodisp), 1L)
    expect_s4_class(fit, "glmerMod")
})

test_that("unrecognized family name with a valid fixed $dispersion fits identically to the real family", {
    ## fakepois isn't dispatched to lme4's hardcoded PoissonDist subclass
    ## (name doesn't match), so it falls through to the generic $dispersion-
    ## based path -- $dispersion is 1 (fixed), same conclusion the hardcoded
    ## poisson path reaches, so the fits should agree
    fakepois <- poisson()
    fakepois$family <- "fakepois"

    set.seed(103)
    dat <- data.frame(id = factor(rep(1:20, each = 5)))
    dat$y <- suppressMessages(
        simulate(~ 1 + (1 | id), newdata = dat, family = poisson,
                 newparams = list(beta = 1, theta = 0.5))[[1]]
    )
    fit_real <- glmer(y ~ 1 + (1 | id), family = poisson, data = dat)
    fit_fake <- update(fit_real, family = fakepois)

    ## not bit-identical: fakepois takes the generic R-function-fallback
    ## path (Rcpp::Function callbacks) rather than poisson's hardcoded C++
    ## PoissonDist methods, so tiny floating-point-level differences
    ## (~1e-10) are expected even though both converge to the same fit
    expect_equal(fixef(fit_real), fixef(fit_fake), tolerance = 1e-8)
    expect_equal(c(VarCorr(fit_real)[["id"]]), c(VarCorr(fit_fake)[["id"]]),
                 tolerance = 1e-8)
    expect_equal(c(logLik(fit_real)), c(logLik(fit_fake)), tolerance = 1e-8)
})

test_that("prediction from large factors", {
    set.seed(101)
    N <- 50000
    X <- data.frame(y=rpois(N, 5), obs=as.factor(1:N))
    fm <- glmer(y ~ (1|obs), family="poisson", data=X,
                control=glmerControl(check.conv.singular="ignore"))
    ## FIXME: weak tests.  The main issue here is that these should
    ##  be reasonably speedy and non-memory-hogging, but those are
    ## hard to test portably ...
    expect_is(predict(fm, re.form=~(1|obs)), "numeric")
    expect_is(predict(fm, newdata=X), "numeric")
})

test_that("prediction with gamm4", {
    if (suppressWarnings(requireNamespace("gamm4"))) {
        ## loading gamm4 warngs "replacing previous import 'Matrix::update' by 'lme4::update' when loading 'gamm4'"
        ## from ?gamm4
        set.seed(0)
         ## simulate 4 term additive truth
        dat <- mgcv::gamSim(1,n=400,scale=2,verbose=FALSE)
        ## Now add 20 level random effect `fac'...
        dat$fac <- fac <- as.factor(sample(1:20,400,replace=TRUE))
        dat$y <- dat$y + model.matrix(~fac-1)%*%rnorm(20)*.5
        br <- gamm4::gamm4(y~s(x0)+x1+s(x2),data=dat,random=~(1|fac))
        expect_warning(ss <- simulate(br$mer), "modified RE names")
        expect_equal(dim(ss), c(400,1))
    }
})

test_that("prediction with spaces in variable names", {
    cbpp$`silly period` <- cbpp$period
    m <- glmer(cbind(incidence,size-incidence) ~ `silly period` + (1|herd),
               family=binomial, data=cbpp)
    expect_equal(round(head(predict(m)),3),
                 c(`1` = -0.809, `2` = -1.801,
                   `3` = -1.937, `4` = -2.388, `5` = -1.697, `6` = -2.689),
                 tolerance=5e-4)
})

if (requireNamespace("statmod")) {
  test_that("simulate with rinvgauss", {
    dd <- data.frame(f=factor(rep(1:20,each=10)))
    dd$y <- simulate(~1+(1|f),
                     seed=101,
                     family=inverse.gaussian,
                     newdata=dd,
                     ## ?? gives NaN (sqrt(eta)) for low beta ?
                     newparams=list(beta=5,theta=1,sigma=1))[[1]]
    suppressMessages(m <- glmer(y~1+(1|f),
                                family=inverse.gaussian,
                                data=dd))
    set.seed(101)
    ## reference values updated for the dispersion-profiling fix (phi is now
    ## profiled rather than fixed at 1 for free-dispersion families), and
    ## again for disp_dof_correction=TRUE (now the default), which applies
    ## an n-qEff degrees-of-freedom correction on top -- see
    ## misc/Gamma_GLMM/README_Gamma_GLMMs.md -- and again for the corrected
    ## inverse Gaussian shape parameter (GH #1059)
    expect_equal(head(unlist(simulate(m))),
                 c(sim_11 = 0.45375712846596, sim_12 = 0.643955847552921,
                   sim_13 = 0.48547047543821,
                   sim_14 = 0.162810407574563, sim_15 = 0.252664951304902,
                   sim_16 = 0.990591805105446), tolerance=1e-7)
  })
}

## GH 631

test_that("sparse contrasts don't mess up predict()", {
  dd <- expand.grid(f = factor(1:101), rep1 = factor(1:2), rep2 = 1:2)
  dd$y <- suppressMessages(simulate(~1 + (rep1|f),
                   seed = 101,
                   newdata = dd,
                   newparams = list(beta = 1,
                                    theta = rep(1,3),
                                    sigma = 1),
                   family = gaussian)[[1]])
  m1 <- lmer( y ~ 1 + (1|f), data = dd)
  p1 <- predict(m1)
  p2 <- predict(m1, newdata = dd)
  expect_identical(p1, p2)
})
} ## testLevel > 1
test_that("prediction with . in formula + newdata",
{
  set.seed(101)
  mydata <- data.frame(
      groups = rep(1:3, each = 100),
      x = rnorm(300),
      dv = rnorm(300)
  )
  train_subset <- sample(1:300, 300 * .8)
  train <- mydata[train_subset,]
  test <- mydata[-train_subset,]
  mod <- lmer(dv ~ . - groups + (1 | groups), data = train)
  p1 <- predict(mod, newdata = test)
  mod2 <- lmer(dv ~ x + (1 | groups), data = train)
  p2 <- predict(mod2, newdata = test)
  expect_identical(p1, p2)
})

test_that("simulate with a factor with one level", {
    set.seed(1241)
    y <- factor(c(rep(0,1000), 1, rep(0,1000), 1), levels = c("0","1"))
    x <- rep(c("A","B"),each = 1001)
    mod <- glmer(y ~ 1 + (1|x),family = binomial,
                 control = glmerControl(check.conv.singular = "ignore"))
    s <- simulate(mod,newdata = data.frame(x = "A"), nsim = 10)
    ## very low mean, all simulated values zero
    expect_true(all(s == 0))
})


test_that("prediction standard error", {
  # note that predict.lm returns a list with 
  # fit, se.fit, df, residual.scale
  
  mod1 <- lmer(Petal.Width ~ Sepal.Length + (1 | Species), iris)
  p1 <- predict(mod1, se.fit = TRUE)
  p2 <- predict(mod1, se.fit = TRUE, newdata = iris)
  p3 <- predict(mod1, se.fit = TRUE, re.form = NA, newdata = iris)
  p4 <- predict(mod1, se.fit = TRUE, re.form = NA)
  p5 <- predict(mod1, se.fit = TRUE, re.form = ~(1 | Species))
  p6 <- predict(mod1, se.fit = TRUE, re.form = ~(1 | Species), newdata = iris)
  p7 <- predict(mod1, se.fit = TRUE, newdata = iris, random.only = TRUE)
  p8 <- predict(mod1, se.fit = TRUE, re.form = ~(1 | Species), random.only = TRUE)
  p9 <- predict(mod1, se.fit = TRUE, re.form = ~(1 | Species), newdata = iris, random.only = TRUE)

  expect_equal(unname(head(p1$se.fit)), 
               c(0.0271816400250223, 0.0272298862268211, 0.0286188379907626, 
                 0.0297645467444413, 0.0270330515271627, 0.0295876265523127))
  # re.form = NA
  expect_equal(unname(head(p3$se.fit)), 
               c(0.451147865048879, 0.451497971849052, 0.451930732595154, 0.452178035807842, 
                 0.451312573619068, 0.450778089845166))
  # random.only may need checking -- tolerance maybe too high for this?
  expect_equal(unname(p8$se.fit),
               rep(0.451569712647126, 150), tolerance = 0.001)
  expect_equal(p1, p2)  
  expect_equal(p3, p4)  
  expect_equal(p1, p5)  
  expect_equal(p1, p6)  
  expect_equal(p7, p8)  
  expect_equal(p7, p9)  
  
})

test_that("vcov(full = TRUE) and se.fit with a permuted Cholesky factor (GH #1013)", {
  ## joint covariance of (b, beta) from the dense mixed-model equations:
  ##   sigma^2 T H^{-1} T',  T = blockdiag(Lambda, I),
  ##   H = [Lambda'Z'WZ Lambda + I, Lambda'Z'WX; X'WZ Lambda, X'WX]
  dense_vcov_full <- function(fit) {
    w <- weights(fit, type = "working")
    X <- getME(fit, "X")
    Lambda <- as.matrix(getME(fit, "Lambda"))
    ZL <- as.matrix(getME(fit, "Z")) %*% Lambda
    q <- ncol(ZL)
    H <- rbind(cbind(crossprod(ZL, w * ZL) + diag(q), crossprod(ZL, w * X)),
               cbind(crossprod(X, w * ZL), crossprod(X, w * X)))
    Tm <- diag(q + ncol(X))
    Tm[seq_len(q), seq_len(q)] <- Lambda
    sigma(fit)^2 * Tm %*% solve(H, t(Tm))
  }
  cbpp$obs <- seq_len(nrow(cbpp))
  ## each fit has a fill-reducing permutation that is not the identity
  fits <- list(
    nested = lmer(strength ~ 1 + (1 | batch/cask), Pastes),
    ## unbalanced: in the full Penicillin data the permutation only
    ## reorders exchangeable plates, so the error does not show there
    crossed = lmer(diameter ~ 1 + (1 | plate) + (1 | sample),
                   Penicillin[-c(3, 30, 61, 95, 140), ]),
    glmm = glmer(cbind(incidence, size - incidence) ~ period +
                   (1 | herd) + (1 | obs), cbpp, family = binomial))
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    C <- dense_vcov_full(fit)
    ## call lme4's method explicitly: merDeriv (loaded by earlier tests)
    ## registers vcov.lmerMod/vcov.glmerMod with a different 'full'
    expect_equal(as.matrix(vcov.merMod(fit, full = TRUE)), C,
                 check.attributes = FALSE, tolerance = 1e-8, info = nm)
    ZX <- cbind(as.matrix(getME(fit, "Z")), getME(fit, "X"))
    expect_equal(suppressWarnings(predict(fit, se.fit = TRUE))$se.fit,
                 sqrt(rowSums((ZX %*% C) * ZX)),
                 check.attributes = FALSE, tolerance = 1e-8, info = nm)
  }
})

test_that("NA + re.form = NULL + simulate OK (GH #737)", {
    d <- lme4::sleepstudy
    d$Reaction[1] <- NA
    fm1 <- lmer(Reaction ~ Days + (Days | Subject), d)
    ss <- simulate(fm1, seed = 101, re.form = NULL)[[1]]
    expect_equal(c(head(ss)),
                   c(266.139101412856, 308.148180398426,
                     296.081377893883, 338.367909016478, 
                     360.294339946214, 401.91050930589))
    ss0 <- simulate(fm1, seed = 101, re.form = NA)[[1]]
    expect_equal(length(ss), length(ss0))
    ## correct dimensions with na.exclude as well ?
    fm2 <- update(fm1, na.action = na.exclude)
    ss2 <- simulate(fm2, seed = 101, re.form = NULL)[[1]]
    ss3 <- simulate(fm2, seed = 101, re.form = NA)[[1]]
    expect_equal(length(ss2), nrow(d))
    expect_equal(length(ss3), nrow(d))
})

test_that("simulate with na.exclude matches na.omit (weights not NA-padded)", {
    d <- sleepstudy
    d$Reaction[c(1, 5, 20)] <- NA
    d$w <- rep(1:3, length.out = nrow(d))
    fm_omit <- lmer(Reaction ~ Days + (1 | Subject), d, weights = w)
    fm_excl <- update(fm_omit, na.action = na.exclude)
    s_omit <- simulate(fm_omit, nsim = 2, seed = 101)
    s_excl <- simulate(fm_excl, nsim = 2, seed = 101)
    expect_equal(dim(s_excl), c(nrow(d), 2L))
    expect_equal(unname(as.matrix(na.omit(s_excl))),
                 unname(as.matrix(s_omit)))

    set.seed(101)
    dd <- data.frame(x = rnorm(100), f = factor(rep(1:10, 10)))
    dd$y <- rgamma(100, shape = 2, rate = 2 / exp(1 + 0.3 * dd$x))
    dd$y[c(3, 7)] <- NA
    g_omit <- glmer(y ~ x + (1 | f), dd, family = Gamma(link = "log"),
                    control = glmerControl(check.conv.singular = "ignore"))
    g_excl <- update(g_omit, na.action = na.exclude)
    gs_omit <- simulate(g_omit, seed = 101)
    gs_excl <- simulate(g_excl, seed = 101)
    expect_equal(nrow(gs_excl), nrow(dd))
    expect_equal(unname(gs_excl[[1]][-c(3, 7)]), unname(gs_omit[[1]]))
})

## GH 691 parts 1 and 2
test_that("predict works with factors in left-out REs", {
    set.seed(101)
    df2 <- data.frame(yield = rnorm(100),
                      lc = factor(rep(1:2, 50)),
                      g1 = factor(rep(1:10, 10)),
                      g3 = factor(rep(1:10, each = 10)))
    m1B <- suppressWarnings(lmer(yield ~ 1 + ( 1 | g1) + (lc |g3), data  = df2,
                control = lmerControl(check.conv.singular = "ignore")))
    expect_equal(head(predict(m1B, re.form = ~(1|g1)),1),
                 c(`1` = 0.146787496519465),
                 tolerance = 1e-4)
})

test_that("predict works with dummy() in left-out REs", {
    set.seed(101)
    df3 <- data.frame(v1 = rnorm(100),
       		  v3 = factor(rep(1:10, each = 10)),
		  v4 = factor(rep(1:2, each = 50)),
		  v5 = factor(rep(1:10, 10)))
    m1C  <- lmer(v1~(1|v3) + (0+dummy(v4,"1")|v5),
                 data = df3,
                 control=lmerControl(check.nobs.vs.nlev="ignore",
                                     check.nobs.vs.nRE="ignore",
                                     check.conv.singular = "ignore"))
    expect_equal(head(predict(m1C, re.form = ~1|v3), 1),
                 c(`1` = -0.035719520719991))
})

test_that("predict se.fit on response scale", {
  p1 <- suppressWarnings(
    predict(fit_cbpp_1, type = "link", se.fit = TRUE))
  p2 <- suppressWarnings(
    predict(fit_cbpp_1, type = "response", se.fit = TRUE))
  p3 <- suppressWarnings(
    predict(fit_cbpp_1, type = "response", newdata = cbpp, se.fit = TRUE))
  expect_identical(p2$se.fit, p3$se.fit)
  expect_equal(p1$se.fit*binomial()$mu.eta(p1$fit), p2$se.fit)
})


test_that("predictions work with se.fit and subset of grouping variable levels", {
  ## Idea: when predicting where the newdata has less groups than what
  ## the full model accounted for, Cmat needs to be subsetted to match
  ## the dimensions for cbind(Z, X)
  ## Code inspired: https://github.com/lme4/lme4/issues/866#issue-3358828496
  set.seed(123)
  dat <- data.frame(
    outcome = rbinom(n = 100, size = 1, prob = 0.35),
    var_binom = as.factor(rbinom(n = 100, size = 1, prob = 0.7)),
    var_cont = rnorm(n = 100, mean = 10, sd = 7),
    grp = as.factor(sample(letters[1:4], size = 100, replace = TRUE))
  )
  m1 <- lme4::glmer(
    outcome ~ var_binom + var_cont + (1 | grp),
    data = dat,
    family = binomial(link = "logit")
  )
  ## d <- insight::get_datagrid(m1, "var_binom", include_random = TRUE)
  d <- data.frame(var_binom = factor(0:1),
                  var_cont = c(9.24717241397544, 9.24717241397544),
                  grp = factor(c("a","b"), levels = letters[1:4]))
  
  pp <- suppressWarnings(predict(m1, newdata = d, se.fit = TRUE))
  expect_equal(pp, list(fit = c(`1` = -0.433821571187245, `2` = -0.599345208646073),
                        se.fit = c(`1` = 0.425542869767524, `2` = 0.277942375835559)),
               tol = 1e-5)
  
  d2 <- dat[sample(1:nrow(dat), size = 20),]
  d2 <- d2[!("c" == d2$grp), ]
  
  pp2 <- suppressWarnings(predict(m1, newdata = d2, se.fit = TRUE))
  expect_identical(lengths(pp2), c(fit=16L, se.fit=16L))

  expect_equal(lapply(pp2, head, 2),
               list(fit = c(`37` = -0.510995123191198, `29` = -0.570421417853284),
                    se.fit = c(`37` = 0.515109410757795, `29` = 0.325875971363831)),
               tol = 1e-5)

  set.seed(123)
  dat2 <- expand.grid(
    grp.1 = factor(c("a.1", "b.1", "c.1", "d.1")),
    grp.2 = factor(c("a.1", "b.1", "c.1", "d.1")),
    rep = 1:10)
  dat2$y <- simulate(~ 1 + (1|grp.1) + (1|grp.2),
                     family = binomial,
                     newdata = dat2,
                     newparams = list(beta = 0, theta = c(1, 1)))[[1]]
 
  m2 <- lme4::glmer(
    y ~ 1 + (1|grp.1) + (1|grp.2),
    data = dat2,
    family = binomial(link = "logit")
  )

  dsub <- expand.grid(
    grp.1 = c("a.1", "b.1"), 
    grp.2 = c("a.1", "b.1"))

  p1 <- suppressWarnings(predict(m2, newdata = dsub, se.fit = TRUE))
  p2 <- suppressWarnings(predict(m2, se.fit = TRUE))
  ss <- subset(dat2, grp.1 %in% c("a.1", "b.1") & grp.2 %in% c("a.1", "b.1"))
  w <- as.numeric(rownames(ss)[1:4])

  expect_equal(lapply(p2, function(x) x[w]), p1,
               check.attributes = FALSE)

  ## Example: we have grouping variables g1 and g2 which each have levels a, b, c, d. 
  ## This safeguards cases if we ask for levels a, b in g1 and b, c in g2
  set.seed(1)
  
  dat3 <- expand.grid(
    g1 = factor(c("a", "b", "c", "d")),
    g2 = factor(c("a", "b", "c", "d")),
    rep = 1:10
  )
  
  dat3$y <- simulate(~ 1 + (1|g1) + (1|g2),
                     family = binomial,
                     newdata = dat3,
                     newparams = list(beta = 0, theta = c(1, 1)))[[1]]
  
  m3 <- lme4::glmer(
    y ~ 1 + (1|g1) + (1|g2),
    data = dat3,
    family = binomial(link = "logit")
  )
  
  dsub2 <- expand.grid(
    g1 = c("a", "b"), 
    g2 = c("c", "d"))
  
  tp1 <- suppressWarnings(predict(m3, se.fit = TRUE))
  tp2 <- suppressWarnings(predict(m3, newdata = dsub2, se.fit = TRUE))
  
  ss2 <- subset(dat3, g1 %in% c("a", "b") & g2 %in% c("c", "d"))
  w2 <- as.numeric(rownames(ss2)[1:4])
  
  expect_equal(lapply(tp1, function(x) x[w2]), tp2,
               check.attributes = FALSE)
  
  ## Case where there are multiple grouping variables
  set.seed(1)
  sleepstudy$Subject2 <- rep(1:5, each = 36)
  
  m5 <- lmer(Reaction ~ Days + (1 + Days | Subject) +  
               (1 | Subject2), data = sleepstudy)

  d <- sleepstudy[sample(1:nrow(sleepstudy), size = 30), ]
  
  pms1 <- predict(m5, se.fit = TRUE, re.form = NULL, 
          allow.new.levels = FALSE)
  pms2 <- predict(m5, newdata = d, se.fit = TRUE, re.form = NULL, 
          allow.new.levels = FALSE)
  psw <- as.numeric(rownames(d))
  expect_equal(lapply(pms1, function(x) x[psw]), pms2, check.attributes = FALSE)
  
  ## Case where we are adding new levels
  lm1 <- lmer(Reaction ~ Days + (1 + Days | Subject), data = sleepstudy)
  d373 <- data.frame(Days = 0, Subject = "373")
  pred373 <- predict(lm1, newdata = d373, se.fit = TRUE, re.form = NULL, 
          allow.new.levels = TRUE)
  expected_373 <- fixef(lm1)["(Intercept)"] + fixef(lm1)["Days"] * d373$Days
  expect_equal(pred373$fit, expected_373, check.attributes = FALSE, 
               tol = 10e-16)
  
  ## Extending previous example: multiple new levels for different groups
  dsub3 <- expand.grid(
    g1 = c("k", "m"), 
    g2 = c("k", "m"))
  
  tp3 <- suppressWarnings(predict(m3, newdata = dsub3, se.fit = TRUE, 
                           allow.new.levels = TRUE))
  expected_tp3 <- fixef(m3)["(Intercept)"]
  
  expect_true(all(tp3$fit == expected_tp3))
  
  ## Case where user specified allow.new.levels = TRUE but 
  ## but no new levels were actually added
  tp4 <- suppressWarnings(predict(m3, se.fit = TRUE,
                                  allow.new.levels = TRUE))
  ## Ideally: predictions should remain the same as before.
  expect_equal(lapply(tp4, function(x) x[w2]), tp2,
               check.attributes = FALSE)
  
  ## Test that this also works under glmer.
  gm1 <- glmer(round(Reaction) ~ Days + (1 + Days | Subject), 
               data = sleepstudy, family = poisson)
  d2 <- data.frame(Days = 0, Subject = "373")
  gp1 <- suppressWarnings(predict(gm1, newdata = d2, se.fit = TRUE, 
                                  re.form = NULL, allow.new.levels = TRUE))
  expected_gp1 <- fixef(gm1)["(Intercept)"]
  expect_true(all(gp1$fit == expected_gp1))
})


test_that("simulation works with AR1", {
  skip_if(testLevel < 2)
  form <- Reaction ~ Days + ar1(0+factor(Days)|Subject)
  dd <- expand.grid(Subject = 1:100, Days = 1:20)
  s2 <- simulate(form[-2],
                 newdata = dd,
                 newparams = list(beta = c(0, 1),
                                  par = c(30, 0.5),
                                  sigma = 0.1),
                 seed = 101)
  dd$Reaction <- s2[[1]]
  ## the finite-difference Hessian can be indefinite here on some platforms,
  ## giving spurious convergence warnings; skip the derivative checks
  m1 <- lmer(form, data = dd, control = lmerControl(calc.derivs = FALSE))
  expect_equal(getME(m1, "par"),
               c(`Subject.*` = 41.51375093795063, Subject.rho = 0.47173954902469345),
               tolerance = 1e-3)
})

test_that("simulation works with 'par'", {
  form <- Reaction ~ Days + ar1(0+factor(Days)|Subject)
  m1 <- lmer(form, data = sleepstudy)

  s1 <- simulate( form[-2],
                 newdata = sleepstudy,
                 newparams = list(beta = c(0, 1),
                                  theta = getME(m1, "theta"),
                                  sigma = 1),
                 seed = 101)[[1]]
  s2 <- simulate(form[-2],
                 newdata = sleepstudy,
                 newparams = list(beta = c(0, 1),
                                  par = getME(m1, "par"),
                                  sigma = 1),
                 seed = 101)[[1]]
  expect_equal(s1, s2)

})

test_that("se.fit is padded like fit under na.exclude", {
  d <- sleepstudy
  d$Reaction[c(5, 77)] <- NA
  fit_ex <- lmer(Reaction ~ Days + (Days | Subject), d, na.action = na.exclude)
  fit_cc <- lmer(Reaction ~ Days + (Days | Subject), d[-c(5, 77), ])
  p_ex <- predict(fit_ex, se.fit = TRUE)
  p_cc <- predict(fit_cc, se.fit = TRUE)
  expect_identical(lengths(p_ex), c(fit = 180L, se.fit = 180L))
  expect_identical(which(is.na(p_ex$se.fit)), which(is.na(p_ex$fit)))
  expect_equal(unname(p_ex$se.fit[-c(5, 77)]), unname(p_cc$se.fit))
  ## NA in newdata, na.exclude at predict time
  nd <- sleepstudy[1:10, ]
  nd$Days[3] <- NA
  p_nd <- predict(fit_cc, newdata = nd, se.fit = TRUE, na.action = na.exclude)
  expect_identical(lengths(p_nd), c(fit = 10L, se.fit = 10L))
  expect_identical(unname(which(is.na(p_nd$se.fit))), 3L)
  expect_equal(unname(p_nd$se.fit[-3]),
               unname(predict(fit_cc, newdata = nd[-3, ], se.fit = TRUE)$se.fit))
})

test_that("predict with newdata uses an offset given as an argument (GH #447)", {
  set.seed(101)
  d <- sleepstudy
  d$o <- rnorm(nrow(d))
  nd <- d
  nd$o <- nd$o + 5
  m_arg  <- lmer(Reaction ~ Days + (Days | Subject), d, offset = o)
  m_term <- lmer(Reaction ~ Days + offset(o) + (Days | Subject), d)
  expect_equal(predict(m_arg, newdata = d), fitted(m_arg))
  expect_equal(predict(m_arg, newdata = nd), predict(m_term, newdata = nd))
  expect_equal(predict(m_arg, newdata = nd, re.form = NA),
               predict(m_term, newdata = nd, re.form = NA))
  expect_equal(simulate(m_arg, newdata = nd, seed = 1),
               simulate(m_term, newdata = nd, seed = 1))
  dp <- data.frame(g = factor(rep(1:20, each = 6)), x = rnorm(120),
                   t = rexp(120) + 0.5)
  dp$y <- rpois(120, dp$t * exp(0.3 * dp$x + rnorm(20, sd = 0.5)[dp$g]))
  g_arg <- glmer(y ~ x + (1 | g), dp, poisson, offset = log(t))
  g_term <- glmer(y ~ x + offset(log(t)) + (1 | g), dp, poisson)
  expect_equal(predict(g_arg, newdata = dp, type = "response"), fitted(g_arg))
  dp2 <- dp
  dp2$t <- 2 * dp2$t
  expect_equal(predict(g_arg, newdata = dp2), predict(g_term, newdata = dp2))
})

test_that("partial re.form rebuilds each term with its own theta (GH #1025)", {
    ## the Lambdat block of each rebuilt term must equal that term's block of
    ## the fitted Lambdat; simulate() scales the draws of omitted terms by it.
    ## cs() and ar1() 3x3 terms have length(par) < length(theta).
    set.seed(20261121)
    d <- expand.grid(a = factor(1:15), b = factor(1:10), r = 1:3)
    d$x <- rnorm(nrow(d)); d$z <- rnorm(nrow(d)); d$tf <- factor(d$r)
    d$y <- rnorm(15)[d$a] + rnorm(10, sd = 0.5)[d$b] * (1 + d$x) + rnorm(nrow(d))
    d$cnt <- rpois(nrow(d), exp(0.5 + rnorm(15, sd = 0.5)[d$a] +
                                rnorm(10, sd = 0.3)[d$b]))
    fits <- suppressWarnings(suppressMessages(list(
        us    = lmer(y ~ x + (1 | a) + (1 + x | b), d),
        usrev = lmer(y ~ x + (1 + x | b) + (1 | a), d),
        cs    = lmer(y ~ x + (1 | a) + cs(1 + x + z | b), d),
        ar1   = lmer(y ~ x + (1 | a) + ar1(0 + tf | b), d),
        pois  = glmer(cnt ~ 1 + (1 | a) + (1 + x | b), d, family = poisson))))
    for (nm in names(fits)) {
        fit <- fits[[nm]]
        L <- getME(fit, "Lambdat"); Gp <- getME(fit, "Gp")
        bars <- reformulas::findbars_x(formula(fit), specials = lme4:::lme4_specials,
                                       default.special = "us", target = "|")
        for (b in bars) {
            nr <- lme4:::mkNewReTrms(fit, NULL, as.formula(call("~", b)))
            ## each grouping factor has a single term in these models
            j <- match(names(nr$flist), names(fit@cnms))
            idx <- (Gp[j] + 1):Gp[j + 1]
            expect_equal(as.matrix(nr$Lambdat), as.matrix(L[idx, idx]),
                         ignore_attr = TRUE,
                         label = paste(nm, deparse(b)))
        }
    }
})

test_that("subsetTheta() matching rules (GH #1025)", {
    ## two terms for Subject, so no fallback to grouping factors
    fm <- lmer(Reaction ~ Days + (1 | Subject) + (0 + Days | Subject), sleepstudy)
    th <- unname(getME(fm, "theta"))
    rc <- lme4:::getReCovs(fm)
    ## term identified by its columns, not position
    rt <- list(cnms = fm@cnms[2], reCovs = rc[2])
    expect_equal(lme4:::subsetTheta(fm, rt), th[2])
    ## columns not in the fit
    rt <- list(cnms = list(Subject = "x"), reCovs = rc[1])
    expect_null(lme4:::subsetTheta(fm, rt))
    ## repeated identical terms are matched in order
    fm2 <- suppressWarnings(
        lmer(diameter ~ (1 | plate) + (1 | plate) + (1 | sample), Penicillin,
             control = lmerControl(check.conv.hess = "ignore",
                                   check.conv.grad = "ignore")))
    rt <- list(cnms = fm2@cnms, reCovs = lme4:::getReCovs(fm2))
    expect_equal(lme4:::subsetTheta(fm2, rt), unname(getME(fm2, "theta")))
    ## renamed columns (as in gamm4 fits): matched by the grouping factor
    ## when it has a single term
    fm3 <- lmer(Reaction ~ Days + (Days | Subject), sleepstudy)
    rt <- list(cnms = list(Subject = c("a", "b")), reCovs = lme4:::getReCovs(fm3))
    expect_equal(lme4:::subsetTheta(fm3, rt), unname(getME(fm3, "theta")))
})

test_that("point predictions match grouping labels in new data (GH #616)", {
    dat <- transform(sleepstudy, group = as.integer(Subject))
    fit <- lmer(Reaction ~ Days + (Days | group), data = dat)
    expected <- predict(fit)
    character_dat <- transform(dat, group = as.character(group))
    reversed_dat <- transform(dat, group = factor(group, levels = rev(unique(group))))

    expect_equal(predict(fit, character_dat), expected)
    expect_equal(predict(fit, reversed_dat), expected)
    expect_equal(predict(fit, character_dat, se.fit = TRUE)$fit, expected)

    i <- c(11L, 91L, 121L)
    subset_dat <- character_dat[i, ]
    expect_equal(predict(fit, subset_dat), expected[i])

    subset_dat$group[3] <- "19"
    expect_error(predict(fit, subset_dat), "new levels detected in newdata: 19")
    population <- predict(fit, subset_dat, re.form = NA)
    expect_equal(predict(fit, subset_dat, allow.new.levels = TRUE),
                 c(expected[i[1:2]], population[3]))
})
                     
test_that("predict(na.action = na.pass) with newdata = NULL keeps all rows (GH #505)", {
  d <- sleepstudy
  d$Reaction[3] <- NA
  d$Days[10] <- NA
  m <- lmer(Reaction ~ Days + (Days | Subject), d)
  p <- predict(m, na.action = na.pass)
  expect_equal(length(p), nrow(d))
  ## NA only where a predictor is missing
  expect_identical(unname(which(is.na(p))), 10L)
  expect_equal(unname(p[-c(3, 10)]), unname(predict(m)))
  expect_equal(unname(p), unname(predict(m, newdata = d)))
  ## default behaviour is unchanged
  expect_equal(length(predict(m)), nrow(d) - 2)
  ## fits with na.exclude, and GLMMs
  m2 <- update(m, na.action = na.exclude)
  expect_equal(length(predict(m2, na.action = na.pass)), nrow(d))
  gd <- cbpp
  gd$size[2] <- NA
  g <- glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), gd,
             family = binomial)
  expect_equal(length(predict(g, na.action = na.pass)), nrow(gd))
  ## data that cannot be recovered
  m4 <- lmer(Reaction ~ Days + (Days | Subject), data = d)
  m4@call$data <- quote(nonexistent_data_object)
  expect_error(predict(m4, na.action = na.pass), "cannot recover")
})
                      
test_that("conditional predictions and simulations work after subset (#1065)", {
    set.seed(1)
    d <- data.frame(x = rnorm(200), g = factor(sample(1:10, 200, TRUE)))
    d$y <- rpois(200, exp(0.5 + d$x))
    m <- glmer(y ~ x + (1|g), data = d, family = poisson, subset = x > 0)
    expect_equal(predict(m, re.form = ~(1|g)), predict(m))
    expect_equal(nrow(simulate(m, re.form = NULL)), nobs(m))
    expect_equal(nrow(simulate(m, use.u = TRUE)), nobs(m))
    ml <- lmer(y ~ x + (1|g), data = d, subset = x > 0)
    expect_equal(predict(ml, re.form = ~(1|g)), fitted(ml))
    ## a missing value inside the subset is padded back with na.exclude
    d$x2 <- d$x
    d$x2[c(3, 50, 120)] <- NA
    mn <- lmer(y ~ x2 + (1|g), data = d, subset = x > 0, na.action = na.exclude)
    pn <- predict(mn, re.form = ~(1|g))
    expect_equal(pn, fitted(mn))
    expect_equal(sum(is.na(pn)), sum(is.na(d$x2[d$x > 0])))
})
