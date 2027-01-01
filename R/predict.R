## test for no-random-effect specification: TRUE if NA or ~0, other
## possibilities are NULL or a non-trivial formula
isRE <- function(re.form) {
    isForm <- inherits(re.form, "formula")
    (is.null(re.form) || isForm || !is.na(re.form)) &&
    (!isForm || length(re.form) != 2L || !identical(re.form[[2L]], 0))
}

if(FALSE) {
isRE(NA)   ## FALSE
isRE(~0)   ##  "
isRE(~y+x) ## TRUE
isRE(NULL) ##  "
isRE(~0+x) ##  "
}

## for now, copied from reformulas:
##  'specials'/'default.special' need to be passed through,
##  can't be easily hacked
safe_length <- function(x) length(unclass(x))

my_reOnly <- function(f, response=FALSE, bracket=TRUE, doublevert_split = TRUE, specials=character(0), default.special = NULL) {
    ee <- environment(f)
    flen <- safe_length(f)
    f2 <- f[[2]]
    if (bracket) {
        xdv <- if (doublevert_split) "split" else "diag_special"
        fb <- findbars_x(f, expand_doublevert_method = xdv,
                         specials = specials, default.special = default.special)
        f <- lapply(fb, reformulas::makeOp, quote(`(`)) ## bracket-protect terms
    }
    f <- reformulas::sumTerms(f)
    if (response && flen==3) {
        form <- reformulas::makeOp(f2, f, quote(`~`))
    } else {
        form <- reformulas::makeOp(f, quote(`~`))
    }
    ## form may be a 'language' object by now ...
    form <- as.formula(form)
    environment(form) <- ee
    return(form)
}
  
## Random Effects formula only
## wrapper for reformulas (next version should handle environment protection properly ...
lme4_reOnly <- function(form, ...) {
  my_reOnly(form, ..., specials = lme4_specials, doublevert_split = (getDoublevertDefault()=="split"))
}

## '...' may contain fixed.only=TRUE, random.only=TRUE, ..
get.orig.levs <- function(object, FUN=levels, newdata=NULL, sparse = FALSE, ...) {
    Terms <- terms(object, data = newdata, ...)
    mf <- model.frame(object, ...)
    isFac <- vapply(mf, is.factor, FUN.VALUE=TRUE)
    ## ignore response variable
    isFac[attr(Terms,"response")] <- FALSE
    mf <- mf[isFac]
    hasSparse <- any(grepl("sparse", names(formals(FUN))))   # check if FUN has sparse argument
    orig_levs <- if (any(isFac) && hasSparse) lapply(mf, FUN, sparse = sparse) else if(any(isFac) && !hasSparse) lapply(mf, FUN) # else NULL
    ## if necessary (allow.new.levels ...) add in new levels
    if (!is.null(newdata)) {
        for (n in names(mf)) {
            orig_levs[[n]] <- c(orig_levs[[n]],
                                setdiff(unique(as.character(newdata[[n]])),orig_levs[[n]]))
        }
    }
    ## more clues about factor-ness of terms
    if(!is.null(orig_levs)) attr(orig_levs,"isFac") <- isFac
    orig_levs
}


## Force new parameters into a merMod object
## (should this be an S3 method?):   params(object) <- newvalue
## @param object
## @param params a list of the form specified by \code{start} in
## \code{\link{lmer}} or \code{\link{glmer}} (i.e. a list containing
## theta and/or beta; maybe eventually further parameters ...
## What updating do we have to do in order to make the resulting object
## consistent/safe?
## TODO: What kind of checking of input do we have to do?  (Abstract from
## lmer/glmer code ...)
## TODO: make sure this gets updated when the parameter structure changes
## from (theta, beta) to alpha=(theta, beta, phi)
## @param inplace logical specifying if object should be modified in place; not yet
## @param subset logical; needs to be true, if only parts of params are to be reset
## @param requireSigma logical; if TRUE, error if \code{object} has an
## estimated scale/dispersion parameter and \code{params$sigma} is not
## specified, rather than silently retaining \code{object}'s existing
## sigma. Used for "de novo" simulation from a formula (where there is no
## meaningful existing sigma to fall back on); left \code{FALSE} for
## \code{predict()}/\code{simulate()} on an already-fitted object, where
## silently keeping the existing sigma is the correct (and relied-upon,
## e.g. by \pkg{glmertree}'s internal backfitting) behavior.
## @examples
## fm1 <- lmer(Reaction ~ Days + (Days|Subject), sleepstudy)
## fm1M <- setParams(fm1,list(theta=rep(1,3)))
## getME(fm1M,"theta")
## getME(fm1,"theta") ## check that original didn't get messed up
## ## check that @resp and @pp are the only reference class slots ...
## sapply(slotNames(fm1),function(x) class(slot(fm1,x)))
setParams <- function(object, params, inplace=FALSE, subset=FALSE, requireSigma=FALSE) {
    pNames <- c("beta", "theta", "par")
    if (object@devcomp$dims[["useSc"]]) {
        pNames <- c(pNames, "sigma")
        if (requireSigma && is.null(params$sigma)) {
            stop("must specify sigma when using a family with an estimated scale/dispersion parameter")
        }
    }
    if (!is.list(params) || length(setdiff(names(params), pNames)) > 0)
        stop("params should be specifed as a list with elements from ",
             "{",paste(shQuote(pNames),collapse=", "),"}")
    if (!subset && (is.null(params$beta) || (is.null(params$theta) && is.null(params$par)))) {
        warning("some parameters not specified in setParams()")
    }
    nbeta <- length(object@pp$beta(1))
    ntheta <- length(object@pp$theta)
    npar <- getParLength(object)
    
    lengthTestFun <- function(nm, expected_len) {
      x <- params[[nm]]
      if (!is.null(x) && length(x) != expected_len) {
        stop(sprintf("length mismatch in %s (%d != %d)",
                     nm, length(x), expected_len))
      }
      return(x)
    }

    beta <- lengthTestFun("beta", nbeta)
    if (!is.null(params$theta) && !is.null(params$par)) {
      stop("should specify exactly one of 'theta' and 'par'")
    }
    theta <- lengthTestFun("theta", ntheta)
    par <- lengthTestFun("par", npar)

    matchNames <- function(x,tn,vecname="theta") {
        if (!is.null(pn <- names(x))) {
            if (!setequal(pn,tn)) {
                ## pn.not.tn <- setdiff(pn,tn)
                ## tn.not.pn <- setdiff(tn,pn)
                ## TO DO: more detail?
                stop("mismatch between ",shQuote(vecname)," parameter vector names and internal names (",
                     paste(tn,collapse=","),")")
            }
            x <- x[tn]  ## reorder
        }
        ## no longer issue warning if unnamed ...
        return(x)
    }
    theta <- matchNames(theta, getThetaNames(object), "theta")
    beta <- matchNames(beta,colnames(getME(object,"X")),"beta")
    sigma <- params$sigma
    if(inplace) {
        stop("modification in place (copy=FALSE) not yet implemented")
    } else { ## copy :
        newObj <- object
        ## make a copy of the reference class slots to
        ##  decouple them from the original object
        newObj@pp <- newObj@pp$copy()
        newObj@resp <- newObj@resp$copy()
        if (!is.null(beta)) {
            if (!is.null(s <- getScaling(object@pp$X)))
                beta <- scaleBeta(beta, s)
            newObj@pp$setBeta0(beta)
            newObj@beta <- beta
        }
        if (!is.null(par)) {
          ## replace NULL theta with computed values
          theta <- mkMkTheta(getReCovs(object))(par)
        }
        if (!is.null(theta)) {
            ## where does theta live and how do I set it?
            ## (1) in .@theta
            ## (2) in .@pp$theta
            newObj@theta <- theta
            newObj@pp$setTheta(theta)
        }
        if (!is.null(sigma)) {
            snm <- if (object@devcomp$dims[["REML"]]) "sigmaREML" else "sigmaML"
            newObj@devcomp[["cmp"]][snm] <- sigma
        }
        return(newObj)
    }
}


## Make new random effect terms from specified object and new data,
## possibly omitting some random effect terms
## @param object fitted model object
## @param newdata (optional) data frame containing new data
## @param re.form formula specifying random effect terms to include (NULL=all, ~0)
## @param na.action
##
## @note Hidden; _only_ used (twice) in this file
mkNewReTrms <- function(object, newdata,
                        re.form=NULL,
                        na.action=na.pass,
                        allow.new.levels=FALSE,
                        sparse = max(lengths(orig.random.levs)) > 100)
{
    ## construct (fixed) model frame in order to find out whether there are
    ## missing data/what to do about them
    ## need rfd to inherit appropriate na.action; need grouping
    ## variables as well as any covariates that are included
    ## in RE terms
    ## FIXME: mfnew is new data frame, rfd is processed new data
    ##        why do we need both/what is each doing/how do they differ?
    ##        rfd is *only* used in mkReTrms
    ##        mfnew is *only* used for its na.action attribute (!) [fixed only]
    ##        using model.frame would mess up matrix-valued predictors (GH #201)
    fixed.na.action <- NULL
    re.form <- re.form %||% lme4_reOnly(formula(object))
    if (is.null(newdata)) {
        rfd <- mfnew <- model.frame(object)
        fixed.na.action <- attr(mfnew,"na.action")
    } else {
        if (!identical(na.action,na.pass)) {
            ## only need to re-evaluate for NAs if na.action != na.pass
            ## drop 1-col matrix columns (e.g. from scale()) before calling model.frame():
            ## poly() with pre-specified coefs (stored in predvars) rejects matrix input
            ## even though it accepted it during initial fitting (GH#948)
            newdata_mf <- newdata
            newdata_mf[] <- lapply(newdata_mf, drop)
            mfnew <- model.frame(delete.response(terms(object, fixed.only=TRUE)),
                                 newdata_mf, na.action=na.action)
            fixed.na.action <- attr(mfnew,"na.action")
        }
        ## make sure we pass na.action with new data
        ## it would be nice to do something more principled like
        ## rfd <- model.frame(~.,newdata,na.action=na.action)
        ## but this adds complexities (stored terms, formula, etc.)
        ## that mess things up later on ...
        ## rfd <- na.action(get_all_vars(delete.response(terms(object,fixed.only=FALSE)), newdata))
        newdata.NA <- newdata
        if (!is.null(fixed.na.action)) {
            newdata.NA <- newdata.NA[-fixed.na.action,]
        }
        tt <- delete.response(terms(object, random.only=TRUE))
        orig.random.levs <- get.orig.levs(object, random.only=TRUE, newdata=newdata.NA)
        orig.random.cntr <- get.orig.levs(object, random.only=TRUE,
                                          FUN=contrasts, sparse=sparse)
        ## need to let NAs in RE components go through -- they're handled downstream
        if (inherits(re.form,"formula")) {
            ## We use the RE terms *from the original model fit* to construct
            ##  the model frame. This is good for preserving predvars information,
            ##  getting interactions constructed correctly, etc etc etc,
            ##  but can fail if a partial RE specification is used and some of the variables
            ##  in the original RE form are missing from 'newdata' ...
            ##  Fill them in as necessary. Filling in NA is OK - these vars won't actually
            ##  be used later ...
            pv <- attr(tt,"predvars")
            for (i in 2:(length(pv))) {
                missvars <- setdiff(all.vars(pv[[i]]), all.vars(re.form))
                for (mv in missvars) {
                    newdata.NA[[mv]] <- NA
                }
            }
        }

        ## see comments about why suppressWarnings() is needed below ...
        rfd <- suppressWarnings(
            model.frame(tt, newdata.NA, na.action=na.pass, xlev=orig.random.levs))
        ## restore contrasts (why???)
        ## find *factor* variables involved in terms (left-hand side of RE formula): reset their contrasts
        ## only interested in components in re.form, not al REs
        ff <- re.form  ## was: formula(object,random.only=TRUE)
        termvars <- unique(unlist(lapply(reformulas::findbars(ff), function(x) all.vars(x[[2]]))))
        for (fn in Reduce(intersect, list(
                              names(orig.random.cntr), termvars, names(rfd)))) {
            ## a non-factor grouping variable *may* sneak in here via simulate(...)
            if (!is.factor(rfd[[fn]])) rfd[[fn]] <- factor(rfd[[fn]])
            contrasts(rfd[[fn]]) <- orig.random.cntr[[fn]]
        }

        if (!is.null(fixed.na.action))
            attr(rfd,"na.action") <- fixed.na.action
        ##
        ## ## need terms to preserve info about spline/orthog polynomial bases
        ## attr(rfd,"terms") <- terms(object)
        ## ## ... but variables list messes things up; can we fix it?
        ## vlist <- lapply(all.vars(terms(object)), as.name)
        ## attr(attr(rfd,"terms"),"variables") <-  as.call(c(quote(list), vlist))
        ##
        ## take out variables that appear *only* in fixed effects
        ## all.v <- all.vars(delete.response(terms(object,fixed.only=FALSE)))
        ## ran.v <- vapply(findbars(formula(object)),all.vars,"")
        ## fix.v <- all.vars(delete.response(terms(object,fixed.only=TRUE)))
        ## rfd <- model.frame(delete.response(terms(object,fixed.only=FALSE)),
        ## newdata,na.action=na.action)
    }
    if (inherits(re.form, "formula")) {
        ## DROP values with NAs in fixed effects
        if (length(fixed.na.action) > 0) {
            newdata <- newdata[-fixed.na.action,]
        }
        ## note: mkReTrms automatically *drops* unused levels
        bb1 <- findbars_x(re.form, specials = lme4_specials,
                      default.special = "us", target = "|",
                      expand_doublevert_method = getDoublevertDefault())
        bb0 <- lapply(bb1, `[[`, 2L)
        reTrms <- reformulas::mkReTrms(bb0, rfd, calc.lambdat = FALSE)
        bb1 <- bb1[reTrms$ord] # reorder to match mkReTrms internal ordering
        reTrms <- upReTrms(reTrms, bb1) # local calc.lambdat=TRUE step

        ## Lind indexes the theta vector of the *rebuilt* term list, which
        ## differs from the fitted theta when re.form omits terms (GH #1025)
        theta_sub <- subsetTheta(object, reTrms)
        if (is.null(theta_sub)) {
            reTrms$Lambdat <- NULL
        } else {
            reTrms$Lambdat@x <- theta_sub[reTrms$Lind]
        }
        if (!allow.new.levels && any(vapply(reTrms$flist, anyNA, NA)))
            stop("NAs are not allowed in prediction data",
                 " for grouping variables unless allow.new.levels is TRUE")
        ns.re <- names(re <- ranef(object, condVar = FALSE))
        nRnms <- names(Rcnms <- reTrms$cnms)
        if (!all(nRnms %in% ns.re))
            stop("grouping factors specified in re.form that were not present in original model")
        new_levels <- lapply(reTrms$flist, function(x) levels(factor(x)))
        ## fill in/delete levels as appropriate
        re_x <- Map(function(r,n) levelfun(r,n,
                                           allow.new.levels=allow.new.levels),
                    re[names(new_levels)],
                    new_levels)
        ## pick out random effects values that correspond to
        ##  random effects incorporated in re.form ...
        ## NB: Need integer indexing, as nRnms can be duplicated: (age|Subj) + (sex|Subj) :
        hacked_names <- FALSE
        get_re <- function(rname, cnms) {
            nms <- names(re[[rname]])
            if (identical(cnms,"(Intercept)") && length(nms)==1 && grepl("^s(.*)$",nms)) {
                ## HACK to allow gamm4 prediction
                hacked_names <<- TRUE
                cnms <- nms
            }
            miss_names <- setdiff(cnms, nms)
            if (length(miss_names)>0) {
                stop("random effects specified in re.form that were not present in original model ",
                     paste(miss_names, collapse=", "))
            }
            t(re_x[[rname]][,cnms]) ## transpose to make sure unlisting works
        }
        re_new <- unlist(Map(get_re, nRnms, Rcnms))
        ## only issue warning once per prediction ...
        if (hacked_names) warning("modified RE names for gamm4 prediction")
    }
    Zt <- reTrms$Zt
    attr(Zt, "na.action") <- attr(re_new, "na.action") <- fixed.na.action
    list(Zt=Zt, b=re_new, Lambdat = reTrms$Lambdat, flist = reTrms$flist)
}

## theta for a rebuilt (possibly partial) list of random-effects terms,
## assembled from the fitted model's theta blocks: each rebuilt term is
## matched to the fitted term with the same grouping factor and columns.
## Repeated terms, e.g. (1|g) + (1|g), are matched in order of occurrence.
## gamm4 renames the columns of smooth terms in the fitted object, so if the
## columns don't match, terms are matched by grouping factor alone, but only
## when each grouping factor has a single term in the fit.
## Returns NULL if some term has no match; only simulate() needs the result.
## @param object fitted model object
## @param reTrms rebuilt terms (from mkReTrms() and upReTrms())
subsetTheta <- function(object, reTrms) {
    termKey <- function(cnms)
        paste(names(cnms), vapply(cnms, paste, "", collapse = "\r"), sep = "\n")
    ## append occurrence number: the i-th copy of a key matches the i-th copy
    occKey <- function(key)
        paste(key, ave(seq_along(key), key, FUN = seq_along), sep = "#")
    fitCnms <- object@cnms
    m <- match(occKey(termKey(reTrms$cnms)), occKey(termKey(fitCnms)))
    if (anyNA(m) && !anyDuplicated(names(fitCnms)))
        m <- match(names(reTrms$cnms), names(fitCnms))
    if (anyNA(m) || anyDuplicated(m))
        return(NULL)
    fitLen <- vapply(getReCovs(object), getThetaLength, 0L, USE.NAMES = FALSE)
    newLen <- vapply(reTrms$reCovs, getThetaLength, 0L, USE.NAMES = FALSE)
    if (!identical(newLen, fitLen[m]))
        return(NULL)
    theta <- unname(getME(object, "theta"))
    thetaIndex <- split(seq_along(theta), rep(seq_along(fitLen), fitLen))
    theta[unlist(thetaIndex[m], use.names = FALSE)]
}

## @param x a random effect (i.e., data frame with rows equal to levels, columns equal to terms
## @param n vector of new levels
levelfun <- function(x, nl.n, allow.new.levels=FALSE) {
    ## 1. find and deal with new levels

    new.levels <- setdiff(nl.n, rownames(x))
    if (length(new.levels)>0) {
        if (!allow.new.levels) {
            max.err.len <- 60
            err.str <- paste(new.levels, collapse = ", ")
            if (nchar(err.str) > max.err.len) {
                err.str <- substr(err.str, 1, max.err.len)
                err.str <- gsub(",[^,]*$", ", ...", err.str)
            }
            stop("new levels detected in newdata: ", err.str)
        }
        ## create an all-zero data frame corresponding to the new set of levels ...
        nl.n.comb <- union(nl.n, rownames(x))
        newx <- as.data.frame(matrix(0, nrow=length(nl.n.comb), ncol=ncol(x),
                                     dimnames=list(nl.n.comb, names(x))))
        ## then paste in the matching RE values from the original fit/set of levels
        newx[rownames(x),] <- x
        x <- newx
    }
    ## Match the level order in the rebuilt random-effects design.
    x[nl.n, , drop = FALSE]
}

## \code{\link{predict}} method for \code{\linkS4class{merMod}} objects
##
## @title Predictions from a model at new data values
## @param object a fitted model object
## @param newdata data frame for which to evaluate predictions
## @param newparams new parameters to use in evaluating predictions
## @param re.form formula for random effects to condition on.  If \code{NULL},
## include all random effects; if \code{NA} or \code{~0},
## include no random effects
## @param terms a \code{\link{terms}} object - not used at present
## @param type character string - either \code{"link"}, the default,
##    or \code{"response"} indicating the type of prediction object returned
## @param allow.new.levels (logical) if FALSE (default), then any new levels
##    (or NA values) detected in \code{newdata} will trigger an error; if TRUE, then
##    the prediction will use the unconditional (population-level)
##    values for data with previously unobserved levels (or \code{NA}s)
## @param na.action function determining what should be done with missing values for fixed effects in \code{newdata}. The default is to predict \code{NA}: see \code{\link{na.pass}}.
## @param se.fit A logical value indicating whether the standard errors should be included or not. Default is FALSE.
## @param ... optional additional parameters.  None are used at present.
## @return a numeric vector of predicted values, unless \code{se.fit=TRUE} (in which case a list with elements \code{fit} (predicted values) and \code{se.fit} is returned)
## @note There is no option for computing standard errors of predictions because it is difficult to define an efficient method that incorporates uncertainty in the variance parameters; we recommend \code{\link{bootMer}} for this task.
## @examples
## (gm1 <- glmer(cbind(incidence, size - incidence) ~ period + (1 |herd), cbpp, binomial))
## str(p0 <- predict(gm1))            # fitted values
## str(p1 <- predict(gm1,re.form=NA))  # fitted values, unconditional (level-0)
## newdata <- with(cbpp, expand.grid(period=unique(period), herd=unique(herd)))
## str(p2 <- predict(gm1,newdata))    # new data, all RE
## str(p3 <- predict(gm1,newdata,re.form=NA)) # new data, level-0
## str(p4 <- predict(gm1,newdata,re.form=~(1|herd))) # explicitly specify RE
## @method predict merMod
predict.merMod <- function(object, newdata=NULL, newparams=NULL,
                           re.form=NULL,
                           random.only=FALSE,
                           terms=NULL, type=c("link","response"),
                           allow.new.levels=FALSE, na.action=na.pass,
                           se.fit = FALSE, ...) {
    ## FIXME: appropriate names for result vector?
    ## FIXME: make sure behaviour is entirely well-defined for NA in grouping factors

    ## Dealing with NAs:
    ## we might need to distinguish among
    ##  (i) NAs in original data and in new data
    ##  (ii) na.action possibilities (exclude, fail, omit, pass)
    ##  (iii) na.action setting in original fit and in predict()
    ##  (iii) NAs in (fixed effect) predictors vs RE grouping variables
    ##  (iv) setting of allow.new.level

    ## NAs in original data (in the fixed or random effects)
    ## may lead to a model frame within the
    ## fitted object that is missing rows; if na.exclude was used,
    ## these will need to be reconstituted in the prediction.
    ##
    ## For the most part, 'na.action's used at the predict stage
    ## (i.e. for newdata) will work on NAs *in the fixed effects*
    ## without further intervention; 'na.pass' will automatically
    ## produce NA values in the output, so 'na.exclude' is not really
    ## necessary (but might get specified anyway)
    ##
    ## In the random effects, NAs in newdata will give a population-level
    ## prediction if allow.new.levels is TRUE; if it's FALSE they give
    ## an error (although it could be argued that in that case they
    ## should follow 'na.action' instead ...)

    if (any(...names() %in% c("ReForm", "REForm", "REform")))
        stop("synonyms 'ReForm', 'REForm', 'REform' are deprecated: please use 're.form' instead")

    if (...length() > 0) warning("unused arguments ignored")

    type <- match.arg(type)
    if (!is.null(terms))
        stop("terms functionality for predict not yet implemented")
    if (!is.null(newparams))
        object <- setParams(object,newparams)

    ## explicit na.action = na.pass with newdata = NULL: the model frame
    ## has lost the rows dropped by the fit, so predict from the
    ## original data (GH #505)
    if (is.null(newdata) && !missing(na.action) &&
        identical(na.action, na.pass) &&
        length(fit.na <- stats::na.action(model.frame(object))) > 0) {
        newdata <- tryCatch(getData(object), error = function(e) NULL)
        if (!is.data.frame(newdata) ||
            nrow(newdata) != nrow(object@frame) + length(fit.na))
            stop("cannot recover the original data (including rows with ",
                 "missing values) to predict with na.action = na.pass; ",
                 "supply 'newdata'")
    }

    if (is.null(newdata) && is.null(re.form) &&
        is.null(newparams) && !random.only) {
        ## raw predict() call, just return fitted values
        ##   (inverse-link if appropriate)
        if (isLMM(object) || isNLMM(object)) {
            ## make sure we do *NOT* have NAs in fitted object
            pred <- na.omit(fitted(object))
        } else { ## inverse-link
            pred <-  switch(type,response=object@resp$mu, ## == fitted(object),
                            link=object@resp$eta)
            eta <- object@resp$eta
            if (is.null(nm <- rownames(model.frame(object))))
                nm <- seq_along(pred)
            names(pred) <- nm
        }
        fit.na.action <- NULL
        ## flow jumps to end for na.predict
    } else { ## newdata and/or re.form and/or newparams and/or random.only specified
        fit.na.action <- stats::na.action(model.frame(object))  ## original NA action

        nobs <- if (is.null(newdata)) nrow(object@frame) else nrow(newdata)
        pred <- rep(0,nobs)

        if (!random.only) {
            X <- getME(object, "X")
            X.col.dropped <- attr(X, "col.dropped")
            ## X and object@beta are scaled if the fit was autoscaled
            scaling <- getScaling(X)
            ## modified from predict.glm ...
            if (is.null(newdata)) {
                ## Use original model 'X' matrix and offset
                ## orig. offset: will be zero if there are no matches ...
                offset <- model.offset(model.frame(object))
                if (is.null(offset)) offset <- 0
            } else {  ## new data specified
                ## evaluate new fixed effect
                RHS <- formula(substitute(~R,
                         list(R=RHSForm(formula(object,fixed.only=TRUE)))))
                ## https://github.com/lme4/lme4/issues/414
                ## contrasts are not relevant in random effects;
                ##  model.frame.default warns about dropping contrasts
                ##  if (1) xlev is specified and (2) any factors in
                ##  original data frame had contrasts set

                ## alternative solution: drop contrasts manually
                ## (could assign to a new variable newdata2 for safety,
                ## but I don't think newdata
                ##  is used downstream in this function?)

                ## isFacND <- which(vapply(newdata, is.factor, FUN.VALUE = TRUE))
                ## for (j in isFacND) {
                ##    attr(newdata[[j]], "contrasts") <- NULL
                ## }

              orig.fixed.levs <- get.orig.levs(object, fixed.only=TRUE,
                                               newdata = newdata)
                mfnew <- suppressWarnings(
                    model.frame(delete.response(terms(object, fixed.only=TRUE,
                                                      data = newdata)),
                                newdata,
                                na.action = na.action, xlev = orig.fixed.levs))

                X <- model.matrix(RHS, data=mfnew,
                                  contrasts.arg=attr(X,"contrasts"))
                ## hack to remove unused interaction levels?
                ## X <- X[,colnames(X0)]

                offset <- 0 # rep(0, nrow(X))
                tt <- terms(object, data  = newdata)
                if (!is.null(off.num <- attr(tt, "offset"))) {
                    for (i in off.num)
                        offset <- offset + eval(attr(tt,"variables")[[i + 1]], newdata)
                }
                ## an 'offset' argument, as in predict.lm()
                if (!is.null(off.arg <- object@call$offset))
                    offset <- offset + eval(off.arg, newdata,
                                            environment(formula(object)))
                ## FIXME?: simplify(no need for 'mfnew'): can this be different from 'na.action'?
                fit.na.action <- attr(mfnew,"na.action")
                ## only need to drop if new data specified ...
                if(is.numeric(X.col.dropped) && length(X.col.dropped) > 0)
                    X <- X[, -X.col.dropped, drop=FALSE]
                if (!is.null(scaling)) X <- scaleX(X, scaling)
            }
            pred <- drop(X %*% object@beta)

            ## FIXME:: need to unname()  ?
            ## FIXME: is this redundant??
            ## if (!is.null(frOffset <- attr(object@frame,"offset")))
            ##     offset <- offset + eval(frOffset, newdata)
            pred <- pred+offset

        } ## end !(random.only)

        if (isRE(re.form)) {
            if (is.null(re.form))
                re.form <- lme4_reOnly(formula(object)) # RE formula only
            rfd <- if (is.null(newdata)) {
                       ## try to retrieve original data ... fall back to model frame if necessary
                       ## FIXME: this doesn't solve the problem if columns of model frame and data
                       ## diverge (e.g. transformed objects [log(x)], offsets [offset(x)] ... will
                       ## fail farther along
                       tryCatch(fitted_rows(object, getData(object)),
                                error = function(e) object@frame)
                   } else newdata
            newRE <- mkNewReTrms(object, rfd, re.form, na.action=na.action,
                                 allow.new.levels=allow.new.levels)
            REvals <- base::drop(as(newRE$b %*% newRE$Zt, "matrix"))
            ## only needed if called as simulation? NAs sometimes excluded within mkNewReTrms ...
            if (length(pred) != length(REvals)) {
                if (!class(fit.na.action) %in% c("omit", "exclude") && length(fit.na.action)>0) {
                    stop("fixed/RE pred length mismatch")
                }
                 REvals <- REvals[-fit.na.action]
            }
            pred <- pred + REvals
            if (random.only) {
                fit.na.action <- attr(newRE$Zt,"na.action")
            }
        }
        if (isGLMM(object) && type=="response") {
            eta <- pred
            pred <- object@resp$family$linkinv(pred)
        }
    }  ## newdata/newparams/re.form

    ## fill in NAs as appropriate:
    ##   if NAs were detected in original model fit, OR in updated model frame construction
    ## but DON'T double-NA if raw prediction in the first place
    if (is.null(newdata)) {
        fit.na.action <- stats::na.action(model.frame(object))
        if (!missing(na.action)) {
            ## hack to override action where explicitly specified
            if (!is.null(fit.na.action))
                class(fit.na.action) <- class(attr(na.action(NA),"na.action"))
        }
    }
    pred <- napredict(fit.na.action, pred)

    if (!se.fit) return(pred)

    if (!isLMM(object)) warning("se.fit computation uses an approximation to estimate the sampling distribution of the parameters")

    Cmat <- vcov_full(object)

    n_u <- length(getME(object, "u"))
    n_beta <- length(getME(object, "beta"))
    ## FIXME: these need to be fixed (????)
    if(is.null(newdata)) {
        X <- getME(object, "X")
        if(is.null(re.form)) {
            Z <- getME(object, "Z")
        } else {
            if(isRE(re.form)) {
                ## FIXME: newRE is not computed here
                Z <- t(newRE$Zt)
            } else {
                Z <- Matrix(0, nrow = nrow(X), ncol = n_u)
            }
        }
    } else {
        if(isRE(re.form)) {
            Z <- t(newRE$Zt)
        } else {
            ## this is inefficient and we could just calculate
            ## X %*% Cmat[X part only] t(X) instead
            Z <- Matrix(0, nrow = nrow(X), ncol = n_u)
        }
    }

    if(random.only) X <- Matrix(0, nrow = nrow(Z), ncol = n_beta)

    ZX <- cbind(Z, X)
    
    ## Subsetting Cmat
    if (ncol(ZX) != nrow(Cmat)) {
      Cmat_names <- rownames(Cmat)
      ## Subsetting appears to occur in the case we use newRE;
      Z_factors <- newRE$flist
      C_factors <- object@flist
      cnms <- object@cnms

      fix_nms <- colnames(object@pp$X)
      
      ## Cmat is padded with zeros for new levels
      if(allow.new.levels){
        Cmat_mod <- pad_Cmat(Cmat, C_factors, Z_factors, Cmat_names, cnms)
        Cmat <- Cmat_mod$Cmat
        Cmat_names <- Cmat_mod$Cmat_names
        C_factors <- Cmat_mod$C_factors
      }
    
      is_group_term <- !Cmat_names %in% fix_nms

      ## looking to compute the groups (factor levels) that are actually 
      ## included in the Z matrix
      keep_idx <- !is_group_term
      
      mask <- unlist(lapply(
        intersect(names(C_factors), names(Z_factors)),
        function(grp) {
          level_mask <- levels(C_factors[[grp]]) %in% levels(Z_factors[[grp]])
          rep(level_mask, each = length(cnms[[grp]]))
        }
      ))
      
      keep_idx[seq_along(mask)] <- is_group_term[seq_along(mask)] & mask
      
      # For now, don't worry about keeping it as dpoMatrix?
      Cmat <- Cmat[keep_idx, keep_idx]
      #Cmat <- as(Cmat[keep_idx, keep_idx], "dpoMatrix")
    }
    
    res <- list(fit = pred,
         se.fit = sqrt(quad.tdiag(Cmat, ZX))
         )
    if (isGLMM(object) && type=="response") {
      ## pred0 (linear predictor) will have been stored previously in this case ...  
      res$se.fit <- res$se.fit*abs(family(object)$mu.eta(eta))
    }
    ## pad like 'fit' (rows dropped under na.exclude become NA)
    res$se.fit <- napredict(fit.na.action, res$se.fit)
    res

} # end {predict.merMod}


## all possible LHS evaluated values ...
simulate.formula_lhs_matrix <- simulate.formula_lhs_numeric <-
    simulate.formula_lhs_integer <- simulate.formula_lhs_factor <-
        simulate.formula_lhs_logical <-
        simulate.formula_lhs_ <-
        function(object, nsim = 1, seed = NULL,
                 newdata,
                 ...) {
            ## N.B. *must* name all arguments so that 'object' is missing in .simulateFun()
            .simulateFun(formula=object, nsim=nsim, seed=seed, newdata=newdata, ...)
        }

simulate.merMod <- function(object, nsim = 1, seed = NULL, use.u = FALSE,
                            re.form=NA,
                            newdata=NULL, newparams=NULL,
                            family=NULL,
                            cluster.rand=rnorm,
                            allow.new.levels=FALSE, na.action=na.pass, ...) {

    ## FIXME: is there a reason this can't be a copy of .simulateFun ... ?
    mc <- match.call()
    mc[[1]] <- quote(lme4::.simulateFun)
    eval(mc, parent.frame(1L))
}

.simulateFun <- function(object, nsim = 1, seed = NULL, use.u = FALSE,
                         re.form=NA,
                         newdata=NULL, newparams=NULL,
                         formula=NULL,family=NULL,
                         cluster.rand=rnorm,
                         weights=NULL,
                         offset=NULL,
                         allow.new.levels=FALSE,
                         na.action=na.pass,
                         cond.sim=TRUE,
                         ...) {

    if (...length() > 0) warning("unused arguments ignored")

    ## captured before 'object' is (possibly) constructed below, since a
    ## "fake" object built on the fly from 'formula' has no meaningful
    ## pre-existing sigma to fall back on (GH #972); a real, already-fitted
    ## object does, and callers (e.g. glmertree's backfitting) rely on that
    objectMissing <- missing(object)

    if (objectMissing && (is.null(formula) || is.null(newdata) || is.null(newparams))) {
        stop("if ",sQuote("object")," is missing, must specify all of ",
             sQuote("formula"),", ",sQuote("newdata"),", and ",
             sQuote("newparams"))
    }

    ## watch out for https://github.com/lme4/lme4/issues/481
    ## don't modify 'weights' in formula environment permanently
    nullWts <- FALSE
    ## below is needed to ensure weights and offsets don't leak into
    ## the formula environment (only when formula is non-NULL, i.e. the
    ## simulate.formula path); for the simulate.merMod path (formula=NULL),
    ## initialize the local weights/offset variables directly
    if (!is.null(formula)) {
      old <- list()
      for (var in c("weights", "offset")) {
        old[[var]] <- if (exists(var, environment(formula), inherits = FALSE)) {
          get(var, environment(formula), inherits = FALSE)
        } else {
          list(NULL)  ## note https://cran.r-project.org/doc/FAQ/R-FAQ.html#How-can-I-set-components-of-a-list-to-NULL_003f
        }
      }
      on.exit(
        lapply(names(old),
               function(name) {
                 value <- old[[name]]
                 ## if we have that weights/offsets did not exist,
                 ## need to add an extra [[1]] to value to access the NULL value;
                 ## guard with !is.function() first since a pre-existing
                 ## weights/offset value may be a closure (e.g. stats::weights
                 ## leaking from another package, GH #988), which can't be
                 ## subsetted with [[
                 if (!is.function(value) && is.null(value[[1]])) {
                   rm(list = name, envir = environment(formula))
                 } else {
                   assign(name, value, envir = environment(formula))
                 }
               }),
        add = TRUE
      )

      assign("weights",
             if (!is.null(weights)) weights
             else if (is.null(newdata)) object@resp$weights
             else { nullWts <- TRUE; rep(1, nrow(newdata)) },
             environment(formula))

      assign("offset",
             if (!is.null(offset)) offset
             else if (is.null(newdata)) offset(object)
             else rep(0, nrow(newdata)),
             environment(formula))
    } else {
      ## simulate.merMod path: initialize local weights/offset variables
      ## (these were not set by the user, so derive from the fitted object)
      if (is.null(weights)) {
        if (is.null(newdata)) {
          ## not weights(object), which is padded with NAs under na.exclude
          weights <- object@resp$weights
        } else {
          nullWts <- TRUE
          weights <- rep(1, nrow(newdata))
        }
      }
      if (is.null(offset)) {
        offset <- if (is.null(newdata)) offset(object) else rep(0, nrow(newdata))
      }
    }

    if (objectMissing) {

        ## construct fake-fitted object from data, params
        ## copied from glm(): DRY; this all stems from the
        ## original sin of handling family=gaussian as a special
        ## case
        if (is.character(family))
            family <- get(family, mode = "function", envir = parent.frame())
        if (is.function(family))
            family <- family()
        if (is.null(family) ||
            (family$family=="gaussian" && family$link=="identity")) {
            lmod <- lFormula(formula,newdata,
                             weights=weights,
                             offset=offset,
                             control=lmerControl(check.formula.LHS="ignore"))
            devfun <- do.call(mkLmerDevfun, lmod)
            object <- mkMerMod(environment(devfun),
                               ## (real parameters will be filled in later)
                               opt = list(par=NA_real_,fval=NA_real_,conv=NA_integer_),
                               lmod$reTrms, fr = lmod$fr)
        } else {

            glmod <- glFormula(formula,newdata,family=family,
                               weights=weights,
                               offset=offset,
                               control=glmerControl(check.formula.LHS="ignore"))
            devfun <- do.call(mkGlmerDevfun, glmod)
            object <- mkMerMod(environment(devfun),
                               ## (real parameters will be filled in later)
                               opt = list(par=NA_real_,fval=NA_real_,conv=NA_integer_),
                               glmod$reTrms, fr = glmod$fr)
        }
        ## would like to do this:
        ## so predict() -> fitted() -> set default names will work
        ## instead we have a special case in fitted()
        ## object@resp$mu <- rep(NA_real_,nrow(model.frame(object)))
    }

    stopifnot((nsim <- as.integer(nsim[1])) > 0,
              is(object, "merMod"))
    if (!is.null(newparams)) {
        object <- setParams(object, newparams, requireSigma = objectMissing)
    }

    if (!missing(use.u)) {
        if (!missing(re.form)) {
            stop("should specify only one of ",sQuote("use.u"),
                 " and ",sQuote("re.form"))
        }
        re.form <- if (use.u) NULL else ~0
    }

    if (is.null(re.form)) { # formula w/o response
        re.form <- lme4_reOnly(formula(object))
    }

    if(!is.null(seed)) set.seed(seed)
    if(!exists(".Random.seed", envir = .GlobalEnv))
        runif(1) # initialize the RNG if necessary
    RNGstate <- .Random.seed

    sigma <- sigma(object)
    ## OBSOLETE: no longer use X?
    ## n <- nrow(X <- getME(object, "X"))
    ## link <- if (isGLMM(object)) "response"

    ## predictions, conditioned as specified, on link scale
    ## previously: do **NOT** use na.action as specified here (inherit
    ##     from object instead, for consistency)
    ## now: use na.omit, because we have to match up
    ##    with whatever is done in mkNewReTrms
    etapred <- predict(object, newdata=newdata, re.form=re.form,
                       type="link", na.action=na.omit,
                       allow.new.levels=allow.new.levels)
    n <- length(etapred)

    ## now add random components:
    ##  only the ones we did *not* condition on

    ## compre.form <- noLHSform(formula(object))
    ## construct RE formula ONLY: leave out fixed terms,
    ##   which might have loose terms like offsets in them ...

    ## combine unary or binary operator + arguments (sugar for 'substitute')
    makeOp <- function(x,y,op=NULL) {
        if (is.null(op)) {  ## unary
            substitute(OP(X),list(X=x,OP=y))
        } else substitute(OP(X,Y), list(X=x,OP=op,Y=y))
    }

    compReForm <- lme4_reOnly(formula(object))
    if (isRE(re.form)) {
        rr <- lme4_reOnly(re.form)[[2]] ## expand RE and strip ~
        ftemplate <- substitute(.~.-XX, list(XX=rr))
        compReForm <- update.formula(compReForm,ftemplate)[-2]
        ## update, then delete LHS
    }

    ## (1) random effect(s)
    sim.reff <- if (!is.null(reformulas::findbars(compReForm))) {
        newRE <- mkNewReTrms(object, newdata, compReForm,
                             na.action=na.action,
                             allow.new.levels=allow.new.levels)
        ## this *can* justifiably happen, if we are using mkNewReTrms
        ## in the context of predicting/simulating with a non-trivial
        ## re.form ...
        ## <obsolete> paranoia ...
        ## <obsolete> stopifnot(!is.null(newdata) ||
        ##       isTRUE(all.equal(newRE$Lambdat,getME(object,"Lambdat"))))
        if (is.null(newRE$Lambdat))
            stop("can't match the random-effects terms to be simulated ",
                 "to terms of the fitted model", call. = FALSE)
        U <- t(newRE$Lambdat %*% newRE$Zt) # == Z Lambda
        u <- cluster.rand(ncol(U)*nsim)
        ## UNSCALED random-effects contribution:
        as(U %*% matrix(u, ncol = nsim), "matrix")
    } else 0

    val <- if (isLMM(object)) {
          ## result will be matrix  n x nsim :
          etapred + sigma * (sim.reff +
                               ## residual contribution:
                               if (cond.sim)
                                   # always rnorm regardless of cluster.rand
                                   matrix(rnorm(n * nsim), ncol = nsim) / sqrt(weights %||% 1)
                               else 0)
    } else if (isGLMM(object)) {
        ## GLMM
        ## n.b. DON'T scale random-effects (???)
        etasim <- etapred+sim.reff
        family <- normalizeFamilyName(object@resp$family)
        musim <- family$linkinv(etasim) #-> family$family == "negative.binomial" if(NB)
        ## ntot <- length(musim) ## FIXME: or could be dims[["n"]]?
        ##

        if (family$family=="binomial" && is.matrix(r <- model.response(object@frame))) {

            # unless the user passed in new weights, take them from the response matrix
            # e.g. cbind(incidence, size-incidence) ~ ...
            if(nullWts) {
                if (is.null(formula) && !is.null(newdata)) {
                    ## GH #336: take the sizes from the response columns
                    ## in newdata, not from the original model frame
                    rnew <- tryCatch(eval(formula(object)[[2]], newdata,
                                          environment(formula(object))),
                                     error = function(e) NULL)
                    if (!is.matrix(rnew) || ncol(rnew) != 2 ||
                        nrow(rnew) != nrow(newdata) || anyNA(rnew))
                        stop("simulating from a binomial model with a ",
                             "two-column response and 'newdata' requires ",
                             "complete response columns in 'newdata' or a ",
                             sQuote("weights"), " argument giving the ",
                             "binomial sizes")
                    weights <- rowSums(rnew)
                } else weights <- rowSums(r)
            }
        }

        ## fallback -- need weights to not be null. this is to ensure that the 
        ## lme4 simulate example doesn't fail.
        if (is.null(weights)) weights <- rep(1, n)
        
        if (is.null(sfun <- simfunList[[family$family]])) {
            ## family$simulate just won't work ...
            ## sim funs must be hard-coded, see below
            stop("simulation not implemented for family ",
                 sQuote(family$family))
        }

        ## don't rely on automatic recycling
        if (cond.sim) {
             val <- sfun(object, nsim=1, ftd = rep_len(musim, n*nsim),
                         wts = weights)
        } else {
             val  <- rep_len(musim, n*nsim)
        }
        ## split results into nsims: need special case for binomial matrix/factor responses
        if (family$family=="binomial" && is.matrix(r <- model.response(object@frame))) {
            lapply(split(val[[1]], gl(nsim, n, 2 * nsim * n)), matrix,
                          ncol = 2, dimnames = list(NULL, colnames(r)))
        } else if (family$family=="binomial" && is.factor(val[[1]])) {
            split(val[[1]], gl(nsim,n))
        } else split(val, gl(nsim,n))
    } else
        stop("simulate method for NLMMs not yet implemented")

    ## from src/library/stats/R/lm.R
    if(!is.list(val)) {
        dim(val) <- c(n, nsim)
        val <- as.data.frame(val)
    } else class(val) <- "data.frame"
    names(val) <- paste("sim", seq_len(nsim), sep="_")
    ## have not yet filled in NAs, so need to use names of fitted
    ## object NOT including values with NAs
    f <- fitted(object)
    nm <- names(f)[!is.na(f)]
    ## unnamed input, *or* simulation from new data ...
    if (length(nm) == 0) {
        nm <- as.character(seq(n))
    } else if (!is.null(newdata)) {
        nm <- rownames(newdata)
    }
    row.names(val) <- nm

    fit.na.action <- stats::na.action(model.frame(object))
    if (!missing(na.action) &&  !is.null(fit.na.action)) {
        ## retrieve name of na.action type ("omit", "exclude", "pass")
        class.na.action <- class(attr(na.action(NA), "na.action"))
        if (!identical(class.na.action, class(fit.na.action))) {
            ## hack to override action where explicitly specified
            class(fit.na.action) <- class.na.action
        }
    }

    nafun <- function(x) { x[] <- apply(x,
                                        2L,
                                        napredict,
                                        omit = fit.na.action); x }
    val <- if (is.matrix(val[[1]])) {
        ## have to handle binomial response matrices differently --
        ## fill in NAs as appropriate in *both* columns
        structure(lapply(val, nafun),
                  ## have to put this back into a (weird) data frame again,
                  ## carefully (should do the napredict stuff
                  ## earlier, so we don't have to redo this transformation!)
                  class = "data.frame")
    } else {
        as.data.frame(lapply(val, napredict, omit=fit.na.action))
    }

    ## reconstruct names: first get rid of NAs, then refill them
    ## as appropriate based on fit.na.action (which may be different
    ## from the original model's na.action spec)
    nm2 <-
        if (is.null(newdata))
            names(napredict(na.omit(f), omit=fit.na.action))
        else
            rownames(napredict(newdata, omit=fit.na.action))
    if (length(nm2) > 0)
        row.names(val) <- nm2

    structure(val,
              ## as.data.frame(lapply(...)) blows away na.action attribute,
              ##  so we have to re-assign here
              na.action = fit.na.action,
              seed = RNGstate)
}## .simulateFun()

########################
## modified from stats/family.R
## TODO: the $simulate methods included with R families by default
## are not sufficiently flexible to be re-used by lme4.
## these are modified by:
## (1) adding a 'ftd' argument for the fitted values
##     that defaults to fitted(object), to allow more flexibility
##     e.g. in conditioning on or marginalizing over random effects
##     (fitted(object) can be produced from predict.merMod() with
##     alternative parameters rather than being extracted directly
##     from the fitted objects -- this allows simulation with new
##     parameters or new predictor variables
## (2) modifying wts from object$prior.weights to weights(object)
## (3) adding wts as an argument
##
## these can be incorporated by overwriting the simulate()
## components, or calling them
##
gaussian_simfun <- function(object, nsim, ftd=fitted(object),
                            wts=weights(object)) {

    if (any(wts != 1)) warning("ignoring prior weights")
    rnorm(nsim*length(ftd), ftd, sd=sigma(object))
}

binomial_simfun <- function(object, nsim, ftd=fitted(object),
                            wts=weights(object)) {
    n <- length(ftd)
    ntot <- n*nsim
    if (any(wts %% 1 != 0))
        stop("cannot simulate from non-integer prior.weights")
    ## Try to figure out if the original data were
    ## proportions, a factor or a two-column matrix
    if (!is.null(m <- model.frame(object))) {
        y <- model.response(m)
        if(is.factor(y)) {
            ## ignore weights
            yy <- factor(levels(y)[1 + rbinom(ntot, size = 1, prob = ftd)],
                         levels = levels(y))
            split(yy, rep(seq_len(nsim), each = n))
        } else if(is.matrix(y) && ncol(y) == 2) {
            yy <- vector("list", nsim)
            for (i in seq_len(nsim)) {
                Y <- rbinom(n, size = wts, prob = ftd)
                YY <- cbind(Y, wts - Y)
                colnames(YY) <- colnames(y)
                yy[[i]] <- YY
            }
            yy
        } else
            rbinom(ntot, size = wts, prob = ftd)/wts
    } else rbinom(ntot, size = wts, prob = ftd)/wts
}

poisson_simfun <- function(object, nsim, ftd=fitted(object),
                           wts=weights(object)) {
        ## A Poisson GLM has dispersion fixed at 1, so prior weights
        ## do not have a simple unambiguous interpretation:
        ## they might be frequency weights or indicate averages.
        wts <- weights(object)
        if (any(wts != 1)) warning("ignoring prior weights")
        rpois(nsim*length(ftd), ftd)
    }


## FIXME: need a gamma.shape.merMod method in order for this to work.
##        (see initial shot at gamma.shape.merMod below)
Gamma_simfun <- function(object, nsim, ftd=fitted(object),
                         wts=weights(object)) {
    if (any(wts != 1)) message("using weights to scale shape parameter")
    ## used to use gamma.shape(), but sigma() is more general
    ## (wouldn't work *outside* of the merMod context though)
    shape <- 1/sigma(object)^2*wts
    rgamma(nsim*length(ftd), shape = shape, rate = shape/ftd)
}

gamma.shape.merMod <- function(object, ...) {
    if(family(object)$family != "Gamma")
        stop("Can not fit gamma shape parameter because Gamma family not used")

    y <- getME(object, "y")
    mu <- getME(object, "mu")
    w <- weights(object)
                                        # Sec 8.3.2 (MN)
    L <- w*(log(y/mu)-((y-mu)/mu))
    dev <- -2*sum(L)
                                        # Eqs. between 8.2 & 8.3 (MN)
    Dbar <- dev/length(y)
    structure(list(alpha = (6+2*Dbar)/(Dbar*(6+Dbar)),
                   SE = NA), # FIXME: obtain standard error
              class = "gamma.shape")
}

inverse.gaussian_simfun <- function(object, nsim, ftd=fitted(object),
                                    wts = weights(object)) {
    if (any(wts != 1)) message("using weights as inverse variances")
    if (!requireNamespace("statmod")) {
      stop("The ",sQuote("statmod")," package must be installed ",
           " in order to simulate inverse-Gaussian distributions")
    }
    statmod::rinvgauss(nsim * length(ftd), mean = ftd,
                       shape= wts/sigma(object)^2)
}

## in the original MASS version, .Theta is assigned into the environment
## (triggers a NOTE in R CMD check)
## modified from @aosmith16 GH contribution

negative.binomial_simfun <- function (object, nsim,
                                      ftd = fitted(object),
                                      wts=weights(object))
{

    if (any(wts != 1))
        warning("ignoring prior weights")
    theta <- getNBdisp(object)
    rnbinom(nsim * length(ftd), mu = ftd, size = theta)
}

simfunList <- list(gaussian = gaussian_simfun,
                   binomial = binomial_simfun,
                   poisson  = poisson_simfun,
                   Gamma    = Gamma_simfun,
                   negative.binomial = negative.binomial_simfun,
                   inverse.gaussian = inverse.gaussian_simfun)

## The rows of the original data that `subset` kept, including those
## dropped for missing values, so they line up with the na.action
## attribute of the model frame (#1065).
fitted_rows <- function(object, data) {
    if (is.null(object@call$subset)) return(data)
    mf <- model.frame(object)
    kept <- c(rownames(mf), names(stats::na.action(mf)))
    rows <- rownames(data) %in% kept
    if (sum(rows) != length(kept)) stop("cannot match the subset to the data")
    data[rows, , drop = FALSE]
}
