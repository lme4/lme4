// external.cpp: externally .Call'able functions in lme4
//
// Copyright (C)       2011-2018 Douglas Bates, Martin Maechler and Ben Bolker
//
// This file is part of lme4.

#include <iomanip>
#include <limits>
#include <vector>
#include "predModule.h"
#include "respModule.h"
#include "optimizer.h"
// #include "merPhylo.h"  // not included yet in main branch!

extern "C" {
    typedef   Eigen::VectorXi        iVec;
    typedef   Eigen::Map<iVec>      MiVec;
    typedef   Eigen::MatrixXd         Mat;
    typedef   Eigen::Map<Mat>        MMat;
    typedef   Eigen::VectorXd         Vec;
    typedef   Eigen::Map<Vec>        MVec;
    typedef   Eigen::ArrayXd          Ar1;
    typedef   Eigen::Map<Ar1>        MAr1;
    typedef   Eigen::ArrayXXd         Ar2;
    typedef   Eigen::Map<Ar2>        MAr2;

    using      Rcpp::CharacterVector;
    using      Rcpp::Environment;
    using      Rcpp::IntegerVector;
    using      Rcpp::Language;
    using      Rcpp::List;
    using      Rcpp::Named;
    using      Rcpp::NumericVector;
    using      Rcpp::XPtr;
    using      Rcpp::as;
    using      Rcpp::wrap;

    using       glm::glmFamily;

    using      lme4::glmResp;
    using      lme4::lmResp;
    using      lme4::lmerResp;
    using      lme4::merPredD;
    using      lme4::nlsResp;

    using optimizer::Golden;
    using optimizer::Nelder_Mead;
    using optimizer::nm_status;

    using      std::runtime_error;

    // utilities

    // FIXME: as pointed out here <https://github.com/lme4/lme4/issues/588>, this is potentially
    //   dangerous when v_ is long ...
    SEXP allPerm_int(SEXP v_, SEXP sz_) {
        BEGIN_RCPP;
        iVec     v(as<iVec>(v_));   // forces a copy
        int     sz(v.size());
        std::vector<iVec> vec;

        vec.reserve(static_cast<size_t>(INTEGER(sz_)[0]));

        std::sort(v.data(), v.data() + sz);
        do {
            vec.push_back(iVec(v));
        } while (std::next_permutation(v.data(), v.data() + sz));

        int  nperm(vec.size());
        List allPerm(nperm);
        for (int j = 0; j < nperm; ++j) allPerm[j] = wrap(vec[j]);
        return allPerm;
        END_RCPP;
    }

    SEXP Eigen_SSE() {
        BEGIN_RCPP;
        return wrap(Eigen::SimdInstructionSetsInUse());
        END_RCPP;
    }


    SEXP deepcopy(SEXP x) {
        return(Rf_duplicate(x));
    }


    // generalized linear model (and generalized linear mixed model) response

    SEXP glm_Create(SEXP fam, SEXP y, SEXP weights, SEXP offset, SEXP mu,
                    SEXP sqrtXwt, SEXP sqrtrwt, SEXP wtres, SEXP eta, SEXP n) {
        BEGIN_RCPP;
        glmResp *ans = new glmResp(List(fam), y, weights, offset, mu,
                                   sqrtXwt, sqrtrwt, wtres, eta, n);
        return wrap(XPtr<glmResp>(ans, true));
        END_RCPP;
    }

    SEXP glm_aic(SEXP ptr_) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<glmResp>(ptr_)->aic());
        END_RCPP;
    }

    SEXP glm_setN(SEXP ptr_, SEXP n) {
        BEGIN_RCPP;
        XPtr<glmResp>(ptr_)->setN(as<MVec>(n));
        END_RCPP;
    }

    SEXP glm_devResid(SEXP ptr_) {
        BEGIN_RCPP;
        return wrap(XPtr<glmResp>(ptr_)->devResid());
        END_RCPP;
    }

    SEXP glm_family(SEXP ptr_) {
        BEGIN_RCPP;
        return wrap(XPtr<glmResp>(ptr_)->family());
        END_RCPP;
    }

    SEXP glm_link(SEXP ptr_) {
        BEGIN_RCPP;
        return wrap(XPtr<glmResp>(ptr_)->link());
        END_RCPP;
    }

    SEXP glm_muEta(SEXP ptr_) {
        BEGIN_RCPP;
        return wrap(XPtr<glmResp>(ptr_)->muEta());
        END_RCPP;
    }

    SEXP glm_resDev(SEXP ptr_) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<glmResp>(ptr_)->resDev());
        END_RCPP;
    }

    SEXP glm_setTheta(SEXP ptr, SEXP newtheta) {
        BEGIN_RCPP;
        XPtr<glmResp>(ptr)->setTheta(::Rf_asReal(newtheta));
        END_RCPP;
    }

    SEXP glm_sqrtWrkWt(SEXP ptr_) {
        BEGIN_RCPP;
        return wrap(XPtr<glmResp>(ptr_)->sqrtWrkWt());
        END_RCPP;
    }

    SEXP glm_theta(SEXP ptr) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<glmResp>(ptr)->theta());
        END_RCPP;
    }

    SEXP glm_phi(SEXP ptr) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<glmResp>(ptr)->phi());
        END_RCPP;
    }

    SEXP glm_updateWts(SEXP ptr_) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<glmResp>(ptr_)->updateWts());
        END_RCPP;
    }

    SEXP glm_variance(SEXP ptr_) {
        BEGIN_RCPP;
        return wrap(XPtr<glmResp>(ptr_)->variance());
        END_RCPP;
    }

    SEXP glm_wrkResids(SEXP ptr_) {
        BEGIN_RCPP;
        return wrap(XPtr<glmResp>(ptr_)->wrkResids());
        END_RCPP;
    }

    SEXP glm_wrkResp(SEXP ptr_) {
        BEGIN_RCPP;
        return wrap(XPtr<glmResp>(ptr_)->wrkResp());
        END_RCPP;
    }

    SEXP glm_wtWrkResp(SEXP ptr_) {
        BEGIN_RCPP;
        return wrap(XPtr<glmResp>(ptr_)->wtWrkResp());
        END_RCPP;
    }

    SEXP glm_Laplace(SEXP ptr_, SEXP ldL2, SEXP ldRX2, SEXP sqrL) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<glmResp>(ptr_)->Laplace(::Rf_asReal(ldL2),
                                                            ::Rf_asReal(ldRX2),
                                                            ::Rf_asReal(sqrL)));
        END_RCPP;
    }

    SEXP glm_updateMu(SEXP ptr_, SEXP gamma) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<glmResp>(ptr_)->updateMu(as<MVec>(gamma)));
        END_RCPP;
    }

    // glm family objects

    SEXP glmFamily_Create(SEXP fam_) {
        BEGIN_RCPP;
        glmFamily *ans = new glmFamily(List(fam_));
        return wrap(XPtr<glmFamily>(ans, true));
        END_RCPP;
    }

    SEXP glmFamily_link(SEXP ptr, SEXP mu) {
        BEGIN_RCPP;
        return wrap(XPtr<glmFamily>(ptr)->linkFun(as<MVec>(mu)));
        END_RCPP;
    }

    SEXP glmFamily_linkInv(SEXP ptr, SEXP eta) {
        BEGIN_RCPP;
        return wrap(XPtr<glmFamily>(ptr)->linkInv(as<MVec>(eta)));
        END_RCPP;
    }

    SEXP glmFamily_devResid(SEXP ptr, SEXP y, SEXP mu, SEXP wt) {
        BEGIN_RCPP;
        return wrap(XPtr<glmFamily>(ptr)->devResid(as<MVec>(y),
                                                   as<MVec>(mu),
                                                   as<MVec>(wt)));
        END_RCPP;
    }

    SEXP glmFamily_aic(SEXP ptr, SEXP y, SEXP n, SEXP mu, SEXP wt, SEXP dev) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<glmFamily>(ptr)->aic(as<MVec>(y),
                                                         as<MVec>(n),
                                                         as<MVec>(mu),
                                                         as<MVec>(wt),
                                                         ::Rf_asReal(dev)));
        END_RCPP;
    }

    SEXP glmFamily_muEta(SEXP ptr, SEXP eta) {
        BEGIN_RCPP;
        return wrap(XPtr<glmFamily>(ptr)->muEta(as<MVec>(eta)));
        END_RCPP;
    }

    SEXP glmFamily_setTheta(SEXP ptr, SEXP ntheta) {
        BEGIN_RCPP;
        XPtr<glmFamily>(ptr)->setTheta(::Rf_asReal(ntheta));
        END_RCPP;
    }

    SEXP glmFamily_theta(SEXP ptr) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<glmFamily>(ptr)->theta());
        END_RCPP;
    }

    SEXP glmFamily_variance(SEXP ptr, SEXP mu) {
        BEGIN_RCPP;
        return wrap(XPtr<glmFamily>(ptr)->variance(as<MVec>(mu)));
        END_RCPP;
    }

    static inline double pwrss(lmResp *rp, merPredD *pp, double fac) {
        return rp->wrss() + (fac ? pp->sqrL(fac) : pp->u0().squaredNorm());
    }

    // resDevOut, if non-NULL, receives rp->resDev() at the updated mean (the
    // value already needed for the returned penalized deviance), so callers
    // that need it afterwards need not recompute it.
    static double internal_glmerWrkIter(merPredD *pp, glmResp *rp, bool uOnly,
                                        double *resDevOut = NULL) {
        int debug=0; // !=0 to enable
        if (debug) Rcpp::Rcout << "(igWI, pre-updateXwts) Xwts: min: " << 
                       pp->Xwts().minCoeff() << 
                       " sqrtWrkWt: min: " <<
                       rp->sqrtWrkWt().minCoeff() << std::endl;
        // muEta and the working weights depend only on rp's current mean, which is
        // untouched until updateMu() below, so compute them once for both uses.
        const Eigen::ArrayXd muEta(rp->muEta());
        const Eigen::ArrayXd sqrtWrkWt(rp->sqrtWrkWt(muEta));
        if (uOnly) {
            // solveU() uses only L and Utr.  VtV, RZX, RX and ldRX2 are not read
            // by any step of this iteration (the glmer objective does not use
            // ldRX2 either) and are rebuilt, for the accepted mean, by the full
            // refresh at the end of profilePhi().  updateL() is what
            // updateDecomp() would run first, so L is identical.
            pp->updateXwts(sqrtWrkWt, false, false);
            if (debug) Rcpp::Rcout << "(igWI) Xwts: min: " <<
                           pp->Xwts().minCoeff() <<
                           " max: " << pp->Xwts().maxCoeff() << std::endl;
            pp->updateL();
        } else {
            // updateDecomp() calls updateL(), so skip the duplicate factorization
            // updateXwts() would otherwise perform on the same Lambdat*Ut.
            pp->updateXwts(sqrtWrkWt, false);
            if (debug) Rcpp::Rcout << "(igWI) Xwts: min: " <<
                           pp->Xwts().minCoeff() <<
                           " max: " << pp->Xwts().maxCoeff() << std::endl;
            pp->updateDecomp();
        }
        pp->updateRes(rp->wtWrkResp(muEta, sqrtWrkWt));
        if (uOnly) pp->solveU();
        else pp->solve();
        if (debug) {
            Rcpp::Rcout << "(igWI)" <<
                " delu_min: " << pp->delu().minCoeff() <<
                "; delu_max: " << pp->delu().maxCoeff() <<
                "; delb_min: " << pp->delb().minCoeff() <<
                "; delb_max: " << pp->delb().maxCoeff() <<
                std::endl; // if (verb) 
        }
        rp->updateMu(pp->linPred(1.));
	// FIXME: warn/error/clamp/penalize here if value is out of bounds
        if (debug) Rcpp::Rcout << "(igWI) mu: min: " << rp->mu().minCoeff() <<
                       " max: " << rp->mu().maxCoeff() << std::endl;
                                // deviance/data-fit term reweighted by
                                // 1/phi (phi==1 reproduces the original
                                // formula exactly); the ||u||^2 penalty
                                // (sqrL) is untouched -- see
                                // misc/README_Gamma_GLMMs.md
        const double resDev = rp->resDev();
        if (resDevOut) *resDevOut = resDev;
        return resDev / rp->phi() + pp->sqrL(1.);
    }

    // FIXME: improve verbose output (remove code, even commented,
    //     intended for finding pointer/referencing/updating bugs;
    //     leave code that allows end-user to see what's going on
    //     in PWRSS iterations)
    //
    //   Separate verb settings for min/max delu, delb 
    //      (and which_min, which_max) vs entire
    //       delu/delb vectors? note length(delu) will generally be 
    //       >> length(delb) ...
    //
    // FIXME: sufficient to print just before/after update?
    // resDevOut, if non-NULL, receives rp->resDev() at the converged mean.
    static void pwrssUpdate(glmResp *rp, merPredD *pp, bool uOnly,
                            double tol, int maxit, int verbose,
                            double *resDevOut = NULL) {
        double oldpdev=std::numeric_limits<double>::max();
        double pdev;
        double resDev = std::numeric_limits<double>::quiet_NaN();
        int maxstephalfit = 20;
        bool   cvgd = false, verb = verbose > 2, moreverb = verbose > 10;
        int debug=0;

        pdev = oldpdev; // define so debugging statements work on first step
        for (int i = 0; i < maxit; i++) {
            if (verb) {
                Rcpp::Rcout << "*** pwrssUpdate step " << i << std::endl;
                if (debug) {
                    Rcpp::Rcout << "\nmin delu at iteration " << i << ": " << pp->delu().minCoeff() << std::endl;
                    Rcpp::Rcout << "\nmax delu at iteration " << i << ": " << pp->delu().maxCoeff() << std::endl;
                    Rcpp::Rcout << "\nresDev before dels, iter:  " << i << ",  " << rp->resDev() << std::endl;
                // FIXME: would like to print this in row, not column, format
                // 
                    Rcpp::Rcout << "before update:" << "pdev = " << pdev << std::endl; // if (verb) 
                }
            }
            Vec   olddelu(pp->delu()), olddelb(pp->delb());
            pdev = internal_glmerWrkIter(pp, rp, uOnly, &resDev);
            if (verb) {
                Rcpp::Rcout << "pdev=" << pdev << 
                    "; delu_min: " << pp->delu().minCoeff() <<
                    "; delu_max: " << pp->delu().maxCoeff() <<
                    "; delb_min: " << pp->delb().minCoeff() <<
                    "; delb_max: " << pp->delb().maxCoeff() <<
                    std::endl; // if (verb) 
            }
            if (std::abs((oldpdev - pdev) / pdev) < tol) {
                cvgd = true;
                // no step-halving after this iteration, so resDev belongs to the
                // mean that is left in rp
                if (resDevOut) *resDevOut = resDev;
                break;
            }

            if (ISNAN(pdev) || (pdev > oldpdev)) { 
                // PWRSS step led to _larger_ deviation, or nan; try step halving
                if (verb) Rcpp::Rcout << 
                              "\npwrssUpdate: Entering step halving loop" 
                                      << std::endl;
                for (int k = 0; k < maxstephalfit && 
                         (ISNAN(pdev) || (pdev > oldpdev)); k++) {
                    pp->setDelu((olddelu + pp->delu())/2.);
                    if (!uOnly) pp->setDelb((olddelb + pp->delb())/2.);
                    rp->updateMu(pp->linPred(1.));
                    pdev = rp->resDev() + pp->sqrL(1.);
                    if (moreverb) {
                        Rcpp::Rcout << "step-halving iteration " <<
                            k << ":  pdev=" << pdev << 
                            "; delu_min: " << pp->delu().minCoeff() <<
                            "; delu_max: " << pp->delu().maxCoeff() <<
                            "; delb_min: " << pp->delb().minCoeff() <<
                            "; delb_max: " << pp->delb().maxCoeff() <<
                            std::endl; 
                    } // if (moreverb) 
                }
                if (ISNAN(pdev)) {
		    throw runtime_error("PIRLS loop resulted in NaN value");
		}
		if ((pdev - oldpdev) > tol) {
                    // FIXME: fill in max halfstep iters in error statement
                    throw runtime_error("(maxstephalfit) PIRLS step-halvings failed to reduce deviance in pwrssUpdate");
		}    
            } // step-halving
            oldpdev = pdev;
        } // pwrss loop
        if (!cvgd)
            // FIXME: fill in max iters in error statement
            throw runtime_error("pwrssUpdate did not converge in (maxit) iterations");
    }

    // Runs pwrssUpdate() to find the conditional mode(s), profiling phi via
    // a nested fixed-point loop around it when the family has a free/
    // estimated dispersion parameter (Gamma, gaussian, inverse.gaussian --
    // glmDist::hasFreeDispersion(), mirroring hasNoScale() in
    // R/utilities.R) and dispProfile is requested
    // (glmerControl(disp_method="moment"), the default); otherwise a
    // single pwrssUpdate() call, leaving phi at its default 1.0 (fixed-
    // dispersion families, or disp_method="old/buggy" for backward
    // compatibility). The moment estimator phi = deviance/n is used at
    // each outer iteration; the math is already family-generic (resDev(),
    // Laplace()/aic() all dispatch per-family via glmFamily). Shared by
    // glmerLaplace() (nAGQ<=1) and glmerAGQ() (nAGQ>1) -- both need the
    // same mode-finding-with-profiled-phi step; only what happens with
    // the converged mode afterward differs. See
    // misc/Gamma_GLMM/README_Gamma_GLMMs.md in the Gamma_GLMM branch for
    // the derivation and validation. Returns false if even the safe
    // fallback below failed to converge for this candidate theta/beta, in
    // which case the caller should report a flat sentinel deviance
    // instead of proceeding.
    // qEff: degrees-of-freedom correction to the moment estimator's
    // denominator (phi = deviance/(n - qEff) instead of deviance/n), or
    // NA (R_finite(qEff) false) for no correction (the previous,
    // uncorrected behaviour). Computed in R (mkGlmerDevfun -> computeQEff(),
    // R/modular.R) from reTrms$Gp, since the number of independent
    // random-effects *terms* isn't reliably recoverable from Lambdat/Lind
    // alone here (a correlated multi-parameter term contributes several
    // Lind values for what is structurally still a single term) --
    // gated to glmerControl(disp_dof_correction=TRUE), and only computed
    // (non-NA) for models where every random-effects term is a scalar
    // random intercept; see misc/Gamma_GLMM/README_Gamma_GLMMs.md
    // (Gamma_GLMM branch) for the derivation and validation.
    // resDevOut, if non-NULL, receives rp->resDev() at the accepted mean (unchanged by
    // the factorization refresh at the end), so glmerLaplace() can pass it on to
    // Laplace() instead of recomputing the deviance residuals.
    static bool profilePhi(glmResp *rp, merPredD *pp, bool uOnly, double tol,
                            int maxit, int verb, bool dispProfile, int maxPhiIter,
                            double qEff, double *resDevOut = NULL) {
        if (rp->hasFreeDispersion() && dispProfile) {
            double phi = 1.;
            double lastGoodPhi = 1.;
            double n = rp->weights().sum();
            if (R_finite(qEff)) n -= qEff;
            double phiTol = 1e-8;
            for (int outer = 0; outer < maxPhiIter; ++outer) {
                rp->setPhi(phi);
                try {
                    pwrssUpdate(rp, pp, uOnly, tol, maxit, verb, resDevOut);
                } catch (std::runtime_error&) {
                    // A candidate phi destabilized this PIRLS call enough to trip its
                    // own step-halving safeguard (can happen transiently for extreme/
                    // near-singular candidate theta/beta during the outer optimizer's
                    // search). delu/delb (this call's in-progress Newton-step
                    // refinement) reflect the bad attempt; u0/beta0 (the committed
                    // baseline) are *usually* untouched by a failed pwrssUpdate, but
                    // can themselves become non-finite if the R-level optimizer wrapper
                    // ever commits a non-finite candidate as the new baseline between
                    // devfun calls (observed: bobyqa's own trust-region model can start
                    // proposing NaN candidates after enough uninformative/sentinel
                    // evaluations in a row -- a pre-existing gap in how lme4 handles
                    // that, not something this fix can safely paper over here). Recover
                    // by discarding delu/delb (back to the u0/beta0 baseline) and
                    // retrying once at the last phi that did succeed in this loop (a
                    // gentler restart than jumping all the way back to phi=1, which can
                    // itself be a large change from where the damped sequence currently
                    // is).
                    pp->setDelu(Vec::Zero(pp->u0().size()));
                    pp->setDelb(Vec::Zero(pp->beta0().size()));
                    rp->updateMu(pp->linPred(1.));
                    phi = lastGoodPhi;
                    rp->setPhi(phi);
                    try {
                        pwrssUpdate(rp, pp, uOnly, tol, maxit, verb, resDevOut);
                    } catch (std::runtime_error&) {
                        // Even that safe fallback failed for this exact candidate
                        // theta/beta. Report a large but finite deviance instead of
                        // propagating, so the outer optimizer treats this candidate
                        // as bad and moves elsewhere rather than aborting the whole
                        // glmer() fit. (Tried returning the Laplace value from the
                        // non-converged state instead of this flat constant -- that
                        // was worse: it can be misleadingly low near a degenerate
                        // boundary and pulls the optimizer toward it rather than
                        // away.)
                        return false;
                    }
                    break;
                }
                double phiNew = rp->resDev() / n;
                bool cvgd = std::abs(phiNew - phi) / phi < phiTol;
                lastGoodPhi = phi;
                // Damp the update: take only a small step (in log space) toward
                // phiNew each outer iteration, rather than jumping straight to it --
                // reduces (but, per the fallback above, doesn't have to eliminate)
                // how often the safeguard above is needed.
                phi = std::exp(0.9 * std::log(phi) + 0.1 * std::log(phiNew));
                if (cvgd) break;
            }
            rp->setPhi(phi);
        } else {
            // Either a fixed-dispersion family (binomial/poisson: phi
            // stays at its default 1.0, exactly as always), or
            // disp_method="old/buggy" for a free-dispersion family:
            // reproduces the original pre-fix behaviour, where the PIRLS
            // working weights are computed disp-blind (phi==1) and only
            // the final reported deviance (via aic()'s own internal dev/n
            // plug-in) is dispersion-aware. Kept for backward
            // compatibility -- see glmerControl(disp_method=).
            pwrssUpdate(rp, pp, uOnly, tol, maxit, verb, resDevOut);
        }
        // PIRLS updates mu after forming the working factorization. Rebuild
        // it at the accepted mean and final phi before Laplace or AGQ uses it.
        // Do not solve again: that would change the accepted coefficients and
        // leave the factorization one iteration behind again.
        pp->updateXwts(rp->sqrtWrkWt(), false);  // L is refreshed by updateDecomp()
        pp->updateDecomp();
        return true;
    }

    SEXP glmerLaplace(SEXP pp_, SEXP rp_, SEXP nAGQ_, SEXP tol_, SEXP maxit_, SEXP verbose_,
                       SEXP dispProfile_, SEXP maxPhiIter_, SEXP qEff_) {
        BEGIN_RCPP;
        XPtr<glmResp>  rp(rp_);
        XPtr<merPredD> pp(pp_);

        if ( ::Rf_asInteger(verbose_) >100) {
            Rcpp::Rcout << "\nglmerLaplace resDev:  " << rp->resDev() << std::endl;
            Rcpp::Rcout << "\ndelb 1:  " << pp->delb() << std::endl;
        }
        bool    uOnly(::Rf_asInteger(nAGQ_));
        double     tol(::Rf_asReal(tol_));
        int      maxit(::Rf_asInteger(maxit_));
        int       verb(::Rf_asInteger(verbose_));
        // dispProfile is R's glmerControl(disp_method=...) == "moment"
        // (TRUE) vs "old/buggy" (FALSE); maxPhiIter is glmerControl's
        // maxPhiIter, capping the nested loop in profilePhi(); qEff is
        // glmerControl(disp_dof_correction=)'s degrees-of-freedom
        // correction (NA if disabled/not applicable -- see profilePhi()).
        bool dispProfile(::Rf_asLogical(dispProfile_));
        int  maxPhiIter(::Rf_asInteger(maxPhiIter_));
        double    qEff(::Rf_asReal(qEff_));

        // NaN unless profilePhi() ran a PIRLS solve (e.g. maxPhiIter == 0 skips it)
        double resDev = std::numeric_limits<double>::quiet_NaN();
        if (!profilePhi(rp, pp, uOnly, tol, maxit, verb, dispProfile, maxPhiIter, qEff, &resDev))
            return ::Rf_ScalarReal(1e10);
        if (ISNAN(resDev))
            return ::Rf_ScalarReal(rp->Laplace(pp->ldL2(), pp->ldRX2(), pp->sqrL(1.)));
        return ::Rf_ScalarReal(rp->LaplaceAtDev(pp->ldL2(), pp->ldRX2(), pp->sqrL(1.), resDev));
        END_RCPP;
    }

    // function used below in glmerAGQ
    //
    // fac: mapped integer vector indicating the factor levels
    // u: current conditional modes (level-major: level j owns
    // entries j*k, ..., j*k + k - 1)
    // devRes: current deviance residuals (i.e. similar to results of
    // family()$dev.resid, but computed in glmFamily.cpp)
    // phi: current (profiled, or fixed at 1 for fixed-dispersion
    // families) dispersion parameter -- the deviance-residual part is
    // reweighted by 1/phi (mirrors sqrtWrkWt()'s d_phi reweighting and
    // profilePhi()'s use in glmerLaplace()); the u^2 penalty is left
    // unscaled, same split as everywhere else in this fix. phi==1
    // reproduces the original formula exactly.
    // k: number of random effects per level (columns of the term)
    static Ar1 devcCol(const MiVec& fac, const Ar1& u, const Ar1& devRes, double phi,
                       int k) {
        const int nlev(u.size() / k);
        Ar1  ans(nlev);
        for (int j = 0; j < nlev; ++j) ans[j] = u.segment(j * k, k).square().sum();
        for (int i = 0; i < devRes.size(); ++i) ans[fac[i] - 1] += devRes[i] / phi;
        // return: vector of length = number of grouping factor
        // levels, containing the squared length of each level's
        // conditional modes plus the sum of the (phi-reweighted)
        // deviance residuals associated with each level
        return ans;
    }

    static double sqrt2pi = std::sqrt(2. * M_PI);

    // tol: tolerance for pirls
    // maxit: maximum number of pirls iterations
    // GQmat: quadrature rule for a k-dimensional standard normal, one
    //   node per row: columns 0..k-1 are the node coordinates, column k
    //   the weight (weights sum to 1; may be negative for sparse grids)
    //   and column k+1 the log standard-normal density at the node
    //   (summed over dimensions)
    // fac: grouping factor (gets converted to mapped integer below)
    // k: number of random effects per level of fac (columns of the
    //   single random-effects term)
    // dispProfile, maxPhiIter, qEff: as in glmerLaplace() -- see
    // profilePhi(). (qEff will always reduce to the trivial K=1 case
    // here in practice, since AGQ is only reachable for a single
    // random-effects term, but there's no need to special-case that.)
    //
    // The penalized-deviance Hessian Lambda'Z'WZLambda + I is block-
    // diagonal with one k x k block H_j = R_j'R_j per level. Each level's
    // integral is evaluated on the nodes u_j = uhat_j + R_j^{-1} z; the
    // log|R_j|^2 terms are already part of ldL2, so only the quadrature
    // correction to the Laplace approximation is accumulated here. All
    // levels are conditionally independent, so each node needs a single
    // evaluation of the linear predictor for all levels at once.
    SEXP glmerAGQ(SEXP pp_, SEXP rp_, SEXP tol_, SEXP maxit_, SEXP GQmat_, SEXP fac_, SEXP k_,
                  SEXP verbose_, SEXP dispProfile_, SEXP maxPhiIter_, SEXP qEff_) {
        BEGIN_RCPP;

        XPtr<glmResp>     rp(rp_);
        XPtr<merPredD>    pp(pp_);
        const MiVec      fac(as<MiVec>(fac_)); // convert grouping
                                               // factor to mapped
                                               // integer
        const int          k(::Rf_asInteger(k_));
        double           tol(::Rf_asReal(tol_));
        int            maxit(::Rf_asInteger(maxit_));
        double          verb(::Rf_asReal(verbose_));
        bool     dispProfile(::Rf_asLogical(dispProfile_));
        int       maxPhiIter(::Rf_asInteger(maxPhiIter_));
        double         qEff(::Rf_asReal(qEff_));
        if (fac.size() != rp->mu().size())
            throw std::invalid_argument("size of fac must match dimension of response vector");
        const MMat     GQmat(as<MMat>(GQmat_));
        if (k < 1 || GQmat.cols() != k + 2)
            throw std::invalid_argument("GQmat must have k + 2 columns");
        const int          q(pp->u0().size());
        if (q % k != 0)
            throw std::invalid_argument("AGQ only defined for a single random-effects term");
        const int       nlev(q / k);
        if (fac.minCoeff() < 1 || fac.maxCoeff() > nlev)
            throw std::invalid_argument("grouping factor does not match the random effects");

        // Find the conditional mode(s), profiling phi via the same
        // nested fixed-point loop glmerLaplace() uses for free-
        // dispersion families (a no-op single pwrssUpdate() call
        // otherwise, as before).
        if (!profilePhi(rp, pp, true, tol, maxit, (int) verb, dispProfile, maxPhiIter, qEff))
            return ::Rf_ScalarReal(1e10);
        double phi(rp->phi());

                    // devc0: vector with one element per grouping
                    // factor level containing the the squared
                    // conditional modes plus the sum of the (phi-
                    // reweighted) deviance residuals associated with
                    // each level
        const Ar1      devc0(devcCol(fac, pp->u(1.), rp->devResid(), phi, k));

        // Per-level blocks H_j of Lambda'Z'WZLambda + I, accumulated
        // directly from the columns (observations) of LamtUt =
        // Lambda'Z'W^{1/2} (current after profilePhi()), rather than read
        // from the CHOLMOD factor (whose layout depends on the
        // fill-reducing permutation). Rinv[j] = R_j^{-1}, H_j = R_j'R_j.
        std::vector<Mat>  Rinv(nlev, Mat::Identity(k, k));
        {
            const merPredD::MSpMatrixd& LamtUt(pp->LamtUt());
            for (int i = 0; i < LamtUt.outerSize(); ++i) {
                const int j(fac[i] - 1);
                Vec v(Vec::Zero(k));
                for (merPredD::MSpMatrixd::InnerIterator it(LamtUt, i); it; ++it) {
                    const int r(it.index() - j * k);
                    if (r < 0 || r >= k) {
                        if (it.value() != 0)
                            throw std::invalid_argument("AGQ only defined for a single random-effects term");
                    } else v[r] = it.value();
                }
                Rinv[j].selfadjointView<Eigen::Lower>().rankUpdate(v);
            }
            for (int j = 0; j < nlev; ++j) {
                Eigen::LLT<Mat> llt(Rinv[j].selfadjointView<Eigen::Lower>());
                if (llt.info() != Eigen::Success)
                    throw std::runtime_error("AGQ: Cholesky decomposition of Hessian block failed");
                Rinv[j] = llt.matrixU().solve(Mat::Identity(k, k));
            }
        }

        // Per-level quadrature sums  s_j = sum_i w_i exp(a_ij), held on a
        // scaled log scale (m_j = running max of a_ij, so that the
        // returned sum is m_j + log(s_j)) to avoid under/overflow; this
        // works with negative weights as long as the final s_j > 0.
        const double  lnorm(k * std::log(sqrt2pi));
        Ar1   m(Ar1::Constant(nlev, -std::numeric_limits<double>::infinity()));
        Ar1   s(Ar1::Zero(nlev));
        Ar1   a(nlev);
        Vec   delta(q);
        for (int i = 0; i < GQmat.rows(); ++i) {
            const Vec  z(GQmat.row(i).head(k).transpose());
            const double w(GQmat(i, k));
            if ((z.array() == 0).all())
                a.setZero(); // exp(-ldnorm(0)) / (2 pi)^(k/2) == 1
            else {
                for (int j = 0; j < nlev; ++j)
                    delta.segment(j * k, k) = Rinv[j] * z;
                pp->setU0(delta); // to be added to current delu
                rp->updateMu(pp->linPred(1.));
                a = -0.5 * (devcCol(fac, pp->u(1.), rp->devResid(), phi, k) - devc0) -
                    GQmat(i, k + 1) - lnorm;
            }
            for (int j = 0; j < nlev; ++j) {
                if (a[j] > m[j]) {
                    s[j] = s[j] * std::exp(m[j] - a[j]) + w;
                    m[j] = a[j];
                } else s[j] += w * std::exp(a[j] - m[j]);
            }
        }
        pp->setU0(Vec::Zero(q)); // restore settings from pwrssUpdate;
        rp->updateMu(pp->linPred(1.));
        // per-level log quadrature corrections to the Laplace
        // approximation (NA where the sum is non-positive), returned as
        // attribute "AGQcorr" for diagnostics (see glmerAGQcheck() in
        // R/lmer.R)
        Rcpp::NumericVector corr(nlev);
        for (int j = 0; j < nlev; ++j)
            corr[j] = (s[j] > 0) ? m[j] + std::log(s[j]) : NA_REAL;
        if ((s <= 0).any()) {
            // only possible for rules with negative weights (sparse grids)
            if (verb > 0)
                Rcpp::Rcout << "glmerAGQ: non-positive quadrature sum" << std::endl;
            Rcpp::NumericVector ans = Rcpp::NumericVector::create(1e10);
            ans.attr("AGQcorr") = corr;
            return ans;
        }
        // devc0.sum() (the raw, phi-free deviance-based term) is
        // replaced by rp->Laplace(ldL2, 0., sqrL) -- the same density-
        // based fit term glmerLaplace() reports, which correctly
        // includes the phi-dependent density-normalizing constant
        // (via aic(), self-consistent with the profiled phi at this
        // converged mode -- see profilePhi()/misc/Gamma_GLMM/
        // README_Gamma_GLMMs.md) that a bare deviance sum omits.
        Rcpp::NumericVector ans = Rcpp::NumericVector::create(
            rp->Laplace(pp->ldL2(), 0., pp->sqrL(1.)) - 2 * (m + s.log()).sum());
        ans.attr("AGQcorr") = corr;
        return ans;
        END_RCPP;
    }

    // called only from prssUpdate() :
    static void nstepFac(nlsResp *rp, merPredD *pp, double prss0, int verb) {
        for (double fac = 1.; fac > 0.001; fac /= 2.) {
            double prss1 = rp->updateMu(pp->linPred(fac)) + pp->sqrL(fac);
            if (verb > 3)
                ::Rprintf("   nstepFac(), fac=%6.4f, prss0-prss1=%10g\n",
                          fac, prss0 - prss1);
            if (prss1 < prss0) {
                pp->installPars(fac);
                return;
            }
        }
        throw runtime_error("step factor reduced below 0.001 without reducing pwrss");
    }

    static void prssUpdate(nlsResp *rp, merPredD *pp, int verb, bool uOnly,
                           double tol, int maxit) {
        bool cvgd(false);
        for (int it=0; it < maxit; ++it) {
            rp->updateMu(pp->linPred(0.));
            pp->updateXwts(rp->sqrtXwt(), false);  // L is refreshed by updateDecomp()
            pp->updateDecomp();
            pp->updateRes(rp->wtres());
            double pwrs0(pwrss(rp, pp, 0.)),
                ccrit((uOnly ? pp->solveU() : pp->solve())/pwrs0);
            if (verb > 3)
                ::Rprintf(" it=%d, pwrs0=%10g, ccrit=%10g, tol=%10g\n",
                          it, pwrs0, ccrit, tol);
            if (ccrit < tol) {
                cvgd = true;
                break;
            }
            nstepFac(rp, pp, pwrs0, verb);
        }
        if (!cvgd) throw runtime_error("prss{Update} failed to converge in 'maxit' iterations");
    }

    SEXP nlmerLaplace(SEXP pp_, SEXP rp_, SEXP theta_, SEXP u0_, SEXP beta0_,
                      SEXP verbose_, SEXP uOnly_, SEXP tol_, SEXP maxit_) {
        BEGIN_RCPP;

        XPtr<nlsResp>     rp(rp_);
        XPtr<merPredD>    pp(pp_);
        pp->setTheta(as<MVec>(theta_));
        pp->setU0   (as<MVec>(u0_));
        pp->setBeta0(as<MVec>(beta0_));
        prssUpdate(rp, pp, ::Rf_asInteger(verbose_), ::Rf_asLogical(uOnly_),
                   ::Rf_asReal(tol_), ::Rf_asInteger(maxit_));
        return ::Rf_ScalarReal(rp->Laplace(pp->ldL2(), pp->ldRX2(), pp->sqrL(1.)));

        END_RCPP;
    }

    SEXP golden_Create(SEXP lower_, SEXP upper_) {
        BEGIN_RCPP;
        Golden *ans = new Golden(::Rf_asReal(lower_), ::Rf_asReal(upper_));
        return wrap(XPtr<Golden>(ans, true));
        END_RCPP;
    }

    SEXP golden_newf(SEXP ptr_, SEXP f_) {
        BEGIN_RCPP;
        XPtr<Golden>(ptr_)->newf(::Rf_asReal(f_));
        END_RCPP;
    }

    SEXP golden_xeval(SEXP ptr_) {
        BEGIN_RCPP;
        return wrap(XPtr<Golden>(ptr_)->xeval());
        END_RCPP;
    }

    SEXP golden_value(SEXP ptr_) {
        BEGIN_RCPP;
        return wrap(XPtr<Golden>(ptr_)->value());
        END_RCPP;
    }

    SEXP golden_xpos(SEXP ptr_) {
        BEGIN_RCPP;
        return wrap(XPtr<Golden>(ptr_)->xpos());
        END_RCPP;
    }

    SEXP isNullExtPtr(SEXP Ptr) {
        void *ptr = R_ExternalPtrAddr(Ptr);
        return ::Rf_ScalarLogical(ptr == (void*)NULL);
    }
  
    void setNullExtPtr(SEXP Ptr) {
        return R_ClearExternalPtr(Ptr);
    }

    // linear model response (also the base class for other response classes)

    SEXP lm_Create(SEXP y, SEXP weights, SEXP offset, SEXP mu,
                   SEXP sqrtXwt, SEXP sqrtrwt, SEXP wtres) {
        BEGIN_RCPP;
        lmResp *ans = new lmResp(y, weights, offset, mu, sqrtXwt, sqrtrwt, wtres);
        return wrap(XPtr<lmResp>(ans, true));
        END_RCPP;
    }

    SEXP lm_setOffset(SEXP ptr_, SEXP offset) {
        BEGIN_RCPP;
        XPtr<lmResp>(ptr_)->setOffset(as<MVec>(offset));
        END_RCPP;
    }

    SEXP lm_setResp(SEXP ptr_, SEXP resp) {
        BEGIN_RCPP;
        XPtr<lmResp>(ptr_)->setResp(as<MVec>(resp));
        END_RCPP;
    }

    SEXP lm_setWeights(SEXP ptr_, SEXP weights) {
        BEGIN_RCPP;
        XPtr<lmResp>(ptr_)->setWeights(as<MVec>(weights));
        END_RCPP;
    }

    SEXP lm_wrss(SEXP ptr_) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<lmResp>(ptr_)->wrss());
        END_RCPP;
    }

    SEXP lm_updateMu(SEXP ptr_, SEXP gamma) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<lmerResp>(ptr_)->updateMu(as<MVec>(gamma)));
        END_RCPP;
    }

    // linear mixed-effects model response

    SEXP lmer_Create(SEXP y, SEXP weights, SEXP offset, SEXP mu,
                     SEXP sqrtXwt, SEXP sqrtrwt, SEXP wtres) {
        BEGIN_RCPP;
        lmerResp *ans = new lmerResp(y, weights, offset, mu, sqrtXwt, sqrtrwt, wtres);
        return wrap(XPtr<lmerResp>(ans, true));
        END_RCPP;
    }

    SEXP lmer_setREML(SEXP ptr_, SEXP REML) {
        BEGIN_RCPP;
        int reml = ::Rf_asInteger(REML);
        XPtr<lmerResp>(ptr_)->setReml(reml);
        return ::Rf_ScalarInteger(reml);
        END_RCPP;
    }

    SEXP lmer_Laplace(SEXP ptr_, SEXP ldL2, SEXP ldRX2, SEXP sqrL, SEXP sigma_sq) {
        BEGIN_RCPP;
        if (Rf_isNull(sigma_sq))
            return ::Rf_ScalarReal(XPtr<lmerResp>(ptr_)->Laplace(::Rf_asReal(ldL2),
                                                                 ::Rf_asReal(ldRX2),
                                                                 ::Rf_asReal(sqrL)));
        return ::Rf_ScalarReal(XPtr<lmerResp>(ptr_)->Laplace(::Rf_asReal(ldL2),
                                                             ::Rf_asReal(ldRX2),
                                                             ::Rf_asReal(sqrL),
                                                             ::Rf_asReal(sigma_sq)));
        END_RCPP;
    }

    static double lmer_dev(XPtr<merPredD> ppt, XPtr<lmerResp> rpt, const Eigen::VectorXd& theta) {
        int debug=0;
        double val;

        ppt->setTheta(theta);

        ppt->updateXwts(rpt->sqrtXwt(), false);  // L is refreshed by updateDecomp()
        ppt->updateDecomp();
        rpt->updateMu(ppt->linPred(0.));
        ppt->updateRes(rpt->wtres());
        ppt->solve();
        rpt->updateMu(ppt->linPred(1.));
        val=rpt->Laplace(ppt->ldL2(), ppt->ldRX2(), ppt->sqrL(1.));
        if (debug) {
            Rcpp::Rcout.precision(10);
            Rcpp::Rcout << "lmer_dev: theta=" <<
                ppt->theta() << ", val=" << val << std::endl;
        }

        return val;
    }

    SEXP lmer_Deviance(SEXP pptr_, SEXP rptr_, SEXP theta_) {
        BEGIN_RCPP;
        XPtr<lmerResp>   rpt(rptr_);
        XPtr<merPredD>   ppt(pptr_);
        return ::Rf_ScalarReal(lmer_dev(ppt, rpt, as<MVec>(theta_)));
        END_RCPP;
    }

    SEXP lmer_opt1(SEXP pptr_, SEXP rptr_, SEXP lower_, SEXP upper_) {
        BEGIN_RCPP;
        XPtr<lmerResp>     rpt(rptr_);
        XPtr<merPredD>     ppt(pptr_);
        Eigen::VectorXd     th(1);
        optimizer::Golden gold(::Rf_asReal(lower_), ::Rf_asReal(upper_));
        for (int i = 0; i < 30; ++i) {
            th[0] = gold.xeval();
            gold.newf(lmer_dev(ppt, rpt, th));
        }
        return List::create(Named("theta") = ::Rf_ScalarReal(gold.xpos()),
                            Named("objective") = ::Rf_ScalarReal(gold.value()));
        END_RCPP;
    }

    // dense predictor module for mixed-effects models

    SEXP merPredDCreate(SEXP Xs, SEXP Lambdat, SEXP LamtUt, SEXP Lind,
                        SEXP RZX, SEXP Ut, SEXP Utr, SEXP V, SEXP VtV,
                        SEXP Vtr, SEXP Xwts, SEXP Zt, SEXP beta0,
                        SEXP delb, SEXP delu, SEXP theta, SEXP u0) {
        BEGIN_RCPP;
        merPredD *ans = new merPredD(Xs, Lambdat, LamtUt, Lind, RZX, Ut, Utr, V, VtV,
                                     Vtr, Xwts, Zt, beta0, delb, delu, theta, u0);
        return wrap(XPtr<merPredD>(ans, true));
        END_RCPP;
    }

                                // setters
    SEXP merPredDsetTheta(SEXP ptr, SEXP theta) {
        BEGIN_RCPP;
        XPtr<merPredD>(ptr)->setTheta(as<MVec>(theta));
        return theta;
        END_RCPP;
    }

    SEXP merPredDsetZt(SEXP ptr, SEXP ZtNonZero) {
        BEGIN_RCPP;
        XPtr<merPredD>(ptr)->setZt(as<MVec>(ZtNonZero));
        return ZtNonZero;
        END_RCPP;
    }

    SEXP merPredDsetBeta0(SEXP ptr, SEXP beta0) {
        BEGIN_RCPP;
        XPtr<merPredD>(ptr)->setBeta0(as<MVec>(beta0));
        END_RCPP;
    }


    SEXP merPredDsetDelu(SEXP ptr, SEXP delu) {
        BEGIN_RCPP;
        XPtr<merPredD>(ptr)->setDelu(as<MVec>(delu));
        END_RCPP;
    }


    SEXP merPredDsetDelb(SEXP ptr, SEXP delb) {
        BEGIN_RCPP;
        XPtr<merPredD>(ptr)->setDelb(as<MVec>(delb));
        END_RCPP;
    }
                                // getters
    SEXP merPredDCcNumer(SEXP ptr) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<merPredD>(ptr)->CcNumer());
        END_RCPP;
    }

    SEXP merPredDL(SEXP ptr) {
        BEGIN_RCPP;
        return wrap(XPtr<merPredD>(ptr)->L());
        END_RCPP;
    }

    SEXP merPredDPvec(SEXP ptr) {
        BEGIN_RCPP;
        return wrap(XPtr<merPredD>(ptr)->Pvec());
        END_RCPP;
    }

    SEXP merPredDRX(SEXP ptr) {
        BEGIN_RCPP;
        return wrap(XPtr<merPredD>(ptr)->RX());
        END_RCPP;
    }

    SEXP merPredDRXi(SEXP ptr) {
        BEGIN_RCPP;
        return wrap(XPtr<merPredD>(ptr)->RXi());
        END_RCPP;
    }

    SEXP merPredDRXdiag(SEXP ptr) {
        BEGIN_RCPP;
        return wrap(XPtr<merPredD>(ptr)->RXdiag());
        END_RCPP;
    }

    SEXP merPredDcondVar(SEXP ptr, SEXP rho) {
        BEGIN_RCPP;
        return wrap(XPtr<merPredD>(ptr)->condVar(Rcpp::Environment(rho)));
        END_RCPP;
    }

    SEXP merPredDldL2(SEXP ptr) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<merPredD>(ptr)->ldL2());
        END_RCPP;
    }

    SEXP merPredDldRX2(SEXP ptr) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<merPredD>(ptr)->ldRX2());
        END_RCPP;
    }

    SEXP merPredDunsc(SEXP ptr) {
        BEGIN_RCPP;
        return wrap(XPtr<merPredD>(ptr)->unsc());
        END_RCPP;
    }

    // methods

    SEXP merPredDb(SEXP ptr, SEXP fac) {
        BEGIN_RCPP;
        return wrap(XPtr<merPredD>(ptr)->b(::Rf_asReal(fac)));
        END_RCPP;
    }

    SEXP merPredDbeta(SEXP ptr, SEXP fac) {
        BEGIN_RCPP;
        return wrap(XPtr<merPredD>(ptr)->beta(::Rf_asReal(fac)));
        END_RCPP;
    }

    SEXP merPredDinstallPars(SEXP ptr, SEXP fac) {
        BEGIN_RCPP;
        XPtr<merPredD>(ptr)->installPars(::Rf_asReal(fac));
        END_RCPP;
    }

    SEXP merPredDlinPred(SEXP ptr, SEXP fac) {
        BEGIN_RCPP;
        return wrap(XPtr<merPredD>(ptr)->linPred(::Rf_asReal(fac)));
        END_RCPP;
    }

    SEXP merPredDsolve(SEXP ptr) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<merPredD>(ptr)->solve());
        END_RCPP;
    }

    SEXP merPredDsolveU(SEXP ptr) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<merPredD>(ptr)->solveU());
        END_RCPP;
    }

    SEXP merPredDsqrL(SEXP ptr, SEXP fac) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<merPredD>(ptr)->sqrL(::Rf_asReal(fac)));
        END_RCPP;
    }

    SEXP merPredDu(SEXP ptr, SEXP fac) {
        BEGIN_RCPP;
        return wrap(XPtr<merPredD>(ptr)->u(::Rf_asReal(fac)));
        END_RCPP;
    }

    SEXP merPredDupdateDecomp(SEXP ptr, SEXP xPenalty_) {
        BEGIN_RCPP;
        if (Rf_isNull(xPenalty_)) XPtr<merPredD>(ptr)->updateDecomp(NULL);
        else {
            const Mat & xPenalty(as<MMat>(xPenalty_));
            XPtr<merPredD>(ptr)->updateDecomp(&xPenalty);
        }
        END_RCPP;
    }

    SEXP merPredDupdateL(SEXP ptr) {
        BEGIN_RCPP;
        XPtr<merPredD>(ptr)->updateL();
        END_RCPP;
    }

    SEXP merPredDupdateLamtUt(SEXP ptr) {
        BEGIN_RCPP;
        XPtr<merPredD>(ptr)->updateLamtUt();
        END_RCPP;
    }

    SEXP merPredDupdateRes(SEXP ptr, SEXP wtres) {
        BEGIN_RCPP;
        XPtr<merPredD>(ptr)->updateRes(as<MVec>(wtres));
        END_RCPP;
    }

    SEXP merPredDupdateXwts(SEXP ptr, SEXP wts) {
        BEGIN_RCPP;
        XPtr<merPredD>(ptr)->updateXwts(as<MVec>(wts));
        END_RCPP;
    }

    SEXP NelderMead_Create(SEXP lb_, SEXP ub_, SEXP xstep0_, SEXP x_, SEXP xtol_) {
        BEGIN_RCPP;
        MVec  lb(as<MVec>(lb_)), ub(as<MVec>(ub_)), xstep0(as<MVec>(xstep0_)), x(as<MVec>(x_));
        Nelder_Mead *ans =
            new Nelder_Mead(lb, ub, xstep0, x, optimizer::nl_stop(as<MVec>(xtol_)));
        return wrap(XPtr<Nelder_Mead>(ans, true));
        END_RCPP;
    }

    SEXP NelderMead_newf(SEXP ptr_, SEXP f_) {
        BEGIN_RCPP;
        switch (XPtr<Nelder_Mead>(ptr_)->newf(::Rf_asReal(f_))) {
        case optimizer::nm_evals:         return ::Rf_ScalarInteger(-4);
        case optimizer::nm_forced:        return ::Rf_ScalarInteger(-3);
        case optimizer::nm_nofeasible:    return ::Rf_ScalarInteger(-2);
        case optimizer::nm_x0notfeasible: return ::Rf_ScalarInteger(-1);
        case optimizer::nm_active:        return ::Rf_ScalarInteger(0);
        case optimizer::nm_minf_max:      return ::Rf_ScalarInteger(1);
        case optimizer::nm_fcvg:          return ::Rf_ScalarInteger(2);
        case optimizer::nm_xcvg:          return ::Rf_ScalarInteger(3);
        }
        END_RCPP;
    }

    SEXP NelderMead_setForce_stop(SEXP ptr_, SEXP stp_) {
        BEGIN_RCPP;
        XPtr<Nelder_Mead>(ptr_)->setForce_stop(::Rf_asLogical(stp_));
        END_RCPP;
    }

    SEXP NelderMead_setFtol_abs(SEXP ptr_, SEXP fta_) {
        BEGIN_RCPP;
        XPtr<Nelder_Mead>(ptr_)->setFtol_rel(::Rf_asReal(fta_));
        END_RCPP;
    }

    SEXP NelderMead_setFtol_rel(SEXP ptr_, SEXP ftr_) {
        BEGIN_RCPP;
        XPtr<Nelder_Mead>(ptr_)->setFtol_rel(::Rf_asReal(ftr_));
        END_RCPP;
    }

    SEXP NelderMead_setIprint(SEXP ptr_, SEXP ip_) {
        BEGIN_RCPP;
        XPtr<Nelder_Mead>(ptr_)->set_Iprint(::Rf_asInteger(ip_));
        END_RCPP;
    }

    SEXP NelderMead_setMaxeval(SEXP ptr_, SEXP mm_) {
        BEGIN_RCPP;
        XPtr<Nelder_Mead>(ptr_)->set_Maxeval(::Rf_asInteger(mm_));
        END_RCPP;
    }

    SEXP NelderMead_setMinf_max(SEXP ptr_, SEXP mm_) {
        BEGIN_RCPP;
        XPtr<Nelder_Mead>(ptr_)->setMinf_max(::Rf_asReal(mm_));
        END_RCPP;
    }

    SEXP NelderMead_xeval(SEXP ptr_) {
        BEGIN_RCPP;
        return wrap(XPtr<Nelder_Mead>(ptr_)->xeval());
        END_RCPP;
    }

    SEXP NelderMead_value(SEXP ptr_) {
        BEGIN_RCPP;
        return wrap(XPtr<Nelder_Mead>(ptr_)->value());
        END_RCPP;
    }

    SEXP NelderMead_xpos(SEXP ptr_) {
        BEGIN_RCPP;
        return wrap(XPtr<Nelder_Mead>(ptr_)->xpos());
        END_RCPP;
    }

                                // return the number of function evaluations performed
    SEXP NelderMead_evals(SEXP ptr_) { 
        BEGIN_RCPP;
        return wrap(int(XPtr<Nelder_Mead>(ptr_)->evals()));
        END_RCPP;
    }

    // nonlinear model response (also the base class for other response classes)

    SEXP nls_Create(SEXP y, SEXP weights, SEXP offset, SEXP mu, SEXP sqrtXwt,
                    SEXP sqrtrwt, SEXP wtres, SEXP gamma, SEXP mod, SEXP env, SEXP pnms) {
        BEGIN_RCPP;
        nlsResp *ans =
            new nlsResp(y, weights, offset, mu, sqrtXwt, sqrtrwt, wtres, gamma, mod, env, pnms);
        return wrap(XPtr<nlsResp>(ans, true));
        END_RCPP;
    }

    SEXP nls_Laplace(SEXP ptr_, SEXP ldL2, SEXP ldRX2, SEXP sqrL) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<nlsResp>(ptr_)->
                               Laplace(::Rf_asReal(ldL2),
                                       ::Rf_asReal(ldRX2),
                                       ::Rf_asReal(sqrL)));
        END_RCPP;
    }

    SEXP nls_updateMu(SEXP ptr_, SEXP gamma) {
        BEGIN_RCPP;
        return ::Rf_ScalarReal(XPtr<nlsResp>(ptr_)->updateMu(as<MVec>(gamma)));
        END_RCPP;
    }

    SEXP showlocation(SEXP obj) {
        int ll = Rf_length(obj);
        if (Rf_isReal(obj)) {
            double *vv = REAL(obj);
            Rcpp::Rcout << "Numeric vector of length " << ll
                        << " at location: " << vv << std::endl;
            if (ll > 0) {
                Rcpp::Rcout << "Values: " << vv[0];
                for(int i = 1; i < std::min(ll, 5); ++i)
                    Rcpp::Rcout << "," << vv[i];
                if (ll > 8) Rcpp::Rcout << ",...,";
                for (int i = std::max(5, ll - 3); i < ll; ++i)
                    Rcpp::Rcout << "," << vv[i];
                Rcpp::Rcout << std::endl;
            }
        }
        if (Rf_isInteger(obj)) {
            int *vv = INTEGER(obj);
            Rcpp::Rcout << "Numeric vector of length " << ll
                        << " at location: " << vv << std::endl;
            if (ll > 0) {
                Rcpp::Rcout << "Values: " << vv[0];
                for(int i = 1; i < std::min(ll, 5); ++i)
                    Rcpp::Rcout << "," << vv[i];
                if (ll > 8) Rcpp::Rcout << ",...,";
                for (int i = std::max(5,ll - 3); i < ll; ++i)
                    Rcpp::Rcout << "," << vv[i];
                Rcpp::Rcout << std::endl;
            }
        }
        return R_NilValue;
    }
}

#include <R_ext/Rdynload.h>

#define CALLDEF(name, n)  {#name, (DL_FUNC) &name, n}

static R_CallMethodDef CallEntries[] = {

    CALLDEF(Eigen_SSE, 0),

    CALLDEF(allPerm_int, 2),

    CALLDEF(deepcopy, 1),

    CALLDEF(glm_Create, 10),    // generate external pointer

    CALLDEF(glm_setN, 2),       // setters
    CALLDEF(glm_setTheta,       2),

    CALLDEF(glm_aic,            1), // getters
    CALLDEF(glm_devResid,       1),
    CALLDEF(glm_family,         1),
    CALLDEF(glm_link,           1),
    CALLDEF(glm_muEta,          1),
    CALLDEF(glm_phi,            1),
    CALLDEF(glm_resDev,         1),
    CALLDEF(glm_sqrtWrkWt,      1),
    CALLDEF(glm_theta,          1),
    CALLDEF(glm_variance,       1),
    CALLDEF(glm_wtWrkResp,      1),
    CALLDEF(glm_wrkResids,      1),
    CALLDEF(glm_wrkResp,        1),

    CALLDEF(glm_Laplace,        4), // methods
    CALLDEF(glm_updateMu,       2),
    CALLDEF(glm_updateWts,      1),

    CALLDEF(glmFamily_Create,   1), // generate external pointer

    CALLDEF(glmFamily_aic,      6), // methods
    CALLDEF(glmFamily_link,     2),
    CALLDEF(glmFamily_linkInv,  2),
    CALLDEF(glmFamily_devResid, 4),
    CALLDEF(glmFamily_muEta,    2),
    CALLDEF(glmFamily_setTheta, 2),
    CALLDEF(glmFamily_theta,    1),
    CALLDEF(glmFamily_variance, 2),

    CALLDEF(glmerAGQ,           11),
    CALLDEF(glmerLaplace,       9),

    CALLDEF(golden_Create,      2),
    CALLDEF(golden_newf,        2),
    CALLDEF(golden_value,       1),
    CALLDEF(golden_xeval,       1),
    CALLDEF(golden_xpos,        1),

    CALLDEF(isNullExtPtr,       1),
    CALLDEF(setNullExtPtr,      1),

    CALLDEF(lm_Create,          7), // generate external pointer

    CALLDEF(lm_setOffset,       2), // setters
    CALLDEF(lm_setResp,         2),
    CALLDEF(lm_setWeights,      2),

    CALLDEF(lm_wrss,            1), // getter

    CALLDEF(lm_updateMu,        2), // method

    CALLDEF(lmer_Create,        7), // generate external pointer

    CALLDEF(lmer_setREML,       2), // setter

    CALLDEF(lmer_Deviance,      3), // methods
    CALLDEF(lmer_Laplace,       5),
    CALLDEF(lmer_opt1,          4),

    CALLDEF(merPredDCreate,    17), // generate external pointer

    CALLDEF(merPredDsetTheta,   2), // setters
    CALLDEF(merPredDsetZt,      2), 
    CALLDEF(merPredDsetBeta0,   2), 

    CALLDEF(merPredDsetDelu,    2), // setters
    CALLDEF(merPredDsetDelb,    2), 

    CALLDEF(merPredDCcNumer,    1), // getters
    CALLDEF(merPredDL,          1),
    CALLDEF(merPredDPvec,       1),
    CALLDEF(merPredDRX,         1),
    CALLDEF(merPredDRXdiag,     1),
    CALLDEF(merPredDRXi,        1),
    CALLDEF(merPredDldL2,       1),
    CALLDEF(merPredDldRX2,      1),
    CALLDEF(merPredDunsc,       1),

    CALLDEF(merPredDb,          2), // methods
    CALLDEF(merPredDbeta,       2),
    CALLDEF(merPredDcondVar,    2),
    CALLDEF(merPredDlinPred,    2),
    CALLDEF(merPredDinstallPars,2),
    CALLDEF(merPredDsolve,      1),
    CALLDEF(merPredDsolveU,     1),
    CALLDEF(merPredDsqrL,       2),
    CALLDEF(merPredDu,          2),
    CALLDEF(merPredDupdateDecomp,2),
    CALLDEF(merPredDupdateL,    1),
    CALLDEF(merPredDupdateLamtUt,1),
    CALLDEF(merPredDupdateRes,  2),
    CALLDEF(merPredDupdateXwts, 2),

    CALLDEF(NelderMead_Create,  5),
    CALLDEF(NelderMead_newf,    2),
    CALLDEF(NelderMead_setForce_stop, 2),
    CALLDEF(NelderMead_setFtol_abs, 2),
    CALLDEF(NelderMead_setFtol_rel, 2),
    CALLDEF(NelderMead_setIprint, 2),
    CALLDEF(NelderMead_setMaxeval, 2),
    CALLDEF(NelderMead_setMinf_max, 2),
    CALLDEF(NelderMead_value,   1),
    CALLDEF(NelderMead_xeval,   1),
    CALLDEF(NelderMead_xpos,    1),

    CALLDEF(nlmerLaplace,       9),

    CALLDEF(nls_Create,        11), // generate external pointer

    CALLDEF(nls_Laplace,        4), // methods
    CALLDEF(nls_updateMu,       2),

    CALLDEF(showlocation,       1),
    {NULL, NULL, 0}
};

/** Initializer for lme4, called upon loading the package.
 *
 *  Register routines that can be called directly from R.
 *  Initialize CHOLMOD and require the LL' form of the factorization.
 *  Install the symbols to be used by functions in the package.
 */
extern "C"
void R_init_lme4(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, (Rboolean)FALSE);
    R_forceSymbols(dll, (Rboolean)TRUE);
}
