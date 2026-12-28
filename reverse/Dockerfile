## Dockerfile for lme4 reverse dependency checking on HPC via Singularity/SLURM.
##
## Build (run from the reverse/ directory, after placing lme4_*.tar.gz here):
##   docker build -t lme4-revdep:VERSION .
##
## Convert to Singularity/Apptainer on a machine that has Docker:
##   singularity build lme4_revdep_VERSION.sif docker-daemon://lme4-revdep:VERSION
##
## If Docker is not available on the HPC login node, save/transfer instead:
##   docker save -o lme4_revdep.tar lme4-revdep:VERSION
##   # transfer to Compute Canada, then:
##   singularity build lme4_revdep_VERSION.sif docker-archive:lme4_revdep.tar
##
## Then submit the checking job array with slurm_submit.sh.

FROM rocker/r2u:latest

ENV DEBIAN_FRONTEND=noninteractive

## Tools needed by R CMD check --as-cran:
##   qpdf / ghostscript : PDF size/validity checks
##   texlive-*          : LaTeX-based vignettes
##   texinfo            : provides texi2dvi (required by some vignettes)
##   pandoc             : Rmarkdown vignettes
##   libgsl-dev         : GSL headers/gsl-config for reverse dependencies that
##                        compile against GSL at check time (e.g. abn); binary
##                        r2u installs only pull in the runtime library
## r2u's bspm layer handles additional system-library deps for R packages
## automatically when install.packages() is called in setup_revdeps.R.
RUN apt-get update && apt-get install -y --no-install-recommends \
        qpdf \
        libgsl-dev \
        ghostscript \
        pandoc \
        texlive-latex-base \
        texlive-latex-recommended \
        texlive-latex-extra \
        texlive-fonts-recommended \
        texlive-fonts-extra \
        texlive-lang-french \
        lmodern \
        texinfo \
    && rm -rf /var/lib/apt/lists/*

## Working directory for all revdep machinery
RUN mkdir -p /opt/revdep/tarballs

## Scripts
COPY setup_revdeps.R check_one.R slurm_submit.sh slurm_job.sh /opt/revdep/

## The lme4 source tarball to test (build context must contain lme4_*.tar.gz)
COPY lme4_*.tar.gz /opt/revdep/

## WITH_SUGGESTS=true  : include Suggests in recursive dep resolution (~6-7 GB)
## WITH_SUGGESTS=false : Depends/Imports/LinkingTo only          (~2-3 GB)
## WITH_BIOC=false     : skip Bioconductor repos (avoids flaky index fetches)
ARG WITH_SUGGESTS=false
ARG WITH_BIOC=true

## Internet-connected phase (runs at build time, not at check time):
##   - discover all CRAN + Bioconductor reverse dependencies of lme4
##   - download their source tarballs into /opt/revdep/tarballs/
##   - install transitive dependencies (depth controlled by WITH_SUGGESTS)
##   - install both lme4 versions into Library_old/ and Library_new/
## Clean the apt cache in the same layer to avoid keeping 6+ GB of .deb files.
RUN WITH_SUGGESTS=${WITH_SUGGESTS} WITH_BIOC=${WITH_BIOC} Rscript /opt/revdep/setup_revdeps.R && \
    apt-get clean && \
    rm -rf /var/lib/apt/lists/*

## RBioFormats downloads a ~45 MB Java library into
## tools::R_user_dir("RBioFormats", "cache") the first time it is loaded
## (including during its own installation), which can exceed the default
## download timeout. R_USER_CACHE_DIR puts that cache at a fixed path inside
## the image; check_one.R points R_USER_CACHE_DIR at a writable per-job copy
## of /opt/revdep/Rcache, since $HOME is not usable under singularity --no-home.
## scider imports RBioFormats, and OSTA imports scider.
##
## The library's server is sometimes unreachable; a bioformats_package_X.Y.Z.jar
## in the build context is put in the cache instead of being downloaded
## (RBioFormats ignores it if it wants another version).  The jar is optional:
## the COPY needs check_one.R because it fails if nothing at all matches.
COPY check_one.R bioformats_package_*.jar /opt/revdep/
RUN mkdir -p /opt/revdep/Rcache/R/RBioFormats && \
    find /opt/revdep -maxdepth 1 -name 'bioformats_package_*.jar' \
        -exec mv -t /opt/revdep/Rcache/R/RBioFormats {} +
RUN R_DEFAULT_INTERNET_TIMEOUT=1200 R_USER_CACHE_DIR=/opt/revdep/Rcache \
    Rscript -e 'bspm::disable(); install.packages(c("RBioFormats", "scider", "OSTA"), repos = BiocManager::repositories(), dependencies = FALSE); stopifnot(all(c("RBioFormats", "scider", "OSTA") %in% rownames(installed.packages())))'

## Extra R packages needed to build certain vignettes but not declared as
## reverse dependencies (add to this list as needed).
RUN Rscript -e 'install.packages(c("fpc", "lmPerm"))'

CMD ["bash"]
