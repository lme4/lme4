\name{hatvalues.merMod}
\alias{hatvalues.merMod}
\title{Diagonal elements of the hat matrix}
\usage{
  \method{hatvalues}{merMod} (model, fullHatMatrix = FALSE, ...)
}
\arguments{
  \item{model}{An object of class \code{\link{merMod}}.}
  \item{fullHatMatrix}{Return full hat matrix (not just diagonal values)?}
  \item{...}{Not currently used}
}
\value{
  The diagonal elements of the hat matrix, or the full matrix if
  \code{fullHatMatrix = TRUE}.
}
\description{
  Computes the hat matrix for a linear or generalized linear mixed model.
  For a generalized linear mixed model, the calculation uses the final
  working weights and holds the estimated covariance parameters fixed.
}
\examples{
m <- lmer(Reaction ~ Days + (Days | Subject), sleepstudy)
hatvalues(m)
}
