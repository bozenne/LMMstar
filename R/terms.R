### terms.R --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: dec  3 2021 (10:05) 
## Version: 
## Last-Updated: dec  3 2026 (14:50) 
##           By: Brice Ozenne
##     Update #: 10
##----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
##----------------------------------------------------------------------
## 
### Code:

## used by glht
##' @title Model Terms For Linear Mixed Models
##' @description Model terms for linear mixed models. Used by \code{multcomp::glht}.
##' 
##' @param x a \code{lmm} object
##' @param ... not used, for compatibility with the generic method.
##'
##' @return An object of class \code{terms} giving a symbolic representation of the mean structure.
##'
##' @keywords interface
##' 
##' @export
terms.lmm <- function(x, ...){
    formula.mean <- stats::formula(x, effects = "mean")
    return(stats::terms(formula.mean, data = x$data))
}

##----------------------------------------------------------------------
### terms.R ends here
