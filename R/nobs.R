### nobs.R --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: mar  5 2021 (21:41) 
## Version: 
## Last-Updated: dec  2 2026 (13:46) 
##           By: Brice Ozenne
##     Update #: 42
##----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
##----------------------------------------------------------------------
## 
### Code:

## * nobs.lmm
##' @title Number of Observations from a Linear Mixed Model
##' @description Extract the number of observations from a Linear Mixed Model.
##'
##' @param object a \code{lmm} object.
##' @param ... Not used. For compatibility with the generic method.
##'
##' @return A vector with 4 elements: \itemize{
##' \item \code{obs}: the number of repetitions with full data
##' \item \code{cluster}: the number of clusters with a least one repetition with full data
##' \item \code{missing.obs}: the number of repetitions with missing data
##' \item \code{missing.cluster}: the number of cluster with only missing data
##' }
##' @keywords methods
##' @export
nobs.lmm <- function(object, ...){
    
    ## ** normalize user imput
    dots <- list(...)
    if("options" %in% names(dots) && !is.null(dots$options)){
        options <- dots$options
    }
    dots$options <- NULL
    if(length(dots)>0){
        stop("Unknown argument(s) \'",paste(names(dots),collapse="\' \'"),"\'. \n")
    }
    table.n <- stats::model.tables(object, effects = "variables")

    ## ** extract
    out <- c(obs = length(object$design$index.cluster), ## number of observations without missing data
             cluster = length(object$design$index.clusterStrata), ## number of cluster with a least one observed data
             missing.obs = 0,
             missing.cluster = 0)
    if(!is.null(object$index.na)){
         out["missing.obs"] <- length(object$index.na)
         out["missing.cluster"] <- length(levels(attr(object$index.na,"cluster"))) - length(object$design$index.clusterStrata)
    }
    return(out)
}

## * nobs.mlmm
##' @title Number of Observations from Multiple Linear Mixed Models
##' @description Extract the number of observations from multiple linear mixed models.
##'
##' @param object a \code{mlmm} object.
##' @param ... Not used. For compatibility with the generic method.
##'
##' @return A matrix with as many rows as models and 4 columns: \itemize{
##' \item \code{obs}: the number of repetitions with full data
##' \item \code{cluster}: the number of clusters with a least one repetition with full data
##' \item \code{missing.obs}: the number of repetitions with missing data
##' \item \code{missing.cluster}: the number of cluster with only missing data
##' }
##' @keywords methods
##' @export
nobs.mlmm <- function(object, ...){

    ## ** normalize user imput
    dots <- list(...)
    if("options" %in% names(dots) && !is.null(dots$options)){
        options <- dots$options
    }
    dots$options <- NULL
    if(length(dots)>0){
        stop("Unknown argument(s) \'",paste(names(dots),collapse="\' \'"),"\'. \n")
    }

    ## ** extract
    out <- do.call(rbind,lapply(object$model, stats::nobs))

    ## ** export
    return(out)
}
##----------------------------------------------------------------------
### nobs.R ends here
