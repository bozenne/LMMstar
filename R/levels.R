### levels.R --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: okt 18 2021 (10:32) 
## Version: 
## Last-Updated: dec  2 2026 (14:19) 
##           By: Brice Ozenne
##     Update #: 32
##----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
##----------------------------------------------------------------------
## 
### Code:

##' @title Contrasts and Reference Level in a Linear Mixed Model
##' @description Contrasts and reference level used when modeling the mean in a linear mixed modek.
##' 
##' @param x an \code{lmm} object.
##' 
##' @return a list with two elements \itemize{
##' \item all: contrast matrix for each categorical or factor variable
##' \item reference: reference level: one value for each categorical variable
##' }
##'
##' @keywords methods
##' 
##' @export
levels.lmm <- function(x){

    ## ** deal with special case where there is no covariate or there are all numeric
    out <- list(xfactor = x$xfactor$mean, contrast = NULL, reference = NULL)
    if(is.null(out$xfactor)){
        return(out)
    }

    ## ** find names of the variable(s) influencing the mean structure
    x.param <- stats::model.tables(x, effects = "param")
    name.X <- unique(unlist(x.param[x.param$type=="mu","variable"]))
    if(any(x.param$reference)){
        out$reference <- x.param[which(x.param$reference),"level"][[1]]
    }
    ## ** generate the contrast matrix
    out$contrast <- lapply(x$data[name.X], function(iCol){
        if(inherits(iCol,"factor")){stats::contrasts(iCol)}else if(inherits(iCol,"character")){stats::contrasts(as.factor(iCol))}
    })
    return(out)
}

##----------------------------------------------------------------------
### levels.R ends here
