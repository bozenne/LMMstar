### structure-skeletonSigma.R --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: maj 11 2023 (11:02) 
## Version: 
## Last-Updated: dec  4 2026 (17:48) 
##           By: Brice Ozenne
##     Update #: 121
##----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
##----------------------------------------------------------------------
## 
### Code:

## * .skeletonSigma
##' @title Parametrization of Baseline Variance Structure
##' @description Parametrization of the variance structure for the reference level.
##' @noRd
##'
##' @param structure [structure]
##' @param U.strata [character vector] strata levels
##' @param sep [character] character used to name the variance parameters, used in between \code{"sigma"} and the strata level.
##' Only relevant when more than a single strata.
##'
##' @keywords internal

`.skeletonSigma` <-
    function(structure, U.strata, sep) UseMethod(".skeletonSigma")

## * .skeletonSigma.ID
.skeletonSigma.ID <- function(structure, U.strata, sep = c(".",":")){

    ## ** extract information
    strata.var <- structure$name$strata
    X.var <- structure$variance$X
    lp2X.var <- structure$variance$lp2X
    if(NCOL(X.var)==0){
        n.strata <- 0
    }else{
        n.strata <- length(U.strata)
    }

    ## ** identify and name parameters
    if(n.strata==0){
        if(!is.null(structure$param)){
            warning("Erase existing parameter structure")
        }
        structure$param <- NULL
        return(structure)
    }else if(n.strata==1){
        param.sigma <- "sigma"
        level.sigma <- ""
        index.sigma <- which(attr(X.var,"assign")==0)
        if(!identical(colnames(X.var)[index.sigma],"(Intercept)")){
            stop("Could not find the intercept in the design matrix for the variance.\n")
        }
        colnames(X.var)[index.sigma] <- param.sigma
        colnames(lp2X.var)[index.sigma] <- param.sigma
        strata.sigma <- 1
    }else if(n.strata>1){
        param.sigma <- paste0("sigma",sep[2],U.strata)
        level.sigma <- paste0(sep[2],U.strata)
        index.sigma <- which(attr(X.var,"assign")==1)
        if(!identical(colnames(X.var)[index.sigma],paste0(strata.var,U.strata))){
            stop("Could not find the strata-specific intercepts in the design matrix for the variance.\n")
        }
        colnames(X.var)[index.sigma] <- param.sigma
        colnames(lp2X.var)[index.sigma] <- param.sigma
        strata.sigma <- 1:n.strata
        attr(X.var,"order")[index.sigma] <- 0
        
    }
    n.sigma <- length(param.sigma)

    ## ** find code associated to each parameter
    ## subset rows corresponding only to the 'baseline' variance
    if(NCOL(X.var)==length(param.sigma)){
        X.Usigma <- lp2X.var
    }else{
        X.Usigma <- lp2X.var[rowSums(abs(lp2X.var[,-index.sigma,drop=FALSE]))==0,,drop=FALSE]
    }

    ## generate code
    code.sigma <- stats::setNames(rownames(X.Usigma), apply(X.Usigma, 1, function(iRow){names(which(iRow==1))}))

    ## ** update
    structure$variance$lp2X <- lp2X.var
    structure$variance$X <- X.var
    df.sigma <- data.frame(name = param.sigma,
                           type = rep("sigma",length=n.sigma),
                           term = level.sigma,
                           order = strata.sigma,
                           constraint = NA_real_,
                           reference = NA,
                           stringsAsFactors = FALSE)
    df.sigma$variable <- replicate(c(sigma = NA, k.x = NA, k.y = NA), n = n.sigma, simplify = FALSE)
    df.sigma$level <- as.list(as.character(code.sigma[param.sigma]))
    if(!is.null(structure$param)){
        warning("Erase existing parameter structure")
    }
    structure$param <- df.sigma

    ## ** export
    return(structure)

}

## * skeletonSigma.IND
.skeletonSigma.IND <- .skeletonSigma.ID

## * skeletonSigma.CS
.skeletonSigma.CS <- .skeletonSigma.ID

## * skeletonSigma.RE
.skeletonSigma.RE <- .skeletonSigma.ID

## * skeletonSigma.TOEPLITZ
.skeletonSigma.TOEPLITZ <- .skeletonSigma.ID

## * skeletonSigma.UN
.skeletonSigma.UN <- .skeletonSigma.ID

## * skeletonSigma.DUN
.skeletonSigma.DUN <- .skeletonSigma.ID

## * skeletonSigma.EXP
.skeletonSigma.EXP <- .skeletonSigma.ID

## * skeletonSigma.AR1
.skeletonSigma.AR1 <- .skeletonSigma.ID

##----------------------------------------------------------------------
### structure-skeletonSigma.R ends here
