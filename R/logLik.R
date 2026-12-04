### logLik.R --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: mar  5 2021 (17:26) 
## Version: 
## Last-Updated: dec  4 2026 (18:13) 
##           By: Brice Ozenne
##     Update #: 584
##----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
##----------------------------------------------------------------------
## 
### Code:

## * logLik.lmm (documentation)
##' @title Log-Likelihood From a Linear Mixed Model
##' @description Extract or compute the log-likelihood of a linear mixed model.
##' 
##' @param object a \code{lmm} object.
##' @param newdata [data.frame] dataset relative to which the log-likelihood should be computed. Only relevant if differs from the dataset used to fit the model.
##' @param indiv [logical] Should the contribution of each cluster to the log-likelihood be output? Otherwise output the sum of all clusters of the derivatives. 
##' @param p [numeric vector] value of the model coefficients at which to evaluate the log-likelihood. Only relevant if differs from the fitted values.
##' @param ... Not used. For compatibility with the generic method.
##'
##' @details \bold{indiv}: only relevant when using maximum likelihood. Must be \code{FALSE} when using restricted maximum likelihood.
##' 
##' @return A numeric value (total logLikelihood) or a vector of numeric values, one for each cluster (cluster specific logLikelihood).
##' 
##' @keywords methods

## * logLik.lmm (code)
##' @export
logLik.lmm <- function(object, newdata = NULL, p = NULL, indiv = FALSE, ...){


    ## ** normalize user input

    ## *** dots
    dots <- list(...)
    if("options" %in% names(dots) && !is.null(dots$options)){
        options <- dots$options
    }
    if(length(dots)>0){
        stop("Unknown argument(s) \'",paste(names(dots),collapse="\' \'"),"\'. \n")
    }
    dots$options <- NULL

    ## ** extract or recompute log-likelihood
    if(is.null(newdata) && is.null(p) && indiv == FALSE){

        design <- object$design ## useful in case of NA
        out <- object$logLik

    }else{

        ## normalize newdata argument
        browser()
        table.variables <- model.tables(object, effects = "variables")
        if(!is.null(newdata)){
            design <- stats::model.matrix(object, newdata = newdata, effects = "all", simplify = FALSE)
        }else{
            design <- object$design
            Y <- object$data[setdiff(1:NROW(object$data),object$index.na),table.variables["outcome","var"]]
        }

        ## normalize p argument
        if(!is.null(p)){
            object.transform <- transform(object)
            table.param <- stats::model.tables(object, effects = "param")
            if(any(lengths(table.param$variable)==0)){
                table.param$variable[lengths(table.param$variable)==0] <- NA
            }
            paramTrans.sigma <- stats::setNames(sapply(table.param$variable,"[","sigma"), table.param$name)
            paramTrans.k.x <- stats::setNames(sapply(table.param$variable,"[","k.x"), table.param$name)
            paramTrans.k.y <- stats::setNames(sapply(table.param$variable,"[","k.y"), table.param$name)

            theta <- .reparametrize(p,
                                    type = table.param$type,
                                    level = stats::setNames(sapply(table.param$level,"[[",1),table.param$name),
                                    ## NOTE: for interaction mean parameter level may be a vector (not relevant for reparametrize)
                                    sigma = paramTrans.sigma,
                                    k.x = paramTrans.k.x,
                                    k.y = paramTrans.k.y,
                                    Jacobian = FALSE, dJacobian = FALSE, inverse = FALSE,
                                    transform.sigma = object.transform$sigma, transform.k = object.transform$k, transform.rho = object.transform$rho,
                                    transform.names = TRUE)$p
        }else{
            theta <- transform(object, type = "value(originalName)")
        }

        ## evaluate log-lik
        browser()
        out <- .moments.lmm(value = theta, Y = , design = design, Omega = ,
                            precompute.XX, precompute.XY, pair.vcov,
                            method.fit = object$args$method.fit, type.information = object$args$type.information,
                            transform.sigma = object.transform$sigma, transform.k = object.transform$k, transform.rho = object.transform$rho,
                            updateGLS = FALSE, logLik = TRUE, score = FALSE, information = FALSE, vcov = FALSE, df = FALSE,
                            indiv = indiv, robust = FALSE, trace = FALSE, method.numDeriv = NULL, transform.names = FALSE)$logLik

    } 

    ## ** name and restaure NAs
    if(indiv){

        if(!is.numeric(object$cluster$levels)){
            names(out) <- object$cluster$levels[match(1:length(out),object$cluster$index)]
        }
        out <- restaureNA(out, index.na = object$index.na,
                          level = "cluster", cluster = object$cluster)        

    }


    ## ** export
    return(out)
}

## * logLik.mlmm (documentation)
##' @title Log-Likelihood From Multiple Linear Mixed Models
##' @description Extract or compute the log-likelihood from each group-specific Linear Mixed Model.
##' 
##' @param object a \code{mlmm} object.
##' @param newdata [data.frame] dataset relative to which the log-likelihood should be computed. Only relevant if differs from the dataset used to fit the model.
##' @param indiv [logical] Should the contribution of each cluster to the log-likelihood be output? Otherwise output the sum of all clusters of the derivatives. 
##' @param p [list of numeric vector] values for the model parameters at which to evaluate the log-likelihood.
##' Only relevant if differs from the fitted values.
##' @param ... Not used. For compatibility with the generic method.
##'
##' @details \bold{indiv}: only relevant when using maximum likelihood. Must be \code{FALSE} when using restricted maximum likelihood.
##' 
##' @return A numeric vector when \code{indiv=FALSE} (log-likelihood per model)
##' or a matrix of numeric values when when \code{indiv=TRUE} with one line for each cluster and one column for each model.
##' 
##' @keywords methods

## * logLik.mlmm (code)
##' @export
logLik.mlmm <- function(object, newdata = NULL, p = NULL, indiv = FALSE, ...){

    ## ** normalize user input

    ## *** dots
    dots <- list(...)
    if("options" %in% names(dots) && !is.null(dots$options)){
        options <- dots$options
    }
    if(length(dots)>0){
        stop("Unknown argument(s) \'",paste(names(dots),collapse="\' \'"),"\'. \n")
    }
    dots$options <- NULL
    
    ## *** p
    if(!is.null(p)){
        
        if(!is.list(p)){
            stop("Argument \'p\' should either be NULL or a list. \n")
        }
        if(is.null(names(p))){
            stop("Argument \'p\' should either be NULL or a named list. \n")
        }
        if(any(names(p) %in% names(object$model) == FALSE)){
            stop("Incorrect names for argument \'p\': \"",paste(setdiff(names(p),names(object$model)), collapse = "\", \""),"\". \n", 
                 "Should be among \"",paste(names(object$model), collapse = "\", \""),"\". \n")
        }

    }

    ## ** extract log-likelihood
    if(indiv){
        out <- do.call(cbind,lapply(names(object$model), function(iBy){
            stats::logLik(object$model[[iBy]], indiv = TRUE, p = p[[iBy]], newdata = newdata)
        }))
    }else{
        out <- sapply(names(object$model), function(iBy){
            stats::logLik(object$model[[iBy]], indiv = FALSE, p = p[[iBy]], newdata = newdata)
        })
    }

    ## ** export
    return(out)
}

## * .logLik
.logLik <- function(X, residuals, weights, 
                    pattern, index.cluster,
                    indiv, REML, precompute){

    ## ** extract information
    n.cluster <- length(pattern) 
    log2pi <- log(2*pi)
    n.mucoef <- NCOL(X)

    ## ** prepare output
    if(indiv){
        ll <- rep(NA, n.cluster)
    }else{
        ll <- sum(precompute$weights[,"sum_wmlog2pi"])
    }

    ## ** compute log-likelihood
    if(indiv){ ## *** looping over individuals
        
        for (iId in 1:n.cluster){ ## iId <- 1
            iPattern <- pattern[iId,"all"]
            
            iOmegaM1 <- precompute$Omega$OmegaM1[[iPattern]]
            iLogDetOmega <- precompute$Omega$logdetOmega[[iPattern]]
            iWeight <- weights$likelihood[iId]
            iReplicate <- weights$Omega[iId]
            iResidual <- residuals[index.cluster[[iId]], , drop = FALSE]
            
            ll[iId] <- - iWeight * (NCOL(iOmegaM1) * (log2pi - log(iReplicate)) - iLogDetOmega + t(iResidual) %*% iOmegaM1 %*% iResidual) / 2
            
        }

        if(REML){##  https://towardsdatascience.com/maximum-likelihood-ml-vs-reml-78cf79bef2cf
            stop("Cannot compute individual likelihood contribution with REML. \n")
        }
        
    }else{ ## *** looping over covariance patterns
        
        for (iG in 1:NROW(precompute$weights)) { ## iG <- 1
            iPattern <- precompute$weights[iG,"pattern"]

            iOmegaM1 <- precompute$Omega$OmegaM1[[iPattern]]
            iLogDetOmega <- precompute$Omega$logdetOmega[iPattern]
            iWeight <- precompute$weights[iG,"sum_w"]
            iRR <- precompute$RR[[iPattern]]## has already been weigthed

            ll <- ll - iWeight * iLogDetOmega / 2 - sum(iRR * as.vector(iOmegaM1)) / 2
        }

        if(REML){
            ll <- ll  + n.mucoef * log2pi/2 - precompute$REML$logdet_X.OmegaM1.X/2            
        }
    }

    ## ** export
    return(unname(ll))
}


##----------------------------------------------------------------------
### logLik.R ends here
