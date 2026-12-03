### precompute.R --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: sep 22 2021 (13:47) 
## Version: 
## Last-Updated: dec  1 2026 (11:11) 
##           By: Brice Ozenne
##     Update #: 650
##----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
##----------------------------------------------------------------------
## 
### Code:

## * .precomputeXX
##' @description Precompute square of the design matrix
##' @noRd
.precomputeXX <- function(X, pattern, pattern.ntime, pattern.cluster, index.cluster){

    p <- NCOL(X)
    n.pattern <- length(pattern)
    out <- list(pattern = stats::setNames(lapply(pattern, function(iPattern){matrix(0, nrow = pattern.ntime[iPattern]*pattern.ntime[iPattern], ncol = p*(p+1)/2)}), pattern),
                key = matrix(as.numeric(NA),nrow=p,ncol=p,dimnames=list(colnames(X),colnames(X))))

    ## ** prepare key
    out$key[lower.tri(out$key,diag = TRUE)] <- 1:sum(lower.tri(out$key,diag = TRUE))
    out$key[upper.tri(out$key)] <- t(out$key)[upper.tri(out$key)]

    ## ** fill matrix
    for(iP in 1:n.pattern){ ## iPattern <- pattern[1]
        iPattern <- pattern[iP]
        iN.time <- pattern.ntime[iPattern]
        iIndex.cluster <- index.cluster[pattern.cluster[[iPattern]]]

        if(iN.time == 1){
            iX.summary <- crossprod(X[unlist(iIndex.cluster),,drop=FALSE])
            out$pattern[[iPattern]][1,] <- iX.summary[lower.tri(iX.summary, diag = TRUE)]

        }else{
            iX <- array(unlist(lapply(iIndex.cluster, function(iIndex){X[iIndex,,drop=FALSE]})),
                        dim = c(iN.time,NCOL(X),length(iIndex.cluster)),
                        dimnames = list(NULL,colnames(X),NULL))

            for(iCol1 in 1:p){ ## iCol1 <- 1
                for(iCol2 in 1:iCol1){ ## iCol2 <- 2
                    out$pattern[[iPattern]][,out$key[iCol1,iCol2]] <- tcrossprod(iX[,iCol1,],iX[,iCol2,])
                }
            }
        }
        ## Possible alternative: 
        ## iX <- do.call(rbind,lapply(index.cluster[pattern.cluster[[iP]]], function(iIndex){as.vector(X[iIndex,,drop=FALSE])}))
        ## iX.summary <- crossprod(iX)
        ## Issue how to properly store the elements (too many of them T^2 p^2 instead of T^2 p(p+1)/2)
    }
    return(out)
}

## * .precomputeXR
##' @description Precompute design matrix times residuals
##' @noRd
.precomputeXR <- function(X, residuals, pattern, pattern.ntime, pattern.cluster, index.cluster){

    p <- NCOL(X)
    name.mucoef <- colnames(X)
    n.pattern <- length(pattern)

    out <- stats::setNames(lapply(1:n.pattern, function(iP){
        matrix(0, nrow = pattern.ntime[iP]^2, ncol = p, dimnames = list(NULL,name.mucoef))
    }), pattern)

    for(iP in 1:n.pattern){ ## iPattern <- pattern[1]
        iPattern <- pattern[iP]
        iN.time <- pattern.ntime[iPattern]
        iIndex.cluster <- index.cluster[pattern.cluster[[iPattern]]]

        if(iN.time == 1){
            out[[iPattern]][] <- crossprod(X[unlist(iIndex.cluster),,drop=FALSE], residuals[unlist(iIndex.cluster)])[,1]
        }else{
            iResiduals <- do.call(cbind, lapply(iIndex.cluster, function(iIndex){residuals[iIndex,,drop=FALSE]}))
            iX <- array(unlist(lapply(iIndex.cluster, function(iIndex){X[iIndex,,drop=FALSE]})),
                        dim = c(iN.time,NCOL(X),length(iIndex.cluster)),
                        dimnames = list(NULL,colnames(X),NULL))
            for(iCol in 1:p){ ## iCol <- 3
                out[[iPattern]][,iCol] <- as.vector(tcrossprod(iX[,iCol,], iResiduals))
            }    
        }
    }

    return(out)
}

## * .precomputeRR
##' @description Precompute square of the residuals
##' @noRd
.precomputeRR <- function(residuals, pattern.ntime, pattern, pattern.cluster, index.cluster){

    n.pattern <- length(pattern)
    out <- stats::setNames(vector(mode = "list", length = length(pattern)), pattern)

    for(iP in 1:n.pattern){ ## iPattern <- pattern[1]
        iPattern <- pattern[iP]
        iIndex.cluster <- index.cluster[pattern.cluster[[iPattern]]]
        out[[iPattern]] <- as.vector(tcrossprod(do.call(cbind,lapply(iIndex.cluster, function(iIndex){residuals[iIndex,,drop=FALSE]}))))
    }
    
    return(out)
}

## * .precomputeXXY
.precomputeXXY <- function(X, Y, index.cluster, index.clusterPattern, pattern2param, weights, precompute.weights){ ## pre-compute kronecker product XX, XY
    
    out <- list(XX = NULL,
                XY = NULL)
    
    ## ** normal case
    if(NCOL(X)>0){
        
        ## prepare patterns
        if(is.null(weights$multiplier)){ ## usual covariance pattern
            pattern.ntime <- stats::setNames(pattern2param$n.time, pattern2param$name)            
        }else{ ## combinations of covariance pattern and replicates pattern
            pattern.ntime <- stats::setNames(pattern2param$n.time, pattern2param$name)[precompute.weights$vcov]
            names(pattern.ntime) <- precompute.weights$pattern
            
        }
        pattern.cluster <- tapply(1:NROW(index.clusterPattern),factor(index.clusterPattern$all, levels = precompute.weights$pattern), FUN = identity)
        names(pattern.cluster) <- precompute.weights$pattern

        ## ** re-weight
        if(is.null(weights$XYR)){
            wX <- X
            wY <- cbind(Y)
        }else{
            wX <- sweep(X, FUN = "*", MARGIN = 1, STATS = sqrt(weights$XYR))
            wY <- cbind(Y*sqrt(weights$XYR))
        }
        out$XX <-  .precomputeXX(X = wX, pattern = precompute.weights$pattern, 
                                 pattern.ntime = pattern.ntime, pattern.cluster = pattern.cluster, index.cluster = index.cluster)
        ## XY: for the numerator of the GLS estimator
        out$XY <-  .precomputeXR(X = wX, residuals = wY, precompute.weights$pattern, 
                                            pattern.ntime = pattern.ntime, pattern.cluster = pattern.cluster, index.cluster = index.cluster)

    }

    ## ** export
    return(out)
}
## * .precomputeOmega
##' @description Precompute product between the residual variance-covariance matrix and its derivative
##' @noRd
.precomputeOmega <- function(object, Omega, precompute, multiplier, 
                             param, pair.vcov, triplet.vcov,
                             transform.sigma, transform.k, transform.rho,
                             effects, REML, type.information, logLik, score, information, vcov, df){

    ## ** extract information
    U.pattern <- object$structure$pattern2param
    name.pattern <- precompute$weights$pattern
    n.pattern <- length(name.pattern)
    
    time.pattern <- stats::setNames(U.pattern$n.time, U.pattern$name)[precompute$weights$vcov]
    param.pattern <- stats::setNames(U.pattern$param, U.pattern$name)[precompute$weights$vcov]
    nparam.pattern <- sapply(param.pattern,length)

    ## ** special case 1: no parameter to take derivative 
    if(all(nparam.pattern==0) || (("variance" %in% effects == FALSE) && ("correlation" %in% effects == FALSE))){
        score <- FALSE
        information <- FALSE
        vcov <- FALSE
        df <- FALSE
    }else if(df && identical(attr(df,"method"),"numeric")){
        df <- FALSE
    }

    ## ** prepare output
    out <- list(OmegaM1 = lapply(name.pattern, function(iP){matrix(NA, nrow = time.pattern[[iP]], ncol = time.pattern[[iP]])}))
    names(out$OmegaM1) <- name.pattern
    if(logLik){
        out$logdetOmega <- stats::setNames(rep(NA, times = n.pattern), name.pattern)
    }
    
    if(score || information || vcov || df){
        out$dOmegaM1 <- lapply(name.pattern, function(iP){matrix(NA, nrow = time.pattern[[iP]]^2, ncol = nparam.pattern[iP], dimnames = list(NULL, param.pattern[[iP]]))})
        names(out$dOmegaM1) <- name.pattern
        if(score){
            out$dTrace <- lapply(name.pattern, function(iP){stats::setNames(rep(NA, times = nparam.pattern[iP]), param.pattern[[iP]])})
            names(out$dTrace) <- name.pattern
        }
    }

    if((information || vcov || df)){
        npair.vcov <- colSums(pair.vcov[,precompute$weights$vcov,drop=FALSE])
        namepair.vcov <- stats::setNames(lapply(precompute$weights$vcov, function(iPattern){pair.vcov[pair.vcov[[iPattern]],"name"]}),name.pattern)

        if(type.information=="observed" || REML){
            out$d2OmegaM1 <- lapply(name.pattern, function(iP){matrix(NA, nrow = time.pattern[[iP]]^2, ncol = npair.vcov[iP], dimnames = list(NULL, namepair.vcov[[iP]]))})
            names(out$d2OmegaM1) <- name.pattern
        }
        if(information || vcov){
            out$d2Trace <- lapply(name.pattern, function(iP){stats::setNames(rep(NA, times = npair.vcov[iP]), namepair.vcov[[iP]])})
            names(out$d2Trace) <- name.pattern
        }
    }

    if(df){
        ntriplet.vcov <- colSums(triplet.vcov[,precompute$weights$vcov,drop=FALSE])
        nametriplet.vcov <- stats::setNames(lapply(precompute$weights$vcov, function(iPattern){triplet.vcov[triplet.vcov[[iPattern]],"name"]}),name.pattern)

        if(type.information=="observed" || REML){
            out$d3OmegaM1 <- lapply(name.pattern, function(iP){matrix(NA, nrow = time.pattern[[iP]]^2, ncol = ntriplet.vcov[iP], dimnames = list(NULL,nametriplet.vcov[[iP]]))})
            names(out$d3OmegaM1) <- name.pattern
        }
        out$d3Trace <- lapply(name.pattern, function(iP){stats::setNames(rep(NA, times = ntriplet.vcov[iP]), nametriplet.vcov[[iP]])})
        names(out$d3Trace) <- name.pattern        
    }

    ## ** pre-compute
    ## make sure to go through vcov pattern in order to only update derivatives when needeed
    grid.pattern <- precompute$weights[order(factor(precompute$weights$vcov, unique(precompute$weights$vcov))),,drop=FALSE]
    grid.pattern$update.derivative <- !duplicated(grid.pattern$vcov)
    
    for(iP in 1:NROW(grid.pattern)){ ## iP <- 1

        iPattern <- grid.pattern$pattern[iP]
        iPattern.vcov <- precompute$weights[iP,"vcov"]
        iPattern.rep <- precompute$weights[iP,"replicate.num"]

        ## *** matrix inverse
        if(!is.null(multiplier)){
            iOmega <- Omega[[iPattern.vcov]] * multiplier[[iPattern.vcov]][,,iRep]
        }else{
            iOmega <- Omega[[iPattern.vcov]]
        }

        ## choleski decomposition
        iOmega.chol <- try(chol(iOmega),silent=TRUE)
        if(inherits(iOmega.chol,"try-error")){
            iDet <- det(iOmega)
            if(!is.na(iDet) && iDet>0){ ## handle negative determinant
                out$logdetOmega[iPattern] <- log(iDet)
            }else{
                out$logdetOmega[iPattern] <- NA
            }
            iOmegaM1 <- try(solve(iOmega,silent=TRUE)) ## matrix may be negative definite, i.e., invertible but with negative eigenvalues
            if(inherits(iOmegaM1,"try-error")){
                attr(out,"error") <- c(paste0("Residuals variance-covariance matrix for pattern ",iPattern," is not positive definite. Original error message:\n"),
                                       iOmegaM1)
                next
            }else{
                out$OmegaM1[[iPattern]] <- iOmegaM1
            }                        
        }else{
            iOmegaM1 <- chol2inv(iOmega.chol)
            out$OmegaM1[[iPattern]] <- iOmegaM1
            if(all(diag(iOmega.chol)>0)){
                out$logdetOmega[iPattern] <- 2*sum(log(diag(iOmega.chol)))
            }else{
                out$logdetOmega[iPattern] <- NA
            }
            
        }

        ## *** first derivative
        if(nparam.pattern[iPattern]>0 && (score || information || vcov || df)){
            if(grid.pattern$update.derivative[iP]){
                dOmega.tempo <- .calc_dOmega(object = object, param = param, Omega = Omega, 
                                             transform.sigma = transform.sigma,
                                             transform.k = transform.k,
                                             transform.rho = transform.rho,
                                             Upattern = U.pattern[U.pattern$name==iPattern.vcov,,drop=FALSE])[[iPattern.vcov]]
            }
            if(!is.null(multiplier)){            
                idOmega <- lapply(dOmega.tempo, FUN = "*", multiplier[[iPattern.vcov]][,,iRep])
            }else{
                idOmega <- dOmega.tempo
            }
            iLS_dOmega.OmegaM1 <- lapply(idOmega, function(iO){iO %*% iOmegaM1})
            iLS_OmegaM1.dOmega.OmegaM1 <- lapply(iLS_dOmega.OmegaM1, function(iO){iOmegaM1 %*% iO})

            for(iParam in param.pattern[[iPattern]]){ ## iParam <- param.pattern[[iPattern]][1]
                if(score){
                    out$dTrace[[iPattern]][iParam] <- tr(iLS_dOmega.OmegaM1[[iParam]])
                }
                out$dOmegaM1[[iPattern]][,iParam] <- as.vector(iLS_OmegaM1.dOmega.OmegaM1[[iParam]])
            }
        }

        ## *** second derivative
        if(nparam.pattern[iPattern]>0 && (information || vcov || df)){
            if(grid.pattern$update.derivative[iP]){
                d2Omega.tempo <- .calc_d2Omega(object = object, param = param, Omega = Omega, 
                                               pair = pair.vcov,
                                               transform.sigma = transform.sigma,
                                               transform.k = transform.k,
                                               transform.rho = transform.rho,
                                               Upattern = U.pattern[U.pattern$name==iPattern.vcov,,drop=FALSE])[[iPattern.vcov]]
            }

            if(!is.null(multiplier)){            
                id2Omega <- lapply(d2Omega.tempo, FUN = "*", multiplier[[iPattern.vcov]][,,iRep])
            }else{
                id2Omega <- d2Omega.tempo
            }
            iPair.vcov <- pair.vcov[pair.vcov[,iPattern.vcov],c("param1","param2")]

            for(iPair in 1:npair.vcov[iPattern.vcov]){ ## iPair <- 1
                iParam2.1 <- iPair.vcov[iPair,"param1"]
                iParam2.2 <- iPair.vcov[iPair,"param2"]

                if(type.information=="observed" || REML){
                    idOmega.OmegaM1.dOmega <- iLS_dOmega.OmegaM1[[iParam2.2]] %*% idOmega[[iParam2.1]]                    
                    out$d2OmegaM1[[iPattern]][,iPair] <- as.double(iOmegaM1 %*% (id2Omega[[iPair]] - idOmega.OmegaM1.dOmega - t(idOmega.OmegaM1.dOmega)) %*% iOmegaM1)
                }

                if(information || vcov){                    
                    if(type.information == "expected"){
                        out$d2Trace[[iPattern]][iPair] <- -sum(iLS_OmegaM1.dOmega.OmegaM1[[iParam2.2]] * idOmega[[iParam2.1]])
                    }else if(type.information == "observed"){
                        out$d2Trace[[iPattern]][iPair] <- sum(iLS_OmegaM1.dOmega.OmegaM1[[iParam2.2]] * idOmega[[iParam2.1]]) - sum(iOmegaM1 * id2Omega[[iPair]]) 
                    }
                }
            }
        }
        
        ## *** third derivative
        if(nparam.pattern[iPattern]>0 && df && (is.null(attr(df,"method")) || attr(df,"method")=="analytic")){
            iTriplet.vcov <- triplet.vcov[triplet.vcov[,iPattern.vcov],c("name","param1","param2","param3")]

            if(grid.pattern$update.derivative[iP]){
                d3Omega.tempo <- .calc_d3Omega(object = object, param = param, Omega = Omega, 
                                               triplet = triplet.vcov,
                                               transform.sigma = transform.sigma,
                                               transform.k = transform.k,
                                               transform.rho = transform.rho,
                                               Upattern = U.pattern[U.pattern$name==iPattern.vcov,,drop=FALSE])[[iPattern.vcov]]
            }

            if(!is.null(multiplier)){            
                id3Omega <- lapply(d3Omega.tempo, FUN = "*", multiplier[[iPattern.vcov]][,,iRep])
            }else{
                id3Omega <- d3Omega.tempo
            }

            for(iTriplet in 1:ntriplet.vcov[iPattern.vcov]){ ## iP3 <- 1
                iName <- iTriplet.vcov[iTriplet,"name"]
                
                iParam3.1 <- iTriplet.vcov[iTriplet,"param1"]
                iParam3.2 <- iTriplet.vcov[iTriplet,"param2"]
                iParam3.3 <- iTriplet.vcov[iTriplet,"param3"]

                Upsilon <- list(iLS_OmegaM1.dOmega.OmegaM1[[iParam3.1]] %*% (iLS_dOmega.OmegaM1[[iParam3.2]] %*% idOmega[[iParam3.3]] - id2Omega[[paste(iParam3.2,iParam3.3,sep="_")]]),
                                iLS_OmegaM1.dOmega.OmegaM1[[iParam3.1]] %*% (iLS_dOmega.OmegaM1[[iParam3.3]] %*% idOmega[[iParam3.2]] - id2Omega[[paste(iParam3.2,iParam3.3,sep="_")]]),
                                iLS_OmegaM1.dOmega.OmegaM1[[iParam3.2]] %*% (iLS_dOmega.OmegaM1[[iParam3.1]] %*% idOmega[[iParam3.3]] - id2Omega[[paste(iParam3.1,iParam3.3,sep="_")]]),
                                iLS_OmegaM1.dOmega.OmegaM1[[iParam3.2]] %*% (iLS_dOmega.OmegaM1[[iParam3.3]] %*% idOmega[[iParam3.1]] - id2Omega[[paste(iParam3.1,iParam3.3,sep="_")]]),
                                iLS_OmegaM1.dOmega.OmegaM1[[iParam3.3]] %*% (iLS_dOmega.OmegaM1[[iParam3.1]] %*% idOmega[[iParam3.2]] - id2Omega[[paste(iParam3.1,iParam3.2,sep="_")]]),
                                iLS_OmegaM1.dOmega.OmegaM1[[iParam3.3]] %*% (iLS_dOmega.OmegaM1[[iParam3.2]] %*% idOmega[[iParam3.1]] - id2Omega[[paste(iParam3.1,iParam3.2,sep="_")]])
                                )

                if(type.information=="observed" || REML){
                    out$d3OmegaM1[[iPattern]][,iTriplet] <- as.double((iOmegaM1 %*% id3Omega[[iTriplet]] + Reduce("+",Upsilon)) %*% iOmegaM1)
                }
                if(information || vcov){                    
                    if(type.information == "expected"){
                        out$d3Trace[[iPattern]][iTriplet] <- sum(diag(Upsilon[[1]])) + sum(diag(Upsilon[[2]]))
                    }else if(type.information == "observed"){
                        out$d3Trace[[iPattern]][iTriplet] <- sum(c(sum(iLS_OmegaM1.dOmega.OmegaM1[[iParam3.3]] * id2Omega[[paste(iParam3.1,iParam3.2,sep="_")]]),
                                                                   sum(iOmegaM1 * id3Omega[[iTriplet]]),
                                                                   sum(diag(Upsilon[[1]])) + sum(diag(Upsilon[[3]])))
                                                                 ) 
                    }
                }
            }
        }
    }

    ## ** export
    return(out)
}

## * .precomputeREML
##' @description Precompute REML terms.
##' Likelihood and replicate weights are already included in precompute$XX
##' @noRd
.precomputeREML <- function(precompute, effects, param.vcov, pair.vcov, triplet.vcov, 
                            logLik, score, information, vcov, df){

    ## ** normalize input
    if((score || information || vcov || df) && ("variance" %in% effects == FALSE) && ("correlation" %in% effects == FALSE)){
        score <- FALSE
        information <- FALSE
        vcov <- FALSE
        df <- FALSE
    }else if(df){
        if(identical(attr(df,"method"),"numeric")){
            df <- FALSE
        }else{
            score <- TRUE
            information <- TRUE
        }
    }else if(information || vcov){
        score <- TRUE
        information <- TRUE
    }

    ## ** prepare
    pattern <- precompute$weights$pattern
    p <- NCOL(precompute$XX$key)
    param.mean <- colnames(precompute$XX$key)
    XX.key <- as.vector(precompute$XX$key)

    out <- list()
    X.OmegaM1.X_vec <- rep(0, p*(p+1)/2)
    if(score){
        X.dOmegaM1.X <- matrix(0, nrow = p*(p+1)/2, ncol = length(param.vcov), dimnames = list(NULL,param.vcov))
    }
    if(information){
        pair.varcoef <- pair.vcov$name
        X.d2OmegaM1.X <- matrix(0, nrow = p*(p+1)/2, ncol = NROW(pair.vcov), dimnames = list(NULL,pair.vcov$name))
    }
    if(df){
        triplet.varcoef <- triplet.vcov$name
        X.d3OmegaM1.X <- matrix(0, nrow = p*(p+1)/2, ncol = NROW(triplet.vcov), dimnames = list(NULL,triplet.vcov$name))
    }

    ## ** accumulate
    for (iP in 1:length(pattern)) { ## iPattern <- pattern[1]

        iPattern <- pattern[iP]
        iPattern.vcov <- precompute$weights[iP,"vcov"]
        iPattern.rep <- precompute$weights[iP,"replicate.num"]
        iOmegaM1 <- precompute$Omega$OmegaM1[[iPattern]]
        
        ## *** handle special case
        if (all(is.na(iOmegaM1))) { ## could not invert Omega
            next
        }

        ## *** evaluate matrix products
        iXX <- t(precompute$XX$pattern[[iPattern]])
        X.OmegaM1.X_vec <- X.OmegaM1.X_vec + (iXX %*% cbind(as.vector(iOmegaM1)))[,1]

        if(score){
            iParam.vcov <- colnames(precompute$Omega$dOmegaM1[[iPattern]])
            X.dOmegaM1.X[,iParam.vcov] <- X.dOmegaM1.X[,iParam.vcov,drop=FALSE] + iXX %*% precompute$Omega$dOmegaM1[[iPattern]]
        }

        if(information){
            iPair.vcov <- colnames(precompute$Omega$d2OmegaM1[[iPattern]])
            X.d2OmegaM1.X[,iPair.vcov] <- X.d2OmegaM1.X[,iPair.vcov,drop=FALSE] + iXX %*% precompute$Omega$d2OmegaM1[[iPattern]]
        }
        
        if(df){
            iTriplet.vcov <- colnames(precompute$Omega$d3OmegaM1[[iPattern]])
            X.d3OmegaM1.X[,iTriplet.vcov] <- X.d3OmegaM1.X[,iTriplet.vcov,drop=FALSE] + iXX %*% precompute$Omega$d3OmegaM1[[iPattern]]
        }
        
    }

    ## ** global operations and reshape
    X.OmegaM1.X <- matrix(X.OmegaM1.X_vec[XX.key], nrow = p, ncol = p, dimnames = list(param.mean,param.mean))
    X.OmegaM1.X_chol <- try(chol(X.OmegaM1.X),silent=TRUE) ## choleski decomposition
    
    if(logLik){
        if(inherits(X.OmegaM1.X_chol,"try-error")){
            X.OmegaM1.X_det <- det(X.OmegaM1.X)
            if(!is.na(X.OmegaM1.X_det) && X.OmegaM1.X_det>0){
                out$logdet_X.OmegaM1.X <- log(X.OmegaM1.X_det)
            }else{
                out$logdet_X.OmegaM1.X <- NA
            }
        }else if(all(diag(X.OmegaM1.X_chol)>0)){ ## determinant of square root of the matrix, i.e., factor 2 to retrieve the original det
            out$logdet_X.OmegaM1.X <- 2*sum(log(diag(X.OmegaM1.X_chol)))
        }else{
            out$logdet_X.OmegaM1.X <- NA
        }
    }

    if(score){
        if(inherits(X.OmegaM1.X_chol,"try-error")){
            out$X.OmegaM1.X_M1 <- try(solve(X.OmegaM1.X,silent=TRUE)) ## matrix may be negative definite, i.e., invertible but with negative eigenvalues            
        }else{
            out$X.OmegaM1.X_M1 <- chol2inv(X.OmegaM1.X_chol)
        }
        if(inherits(out$X.OmegaM1.X_M1,"try-error")){
            error_message <- out$X.OmegaM1.X_M1
            out$X.OmegaM1.X_M1 <- NA * X.OmegaM1.X
            attr(out$X.OmegaM1.X_M1,"message") <- out$X.OmegaM1.X_M1            
        }else{
            out$X.OmegaM1.X_M1 <- as.vector(out$X.OmegaM1.X_M1)
        }

        out$X.dOmegaM1.X <- X.dOmegaM1.X[XX.key,,drop=FALSE] ## vectorized output
        ## X.dOmegaM1.X[XX.key,1] - as.vector(matrix(X.dOmegaM1.X[XX.key,1], nrow = p, ncol = p, dimnames = list(param.mean,param.mean)))
        ## out$X.dOmegaM1.X <- do.call(cbind,apply(X.dOmegaM1.X, MARGIN = 2, function(iRow){
        ##     matrix(iRow[XX.key],nrow = p, ncol = p, dimnames = list(param.mean,param.mean))
        ## }, simplify = FALSE))
    }

    if(information){        
        out$X.d2OmegaM1.X <- X.d2OmegaM1.X[XX.key,,drop=FALSE]  ## vectorized output
        ## out$X.d2OmegaM1.X <- do.call(cbind,apply(X.d2OmegaM1.X, MARGIN = 2, function(iRow){
        ##     matrix(iRow[XX.key],nrow = p, ncol = p, dimnames = list(param.mean,param.mean))
        ## }, simplify = FALSE))
    }

    if(df){
        out$X.d3OmegaM1.X <- X.d3OmegaM1.X[XX.key,,drop=FALSE]  ## vectorized output
        ## out$X.d3OmegaM1.X <- do.call(cbind,apply(X.d3OmegaM1.X, MARGIN = 2, function(iRow){
        ##     matrix(iRow[XX.key],nrow = p, ncol = p, dimnames = list(param.mean,param.mean))
        ## }, simplify = FALSE))
    }
    
    ## ** export
    return(out)
}

## * .precomputeWeights
##' @description Precompute constant terms in the log-likelihood.
##' @noRd
.precomputeWeights <- function(weights, index.clusterPattern, pattern2param){

    ## ** prepare output
    if("replicate.num" %in% names(pattern)){
        out <- data.frame(pattern = as.character(index.clusterPattern[!duplicated(index.clusterPattern$all),"all"]),
                          vcov = index.clusterPattern[!duplicated(index.clusterPattern$all),"vcov"],
                          replicate.num = index.clusterPattern[!duplicated(index.clusterPattern$all),"replicate.num"],
                          sum_w = NA, sum_wmlog2pi = NA)
        pattern <- factor(index.clusterPattern$all, levels = unique(index.clusterPattern$all[order(index.clusterPattern$vcov,index.clusterPattern$replicate.num)]))
        out <- out[order(factor(out$pattern, levels = levels(pattern))),,drop=FALSE]
    }else{
        out <- data.frame(pattern = pattern2param$name,
                          vcov = pattern2param$name,
                          replicate.num = 1,
                          sum_w = NA, sum_wmlog2pi = NA)        
        pattern <- factor(index.clusterPattern$vcov, levels = pattern2param$name)
    }

    ## ** number of timepoints per pattern
    nTime.cluster1 <- stats::setNames(pattern2param$n.time,pattern2param$name)[index.clusterPattern$vcov]

    ## ** summary terms
    out$sum_w <- tapply(weights$likelihood, INDEX = pattern, FUN = sum)
    out$sum_wmlog2pi <- -0.5*tapply(nTime.cluster1 * weights$likelihood * log(2 * pi/weights$Omega), INDEX = pattern, FUN = sum)

    ## ** export
    return(out)
}

## * .precomputeTupleVcov
.precomputeTupleVcov <- function(pattern2param, Xpattern.var, Xpattern.cor,
                                 activeparam.vcov, activeparam.all,
                                 type){ ## pre-compute kronecker product XX, XY

    type <- match.arg(type, c("pair","triplet"))
    n.tuple <- 2 + (type=="triplet")
    
    ## ** collect for each pattern the vector of parameters for a given cell in the residual variance-covariance matrix
    name.pattern <- pattern2param$name
    ls.Mparam.vcovvcov <- lapply(name.pattern, function(iName){## iName <- name.pattern[1]
        
        iName.var <- pattern2param[name.pattern == iName,"var"]
        iNtime <- pattern2param[name.pattern == iName,"n.time"]

        if(is.null(Xpattern.cor)){
            iM.param <- Xpattern.var[[iName.var]]
        }else{
            iName.cor <- pattern2param[name.pattern == iName,"cor"]
            iM.param <- cbind(apply(Xpattern.var[[iName.var]], MARGIN = 2, FUN = rep, times = iNtime), ## sigma, k1
                              apply(Xpattern.var[[iName.var]], MARGIN = 2, FUN = rep, each = iNtime), ## sigma, k2
                              do.call(cbind, apply(Xpattern.cor[[iName.cor]], MARGIN = 3, FUN = as.vector, simplify = FALSE))
                              )
        }
        
        return(unique(iM.param))
    })
    names(ls.Mparam.vcovvcov) <- name.pattern

    ## ** unique combinations of variance-covariance parameters across patterns
    Mparam.vcovvcov <- unique(do.call(rbind,ls.Mparam.vcovvcov))

    ## ** find all pairs/triplet of observed combinations
    FUN.unorderedPairs <- ifelse(type == "pair", unorderedPairs, unorderedTriplet)

    ls.tuple.vcov <- apply(Mparam.vcovvcov, MARGIN = 1, FUN = function(iParam){ ## iParam <- Mparam.vcovvcov[7,]
        do.call(FUN.unorderedPairs, args = list(intersect(activeparam.all,iParam))) ## intersect will remove duplicates (e.g. sigma, one, sigma --> sigma, one) and keep a constant ordering
    }, simplify = FALSE)
    Utuple.vcov <- unique(t(do.call(cbind,ls.tuple.vcov)))

    out <- data.frame(collapse(Utuple.vcov[,1:n.tuple,drop=FALSE], sep = "_"),
                      Utuple.vcov,
                      matrix(NA, nrow = NROW(Utuple.vcov), ncol = length(name.pattern)))
    names(out) <- c("name",paste0("param",1:n.tuple),name.pattern)

    ## ** find which pairs/triplet appears in which pattern
    for(iPattern in name.pattern){ ## iP <- 1
        ## find all variance-covariance parameters involved in the pattern
        iParam.pattern <- unique(c(as.vector(Xpattern.var[[pattern2param[pattern2param$name == iPattern,"var"]]]),
                                   as.vector(Xpattern.cor[[pattern2param[pattern2param$name == iPattern,"cor"]]])))
        ## put parameter from the pattern first
        iParam.active <- c(iParam.pattern,setdiff(activeparam.all,iParam.pattern))
        ## convert to numeric
        iUtuple.vcov_num <- matrix(as.numeric(factor(Utuple.vcov, levels = iParam.active)), nrow = NROW(Utuple.vcov), ncol = NCOL(Utuple.vcov))
        ## check all parameters belong to pattern
        out[,iPattern] <- rowSums(iUtuple.vcov_num <= length(iParam.pattern))==n.tuple
    }

    ## ** from vector to matrix format
    if(type == "pair"){
        activeindex.all <- stats::setNames(1:length(activeparam.all),activeparam.all)
        out$key1.all <- activeindex.all[out$param1] + length(activeparam.all)*(activeindex.all[out$param2]-1)
        out$key2.all <- ifelse(out$param1!=out$param2,
                               activeindex.all[out$param2] + length(activeparam.all)*(activeindex.all[out$param1]-1),
                               NA_integer_)
        activeindex.vcov <- stats::setNames(1:length(activeparam.vcov),activeparam.vcov)
        out$key1.vcov <- activeindex.vcov[out$param1] + length(activeparam.vcov)*(activeindex.vcov[out$param2]-1)
        out$key2.vcov <- ifelse(out$param1!=out$param2,
                                activeindex.vcov[out$param2] + length(activeparam.vcov)*(activeindex.vcov[out$param1]-1),
                                NA_integer_)
    }

    ## ** export
    return(out)
}




##----------------------------------------------------------------------
### precompute.R ends here
    
