### sigma.R --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: mar  5 2021 (12:57) 
## Version: 
## Last-Updated: dec 10 2026 (17:01) 
##           By: Brice Ozenne
##     Update #: 866
##----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
##----------------------------------------------------------------------
## 
### Code:

## * sigma.lmm (documentation)
##' @title Extract The Residuals Variance-Covariance Matrix From a Linear Mixed Model
##' @description Extract the unique set of residuals variance-covariance matrices or the one relative to specific clusters.
##' 
##' @param object a \code{lmm} object.
##' @param newdata [character, data.frame, NULL] identifier of the cluster(s) for which to extract the residual variance-covariance matrix.
##' For clusters from the dataset used to fit the model, a character vector refering to which cluster(s) to consider or the character string \code{"all"} to consider all clusters.
##' For new clusters, a dataset containing the information (cluster, time, strata, ...) to be used to generate the residual variance-covariance matrices.
##' When \code{NULL}, will output complete data covariance patterns.
##' @param p [numeric vector] value of the model coefficients at which to evaluate the residual variance-covariance matrix. Only relevant if differs from the fitted values.
##' @param chol [logical] Output the cholesky factorization of the variance-covariance matrix.
##' @param inverse [logical] Output the matrix inverse of the variance-covariance matrix.
##' @param simplify [integer: 0,1,2] Format of the output \itemize{
##' \item 0 or FALSE: list with one matrix per cluster and attributes var, cor, pattern.
##' \item 1 or TRUE: list with one matrix per cluster (no attributes)
##' \item 2: matrix with same number of rows and columns as the number of observations.
##' }
##' @param ... Not used. For compatibility with the generic method.
##'
##'
##' @return A list where each element contains a residual variance-covariance matrix,
##' unless the argument \code{simplify} is set to 2 where it outputs the overall residual variance-covariance matrix. 
##'
##' @keywords methods
##' 
##' @examples
##' ## simulate data in the long format
##' set.seed(10)
##' dL <- sampleRem(100, n.times = 3, format = "long")
##' dL$id.fac <- paste0("id",dL$id)
##' 
##' ## fit Linear Mixed Model
##' eUN.lmm <- lmm(Y ~ X1 + X2 + X5, repetition = ~visit|id.fac,
##'                structure = "UN", data = dL, df = FALSE)
##'
##' ## extract residuals variance covariance matrix
##' sigma(eUN.lmm) ## unique patterns
##' sigma(eUN.lmm, cluster = c("id1","id5")) ## existing clusters
##' sigma(eUN.lmm, cluster = dL[1:7,,drop=FALSE]) ## new clusters

## * sigma.lmm
##' @export
sigma.lmm <- function(object, newdata = NULL, p = NULL, chol = FALSE, inverse = FALSE, simplify = TRUE, ...){

    ## ** normalize user imput
    ## *** dots
    dots <- list(...)
    if("options" %in% names(dots) && !is.null(dots$options)){
        options <- dots$options
    }else{
        options <- LMMstar.options()
    }
    dots$options <- NULL
    if(length(dots)>0){
        stop("Unknown argument(s) \'",paste(names(dots),collapse="\' \'"),"\'. \n")
    }
    
    ## *** newdata
    table.variables <- stats::model.tables(object, effects = "variables")

    if(identical(unname(newdata),"all")){
        out.cluster <- table.variables["cluster","levels"][[1]]
        newdata <- NULL
    }else if(!is.null(newdata) && is.vector(newdata)){

        if(any(newdata %in% table.variables["cluster","levels"][[1]] == FALSE)){ 
            stop("When a vector, elements in argument \'newdata\' match the cluster. \n",
                 "Invalid levels:  ",paste(setdiff(newdata, table.variables["cluster","levels"][[1]]), collapse = ", "),".\n",
                 "Valid levels:  ",paste(table.variables["cluster","levels"][[1]], collapse = ", "),".\n",
                 sep = "")
        }
        if(any(duplicated(newdata))){
            stop("Argument \'newdata\' should not contain any duplicated values. \n",
                 "Duplicated value(s): ",paste(unique(newdata[duplicated(newdata)]), collapse = ", "),"\n")
        }
        out.cluster <- newdata
        newdata <- NULL
    }else if(!is.null(newdata) && is.data.frame(newdata)){
        out.cluster <- NULL
        design <- stats::model.matrix(object, newdata = newdata, effect = c("variance","correlation"), simplify = FALSE, options = options)
    }else{
        out.cluster <- NULL
    }

    ## *** p
    if(!is.null(p)){
        object.transform <- transform(object)
        init <- .init_transform(p = p, transform.sigma = NULL, transform.k = NULL, transform.rho = NULL, 
                                x.transform.sigma = object.transform$sigma, x.transform.k = object.transform$k, x.transform.rho = object.transform$rho,
                                table.param = object$design$param)
        theta <- init$p
    }else{
        theta <- object$param
    }

    ## *** simplify
    if(!is.numeric(simplify) && !is.logical(simplify)){
        stop("Argument \'simplify\' must be numeric or logical. \n")
    }
    if(length(simplify)!=1){
        stop("Argument \'simplify\' must have length 1. \n")
    }
    if(simplify %in% c(0,1,2) == FALSE){
        stop("Argument \'simplify\' must be FALSE/0, TRUE/1, or 2. \n")
    }
browser()
    ## ** unique variance-covariance matrix
    if(is.null(newdata) && is.null(p)){
        ## *** same covariance patterns as fitted, same parameters as fitted
        Omega <- object$Omega
    }else if(is.null(newdata)){
        ## *** same covariance patterns as fitted, but update according to new parameters
        Omega <- .calc_Omega(object = object.structure,
                             param = theta,
                             simplify = TRUE)
    }else{
        ## *** identify covariance patterns
        Omega <- .calc_Omega(object = newdesign$vcov,
                             param = theta,
                             simplify = TRUE)
        ## identify timepoints
        Unewpattern <- newdesign$vcov$Upattern
        newdesign.index.time <- newdesign$index.time
        newpattern.index.cluster1 <- sapply(attr(newdesign$vcov$pattern,"list")[names(Omega)],"[",1)
        newpattern.Utime <- stats::setNames(lapply(newdesign.index.time[newpattern.index.cluster1], function(iIndex){U.time[iIndex]}),
                                            Unewpattern$name)
        Omega.time <- newpattern.Utime[names(Omega)]
        ## identify index
        pattern.cluster <- newdesign$vcov$pattern
        index.cluster <- newdesign$index.cluster[cluster.num]
        index.time <- newdesign$index.time[cluster.num]

    }

    ## ** special case: existing patterns based on the fitted parameters
    if(is.null(p) && is.null(newdata)){
        
        index.clusterPattern <- unlist(lapply(index(object, variable = "pattern", type = "index", format = "cluster")[out.cluster],"[",1))
        Omega <- object$Omega[index.clusterPattern]
        
        if(chol){
            Omega <- lapply(Omega, chol)
        }
        if(inverse){
            Omega <- lapply(Omega, solve)
        }

        if(simplify == 2){ ## make a single residual variance covariance matrix
            pos.newcluster <- index(object, variable = "cluster", type = "index", format = "cluster")[out.cluster]
            index.time.newcluster <- index(object, variable = "time", type = "index", format = "cluster")[out.cluster]
            time.newcluster <- index(object, variable = "time", type = "character", format = "cluster")[out.cluster]
            Upos <- sort(unlist(pos.newcluster))
            out <- matrix(0, nrow = length(Upos), ncol = length(Upos),
                          dimnames = list(1:length(Upos),1:length(Upos)))
            for(iC in 1:length(pos.newcluster)){ ## iC <- 1
                iPos <- match(pos.newcluster[[iC]],Upos)
                iOrder <- order(index.time.newcluster[[iC]])
                out[iPos[iOrder],iPos[iOrder]] <- Omega[[iC]]
                colnames(out)[iPos] <- paste0(out.cluster[iC],"_",time.newcluster[[iC]])
                rownames(out)[iPos] <- paste0(out.cluster[iC],"_",time.newcluster[[iC]])
            }
            return(out)
        }else{
            for(iC in 1:length(Omega)){
                if(simplify){
                    attr(Omega[[iC]],"sd") <- NULL
                    attr(Omega[[iC]],"cor") <- NULL
                }else{
                    attr(Omega[[iC]],"pattern") <- names(Omega)[iC]
                }
            }
            names(Omega) <- out.cluster
            return(Omega)
        }

    }

    ## ** extract from object
    browser()    
    ## ***  param
    table.param <- stats::model.tables(object, effects = "param")
    param.type <- stats::setNames(table.param$type,table.param$name)
    
    ## *** variables
    
    ## outcome
    outcome.var <- table.variables["outcome","var"][[1]]

    ## cluster
    if(table.variables["cluster","original"]){
        cluster.var <- attr(table.variables["cluster","var"][[1]],"original")
    }else{
        cluster.var <- table.variables["cluster","var"][[1]]
    }

    ## time
    if(table.variables["time","original"]){
        time.var <- attr(table.variables["time","var"][[1]],"original")
    }else{
        time.var <- table.variables["time","var"][[1]]
    }
    U.time <- table.variables["time","levels"][[1]]
    n.time <- table.variables["time","n"]

    ## strata
    strata.var <- table.variables["strata","var"]
    n.strata <- table.variables["strata","n"]
    U.strata <- table.variables["strata","levels"][[1]]

    ## *** design residual variance-covariance structure
    object.design <- object$design
    
    Upattern <- object.design$structure$pattern2param
    object.Omega <- object$Omega
    
    index.cluster <- index(object, variable = "cluster", type = "index")
    index.time <- index(object, variable = "time", type = "index")
    browser()
    ## find cluster index associated to each pattern
    pattern.index.cluster1 <- sapply(attr(object.structure$pattern,"list")[Upattern$name],"[",1)
    ## find time associated to each pattern
    pattern.Utime <- stats::setNames(lapply(object.index.time[pattern.index.cluster1], function(iIndex){U.time[iIndex]}),
                                     Upattern$name)


    ## ** rebuild residual variance-covariance matrix
    if(is.null(cluster)){ ## representative covariance patterns

        vec.ntime <- tapply(Upattern$n.time,Upattern$index.strata, max)
        if(all(vec.ntime == n.time)){
            ## Retrieve covariance from existing pattern

            if(!is.null(p)){
                Omega <- .calc_Omega(object = object.structure,
                                     param = theta,
                                     simplify = TRUE)
            }else{
                Omega <- object.Omega
                for(iO in 1:length(Omega)){
                    attr(Omega[[iO]], "sd") <- NULL
                    attr(Omega[[iO]], "cor") <- NULL
                }
            }
            Omega.time <- pattern.Utime[names(Omega)]

        }else{            
            ## find group pattern (ignoring the time variable)
            Upattern$group <- .nameUpatterns(object$design$vcov, xfactor = object$xfactor, ignore.time = TRUE, sep = options$sep[c("Gpattern.var","Gpattern.level")])
            Ugroup <- unique(Upattern$group)
            vcov.var <- unique(stats::na.omit(c(attr(object$design$vcov$name$time,"original"),
                                                object$design$vcov$name$strata,
                                                object$design$vcov$name$var[[1]],
                                                object$design$vcov$name$cor[[1]])))
            
            
            ## Create artifical clusters containing all timepoints
            ## --> agregating patterns
            ## --> typically usefull in presence of missing values, e.g. only observe time A-B or time A-C but not A-B-C together
            df.fulltime <- do.call(rbind,lapply(Ugroup, function(iGroup){ ## iGroup <- Ugroup[1]
                iPattern <- Upattern[Upattern$group==iGroup,c("name","n.time")]
                iCluster <- unlist(attr(object$design$vcov$pattern,"list")[iPattern$name])
                iDF <- object$data[,c("XXcluster.indexXX","XXtime.indexXX",vcov.var),drop=FALSE]
                iUDF <- iDF[!duplicated(iDF[c("XXtime.indexXX",vcov.var)]),,drop=FALSE]
                if(any(duplicated(iUDF$rep))){ ## no obvious way to aggregate, e.g., when different sets of covariate are possible for the covariance pattern
                    ## e.g. CS(~day) some individual got Baseline + Day1 and other Baseline + Day2
                    iUDF <- iUDF[!duplicated(iUDF$rep),]
                }
                iUDF[[cluster.var]] <- iGroup
                iOut <- iUDF[c(cluster.var,vcov.var)]
                return(iOut)
            }))
            ## update structure
            object$design <- stats::model.matrix(object, newdata = df.fulltime, effects = "variance", simplify = FALSE, options = options)
            ## evaluate residual varince covariance matrix
            Omega <- .calc_Omega(object = object$design$vcov,
                                 param = theta,
                                 simplify = TRUE)
            ## identify timepoints
            Omega.time <- lapply(object$design$index.time, function(iIndex){U.time[iIndex]})
        }

        ## add groups
        if("k" %in% param.type){
            ## are the pattern with k multiplier [cluster 1] \sigma, \sigma k [cluster 2] \sigma, \sigma k   [cluster 3] \sigma [cluster 4] \sigma k
            ## ------> cluster 1 sigma1, sigma2, cluster 2 sigma1, sigma2, ...
            ## or hidden stratification          [cluster 1] \sigma, \sigma   [cluster 2] \sigma k, \sigma k [cluster 3] \sigma [cluster 4] \sigma k                
            ## ------> cluster 1 sigma1, sigma1, cluster 2 sigma2, sigma2, ...
            ## i.e. one should not ignore cluster/pattern 2 in the later case even if it contains fewer parameters
            param.k <- names(which(param.type=="k"))
            indexPattern.k <- sapply(Upattern$param, function(iParam){sum(iParam %in% param.k)}) 
            pattern.k <- which(indexPattern.k>0) ## index of the patterns where k is involved
            indexPattern.noSigmaAlone <- pattern.k[sapply(object.structure$var$Xpattern[Upattern$var[pattern.k]], function(iX){all(rowSums(iX)>1)})]
            
            if(length(indexPattern.noSigmaAlone)>0){
                object.structure$Upattern$param[indexPattern.noSigmaAlone] <- lapply(Upattern$param[indexPattern.noSigmaAlone], setdiff, names(which(param.type=="sigma")))
            }
        }
        Upattern$group <- .nameUpatterns(object.structure, xfactor = object$xfactor, ignore.time = FALSE,
                                         sep = options$sep[c("Gpattern.var","Gpattern.level")])

    }else if(test.clusterDF){ ## for new clusters/times

        Omega <- .calc_Omega(object = newdesign$vcov,
                             param = theta,
                             simplify = TRUE)
        ## identify timepoints
        Unewpattern <- newdesign$vcov$Upattern
        newdesign.index.time <- newdesign$index.time
        newpattern.index.cluster1 <- sapply(attr(newdesign$vcov$pattern,"list")[names(Omega)],"[",1)
        newpattern.Utime <- stats::setNames(lapply(newdesign.index.time[newpattern.index.cluster1], function(iIndex){U.time[iIndex]}),
                                            Unewpattern$name)
        Omega.time <- newpattern.Utime[names(Omega)]
        ## identify index
        pattern.cluster <- newdesign$vcov$pattern
        index.cluster <- newdesign$index.cluster[cluster.num]
        index.time <- newdesign$index.time[cluster.num]

    }else{ ## for existing clusters and time

        if(!is.null(p)){
            Omega <- .calc_Omega(object = object.structure,
                                 param = theta,
                                 simplify = TRUE)
        }else{
            Omega <- object.Omega
            for(iO in 1:length(Omega)){
                attr(Omega[[iO]], "sd") <- NULL
                attr(Omega[[iO]], "cor") <- NULL
            }
        }
        Omega.time <- pattern.Utime[names(Omega)]
        pattern.cluster <- object.structure$pattern[cluster.num]
        
    }

    ## ** add time names    
    if(!is.null(Omega.time)){
        for(iP in 1:length(Omega)){ ## iP <- 1
            dimnames(Omega[[iP]]) <- list(Omega.time[[iP]], Omega.time[[iP]])
        }
    }

    ## ** inverse
    if(chol){
        Omega <- lapply(Omega, chol)
    }
    if(inverse){
        Omega <- lapply(Omega, solve)
    }

    ## ** subset residual variance-covariance matrix
    if(is.null(cluster)){ 

        if(all(vec.ntime == n.time)){
            ## find unique covariance patterns
            vec.Upattern <- unlist(by(Upattern,Upattern$group,function(iDf){
                iDf$name[which.max(iDf$n.time)]
            }, simplify = FALSE))
            
            ## subset
            out <- Omega[vec.Upattern]
            if(!is.null(names(vec.Upattern))){
                names(out) <- names(vec.Upattern)
            }

            ## keep track of which pattern has been exported
            if(!simplify){
                attr(out,"pattern") <- vec.Upattern
            }

        }else{
            out <- Omega
        }
        
    }else{ ## cluster specific covariance patterns

        out <- stats::setNames(Omega[pattern.cluster],cluster)
        if(!simplify){
            attr(out, "pattern") <- stats::setNames(pattern.cluster, cluster.level)
        }

    }

    ## ** export
    if(!simplify){
        attr(out,"design") <- newdesign
    }else if(length(out)==1){
        out <- out[[1]]
    }else if(!is.null(cluster)){
        out <- as.matrix(Matrix::bdiag(out))
        if(test.clusterDF){
            out.order <- order(unlist(index.cluster[cluster.num]))
        }else{
            out.order <- order(unlist(object.index.cluster[cluster.num]))
        }
        out <- out[out.order,out.order,drop=FALSE]            
    }
    return(out)
}

## * sigma.clmm
##' @export
sigma.clmm <- function(object, ...){

    object$Omega <- .calc_Omega(object$design$vcov, param = object$param, simplify = TRUE)
    out <- sigma.lmm(object, ...)
    return(out)

}



##----------------------------------------------------------------------
### sigma.R ends here
