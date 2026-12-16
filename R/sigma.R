### sigma.R --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: mar  5 2021 (12:57) 
## Version: 
## Last-Updated: dec 16 2026 (15:38) 
##           By: Brice Ozenne
##     Update #: 993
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
##' @param newdata [character, data.frame, NULL] identifier of the cluster(s) relative for which the residual variance-covariance matrix should be extracted
##' or a dataset containing the information (cluster, time, strata, ...) to be used to generate the residual variance-covariance matrices.
##' @param p [numeric vector] value of the model coefficients at which to evaluate the residual variance-covariance matrix. Only relevant if differs from the fitted values.
##' @param chol [logical] Output the cholesky factorization of the variance-covariance matrix.
##' @param inverse [logical] Output the matrix inverse of the variance-covariance matrix.
##' @param unique [integer 0-2] Covariance patterns to be output: \itemize{
##' \item 0 or FALSE: one per cluster.
##' \item 1 or TRUE: unique set of covariance patterns.
##' \item 2: representative set of covariance patterns. Only covariance patterns with the largest number of timepoints per strata and/or covariate level (varying only across pattern) is output.
##' }
##' @param simplify [logical, extended] Format of the output: \itemize{
##' \item 0 or FALSE: list of covariance matrices with attributes var, cor, pattern.
##' \item 0.5: list of covariance (no attributes)
##' \item 1 or TRUE: covariance matrix (same number of rows and columns as the number of observations).
##' }
##' @param ... Not used. For compatibility with the generic method.
##'
##' @return See \code{simplify} argument.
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
sigma.lmm <- function(object, newdata = NULL, p = NULL, chol = FALSE, inverse = FALSE, unique = FALSE, simplify = FALSE, ...){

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
    table.args <- stats::model.tables(object, effects = "args")

    if(is.null(newdata)){
        out.cluster <- table.variables["cluster","levels"][[1]]
    }else if(is.data.frame(newdata)){
        design <- stats::model.matrix(object, newdata = newdata, effect = c("variance","correlation"), simplify = FALSE, options = options)
        if(table.variables["cluster","original"]){
            if(length(table.variables["cluster","var"][[1]])==1 && is.null(attr(table.variables["cluster","levels"][[1]],"original"))){
                out.cluster <- tapply(newdata[[table.variables["cluster","var"][[1]]]], attr(design$index.cluster,"vectorwise"), "[", 1)
            }else{
                XXclusterXX <- .lmmNormalizeData(as.data.frame(newdata),
                                                 var.outcome = table.variables["outcome","var"][[1]], 
                                                 var.cluster = table.variables["cluster","var"][[1]],
                                                 var.time = NULL,
                                                 var.strata = NULL,                         
                                                 droplevels = FALSE,
                                                 initialize.cluster = NULL,
                                                 initialize.time = NULL,
                                                 na.rm = TRUE,
                                                 sep = table.args$sep["lp"])$data$XXclusterXX
                out.cluster <- tapply(as.character(XXclusterXX), attr(design$index.cluster,"vectorwise"), "[", 1)
            }
        }else{
            out.cluster <- 1:length(design$index.cluster)
        }
        
    }else if(is.vector(newdata)){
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
    }else{
        stop("Unknown format for argument \'newdata\': should be a vector or a data.frame. \n")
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
    if(simplify %in% c(0,0.5,1) == FALSE){
        stop("Argument \'simplify\' must be FALSE/0, 0.5, or TRUE/1. \n")
    }
    
    ## *** unique
    if(!is.numeric(unique) && !is.logical(unique)){
        stop("Argument \'unique\' must be numeric or logical. \n")
    }
    if(length(unique)!=1){
        stop("Argument \'unique\' must have length 1. \n")
    }
    if(unique %in% 0:2 == FALSE){
        stop("Argument \'unique\' must be FALSE/0, TRUE/1, or 2. \n")
    }

    ## ** evaluate unique set of variance-covariance matrices
    if(is.null(newdata)){
        ## *** same covariance patterns as fitted
        newdesign <- object$design
    }else{
        ## *** identify possibly new covariance patterns
        newdesign <- model.matrix(object, newdata = newdata, effects = c("variance","correlation"), simplify = FALSE)
    }

    if(is.null(p) && is.null(newdata)){
        ## *** same parameters as fitted
        Omega <- object$Omega
    }else if(is.null(newdata)){
        ## *** update according to new parameters
        Omega <- .calc_Omega(object = newdesign, param = theta,
                             transform.sigma = "none",
                             transform.k = "none",
                             transform.rho = "none",
                             simplify = FALSE)
    }else{
        ## *** update according to new dataset
        pattern2param <- data.frame(name = tapply(newdesign$index.clusterPattern$vcov, INDEX = newdesign$index.clusterPattern$vcov, FUN = "[", 1),
                                    var = tapply(newdesign$index.clusterPattern$variance, INDEX = newdesign$index.clusterPattern$vcov, FUN = "[", 1),
                                    cor = tapply(newdesign$index.clusterPattern$correlation, INDEX = newdesign$index.clusterPattern$vcov, FUN = "[", 1),
                                    index.strata = NA,
                                    n.time = NA,
                                    param = NA,
                                    index.cluster1 = tapply(1:NROW(newdesign$index.clusterPattern), INDEX = newdesign$index.clusterPattern$vcov, FUN = min))

        pattern2param$index.strata <- newdesign$index.clusterStrata[pattern2param$index.cluster1]
        pattern2param$n.time <- sapply(newdesign$variance$Xpattern[pattern2param$var], NROW)
        ls.varparam <- lapply(newdesign$variance$Xpattern[pattern2param$var], function(x){unique(as.vector(x))})
        ls.corparam <- lapply(newdesign$correlation$Xpattern[pattern2param$cor], function(x){unique(as.vector(x))})
        pattern2param$param <- mapply(x = ls.varparam, y = ls.corparam, FUN = union, SIMPLIFY = FALSE)
        
        Omega <- .calc_Omega(object = newdesign, param = theta, 
                             transform.sigma = "none",
                             transform.k = "none",
                             transform.rho = "none",
                             Upattern = pattern2param, simplify = FALSE)
    }

    ## ** find timepoints
    ## attribute the timepoints of the first cluster
    U.time <- table.variables["time","levels"][[1]]
    if(is.null(newdata)){
        index.cluster1 <- setNames(newdesign$structure$pattern2param$index.cluster1, newdesign$structure$pattern2param$name)
        ls.index.time <- tapply(U.time[newdesign$index.time],newdesign$index.cluster, identity, simplify = FALSE)
    }else{
        index.cluster1 <- setNames(pattern2param$index.cluster1, pattern2param$name)
        ls.index.time <- tapply(U.time[attr(newdesign$index.time,"vectorwise")], attr(newdesign$index.cluster,"vectorwise"), identity, simplify = FALSE)
    }
    Omega.time <- stats::setNames(ls.index.time[index.cluster1], names(index.cluster1))

    for(iPattern in names(Omega)){
        dimnames(Omega[[iPattern]]) <- list(Omega.time[[iPattern]],Omega.time[[iPattern]])
    }

    ## ** expand to clusters
    if(unique == FALSE){
        Omega <- Omega[newdesign$index.clusterPattern$vcov]
    }else if(unique == 1){ ## keep unique covariance pattern
        index.Ucluster <- which(!duplicated(newdesign$index.clusterPattern$vcov))
        names(index.Ucluster) <- newdesign$index.clusterPattern$vcov[index.Ucluster]
        out.cluster <- out.cluster[index.Ucluster[names(Omega)]]
        if(!is.null(newdata)){
            newdesign$index.cluster <- newdesign$index.cluster[index.Ucluster[names(Omega)]]
            newdesign$index.time <- newdesign$index.time[index.Ucluster[names(Omega)]]
        }
    }else if(unique == 2){ ## Hidden: keep unique maximal size covariance pattern per between subject covariate

        ## *** associate a covariate value and number of timepoints to each pattern
        if(is.null(newdata)){
            table.pattern <- .sigmaHierarchy(object, Omega = Omega, sort.ntime = TRUE)
        }else{
            table.pattern <- .sigmaHierarchy(object, Omega = Omega, design = newdesign, sort.ntime = TRUE)
        }

        ## *** subset to unique patterns
        ## for a given covariate level, only keep the pattern with the largest number of timepoints (table.pattern)
        ## remove column 1(name), 3(variance), 4(correlation). Uses index instead of variable names in case a variable is named name
        if(NCOL(table.pattern)==4){
            tableRed.pattern <- table.pattern[1,,drop=FALSE] 
        }else{
            tableRed.pattern <- table.pattern[!duplicated(table.pattern[-(1:4)]),,drop=FALSE] 
        }        
        Omega <- Omega[tableRed.pattern[[1]]]

        ## find the corresponding clusters
        index.Ucluster <- which(!duplicated(newdesign$index.clusterPattern$vcov) & newdesign$index.clusterPattern$vcov %in% tableRed.pattern$name)
        names(index.Ucluster) <- newdesign$index.clusterPattern$vcov[index.Ucluster]
        out.cluster <- out.cluster[index.Ucluster[names(Omega)]]

        ## name them according to their covariate values
        if(NCOL(tableRed.pattern)>4){
            names(out.cluster) <- interaction(table.pattern[-(1:4)], sep = ", ")
        }
    }

    ## ** possible transformation
    if(chol){
        Omega <- lapply(Omega, chol)
    }
    if(inverse){
        Omega <- lapply(Omega, solve)
    }

    ## ** prepare for export
    if(simplify == 1){ ## merge all covariance patterns into a single residual variance covariance matrix
        if(is.null(newdata)){
            pos.newcluster <- index(object, variable = "cluster", type = "index", format = "cluster")[out.cluster]
            index.time.newcluster <- index(object, variable = "time", type = "index", format = "cluster")[out.cluster]
            time.newcluster <- index(object, variable = "time", type = "character", format = "cluster")[out.cluster]
        }else{
            pos.newcluster <- newdesign$index.cluster
            index.time.newcluster <- lapply(newdesign$index.time, as.numeric)
            time.newcluster <- lapply(newdesign$index.time, as.character)
        }
        Upos <- sort(unlist(pos.newcluster))
        out <- matrix(0, nrow = length(Upos), ncol = length(Upos),
                      dimnames = list(1:length(Upos),1:length(Upos)))
        for(iC in 1:length(pos.newcluster)){ ## iC <- 1
            iPos <- match(pos.newcluster[[iC]],Upos)
            iOrder <- order(index.time.newcluster[[iC]])
            out[iPos[iOrder],iPos[iOrder]] <- Omega[[iC]]
            if(is.null(names(out.cluster))){
                colnames(out)[iPos] <- paste0(out.cluster[iC],"_",time.newcluster[[iC]])
                rownames(out)[iPos] <- paste0(out.cluster[iC],"_",time.newcluster[[iC]])
            }else{
                colnames(out)[iPos] <- paste0(names(out.cluster)[iC],"_",time.newcluster[[iC]])
                rownames(out)[iPos] <- paste0(names(out.cluster)[iC],"_",time.newcluster[[iC]])
            }
        }
        return(out)
    }else{ ## return a list of covariance patterns
        for(iC in 1:length(Omega)){
            if(simplify){
                attr(Omega[[iC]],"sd") <- NULL
                attr(Omega[[iC]],"cor") <- NULL
            }else{
                attr(Omega[[iC]],"pattern") <- names(Omega)[iC]
            }
        }
        if(is.null(names(out.cluster))){
            names(Omega) <- out.cluster
        }else{
            names(Omega) <- names(out.cluster)
        }
        return(Omega)
    }
}

## * sigma.clmm
##' @export
sigma.clmm <- function(object, ...){

    object$Omega <- .calc_Omega(object$design$vcov, param = object$param, simplify = TRUE)
    out <- sigma.lmm(object, ...)
    return(out)

}


## * helper
## ** structureHierarchy
##' @description
##' @param object [lmm] 
##' @param Omega [list] covariance matrices
##' @param design [list] mean/variance/correlation design
##' @param sort.ntime [logical] should the pattern but sorted in increasing order w.r.t. number of repetitions within clusters.
##' 
##' @return data.frame with columns: \itemize{
##' \item name: covariance pattern
##' \item n.time: number of repetitions within clusters for the covariance pattern
##' \item variance: variance pattern
##' \item correlation: correlation pattern
##' \item ...: covariate value (for those constant within cluster)
##' }
.sigmaHierarchy <- function(object, Omega = NULL, design = NULL, sort.ntime = TRUE){

    ## *** find covariate(s) constant within cluster but varying across clusters
    if(length(object$design$structure$name$variance[[1]])>0){
        ## check whether the covariate is constant within each variance pattern
        test.cstVar <- do.call(rbind,lapply(object$design$variance$pattern2lp, function(iL){
            sapply(object$design$variance$lp2data[iL,], function(iVec){all(iVec==iVec[1])})
        }))
        structureVar.variable <- names(which(colSums(test.cstVar==FALSE)==0))
    }else{
        structureVar.variable <- NULL
    }
    
    if(length(object$design$structure$name$correlation[[1]])>0){
        ## check whether the covariate is constant within each covariance pattern
        test.cstCor <- do.call(rbind,lapply(object$design$correlation$pattern2lp, function(iL){
            sapply(object$design$correlation$lp2data[iL,], function(iVec){all(iVec==iVec[1])})
        }))
        structureCor.variable <- names(which(colSums(test.cstCor==FALSE)==0))
    }else{
        structureCor.variable <- NULL
    }
    
    ## *** associate a covariate value and number of timepoints to each pattern
    if(is.null(Omega)){
        Omega <- object$Omega
    }
    
    out <- data.frame(name = names(Omega), n.time = sapply(Omega,NROW), variance = NA, correlation = NA)

    if(length(structureVar.variable) + length(structureCor.variable) > 0){

        ## unique set of covariance pattern and their corresponding variance and correlation patterns
        if(is.null(design)){
            design <- object$design
            pattern2param <- design$structure$pattern2param[c("name","var","cor")]
            names(pattern2param) <- c("vcov","variance","correlation")
        }else{
            pattern2param <- unique(design$index.clusterPattern)            
        }

        if(length(structureVar.variable)>0){
            ## find variance pattern corresponding to covariance pattern
            out$variance <- stats::setNames(pattern2param$variance,pattern2param$vcov)[out$name]
            ## extract covariate level
            out <- cbind(out, do.call(rbind,lapply(design$variance$pattern2lp[out$variance], function(iLp){
            unique(design$variance$lp2data[iLp,structureVar.variable,drop=FALSE]) 
            })))
        }
        if(length(structureCor.variable)>0){
            ## find correlation pattern corresponding to covariance pattern
            out$correlation <- stats::setNames(pattern2param$correlation,pattern2param$vcov)[out$name]
            if(length(setdiff(structureCor.variable,structureVar.variable))>0){
                ## extract covariate levels
                out <- cbind(out, do.call(rbind,lapply(design$correlation$pattern2lp[out$correlation], function(iLp){
                    unique(design$correlation$lp2data[iLp,setdiff(structureCor.variable,structureVar.variable),drop=FALSE]) 
                })))
            }
        }
    }

    ## *** export
    if(sort.ntime){
        return(out[order(out$n.time, decreasing = TRUE),])
    }else{
        return(out)
    }

}



##----------------------------------------------------------------------
### sigma.R ends here
