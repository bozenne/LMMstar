### index.R --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: okt 16 2026 (15:26) 
## Version: 
## Last-Updated: dec 10 2026 (14:19) 
##           By: Brice Ozenne
##     Update #: 214
##----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
##----------------------------------------------------------------------
## 
### Code:

##' @description Extract position of the clusters, times, strata
##' For internal use.
##' @param x [lmm]
##' @param variable [character] \code{"pattern"}, \code{"strata"}, \code{"time"}, or \code{"cluster"}.
##' @param format [character] format of the output
##' \code{"observation"}: vector with one value per observation (i.e. per time and cluster)
##' \code{"cluster"}: list with one vector per cluster which has as many values as observation within cluster.
##' \code{"both"}: list with vector as attribute names \code{"vectorwise"}
##' @param type [numeric]: index of the timepoint/strata/cluster (1,2,3)
##' \code{"character"}: character for the timepoint/strata/cluster
##' \code{"factor"}: factor for the timepoint/strata/cluster
##' \code{"original"}: try to match the original variable so can be character or factor or if the original variable was numeric re-create the original numeric values (not necessarily 1,2,3... can be 1,5,7...)
##' \code{"index"}: for cluster return the index of the observation instead of the index of the cluster.
##' @param na.rm [logical] should observations with missing values be removed?
##' 
##' @noRd
##' @keywords internal

## * index.lmm (code)
index.lmm <- function(x, variable, format = "both", type = "original", na.rm = FALSE, ...){

    ## ** normalize user input
    ## *** dots_
    dots <- list(...)
    if(length(dots)>0){
        stop("Unknown argument(s) \'",paste(names(dots),collapse="\' \'"),"\'. \n")
    }

    ## *** variables
    variable <- match.arg(variable, c("pattern","strata","time","cluster"))
    
    ## *** format
    format <- match.arg(format, c("observation","cluster","both"))
    
    ## *** type
    type <- match.arg(type, c("numeric","original","factor","character","index"))
    
    ## *** index.na
    if(length(x$index.na)==0 && (variable != "pattern")){
        na.rm <- TRUE
    }else if(na.rm == TRUE){
        x$index.na <- NULL
    }else{
        n.obsNA <- length(x$design$index.cluster)+length(x$index.na)
        pos.obsNNA <- setdiff(1:length(x$design$index.cluster),x$index.na)
    }
    
    ## ** extract index
    table.variables <- stats::model.tables(x, effects = "variables")
    if(variable == "pattern"){
        x$design$index.clusterPattern$vcov.num <- as.numeric(factor(x$design$index.clusterPattern$vcov, levels = x$design$structure$pattern2param$name))
    }
    if(type == "original" && table.variables[variable,"original"] == FALSE){
        stop("No ",variable," variable defined by the user. \n",
             "Cannot output the original format. Consider setting the argument \'type\' to \"index\". \n")
    }
    
    ## *** long format: as a vector (one value per observation)
    if(format %in% c("observation","both")){
        
        if(type == "index" || variable == "pattern"){
            index.obs <- rep(NA, length(x$design$index.cluster)+length(x$index.na))
            pos.obsNNA <- setdiff(1:length(index.obs),x$index.na)
            
            if(variable == "cluster"){
                index.obs[pos.obsNNA] <- x$design$index.cluster
            }else if(variable == "pattern"){
                index.obs[pos.obsNNA] <- x$design$index.clusterPattern$vcov.num[x$design$index.cluster]
            }else if(variable == "strata"){
                index.obs[pos.obsNNA] <- x$design$index.clusterStrata[x$design$index.cluster]
            }else  if(variable == "time"){
                index.obs[pos.obsNNA] <- x$design$index.time
            }
        }else{
            if(variable == "cluster"){
                index.obs <- x$data$XXcluster.indexXX
            }else if(variable == "strata"){
                index.obs <- x$data$XXstrata.indexXX
            }else  if(variable == "time"){
                index.obs <- x$data$XXtime.indexXX
            }
        }
    }

    ## *** wide format: as a list of vector (one vector per cluster, one element in the vector per repetition)
    if(format %in% c("cluster","both")){
        
        if(variable == "cluster"){
            if(na.rm==TRUE){
                index.cluster <- tapply(1:length(x$design$index.cluster),x$design$index.cluster,identity)
            }else{
                if(type == "index"){
                    x$data$XXindexXX[x$index.na] <- NA
                    x$data$XXindexXX[-x$index.na] <- as.numeric(as.factor(x$data$XXcluster.indexXX[-x$index.na]))
                }
                index.cluster <- tapply(x$data$XXindexXX,x$data$XXcluster.indexXX,identity)
            }
        }else if(variable == "pattern"){

            if(na.rm==TRUE){
                index.cluster <- mapply(iValue = x$design$index.clusterPattern$vcov.num, iRep = table(x$design$index.cluster), function(iValue,iRep){rep(iValue, times = iRep)},  SIMPLIFY = FALSE)
            }else{
                XXpattern.indexXX <- rep(NA, NROW(x$data))
                XXpattern.indexXX[-x$index.na] <- x$design$index.clusterPattern$vcov.num[x$design$index.cluster]
                index.cluster <- tapply(XXpattern.indexXX, x$data$XXcluster.indexXX, identity)
            }
        }else if(variable == "strata"){
            if(na.rm==TRUE){
                index.cluster <- mapply(iValue = x$design$index.clusterStrata, iRep = table(x$design$index.cluster), function(iValue,iRep){rep(iValue, times = iRep)},  SIMPLIFY = FALSE)
            }else{
                if(type == "index"){
                    x$data$XXstrata.indexXX[x$index.na] <- NA
                    x$data$XXstrata.indexXX[-x$index.na] <- as.numeric(as.factor(x$data$XXstrata.indexXX[-x$index.na]))
                }
                index.cluster <- tapply(x$data$XXstrata.indexXX, x$data$XXcluster.indexXX, identity)
            }
        }else  if(variable == "time"){
            if(na.rm==TRUE){
                index.cluster <- tapply(x$design$index.time,x$design$index.cluster,identity)
            }else{
                if(type == "index"){
                    x$data$XXtime.indexXX[x$index.na] <- NA
                    x$data$XXtime.indexXX[-x$index.na] <- as.numeric(as.factor(x$data$XXtime.indexXX[-x$index.na]))
                }
                index.cluster <- tapply(x$data$XXtime.indexXX, x$data$XXcluster.indexXX, identity)
            }
        }
    }  
    

    ## ** extract encoding for the output
    if(variable == "pattern"){
        if(type == "original"){
            type <- "character"
        }
        if(type %in% c("numeric","index")){
            newlevel <- 1:length(x$design$structure$pattern2param$name)
        }else if(type %in% c("character","factor")){
            newlevel <- x$design$structure$pattern2param$name
        }        
    }else{
        if(type == "numeric"){
            newlevel <- 1:table.variables[variable,"n"] 
        }else{
            if(type == "original"){                
                name.variable <- attr(table.variables[variable,"var"][[1]],"original")
                if(all(unlist(lapply(x$data[name.variable], is.factor)))){
                    type <- "factor"
                }else { ## whether the variable is numeric or character
                    type <- "character" 
                }
                newlevel <- table.variables[variable,"levels"][[1]]
                if(!is.null(attr(newlevel, "original"))){
                    if(NCOL(attr(newlevel, "original"))>1){
                        newlevel <- attr(newlevel, "original")
                    }else{
                        newlevel <- attr(newlevel, "original")[,1]
                    }
                }
            }else{
                newlevel <- table.variables[variable,"levels"][[1]]
                attr(newlevel, "original") <- NULL
            }
        }
        if(na.rm){
            if(is.data.frame(newlevel)){
                newlevel <- newlevel[which(!is.na(table.variables[variable,"index"][[1]])),,drop=FALSE]
            }else{
                newlevel <- newlevel[which(!is.na(table.variables[variable,"index"][[1]]))]
            }
        }
    }
    
    ## ** apply encoding to the output
    ## *** long format: as a vector (one value per observation)
    if(format %in% c("observation","both") && type != "index"){
        if(is.data.frame(newlevel)){
            index.obs <- newlevel[index.obs,,drop=FALSE]
        }else if(type == "character"){            
            index.obs <- newlevel[index.obs]
        }else if(type == "factor"){
            index.obs <- factor(index.obs, labels = newlevel)
        }
    }

    ## *** wide format: as a list of vector (one vector per cluster, one element in the vector per repetition)
    if(format %in% c("cluster","both")){
        
        if(variable == "cluster"){
            if(is.data.frame(newlevel)){
                index.cluster <- mapply(iT = lengths(index.cluster), iV = 1:NROW(newlevel), FUN = function(iT,iV){newlevel[rep(iV,times = iT),,drop=FALSE]},SIMPLIFY = FALSE)
            }else if(type %in% c("character","numeric")){
                index.cluster <- mapply(iT = lengths(index.cluster), iV = newlevel, FUN = function(iT,iV){rep(iV,times = iT)},SIMPLIFY = FALSE)
            }else if(type == "factor"){
                index.cluster <- mapply(iT = lengths(index.cluster), iV = newlevel, FUN = function(iT,iV){factor(rep(iV,times = iT), levels = newlevel)},SIMPLIFY = FALSE)
            }
        }else{
            if(is.data.frame(newlevel)){
                index.cluster <- lapply(index.cluster, FUN = function(iVec){newlevel[iVec,,drop=FALSE]})
            }else if(type == "character"){
                index.cluster <- lapply(index.cluster, FUN = function(iVec){newlevel[iVec]})
            }else if(type == "factor"){
                index.cluster <- lapply(index.cluster, FUN = function(iVec){factor(newlevel[iVec], levels = newlevel)})                    
            }
        }
    }

    ## ** export according to format
    if(format == "observation"){
        out <- index.obs
    }else if(format %in% c("cluster","both")){
        out <- index.cluster
        if(table.variables["cluster","original"] && na.rm==TRUE){
            names(out) <- table.variables["cluster","levels"][[1]][!is.na(table.variables["cluster","index"][[1]])]
        }else if(table.variables["cluster","original"]){
            names(out) <- table.variables["cluster","levels"][[1]]
        }
        if(format == "both"){
            attr(out, "vectorwise") <- index.obs
        }
    }
    return(out)
    
}

##----------------------------------------------------------------------
### index.R ends here
