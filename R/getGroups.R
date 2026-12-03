### getGroups.R --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: apr 14 2026 (15:55) 
## Version: 
## Last-Updated: dec  1 2026 (10:48) 
##           By: Brice Ozenne
##     Update #: 99
##----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
##----------------------------------------------------------------------
## 
### Code:

## * getGroups.structure (documentation)
##' @title Extract Information About a Pattern
##' @description Extract information (cluster, strata, data, design matrix, linear predictor) about covariance, variance, or correlation pattern.
##' 
##' @param object [structure] ID, IND, CS, UN, DUN, ...
##' @param form [character] should information be extracted w.r.t a variance-covariance pattern (\code{"covariance"}),
##' a variance pattern (\code{"variance"}), or a correlation pattern (\code{"correlation"}).
##' @param level [character] name of pattern (covariance, variance, or correlation).
##' When specifying a variance (resp. correlation) pattern, argument form should then be (\code{"variance"}) (resp. \code{"correlation"}).
##' @param data [character] information to extract: \itemize{
##' \item \code{"index.cluster"}: position of the observations with the pattern in the original dataset
##' \item \code{"cluster"}: index of the clusters with the pattern
##' \item \code{"data"}: dataset relative to the pattern (number of rows: number of repetitions for a specific cluster with the pattern)
##' \item \code{"lp"}: linear predictor relative to the pattern (length: number of repetitions for a specific cluster with the pattern)
##' \item \code{"strata"}: index of the strata for the pattern
##' \item \code{"X"}: design matrix relative to the pattern (number of rows: number of repetitions for a specific cluster with the pattern)
##' \item \code{"Xpattern"}: array with the name of the variance-covariance parameters to be multiplied to obtain the residual variance-covariance matrix.
##' }
##' @param sep Not used, only for compatibilty with the generic method.
##' 

## * getGroups.structure (code)
##' @export
getGroups.structure <- function(object, form, level, data, sep){

    pattern2param <- object$structure$pattern2param
    
    ## ** check input
    
    ## *** form
    form <- match.arg(form, c("covariance","variance","correlation"))
    form.norm <- switch(form,
                        "covariance" = "name",
                        "variance" = "var",
                        "correlation" = "cor")

    
    ## *** data
    data <- match.arg(data, c("index.cluster","cluster","data","lp","pattern","strata","X","Xpattern","param"))
    if(form=="covariance" && data == "data"){
        stop("Argument \'form\' can only be \"variance\" or \"correlation\" when argument \'data\' equals \"data\". \n")
    }
    
    ## *** level
    if(missing(level)){
        if(data != "pattern"){
            stop("Missing value for argument \'level\'. \n")
        }
    }else if(data == "pattern"){
        warning("Value for argument \'level\' ignored when argument \'data\' equals \"pattern\". \n")
    }else{
        if(length(level)>1){
            stop("Argument \'level\' should have length 1. \n")
        }
        if(is.character(level)){
            if(level %in% stats::na.omit(c(pattern2param$name,pattern2param$var,pattern2param$cor)) == FALSE){
                stop("Incorrect value for argument \'level\'. \n",
                     "Valid values (covariance pattern): \"",paste(pattern2param$name, collapse="\", \""),"\". \n",
                     "Valid values (variance pattern): \"",paste(pattern2param$var, collapse="\", \""),"\". \n",
                     "Valid values (correlation pattern): \"",paste(stats::na.omit(pattern2param$cor), collapse="\", \""),"\". \n")
            }
            if(level %in% pattern2param$name){
                if(form == "covariance"){
                    level.var <- pattern2param[pattern2param$name == level,"var"]
                    level.cor <- pattern2param[pattern2param$name == level,"cor"]
                }else{
                    level.form <- pattern2param[pattern2param$name == level, form.norm]
                }            
            }else{
                if(level %in% pattern2param$var){
                    if(form != "variance"){
                        stop("Argument \'form\' must be \"variance\" when argument \'level\' refers to a variance pattern. \n")
                    }
                }else if(level %in% pattern2param$cor){
                    if(form != "correlation"){
                        stop("Argument \'form\' must be \"correlation\" when argument \'level\' refers to a correlation pattern. \n")
                    }
                }
                level.form <- level
                level <- pattern2param[pattern2param[[form.norm]] == level, "name"]
            }
        }else{
            stop("Argument \'level\' should be a character. \n")
        }
    }
    
    ## ** extract information
    if(data == "pattern"){
        out <- pattern2param[[form.norm]]
    }else if(data == "strata"){
        out <- pattern2param[pattern2param$name == level,"index.strata"]
    }else if(data == "index.cluster"){ ## in the original dataset
        out <- which(object$index.clusterPattern$vcov[object$index.cluster] == level) ## observations matching the covariance pattern
    }else if(data == "cluster"){ ## in the reordered dataset
        out <- which(object$index.clusterPattern$vcov == level) ## clusters matching the covariance pattern
    }else if(data=="Xpattern"){
        if(form=="covariance"){
            out <- array(c(object$variance$Xpattern[[level.var]],
                           object$correlation$Xpattern[[level.cor]]),
                         dim = c(dim(object$variance$Xpattern[[level.var]])[1:2], dim(object$variance$Xpattern[[level.var]])[3] + dim(object$correlation$Xpattern[[level.var]])[3]),
                         dimnames = list(NULL,NULL,c(dimnames(object$variance$Xpattern[[level.var]])[[3]], dimnames(object$correlation$Xpattern[[level.var]])[[3]])))
        }else{ ## variance or correlation
            out <- object[[form]]$Xpattern[[level.form]]
        }
    }else if(data=="lp"){
        if(form=="covariance"){
            out <- cbind(var = object$variance$pattern2lp[[level.var]],
                         cor = object$correlation$pattern2lp[[level.cor]])
        }else{
            out <- object[[form]]$pattern2lp[[level.form]]
        }
    }else if(data=="X"){
        if(form=="covariance"){
            out <- cbind(object$variance$lp2X[object$variance$pattern2lp[[level.var]],,drop=FALSE],
                         object$correlation$lp2X[object$correlation$pattern2lp[[level.cor]],,drop=FALSE])
        }else{
            out <- object[[form]]$lp2X[object[[form]]$pattern2lp[[level.form]],,drop=FALSE]
        }
    }else if(data=="data"){
        ## cannot be covariance: would trigger an error earlier
        out <- object[[form]]$lp2data[object[[form]]$pattern2lp[[level.form]],,drop=FALSE]
    }else if(data=="param"){
        if(form=="covariance"){
            out <- unique(c(as.vector(object$variance$Xpattern[[level.var]]),
                            as.vector(object$correlation$Xpattern[[level.cor]])))
        }else{
            out <- unique(as.vector(object[[form]]$Xpattern[[level.form]]))
        }
    }

    ## ** export
    return(out)
}

##----------------------------------------------------------------------
### getGroups.R ends here
