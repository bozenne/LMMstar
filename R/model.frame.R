### model.frame.R --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: Jun  7 2021 (14:57) 
## Version: 
## Last-Updated: dec 16 2026 (15:07) 
##           By: Brice Ozenne
##     Update #: 448
##----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
##----------------------------------------------------------------------
## 
### Code:

## * model.frame.lmm (documentation)
##' @title Extracting the Model Frame from a Linear Mixed Model
##' @description Contruct a data frame containing all the variables involved in a Linear Mixed Model.
##' @param formula a \code{lmm} object.
##' @param newdata [data.frame] dataset relative to which the model frame should be constructed.
##' @param type [character] dataset to be output: \itemize{
##' \item \code{"original"}: original dataset provided by the user
##' \item \code{"processed"}: dataset used to fit the Linear Mixed Model (rows with missing values excluded)
##' \item \code{"extended"}: rows relative to missing repetitions are added to the dataset.
##' \item \code{"unique"}: rows corresponding to unique sets of covariates with respect to the mean structure.
##' \item \code{"unique(id)"}: rows corresponding to the clusters containing the unique sets of covariates with respect to the mean structure.
##' \item \code{"unique(vcov)"}: rows corresponding to the clusters containing the unique sets of covariates with respect to the variance-covariance structure.
##' }.
##' @param add.index [logical] should columns indexing the row number from the original dataset, time variable, cluster variable, strata variable
##' be added to the output?
##' @param ... not used. For compatibility with the generic method.
##'
##' @details Column \code{"XXindexXX"} refers to the row of the original dataset (i.e. passed to argument \code{data} when calling \code{\link{lmm.formula}}).
##' When adding rows relative to missing repetitions, since there is no row in the original dataset, a negative sign is used.
##' 
##' @keywords methods
##' 
##' @examples
##' data("armd.wide", package = "nlmeU")
##' e.lmH <- lmm(visual52 ~ lesion, structure = IND(~treat.f), data = armd.wide)
##' model.frame(e.lmH)
##' model.frame(e.lmH, add.index = TRUE)
##' model.frame(e.lmH, type = "unique")
##'
##' data("gastricbypassL", package = "LMMstar")
##' dfL.NNA <- na.omit(gastricbypassL)
##' e.lmm <- lmm(glucagonAUC ~ time, repetition = ~visit|id, data = dfL.NNA, df = FALSE)
##' model.frame(e.lmm, type = "unique")
##' model.frame(e.lmm, type = c("unique","correlation"))
##' model.frame(e.lmm, type = "add.NA", add.index = TRUE)

## * model.frame.lmm (code)
##' @export
model.frame.lmm <- function(formula, newdata = NULL, type = "processed", add.index = FALSE, ...){


    mycall <- match.call()

    ## ** extract from object
    table.variables <- stats::model.tables(formula, effects = "variables")
    var.outcome <- table.variables["outcome","var"][[1]]
    var.manifest <- stats::variable.names(formula)
    var.latent <- c("XXindexXX","XXclusterXX","XXtimeXX","XXstrataXX","XXcluster.indexXX","XXtime.indexXX","XXstrata.indexXX")
    n.time <- table.variables["time","n"]
    
    index.cluster <- index(formula, variable = "cluster", type = "factor")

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

    ## *** type
    if(length(type)!=1){
        stop("Argument \'type\' should have length 1. \n")
    }
    if(type %in% c("processed","original","unique","unique(id)","unique(vcov)","extended") == FALSE){
        stop("Argument \'type\' should be one of  \"original\", \"processed\", \"extended\", \"unique\", \"unique(id)\", \"unique(vcov)\". \n",
             "Proposed value: \"",type,"\".")
    }
    if(type == "extended"){
        sep <- "._,_."
        if(any(grepl(sep,var.manifest,fixed = TRUE))){
            stop("Some of the variable names contain the character string \"",sep,"\". \n",
                 "Cannot move to the wide format to add missing observations. \n")
        }
    }

    ## *** newdata
    if(!is.null(newdata)){

        if(type %in% c("processed","original","unique","unique(id)","extended")){
            if(any(attr(var.manifest,"mean") %in% names(newdata) == FALSE)){
                stop("Argument \'newdata\' should contain column(s) named \"",paste(setdiff(attr(var.manifest,"mean"), names(newdata)), collapse = "\", \""),"\". \n",
                     "These column(s) identify covariates needed in the mean structure. \n")
            }
        }else if(type == "unique(vcov)"){
            var.vcov <- union(setdiff(var.manifest,c(attr(var.manifest,"outcome"),attr(var.manifest,"mean"))),
                              c(attr(var.manifest,"time"),attr(var.manifest,"cluster")))
            if(any(var.vcov %in% names(newdata) == FALSE)){
                stop("Argument \'newdata\' should contain column(s) named \"",paste(setdiff(var.vcov, names(newdata)), collapse = "\", \""),"\". \n",
                     "These column(s) identify covariates needed in the residual variance-covariance structure. \n")
            }
        }

    }

    ## ** retrieve data.frame and add index
    if(is.null(newdata)){

        if(type %in% c("processed","unique","unique(id)","unique(vcov)")){
            index.na <- stats::na.omit(formula)
            if(length(index.na)>0){
                out <- formula$data[-index.na,,drop=FALSE]
                out$XXcluster.indexXX <- as.numeric(droplevels(out$XXclusterXX))
                out$XXtime.indexXX <- as.numeric(droplevels(out$XXtimeXX))
                out$XXstrata.indexXX <- as.numeric(droplevels(out$XXstrataXX))
            }else{
                out <- formula$data
            }
        }else{ 
            index.na <- NULL
            out <- formula$data
        }

    }else{
        index.na <- NULL

        test.unique <- type %in% c("unique","unique(id)","unique(vcov)")
        test.extended <- type == "extended" && (!table.variables["time","original"] || !table.variables["cluster","original"])
        if(add.index || test.unique || test.extended){
            out <- .lmmNormalizeData(as.data.frame(newdata)[intersect(var.manifest,names(newdata))],
                                     var.outcome = var.outcome, 
                                     var.cluster = attr(var.manifest, "cluster"),
                                     var.time = attr(var.manifest, "time"),
                                     var.strata = attr(var.manifest, "strata"),                         
                                     droplevels = TRUE,
                                     initialize.cluster = NULL,
                                     initialize.time = NULL,
                                     na.rm = (type %in% c("processed","unique","unique(id)","unique(vcov)")),
                                     sep = formula$args$sep[[1]]["lp"])$data
        }else{
            out <- newdata
        }

    }

    ## ** extend dataset
    if(type == "extended"){
        n.obs_cluster <- table(out$XXcluster.indexXX)
        var.cluster <- table.variables["cluster","var"][[1]]
        var.time <- table.variables["time","var"][[1]]

        if(all(n.obs_cluster == table.variables["time","n"])){
            type <- "original"
        }else{
            ## *** classify covariates
            meanvar.type <- stats::variable.names(formula, effects = "mean.type")
            meanvar.baseline <- names(meanvar.type)[meanvar.type=="baseline"]
            meanvar.time <- setdiff(names(meanvar.type)[meanvar.type=="time"], var.time)
            meanvar.timevar <- names(meanvar.type)[meanvar.type=="timevar"]
            
            ## *** move to the wide format
            if(table.variables["time","original"] & table.variables["cluster","original"]){
                level.time <- table.variables["time","levels"][[1]]
                outW <- stats::reshape(out[var.manifest], direction = "wide",
                                       idvar = c(var.cluster, meanvar.baseline, attr(var.manifest, "strata")),
                                       timevar = var.time, times = level.time,
                                       v.names = c(var.outcome, meanvar.time, meanvar.timevar), sep = "._,_.")
            }else if(table.variables["time","original"]){
                level.time <- table.variables["time","levels"][[1]]
                outW <- stats::reshape(out[c(var.manifest,"XXcluster.indexXX")], direction = "wide",
                                       idvar = c("XXcluster.indexXX", meanvar.baseline, attr(var.manifest, "strata")),
                                       timevar = var.time, times = level.time,
                                       v.names = c(var.outcome, meanvar.time, meanvar.timevar), sep = ".XX.")
            }else if(table.variables["cluster","original"]){
                level.time <- 1:table.variables["time","n"]
                outW <- stats::reshape(out[c(var.manifest,"XXtime.indexXX")], direction = "wide",
                                       idvar = c(var.cluster, meanvar.baseline, attr(var.manifest, "strata")),
                                       timevar = "XXtime.indexXX", times = level.time,
                                       v.names = c(var.outcome, meanvar.time, meanvar.timevar), sep = ".XX.")
            }else{
                level.time <- 1:table.variables["time","n"]
                outW <- stats::reshape(out[c(var.manifest,"XXcluster.indexXX","XXtime.indexXX")], direction = "wide",
                                       idvar = c("XXcluster.indexXX", meanvar.baseline, attr(var.manifest, "strata")),
                                       timevar = "XXtime.indexXX", times = level.time,
                                       v.names = c(var.outcome, meanvar.time, menavar.timevar), sep = ".XX.")
            }

            ## *** fill predictable variables
            if(any(is.na(outW)) && length(meanvar.time)>0){

                for(iVar in meanvar.time){ ## iVar <- meanvar.time[1]
                    iTableTime.var <- attr(meanvar.type,"table")[[iVar]]
                    iVarTime <- paste(iVar,level.time,sep=sep)
                    iCoords.na <- which(is.na(outW[iVarTime]),arr.ind=TRUE)
                    if(NROW(iCoords.na)>0){
                        for(iTime in unique(iCoords.na[,"col"])){
                            outW[iCoords.na[iCoords.na[,"col"]==iTime,"row"],iVarTime[iTime]] <- iTableTime.var[iTime]
                        }
                    }
                }

            }    
            
            ## *** move back to the long format
            varying <- list(paste(var.outcome, level.time, sep = sep))
            v.names <- var.outcome
            if(length(meanvar.time)>0){
                varying <- c(varying,
                             sapply(meanvar.time, paste, level.time, sep = sep, simplify = FALSE))
                v.names <- c(v.names,meanvar.time)
            }
            if(length(meanvar.timevar)>0){
                varying <- c(varying,
                             sapply(meanvar.timevar, paste, level.time, sep = sep, simplify = FALSE))
                v.names <- c(v.names,meanvar.timevar)
            }
            out <- stats::reshape(outW, direction = "long",
                                  idvar = c(var.cluster, attr(var.manifest, "strata")), timevar = var.time,
                                  varying = varying,
                                  v.names = v.names)
            rownames(out) <- NULL
        }
    }

    ## ** condense dataset to unique combinations
    if(type %in% c("unique","unique(id)","unique(vcov)")){

        ## *** keep unique mean and/or covariance pattern
        if(type %in% c("unique","unique(id)")){

            ## start with cluster with the largest number of observations
            n.obs_cluster <- table(out$XXcluster.indexXX)
            out$XXcluster.indexXX <- factor(out$XXcluster.indexXX, levels = order(as.vector(n.obs_cluster), decreasing = TRUE))
            out.order <- out[order(out$XXcluster.indexXX,out$XXtime.indexXX),,drop=FALSE]
            
            index.row <- which(!duplicated(out.order[,names(out.order) %in% attr(var.manifest,"mean"),drop=FALSE]))
            if(type == "unique(id)"){
                index.row <- which(out.order$XXcluster.indexXX %in% out.order[index.row,"XXcluster.indexXX"])
            }
            out <- out.order[index.row,,drop=FALSE]
            index.row.original <- out.order[index.row,"XXindexXX"] ## restaure original order (before reordering and removing NAs)

        }else if(type == "unique(vcov)"){

            if(is.null(newdata)){
                table.pattern <- .sigmaHierarchy(formula, sort.ntime = TRUE)

                ## condense covariates into a single index
                if(NCOL(table.pattern)==4){
                    tableIndex.pattern <- cbind(index = 1, table.pattern[1:4])
                }else{
                    if(NCOL(table.pattern)==5){
                        tableIndex.pattern <- cbind(index = match(table.pattern[[5]], unique(table.pattern[[5]])), table.pattern[1:4])
                    }else{
                        newcol <- interaction(lapply(table.pattern[-(1:4)], function(iVec){
                            if(is.factor(iVec)){
                                return(as.numeric(iVec))
                            }else if(is.character(iVec)){
                                return(as.numeric(as.factor(iVec)))
                            }else {
                                return(iVec)
                            }
                        }),sep=":")
                        tableIndex.pattern <- cbind(index = match(newcol, unique(newcol)), table.pattern[1:4])
                    }
                }

                ## only keep covariance patterns with the largest number of repetition wihtin cluster for a given level of between cluster variable.
                tableIndex.Upattern <- tableIndex.pattern[!duplicated(tableIndex.pattern$index),,drop=FALSE]

                ## unique patterns with all timepoints: extract the first subject for each pattern match the dataset
                index.cluster <- which(!duplicated(formula$design$index.clusterPattern$vcov) & formula$design$index.clusterPattern$vcov %in% tableIndex.Upattern[tableIndex.Upattern$n.time==n.time,"name"])
                index.row <- which(out$XXcluster.indexXX %in% index.cluster)

                ## some patterns are incomplete, e.g. cross-over design A-B, A-C, B-C we need to reconstruct A-C
                if(any(tableIndex.Upattern$n.time<n.time)){ 
                    var.cluster <- attr(table.variables["cluster","var"][[1]],"original")
                    indexRbuild.Upattern <- tableIndex.Upattern[tableIndex.Upattern$n.time<n.time,"index"]
                    for(iIndex in indexRbuild.Upattern){ ## iIndex <- indexRbuild.Upattern[1]
                        iName <- tableIndex.pattern[tableIndex.pattern$index == iIndex,"name"]
                        iIndex.cluster <- which(formula$design$index.clusterPattern$vcov %in% iName)

                        ## create dataset combining existing subjects
                        iOut <- out[which(out$XXcluster.indexXX %in% iIndex.cluster),,drop=FALSE]
                        iOut.order <- iOut[order(iOut$XXtime.indexXX),]
                        iUout <- iOut.order[which(!duplicated(iOut.order[c("XXtime.indexXX",names(table.pattern)[-(1:4)])])),,drop=FALSE]
                        iUout[c(var.cluster,"XXclusterXX")] <- lapply(unique(iUout[c(var.cluster,"XXclusterXX")]), paste, collapse = ":")                        
                        iUout$XXcluster.indexXX <- as.numeric(factor(iUout$XXclusterXX, levels = c(unique(out$XXclusterXX),unique(iUout$XXclusterXX))))
                        iUout$XXindexXX <- NROW(out)+(1:NROW(iUout))

                        ## add extra dataset
                        out <- rbind(out,iUout)
                        index.cluster <- c(index.cluster, iUout$XXcluster.indexXX[1])
                        index.row <- c(index.row, iUout$XXindexXX)
                    }
                }
            }else{
                newdesign <- model.matrix(formula, newdata = out, effects = c("variance","correlation"), add.Y = FALSE, simplify = FALSE)
                index.cluster <- which(!duplicated(newdesign$index.clusterPattern$vcov))
            }
            index.row <- which(out$XXcluster.indexXX %in% index.cluster)
            
            if(is.null(newdata)){
                out <- out[index.row,,drop=FALSE]
            }else{
                out <- out[index.row,intersect(names(newdata),names(out)),drop=FALSE]            
            }
            index.row.original <- out[index.row,"XXindexXX"] ## restaure original order (before removing NAs)
        }

        
    }else{
        index.row <- NULL
    }

    ## ** export
    if(add.index==FALSE){
        out <- out[setdiff(names(out),var.latent)]
    }
    if(length(index.na)>0){
        attr(out,"index.na") <- index.na
    }
    if(length(index.row)>0){
        attr(out,"index.row") <- index.row.original
    }
    return(out)

}

## * model.frame.lmmCC
##' @export
model.frame.lmmCC <- model.frame.lmm

##----------------------------------------------------------------------
### model.frame.R ends here
