### model.matrix.R --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: mar  5 2021 (21:50) 
## Version: 
## Last-Updated: dec 16 2026 (15:36) 
##           By: Brice Ozenne
##     Update #: 4632
##----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
##----------------------------------------------------------------------
## 
### Code:

## * model.matrix.lmm (documentation)
##' @title Design Matrix for a Linear Mixed Model
##' @description Extract or construct design matrices for a linear mixed model.
##'
##' @param object an \code{lmm} object
##' @param newdata [data.frame] dataset relative to which the design matrix should be constructed.
##' @param effects [character] design matrix relative to the mean model (\code{"mean"}), variance model (\code{"variance"}), correlation model (\code{"correlation"}),
##' or all the previous (\code{"all"}).
##' Can also be \code{"index"} to only output the cluster, time, strata indexes.
##' @param simplify [logical] simplify the data format of the output (matrix instead of a list of matrix) when possible.
##' @param add.Y [logical] should the response variable be added to the design matrix for the mean structure?
##' @param na.rm [logical] Should row containing missing values for covariate be removed in the design matrix for the mean structure?
##' @param ... Not used. For compatibility with the generic method.
##' 
##' @return When \code{simplify} is \code{FALSE}, a list with the followin elements: \itemize{
##' \item \code{mean}: design matrix for the mean model
##' \item \code{Y}: vector of outcome values
##' \item \code{vcov}: list of elements for the variance and correlation models.
##' \item \code{index.cluster}: list containing, for each cluster, the location of the corresponding observations in the processed dataset.
##' \item \code{index.time}: list containing, for each cluster, the repetition index corresponding observations.
##' \item \code{index.clusterStrata}: list containing, for each cluster, the strata index corresponding observations.
##' \item \code{param}: data.frame describing the modle parameters.
##' \item \code{precompute.XX}, \code{precompute.XY}: moments of X and Y 
##' }
##'
##' When \code{simplify} is \code{TRUE}, this list will be simplified into a list with three elements: \itemize{
##' \item \code{mean}: design matrix for the mean model
##' \item \code{variance}: design matrix for the variance model
##' \item \code{correlation}: design matrix for the correlation model
##' }
##' or a single design matrix.
##' 
##' @keywords methods

## * model.matrix.lmm (code)
##' @export
model.matrix.lmm <- function(object, newdata = NULL, effects = "mean", simplify = TRUE, add.Y = FALSE, na.rm = NULL, ...){

    ## ** normalize user input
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

    ## *** effects
    if(!is.character(effects) || !is.vector(effects)){
        stop("Argument \'effects\' must be a character vector. \n")
    }
    valid.effects <- c("index","mean","fixed","variance","correlation","all")
    if(any(effects %in% valid.effects == FALSE)){
        stop("Incorrect value for argument \'effect\': \"",paste(setdiff(effects,valid.effects), collapse ="\", \""),"\". \n",
             "Valid values: \"",paste(valid.effects, collapse ="\", \""),"\". \n")
    }
    if(all("index" %in% effects)){
        if(length(effects)>1){
            stop("Argument \'effects\' must have length 1 when containing the element \"index\". \n")
        }
    }else if(all("all" %in% effects)){
        if(length(effects)>1){
            stop("Argument \'effects\' must have length 1 when containing the element \"all\". \n")
        }else{
            effects <- c("mean","variance","correlation")
        }
    }else{    
        effects[effects== "fixed"] <- "mean"
    }

    ## *** simplify
    if(!is.numeric(simplify) && !is.logical(simplify)){
        stop("Argument \'simplify\' must be numeric or logical. \n")
    }
    if(length(simplify)!=1){
        stop("Argument \'simplify\' must have length 1. \n")
    }
    if(simplify %in% c(0,0.5,1) == FALSE){
        stop("Argument \'simplify\' must be TRUE/1, 0.5, or FALSE/0. \n")
    }

    ## *** add.Y
    table.variables <- stats::model.tables(object, effects = "variables")
    if(add.Y && !is.null(newdata) & table.variables["outcome","var"] %in% names(newdata) == FALSE){
        stop("Argument \'add.Y\' cannot be TRUE when the column \"",table.variables["outcome","var"],"\" is not part of argument \"newdata\". \n")
    }

    ## *** na.rm
    if(is.null(na.rm)){
        na.rm <- ("variance" %in% effects) || ("correlation" %in% effects)
    }else if(na.rm == FALSE && ("variance" %in% type || "correlation" %in% type)){
        stop("Argument \'na.rm\' must be TRUE when \'type\' equals \"variance\" and/or \"correlation\". \n")
    }

    ## ** update design matrix with new dataset
    design <- object$design
    sep <- object$args$sep[[1]]
    if(!is.null(newdata) || (!is.null(object$index.na) && na.rm==FALSE)){

        ## *** clean-up design with what should be updated
        design["mean"] <- list(NULL)
        design["index.cluster"] <- list(NULL)
        if(!is.null(newdata)){
            design["index.clusterPattern"] <- list(NULL)
            design["index.clusterStrata"] <- list(NULL)
            design$weights["likelihood"] <- list(NULL)
            design$weights["Omega"] <- list(NULL)
        }
        design["index.time"] <- list(NULL)

        ## *** variables involved
        var.manifest <- stats::variable.names(object)
        var.cluster <- table.variables["cluster","var"][[1]]
        var.time <- table.variables["time","var"][[1]]
        var.strata <- table.variables["strata","var"][[1]]
        var.outcome <- table.variables["outcome","var"][[1]]

        ## *** mean structure
        if("mean" %in% effects){

            mean.terms <- stats::terms(object)
            mean.formula <- stats::formula(object)
            
            if(!is.null(newdata)){
                if(any(attr(var.manifest,"mean") %in% names(newdata) == FALSE)){
                    stop("Argument \'newdata\' should contain columns named \"",paste(setdiff(attr(var.manifest,"mean"), names(newdata)), collapse = "\", \""),"\". \n",
                         "as these are involved in the model for the mean. \n")
                }
                ## convert to factor with the right levels
                newdata.mean <- .updateFactor(newdata, xfactor = object$xfactor$mean)
            }else{
                newdata.mean <- object$data
            }
            
            ## use stats::model.frame, attr(object$design$mean,"terms") to handle spline (add attributes predvars with the position of the knots)
            if(na.rm){
                data.mf.mean <- stats::model.frame(mean.terms, data = newdata.mean, na.action = stats::na.omit)
            }else{
                data.mf.mean <- stats::model.frame(mean.terms, data = newdata.mean, na.action = stats::na.pass)
            }
            
            ## use mean.formula to handle interactions
            ## e.g. B:C + A:B:C does lead to the right names (otherwise can lead to names like B:C:A)
            data.mf.mean[[var.outcome]] <- 0 ## outcome is in formula but will not be exported by model.matrix
            X <- stats::model.matrix(mean.formula, data.mf.mean)
            ## store results
            if(add.Y){
                design$mean <- cbind(newdata.mean[[var.outcome]][as.integer(rownames(data.mf.mean))],
                                     X[,colnames(object$design$mean),drop=FALSE])
                colnames(design$mean)[1] <- var.outcome
                if(na.rm && any(is.na(design$mean[,var.outcome]))){
                    design$mean <- design$mean[!is.na(design$mean[,var.outcome]),,drop=FALSE]
                }
            }else{
                design$mean <- X[,colnames(object$design$mean),drop=FALSE]
            }
            attr(design$mean,"assign") <- attr(X,"assign")
            attr(design$mean,"contrasts") <- attr(X,"contrasts")
        }

        ## *** index
        if(any(c("index","variance","correlation") %in% effects)){
            
            if(is.null(newdata)){
                design$index.cluster <- index(object, variable = "cluster", format = "both", type = "index", na.rm = na.rm)
                design$index.time <- index(object, variable = "time", format = "both", type = "index", na.rm = na.rm)
                design$index.clusterStrata <- sapply(index(object, variable = "strata", format = "cluster", type = "index", na.rm = na.rm),"[",1)
            }else{
                if(!is.null(attr(var.manifest,"cluster")) && any(var.cluster %in% names(newdata) == FALSE)){
                    stop("Argument \'newdata\' should contain a column named \"",paste(var.cluster, collapse = "\", \""),"\". \n",
                         "The column identifying the clusters is needed for the residual variance-covariance structure. \n")
                }
                if(!is.null(attr(var.manifest,"time"))){
                    if(any(var.time %in% names(newdata) == FALSE)){
                        stop("Argument \'newdata\' should contain a column named \"",paste(var.time, collapse = "\", \""),"\". \n",
                             "The column identifying the repetitions is needed for the residual variance-covariance structure. \n")
                    }
                    if(any(newdata[[var.time]] %in% table.variables["time","levels"][[1]] == FALSE)){
                        stop("Unknown repetition value in argument \'newdata\', column \"",paste(var.time, collapse = "\", \""),"\". \n",
                             "Valid value(s): ",paste(table.variables["time","levels"][[1]], collapse = ", "),". \n",
                             "Invalid value(s): ",paste(setdiff(newdata[[var.time]],table.variables["time","levels"][[1]]), collapse = ", "),". \n")
                    }
                    if(!is.factor(newdata[[var.time]])){
                        newdata[[var.time]] <- factor(newdata[[var.time]], levels = table.variables["time","levels"][[1]])
                    }else if(any(levels(newdata[[var.time]])!=table.variables["time","levels"][[1]])){
                        stop("Levels in the repetition variable in argument \'newdata\', column \"",paste(var.time, collapse = "\", \""),"\" do not match those internally stored. \n",
                             "Valid levels(s): ",paste(table.variables["time","levels"][[1]], collapse = ", "),". \n",
                             "Invalid level(s): ",paste(setdiff(levels(newdata[[var.time]]),table.variables["time","levels"][[1]]), collapse = ", "),". \n")
                    }
                }
                if(!is.null(attr(var.manifest,"strata"))){
                    if(any(var.strata %in% names(newdata) == FALSE)){
                        stop("Argument \'newdata\' should contain a column named \"",paste(var.strata, collapse = "\", \""),"\". \n",
                             "The column identifying the strata is needed for the residual variance-covariance structure. \n")
                    }
                    if(any(newdata[[var.strata]] %in% table.variables["strata","levels"][[1]] == FALSE)){
                        stop("Unknown repetition value in argument \'newdata\', column \"",paste(var.strata, collapse = "\", \""),"\". \n",
                             "Valid value(s): ",paste(table.variables["strata","levels"][[1]], collapse = ", "),". \n",
                             "Invalid value(s): ",paste(setdiff(newdata[[var.strata]],table.variables["strata","levels"][[1]]), collapse = ", "),". \n")
                    }
                    if(!is.factor(newdata[[var.strata]])){
                        newdata[[var.strata]] <- factor(newdata[[var.strata]], levels = table.variables["strata","levels"][[1]])
                    }else if(any(levels(newdata[[var.strata]])!=table.variables["strata","levels"][[1]])){
                        stop("Levels in the repetition variable in argument \'newdata\', column \"",paste(var.strata, collapse = "\", \""),"\" do not match those internally stored. \n",
                             "Valid levels(s): ",paste(table.variables["strata","levels"][[1]], collapse = ", "),". \n",
                             "Invalid level(s): ",paste(setdiff(levels(newdata[[var.strata]]),table.variables["strata","levels"][[1]]), collapse = ", "),". \n")
                    }
                }

                newdata <- .lmmNormalizeData(as.data.frame(newdata)[intersect(var.manifest,names(newdata))],
                                             var.outcome = var.outcome, 
                                             var.cluster = attr(var.manifest,"cluster"),
                                             var.time = attr(var.manifest,"time"),
                                             var.strata = attr(var.manifest,"strata"),                         
                                             droplevels = FALSE,
                                             initialize.cluster = NULL,
                                             initialize.time = NULL,
                                             na.rm = na.rm,
                                             sep = sep["lp"])$data

                outIndex <- .extractIndexData(data = newdata, var.cluster = "XXcluster.indexXX", var.time = var.time, var.strata = var.strata)
                design$index.cluster <- outIndex$index.cluster
                design$index.time <- outIndex$index.time
                design$index.clusterStrata <- outIndex$index.clusterStrata
            }
            
        }

        ## *** variance-covariance
        if(!is.null(newdata) && any(c("variance","correlation") %in% effects)){

            ## check variables in dataset
            if("variance" %in% effects){
                var.variance <- all.vars(stats::formula(object, effects = "variance"))
                if(length(var.variance)>0 && any(var.variance %in% names(newdata) == FALSE)){
                    stop("Argument \'newdata\' should contain column(s) named \"",paste(setdiff(var.variance, names(newdata)), collapse = "\", \""),"\". \n",
                         "These column(s) identify covariates needed in the residual variance structure. \n")
                }
            }
            if("correlation" %in% effects && !is.null(object$design$correlation)){
                var.correlation <- all.vars(stats::formula(object, effects = "correlation"))
                if(length(var.correlation)>0 && any(var.correlation %in% names(newdata) == FALSE)){
                    stop("Argument \'newdata\' should contain column(s) named \"",paste(setdiff(var.correlation, names(newdata)), collapse = "\", \""),"\". \n",
                         "These column(s) identify covariates needed in the residual correlation structure. \n")
                }
            }
            ## update levels
            drop.X <- attr(object$design$mean,"drop.X")
            structure <- design$structure
            class(structure) <- class(design)

            ## find linear predictors and patterns
            outDesign <- .vcov.matrix.lmm(structure = structure, data = newdata, index.cluster = design$index.cluster,
                                          covariance = design[c("variance","correlation")], drop.X = drop.X, sep = sep["lp"])

            ## find covariance patterns
            existing.pattern <- list(variance = NULL, correlation = NULL, cross.correlation = NULL)
            newdata.pattern <- NULL
            test.newpattern <- NULL
            if("variance" %in% effects){
                existing.pattern$variance <- sapply(design$variance$pattern2lp, FUN = paste, collapse = ".")
                newdata.pattern <- rbind(newdata.pattern,
                                         variance = sapply(design$index.cluster, function(iVec){paste(outDesign$variance$lp[iVec], collapse = ".")})
                                         )
                test.newpattern <- rbind(test.newpattern,
                                         variance = newdata.pattern["variance",] %in% existing.pattern$variance == FALSE)
            }
            if("correlation" %in% effects && !is.null(object$design$correlation)){
                existing.pattern$correlation <- sapply(design$correlation$pattern2lp, FUN = paste, collapse = ".")
                newdata.pattern <- rbind(newdata.pattern,
                                         correlation = sapply(design$index.cluster, function(iVec){paste(outDesign$correlation$lp[iVec], collapse = ".")})
                                         )
                test.newpattern <- rbind(test.newpattern,
                                         correlation = newdata.pattern["correlation",] %in% existing.pattern$correlation == FALSE)
                if(!is.null(design$correlation.cross)){
                    browser() ## something should be done here, not clear what
                    existing.pattern$cross.correlation <- sapply(design$correlation.cross$pattern2lp, FUN = paste, collapse = ".")
                    newdata.pattern <- rbind(newdata.pattern,
                                             cross.correlation = sapply(design$index.cluster, function(iVec){paste(outDesign$cross.correlation$lp$lp[iVec], collapse = ".")})
                                             )
                    test.newpattern <- rbind(test.newpattern,
                                             cross.correlation = newdata.pattern["cross.correlation",] %in% existing.pattern$cross.correlation == FALSE)
                    
                }
            }

            ## match to existing patterns
            if("variance" %in% effects){
                index.oldVarPattern <- which(test.newpattern["variance",]==FALSE)
                design$index.clusterPattern <- rbind(design$index.clusterPattern,
                                                     data.frame(variance = rep(NA, length(design$index.clusterStrata))))
                design$index.clusterPattern[index.oldVarPattern,"variance"] <- names(existing.pattern$variance)[match(newdata.pattern["variance",index.oldVarPattern], existing.pattern$variance)]
            }
            if("correlation" %in% effects & !is.null(object$design$correlation)){
                index.oldCorPattern <- which(test.newpattern["correlation",]==FALSE)
                design$index.clusterPattern <- cbind(design$index.clusterPattern,
                                                     data.frame(correlation = rep(NA, length(design$index.clusterStrata))))
                design$index.clusterPattern[index.oldCorPattern,"correlation"] <- names(existing.pattern$correlation)[match(newdata.pattern["correlation",index.oldCorPattern], existing.pattern$correlation)]
            }
            if("variance" %in% effects & "correlation" %in% effects){
                if(is.null(object$design$correlation)){
                    newdata.pattern <- rbind(newdata.pattern,
                                             vcov = design$index.clusterPattern$variance)
                }else{
                    newdata.pattern <- rbind(newdata.pattern,
                                             vcov = paste(design$index.clusterPattern$variance,design$index.clusterPattern$correlation, sep = sep["pattern"]))
                }
                design$index.clusterPattern <- cbind(design$index.clusterPattern,
                                                     data.frame(vcov = rep(NA, length(design$index.clusterStrata))))
                if(any(newdata.pattern["vcov",] %in% design$structure$pattern2param$name)){
                    design$index.clusterPattern[index.oldCorPattern,"vcov"] <- newdata.pattern["vcov",newdata.pattern["vcov",] %in% design$structure$pattern2param$name]
                }
            }

            ## create new patterns
            if(any(is.na(design$index.clusterPattern))){
                
                ## find cluster(s) that do not match existing pattern
                indexClusterNewPattern <- which(rowSums(is.na(design$index.clusterPattern))>0)
                clusterNewPattern <- unique(newdata$XXclusterXX[unlist(design$index.cluster[indexClusterNewPattern])])
                newdata.newPattern <- newdata[newdata$XXclusterXX %in% clusterNewPattern,,drop=FALSE]

                ## shorten linear predictor and variance-specific/correlation-specific linear predictors to those patterns
                outIndex.newPattern <- .extractIndexData(data = newdata.newPattern, var.cluster = "XXcluster.indexXX", var.time = var.time, var.strata = var.strata)                
                outDesign.newPattern <- .vcov.matrix.lmm(structure = structure, data = newdata.newPattern, index.cluster = outIndex.newPattern$index.cluster,
                                                         covariance = design[c("variance","correlation")], drop.X = drop.X, sep = sep["lp"])

                ## generate new patterns
                design.newpattern <- design
                design.newpattern[c("variance","correlation","cross.correlation")] <- outDesign.newPattern[c("variance","correlation","cross.correlation")]
                newdata.findPattern <- .findUpatterns(design.newpattern,
                                                      index.time = outIndex.newPattern$index.time, U.time = outIndex$U.time,
                                                      index.cluster = outIndex.newPattern$index.cluster, U.cluster = outIndex$U.cluster[clusterNewPattern],
                                                      index.clusterStrata = outIndex.newPattern$index.clusterStrata, U.strata = outIndex$U.strata,
                                                      sep = sep[c("pattern","rho.name")])

                ## merge with old patterns (variance)
                lpdots.oldPattern_var <- sapply(object$design$variance$pattern2lp, paste, collapse = ".") ## linear predictor at each timepoint collapsed via .
                lpdots.newPattern_var <- sapply(newdata.findPattern$variance$pattern2lp, paste, collapse = ".")
                if(any(lpdots.newPattern_var %in% lpdots.oldPattern_var == TRUE)){                    
                    ## make sure to restaure the name of the old pattern (may change when not all pattern were recomputed)
                    name.oldPattern <- names(lpdots.newPattern_var[lpdots.newPattern_var %in% lpdots.oldPattern_var == TRUE])
                    names(name.oldPattern) <- names(lpdots.oldPattern_var)[match(lpdots.newPattern_var[name.oldPattern], lpdots.oldPattern_var)]
                    
                    names(newdata.findPattern$variance$pattern2lp)[match(name.oldPattern,names(newdata.findPattern$variance$pattern2lp))] <- names(name.oldPattern)
                    names(newdata.findPattern$variance$Xpattern) <- names(newdata.findPattern$variance$pattern2lp)
                    newdata.findPattern$Upattern$var[match(newdata.findPattern$Upattern$var,name.oldPattern)] <- names(name.oldPattern)
                }
                if(any(lpdots.newPattern_var %in% lpdots.oldPattern_var == FALSE)){
                    name.newPattern <- names(lpdots.newPattern_var[lpdots.newPattern_var %in% lpdots.oldPattern_var == FALSE])
                    names(newdata.findPattern$variance$pattern2lp) <- ifelse(names(newdata.findPattern$variance$pattern2lp) %in% name.newPattern,
                                                                             paste0("new",names(newdata.findPattern$variance$pattern2lp)),
                                                                             names(newdata.findPattern$variance$pattern2lp))
                    names(newdata.findPattern$variance$Xpattern) <- names(newdata.findPattern$variance$pattern2lp)
                    newdata.findPattern$Upattern$var[match(name.newPattern,newdata.findPattern$Upattern$var)] <- paste0("new",name.newPattern)
                    names(lpdots.newPattern_var)[match(names(lpdots.newPattern_var),name.newPattern)] <- paste0("new",name.newPattern)
                    
                }
                design$variance$Xpattern <- c(design$variance$Xpattern,
                                              newdata.findPattern$variance$Xpattern)
                design$variance$pattern2lp <- c(design$variance$pattern2lp,
                                                newdata.findPattern$variance$pattern2lp)
                newdata.findPattern$Upattern$name <- newdata.findPattern$Upattern$var
                
                ## merge with old patterns (correlation)
                if(!is.null(object$design$correlation)){
                    lpdots.oldPattern_cor <- sapply(object$design$correlation$pattern2lp, paste, collapse = ".") ## linear predictor at each timepoint collapsed via .
                    lpdots.newPattern_cor <- sapply(newdata.findPattern$correlation$pattern2lp, paste, collapse = ".")
                    if(any(lpdots.newPattern_cor %in% lpdots.oldPattern_cor == TRUE)){                    
                        ## make sure to restaure the name of the old pattern (may change when not all pattern were recomputed)
                        name.oldPattern <- names(lpdots.newPattern_cor[lpdots.newPattern_cor %in% lpdots.oldPattern_cor == TRUE])
                        names(name.oldPattern) <- names(lpdots.oldPattern_cor)[match(lpdots.newPattern_cor[name.oldPattern], lpdots.oldPattern_cor)]
                        
                        names(newdata.findPattern$correlation$pattern2lp)[match(name.oldPattern,names(newdata.findPattern$correlation$pattern2lp))] <- names(name.oldPattern)
                        names(newdata.findPattern$correlation$Xpattern) <- names(newdata.findPattern$correlation$pattern2lp)
                        newdata.findPattern$Upattern$cor[match(newdata.findPattern$Upattern$cor,name.oldPattern)] <- names(name.oldPattern)
                    }
                    if(any(lpdots.newPattern_cor %in% lpdots.oldPattern_cor == FALSE)){
                        name.newPattern <- names(lpdots.newPattern_cor[lpdots.newPattern_cor %in% lpdots.oldPattern_cor == FALSE])
                        names(newdata.findPattern$correlation$pattern2lp) <- ifelse(names(newdata.findPattern$correlation$pattern2lp) %in% name.newPattern,
                                                                                    paste0("new",names(newdata.findPattern$correlation$pattern2lp)),
                                                                                    names(newdata.findPattern$correlation$pattern2lp))
                        names(newdata.findPattern$correlation$Xpattern) <- names(newdata.findPattern$correlation$pattern2lp)
                        newdata.findPattern$Upattern$cor[match(name.newPattern,newdata.findPattern$Upattern$cor)] <- paste0("new",name.newPattern)
                        names(lpdots.newPattern_cor)[match(names(lpdots.newPattern_cor),name.newPattern)] <- paste0("new",name.newPattern)
                    }
                    design$correlation$Xpattern <- c(design$correlation$Xpattern,
                                                     newdata.findPattern$correlation$Xpattern)
                    design$correlation$pattern2lp <- c(design$correlation$pattern2lp,
                                                       newdata.findPattern$correlation$pattern2lp)
                    newdata.findPattern$Upattern$name <- paste(newdata.findPattern$Upattern$name,newdata.findPattern$Upattern$cor, sep = sep["pattern"])
                }

                ## export
                if("variance" %in% effects){
                    indexNA.pattern <- which(is.na(design$index.clusterPattern$variance))
                    design$index.clusterPattern$variance[indexNA.pattern] <- stats::setNames(names(lpdots.newPattern_var),lpdots.newPattern_var)[newdata.pattern["variance",indexNA.pattern]]
                }
                if("correlation" %in% effects && !is.null(object$design$correlation)){
                    indexNA.pattern <- which(is.na(design$index.clusterPattern$correlation))
                    design$index.clusterPattern$correlation[indexNA.pattern] <- stats::setNames(names(lpdots.newPattern_cor),lpdots.newPattern_cor)[newdata.pattern["correlation",indexNA.pattern]]
                }
                if("variance" %in% effects & "correlation" %in% effects){
                    indexNA.pattern <- which(is.na(design$index.clusterPattern$vcov))
                    if(is.null(object$design$correlation)){
                        design$index.clusterPattern$vcov <- design$index.clusterPattern$variance
                    }else{
                        design$index.clusterPattern$vcov <- paste(design$index.clusterPattern$variance, design$index.clusterPattern$correlation, sep = sep["pattern"])
                    }
                }
            }
            
            
            ## *** weights
            if(!simplify){

                if(is.null(newdata) && na.rm == FALSE){

                    design$weight$likelihood <- rep(0, table.variables["cluster","n"])
                    design$weight$likelihood[which(!is.na(table.variables["cluster","index"][[1]]))] <-  object$design$weight$likelihood[stats::na.omit(table.variables["cluster","index"][[1]])]

                    design$weight$Omega <- rep(NA, table.variables["cluster","n"])
                    design$weight$Omega[which(!is.na(table.variables["cluster","index"][[1]]))] <-  object$design$weight$Omega[stats::na.omit(table.variables["cluster","index"][[1]])]

                }else if(!is.null(newdata)){

                    if(!is.na(table.variables["weight.likelihood","var"]) && table.variables["weight.likelihood","var"] %in% names(newdata)){
                        design$weight$likelihood <- newdata[[table.variables["weight.likelihood","var"]]]
                    }
                    if(!is.na(table.variables["weight.Omega","var"]) && table.variables["weight.Omega","var"] %in% names(newdata)){
                        design$weight$Omega <- newdata[[table.variables["weight.Omega","var"]]]
                    }

                }
            }
        }
    }

    ## ** export
    if(simplify>0){
        if(length(effects)==1 && "index" %in% effects){
            design2 <- design[c("index.cluster","index.time","index.clusterStrata")]
            return(design2)
        }else{
            design2 <- design[c("mean","variance","correlation")]
            if(simplify >= 1){
                attributes(design2$mean) <- attributes(design$mean)[c("dim","dimnames","assign","contrasts")]
            }
            if(length(effects)>1){
                return(design2[effects])
            }else{
                return(design2[[effects]])
            }
        }
        
    }else{
        return(design)
    }
    
}

## * .vcov.matrix.lmm
## output observation specific design matrix (but no covariance pattern)
.vcov.matrix.lmm <- function(structure, data, index.cluster,
                             drop.X, covariance = NULL, sep){

    var.cluster <- structure$name$cluster
    var.time <- structure$name$time
    var.strata <- structure$name$strata
    U.cluster <- sort(unique(data[[var.cluster]]))

    structure.CUSTOM <- inherits(structure,"CUSTOM")
    structure.timeFormat <- attr(time(structure),"format")

    grid.timeFormat <- do.call(rbind,lapply(names(structure.timeFormat), function(iName){data.frame(moment = iName, format = structure.timeFormat[[iName]])}))
    rownames(grid.timeFormat) <- grid.timeFormat$moment
    grid.timeFormat$moment <- factor(grid.timeFormat$moment, levels = c("variance","correlation","correlation.cross"), labels = c("variance","correlation","correlation"))
    out <- list(variance = list(X = NULL, lp = NULL, lp2data = NULL, lp2X = NULL, xfactor = NULL, xnumeric = NULL, original.names = NULL))

    if(NROW(grid.timeFormat) == 1){ 
        ## do nothing 
    }else if(NROW(grid.timeFormat) > 1){
        out$correlation <-  list(X = NULL, lp = NULL, lp2data = NULL, lp2X = NULL, xfactor = NULL, xnumeric = NULL, original.names = NULL)
        if(NROW(grid.timeFormat) > 2){
            if(grid.timeFormat["correlation","format"]==grid.timeFormat["correlation.cross","format"] & isTRUE(all.equal(structure$formula[["correlation"]],structure$formula[["correlation.cross"]]))){
                grid.timeFormat <- grid.timeFormat[c("variance","correlation"),] ## no need for specific design matrix for the cross blocks
            }else{
                out$correlation.cross <-  list(X = NULL, lp = NULL, lp2data = NULL, lp2X = NULL, xfactor = NULL, xnumeric = NULL, original.names = NULL)
            }
        }
    }else{
        stop("Something went wrong with the identification of the format of the time variable in the covariance structure. \n")
    }
    test.newdata <- !is.null(covariance) ## if TRUE then model.matrix call on newdata otherwise call from lmm->.model.matrix on original data

    ## ** variance and correlation design lists
    for(iGrid in 1:NROW(grid.timeFormat)){ ## iGrid <- 1

        iMoment <- as.character(grid.timeFormat[iGrid,"moment"])
        iFormat <- grid.timeFormat[iGrid,"format"]
        iSuffix <- ifelse(iGrid==3,".cross","")
        iFormula <- structure$formula[[paste0(iMoment,iSuffix)]]
        iVars.strata <- stats::na.omit(structure$name$strata)
        iVars <- setdiff(all.vars(iFormula), iVars.strata)

        ## *** normalize dataset (e.g. set right levels to factor variables)
        if(test.newdata){ ## from model.matrix.lmm
            iLp2data <- covariance[[iMoment]]$lp2data
            if(NCOL(iLp2data)>0){
                iXnumeric <- names(which(sapply(iLp2data, is.numeric)))
                if(any(names(iLp2data) %in% iXnumeric == FALSE)){
                    iXfactor <- lapply(iLp2data[setdiff(names(iLp2data), iXnumeric)], levels)
                }else{
                    iXfactor <- NULL
                }                
            }else{
                iXfactor <- NULL
                iXnumeric <- NULL
            }            
        }else if(iFormat == "original" || length(iVars)==0){
            iXfactor <- NULL
            iXnumeric <- NULL
        }else if(iFormat == "numeric"){ ## which variables to convert to numeric
            iXfactor <- NULL
            iXnumeric <- stats::na.omit(union(var.time,iVars))                        
        }else if(iFormat == "factor"){
            iXnumeric <- NULL
            iTestFac <- sapply(data[stats::na.omit(union(var.time,iVars))],is.factor)
            if(sum(iTestFac==FALSE)==0){
                iXfactor <- stats::.getXlevels(stats::terms(iFormula),data)
            }else{
                data.md <- stats::model.frame(iFormula,data)
                for(iiVar in names(iTestFac)[which(iTestFac==FALSE)]){
                    data.md[[iiVar]] <- as.factor(data.md[[iiVar]])
                }
                iXfactor <- stats::.getXlevels(stats::terms(iFormula),data.md)
            }
        }else if(iFormat == "factor0"){
            iXnumeric <- NULL
            if(is.na(var.time)){
                iXfactor <- NULL
            }else if(is.factor(data[[var.time]])){
                iXfactor <- stats::.getXlevels(stats::terms(iFormula),data)
            }else{
                data.md <- stats::setNames(data.frame(as.factor(data.md[[var.time]])), var.time)
                iXfactor <- stats::.getXlevels(stats::terms(iFormula), data.md)
            }            
        }

        if(length(iVars.strata)>0){
            iTestFac.strata <- sapply(data[iVars.strata],is.factor)
            iFormula.strata <- stats::reformulate(termlabels = iVars.strata)
            if(sum(iTestFac.strata==FALSE)==0){
                iXfactor <- c(iXfactor,stats::.getXlevels(stats::terms(iFormula.strata),data))
            }else{
                data.md.strata <- stats::model.frame(iFormula.strata,data)
                for(iiVar in names(iTestFac.strata)[which(iTestFac.strata==FALSE)]){
                    data.md.strata[[iiVar]] <- as.factor(data.md.strata[[iiVar]])
                }
                iXfactor <- c(iXfactor,stats::.getXlevels(stats::terms(iFormula.strata),data.md.strata))
            }
        }
        iData <- .updateFactor(data, xfactor = iXfactor, xnumeric = iXnumeric)

        ## *** design matrix
        if(structure.CUSTOM){
            iX <- list(X = iData[,iVars,drop=FALSE])
        }else if(!is.null(iFormula)){
            if(test.newdata == FALSE){ ## model fit (structure)
                iX <- .model.matrix_regularize(iFormula, data = iData, type = iMoment, drop.X = drop.X, augmodel = TRUE)                
            }else{ ## newdata
                iX.original <- stats::model.matrix(iFormula, data = iData)
                iX <- list(X = iX.original[,covariance[[iMoment]]$original.names,drop=FALSE])
                colnames(iX$X) <- colnames(covariance[[iMoment]]$lp2X)
            }
        }

        ## *** linear predictors
        ## linear predictor for each observation
        iLp <- nlme::collapse(iX$X, sep = sep, as.factor = !test.newdata)
        
        if(!test.newdata){
            ## position of the observations with distinct linear predictors
            iIndex.Ulp <- which(!duplicated(iLp))
            ## convert linear predictor to numeric, possible updating the order of the level to match "natural ordering"
            if(NCOL(iX$X)>1){
                if(is.na(var.strata)){
                    iNewlevel <- orderLtoR(iX$X[iIndex.Ulp,,drop=FALSE], strata = NULL)
                }else if(structure.CUSTOM){
                    iNewOrder <- c(setdiff(colnames(iX$X),var.strata),var.strata)
                    iNewlevel <- orderLtoR(iX$X[iIndex.Ulp,iNewOrder,drop=FALSE], strata = NULL)
                }else{
                    iU.strata <- levels(iData[[var.strata]])
                    iNewlevel <- orderLtoR(iX$X[iIndex.Ulp,,drop=FALSE], strata = factor(sapply(iX$param$level,"[[",var.strata), iU.strata))
                }
                iLp.num <- as.numeric(factor(iLp, levels = iLp[iIndex.Ulp][order(iNewlevel)]))
            }else{
                iNewlevel <- levels(iLp)
                iLp.num <- as.numeric(iLp)
            }
            ## re-order position of the observations with distinct linear predictors to match increasing linear predictors
            if(length(iIndex.Ulp)>1){
                iIndex.Ulp <- iIndex.Ulp[order(iLp.num[iIndex.Ulp], decreasing = FALSE)]
            }
            
            ## re-express the linear predictor in term of design matrix or original data            
            if(structure.CUSTOM){
                iLp2X <- NULL
                iLp2data <- iX$X[iIndex.Ulp,,drop=FALSE]
                rownames(iLp2data) <- iLp[iIndex.Ulp]
            }else{
                iLp2X <- iX$X[iIndex.Ulp,,drop=FALSE]
                rownames(iLp2X) <- iLp[iIndex.Ulp]
                iLp2data <- iData[iIndex.Ulp,unique(unlist(iX$param$variable)),drop=FALSE]
                rownames(iLp2data) <- iLp[iIndex.Ulp]
            }
        }else{
            iLp.num <- as.numeric(factor(iLp, levels = rownames(covariance[[paste0(iMoment,iSuffix)]]$lp2X)))
            iLp2X <- covariance[[paste0(iMoment,iSuffix)]]$lp2X
            iLp2data <- covariance[[paste0(iMoment,iSuffix)]]$lp2data
        }

        ## *** pattern for each cluster
        if(test.newdata){
            iOld.LPpattern <- sapply(covariance[[paste0(iMoment,iSuffix)]]$pattern2lp, paste, collapse = ".")
            iNew.LPpattern <- sapply(index.cluster, function(iC){paste(iLp.num[iC], collapse = ".")})
            test.newpattern <- any(iNew.LPpattern %in% iOld.LPpattern == FALSE)
        }else{
            test.newpattern <- TRUE
        }
        iPattern <- as.numeric(as.factor(sapply(index.cluster, function(iC){paste(iLp.num[iC], collapse = ".")})))
        if(test.newpattern){
            ## position of the cluster with distinct patterns
            iIndex.pattern <- which(!duplicated(iPattern))
            iIndex.pattern <- iIndex.pattern[order(iPattern[iIndex.pattern], decreasing = FALSE)] ## re-order
            ## re-express the pattern in term of linear predictors
            iPattern2lp <- unname(lapply(index.cluster[iIndex.pattern], function(iIndex){iLp.num[iIndex]}))
        }else{
            iPattern2lp <- covariance[[paste0(iMoment,iSuffix)]]$pattern2lp
        }

        ## *** update
        out[[paste0(iMoment,iSuffix)]]$xfactor <- iXfactor
        out[[paste0(iMoment,iSuffix)]]$xnumeric <- iXnumeric
        out[[paste0(iMoment,iSuffix)]]$X <- iX$X
        if(!test.newdata){
            attr(out[[paste0(iMoment,iSuffix)]]$X, "level") <- do.call(rbind,iX$param$level)
        }
        out[[paste0(iMoment,iSuffix)]]$lp <- iLp.num
        out[[paste0(iMoment,iSuffix)]]$lp2X <- iLp2X
        out[[paste0(iMoment,iSuffix)]]$lp2data <- iLp2data
        out[[paste0(iMoment,iSuffix)]]$pattern <- iPattern
        out[[paste0(iMoment,iSuffix)]]$pattern2lp <- iPattern2lp
        out[[paste0(iMoment,iSuffix)]]$original.names <- colnames(iX$X)                
    }
    
    ## ** export
    return(out)
}

## * .model.matrix.lmm
.model.matrix.lmm <- function(formula.mean, structure,
                              data, var.outcome, var.weights,
                              drop.X, ## drop singular component of the design matrix
                              options, df){

    ## ** indexes
    outInit <- .extractIndexData(data = data, var.cluster = structure$name$cluster, var.time = structure$name$ordering, var.strata = structure$name$strata)
    U.cluster <- outInit$U.cluster
    U.time <- outInit$U.time
    U.strata <- outInit$U.strata
    n.strata <- length(U.strata)
    index.cluster <- outInit$index.cluster
    index.clusterStrata <- outInit$index.clusterStrata
    index.time <- outInit$index.time

    ## ** mean
    ## use stats::model.frame to handle splines
    data.mf <- stats::model.frame(formula.mean, data)
    outMean <- .model.matrix_regularize(formula.mean, data = data.mf, augmodel = TRUE, type = "mean", drop.X = drop.X)

    ## ** variance
    ## *** design matrix
    outDesign <- .vcov.matrix.lmm(structure = structure, data = data, index.cluster = index.cluster, drop.X = drop.X, sep = options$sep["lp"])
    structure$xfactor <- outDesign$xfactor
    structure$variance <- outDesign$variance
    structure$correlation <- outDesign$correlation
    structure$correlation.cross <- outDesign$correlation.cross

    ## *** parametrization and patterns
    structure <- .skeleton(structure = structure, data = data, indexData = outInit, options = options)

    ## *** covariance pattern
    structure <- .findUpatterns(structure, 
                                index.time = index.time, U.time = U.time,
                                index.cluster = index.cluster, U.cluster = U.cluster,
                                index.clusterStrata = index.clusterStrata, U.strata = U.strata,
                                sep = options$sep[c("rho.name","pattern")])

    n.pattern <- NROW(structure$Upattern)
    name.pattern <- structure$Upattern$name
    pattern.cluster <- structure$Upattern$index.cluster

    ## ** weights (cluster-specific)
    ## likelihood: use to rescale X and residuals when evaluating the moments in the log-likelihood, score, information, df
    ## Omega: use to rescale the residual variance covariance matrix

    ## *** prepare
    if(!is.na(var.weights["Omega"])){        
        test.unique <- tapply(data[[var.weights["Omega"]]], attr(index.cluster,"vectorwise"), FUN = function(iVec){sum(duplicated(iVec)==FALSE)})
        
        if(any(test.unique!=1)){

            rep.pattern <- stats::setNames(lapply(name.pattern, function(iPattern){ ## iPattern <- name.pattern[1]
                ## find unique repetition pattern
                iIndex.cluster <- index.cluster[pattern.cluster[[iPattern]]]
                iRep <- sapply(iIndex.cluster, function(iIndex){paste(data[[var.weights["Omega"]]][iIndex],collapse="_")})
                
                ## export
                factor(iRep, levels = unique(iRep))

            }), name.pattern)

            structure$pattern[unlist(pattern.cluster),"replicate"] <- unlist(lapply(rep.pattern, as.character))
            structure$pattern[unlist(pattern.cluster),"replicate.num"] <- unlist(lapply(rep.pattern, as.numeric))
            structure$pattern[unlist(pattern.cluster),"all"] <- paste(structure$pattern$vcov, structure$pattern$replicate.num,sep="_")

            multiplier <- stats::setNames(lapply(name.pattern, function(iPattern){ ## iPattern <- name.pattern[1]
                ## example cluster for each repetition pattern
                iIndex.cluster <- index.cluster[pattern.cluster[[iPattern]]]
                iRep <- rep.pattern[[iPattern]] 
                iIndex.cluster1 <- iIndex.cluster[which(duplicated(iRep)==FALSE)]
                
                ## number of repetitions per outcome for each repetition pattern
                iMweights <- do.call(rbind,lapply(iIndex.cluster1, function(iIndex){data[[var.weights["Omega"]]][iIndex]}))
                
                ## max number repetitions per pair of outcomes
                ## a) pmax approach
                iNtime <- structure$Upattern[structure$Upattern$name==iPattern,"n.time"]
                iOut <- array(NA, dim = c(iNtime,iNtime,NROW(iMweights)))
                for(iR in 1:NROW(iMweights)){
                    iOut[,,iR] <- pmax(matrix(iMweights[iR,], nrow = iNtime, ncol = iNtime, byrow = TRUE),
                                       matrix(iMweights[iR,], nrow = iNtime, ncol = iNtime, byrow = FALSE))
                }
                ## b) matrix product approach
                ## iMweights.sort <- do.call(rbind,apply(iMweights, MARGIN = 1, sort, simplify = FALSE)) ## same but sorted
                ## iTau <- lower.tri(matrix(0, nrow = iNtime, ncol = iNtime), diag = TRUE)
                ## iDelta <- apply(iMweights.sort - c(0,iMweights.sort[-iNtime]), MARGIN = 1, diag, simplify = FALSE)
                ## iP <- apply(cbind(iMweights,iMweights.sort), MARGIN = 1, FUN = function(iRow){
                ##     do.call(cbind,lapply(iRow[iNtime + (1:iNtime)], function(iW){(iW==iRow[(1:iNtime)])}))
                ## }, simplify = FALSE)
                ## lapply(1:length(levels(iRep)), function(iR){
                ##     (iP[[iR]] %*% iTau) %*% iDelta[[iR]] %*% t(iP[[iR]] %*% iTau)
                ## })
                return(iOut)
            }), name.pattern)

            structure$Upattern$n.replicate <- sapply(rep.pattern, function(iPattern){length(levels(iPattern))})            
        }
    }else{
        test.unique <- rep(1, length(index.cluster))
    }

    ## *** store
    index.cluster1 <- sapply(index.cluster,"[",1)        

    if(is.na(var.weights["likelihood"]) && (is.na(var.weights["Omega"]) || any(test.unique!=1))){

        weights <- list(XYR = NULL,
                        likelihood = rep(1, length(index.cluster)),
                        Omega = rep(1, length(index.cluster)))        

    }else if(!is.na(var.weights["likelihood"]) && (is.na(var.weights["Omega"]) || any(test.unique!=1))){

        weights <- list(XYR = data[[var.weights["likelihood"]]],
                        likelihood = data[[var.weights["likelihood"]]][index.cluster1],
                        Omega = rep(1, length(index.cluster)))

    }else if(is.na(var.weights["likelihood"]) && !is.na(var.weights["Omega"]) && all(test.unique==1)){ 

        weights <- list(XYR = data[[var.weights["Omega"]]],
                        likelihood = rep(1, length(index.cluster)),
                        Omega = data[[var.weights["Omega"]]][index.cluster1])
        
    }else if(!is.na(var.weights["likelihood"]) && !is.na(var.weights["Omega"]) && all(test.unique==1)){ 

        weights <- list(XYR = data[[var.weights["likelihood"]]] * data[[var.weights["Omega"]]],
                        likelihood = data[[var.weights["likelihood"]]][index.cluster1],
                        Omega = data[[var.weights["Omega"]]][index.cluster1])
    }
    if(any(test.unique!=1)){
        weights$multiplier <- multiplier
    }

    ## ** param
    skeleton.param <- rbind(outMean$param, structure$param)    
    rownames(skeleton.param) <- NULL
    structure$param <- NULL

    order.type <- factor(skeleton.param$type, c("mu", "sigma", "k", "rho"))
    if(is.unsorted(order.type)){ ## in presence of strata, typically need to reorder by type
        skeleton.param <- skeleton.param[order(order.type),,drop=FALSE]
    }

    ## ** gather and export
    attr(outMean$X, "drop.X") <- drop.X
    attr(outMean$X, "terms") <- attr(data.mf,"terms")

    structure$pattern2param <- structure$Upattern[c("name","var","cor","index.strata","n.time","param")]
    structure$pattern2param$index.cluster1 <- sapply(structure$Upattern$index.cluster,"[",1)
    out <- list(param = skeleton.param,
                index.cluster = attr(index.cluster,"vectorwise"),
                index.clusterPattern = structure$pattern,
                index.time = attr(index.time,"vectorwise"),
                index.clusterStrata = index.clusterStrata,
                mean = outMean$X, 
                structure = structure[c("call","name","formula","twin","class","pattern2param")],
                variance = structure$variance[c("Xpattern","pattern2lp","lp2data","lp2X","original.names")],
                correlation = structure$correlation[c("Xpattern","pattern2lp","lp2data","lp2X","original.names")],                                
                correlation.cross = structure$correlation.cross[c("Xpattern","pattern2lp","lp2data","lp2X","original.names")],                                
                weights = weights
                )
    class(out) <- class(structure)
    return(out)
}

## * helpers
## ** .model.matrix_regularize
##' @description remove un-identifiable columns from the design matrix 
##' @noRd
.model.matrix_regularize <- function(formula, data, augmodel = FALSE, type, drop.X){

    ## ** initial check: is there is an identifiability problem?
    X <- stats::model.matrix(formula, data)
    X.qr <- qr(X)
    if(X.qr$rank==NCOL(X)){
        if(NCOL(X)==0 || !augmodel){
            return(list(X = X))
        }else if(augmodel){
            return(.augmodel.matrix(formula,data))
        }
    }else if(drop.X==FALSE){
        type <- switch(type, "var" = "variance", "cor" = "correlation", type)
        stop("The design matrix for the ",type," structure does not have full rank according to the QR decomposition. \n", sep = "")
    }
    regularize <- list()
    
    ## ** remedy 1: remove empty levels in factor or character/factor variable with a single level
    term.rhs <- stats::delete.response(stats::terms(formula))
    name.var <- all.vars(term.rhs)
    ## character ---> factor
    var.character <- name.var[sapply(data[name.var], is.character)]
    if(length(var.character)>0){
        for(iVar in name.character){
            data[name.character] <- as.factor(data[name.character])
        }
    }
    var.factor <- name.var[sapply(data[name.var], is.factor)]
    
    if(length(var.factor)>0){

        ## *** drop factor
        test.factor <- sapply(var.factor, function(iVar){all(levels(data[[iVar]]) %in% data[[iVar]])})
        if(any(test.factor==FALSE)){
            type <- switch(type, "var" = "variance", "cor" = "correlation", type)
            message("Factor variable(s) with empty level: \"",paste(names(test.factor)[test.factor==FALSE], collapse = "\" \""),"\"\n ",
                    "The empty level(s) will be remove internally for the ",type," structure.\n",
                    "Consider applying droplevels to avoid this warning. \n",
                    sep = "")
            regularize$factor.drop <- var.factor[test.factor==FALSE]
            for(iFactor in regularize$factor.drop){
                data[[iFactor]] <- droplevels(data[[iFactor]])
            }
        }

        ## *** remove variable with single level
        test.1value <- sapply(var.factor, function(iVar){length(levels(data[[iVar]]))})
        if(any(test.1value==1)){
            ## no warning because this is normal behavior when stratifying
            regularize$var.drop <- names(test.1value)[test.1value==1]
            formula <- stats::update(formula, stats::as.formula(paste0("~.-",paste(regularize$var.drop,collapse="-"))))
        }
    }

    ## ** second check: is there still is an identifiability problem?
    X <- stats::model.matrix(formula, data)
    X.qr <- qr(X)
    if(X.qr$rank==NCOL(X)){
        if(augmodel){
            X <- .augmodel.matrix(formula, data)            
        }
        X$regularize <- regularize
        return(X)        
    }else{ ## get information about the full design matrix
        outAug <- .augmodel.matrix(term.rhs, data)
    }

    ## ** intermediate check: linear dependencies order 1
    if(any(outAug$param$order==1)){
        X1 <- X[,rownames(outAug$param)[outAug$param$order==1],drop=FALSE]
        qr.order1 <- qr(X1)
        if(qr.order1$rank < NCOL(qr.order1$qr)){
            colnames(X1) <- paste0("X",1:NCOL(X1))
            lmDiag <- stats::lm(stats::reformulate(response = "Y", termlabels = colnames(X1), intercept = TRUE), data = data.frame(Y = 1:NROW(X1), X1))            
            stop("The design matrix for the ",type," structure does not have full rank according to the QR decomposition. \n", sep = "",
                 "Some variables are linearly dependent: \n", paste(capture.output(print(alias(lmDiag)$Complete)), collapse = "\n"),"\n")
        }
    }

    var.order1 <- unlist(outAug$param[outAug$param$order==1,"variable"])
    if(any(name.var %in% var.order1 ==  FALSE)){
        X1bis <- stats::model.matrix(reformulate(termlabels = name.var), data = data)
        qr.order1bis <- qr(X1bis)
        if(qr.order1bis$rank < NCOL(qr.order1bis$qr)){
            colnames(X1bis) <- paste0("X",1:NCOL(X1bis))
            lmDiag <- stats::lm(stats::reformulate(response = "Y", termlabels = colnames(X1bis), intercept = TRUE), data = data.frame(Y = 1:NROW(X1bis), X1bis))
            warning("Some variables are linearly dependent: \n", paste(capture.output(print(alias(lmDiag)$Complete)), collapse = "\n"),"\n")
        }
    }

    ## ** remedy 2: linear dependencies order 2 (or more)
    ## *** remove empty levels in factor or character/factor variable with a single level
    var.numeric <- name.var[sapply(data[name.var], is.numeric)]

    ls.rmX <- stats::setNames(lapply(which(outAug$param$order>1), function(iRow){ ## iRow <- 6
        ## variables involved in the interactions
        iVar <- outAug$param[iRow,"variable"][[1]]
        ## identify coefficient relative to this interaction 
        iNoVar <- setdiff(name.var,iVar)
        if(length(iNoVar)>0){ ## covariate combination relative to reference level for the 'other' covariates
            iSubset <- rowSums(outAug$param[,iNoVar,drop=FALSE] != do.call(rbind,replicate(outAug$param[which(outAug$param$reference),iNoVar,drop=FALSE], n = NROW(outAug$param))))
        }else{
            iSubset <- rep(0,NROW(outAug$param))
        }
        iM.level <- outAug$param[which(iSubset==0),,drop=FALSE]

        if(all(iVar %in% var.numeric == FALSE)){ ## all factor
            iTest.constant <- table(interaction(data[iVar]))
            iOut <- rownames(iM.level)[iTest.constant==0]
        }else if(all(iVar %in% var.numeric)){ ## all numeric
            ## no check needed
        }else{
            ## all combination of factor/character variables
            ## use as.numeric, as.factor, as.character to be robust against different ordering of the levels and special characters
            iM.level$group <- interaction(lapply(iM.level[,setdiff(iVar,var.numeric),drop=FALSE], FUN = function(iCol){as.numeric(as.factor(as.character(iCol)))}))
            ## find the term with the largest order 
            iM.level$group.highestOrder <- unlist(tapply(iM.level$order, iM.level$group, function(iOrder){iOrder == max(iOrder)}, simplify = FALSE))[order(order(iM.level$group))]
            ## split the data into groups according to the combination of factor/character variables
            iGroup <- factor(interaction(lapply(data[setdiff(iVar,var.numeric)], FUN = function(iCol){as.numeric(as.factor(as.character(iCol)))}), drop = TRUE),
                             levels = levels(iM.level$group))
            ## are all the numeric variables constant within groups?
            iTest.constant <- do.call(cbind,by(data[intersect(iVar,var.numeric)], iGroup, function(iDF){apply(iDF, MARGIN = 2, FUN = sd)}, simplify = FALSE))
            iGroup.constant <- which(colSums(iTest.constant==0)==(length(intersect(iVar,var.numeric))))
            ##
            iOut <- rownames(iM.level)[(iM.level$group %in% iGroup.constant) & iM.level$group.highestOrder]
        }
        return(iOut)
    }), outAug$param$term[outAug$param$order>1])

    regularize$drop.X <- unlist(unique(ls.rmX))
    if(length(regularize$drop.X)>0){
        attrAssign <- attr(outAug$X,"assign")[which(colnames(X) != regularize$drop.X)]
        attrContrast <- attr(outAug$X,"contrasts")[intersect(names(attr(outAug$X,"contrasts")),unlist(outAug$param[which(colnames(X) != regularize$drop.X),"variable"]))]
        outAug$X <- outAug$X[,which(colnames(X) != regularize$drop.X),drop=FALSE]
        attr(outAug$X,"assign") <- attrAssign
        attr(outAug$X,"contrasts") <- attrContrast
    }

    ## ** export
    X.qr <- qr(outAug$X)
    if(X.qr$rank==NCOL(outAug$X)){
        outAug$regularize <- regularize
        return(outAug)
    }else{
        type <- switch(type, "var" = "variance", "cor" = "correlation", type)
        stop("The design matrix for the ",type," structure does not have full rank according to the QR decomposition. \n", sep = "")
    }    
}

## ** .augmodel.matrix_match
##' @description add more information about which variable contribute to which column in the design matrix
##' @noRd
.augmodel.matrix <- function(formula, data){

    ## ** normalize formula
    formula.terms <- stats::delete.response(stats::terms(formula))
    var2term <- attr(formula.terms, "factors")

    ## if(NROW(var2term)>0){
    ##     test1fac <- sapply(data[,rownames(var2term),drop=FALSE], function(iVar){length(unique(iVar))})
    ##     if(any(test1fac==1)){
    ##         stop("Cannot create the design matrix due to a factor variable with a single level. \n",
    ##              "Variable: \"",paste(names(test1fac)[test1fac==1], collapse = "\" \""),"\". \n")
    ##     }
    ## }

    ## ** create design matrix
    ## order(data[,all.vars(formula)])
    X <- stats::model.matrix(formula,data)
    p <- NCOL(X)

    ## ** identify factors and reference level
    all.variable <- all.vars(formula.terms)
    contrast.variable <- stats::setNames(lapply(all.variable, function(iVar){
        if(is.character(data[[iVar]])){
            out <- stats::contrasts(as.factor(data[[iVar]]))
            if(any(colSums(abs(out)>1e-12)>1)){
                if(any(options()$contrast!=c("contr.treatment","contr.poly"))){
                    stop("Cannot handle contrasts involving simultaneously several levels. \n",
                         "Could be because options()$contrast has been modified to non-standard contrasts. \n")
                }else{
                    stop("Cannot handle contrasts involving simultaneously several levels. \n")
                }
            }
        }else if(is.factor(data[[iVar]])){
            out <- stats::contrasts(data[[iVar]])
            if(any(colSums(abs(out)>1e-12)>1)){
                txt.error <- paste0("The column \"",iVar,"\" of argument \'data\' involves contrasts with multiple levels. \n",
                                    "This can be seen when running stats::contrasts(data$",iVar,"). \n")
                if(inherits(data[[iVar]],"ordered")){
                    stop(txt.error,
                         "Could be because \"",iVar,"\" is an ordered factor instead of a (usual) factor. \n",
                         "Considering applying as.factor to the variable before running lmm. \n")
                }else if(any(options()$contrast!=c("contr.treatment","contr.poly"))){
                    stop(txt.error,
                         "Could be because options()$contrast has been modified to non-standard contrasts. \n")
                }else{
                    stop(txt.error)
                }
            }
        }else{
            out <- NULL
        }
        return(out)
    }),all.variable)

    ls.reference <- stats::setNames(lapply(contrast.variable, function(iRef){
        if(!is.null(iRef)){
            return(rownames(iRef)[rowSums(abs(iRef)>0)==0])
        }else{
            return(NULL)
        }
    }),all.variable)
    reference <- unlist(ls.reference[!sapply(ls.reference,is.null)])
    reference2 <- data.frame(matrix(FALSE, nrow = 1, ncol = length(rownames(var2term)), dimnames = list(NULL, rownames(var2term))),stringsAsFactors = FALSE)
    reference2[,names(reference)] <- reference

    ## ** addtional informations
    X.names <- colnames(X)
    X.assign <- attr(X,"assign")
    X.order <- c(0,attr(formula.terms,"order"))[X.assign+1]
    X.term <- c("(Intercept)",attr(formula.terms,"term.labels"))[X.assign+1]
    X.level <- stats::setNames(vector(mode = "list", length = p), X.names)
    X.level2 <- stats::setNames(lapply(X.names, function(iName){reference2}), X.names)

    ## ** loop for each element of the design matrix and identify the right level
    for(iCol in 1:p){ ## iCol <- 1

        if(X.order[iCol]==0){
            ## Nothing
        }else if(X.order[iCol]>0){
            ## variables involved
            iVar <- rownames(var2term)[var2term[,X.term[iCol]]>=1]
            ## contrast for all factor/character variables involved
            iContrast <- contrast.variable[iVar]
            iContrast <- iContrast[!sapply(iContrast,is.null)]

            if(!is.null(iContrast) && length(iContrast)>0){
                ## re-create all possible names and identify the one matching the column name 
                iLs.factor <- stats::setNames(lapply(iVar,function(iName){rownames(iContrast[[iName]])}), iVar)
                iLs.grid <- expand.grid(iLs.factor[lengths(iLs.factor)>0])
                iLs.allnameInteraction <- nlme::collapse(stats::setNames(lapply(iVar,function(iName){paste0(iName,iLs.grid[[iName]])}), iVar), sep = ":", as.factor = TRUE)
                iIndex  <- which(X.names[iCol] == iLs.allnameInteraction)
                ## deduce the factor variable
                iValue.factor <- iLs.grid[iIndex,,drop=FALSE]
                X.level[[iCol]] <- as.data.frame(stats::setNames(lapply(iVar, function(iName){
                    if(iName %in% names(iValue.factor) == FALSE){
                        as.numeric(NA)
                    }else{
                        as.character(iValue.factor[1,iName])
                    }}), iVar))                
                X.level2[[iCol]][,names(X.level[[iCol]])] <- X.level[[iCol]]
                if(any(is.na(X.level[[iCol]]))){
                    X.level2[[iCol]][,is.na(X.level2[[iCol]])] <- TRUE
                }
            }else{
                X.level[[iCol]] <- data.frame(matrix(as.numeric(NA), nrow = 1, ncol = length(iVar), dimnames = list(NULL, iVar)),stringsAsFactors = FALSE)
                X.level2[[iCol]][,iVar] <- TRUE
            }
        }
    }
    
    ## ** export
    M.level <- data.frame(name = X.names,
                          type = "mu",
                          term = X.term,
                          order = X.order,
                          constraint = NA,
                          reference = NA)

    if(length(var2term)>0){
        M.level$variable <- lapply(X.level, names)
        M.level$level <- X.level2
        M.level$reference <- (lengths(M.level$variable)==0)
    }else{
        M.level$variable <- list(NULL)
        M.level$level <- list(NULL)
        M.level$reference <- TRUE
    }

    ## reference2
    return(list(X = X,
                param = M.level))
}

## ** .extractIndexData
.extractIndexData <- function(data, var.cluster, var.time, var.strata){

    ## *** find unique levels
    U.cluster <- sort(unique(data[[var.cluster]]))
    U.time <- sort(unique(data[[var.time]]))
    if(!is.na(var.strata)){
        U.strata <- sort(unique(data[[var.strata]]))
    }else{
        U.strata <- 1
    }

    ## *** find position of each cluster and each time
    data$XXindexXX <- 1:NROW(data)
    data.order <- data[order(data[[var.time]]),c("XXindexXX",var.cluster,var.time)]
    index.cluster <- unname(tapply(data.order$XXindexXX,data.order[[var.cluster]],base::identity, simplify = FALSE))
    attr(index.cluster, "vectorwise") <- as.numeric(factor(data[[var.cluster]], levels = U.cluster))
    index.time <- unname(tapply(data.order[[var.time]],data.order[[var.cluster]],base::identity, simplify = FALSE))
    attr(index.time, "vectorwise") <- as.numeric(factor(data[[var.time]], levels = U.time))

    ## index.cluster <- unname(split(1:NROW(data),data[[var.cluster]]))
    ## index.time <- unname(split(as.numeric(factor(data[[var.time]],levels = U.time)),data[[var.cluster]]))
    ## order.clusterTime <- lapply(index.time, order)
    ## index.cluster <- mapply(x = index.cluster, y = order.clusterTime, function(x,y){x[y]}, SIMPLIFY = FALSE)
    ## index.time <- mapply(x = index.time, y = order.clusterTime, function(x,y){x[y]}, SIMPLIFY = FALSE)

    ## *** find strata corresponding to each cluster
    if(!is.na(var.strata)){
        iMatch <- tapply(as.character(data[[var.strata]]),data[[var.cluster]],unique)
        index.clusterStrata <- match(iMatch, U.strata)
    }else{
        index.clusterStrata <- rep(1, length(U.cluster))
    }

    ## *** export
    out <- list(U.cluster = U.cluster,
                U.time = U.time,
                U.strata = U.strata,
                index.cluster = index.cluster,
                index.time = index.time,
                index.clusterStrata = index.clusterStrata
                )
    return(out)
}

## ** .updatefactor
##' @description Update factor variables with previously defined levels and convert other variables to numeric
##' @param data [data.frame]
##' @param xfactor [list] each element of the list contain the levels of the variable to be converted to factor.
##' @param xnumeric [character vector] name of the variable(s) to be converted to numeric format.
##' @noRd
##'
##' @examples
##' df <- data.frame(age = 1:10, ageGroup = 1:10, sexInd = as.factor(c("F","M")))
##' str(.updateFactor(df, xfactor = list(ageGroup=1:10), xnumeric = "sexInd"))
.updateFactor <- function(data, xfactor = NULL, xnumeric = NULL){

    ## *** special case where nothing needs to be done
    xfactor <- na.omit(xfactor)
    xnumeric <- na.omit(xnumeric)
    if(length(xfactor)==0 && length(xnumeric)==0){
        return(data)
    }

    ## *** convert to factor
    ff.factor <- names(xfactor)    
    if(length(ff.factor)>0){
        for(iVar in ff.factor){ ## iVar <- ff.factor[1]
            iLevel <- xfactor[[iVar]]
            if(any(data[[iVar]] %in% c(iLevel,NA) == FALSE)){
                Wf <- setdiff(unique(data[[iVar]]), c(iLevel,NA))
                stop("Unknown factor(s) \"",paste0(Wf,collapse="\" \""),"\" for variable \"",iVar,"\".\n",
                     "Valid factors: \"",paste0(iLevel, collapse="\" \""),"\".\n")
            }
            data[[iVar]] <- factor(data[[iVar]], levels = iLevel)
        }
    }
    ## *** convert to numeric
    if(length(xnumeric)>0){
        for(iVar in xnumeric){ ## iVar <- ff.factor[1]
            if(is.logical(data[[iVar]])){ 
                data[[iVar]] <- as.numeric(data[[iVar]]) + 1
            }else if(!is.numeric(data[[iVar]])){ 
                data[[iVar]] <- as.numeric(as.factor(data[[iVar]]))
            }##else if(is.numeric(data[[iVar]])){ 
            ##    data[[iVar]] <- data[[iVar]] - min(data[[iVar]]) + 1
            ##}
        }
    }

    ## *** export
    return(data)
}


##----------------------------------------------------------------------
### model.matrix.R ends here
