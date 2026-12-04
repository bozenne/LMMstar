### lmm.R --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: okt  7 2020 (11:12) 
## Version: 
## Last-Updated: dec  4 2026 (18:44) 
##           By: Brice Ozenne
##     Update #: 3598
##----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
##----------------------------------------------------------------------
## 
### Code:

## * lmm (documentation)
##' @title Fit Linear Mixed Model
##' @description Fit a linear mixed model defined by a mean and a covariance structure.
##' @name lmm
##'
##' @param object [formula] Specify the model for the mean.
##' On the left hand side the outcome and on the right hand side the covariates affecting the mean value.
##' E.g. Y ~ Gender + Gene.
##' @param repetition [formula] Specify the structure of the data: the time/repetition variable and the grouping variable, e.g. ~ time|id.
##' @param structure [character] type of covariance structure, either \code{"CS"} (compound symmetry) or \code{"UN"} (unstructured).
##' @param data [data.frame] dataset (in the long format) containing the observations.
##' @param method.fit [character] Should Restricted Maximum Likelihoood (\code{"REML"}) or Maximum Likelihoood (\code{"ML"}) be used to estimate the model parameters?
##' @param type.information [character] Should the expected information be computed  (i.e. minus the expected second derivative) or the observed inforamtion (i.e. minus the second derivative).
##' @param df [logical] Should the degrees-of-freedom be computed using a Satterthwaite approximation?
##' @param weights [formula or character vector] variable in the dataset used to weight the log-likelihood (right-hand side of the formula or first element of the vector)
##' or the residual variance-covariance matrix (left-hand side of the formula or second element of the vector).
##' Should be constant within cluster.
##' @param trace [interger, >0] Show the progress of the execution of the function.
##' @param control [list] Control values for the optimization method.
##' The element \code{optimizer} indicates which optimizer to use and additional argument will be pass to the optimizer.
##' 
##'
##' @details \bold{Computation time} the \code{lmm} has not been developped to be a fast function as, by default, it uses REML estimation with the observed information matrix and uses a Satterthwaite approximation to compute degrees-of-freedom (this require to compute the third derivative of the log-likelihood which is done by numerical differentiation). The computation time can be substantially reduced by using ML estimation with the expected information matrix and no calculation of degrees-of-freedom: arguments \code{method.fit="ML"}, \code{type.information="expected"}, \code{df=FALSE}. This will, however, lead to less accurate p-values and confidence intervals in small samples.
##'
##' By default, the estimation of the model parameters will be made using a Newton Raphson algorithm.
##' This algorithm does not ensure that the residual covariance matrix is positive definite and therefore may sometimes fail.
##' See argument optimizer in \code{\link{LMMstar.options}}.
##'
##' \bold{Argument control:} when using the optimizer \code{"FS"}, the following elements can be used
##' \itemize{
##' \item \code{init}: starting values for the model parameters.
##' \item \code{n.iter}: maximum number of interations of the optimization algorithm.
##' \item \code{tol.score}: score value below which convergence has been reached.
##' \item \code{tol.param}: difference in estimated parameters from two successive iterations below which convergence has been reached.
##' \item \code{init.cor}: method to initialize the correlation parameters, either proportional to the average squared studentized residual pooled over missing data patterns (\code{"average"})
##' or correlation coefficient over all residuals (\code{"overall"}).
##' \item \code{transform.sigma}, \code{transform.k}, \code{transform.rho}: transformation used for the variance and correlation parameters in the optimization procedure. 
##' \item \code{trace}: display progress of the optimization procedure.
##' }
##' 
##' \bold{Argument repetition:} when numeric, it will be converted into a factor variable, possibly adding a leading 0 to preserve the ordering.
##' This transformation may cause inconsistency when combining results between different \code{lmm} object. 
##' This is why the grouping variable should preferably be of type character or factor.
##' 
##' @seealso
##' \code{\link{summary.lmm}} for a summary of the model fit. \cr
##' \code{\link{model.tables.lmm}} for a data.frame containing estimates with their uncertainty. \cr
##' \code{\link{plot.lmm}} for a graphical display of the model fit or diagnostic plots. \cr
##' \code{\link{levels.lmm}} to display the reference level. \cr
##' \code{\link{anova.lmm}} for testing linear combinations of coefficients (F-test, multiple Wald tests) \cr
##' \code{\link{effects.lmm}} for evaluating average marginal or counterfactual effects \cr
##' \code{\link{sigma.lmm}} for extracting estimated residual variance-covariance matrices. \cr
##' \code{\link{residuals.lmm}} for extracting residuals or creating residual plots (e.g. qqplots). \cr
##' \code{\link{predict.lmm}} for evaluating mean and variance of the outcome conditional on covariates or other outcome values. \cr
##' \code{\link{ranef.lmm}} for evaluating random effects and variance components in random effects models.

##' @return an object of class \code{lmm} containing the estimated parameter values, the residuals, and relevant derivatives of the likelihood.
##'
##' @keywords models
##' @export
`lmm` <-
    function(object, data, repetition, structure, weights, 
             method.fit, df, type.information, trace, control) UseMethod("lmm")

## * lmm (examples)
##' @examples
##' #### 1- simulate data in the long format ####
##' set.seed(10)
##' dL <- sampleRem(100, n.times = 3, format = "long")
##' dL$X1 <- as.factor(dL$X1)
##' dL$X2 <- as.factor(dL$X2)
##' 
##' #### 2- fit Linear Mixed Model ####
##' eCS.lmm <- lmm(Y ~ X1 * X2 + X5, repetition = ~visit|id, structure = "CS", data = dL)
##' 
##' logLik(eCS.lmm) ## -670.9439
##' summary(eCS.lmm)
##'
##'
##' #### 3- estimates ####
##' ## reference level
##' levels(eCS.lmm)$reference
##' ## mean parameters
##' coef(eCS.lmm)
##' model.tables(eCS.lmm)
##' confint(eCS.lmm)
##'
##' ## all parameters
##' coef(eCS.lmm, effects = "all")
##' model.tables(eCS.lmm, effects = "all")
##' confint(eCS.lmm, effects = "all")
##'
##' ## variance-covariance structure
##' sigma(eCS.lmm)
##' 
##' #### 4- diagnostic plots ####
##' quantile(residuals(eCS.lmm))
##' quantile(residuals(eCS.lmm, type = "normalized"))
##'
##' \dontrun{
##' if(require(ggplot2)){
##'   ## investigate misspecification of the mean structure
##'   plot(eCS.lmm, type = "scatterplot")
##'   ## investigate misspecification of the variance structure
##'   plot(eCS.lmm, type = "scatterplot2")
##'   ## investigate misspecification of the correlation structure
##'   plot(eCS.lmm, type = "correlation")
##'   ## investigate misspecification of the residual distribution
##'   plot(eCS.lmm, type = "qqplot")
##' }
##' }
##' 
##' #### 5- statistical inference ####
##' anova(eCS.lmm) ## effect of each variable
##' anova(eCS.lmm, effects = "X11-X21=0") ## test specific coefficient
##' ## test several hypothese with adjustment for multiple comparisons
##' summary(anova(eCS.lmm, effects = c("X11=0","X21=0")))
##'
##' #### 6- prediction ####
##' ## conditional on covariates
##' newd <- dL[1:3,]
##' predict(eCS.lmm, newdata = newd, keep.data = TRUE)
##' ## conditional on covariates and outcome
##' newd <- dL[1:3,]
##' newd$Y[3] <- NA
##' predict(eCS.lmm, newdata = newd, type = "dynamic", keep.data = TRUE)
##'
##' #### 7- aggregated data (average over m replicates) ####
##' if(require(mvtnorm)){
##' Sigma1 <- diag(1,1,1); Sigma5 <- diag(1,5,5)
##' n <- 1000
##' dfW <- rbind(data.frame(id = 1:n, rep = 5, Y = rowMeans(rmvnorm(n, sigma = Sigma5))),
##'              data.frame(id = (n+1):(2*n), rep = 1, Y = rmvnorm(n, sigma = Sigma1)))
##'
##' ## incorrect uncertainty estimate when ignoring the averaging 
##' e.lmm0 <- lmm(Y~1, data = dfW, control = list(optimizer = "FS"))
##' model.tables(e.lmm0, effects = "all")## TRUE standard deviation is 1
##' 
##' ## 'usual' weighting, i.e., replicating the observation m times is not quite right
##' e.lmmW <- lmm(Y~1, data = dfW, weight = ~rep, control = list(optimizer = "FS"))
##' model.tables(e.lmmW, effects = "all")## TRUE standard deviation is 1
##' 
##' ## inverse 'usual' weighting is closer but still not right
##' dfW$repM1 <- 1/dfW$rep
##' e.lmmW2 <- lmm(Y~1, data = dfW, weight = ~repM1, control = list(optimizer = "FS"))
##' model.tables(e.lmmW2, effects = "all")## TRUE standard deviation is 1
##'
##' ## cluster-specific rescaling of the residual variance-covariance matrix is good
##' e.lmmG <- lmm(Y~1, data = dfW, weight=rep~1, control = list(optimizer = "FS"))
##' model.tables(e.lmmG, effects = "all") ## TRUE standard error is 1
##'
##' }
##' 

## * lmm.formula (code)
##' @rdname lmm
##' @export
lmm.formula <- function(object, data, repetition, structure, weights = NULL, 
                        method.fit = NULL, df = NULL, type.information = NULL, trace = NULL, control = NULL){

    name.out <- c("call", "args",
                  "data", "variables",
                  "index.na", "xfactor", "design", 
                  "opt",
                  "param", "logLik", "score", "vcov", "dVcov", "df",
                  "Omega", "residuals", "fitted")
    out <- stats::setNames(vector(mode = "list", length = length(name.out)), name.out)

    ## ** 0. extract call and default from package
    out$call <- match.call()

    options <- LMMstar.options()
    if(is.null(trace)){
        trace <- options$trace
    }else if(trace %in% 0:10 == FALSE){
        stop("Argument \'trace\' should be 0 (no progression displayed in the console) \n",
             "                             1 (display start and end of key steps in the console) \n",
             "                             2 or more (display the execution of the optimization in the console). \n")
    }

    ## handle the case where structure is defined as a function
    if(!missing(structure) && !is.character(structure) && !inherits(structure,"structure")){
        if(inherits(out$call$structure,"name")){ ## instead of a character
            structure <- deparse(out$call$structure)
        }else if(inherits(structure,"function")){ ## instead of a structure object
            structure <- do.call(structure, args = list(~1))
        }
    }

    ## ** 1. check and normalize user input
    if(trace>=1){cat("1. Check and normalize user input")}

    ## *** Check all arguments, initialize all arguments but data and structure
    if(trace>=2){cat("\n- normalize argument")}
    outArgs <- .lmmNormalizeArgs(formula = object, repetition = repetition, structure = structure, data = data, weights = weights, 
                                 method.fit = method.fit, df = df, type.information = type.information, trace = trace, control = control,
                                 options = options)    
    var.outcome <- outArgs$var.outcome
    if(trace>=2){cat("\n")}

    ## *** initialize data, e.g. add integer version of cluster/time/strata (XXcluster.indexXX, XXtime.indexXX, ...)
    if(trace>=2){cat("- normalize data")}    
    var.all <- c(var.outcome,outArgs$var.X,outArgs$var.cluster,outArgs$var.time,outArgs$var.strata,outArgs$ranef$var,outArgs$var.weights)
    if(!missing(structure) && inherits(structure,"structure")){
        var.all <- c(var.all, unlist(structure$name))
    }
    if(is.null(outArgs$ranef$crossed) && is.na(outArgs$var.cluster) && ("XXclusterXX" %in% names(data)) && all(!duplicated(data$XXclusterXX))){
        ## for mlmm: no cluster variable but still want to have distinct values over lmm
        initialize.cluster <- data$XXclusterXX
    }else{
        initialize.cluster <- outArgs$ranef$crossed
    }

    outData <- .lmmNormalizeData(as.data.frame(data)[unique(stats::na.omit(var.all))],
                                 var.outcome = var.outcome, 
                                 var.cluster = outArgs$var.cluster,
                                 var.time = outArgs$var.time,
                                 var.strata = outArgs$var.strata,                         
                                 droplevels = TRUE,
                                 initialize.cluster = initialize.cluster,
                                 initialize.time = setdiff(outArgs$ranef$vars, outArgs$var.cluster),
                                 na.rm = 0.5)
    out$data <- outData$data[c(intersect(names(data),names(outData$data)),setdiff(names(outData$data),names(data)))]
    
    var.cluster <- outData$var.cluster
    var.cluster.original <- attr(var.cluster,"original")
    var.time <- outData$var.time
    var.time.original <- attr(var.time,"original")
    var.strata <- outData$var.strata
    var.strata.original <- attr(var.strata,"original")
    index.na <- outData$index.na

    if(length(index.na)>0){
        data.NNA <- outData$data[-outData$index.na,,drop=FALSE]
        data.NNA$XXcluster.indexXX <- as.numeric(droplevels(data.NNA$XXclusterXX))
        data.NNA$XXtime.indexXX <- as.numeric(droplevels(data.NNA$XXtimeXX))
        data.NNA$XXstrata.indexXX <- as.numeric(droplevels(data.NNA$XXstrataXX))
    }else{
        data.NNA <- outData$data        
    }
    if(trace>=2){cat("\n")}

    ## *** identify cluster/time/strata
    ## cluster
    U.cluster <- levels(data.NNA$XXclusterXX) 
    if(length(var.cluster.original)==1 && any(!is.na(var.cluster.original)) && any(U.cluster %in% outData$data[[var.cluster.original]] == FALSE)){
        attr(U.cluster,"original") <- unique(outData$data[order(outData$data$XXcluster.indexXX),var.cluster.original])
    }
    n.cluster <- max(data.NNA$XXcluster.indexXX) ## may not match U.cluster in presence of missing values

    ## time
    U.time <- levels(data.NNA$XXtimeXX)
    if(length(var.time.original)>=1 && any(!is.na(var.time.original)) && any(U.time %in% outData$data[[var.time.original]] == FALSE)){
        attr(U.time,"original") <- unique(outData$data[order(outData$data$XXtime.indexXX),var.time.original,drop=FALSE])
    }
    n.time <- max(data.NNA$XXtime.indexXX) ## may not match U.time in presence of missing values

    ## strata
    U.strata <- levels(data.NNA$XXstrataXX)
    if(length(var.strata.original)>=1 && any(!is.na(var.strata.original)) && any(U.strata %in% outData$data[[var.strata.original]] == FALSE)){
        attr(U.strata,"original") <- unique(outData$data[order(outData$data$XXstrata.indexXX),var.strata.original,drop=FALSE])
    }
    n.strata <- max(data.NNA$XXstrata.indexXX) ## may not match U.strata in presence of missing values

    ## *** normalize cluster/time/strata
    if(trace>=2){cat("- normalize structure")}
    structure <- .lmmNormalizeStructure(structure = structure,
                                        data = data.NNA,
                                        ranef = outArgs$ranef,
                                        var.outcome = var.outcome,
                                        var.cluster = var.cluster,
                                        n.cluster = n.cluster,
                                        var.time = var.time,
                                        n.time = n.time,
                                        var.strata = var.strata)

    if(trace>=2){cat("\n")}

    ## *** store results
    object.formula <- list(mean = outArgs$formula,
                           mean.outcome = outArgs$formula.outcome,
                           mean.design = outArgs$formula.design,
                           var = structure$formula$var,
                           cor = structure$formula$cor)

    dfNNA.Ucluster <- data.NNA[!duplicated(data.NNA$XXclusterXX),c("XXclusterXX","XXcluster.indexXX")]
    cluster.matchNNA <- match(U.cluster,dfNNA.Ucluster$XXclusterXX)
    
    dfNNA.Utime <- data.NNA[!duplicated(data.NNA$XXtimeXX),c("XXtimeXX","XXtime.indexXX")]
    time.matchNNA <- match(U.time,dfNNA.Utime$XXtimeXX)

    dfNNA.Ustrata <- data.NNA[!duplicated(data.NNA$XXstrataXX),c("XXstrataXX","XXstrata.indexXX")]
    strata.matchNNA <- match(U.strata,dfNNA.Ustrata$XXstrataXX)

    out$index.na <- index.na

    out$variables <- data.frame(var = c(var.outcome,
                                        var.strata,
                                        var.time,
                                        var.cluster,
                                        outArgs$var.weights["likelihood"],
                                        outArgs$var.weights["Omega"]),
                                n = c(NA, length(U.strata), length(U.time), length(U.cluster), NA, NA),
                                original = c(TRUE, !is.na(attr(var.strata,"original")), !is.na(attr(var.time,"original")), !is.na(attr(var.cluster,"original")),
                                             !is.na(outArgs$var.weights["likelihood"]), !is.na(outArgs$var.weights["Omega"])),
                                levels = NA,
                                index = NA)

    out$variables$levels <- list(NULL, U.strata, U.time, U.cluster, NULL, NULL)
    out$variables$index <- list(NULL,
                                dfNNA.Ustrata$XXstrata.indexXX[strata.matchNNA],
                                dfNNA.Utime$XXtime.indexXX[time.matchNNA],
                                dfNNA.Ucluster$XXcluster.indexXX[cluster.matchNNA],
                                NULL,
                                NULL)
    rownames(out$variables) <- c("outcome","strata","time","cluster","weight.likelihood","weight.Omega")
    
    if(trace>=1){cat("\n")}

    ## ** 2. Design matrix and precomputation
    if(trace>=1){cat("2. Design matrix \n")}

    ## *** update transformation and precompute moments
    if(inherits(structure,"CUSTOM")){
        if((is.null(structure$d2FCT.sigma) || is.null(structure$d2FCT.rho)) && (outArgs$df || outArgs$method.fit=="REML" || outArgs$type.information=="observed")){
            ## need second derivative but transformation based on dJacobian not implemented!
            control$transform.sigma <- "none"
            control$transform.k <- "none"
            control$transform.rho <- "none"
        }
    }

    ## *** design matrix
    out$design <- .model.matrix.lmm(formula.mean = object.formula$mean.design,
                                    structure = structure,
                                    data = data.NNA, var.outcome = var.outcome, var.weights = outArgs$var.weights,
                                    drop.X = options$drop.X,
                                    options = options,
                                    df = outArgs$df)
    attr(out$design$mean,"formula") <- object

    ## *** update xfactor according to factors used in the vcov structure
    ## NOTE: use model.frame to handline splines in the formula
    out$xfactor <- c(list(mean = stats::.getXlevels(stats::terms(object.formula$mean.design),
                                                    stats::model.frame(object.formula$mean.design,data.NNA))),
                     out$design$vcov$xfactor)
    out$design$vcov$xfactor <- NULL
    
    if(trace>=1){cat("\n")}

    ## ** 3. Estimate model parameters
    if(trace>=1){cat("3. Estimate model parameters")}

    valid.control <- c("init","optimizer", names(options$param.optimizer),"transform.sigma","transform.k","transform.rho","trace")
    if(any(names(outArgs$control) %in% valid.control  == FALSE)){
        stop("Incorrect elements in argument \'control\': \"",paste(names(outArgs$control)[names(outArgs$control) %in% valid.control  == FALSE], collapse = "\" \""),"\". \n",
             "Valid elements: \"",paste(valid.control, collapse = "\" \""),"\".\n")
    }
    if(identical(outArgs$control$init,"lmer")){
        outArgs$control$init <- .initializeLMER(formula = object.formula$mean, structure = out$design$vcov, data = data.NNA,
                                                param = out$design$param, method.fit = outArgs$method.fit, weights = out$design$weights)
    }else if(inherits(out$design$vcov,"CUSTOM")){
        init.Omega <- .calc_Omega(out$design$vcov, param = c(out$design$vcov$init.sigma,out$design$vcov$init.rho), simplify = TRUE)
        outArgs$control$init <- init.Omega[[which.max(out$design$vcov$Upattern$n.time)]]
    }
    outArgs$control[setdiff(names(options$param.optimizer),names(outArgs$control))] <- options$param.optimizer[setdiff(names(options$param.optimizer),names(outArgs$control))]
    if(is.null(outArgs$control$transform.sigma)){
        outArgs$control$transform.sigma <- options$transform.sigma
    }
    if(is.null(outArgs$control$transform.k)){
        outArgs$control$transform.k <- options$transform.k
    }
    if(is.null(outArgs$control$transform.rho)){
        outArgs$control$transform.rho <- options$transform.rho
    }

    if(trace>0){
        if(outArgs$control$trace>0){cat("\n")}
        if(outArgs$control$trace>1){cat("\n")}
    }

    ## [[""]] instead of $ to avoid partial matching, i.e., confusion between init and init.cor
    outOptim <- .optim.lmm(Y = data.NNA[[var.outcome]], design = out$design, n.time = length(U.time), method.fit = outArgs$method.fit, ## use expected information
                           transform.sigma = outArgs$control$transform.sigma, transform.k = outArgs$control$transform.k, transform.rho = outArgs$control$transform.rho,
                           optimizer = outArgs$control[["optimizer"]], init = outArgs$control[["init"]], n.iter = outArgs$control[["n.iter"]], n.backtracking = outArgs$control[["n.backtracking"]],
                           tol.score = outArgs$control[["tol.score"]], tol.param = outArgs$control[["tol.param"]], init.cor = outArgs$control[["init.cor"]], trace = outArgs$control[["trace"]])

    ## NOTE: estimate and previous.estimate are on the transformed scale
    out$opt <- outOptim[c("estimate","previous.estimate","logLik","previous.logLik","score","n.iter","cv")] 
    if((trace==0 && outArgs$control$trace>0)){
        cat("\n")
    }
    if(!is.na(out$opt$cv) && out$opt$cv<=0){
        warning("Convergence issue: no stable solution has been found. \n")
    }
    out$param <- outOptim$estimate.originalScale
    out$args <- cbind(data.frame(method.fit = outArgs$method.fit,
                                 type.information = outArgs$type.information,
                                 df = outArgs$df),
                      as.data.frame(outArgs$control))
    out$args$sep <- list(options$sep[c("lp","pattern")])
    if(trace>=1){cat("\n")}

    ## ** 4. Compute likelihood derivatives
    if(trace>=1){cat("4. Compute likelihood derivatives \n")}

    outMoments <- .moments.lmm(value = stats::setNames(out$opt$estimate, names(out$param)), Y = data.NNA[[var.outcome]], design = out$design,
                               precompute.weights = outOptim$precompute.weights, precompute.XX = outOptim$precompute.XX, precompute.XY = outOptim$precompute.XY, pair.vcov = outOptim$pair.vcov,
                               method.fit = outArgs$method.fit, type.information = outArgs$type.information, 
                               transform.sigma = outArgs$control$transform.sigma, transform.k = outArgs$control$transform.k, transform.rho = outArgs$control$transform.rho,
                               updateGLS = FALSE, logLik = TRUE, score = TRUE, information = FALSE, vcov = TRUE, df = outArgs$df, indiv = FALSE,
                               effects = c("mean","variance","correlation"), robust = FALSE,
                               trace = trace>=2, method.numDeriv = options$method.numDeriv, transform.names = FALSE)

    out[names(outMoments)] <- outMoments
    out$fitted <- out$fitted[,1]
    out$residuals <- out$residuals[,1]
    if(trace>=1){cat("\n")}

    ## ** 5. convert to lmm and export
    class(out) <- "lmm"
    return(out)
}

## * lmm.Wald_lmm (code)
##' @export
lmm.Wald_lmm <- function(object, data, repetition, structure, weights, 
                         method.fit, df, type.information, trace, control){

    if(inherits(object$model,"lmm")){
        out <- object$model
    }else{ ## otherwise look in different environments
        out <- try(eval(object$call[["object"]]), silent = TRUE)
        if(inherits(out,"try-error")){
            for(iE in 1:sys.nframe()){
                out <- try(eval(object$call[["object"]], envir = sys.frame(iE)),silent = TRUE)
                if(!inherits(out,"try-error")){break}
            }
            if(inherits(out,"try-error")){
                cat("Could not retrieve the lmm object. \n",
                    "Consider setting the argument \'simplify\' to FALSE when calling anova to export the lmm. \n",
                    "Original error message: ",out)
            }
        }
    }
    
    ## ** export
    return(out)
}

## * lmm.rbindWald_lmm (code)
##' @export
lmm.rbindWald_lmm <- function(object, data, repetition, structure, weights, 
                              method.fit, df, type.information, trace, control){

    if(is.list(object$model)){
        out <- object$model
    }else{ ## otherwise look in different environments
        out <- try(lapply(object$call[setdiff(names(object$call),"rbind")], function(iO){eval(iO[["object"]])}), silent = TRUE)
        if(inherits(out,"try-error")){
            for(iE in 1:sys.nframe()){
                out <- try(lapply(object$call[setdiff(names(object$call),"rbind")], function(iO){eval(iO[["object"]], envir = sys.frame(iE))}), silent = TRUE)
                if(!inherits(out,"try-error")){break}
            }
            if(inherits(out,"try-error")){
                cat("Could not retrieve the lmm object. \n",
                    "Consider setting the argument \'simplify\' to FALSE when calling anova to export the lmm. \n",
                    "Original error message: ",out)
            }
        }
    }
    
    ## ** export
    return(out)
}

## * lmm.mlmm (code)
##' @export
lmm.mlmm <- lmm.rbindWald_lmm

## * lmm.partialCor (code)
##' @export
lmm.partialCor <- function(object, data, repetition, structure, weights, 
                           method.fit, df, type.information, trace, control){

    out <- attr(object,"lmm")
    if(inherits(out,"lmm")){
        return(out)
    }else{ ## attr(object,"lmm") is an mlmm object
        return(lmm(out))
    }
    
}

## * .lmmNormalizeArgs 
##' @description Normalize all arguments for lmm
##' @noRd
.lmmNormalizeArgs <- function(formula, repetition, structure, data, weights, 
                              method.fit, df, type.information, trace, control,
                              options){

    ## ** data
    if(!inherits(data,"data.frame")){
        stop("Argument \'data\' should be a \"data.frame\" or inherits from this class. \n")
    }

    ## ** formula
    detail.formula <- formula2var(formula, name.argument = "formula", suggestion = "Something like Y ~ X. \n")
    formula <- detail.formula$formula$regressor ## remove possible random effects

    ## extract variable names
    var.all_meanformula <- detail.formula$vars$all 
    var.X <- detail.formula$vars$regressor
    var.outcome <- detail.formula$vars$response

    ## extract random effects
    if(detail.formula$special=="ranef"){
        if(length(detail.formula$vars$time)>0){
            stop("Incorrect argument \'formula\', \n",
                 "Current version can only handle random intercepts (i.e. no covariates in random effects). \n")
        }
        detail.ranef <- detail.formula$ranef
    }else if(!missing(structure) && inherits(structure,"RE")){
        detail.ranef <- structure$ranef
    }else{
        detail.ranef <- NULL
    }

    ## check
    if(detail.formula$special == "repetition"){
        stop("Random effects in argument \'formula\' should be wrapped into parentheses. \n",
             "Something like Y ~ X1 + (1|id). Otherwise consider using argument \'repetition\'. \n",
             sep = "")
    }
    if(any(var.all_meanformula %in% names(data) == FALSE)){
        invalid <- var.all_meanformula[var.all_meanformula %in% names(data) == FALSE]
        stop("Argument \'formula\' is inconsistent with argument \'data\'. \n",
             "Variable(s) \"",paste(invalid, collapse = "\" \""),"\" could not be found in the dataset. \n",
             sep = "")
    }
    if(length(var.outcome)!=1){
        stop("Argument \'formula\' must be contain exactly one outcome variable \n")
    }
    if(any(grepl("Intercept",var.X)) ||any(grepl("(Intercept)",var.X))){
        stop("Argument \'formula\' should not contain a variable called \"Intercept\" or \"(Intercept)\". \n")
    }
    if(any(grepl(":",var.X,fixed=TRUE))){
        stop("Argument \'formula\' should not contain a variable whose name contains \":\". \n")
    }
    if(any(colSums(!is.na(data[var.X]))==0)){
        stop("Column(s) \"",
             paste(var.X[colSums(!is.na(data[var.X]))==0], collapse = "\", \""),
             "\" only contains NA values. \n")
    }

    ## check non-indentifiability: constant values in columns used to define model parameters
    if(!missing(structure) && inherits(structure,"structure")){
        var.XX <- stats::na.omit(c(var.X,structure$name$variance[[1]],structure$name$correlation[[1]]))
    }else{
        var.XX <- var.X
    }
    test.duplicate <- sapply(var.XX, function(iX){all(na.omit(data[[iX]])==na.omit(data[[iX]])[1])})    
    if(any(test.duplicate)){
        col.duplicate <- names(test.duplicate)[which(test.duplicate)]
        val.duplicate <- sapply(col.duplicate, function(iX){na.omit(data[[iX]])[1]})
        stop("Column(s) \"",
             paste(col.duplicate, collapse = "\", \""),
             "\" in data contains a single value: ",paste(val.duplicate, collapse = "\", \""),". \n")
    }    
    
    ## ** structure
    missing.structure <- missing(structure) || is.null(structure)
    if(!missing.structure){
        if(inherits(structure,"character")){
            if(detail.formula$special=="ranef" && !identical(structure,"RE")){
                stop("When random effects are specified in the argument \'formula\', argument \'structure\' must be \"RE\". \n")
            }
        }else if(inherits(structure,"structure")){
            if(detail.formula$special=="ranef" && !inherits(structure,"RE")){
                stop("When random effects are specified in the argument \'formula\', argument \'structure\' must be \"RE\". \n")
            }
            if(detail.formula$special=="ranef" && !is.na(structure$name$cor)){
                stop("When random effects are specified in the argument \'formula\', argument \'structure\' should not specify the correlation structure. \n")
            }
            if(detail.formula$special=="ranef" && !is.na(structure$name$strata) && any(detail.formula$ranef$vars %in% structure$name$strata)){
                stop("Strata variable in argument \'structure\' should not correspond to any random effect from argument \'formula\'. \n")
            }
            if(!identical(structure$name$cluster, NA) && structure$name$cluster %in% names(data) == FALSE){
                stop("Cluster variable in structure inconsistent with argument \'data\'. \n",
                     "Variable \"",structure$name$cluster,"\" could not be found in argument \'data\'. \n",
                     sep = "")
            }
            if(!identical(structure$name$time, NA) && structure$name$time %in% names(data) == FALSE){
                stop("Time variable in structure inconsistent with argument \'data\'. \n",
                     "Variable \"",structure$name$time,"\" could not be found in argument \'data\'. \n",
                     sep = "")
            }
            if(!identical(structure$name$strata, NA) && structure$name$strata %in% names(data) == FALSE){
                stop("Strata variable in structure inconsistent with argument \'data\'. \n",
                     "Variable \"",structure$name$strata,"\" could not be found in argument \'data\'. \n",
                     sep = "")
            }
            if(!identical(structure$name$var[[1]], NA) && any(structure$name$var[[1]] %in% names(data) == FALSE)){
                invalid <- structure$name$var[[1]][structure$name$var[[1]] %in% names(data) == FALSE]
                stop("Variance structure inconsistent with argument \'data\'. \n",
                     "Variable(s) \"",paste(invalid, collapse = "\" \""),"\" could not be found in argument \'data\'. \n",
                     sep = "")
            }
            if(!identical(structure$name$cor[[1]], NA) && any(structure$name$cor[[1]] %in% names(data) == FALSE)){
                invalid <- structure$name$cor[[1]][structure$name$cor[[1]] %in% names(data) == FALSE]
                stop("Correlation structure inconsistent with argument \'data\'. \n",
                     "Variable(s) \"",paste(invalid, collapse = "\" \""),"\" could not be found in argument \'data\'. \n",
                     sep = "")
            }
            
        }else{
            stop("Argument \'structure\' must be a character or a structure object. \n")
        }
    }

    ## ** repetition
    if(!missing(repetition) && inherits(try(repetition,silent=TRUE),"try-error")){ ## handle typical user mis-communication
        stop("Could not evaluate argument \'repetition\': maybe the symbol \'~\' is missing. \n",
             try(repetition,silent=TRUE))
    }

    missing.repetition <- missing(repetition) || is.null(repetition)
    if(missing.repetition){

        if(detail.formula$special=="ranef"){
            if(detail.ranef$crossed){            
                var.cluster <- NA
                var.time <- detail.ranef$cluster
            }else{
                var.cluster <- detail.ranef$cluster
                var.time <- NA
            }
            if(!missing.structure && inherits(structure,"structure")){
                var.strata <- structure$name$strata
                if(is.na(var.cluster) && !is.na(structure$name$cluster)){
                    var.cluster <- structure$name$cluster
                }else if(!is.na(var.cluster) && !is.na(structure$name$cluster) && !identical(as.character(var.cluster)==as.character(structure$name$cluster))){
                    stop("Inconsistency between the cluster defined via the \'structure\' and the \'formula\' argument. \n",
                         "\"",paste(structure$name$cluster, collapse = "\" \""),"\" vs. \"",paste(var.cluster, collapse = "\" \""),"\" \n")
                }
                if(is.na(var.time) && !is.na(structure$name$time)){
                    var.time <- structure$name$time
                }else if(!is.na(var.time) && !is.na(structure$name$time) && !identical(as.character(var.time)==as.character(structure$name$time))){
                    stop("Inconsistency between the time defined via the \'structure\' and the \'formula\' argument. \n",
                         "\"",paste(structure$name$time, collapse = "\" \""),"\" vs. \"",paste(var.time, collapse = "\" \""),"\" \n")
                }
            }else{
                var.strata <- NA
            }
        }else if(!missing.structure && inherits(structure,"structure")){
            var.cluster <- structure$name$cluster
            var.time <- structure$name$time
            var.strata <- structure$name$strata
        }else{
            var.cluster <- NA
            var.time <- NA
            var.strata <- NA
        }

    }else if(!missing.repetition){
        detail.repetition <- formula2var(repetition, name.argument = "repetition", suggestion = "Something like: ~ time or ~ time|cluster. \n")
        if(detail.repetition$special=="ranef"){
            stop("Incorrect specification of argument \'repetition\'. \n",
                 "Should be something like: ~ time or ~ time|cluster. \n")
        }
        if(any(detail.repetition$vars$all %in% names(data) == FALSE)){
            invalid <- detail.repetition$vars$all[detail.repetition$vars$all %in% names(data) == FALSE]
            if(identical(invalid,"repetition")){
                stop("Argument \'repetition\' is inconsistent with argument \'data\'. \n",
                     "A variable \"repetition\" is used in the \'repetition\' argument, but that may be due to a missing \"=\" sign. \n",
                     sep = "")
            }else{
                stop("Argument \'repetition\' is inconsistent with argument \'data\'. \n",
                     "Variable",if(length(invalid)>1){"s"}," \"",paste(invalid, collapse = "\", \""),"\" could not be found in the dataset. \n",
                     sep = "")
            }
        }
        if(detail.repetition$special == "repetition"){
            var.cluster <- detail.repetition$var$cluster
            var.time <- detail.repetition$var$time
        }else if(detail.repetition$special=="none"){            
            var.cluster <- NA
            var.time <- detail.repetition$var$regressor
        }
        if(!is.null(detail.repetition$var$response)){
            var.strata <- detail.repetition$var$response
        }else{
            var.strata <- NA
        }
        
        ## compatibility structure/repetition
        if(!missing.structure && inherits(structure,"structure")){
            if(!is.na(structure$name$cluster)){
                if(!is.na(var.cluster) && !identical(as.character(structure$name$cluster),as.character(detail.repetition$var$cluster))){
                    stop("Inconsistency between the cluster defined via the \'structure\' and the \'repetition\' argument. \n",
                         "\"",paste(structure$name$cluster, collapse = "\" \""),"\" vs. \"",paste(detail.repetition$var$cluster, collapse = "\" \""),"\" \n")
                }else if(is.na(var.cluster)){
                    var.cluster <- structure$name$cluster
                }
            }
            if(!is.na(structure$name$time)){
                if(!is.na(var.time) && !identical(as.character(structure$name$time),as.character(detail.repetition$var$time))){
                    stop("Inconsistency between the time defined via the \'structure\' and the \'repetition\' argument. \n",
                         "\"",paste(structure$name$time, collapse = "\" \""),"\" vs. \"",paste(detail.repetition$var$time, collapse = "\" \""),"\" \n")
                }else if(is.na(var.time)){
                    var.time <- structure$name$time
                }
            }
            if(!is.na(structure$name$strata)){
                if(!is.na(var.strata) && !identical(as.character(structure$name$strata),as.character(detail.repetition$vars$response))){
                    stop("Inconsistency between the strata defined via the \'structure\' and the \'repetition\' argument. \n",
                         "\"",paste(structure$name$strata, collapse = "\", \""),"\" vs. \"",paste(detail.repetition$vars$response, collapse = "\", \""),"\" \n")
                }else if(is.na(var.strata)){
                    var.strata <- structure$name$strata
                }
            }
            ## Covariates from certain structures contains missing time variables
            test.timecluster <- length(var.time)==1 && !is.na(var.time) && length(var.cluster)==1 && !is.na(var.cluster)
            test.structure <- !inherits(structure,"CUSTOM") & !inherits(structure,"ID")
            if(test.timecluster && test.structure && identical(structure$name$var,structure$name$cor) && length(structure$name$var[[1]]==1) && !identical(structure$name$var[[1]], var.time)){
                if(is.factor(data[[var.cluster]])){ ## var.cluster may or may not be a factor at this point
                    ## use droplevels in case the cluster variable contains empty levels --> leads to NA in the tapply
                    test.duplicate <- tapply(data[[var.time]],droplevels(data[[var.cluster]]), function(iVec){any(duplicated(iVec))})
                }else{
                    test.duplicate <- tapply(data[[var.time]],data[[var.cluster]], function(iVec){any(duplicated(iVec))})
                }
                if(any(test.duplicate)){
                    var.time <- c(structure$name$var[[1]], var.time)
                }                
            }
        }
    }

    ## ** weights
    if(!is.null(weights)){
        if(is.character(weights)){
            var.weights <- weights
            if(length(var.weights)==1){
                var.weights <- c(var.weights, NA)
            }else if(length(var.weights)!=2){
                stop("Argument \'weights\' should be NULL or refer to at most two variables. \n")
            }
        }else if(inherits(weights,"formula")){
            var.weights.right <- all.vars(stats::delete.response(stats::terms(weights)))
            var.weights.left <- setdiff(all.vars(weights), var.weights.right)

            if(length(var.weights.left)>1){
                stop("Argument \'weights\' should have at most one variable on the left hand side to weight the residual variance-covariance matrix. \n")
            }                
            if(length(var.weights.right)>1){
                stop("Argument \'weights\' should have at most one variable on the right hand side to weight the log-likelihood. \n")
            }
            var.weights <- c(c(var.weights.right,NA)[1], c(var.weights.left,NA)[1])
        }else {
            stop("Argument \'weights\' should be a character or a formula. \n")
        }
        names(var.weights) <- c("likelihood","Omega")

        if(any(!is.na(var.weights))){
            if(any(stats::na.omit(var.weights) %in% names(data)==FALSE)){
                stop("Argument \'weights\' is inconsistent with argument \'data\'. \n",
                     "Variable \"",paste(setdiff(stats::na.omit(var.weights),names(data)), collapse = "\", \""),"\" could not be found in the dataset. \n",
                     sep = "")
            }
            if(any(sapply(stats::na.omit(var.weights), function(iVar){any(data[[iVar]]<=0)}))){
                stop("Argument \'weights\' should take strictly positive values. \n")
            }
            if(!is.na(var.cluster) && !is.na(var.cluster[1])){
                if(max(tapply(data[[var.cluster[1]]], data[[var.cluster]], function(iW){sum(!duplicated(iW))}))>1){
                    stop("Invalid argument \'weights\': values should be constant within clusters. \n")
                }
            }
        }
    }else{
        var.weights <- c(likelihood = as.character(NA), Omega = as.character(NA))
    }

    ## ** method.fit
    if(is.null(method.fit)){
        if(length(var.X)==0 && detail.formula$terms$intercept == FALSE){
            method.fit <- "ML"
        }else{
            method.fit <- options$method.fit
        }
    }else{
        method.fit <- match.arg(method.fit, choices = c("ML","REML"))
        if(length(var.X)==0 && detail.formula$terms$intercept == FALSE && method.fit == "REML"){
            message("Revert back to ML estimation as there is no mean structure. \n")
            method.fit <- "ML"
        }
    }

    ## ** degrees-of-freedom
    if(is.null(df)){
        df <- options$df
    }
    if(df %in% c("analytic","numeric")){
        df.save <- df
        df <- TRUE
        attr(df,"method") <- df.save
    }else if(is.logical(df)){
        attr(df,"method") <- "analytic"
    }else{
        stop("Argument \'df\' must be of type logical or \"analytic\" or \"numeric\". \n")        
    }
    
    ## ** type of information
    if(is.null(type.information)){
        type.information <- options$type.information
    }else{
        type.information <- match.arg(type.information, c("expected","observed"))
    }

    ## ** control
    if(is.null(control$optimizer)){
        control$optimizer <- options$optimizer
    }else{
        optimx.method <- c("BFGS", "CG", "Nelder-Mead", "nlminb", "bobyqa")
        control$optimizer <- match.arg(control$optimizer, c("FS",optimx.method)) ## FS = fisher scoring
    }
    if(is.null(control$trace)){
        control$trace <- trace-1
    }else{
    }
    if(!is.null(control$init.cor)){
        if(is.numeric(control$init.cor)){
            if(control$init.cor %in% 1:2 == FALSE){
                stop("Element \"init.cor\" in argument \'control\' should either be 1 (i.e. \"average\") or 2 (i.e. \"overall\"). \n")
            }
        }else{
            if(is.factor(control$init.cor)){
                control$init.cor["init.cor"] <- as.character(control$init.cor["init.cor"])
            }
            if(control$init.cor %in% c("average","overall") == FALSE){
                stop("Element \"init.cor\" in argument \'control\' should either be \"average\" or \"overall\". \n")
            }
            control$init.cor <- as.numeric(factor(control$init.cor, levels = c("average","overall")))
        }
    }
    
    ## ** export
    return(list(formula = formula, formula.outcome = stats::update(formula,.~1), formula.design = detail.formula$formula$design, ranef = detail.ranef,
                var.outcome = var.outcome, var.X = var.X, var.cluster = var.cluster, var.time = var.time, var.strata = var.strata, var.weights = var.weights,
                method.fit = method.fit,
                df = df,
                type.information = type.information,
                control = control))

}

## * .lmmNormalizeData
##' @description Normalize data argument for lmm
##'
##' @param droplevels [logical] should un-used levels in cluster/time/strata be removed?
##' @param initalize.cluster [logical] when the cluster variable is NA/NULL,
##' should a different cluster per observation be used (0) or the same cluster for all observations (1)
##' @param initalize.time [logical] when the time variable is NA/NULL, ##' how should the observations be ordered
##' @param na.rm [logical] should row containing missing values be removed from the design matrix?
##' If strictly between 0 and 1, do not subset the dataset but output the index of rows to remove and set the indexes (cluster, time, strata) to NA in those rows.
##'
##' @details Argument \code{var.outcome} is NA when the function is called by \code{model.matrix.lmm}
##' 
##' @noRd
.lmmNormalizeData <- function(data,
                              var.outcome, 
                              var.cluster, var.time, var.strata, droplevels,
                              initialize.cluster, initialize.time, na.rm){

    ## ** normalize
    if(length(var.outcome)==0){var.outcome <- NA}
    if(length(var.cluster)==0){var.cluster <- NA}
    if(length(var.time)==0){var.time <- NA}
    if(length(var.strata)==0){var.strata <- NA}

    out <- list(var.cluster = var.cluster,
                var.time = var.time,
                var.strata = var.strata)

    if(is.list(droplevels)){
        refLevel.strata <- droplevels$strata
        refLevel.time <- droplevels$time
        droplevels <- TRUE
    }else{
        refLevel.strata <- NULL
        refLevel.time <- NULL
    }

    ## ** test
    names.data <- names(data)
    if(NROW(data)==0){
        stop("Argument \'data\' has 0 rows. \n")
    }
    if("XXindexXX" %in% names.data){
        stop("Argument \'data\' should not contain a column named \"XXindexXX\" as this name is used internally by the lmm function. \n")
    }
    if("XXtimeXX" %in% names.data){
        stop("Argument \'data\' should not contain a column named \"XXtimeXX\" as this name is used internally by the lmm function. \n")
    }
    if("XXtime.indexXX" %in% names.data){
        stop("Argument \'data\' should not contain a column named \"XXtime.indexXX\" as this name is used internally by the lmm function. \n")
    }
    if("XXclusterXX" %in% names.data){
        stop("Argument \'data\' should not contain a column named \"XXclusterXX\" as this name is used internally by the lmm function. \n")
    }
    if("XXcluster.indexXX" %in% names.data){
        stop("Argument \'data\' should not contain a column named \"XXcluster.indexXX\" as this name is used internally by the lmm function. \n")
    }
    if("XXstrataXX" %in% names.data){
        stop("Argument \'data\' should not contain a column named \"XXstrataXX\" as this name is used internally by the lmm function. \n")
    }
    if("XXstrata.indexXX" %in% names.data){
        stop("Argument \'data\' should not contain a column named \"XXstrata.indexXX\" as this name is used internally by the lmm function. \n")
    }
 
    if(length(var.cluster)>1){
        stop("Incorrect specification of argument \'repetition\': too many cluster variables. \n",
             "There should be exactly one variable after the grouping symbol (|), something like: ~ time|cluster or strata ~ time|cluster. \n", sep = "")
    }
    if(any(!is.na(var.cluster)) && any(var.cluster %in% names.data == FALSE)){
        stop("Argument \'repetition\' is inconsistent with argument \'data\'. \n",
             "Could not find column \"",paste(var.cluster, collapse = "\" \""),"\" indicating the cluster in argument \'data\'. \n", sep="")
    }
    if(any(!is.na(var.cluster)) && any(is.na(data[[var.cluster]]))){
        stop("The cluster variable (here ",var.cluster,") should not contain any missing value. \n")
    }
    if(any(!is.na(var.time)) && any(var.time %in% names.data == FALSE)){
        stop("Argument \'repetition\' is inconsistent with argument \'data\'. \n",
             "Could not find column \"",paste(var.time, collapse = "\" \""),"\" indicating the time in argument \'data\'. \n", sep="")
    }
    if(any(!is.na(var.time)) && any(sapply(var.time, function(iVar){sum(is.na(data[[iVar]]))})>0)){
        stop("The repetition variable (here ",paste(var.time, collapse=", "),") should not contain any missing value. \n")
    }
    if(length(var.strata)>1){
        stop("Incorrect specification of argument \'structure\': too many strata variables. \n",
             "There should be at most one strata variable. \n", sep = "")
    }
    if(any(!is.na(var.strata)) && any(var.strata %in% names.data == FALSE)){
        stop("Argument \'structure\' is inconsistent with argument \'data\'. \n",
             "Could not find column \"",paste(var.strata, collapse = "\" \""),"\" indicating the strata in argument \'data\'. \n",sep="")
    }

    ## ** convert logical into factor
    test.logical <- sapply(data,is.logical)
    if(any(test.logical)){ ## avoid an error when computing partial residuals since the formula interface treat logical as factor 
        data[test.logical] <- lapply(data[test.logical], as.factor)
    }
    
    ## ** index
    data$XXindexXX <- 1:NROW(data)

    ## ** outcome
    ## handle a possible transformation of the outcome
    ## (model.frame excludes NAs - this is avoided by removing NAs before hand)
    ## if(!is.na(var.outcome)){
    ##     indexY.NNA <- which(!is.na(data[[var.outcome]]))
    ##     data[indexY.NNA,var.outcome] <- stats::model.response(stats::model.frame(formula.outcome, data[indexY.NNA,,drop=FALSE]))
    ## }

    ## ** cluster
    if(is.na(var.cluster)){
        if(!is.null(initialize.cluster) && length(initialize.cluster)==NROW(data)){
            data$XXclusterXX <- as.factor(initialize.cluster)
        }else if(!is.null(initialize.cluster)  && initialize.cluster==1){
            if(any(duplicated(data[,var.time]))){
                stop("Incorrect specification of argument \'repetition\': missing cluster variable. \n",
                     "Cannot guess the cluster variable with non-unique levels for the cross random effects. \n")
            }
            data$XXclusterXX <- as.factor("1")
        }else{
            data$XXclusterXX <- addLeading0(1:NROW(data), as.factor = TRUE, code = attr(var.cluster,"code"))
        }
        out$var.cluster <- "XXclusterXX"
        attr(out$var.cluster, "original") <- NA
    }else{
        if(is.factor(data[[var.cluster]])){
            if(droplevels){
                data$XXclusterXX <- droplevels(data[[var.cluster]])
            }else{
                data$XXclusterXX <- data[[var.cluster]]
            }
        }else if(is.numeric(data[[var.cluster]]) && all(data[[var.cluster]] %% 1 == 0)){
            data$XXclusterXX <- addLeading0(data[[var.cluster]], as.factor = TRUE, code = attr(var.cluster,"code"))
        }else{
            data$XXclusterXX <- factor(data[[var.cluster]], levels = sort(unique(data[[var.cluster]])))
        }
        attr(out$var.cluster, "original") <- var.cluster
    }

    ## ** time
    if(length(var.time)>1){
        ## create new variable summarizing all variables
        data$XXtimeXX <- nlme::collapse(lapply(var.time, function(iX){as.factor(data[[iX]])}), as.factor = is.null(refLevel.time))
        out$var.time <- "XXtimeXX"
        attr(out$var.time, "original") <- var.time     
    }else if(is.na(var.time)){
        if(length(initialize.time)==0){
            iSplit <- do.call(rbind,by(data, data$XXclusterXX, FUN = function(iDF){cbind(XXindexXX = iDF$XXindexXX, XXtimeXX = 1:NROW(iDF))}))
        }else{ ## re-order dataset according to variables defining the variance-covariance pattern to minimize the number of patterns
            iSplit <- do.call(rbind,by(data, data$XXclusterXX, FUN = function(iDF){ ## iDF <- data[data$XXclusterXX==data$XXclusterXX[1],]
                iOrder <- do.call(order,iDF[initialize.time])
                cbind(XXindexXX = iDF[iOrder,"XXindexXX"], XXtimeXX = 1:NROW(iDF))
            }))
        }
        data[iSplit[,"XXindexXX"],"XXtimeXX"] <- addLeading0(iSplit[,"XXtimeXX"], as.factor = TRUE, code = attr(var.time,"code"))
        
        out$var.time <- "XXtimeXX"
        attr(out$var.time, "original") <- NA
    }else{
        if(is.factor(data[[var.time]])){            
            if(droplevels){
                data$XXtimeXX <- droplevels(data[[var.time]])
            }else{
                data$XXtimeXX <- data[[var.time]]
            }
        }else if(is.numeric(data[[var.time]])){
            if(all(data[[var.time]]>=0) && all(data[[var.time]] %% 1 == 0)){
                data$XXtimeXX <- addLeading0(data[[var.time]], as.factor = TRUE, code = attr(var.time,"code"))
            }else{
                data$XXtimeXX <- factor(data[[var.time]], levels = unique(sort(data[[var.time]])))
            }
        }else{
            data$XXtimeXX <- factor(data[[var.time]], levels = sort(unique(data[[var.time]])))
        }
        attr(out$var.time, "original") <- var.time
    }
    if(!is.null(refLevel.time)){  ## from model.matrix to restaure levels used when fitting the lmm
        data$XXtimeXX <- factor(data$XXtimeXX, refLevel.time)
    }

    ## ** strata
    if(is.na(var.strata)){
        data$XXstrataXX <- factor(1)

        out$var.strata <- "XXstrata.indexXX"
        attr(out$var.strata, "original") <- NA
    }else{
        if(is.factor(data[[var.strata]])){
            if(droplevels){
                data$XXstrataXX <- droplevels(data[[var.strata]])
            }else{
                data$XXstrataXX <- data[[var.strata]]
            }
        }else if(is.numeric(data[[var.strata]]) && all(data[[var.strata]] %% 1 == 0)){
            data$XXstrataXX <- addLeading0(data[[var.strata]], as.factor = TRUE, code = attr(var.strata,"code"))
        }else{
            data$XXstrataXX <- factor(data[[var.strata]], levels = sort(unique(data[[var.strata]])))
        }
        attr(out$var.strata, "original") <- var.strata
    }
    if(!is.null(refLevel.strata)){ ## from model.matrix to restaure levels used when fitting the lmm
        data$XXstrataXX <- factor(data$XXstrataXX, refLevel.strata)
    }

    ## ** indicators
    data$XXcluster.indexXX <- as.numeric(data$XXclusterXX)
    data$XXtime.indexXX <- as.numeric(data$XXtimeXX)
    data$XXstrata.indexXX <- as.numeric(data$XXstrataXX)

    ## ** check distinct time and unique strata values within clusters
    n.cluster <- max(data$XXcluster.indexXX)
    n.time <- max(data$XXtime.indexXX)
    n.strata <- max(data$XXstrata.indexXX)
    if(n.cluster >= n.time){
        test.duplicated <- tapply(data$XXcluster.indexXX, data$XXtime.indexXX, function(iT){any(duplicated(iT))})
    }else{
        test.duplicated <- tapply(data$XXtime.indexXX, data$XXcluster.indexXX, function(iT){any(duplicated(iT))})
    }    
    if(any(test.duplicated)){
        stop("Argument \'repetition\' is inconsistent with argument \'data\'. \n",
             "The time variable should contain unique values within clusters \n", sep="")
    }

    if(n.strata>1 & n.time >1){
        test.sameStrata <- tapply(data$XXstrata.indexXX, data$XXcluster.indexXX, function(iT){any(iT[1]!=iT[-1])})
        if(any(test.sameStrata)){
            stop("Argument \'repetition\' is inconsistent with argument \'data\'. \n",
                 "When a variable is used to stratify the variance structure, all observations within a cluster must belong to same strata. \n")
        
        }
    }

    ## ** missing data
    index.na <- which(rowSums(is.na(data[names.data]))>0)
    if((na.rm>0) && length(index.na) == NROW(data)){
        var.na <- names.data[colSums(!is.na(data))==0]
        if(length(var.na)==0){
            stop("All observations have at least one missing data. \n")
        }else if(length(var.na)==1){
            stop("Variable \"",var.na,"\" contains only missing data. \n")
        }else{
            stop("Variables \"",paste(var.na, collapse="\" \""),"\" contain only missing data. \n")
        }
    }else if(length(index.na)>0){

        test.naOutcome <- is.na(data[[var.outcome]])
        test.naOther <- rowSums(is.na(data[setdiff(names.data,var.outcome)]))>0
        warning <- FALSE
        text.warning <- NULL
        
        if( any(test.naOther > test.naOutcome) ){
            index.row <- which(test.naOther > test.naOutcome)
            test.naOther2 <- colSums(is.na(data[index.row,setdiff(names.data,var.outcome),drop=FALSE]))
            name.naOther2 <- names(test.naOther2)[test.naOther2>0]

            warning <- TRUE
            nobs.naOther <- sum(test.naOther)
            text.warning <- c(text.warning,
                              paste0("Can only handle missing values in the outcome variable ",var.outcome,". \n",
                                     "  ",nobs.naOther," observation",if(nobs.naOther>1){"s"}," with missing values in \"",paste(name.naOther2, collapse="\" \""),"\" ",ifelse(nobs.naOther==1,"has","have")," been removed. \n", sep = ""))
        }

        attr(index.na, "cluster") <- data[index.na,"XXclusterXX"]
        attr(index.na, "time") <- data[index.na,"XXtimeXX"]

        if(na.rm>0){
            keep <- list(nlevel.cluster = max(data$XXcluster.indexXX),
                         nlevel.time = max(data$XXtime.indexXX),
                         nlevel.strata = max(data$XXstrata.indexXX))
            
            if(na.rm==TRUE){
                data <- data[-index.na,, drop=FALSE]
                data$XXcluster.indexXX <- as.numeric(droplevels(data$XXclusterXX))
                if(droplevels){
                    data$XXtime.indexXX <- as.numeric(droplevels(data$XXtimeXX))
                    data$XXstrata.indexXX <- as.numeric(droplevels(data$XXstrataXX))
                }
            }

            loss.cluster <- keep$nlevel.cluster - n.cluster
            loss.time <- keep$nlevel.time - n.time
            loss.strata <- keep$nlevel.strata - n.strata
            if(loss.cluster>0){
                warning <- TRUE
                text.warning <- c(text.warning,paste0("  ",loss.cluster," cluster",ifelse(loss.cluster==1," has","s have")," been removed. \n"))
            }
            if(loss.time>0){
                warning <- TRUE
                text.warning <- c(text.warning,paste0("  ",loss.time," timepoint",ifelse(loss.time==1," has","s have")," been removed. \n"))
            }
            if(loss.strata>0){
                warning <- TRUE
                text.warning <- c(text.warning,paste0("  ",loss.strata," strata",ifelse(loss.strata==1," has"," have")," been removed. \n"))
            }
            if(warning){
                warning(text.warning)
            }
        }
    }else{
        index.na <- NULL
    }

    ## ** export
    out$data <- data
    out$index.na <- index.na
    return(out)
}

## * .lmmNormalizeStructure
##' @description Normalize structure argument for lmm
##' @noRd
.lmmNormalizeStructure <- function(structure, data, ranef,
                                   var.outcome,
                                   var.cluster, n.cluster,
                                   var.time, n.time,
                                   var.strata){

    var.cluster.original <- attr(var.cluster,"original")
    var.time.original <- attr(var.time,"original")
    var.strata.original <- attr(var.strata,"original")
    structure1time2IND <- c("CS","RE","TOEPLITZ","UN","EXP") ## simplify structures to ID when a single timepoint

    ## ** initialize structure when not specified
    if(missing(structure) || is.null(structure)){
        if(!is.null(ranef$formula)){
            structure <- "RE"
        }else if(any(duplicated(data[["XXclusterXX"]]))){
            if(all(is.na(var.time.original))){
                structure <- "CS"
            }else{
                structure <- "UN"
            }
        }else if(n.time>1){
            structure <- "IND"
        }else{
            structure <- "ID"
        }
    }            

    ## ** convert character or function to a structure object
    if(is.character(structure)){
        structure <- do.call(structure, list(formula = ~1))
    }else if(is.function(structure)){
        structure <- do.call(structure, list(formula = ~1))
    }

    ## ** update structure with cluster/time/strata variables
    var.clusterS <- "XXcluster.indexXX"
    attr(var.clusterS,"original") <- var.cluster.original

    var.timeS <- "XXtime.indexXX"
    attr(var.timeS,"original") <- var.time.original

    ## random effect not defined in formula or structure but can be guessed from repetition
    if(inherits(structure,"RE") && is.null(structure$ranef) && is.null(ranef) && !is.null(var.cluster.original)){
        ranef <- formula2var(stats::as.formula(paste0("~(1|",var.cluster.original,")")))$ranef
    }
    
    
    ## exclude useless strata variables
    if(any(!is.na(var.strata.original))){
        test.uniqueStrata <- sapply(var.strata.original,function(iName){length(unique(data[[iName]]))})
        var.strata.original <- var.strata.original[test.uniqueStrata>1]
        if(all(test.uniqueStrata==1)){
            message("Single strata: move from stratified to non-stratified ",structure$class," structure. \n")
        }else if(any(test.uniqueStrata==1)){
            message("Remove strata variable \"",paste(var.strata.original[test.uniqueStrata==1], collapse = "\", \""),"\" as it takes a single distinct value. \n")
        }
    }

    ## simplify structure when a single timepoint: remove correlation structure or variance structure (single timepoint --> no need the dependence in time)
    if(n.time==1){
        original.class <- NULL  ## handle the case where CS --> IND --> ID
        if(structure$class["correlation"] %in% structure1time2IND){
            original.class <- structure$class["correlation"]
            structure$call[[1]] <- parse(text="IND")
            structure$name$correlation <- NA
            structure$formula$correlation <- NULL
            structure$class$correlation <- NA
            class(structure)[1] <- "IND"
        }
        if(is.na(structure$class["correlation"]) && structure$class["variance"]=="IND"){
            if(all(is.na(structure$name$var[[1]])) || all(structure$name$var[[1]] %in% structure$name$strata)){
                if(!is.null(original.class)){original.class <- "IND"}
                structure$call[[1]] <- parse(text="ID")
                structure$class["variance"] <- "ID"
                class(structure)[1] <- "ID"
            }else{
                attr(structure$formula,"update.time")["variance"] <- FALSE
            }
        }
        if(!is.null(original.class)){
            attr(structure$formula,"update.time")[] <- FALSE
            message("Single timepoint: move from ",original.class," to ",structure$class["variance"]," structure. \n")
        }
        
    }

    ## remove variables from the variance model if redondant with time
    if(attr(structure$formula,"inherit.formula.arg") && attr(structure$formula,"update.time")["variance"] && sum(!is.na(structure$name$variance[[1]]))>0){
        test.redondant <- sapply(structure$name$variance[[1]], function(iVar){
            iMap <- unique(data[c(iVar,var.time)])
            all(iMap[[iVar]][match(data[[var.time]], iMap[[var.time]])] == data[[iVar]])
        })
        if(any(test.redondant)){
            structure$name$variance[[1]] <- setdiff(structure$name$variance[[1]], names(test.redondant)[test.redondant])
            if(length(structure$name$variance[[1]])==0){structure$name$variance[[1]] <- NA}
            structure$formula$variance <- stats::update(structure$formula$variance, stats::reformulate(paste0("-",paste(names(test.redondant)[test.redondant], collapse = "-"))))
        }
    }
    attr(structure$formula,"inherit.formula.arg") <- NULL

    ## update structure with cluster, ordering, and strata variables
    structure <- stats::update(structure, var.cluster = var.clusterS, var.time = var.timeS, var.strata = var.strata.original, ranef = ranef)

    ## ** Sanity checks

    ## *** check that time and cluster are appropriately defined with respect to structure
    if(is.character(structure)){
        structure.class <- structure
    }else{
        structure.class <- na.omit(structure$class)
    }
    if(all(is.na(var.cluster.original)) && any(structure.class %in% c("CS","AR1","EXP","LV","ANTE","TOEPLITZ","DUN","UN"))){
        stop("Incorrect specification of argument \'repetition\': missing cluster variable. \n",
             "Should have exactly one variable after the grouping symbol (|), something like: ~ time|cluster or strata ~ time|cluster. \n")
    }
    if(all(is.na(var.time.original))){
        if(n.time>1 && structure.class %in% "IND"){
            stop("Incorrect specification of argument \'repetition\': missing time variable. \n",
                 "It is needed when having multiple observation per cluster, \n",
                 "and should be placed before the grouping symbol (|), something like: ~ time|cluster or strata ~ time|cluster. \n")
        }else if(any(structure.class %in% c("AR1","EXP","LV","ANTE","TOEPLITZ","DUN","UN"))){
            stop("Incorrect specification of argument \'repetition\': missing time variable. \n",
                 "It should be placed before the grouping symbol (|), something like: ~ time|cluster or strata ~ time|cluster. \n")
        }
    }

    ## *** Variability within cluster (for clusters with more than a single value)
    if(!is.null(structure$formula$cor)){
        ## exclude lines with missing outcome data
        dataNNA <- data[!is.na(data[[var.outcome]]),c("XXcluster.indexXX",var.outcome)]
        nObs.cluster <- table(dataNNA$XXcluster.indexXX)
        if(all(nObs.cluster<2)){
            warning("Single observation per cluster: will not be able to estimate correlation parameters. \n")
        }else{
            ## exclude clusters with single observation
            dataNNA.red <- dataNNA[dataNNA$XXcluster.indexXX %in% which(nObs.cluster>1),,drop=FALSE]
            Mrange <- do.call(rbind,tapply(dataNNA.red[[var.outcome]],dataNNA.red$XXcluster.indexXX, range,
                                           simplify = FALSE))
            if(all(Mrange[,2]-Mrange[,1]<1e-12)){
                warning("Constant outcome values within cluster. \n")
            }
        }
    }

    ## ** export
    return(structure)
}



######################################################################
### lmm.R ends here
