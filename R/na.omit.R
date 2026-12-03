### na.omit.R --- 
##----------------------------------------------------------------------
## Author: Brice Ozenne
## Created: okt 16 2026 (15:09) 
## Version: 
## Last-Updated: dec  3 2026 (14:54) 
##           By: Brice Ozenne
##     Update #: 3
##----------------------------------------------------------------------
## 
### Commentary: 
## 
### Change Log:
##----------------------------------------------------------------------
## 
### Code:

##' @description Extract the index of rows removed from the original dataset
##' For internal use.
##' @noRd
##' @keywords internal

na.omit.lmm <- function(object, ...){
    return(object$index.na)
}

##----------------------------------------------------------------------
### na.omit.R ends here
