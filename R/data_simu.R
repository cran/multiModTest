#' Example Dataset
#'
#' A toy dataset to demonstrate running this package on multimodal linear models.
#'
#' @format A data object that contains
#' \describe{
#'   \item{\code{y}}{A vector of 200 observations of continuous outcomes.}
#'   \item{\code{X}}{A 200 \eqn{\times} 600 matrix containing all training data.}
#'   \item{\code{mod.idx}}{A list of modality indices.}
#' }
"data_linear_model"


#' Example Dataset
#'
#' A toy dataset to demonstrate running this package on multimodal logistic models.
#'
#' @format A data object that contains
#' \describe{
#'   \item{\code{y}}{A vector 200 observations of outcomes. (0 or 1)}
#'   \item{\code{X}}{A 200 \eqn{\times} 600 matrix containing all training data.}
#'   \item{\code{mod.idx}}{A list of modality indices.}
#' }
"data_logistic_model"
