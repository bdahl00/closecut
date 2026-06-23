#' Initialize a cctree Object
#'
#' Replace this later
#' with more details
#'
#' @param delta: A square numeric matrix of distances between points
#' @param alpha: A positive numeric value controlling range decay
#'
#' @return A pointer to a CCTree object
#' @export
#' @examples
#' myrnorm(10, 5, 4)
initialize_cctree <- function(delta, alpha = 1) {
  .Call(.initialize_cctree, delta, alpha)
}
