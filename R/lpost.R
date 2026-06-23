#' Initialize a cctree Object
#'
#' Replace this later
#' with more details
#'
#' @param ptr: A pointer to an object of type CCTree
#'
#' @return A numeric value, the log posterior
#' @export
#' @examples
#' myrnorm(10, 5, 4)
lpost <- function(ptr) {
  .Call(.lpost, ptr)
}
