#' Initialize a cctree Object
#'
#' Replace this later
#' with more details
#'
#' @param ptr: A pointer to an object of type CCTree
#'
#' @return An integer matrix of connected indices
#' @export
#' @examples
#' myrnorm(10, 5, 4)
get_connections <- function(ptr) {
  .Call(.get_connections, ptr)
}
