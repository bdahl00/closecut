#' Initialize a cctree Object
#'
#' Replace this later
#' with more details
#'
#' @param ptr: A pointer to an object of type CCTree
#'
#' @return A numeric vector of distances between connected indices
#' @export
#' @examples
#' myrnorm(10, 5, 4)
get_distances <- function(ptr) {
  .Call(.get_distances, ptr)
}
