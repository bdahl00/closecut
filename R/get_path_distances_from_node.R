#' Initialize a cctree Object
#'
#' Replace this later
#' with more details
#'
#' @param ptr: A pointer to an object of type CCTree
#' @param node_index: A (one-based) integer corresponding to a node index
#'
#' @return A numeric vector of path distances from one point to all points
#' @export
#' @examples
#' myrnorm(10, 5, 4)
get_path_distances_from_node <- function(ptr, node_index) {
  .Call(.get_path_distances_from_node, ptr, node_index - 1)
}
