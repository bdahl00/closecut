#' Initialize a cctree Object
#'
#' Replace this later
#' with more details
#'
#' @param ptr: A pointer to an object of type CCTree
#' @param num_to_cut: An integer, the number of edges to cut
#'
#' @return An integer vector indicating which component each node belongs to
#' @export
#' @examples
#' myrnorm(10, 5, 4)
get_conn_comp <- function(ptr, num_to_cut) {
  .Call(.get_conn_comp, ptr, num_to_cut)
}
