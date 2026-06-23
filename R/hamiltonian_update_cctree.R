#' Initialize a cctree Object
#'
#' Replace this later
#' with more details
#'
#' @param delta: A square numeric matrix of distances between points
#'
#' @return A pointer to a CCTree object
#' @export
#' @examples
#' myrnorm(10, 5, 4)
hamiltonian_update_cctree <- function(ptr, n_iter) {
  .Call(.hamiltonian_update_cctree, ptr, n_iter)
}
