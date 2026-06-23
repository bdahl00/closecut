#' Initialize a cctree Object
#'
#' Replace this later
#' with more details
#'
#' @param ptr: A pointer to an object of class CCTree
#' @param new_alpha: A positive numeric value controlling range decay
#'
#' @return NULL
#' @export
#' @examples
#' myrnorm(10, 5, 4)
set_alpha <- function(ptr, new_alpha) {
  .Call(.set_alpha, ptr, new_alpha)
}
