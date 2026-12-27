#' function for bounds for CA sizes
#'
#' The function provides bounds for CA run sizes.
#'
#' @rdname bounds
#'
#' @aliases lower_bound_CA
#'
#' @usage lower_bound_CA(t, k, v, frozen=TRUE)
#'
#' @param t requested strength of CA (positive integer number >= 2)
#' @param k number of columns, must be at least \code{t}
#' @param v number of levels for each column:
#' a single integer number or a vector of integer numbers of length \code{k}
#' @param frozen logical; if \code{TRUE}, uses the stored \code{\link{LBsCAN}};
#' otherwise it uses a version downloaded at package load time, named
#' \code{LBsCANcurrent}
#'
#' @returns For fixed levels, \code{lower_bound_CA} returns a positive number
#' obtained from the data frame \code{\link{LBsCAN}} or \code{LBsCANcurrent}.
#'
#' For mixed levels, the lower bound is determined as the maximum of
#'
#' * the product of the t largest numbers of levels
#' * the lower bound for strength t for k columns at the minimum number of levels
#' * and all bounds for strength t for the k' columns with at least v' levels
#' * and the bounds from the derivation rule which follow from the fact that a
#'   CA(t-1, k-1, v/less one entry/) can be obtained by removing one column
#'   and keeping only the rows for one level of the removed column
#'
#' @references The uniform array lower bounds are taken from Christopher Smolen's
#' collection of lower bounds at
#' https://raw.githubusercontent.com/chrispbsmolen/ca-tools/main/table/lower_bounds.csv,
#' either stored at a certain date with the package (\code{\link{LBsCAN}}) or freshly
#' downloaded at package load time.
#'
#' @examples
#' lower_bound_CA(3, 75, 2)  ## 20 as of Dec 2026
#' lower_bound_CA(3, 75, c(rep(2,72), 3, 5, 8)) ## 3*5*8
#' ## there is no sharper bound available for many more 2-level columns,
#' ## even though 120 will certainly not suffice ## as of Dec 2026
#' lower_bound_CA(3, 3004, c(rep(2, 3001), 3, 5, 8)) ## 3*5*8
#' ## slightly sharper from 3002 2-level columns
#' lower_bound_CA(3, 3005, c(rep(2, 3002), 3, 5, 8)) ## > 3*5*8
#'
#' lower_bound_CA(5, 14, 2)      ## optimal
#' lower_bound_CA(5, 14, c(rep(2,13),3))
#' 3*lower_bound_CA(4,13,2)      ## obtained via the rule for deriving
#'                               ## where lower_bound_CA(4,13,2) is down
#'                               ## to a published bound

## helper for picking the bound from LBsCAN
pickbound <- function(t, k, v, frozen=TRUE){
  if (frozen) from <- LBsCAN else from <- LBsCANcurrent
  from <- from[which(from$t==t & from$v==v & from$k_min<=k),]
  if (nrow(from)==0) return(NA)
  max(from$bound)
}

#' @export
lower_bound_CA <- function(t, k, v, frozen=TRUE){
  ## lower bound based on LBsCAN or LBsCANcurrent
  stopifnot(k >= t)
  ## treat the uniform case
    if (length(v)==1 || length(table(v))==1)
      return(pickbound(t,k,v[1], frozen=frozen))
  ## now treat the mixed level case
    stopifnot(length(v)==k)
    stopifnot(all(v%%1==0))
    boundtrivial <- prod(sort(v, decreasing=TRUE)[1:t])
    bounds_from_all_min <- sapply(unique(v),
              function(obj) pickbound(t, sum(v>=obj), obj, frozen=frozen)
      )
    ## recursive application of derive rule
    bounds_from_derive <- numeric(0)
    if (t>2) bounds_from_derive <- sapply(
      unique(v), function(obj) obj*lower_bound_CA(t-1, k-1, v[-min(which(v==obj))],
                                                    frozen=frozen)
    )
    return(max(c(boundtrivial, bounds_from_all_min, bounds_from_derive), na.rm=TRUE))
}

## obtain lower bound for balanced strength 2 CA
## not exported because not perceived as useful
lower_t2_balanced <- function(k,v){
  ## based on Kokkala et al. arXiv preprint for 2020 paper
  ##    "On the Structure of Small Strength-2 Covering Arrays"
  ##    for uniform strength 2 CAs all of whose individual columns
  ##    are maximally balanced w.r.t. their level distributions
  ## this does not seem very convincing, doesn't change with k!
    a <- 2*k^2 - 6*k + 4*v
    b <- (2*v - 3)*k^2 + (-2*v + 5)*k + (-4*v + 2)
    D <- k^4 + (8*v^2 - 16*v + 2)*k^3 +
      (-8*v^3 + 24*v - 3)*k^2 + (8*v^3 - 8*v^2 - 8*v - 4)*k + 4
    max(v^2, ceiling(v*(b+sqrt(D))/a))
}
