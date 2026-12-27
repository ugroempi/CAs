#' function for strength 3 covering arrays based on PSL(2,q) in q+1 columns at (q+1)/2 levels each
#'
#' implements a construction submitted by Jayden Ling (2026) to the Smolen repository (the core
#' algorithm was translated from Python)
#'
#' @aliases jlCA
#' @aliases JLbuild
#' @aliases N_jlCA
#' @aliases k_jlCA
#'
#' @usage jlCA(k, v)
#' @usage JLbuild(q)
#' @usage N_jlCA(t=3, k, v)
#' @usage k_jlCA(t=3, N, v)
#'
#' @param k number of columns (up to q+1 columns from prime power q with q%%4==3)
#' @param v number of levels ((q+1)/2 levels from prime power q with q%%4==3)
#' @param q prime power with q%%4==3; implemented for q=7,11,19,23,27,31,43,47
#' @param t integer, strength of the array (always 3)
#' @param N affordable run size
#'
#' @section Details:
#' The construction uses a starter vector and applies the group PSL(2,q) to the columns
#' and nothing to the elements of the array. The core of the construction is (for now)
#' implemented based on code that was translated by Claude 5.5 from python to R (function
#' \code{JLbuild}).
#' The resulting array has up to 2*v columns in v levels, in N = 2*v^3 - 3*v^2 + 2*v runs.
#'
#' Jayden Ling notes that he has not read all papers underlying the proof of the
#' construction. That is not a problem, as all implemented cases have been checked.
#'
#' @references submission by Jayden Ling to the Smolen (2026) repository (https://github.com/chrispbsmolen/ca-tools/pull/349);
#' added two larger arrays according to the same principle, based on an AI-based (Claude 5.5 Sonnet)
#' transfer of python-code to R. The array for for v=4 has the same size as
#' the one from \code{\link{CK_NRB}} by Chateauneuf, Colbourn and Kreher (1999) (might
#' be isomorphic, has not been checked).
#'
#' @examples
#' # example code
#' N_jlCA(3,44,22)
#' k_jlCA(3,400,6)
#' N_jlCA(3,12,6)
#' ## v=8 is not at all implemented
#' k_jlCA(3,400,8)
#' N_jlCA(3,16,8)
#' ## v=10 requires more than 10 runs
#' k_jlCA(3,400,10)
#' N_jlCA(3,20,10)
#' ## very competitive (best at the time of implementation)
#' Ns(3,20,10, frozen=FALSE)
#'
#' caverify::ca_verify(jlCA(8,4), 3)
#' Ns(3,8,4, frozen=FALSE)
#'
#' @export
#' @rdname jlCA
N_jlCA <- function(t=3, k, v){
   qs <- c(7,11,19,23,27,31,43,47)
   if (!t==3) return(NA)
   if (!(v %in%  ((qs+1)/2))) return(NA)
   if (!(k <= 2*v)) return(NA)
   2*v^3 - 3*v^2 + 2*v
}

#' @export
k_jlCA <- function(t=3, N, v){
   qs <- c(7,11,19,23,27,31,43,47)
   if (!t==3) return(NA)
   if (!(v %in%  ((qs+1)/2))) return(NA)
   if (!(N >= 2*v^3 - 3*v^2 + 2*v)) return(NA)
   2*v
}

### helper function, works for odd primes q and 27
### creates addition and multiplication tables
field <- function(q) {
  r <- floor(sqrt(q))
  if (r < 2 || all(q %% 2:r != 0)) {
    a <- 0:(q - 1)
    return(list(A = outer(a, a, function(x, y) (x + y) %% q),
                M = outer(a, a, function(x, y) (x * y) %% q)))
  }
  if (q != 27) stop("field not built in")
  dig <- function(a) c(a %% 3, (a %/% 3) %% 3, a %/% 9)
  num <- function(d) d[1] %% 3 + 3 * (d[2] %% 3) + 9 * (d[3] %% 3)
  mul <- function(a, b) {
    r <- numeric(5)
    da <- dig(a); db <- dig(b)
    for (i in 1:3) for (j in 1:3) r[i + j - 1] <- r[i + j - 1] + da[i] * db[j]
    for (i in c(4, 3)) {            # 0-based degrees 4 and 3, reduced with x^3 = x + 2
      r[i - 1] <- r[i - 1] + r[i + 1]
      r[i - 2] <- r[i - 2] + 2 * r[i + 1]
    }
    num(r)
  }
  a <- 0:(q - 1)
  list(A = outer(a, a, Vectorize(function(x, y) num(dig(x) + dig(y)))),
       M = outer(a, a, Vectorize(mul)))
}

## uses field and creates the CA
## checked for q in 7,11,19,23,27,31,43,47 (v=4,6,10,12,14,16,22,24, k=2*v)
PSL_2_q <- function(q){
  f <- field(q); A <- f$A; M <- f$M
  inf <- q  ## the infinity point
  add <- function(x, y) A[x + 1, y + 1]
  mul <- function(x, y) M[x + 1, y + 1]
  neg <- vapply(0:(q - 1), function(a) which(A[a + 1, ] == 0) - 1, numeric(1))     # neg[a + 1] = -a
  inv <- c(NA, vapply(1:(q - 1), function(a) which(M[a + 1, ] == 1) - 1, numeric(1)))  # inv[a + 1] = 1/a
  squares <- sort(unique(vapply(1:(q - 1), function(a) mul(a, a), numeric(1))))
  stopifnot(length(squares) == (q - 1) / 2, !(neg[2] %in% squares))
  z <- c(inf, vapply(1:(q - 1), function(x) neg[inv[x + 1] + 1], numeric(1)), 0)    # z[x + 1] = z(x) = -1/x
  symbol <- rep(NA_integer_, q + 1); v <- 0L

}

JLbuild <- function(q){
  f <- field(q); A <- f$A; M <- f$M
  inf <- q  ## the infinity point
  add <- function(x, y) A[x + 1, y + 1]
  mul <- function(x, y) M[x + 1, y + 1]
  neg <- vapply(0:(q - 1), function(a) which(A[a + 1, ] == 0) - 1, numeric(1))     # neg[a + 1] = -a
  inv <- c(NA, vapply(1:(q - 1), function(a) which(M[a + 1, ] == 1) - 1, numeric(1)))  # inv[a + 1] = 1/a
  squares <- sort(unique(vapply(1:(q - 1), function(a) mul(a, a), numeric(1))))
  stopifnot(length(squares) == (q - 1) / 2, !(neg[2] %in% squares))
  z <- c(inf, vapply(1:(q - 1), function(x) neg[inv[x + 1] + 1], numeric(1)), 0)    # z[x + 1] = z(x) = -1/x
  symbol <- rep(NA_integer_, q + 1); v <- 0L
  for (x in 0:q) {
    stopifnot(z[x + 1] != x, z[z[x + 1] + 1] == x)
    if (is.na(symbol[x + 1])) { symbol[x + 1] <- symbol[z[x + 1] + 1] <- v; v <- v + 1L }
  }
  rows <- list()
  # every element of PSL(2,q) is x -> s x + b, or x -> b - s/(x + d), with s a nonzero square
  # for (s in squares) for (b in 0:(q - 1)) {
  #   line <- c(vapply(0:(q - 1), function(x) add(mul(s, x), b), numeric(1)), inf)
  #   rows[[length(rows) + 1L]] <- symbol[line + 1]
  #   for (d in 0:(q - 1)) {
  #     g <- c(vapply(0:(q - 1), function(x) {
  #       pt <- add(x, d)
  #       if (pt == 0) inf else add(b, neg[mul(s, inv[pt + 1]) + 1])
  #     }, numeric(1)), b)
  #     rows[[length(rows) + 1L]] <- symbol[g + 1]
  #   }
  # }
  ## starts out with twice as many rows as needed
  ## can likely be made more efficient
  # m <- do.call(rbind, rows)
  # m <- m[!duplicated(m), , drop = FALSE]
  ## I asked Claude 5.5 Sonnet for an improvement that skips the duplicates right away
  for (s in squares) for (b in 0:(q - 1)) {
    line <- c(vapply(0:(q - 1), function(x) add(mul(s, x), b), numeric(1)), inf)
    rows[[length(rows) + 1L]] <- symbol[line + 1]
    # b = 0 duplicates the rows above; keep one b of each pair {b, -1/b}
    if (b == 0 || b > neg[inv[b + 1] + 1]) next
    for (d in 0:(q - 1)) {
      g <- c(vapply(0:(q - 1), function(x) {
        t <- add(x, d)
        if (t == 0) inf else add(b, neg[mul(s, inv[t + 1]) + 1])
      }, numeric(1)), b)
      rows[[length(rows) + 1L]] <- symbol[g + 1]
    }
  }
  m <- do.call(rbind, rows)
  stopifnot(nrow(m) == q * (q * q - 1) / 4, !anyDuplicated(m))

  # stopifnot(nrow(m) == q * (q * q - 1) / 4)
  rbind(matrix(rep(0:(v - 1L), each = q + 1), ncol = q + 1, byrow = TRUE), m)
}

#' @export
jlCA <- function(k, v){
  Call <- sys.call()
  qs <- c(7,11,19,23,27,31,43,47)
  if (!(v %in% ((qs+1)/2))) stop("this v is not covered by jlCA")
  if (!(k <= 2*v)) stop("too many columns for this v")
  aus <- JLbuild(2*v-1)
  aus <- aus[,1:k]
  class(aus) <- c("ca", class(aus))
  attr(aus, "t") <- 3
  attr(aus, "origin") <- "Jayden Ling based on PSL(2,q) for q%%4==3"
  attr(aus, "nconst") <- v
  aus
}
