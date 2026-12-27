globalVariables(c("colbournBigFrame", "LBsCAN"))

#' Colbourn tables for upper bounds on CAN / lower bounds on CAK and Smolen table for lower bounds on CAN
#'
#' data.frames that hold the November 2024 status of the Colbourn tables of upper
#' bounds for covering array numbers and the December 2026 status of lower bound
#' tables at the Smolen repository
#'
#' @docType data
#'
#' @format
#' \code{colbournBigFrame} is a \code{data.frame} with 13641 rows in 5 columns:
#' \describe{
#'   \item{t}{the strength, from 2 to 6}
#'   \item{v}{the number of levels, from 2 to 25}
#'   \item{k}{the maximum number of columns}
#'   \item{N}{the smallest known run size for which a construction is *principally* available}
#'   \item{Source}{the table entry for the source information; sometimes (too) cryptic}
#' }
#' \code{LBsCAN} is a \code{data.frame} with 1299 rows in 10 columns:
#' \describe{
#'   \item{t}{the strength, from 2 to 6}
#'   \item{v}{the number of levels, from 2 to 25}
#'   \item{k_min}{the minimum number of columns}
#'   \item{k_max}{the maximum number of columns}
#'   \item{bound}{the lower bound for this band of numbers of columns}
#'   \item{rule}{the rule that led to the bound}
#'   \item{theorem}{a theorem behind the bound}
#'   \item{reference}{a reference behind the bound}
#'   \item{derivation}{an explanation}
#'   \item{status}{the status: published or preprint}
#' }
#'
#' @source  \code{colbournBigFrame} was downloaded from \code{https://www.public.asu.edu/~ccolbou/src/tabby}
#' in November 2024; that source is no longer available, a slightly outdated version is available at
#' \url{https://web.archive.org/web/20231118015055/https://www.public.asu.edu/~ccolbou/src/tabby},
#' and a web version of the data frame is at \url{https://github.com/ugroempi/CAs/blob/main/ColbournTables.md}.\cr
#' The creation of the object is documented by the R file \code{colbournBigFrame_create.R} in the \code{extdata}
#' folder for this package, which can be located in the directory \code{inst/extdata}
#' of the GitHub repo.
#'
#' \code{LBsCAN} was downloaded from
#' https://raw.githubusercontent.com/chrispbsmolen/ca-tools/main/table/lower_bounds.csv. For
#' \code{frozen=FALSE}, a current version of this file is loaded at package load (available
#' within the package namespace as \code{LBsCANcurrent}).
#'
#' @section Details:
#' Until recently, the Colbourn (without year) tables were an authoritative source
#' of the state of the art run sizes of covering arrays and were kept reasonably
#' up-to-date by Charlie Colbourn. At present (June 2025 and beyond),
#' the tables are no longer
#' available to the public, and are apparently no longer updated.
#' The status of the tables in this package is November 2024.
#'
#' At present (Dec 2026), Christopher Smolen has undertaken it to maintain "living
#' tables), i.e., to accept and check submissions of smaller CAs and also construction
#' ingredients. His tables, both for CANs and their lower bounds, are available at
#' \url{https://coveringarraytools.org}. The CAN tables are included for now as
#' an internal object \code{CAs:::smolenBigFrame}, which is loaded on package
#' load at the then-current state.
#' They have smaller run sizes than the frozen Colbourn tables for a relevant
#' percentage of settings. The lower bound tables \code{LBsCAN} are included
#' in a December 2026 version and are also downloaded at package load as the
#' internal object \code{LBsCANcurrent}.
#'
#' This package needs to find a way to keep up with the changes. At present, the
#' functions \code{\link{eCAN}} and \code{\link{eCAK}} still use the Colbourn
#' tables by default, but can be switched to the Smolen tables by their argument
#' \code{frozen=FALSE}. In the future, the strategy for the Smolen tables will
#' be analogous to that of the lower bound tables.
#'
#' As the source information in the Colbourn tables is sometimes very terse,
#' it is not always intelligible for uninitiated humans,
#' including the package author. The function \code{\link{Ns}} always includes the
#' \code{eCAN} value from \code{colbournBigFrame} without source information.
#' There are some instances for which
#' a better CA has meanwhile been found, but there are also a few instances, for which
#' a claimed size in \code{colbournBigFrame} is wrong; these have not been corrected,
#' as the table (at present) reflects a historic state of the Colbourn tables.
#'
#' @references Colbourn (without year), Smolen (2026)
#'
#' @examples
#' head(colbournBigFrame)
#' ## Kleitman and Spencer () and Katona () provide the only construction
#' ## that is known to be globally optimal for v=2 and t=2.
#' ## It is implemented in function \code{\link{KSK}}.
#'
#' tail(colbournBigFrame)
#' ## some entries have excessive N
#' ## this is also an example for the difficulty of deciphering the source entries:
#' ## the package author is not aware of the meanings of "N-CT" (what does the "N" stand for?),
#' ## "Arc", and "S", so that none of these constructions has been implemented.
#'
#' length(grep("projection", colbournBigFrame$Source))
#' length(setdiff(grep("projection", colbournBigFrame$Source),
#'                grep("postop", colbournBigFrame$Source)))
#' ## 137 of the 144 table entries that use a projection construction
#' ## were improved by postprocessing (which is not yet (?) available in this package)
#'
#' ## an example for an erroneous entry for cyclotomy
#' colbournBigFrame[2224,]
#' Ns(3, 128, 6) ## Cyclotomy needs 768 runs (construction 4a, not 3a)
#'
#' ## lower bound table
#' table(LBsCAN$status)
#'

#'@rdname colbournBigFrame
"colbournBigFrame"

#'@rdname colbournBigFrame
"LBsCAN"

