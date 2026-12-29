globalVariables(c("SMOLENcat", "SMOLEN_CAs"))

#' Data for function smolenCA
#'
#' The data.frame SMOLENcat supports the identification of CAs from the
#' list SMOLEN_CAs or the creation of alternative arrays. It is currently
#' very preliminary. The license of these arrays is CC BY 4.0.
#'
#' @docType data
#'
#' @format
#' \code{SMOLENcat} is a data.frame with columns \code{t} (strength), \code{k} (number of CA columns),
#' \code{v} (number of levels), \code{N} (number of CA rows), \code{nconst} (the number of
#' achievable constant rows),
#' \code{nameInSMOLEN_CAs} and \code{k1}.
#' Row names hold the names of the stored files in inst/extdata/Smolen on GitHub.\cr
#' CAs corresponding to rows with entries in \code{nameInSMOLEN_CAs}
#' are created by picking the respective entry from that list.
#'
#' \code{SMOLEN_CAs} is a list of arrays (class \code{ca}) corresponding to the
#' rows of \code{SMOLENcat} with entries in \code{SMOLEN_CAs} (access via names stated
#' in column \code{nameInSMOLEN_CAs}). The strength 2 arrays have been processed
#' to have PCA structure so that they can be used in \code{\link{productPCA}}
#' and \code{\link{pcaCA}} without preprocessing. The other arrays have been processed
#' to have as many constant rows as possible.
#'
#' @source
#' The source is Christopher Smolen's GitHub repository.\cr
#' The creation of the objects is documented by R files in the \code{extdata}
#' folder for this package, which can be located in the directory \code{inst/extdata}
#' of the GitHub repo. The credits for all individual arrays are documented in
#' Christopher Smolen's GitHub Repo.
#'
#' @section Details:
#' The data.frame \code{SMOLENcat} holds information on arrays provided in
#' the repository of Christopher Smolen that are stored in the package. Selection
#' has been made by array size.\cr
#' Further arrays can be accessed as needed over the internet. These have so far not
#' been included here.
#'
#' @references Smolen (2026)
#'
#' @examples
#' ## an impression of the content
#' head(SMOLENcat)
#' fivenum(SMOLENcat$N)
#' xtabs(~ v + t, SMOLENcat)
#'

#'@rdname DataForSMOLEN
"SMOLENcat"

#'@rdname DataForSMOLEN
"SMOLEN_CAs"
