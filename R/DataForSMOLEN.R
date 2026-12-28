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
#' \code{v} (number of levels), \code{N} (number of CA rows), \code{filesize} (the file size in bytes),
#' \code{nameInSMOLEN_CAs}, \code{replaceable} and \code{code}.
#' Row names hold the names of the downloaded files.\cr
#' CAs corresponding to rows with entries in \code{nameInTJ2level_CAs}
#' are created by picking the respective entry from \code{TJ2levelCAs}.
#'
#' \code{SMOLEN_CAs} is a list of arrays (class \code{ca}) corresponding to the
#' rows of \code{SMOLENcat} with entries in \code{nameInSMOLEN_CAs} (access via names).
#'
#' @source
#' The source is Christopher Smolen's GitHub repository.\cr
#' The creation of the objects is documented by R files in the \code{extdata}
#' folder for this package, which can be located in the directory \code{inst/extdata}
#' of the GitHub repo.
#'
#' @section Details:
#' The data.frame \code{SMOLENcat} holds information on arrays provided in
#' the repository of Christopher Smolen that are stored in the package (so far,
#' a few strength 6 2-level CAs and strength 2 3- or 4-level CAs)
#' or accessed as needed over the internet (not yet implemented).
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
