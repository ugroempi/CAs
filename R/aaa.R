# 1. Create a hidden internal environment to store the data safely
.pkg_internal_env <- new.env(parent = emptyenv())
.pkg_internal_env$smolenBigFrame <- NULL # Default fallback

## cache for direct sizes in Ns
.Ns_cache <- new.env(parent = emptyenv())

.onLoad <- function(libname, pkgname) {
  # 2. Wrap the loading process in a try block
  try({
    # Replace with your actual path or URL
    pfadGithubSmolen <-
      "https://raw.githubusercontent.com/chrispbsmolen/ca-tools/main/table/ca_frame.csv"
    # 2. Build the request and configure a strict timeout (e.g., 3 seconds)
    req <- httr2::request(pfadGithubSmolen)
    req <- httr2::req_timeout(req, 3)

    # 3. Perform the request (will throw an error if offline, 404, or 500)
    resp <- httr2::req_perform(req)
    resp_text <- httr2::resp_body_string(resp)
    .pkg_internal_env$smolenBigFrame <- utils::read.table(
      text = resp_text,
      header=TRUE, sep=",", quote = "\"", dec = ".",
      fill = TRUE, comment.char = "")
    pfadGithubLB <-
      "https://raw.githubusercontent.com/chrispbsmolen/ca-tools/main/table/lower_bounds.csv"
    # 2. Build the request and configure a strict timeout (e.g., 3 seconds)
    req <- httr2::request(pfadGithubLB)
    req <- httr2::req_timeout(req, 3)

    # 3. Perform the request (will throw an error if offline, 404, or 500)
    resp <- httr2::req_perform(req)
    resp_text <- httr2::resp_body_string(resp)
    .pkg_internal_env$LBsCANcurrent <- utils::read.table(
      text = resp_text,
      header=TRUE, sep=",", quote = "\"", dec = ".",
      fill = TRUE, comment.char = "")

  }, silent=TRUE)
  makeActiveBinding("smolenBigFrame",
                    function() .pkg_internal_env$smolenBigFrame,
                    env = asNamespace(pkgname))
  makeActiveBinding("LBsCANcurrent",
                    function() .pkg_internal_env$LBsCANcurrent,
                    env = asNamespace(pkgname))
}

.onAttach <- function(libname, pkgname){
  if (is.null(smolenBigFrame))
    packageStartupMessage(
      "Note: smolenBigFrame and LBsCANcurent could not be loaded.",
      "eCAN, eCAK and lower_bound_CA will use frozen Colbourn tables.")
}
