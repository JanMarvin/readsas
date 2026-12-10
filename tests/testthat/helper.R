dns_lookup <- function(host = "captive.apple.com") {
  con <- try(suppressWarnings(socketConnection(host, port = 80, open = "r+", timeout = 2)), silent = TRUE)
  if (inherits(con, "connection")) {
    on.exit(close(con))
    return(TRUE)
  }
  FALSE
}

# skip tests if offline or on CRAN
skip_online_checks <- function() {
  testthat::skip_on_cran()
  if (!dns_lookup()) {
    testthat::skip("Offline: DNS lookup failed")
  }
}

# test files of https://github.com/epam/parso, checked out next to readsas
parso <- test_path("..", "..", "..", "parso", "src", "test", "resources")
