read_fixture <- function(name) {
  path <- system.file("extdata", name, package = "par2circadian")
  skip_if(path == "", paste("fixture", name, "not installed"))
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}
