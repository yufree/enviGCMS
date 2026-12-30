#' Shiny application for Short-Chain Chlorinated Paraffins analysis
#' @export
runsccp <- function() {
        file <- system.file("shinyapps", "sccp",
                            package = "enviGCMS")
        if (file == "") {
                stop("Could not find directory. Try re-installing `enviGCMS`.",
                     call. = FALSE)
        }
        shiny::runApp(file)
}
#' Shiny application for interactive mass defect plots analysis
#' @export
runMDPlot <- function() {
        file <- system.file("shinyapps", "mdplot.Rmd",
                            package = "enviGCMS")
        if (file == "") {
                stop("Could not find directory. Try re-installing `enviGCMS`.",
                     call. = FALSE)
        }
        rmarkdown::run(file)
}
#' Shiny application for HORIZON chemical formula deconvolution and spectral curation
#' @export
runHorizon <- function() {
        file <- system.file("shinyapps", "horizon",
                            package = "enviGCMS")
        if (file == "") {
                stop("Could not find directory. Try re-installing `enviGCMS`.",
                     call. = FALSE)
        }
        if (!requireNamespace("shiny", quietly = TRUE)) {
                stop("Package 'shiny' is required to run the HORIZON app.",
                     call. = FALSE)
        }
        shiny::runApp(file)
}
