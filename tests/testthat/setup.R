## Send any implicit plotting (ggplot_build(), grob measurement, ...) to a null
## device so a test run never leaves Rplots.pdf behind.
grDevices::pdf(NULL)
withr::defer(grDevices::graphics.off(), testthat::teardown_env())
