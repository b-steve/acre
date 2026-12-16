## Tests for default start values, and for the tracing printer's handling of non-finite values.

## Capture data in the form default.sv() expects: one row per call and detector that detected it.
sv.capt <- function(ID, trap, trap.locs){
  data.frame(session = 1, ID = ID, trap = trap,
             trap_x = trap.locs[trap, 1], trap_y = trap.locs[trap, 2], bincapt = 1)
}

test_that("the default start value for sigma ignores calls only detected by co-located detectors", {
  ## Detectors 2 and 3 share a location.
  trap.locs <- cbind(c(0, 10, 10), c(0, 0, 0))
  info <- list(buffer = 100)
  ## Call 1 is detected by detectors 1 and 2 (10 m apart), and call 2 only by detectors 2 and 3.
  info$data.full <- sv.capt(ID = c(1, 1, 2, 2), trap = c(1, 2, 2, 3), trap.locs = trap.locs)
  expect_equal(default.sv("sigma", info), 10)
  ## If every call is only detected by co-located detectors, fall back on a quarter of the buffer.
  info$data.full <- sv.capt(ID = c(1, 1, 2, 2), trap = c(2, 3, 3, 2), trap.locs = trap.locs)
  expect_equal(default.sv("sigma", info), 25)
})

test_that("non-finite default start values give an informative error", {
  expect_error(check.default.sv("sigma", NaN), "default start value for parameter 'sigma'")
  expect_error(check.default.sv("D", Inf), "default start value for parameter 'D'")
  expect_true(check.default.sv("sigma", 10))
})

test_that("the tracing printer does not fail on non-finite parameter values", {
  tap <- make.buffer.printer(trace.cols = c("a", "b"))
  utils::capture.output({
    expect_no_error(tap$on_fn_evaluation(c(1, NaN), 5, c("a", "b")))
    expect_no_error(tap$on_gr_evaluation(c(1, NaN), c(NaN, NaN), c("a", "b")))
  })
})
