test_that("staged export refuses a group- or world-writable destination directory", {
  skip_on_os("windows")
  for (mode in c("0777", "0770", "0722")) {
    d <- tempfile("gw-"); dir.create(d)
    Sys.chmod(d, mode, use_umask = FALSE)
    dest <- file.path(d, "out.txt")
    called <- FALSE
    expect_error(
      simplePHENOTYPES:::.staged_write(c(x = dest), "probe", function(tmp) {
        called <<- TRUE
        writeLines("X", tmp[[1]])
      }),
      "writable")
    expect_false(called, info = mode)                 # the writer never ran
    expect_length(list.files(d, all.files = TRUE, no.. = TRUE), 0L)  # no stage left
    # the same directory made private again is accepted
    Sys.chmod(d, "0700", use_umask = FALSE)
    simplePHENOTYPES:::.staged_write(c(x = dest), "probe", function(tmp) writeLines("OK", tmp[[1]]))
    expect_identical(readLines(dest), "OK", info = mode)
    unlink(d, recursive = TRUE)
  }
})
