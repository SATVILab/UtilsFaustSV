test_that("markers and levels match complete fields in any order", {
  x <- data.frame(x = c("CD38~1~2~CD3~2~2~", "CD3~1~2~CD38~2~2~", "0_0_0_0_0"))
  expect_identical(.is_faust_ann_a_match_for_marker(x, "CD3", 2), c(TRUE, FALSE, FALSE))
  expect_identical(.is_faust_ann_a_match_for_marker(x, "CD3", "2~2"), c(TRUE, FALSE, FALSE))
})

test_that("counts accept the project root and retain a single selected column", {
  expect_identical(faust_count_get("."), faust_count_get("faustData"))
  x <- data.frame(sample = "one", "CD3+CD4+" = 4, check.names = FALSE)
  expect_identical(faust_count_get_pop(data = x), x)
  expect_true("CD4+" %in% names(faust_count_get_pop(data = x, pop = c(CD3 = "+"))))
})

test_that("named inputs are selected once and ambiguous sources fail", {
  files <- list.files("fcsTest", pattern = "[.]fcs$")
  expect_length(files, 2)
  dest <- tempfile()
  write_samples <- function(src, samples) {
    faust_fcs_write(".", dir_save = dest, pop = c("CD8-IgD" = 2),
                    fr_source = src, sample = samples)
  }
  expect_error(write_samples("fcsTest", 0), "index")
  expect_error(write_samples(c("fcsTest", "fcsTest"), files), "exactly one")
  write_samples("fcsTest", files)
  expect_setequal(list.files(dest), files)
})
