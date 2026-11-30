test_that("original CEP matches VSOLassoBag adjacent-difference Kneedle on a reference curve", {
  freq <- c(100, 98, 95, 85, 85, 69, 68, 65, 64, 60,
            57, 50, 44, 39, 39, 37, 37, 35, 14, 7)
  ref <- data.frame(feature = paste0("f", seq_along(freq)), frequency = freq)
  got <- .omicsbag_kneedle(
    ref, sensitivity = 2, kneedle_auto_relax = FALSE,
    kneedle_min_sensitivity = 0.1, kneedle_relax_factor = 0.5
  )
  # Reference positions from the VSOLassoBag adjacent-first-difference rule.
  expect_equal(which(got$elbow_point == "*"), c(4L, 6L, 19L))
})

test_that("CEP panel excludes the elbow feature and score ties after the elbow", {
  x <- data.frame(
    feature = paste0("f", 1:6),
    frequency = c(10, 9, 8, 8, 8, 1),
    score = c(10, 9, 8, 8, 8, 1),
    elbow_point = c("", "", "*", "", "", "")
  )
  sel <- .omicsbag_cep_selection(x, "first")
  expect_equal(sel$chosen_position, 3L)
  expect_equal(sel$selected_features, c("f1", "f2"))
})

test_that("repaired middle-elbow rule is stable for one, odd, and even counts", {
  make <- function(pos) {
    x <- data.frame(
      feature = paste0("f", 1:10), frequency = 10:1, score = 10:1,
      elbow_point = rep("", 10), stringsAsFactors = FALSE
    )
    x$elbow_point[pos] <- "*"
    x
  }
  expect_equal(.omicsbag_cep_selection(make(5), "middle")$chosen_position, 5L)
  expect_equal(.omicsbag_cep_selection(make(c(3, 6, 9)), "middle")$chosen_position, 6L)
  expect_equal(.omicsbag_cep_selection(make(c(2, 4, 6, 8)), "middle")$chosen_position, 4L)
})

test_that("frequency and OOB CEP use the same rank-prefix operator", {
  frequency_result <- data.frame(
    feature = paste0("f", 1:6), frequency = c(20, 16, 9, 9, 4, 1),
    score = c(20, 16, 9, 9, 4, 1),
    elbow_point = c("", "", "*", "", "", "")
  )
  oob_result <- frequency_result
  oob_result$score <- c(18.2, 15.4, 8.7, 8.7, 3.5, 0.8)
  expect_equal(
    .omicsbag_cep_selection(frequency_result, "middle")$selected_features,
    c("f1", "f2")
  )
  expect_equal(
    .omicsbag_cep_selection(oob_result, "middle")$selected_features,
    c("f1", "f2")
  )
})
