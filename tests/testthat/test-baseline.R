# Results of the code as it was before the revamp, see _make_baseline.R.

baseline <- read.csv(test_path("baseline.csv"), stringsAsFactors = FALSE)

test_that("every case has saved results", {
  expect_setequal(unique(baseline$case), names(baseline_cases))
})

for (i in names(baseline_cases)) {
  test_that(paste("baseline:", i), {
    now <- flatten_case(baseline_cases[[i]]())
    old <- baseline[baseline$case == i, ]
    expect_identical(now$name, old$name)
    expect_close(now$value, old$value, old$name)
  })
}
