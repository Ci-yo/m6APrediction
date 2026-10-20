library(m6APrediction)

# A controlled score lets the test exercise threshold ties and display rounding
# independently of changes to the bundled Random Forest.
predict.contract_model <- function(object, newdata, type, ...) {
  cbind(Negative = 1 - object$p, Positive = rep(object$p, nrow(newdata)))
}
model <- structure(list(p = 0.5), class = "contract_model")
site <- data.frame(gc_content = 0.6, RNA_type = "mRNA", RNA_region = "CDS",
                   exon_length = 10, distance_to_junction = 8,
                   evolutionary_conservation = 0.8, DNA_5mer = "GGACA")
for (score in c(0.4996, 0.5, 0.5004, 0.8)) {
  model$p <- score
  batch <- prediction_multiple(model, site)
  single <- prediction_single(model, "GGACA", gc_content = 0.6,
                              exon_length = 10, distance_to_junction = 8,
                              evolutionary_conservation = 0.8)
  stopifnot(single$label == as.integer(score > 0.5),
            identical(single$prob_1, batch$predicted_m6A_prob),
            single$label == as.integer(batch$predicted_m6A_status == "Positive"))
}
expect_error <- function(expr) stopifnot(inherits(tryCatch({
  force(expr)
  NULL
}, error = identity), "error"))
expect_error(dna_encoding(c("GGACA", "AT")))
expect_error(dna_encoding(c("GGACA", NA_character_)))
expect_error(dna_encoding("GGACN"))
expect_error(prediction_multiple(model, site, threshold = NA_real_))
expect_error(prediction_multiple(model, site, threshold = 2))
expect_error(prediction_multiple(model, site[FALSE, ]))
bad <- site
bad$RNA_type <- "unknown"
expect_error(prediction_multiple(model, bad))
bad <- site
bad$gc_content <- NA_real_
expect_error(prediction_multiple(model, bad))

# Also exercise the real bundled model on the shipped example.
rf <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
example <- read.csv(system.file("extdata", "m6A_input_example.csv",
                               package = "m6APrediction"))
result <- prediction_multiple(rf, example)
stopifnot(nrow(result) == nrow(example),
          all(result$predicted_m6A_prob >= 0 & result$predicted_m6A_prob <= 1))
cat("Prediction contract checks passed.\n")
