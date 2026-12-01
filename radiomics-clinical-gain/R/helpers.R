# Helper functions shared by the analysis documents: text cleaning, number
# formatting, date parsing, recoding audits, HTML tables and the AUC.

# Removes accents and extra spaces and converts to lower case,
# so that spellings such as " Não " and "nao" are treated as the same value.
normalize_text <- function(x) {
  x <- stringi::stri_trans_general(x, "Latin-ASCII")
  tolower(stringr::str_squish(x))
}

# Formats numbers with a fixed number of decimal places.
fmt <- function(x, digits = 3) {
  formatC(x, format = "f", digits = digits, big.mark = ",")
}

# Formats p-values.
fmt_p <- function(p) {
  ifelse(is.na(p), "",
         ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))
}

# Parses dates written as dd/mm/yy or dd/mm/yyyy.
parse_br_date <- function(x) {
  out <- rep(as.Date(NA), length(x))
  four <- !is.na(x) & stringr::str_detect(x, "^\\d{1,2}/\\d{1,2}/\\d{4}$")
  two  <- !is.na(x) & stringr::str_detect(x, "^\\d{1,2}/\\d{1,2}/\\d{2}$")
  out[four] <- as.Date(x[four], format = "%d/%m/%Y")
  out[two]  <- as.Date(x[two],  format = "%d/%m/%y")
  out
}

# Recoding audit: how many times each original value became each final value.
recoding_audit <- function(original, final, variable) {
  tibble::tibble(variable = variable,
                 original_value = ifelse(is.na(original), "(empty)", as.character(original)),
                 final_value    = ifelse(is.na(final), "(missing)", as.character(final))) %>%
    dplyr::count(variable, original_value, final_value, name = "n") %>%
    dplyr::arrange(final_value, original_value)
}

# Standard HTML table.
show_table <- function(df, caption = NULL, ...) {
  knitr::kable(df, caption = caption, ...) %>%
    kableExtra::kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                              full_width = FALSE)
}

# AUC from the Mann-Whitney statistic: the probability that a case scores higher
# than a non-case, with ties counted as one half.
auc_mw <- function(score, y) {
  r  <- rank(score)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
