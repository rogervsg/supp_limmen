# Limmen Bight: tidal controls on proportional disturbance
# Preserves the original calculations, FDR families, plots, and filenames.

suppressPackageStartupMessages({
  library(openxlsx); library(dplyr); library(tidyr); library(purrr)
  library(ggplot2); library(ggrepel); library(readr)
})

# ---- settings ----
in_file <- "./data/tables/mixed_sparse_data.xlsx"
out_dir <- "./outputs/correlation_outputs"
plot_dir <- file.path(out_dir, "plots")
range_dir <- file.path(out_dir, "diagnostics")
walk(c(out_dir, plot_dir, range_dir), dir.create,
     recursive = TRUE, showWarnings = FALSE)

preds <- c("range", "mean")
report <- c("mixed_dead_prop", "avicennia_sparse_dead_prop")
all_resp <- c(
  "mixed_live", "mixed_dead", "mixed_dead_prop",
  "avicennia_sparse_live", "avicennia_sparse_dead",
  "avicennia_sparse_dead_prop", "rhizophora_live",
  "rhizophora_dead", "rhizophora_dead_prop",
  "avicennia_dense_live", "avicennia_dense_dead",
  "avicennia_dense_dead_prop"
)
windows <- list(`1993-2024` = c(1993, 2024), `2010-2018` = c(2010, 2018))
lags <- 0:2
method <- "spearman"

# ---- data ----
dat <- read.xlsx(in_file) |>
  mutate(year = as.integer(year)) |>
  arrange(year)

stopifnot(all(c("year", preds, all_resp) %in% names(dat)))

raw_data <- list(
  `1993-2024` = dat,
  `2010-2018` = filter(dat, between(year, 2010, 2018))
)

window_data <- function(name) {
  yrs <- windows[[name]]
  filter(dat, between(year, yrs[1], yrs[2]))
}

# ---- statistics ----
cor_stats <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  n <- sum(ok)
  if (n < 4) return(tibble(n, estimate = NA_real_, p_value = NA_real_))
  z <- suppressWarnings(cor.test(x[ok], y[ok], method = method, exact = FALSE))
  tibble(n, estimate = unname(z$estimate), p_value = z$p.value)
}

raw_all <- imap_dfr(raw_data, \(d, w)
                    expand_grid(predictor = preds, response = all_resp) |>
                      mutate(stats = map2(predictor, response,
                                          \(x, y) cor_stats(d[[x]], d[[y]]))) |>
                      unnest(stats) |>
                      mutate(window = w, method = method,
                             p_FDR_BH = p.adjust(p_value, "BH"), .before = 1)
)

raw <- filter(raw_all, response %in% report) |>
  select(window, predictor, response, n, method,
         estimate, p_value, p_FDR_BH)

write_csv(raw, file.path(out_dir,
                         "raw_correlations.csv"))

detrend <- function(year, x) resid(lm(x ~ year))

one_lag <- function(d, predictor, response, lag, analysis) {
  x <- d[[predictor]]
  y <- d[[response]]
  if (lag > 0) x <- dplyr::lag(x, lag)
  if (analysis == "detrended") {
    x <- detrend(d$year, x)
    y <- detrend(d$year, y)
  }
  cor_stats(x, y)
}

lagged_all <- imap_dfr(windows, \(yrs, w) {
  d <- window_data(w)
  expand_grid(
    predictor = preds, response = all_resp, lag = lags,
    analysis = c("raw", "detrended")
  ) |>
    mutate(stats = pmap(
      list(predictor, response, lag, analysis),
      \(predictor, response, lag, analysis)
      one_lag(d, predictor, response, lag, analysis)
    )) |>
    unnest(stats) |>
    mutate(window = w, .before = 1)
}) |>
  group_by(window, analysis, lag) |>
  mutate(p_FDR_BH = p.adjust(p_value, "BH")) |>
  ungroup() |>
  arrange(window, analysis, lag, p_FDR_BH)

lagged <- filter(lagged_all, response %in% report)

write_csv(lagged, file.path(
  out_dir, "detrended_correlations.csv"
))

# ---- plots ----
save_png <- function(p, path, width = 7, height = 5) {
  ggsave(path, p, width = width, height = height, dpi = 300)
}

raw_plot <- function(d, w, x, y) {
  s <- cor_stats(d[[x]], d[[y]])
  ggplot(d, aes(x = .data[[x]], y = .data[[y]])) +
    geom_point() +
    geom_smooth(method = "lm", se = FALSE) +
    theme_classic() +
    labs(
      title = paste0(w, ": ", y, " vs ", x), x = x, y = y,
      subtitle = sprintf(
        "%s rho = %s, p = %s, n = %s | FDR computed in table output",
        method,
        ifelse(is.na(s$estimate), "NA", formatC(s$estimate, digits = 3, format = "f")),
        ifelse(is.na(s$p_value), "NA", formatC(s$p_value, digits = 3, format = "e")),
        s$n
      )
    )
}

pwalk(expand_grid(window = names(raw_data), predictor = preds, response = report),
      \(window, predictor, response) {
        p <- raw_plot(raw_data[[window]], window, predictor, response)
        save_png(p, file.path(
          plot_dir, paste0(window, "_", response, "_vs_", predictor, ".png")
        ))
      })

diagnostic_plot <- function(d, predictor, response, lag = 0,
                            labels = TRUE, smooth = FALSE,
                            title = NULL, xlab = NULL) {
  d <- arrange(d, year) |>
    mutate(x = dplyr::lag(.data[[predictor]], lag))
  if (is.null(title)) title <- paste0(response, " vs ", predictor, " lag ", lag)
  if (is.null(xlab)) xlab <- paste0(predictor, " (t-", lag, ")")
  p <- ggplot(d, aes(x = x, y = .data[[response]], label = year)) +
    geom_point() + theme_classic() +
    labs(title = title, x = xlab, y = response)
  if (smooth) p <- p + geom_smooth(method = "lm", se = FALSE)
  if (labels) p <- p + geom_text_repel(size = 3, max.overlaps = 30)
  p
}

# Mean sea-level diagnostics: full period, both responses, lags 0-2
full <- window_data("1993-2024")
pwalk(expand_grid(response = report, lag = lags), \(response, lag) {
  p <- diagnostic_plot(full, "mean", response, lag)
  save_png(p, file.path(
    out_dir, paste0("/diagnostics/diag_meanLag", lag, "_vs_", response, ".png")
  ))
})

# Tidal-range diagnostics: both windows and responses
pwalk(expand_grid(window = names(windows), response = report),
      \(window, response) {
        p <- diagnostic_plot(
          window_data(window), "range", response,
          labels = TRUE, smooth = TRUE,
          title = paste0(window, ": ", response, " vs tidal range"),
          xlab = "Tidal range (range)"
        )
        save_png(
          p,
          file.path(range_dir,
                    paste0(window, "_", response, "_vs_range.png")),
          width = 7.5, height = 5.5
        )
      })

# ---- console summaries ----
raw |> arrange(p_FDR_BH) |> print(n = Inf)
lagged |> filter(!is.na(p_value)) |> arrange(p_FDR_BH) |> print(n = Inf)

message("Outputs saved to: ", normalizePath(out_dir))

