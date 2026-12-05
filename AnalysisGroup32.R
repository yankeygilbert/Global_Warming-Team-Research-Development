# =============================================================================
# Country surface temperature trends, 1961-2022
# Question: how has the rate of warming differed across countries, and which
# countries have warmed significantly faster or slower than the average country?
#
# Input : long_format_annual_surface_temp.csv  (Country, ISO2, Year, Temperature)
# Output: figures (PNG) and tables (CSV) in the "outputs" folder
# =============================================================================
library(readr)
library(dplyr)
library(ggplot2)
library(scales)

data_file <- "long_format_annual_surface_temp.csv"
out_dir   <- "outputs"
dir.create(out_dir, showWarnings = FALSE)

# Data Cleaning : Stripping 'F' on year and making it a number
df <- read_csv(data_file, show_col_types = FALSE) %>%
  mutate(Year = as.integer(sub("^F", "", Year)))

#Surface Temeprature Anomally calculation for all 181 countries against a chosen benchmark (1961 - 1990)
df <- df %>%
  group_by(Country) %>%
  mutate(anom = Temperature - mean(Temperature[Year >= 1961 & Year <= 1990])) %>%
  ungroup()

#average-country benchmark (from 1961-1990) for all year (1961 -2022)
bench <- df %>%
  group_by(Year) %>%
  summarise(anom = mean(anom), .groups = "drop")

# best fit to calculate warming rate from computed year averages.
  bench_fit  <- lm(anom ~ Year, data = bench)
  bench_coef <- summary(bench_fit)$coefficients
  bench_slope <- bench_coef["Year", "Estimate"]
  bench_se    <- bench_coef["Year", "Std. Error"]

#Auto Correlation correction 
adjust_se <- function(fit, se) {
  r <- acf(residuals(fit), lag.max = 1, plot = FALSE)$acf[2]
  r <- max(min(r, 0.95), 0)          # keep it in a sensible range
  list(se = se * sqrt((1 + r) / (1 - r)), r = r)
}
bench_adj <- adjust_se(bench_fit, bench_se)

cat(sprintf("Benchmark warming rate: %.3f C per decade (SE %.3f, adjusted SE %.3f)\n\n",
            bench_slope * 10, bench_se * 10, bench_adj$se * 10))

# One best for line per country , then compare against benchmark warming rate 

# For each country:
#   slope      = warming rate (C per year); x10 gives C per decade
#   se         = how much the slope could wobble by chance (noisier data = bigger)
#   se_adj     = se inflated for year-to-year linkage: a warm year tends to be
#                followed by another warm year, so the data carry less
#                independent information than the plain formula assumes.
#   z          = (country slope - benchmark slope) / combined uncertainty
#                beyond about +/-2 means "unlikely to be chance"
fit_country <- function(g) {
  fit <- lm(anom ~ Year, data = g)
  co  <- summary(fit)$coefficients
  adj <- adjust_se(fit, co["Year", "Std. Error"])
  tibble(slope  = co["Year", "Estimate"],
         se     = co["Year", "Std. Error"],
         se_adj = adj$se,
         r_lag1 = adj$r,
         r2     = summary(fit)$r.squared)
        
}

classify_trends <- function(d) {
  b    <- d %>% group_by(Year) %>% summarise(anom = mean(anom), .groups = "drop")
  bf   <- lm(anom ~ Year, data = b)
  bs   <- unname(coef(bf)["Year"])
  bse  <- adjust_se(bf, summary(bf)$coefficients["Year", "Std. Error"])$se

  d %>%
    group_by(Country, ISO2) %>%
    group_modify(~ fit_country(.x)) %>%
    ungroup() %>%
    mutate(
      slope_dec = slope * 10,
      ci_low    = (slope - 1.96 * se_adj) * 10,
      ci_high   = (slope + 1.96 * se_adj) * 10,
      z         = (slope - bs) / sqrt(se_adj^2 + bse^2),
      p_value   = 2 * pnorm(-abs(z)),
   
      p_adj     = p.adjust(p_value, method = "BH"),
      group = case_when(
        p_adj < 0.05 & z > 0 ~ "Significantly faster",
        p_adj < 0.05 & z < 0 ~ "Significantly slower",
        TRUE                 ~ "Not different from average"
      ),
      group = factor(group, levels = c("Significantly faster",
                                       "Not different from average",
                                       "Significantly slower"))
    )
}

# Hypotheses tested for each country (two-sided):
#   H0: the country's warming rate equals the average-country benchmark rate
#   H1: the country's warming rate differs from the benchmark rate
res <- classify_trends(df) %>% arrange(desc(slope_dec))

write_csv(res, file.path(out_dir, "country_warming_rates.csv"))

cat("Countries by group:\n"); print(table(res$group))
cat("\nTop 10 fastest-warming:\n")
print(res %>% select(Country, slope_dec, z, p_adj) %>% head(10))
cat("\nTop 10 slowest-warming:\n")
print(res %>% select(Country, slope_dec, z, p_adj) %>% tail(10))
cat("\nSlope summary across countries (C per decade):\n")

# Colours used across figures
cols <- c("Significantly faster"       = "#C0392B",
          "Not different from average" = "#9AA5AB",
          "Significantly slower"       = "#2471A3")

theme_report <- theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank(),
        legend.position = "bottom")

save_fig <- function(name, plot, w = 8, h = 5) {
  ggsave(file.path(out_dir, name), plot, width = w, height = h, dpi = 300, bg = "white")
}

#Abdul Rasheed
# Figure 4: all countries ranked by z score -----------------------------------
fig4 <- ggplot(res, aes(reorder(Country, z), z, fill = group)) +
  geom_col() +
  geom_hline(yintercept = c(-2, 2), linetype = "dotted") +
  scale_fill_manual(values = cols, name = NULL) +
  labs(title = "How far each country's warming rate sits from the benchmark",
       subtitle = "z score = difference in slopes divided by combined uncertainty",
       x = "Countries (ranked)", y = "z score") +
  theme_report +
  theme(axis.text.x = element_blank(), panel.grid.major.x = element_blank())
save_fig("fig6_z_scores.png", fig4)

