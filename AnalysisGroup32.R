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

# Figures:

# Figure 1: benchmark (average country) with its best fit line 
fig1 <- ggplot(bench, aes(Year, anom)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_point(colour = "grey35", size = 1.8) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "#C0392B",
              fill = "#C0392B", alpha = 0.15) +
  annotate("text", x = 1962, y = max(bench$anom) * 0.92, hjust = 0,
           label = sprintf("Trend: %.2f \u00B0C per decade", bench_slope * 10),
           colour = "#C0392B", fontface = "bold") +
  labs(title = "Average-country surface temperature change, 1961\u20132022",
       subtitle = "Anomaly relative to each country's 1961\u20131990 mean; line is the least squares fit",
       x = "Year", y = "Temperature anomaly (\u00B0C)") +
  theme_report
save_fig("fig1_benchmark_trend.png", fig1)

# Figure 2: histogram of country warming rates with normal (bell) curve ------
m_s <- mean(res$slope_dec); sd_s <- sd(res$slope_dec); bw <- 0.025
cat("\nShapiro-Wilk normality test on country slopes:\n")
print(shapiro.test(res$slope_dec))

fig2 <- ggplot(res, aes(slope_dec)) +
  geom_histogram(binwidth = bw, fill = "#9AA5AB", colour = "white") +
  stat_function(fun = function(x) dnorm(x, m_s, sd_s) * nrow(res) * bw,
                xlim = c(0, 0.5), n = 300, colour = "#C0392B", linewidth = 1.1) +
  coord_cartesian(xlim = c(0, 0.5)) +
  geom_vline(xintercept = bench_slope * 10, linetype = "dashed") +
  annotate("text", x = bench_slope * 10, y = Inf, vjust = 1.5, hjust = -0.1,
           label = "Benchmark", size = 3.5) +
  labs(title = "Distribution of country warming rates, 1961\u20132022",
       subtitle = sprintf("Red curve: normal distribution (mean %.2f, SD %.2f \u00B0C per decade); dashed line: benchmark",
                          m_s, sd_s),
       x = "Warming rate (\u00B0C per decade)", y = "Number of countries") +
  theme_report
save_fig("fig3_slope_histogram_normal.png", fig2)

# Figure 2b: same histogram coloured by group -------------------------------
fig2b <- ggplot(res, aes(slope_dec, fill = group)) +
  geom_histogram(binwidth = bw, colour = "white") +
  geom_vline(xintercept = bench_slope * 10, linetype = "dashed", linewidth = 0.8) +
  scale_fill_manual(values = cols, name = NULL) +
  labs(title = "Country warming rates by significance group",
       subtitle = "Dashed line: average-country benchmark",
       x = "Warming rate (\u00B0C per decade)", y = "Number of countries") +
  theme_report
save_fig("fig3b_slope_histogram_groups.png", fig2b)


# Figure 3: fastest and slowest 15 countries, with 95% intervals --------------
extremes <- bind_rows(head(res, 15), tail(res, 15)) %>%
  mutate(Country = factor(Country, levels = rev(Country)))

fig3 <- ggplot(extremes, aes(slope_dec, Country, colour = group)) +
  geom_vline(xintercept = bench_slope * 10, linetype = "dashed") +
  geom_linerange(aes(xmin = ci_low, xmax = ci_high)) +
  geom_point(size = 2) +
  scale_colour_manual(values = cols, name = NULL, drop = FALSE) +
  labs(title = "Fastest- and slowest-warming countries, 1961\u20132022",
       subtitle = "Points: warming rate with 95% interval; dashed line: benchmark",
       x = "Warming rate (\u00B0C per decade)", y = NULL) +
  theme_report
save_fig("fig4_fastest_slowest.png", fig3, h = 8)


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


# Contingency Table 
# Each country is simply labelled "Faster" or "Slower" than the average-country
# benchmark in each half of the period (is its slope above or below the
# benchmark slope for that half?). No significance test is involved.
#   H0: being faster in the later period is independent of being faster earlier
#   H1: the two are associated
vs_benchmark <- function(d, label) {
  b_slope <- unname(coef(lm(anom ~ Year, data = d %>% group_by(Year) %>%
                              summarise(anom = mean(anom), .groups = "drop")))["Year"])
  d %>%
    group_by(Country) %>%
    summarise(slope = unname(coef(lm(anom ~ Year))["Year"]), .groups = "drop") %>%
    mutate(!!label := factor(ifelse(slope > b_slope, "Faster", "Slower"),
                             levels = c("Faster", "Slower"))) %>%
    select(Country, all_of(label))
}
e2 <- vs_benchmark(filter(df, Year <= 1991), "early")
l2 <- vs_benchmark(filter(df, Year >= 1992), "late")
both2 <- inner_join(e2, l2, by = "Country")

tab2 <- table(`1961-1991` = both2$early, `1992-2022` = both2$late)
cat("\nSimple 2 x 2 table (rows: 1961-1991, columns: 1992-2022):\n")
print(addmargins(tab2))
cat("\nExpected counts if H0 were true (all should be 5 or more):\n")
print(round(chisq.test(tab2)$expected, 1))
print(chisq.test(tab2))   # R applies a continuity correction to 2 x 2 tables
write.csv(as.data.frame.matrix(addmargins(tab2)),
          file.path(out_dir, "contingency_table_2x2.csv"))

cat("\nDone. Figures and country_warming_rates.csv saved in:", normalizePath(out_dir), "\n")
