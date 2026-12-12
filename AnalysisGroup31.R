#Group 31 Statistical Analysis.
library(readr)
library(dplyr)
library(ggplot2)

dir.create("outputs", showWarnings = FALSE)

#Loading data and cleaning
df <- read_csv("long_format_annual_surface_temp.csv", show_col_types = FALSE) %>%
  filter(Country != "World") %>%
  mutate(Year = as.integer(sub("^F", "", Year))) %>%
  group_by(Country) %>%
  filter(n() == 62) %>%
  mutate(anom = Temperature - mean(Temperature[Year >= 1961 & Year <= 1990])) %>%
  ungroup()

#Benchmark (mean across all countries per year)
bench <- df %>%
  group_by(Year) %>%
  summarise(anom = mean(anom), .groups = "drop")

bench_fit <- lm(anom ~ Year, data = bench)
bench_slope <- coef(bench_fit)["Year"]
bench_dec <- bench_slope * 10
summary(bench_fit)

# Best fit linear model per country and test slope against benchmark
get_slope <- function(g) {
  m <- lm(anom ~ Year, data = g)
  s <- summary(m)$coefficients
  est <- s["Year", "Estimate"]
  se <- s["Year", "Std. Error"]
  df_res <- m$df.residual
  
  t_val <- (est - bench_slope) / se
  p_val <- 2 * pt(-abs(t_val), df = df_res)
  t_crit <- qt(0.975, df = df_res)
  
  tibble(
    slope_dec = est * 10,
    ci_low = (est - t_crit * se) * 10,
    ci_high = (est + t_crit * se) * 10,
    t_stat = t_val,
    p_value = p_val,
    r2 = summary(m)$r.squared
  )
}

res <- df %>%
  group_by(Country, ISO2) %>%
  group_modify(~ get_slope(.x)) %>%
  ungroup() %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH"),
    group = case_when(
      p_adj < 0.05 & t_stat > 0 ~ "Significantly faster",
      p_adj < 0.05 & t_stat < 0 ~ "Significantly slower",
      TRUE ~ "Not different from average"
    ),
    group = factor(group, levels = c("Significantly faster",
                                   "Not different from average",
                                   "Significantly slower"))
  ) %>%
  arrange(desc(slope_dec))

write_csv(res, "outputs/country_warming_rates.csv")
table(res$group)
head(res, 10)
tail(res, 10)

shapiro.test(res$slope_dec)
t.test(res$slope_dec, mu = bench_dec)

# Plots (Visualization Specifications)
cols <- c("Significantly faster" = "#C0392B",
          "Not different from average" = "#9AA5AB",
          "Significantly slower" = "#2471A3")


# Figures:
#Average Country Surface temperature Against benchmark
fig1 <- ggplot(bench, aes(Year, anom)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_point(colour = "grey35", size = 1.8) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "#C0392B", fill = "#C0392B", alpha = 0.15) +
  annotate("text", x = 1962, y = 1.25, hjust = 0,
           label = paste0("Trend: ", round(bench_dec, 2), " C per decade"),
           colour = "#C0392B", fontface = "bold") +
  labs(title = "Average-country surface temperature change, 1961-2022",
       subtitle = "Anomaly relative to 1961-1990 mean",
       x = "Year", y = "Temperature anomaly (C)") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())

ggsave("outputs/fig1_benchmark_trend.png", fig1, width = 8, height = 5, dpi = 300, bg = "white")

m_s <- mean(res$slope_dec)
sd_s <- sd(res$slope_dec)
bw <- 0.025

#Histogram of Country warming rates
fig2 <- ggplot(res, aes(slope_dec)) +
  geom_histogram(binwidth = bw, fill = "#9AA5AB", colour = "white") +
  stat_function(fun = function(x) dnorm(x, m_s, sd_s) * nrow(res) * bw,
                xlim = c(0, 0.5), n = 300, colour = "#C0392B", linewidth = 1.1) +
  geom_vline(xintercept = bench_dec, linetype = "dashed") +
  labs(title = "Distribution of country warming rates, 1961-2022",
       subtitle = paste0("Mean = ", round(m_s, 2), ", SD = ", round(sd_s, 2), " C per decade"),
       x = "Warming rate (C per decade)", y = "Number of countries") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())

ggsave("outputs/fig2_slope_histogram_normal.png", fig2, width = 8, height = 5, dpi = 300, bg = "white")

extremes <- bind_rows(head(res, 15), tail(res, 15)) %>%
  mutate(Country = factor(Country, levels = rev(Country)))

#Fastest slowing and warming 
fig3 <- ggplot(extremes, aes(slope_dec, Country, colour = group)) +
  geom_vline(xintercept = bench_dec, linetype = "dashed") +
  geom_linerange(aes(xmin = ci_low, xmax = ci_high)) +
  geom_point(size = 2) +
  scale_colour_manual(values = cols, name = NULL, drop = FALSE) +
  labs(title = "Fastest- and slowest-warming countries, 1961-2022",
       subtitle = "Points: warming rate with 95% CI; dashed line: benchmark",
       x = "Warming rate (C per decade)", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

ggsave("outputs/fig3_fastest_slowest.png", fig3, width = 8, height = 8, dpi = 300, bg = "white")

# 3x3 contingency table comparing 1961-1991 vs 1992-2022 tertiles
early <- df %>%
  filter(Year <= 1991) %>%
  group_by(Country) %>%
  summarise(s1 = coef(lm(anom ~ Year))["Year"], .groups = "drop") %>%
  mutate(early_grp = factor(ntile(s1, 3), labels = c("Low", "Middle", "High")))

late <- df %>%
  filter(Year >= 1992) %>%
  group_by(Country) %>%
  summarise(s2 = coef(lm(anom ~ Year))["Year"], .groups = "drop") %>%
  mutate(late_grp = factor(ntile(s2, 3), labels = c("Low", "Middle", "High")))

periods <- inner_join(early, late, by = "Country")
tab <- table(`1961-1991` = periods$early_grp, `1992-2022` = periods$late_grp)
addmargins(tab)

chi <- chisq.test(tab)
chi$expected
chi

write.csv(as.data.frame.matrix(addmargins(tab)), "outputs/contingency_table_3x3.csv")

