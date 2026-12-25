# Kaplan-Meier survival curves for the three TCGA cohorts, in R.
# Run from the top folder of the repository:  Rscript R/km_curves.R
# Needs two packages:  install.packages(c("survival", "ggplot2"))

library(survival)
library(ggplot2)

# 1. Load the three clean files and stack them ------------------------------

colon   <- read.csv("Clean/coad_clean.csv")
rectum  <- read.csv("Clean/read_clean.csv")
stomach <- read.csv("Clean/stad_clean.csv")

colon$cancer   <- "Colon"
rectum$cancer  <- "Rectum"
stomach$cancer <- "Stomach"

patients <- rbind(colon, rectum, stomach)
cancers  <- c("Colon", "Rectum", "Stomach")
patients$cancer <- factor(patients$cancer, levels = cancers)

# 2. Kaplan-Meier curves by cancer ------------------------------------------

# survival_time is in days. event is 1 for a death and 0 for a censored patient.
fit <- survfit(Surv(survival_time, event) ~ cancer, data = patients)

medians <- summary(fit)$table[, "median"]

# 3. Log-rank test of survival by stage, within each cancer -----------------

# read.csv loads a missing stage as "" and not as NA, so is.na() would keep
# those rows and survdiff would treat them as a fifth stage group.
stage_test <- function(name) {
  staged <- subset(patients, cancer == name & stage != "")
  test   <- survdiff(Surv(survival_time, event) ~ stage, data = staged)
  df     <- length(test$n) - 1
  pchisq(test$chisq, df, lower.tail = FALSE)
}

results <- data.frame(
  cancer        = cancers,
  patients      = as.vector(table(patients$cancer)),
  deaths        = as.vector(tapply(patients$event, patients$cancer, sum)),
  median_days   = as.vector(medians),
  staged        = as.vector(table(patients$cancer[patients$stage != ""])),
  stage_p_value = signif(sapply(cancers, stage_test), 2)
)
print(results, row.names = FALSE)

# 4. Draw the curves --------------------------------------------------------

# One row per step of each curve, plus a starting point at 100% on day 0.
curves <- data.frame(
  cancer   = factor(rep(cancers, fit$strata), levels = cancers),
  time     = fit$time,
  survival = fit$surv,
  lower    = fit$lower,
  upper    = fit$upper
)
start  <- data.frame(cancer = factor(cancers, levels = cancers),
                     time = 0, survival = 1, lower = 1, upper = 1)
curves <- rbind(start, curves)
curves <- curves[order(curves$cancer, curves$time), ]

# Each step holds its value until the next time point in the same cancer.
curves$next_time <- ave(curves$time, curves$cancer,
                        FUN = function(t) c(t[-1], t[length(t)]))

# Patients still being followed at each labelled time.
ticks   <- seq(0, 4000, by = 1000)
risk    <- summary(fit, times = ticks, extend = TRUE)
at_risk <- data.frame(
  cancer = factor(rep(cancers, each = length(ticks)), levels = cancers),
  time   = risk$time,
  n      = risk$n.risk
)
at_risk$y <- -0.36 - 0.07 * (as.integer(at_risk$cancer) - 1)

colours <- c(Colon = "#1E6091", Rectum = "#2A9D8F", Stomach = "#E63946")
lines   <- c(Colon = "solid", Rectum = "longdash", Stomach = "dotdash")
labels  <- paste0(cancers, " (median ", format(medians, big.mark = ",", trim = TRUE), " days)")

plot <- ggplot(curves, aes(time, survival, colour = cancer)) +
  geom_hline(yintercept = 0.5, colour = "grey75", linewidth = 0.4) +
  geom_rect(aes(xmin = time, xmax = next_time, ymin = lower, ymax = upper, fill = cancer),
            colour = NA, alpha = 0.13, show.legend = FALSE) +
  geom_step(aes(linetype = cancer), linewidth = 0.8) +
  annotate("text", x = -330, y = -0.28, label = "Number at risk", hjust = 1, size = 3.2) +
  geom_text(data = at_risk, aes(y = y, label = n), size = 3.2, show.legend = FALSE) +
  geom_text(data = subset(at_risk, time == 0), aes(x = -330, y = y, label = cancer),
            hjust = 1, size = 3.2, show.legend = FALSE) +
  scale_colour_manual(values = colours, labels = labels) +
  scale_linetype_manual(values = lines, labels = labels) +
  scale_fill_manual(values = colours) +
  scale_x_continuous(breaks = ticks, labels = format(ticks, big.mark = ",", trim = TRUE)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), labels = paste0(seq(0, 100, 25), "%")) +
  coord_cartesian(xlim = c(0, 4500), ylim = c(0, 1), clip = "off") +
  labs(title = "Overall survival by cancer, TCGA cohorts",
       x = "Days since diagnosis", y = "Patients surviving",
       colour = NULL, linetype = NULL) +
  theme_classic(base_size = 11) +
  theme(legend.position = "top", legend.justification = "left",
        legend.direction = "vertical", legend.key.width = unit(1.2, "cm"),
        plot.margin = margin(8, 14, 78, 52))

ggsave("R/km_curves.png", plot, width = 7, height = 5.8, dpi = 300, bg = "white")
