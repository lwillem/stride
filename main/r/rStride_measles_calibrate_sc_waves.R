#!/usr/bin/env Rscript
#############################################################################
#  This file is part of the Stride software.
#  It is free software: you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation, either version 3 of the License, or any
#  later version.
#  The software is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#  You should have received a copy of the GNU General Public License
#  along with the software. If not, see <http://www.gnu.org/licenses/>.
#  see http://www.gnu.org/licenses/.
#
#  Copyright 2026, Manansala R, Willem L
#############################################################################
#
# SPARTANBURG (SC) 2025-26 MEASLES OUTBREAK: CALIBRATION BY WAVE, STEP BY STEP
#
# The outbreak had two waves in the DPH weekly case data (by onset week):
#   wave 1  Sep 21 2025 - Jan 3 2026   slow growth, 210 cases
#   wave 2  Jan 4 - Jan 31 2026        holiday surge, 656 cases (866 in total)
# After Jan 31 the cases plateau (131 more until Mar 14). This script fits the
# model to the two waves only: the simulations stop shortly after Jan 31 and
# no week after Jan 31 is used. Per wave it estimates the effective
# reproduction number R from the data and from the model in the same way, so
# the calibrated model can later be compared between regions by its R.
#
# It builds on rStride_measles_calibrate_sc.R: the population (step 1), the
# disease file (step 2), the hesitancy and school clusters (step 2b) and the
# adult susceptibility factor (step 3) are read from that script's calib_dir
# and are not refitted here.
#
#   STEP W0  settings (run every session)
#   STEP W1  effective R from the DPH data, per period and per week
#            (Cori method on weekly onsets; growth rate per wave)
#   STEP W2  wave 1: tracing efficiency "other"   targets: weekly cases to Jan 3,
#                                                   R of wave 1, share traced
#   STEP W3  wave 2: the holiday surge (extra community and school contacts,
#            imported cases, tracing pause)       targets: weekly cases to Jan 31,
#                                                   rise Jan 4-31, R of the burst
#   STEP W4  check run: best setting and no surge, 100 seeds; R per period in data
#            and model; the values to use later
#   (STEP W5 comparison between regions: later)
#
# HOW TO USE
#   - Run from the main project folder (opt/stride), e.g. in RStudio with
#     opt/stride as working directory.
#   - Run STEP W0, then ONE step at a time; read the "CHECK BEFORE CONTINUING"
#     list of a step before running the next one.
#   - Steps 1-3 and 2b are read from base_calib_dir (inputs); every step of this
#     script writes its results to waves_dir (a new folder per day) and the next
#     step reads them from there. You can close R between steps: run STEP W0 again
#     first, and on another day set waves_dir to the folder of the earlier steps.
#   - Run folders are deleted after they have been read (keep_run_output).
#
# HOW R IS ESTIMATED (the same calculations for data and model)
#   Serial interval (onset to onset): gamma, mean 11.7 days (Vink et al., Am J
#   Epidemiol 2014;180:865-875), sd 2.6 days (Chapin 1925 household data, as
#   used by Chin et al. 2020). On weekly data it is turned into weights w_j
#   for a lag of j weeks.
#   Cori method (Cori et al., Am J Epidemiol 2013), weekly:
#     infection pressure  Lambda_t = sum_j w_j * I_(t-j)    (I = cases per week)
#     R over a window     (a + sum I_t) / (1/b + sum Lambda_t), prior gamma(a = 1, b = 5)
#     per period (onset weeks):
#       wave 1   Sep 28 - Jan 3   slow growth
#       burst    Jan 4-10         the holiday burst: one generation (target of step W3,
#                                 and the R to compare between regions later)
#       rise     Jan 4-17         the two rising weeks together
#       decline  Jan 18-31        after the peak
#     per week: a 2-week window
#   Growth rate (wave 1 and rise): Poisson regression of weekly cases on the week in
#     the growth phase -> r per day -> R = (1 + r s^2/m)^(m^2/s^2)
#     (Wallinga & Lipsitch, Proc R Soc B 2007; gamma serial interval, mean m, sd s)
#   Model only: R from the transmission tree = mean number of persons infected
#     by each case infected in a period (by infection date; the "true" R in the
#     model, which checks the estimators): wave 1, burst, decline.
#   All cases count as local cases (the data do not say which were imported).
#
# rStride functions used (the model interface, not defined here):
#   get_default_param(), .rstride$get_full_grid_exp_design(), run_rStride()
#############################################################################


#############################################################################
## STEP W0: SETTINGS  (run at the start of every R session)              ####
#############################################################################
# PURPOSE  Define every input in one place; read the results of steps 1-3 of
#          rStride_measles_calibrate_sc.R.
# INPUTS   base_calib_dir: step1_population.csv, step2_disease.csv,
#          step2b_best.csv, step3_adult_factor.csv
# OUTPUTS  objects in the R session only; creates waves_dir

rm(list = ls())
source('./bin/rstride/rStride.R')

## ---- folders ----
# base_calib_dir: INPUTS only. The calib_dir of rStride_measles_calibrate_sc.R with the
#   results of steps 1-3 and 2b (population, disease file, hesitancy and clusters,
#   adult immunity file). Change it only after rerunning those steps (new population,
#   contact matrix, immunity files, exemption rates or school targets).
# waves_dir: OUTPUTS of this script, one folder per day. To continue on another day,
#   set waves_dir to the folder of the earlier steps (W2 reads W1, W3 reads W2, ...).
base_calib_dir       <- "sim_output/2026-12-07_calibration_SC"
waves_dir            <- paste0("sim_output/", Sys.Date(), "_waves_SC")
for (base_file in c("step1_population.csv", "step2_disease.csv", "step2b_best.csv", "step3_adult_factor.csv")) {
  if (!file.exists(file.path(base_calib_dir, base_file))) stop(file.path(base_calib_dir, base_file), " not found: check base_calib_dir")
}
num_parallel_workers <- 3
keep_run_output      <- FALSE   # TRUE: keep the run folders (event logs) after a step has read them
dir.create(waves_dir, showWarnings = FALSE, recursive = TRUE)

## ---- results of steps 1-3 and 2b ----
base_pop     <- read.csv(file.path(base_calib_dir, "step1_population.csv"), stringsAsFactors = FALSE)
base_disease <- read.csv(file.path(base_calib_dir, "step2_disease.csv"), stringsAsFactors = FALSE)
base_2b      <- read.csv(file.path(base_calib_dir, "step2b_best.csv"), stringsAsFactors = FALSE)
base_adult   <- read.csv(file.path(base_calib_dir, "step3_adult_factor.csv"), stringsAsFactors = FALSE)
cat(sprintf("[W0] population %s\n[W0] disease %s (p = %.4f)\n[W0] uptake %.2f, %d cluster schools, cluster rate %.2f\n[W0] adult file %s\n",
            base_pop$pop_file, base_disease$disease_file, base_disease$transmission_probability,
            base_2b$vaccine_hesitancy_uptake, base_2b$vaccine_hesitancy_num_clusters,
            base_2b$vaccine_hesitancy_cluster_rate, base_adult$adult_file))

## ---- input files (as in rStride_measles_calibrate_sc.R) ----
contact_file  <- "data/contacts_usa/contact_matrix_usa_sc_spartanburg_c1000_v2.xml"
holidays_file <- "data/calendar_USA_2023_2026_measles.csv"
child_file    <- "data/immunity_6region/immunity_measles_child_SC.xml"

## ---- fixed parameters (as in rStride_measles_calibrate_sc.R; keep the two in sync) ----
fixed <- list(
  r0                                 = 12,            # DPH: "12 to 18 non-immune contacts"; lower end
  start_date                         = "2025-09-15",  # assumption: ~1 week before the first outbreak cases
  num_infected_seeds                 = 1,
  seeding_age_min                    = 1,
  seeding_age_max                    = 17,
  contact_tracing_date               = "2025-10-02",  # outbreak declared (DPH)
  vaccine_hesitancy_rate             = 0.14,          # ASPE, Spartanburg
  vaccine_hesitancy_cluster_pooltype = "School",
  vaccine_hesitancy_cluster_uptake   = 0,
  detection_probability              = 0.9,           # assumption
  tracing_efficiency_household       = 0.95,          # assumption
  delay_isolation_index              = 3,             # assumption
  delay_contact_tracing              = 1,             # assumption
  case_finding_capacity              = 10000,         # keep < 1e5: R writes 100000 as "1e+05", C++ reads 1
  test_false_negative                = 0,
  isolation_duration_index           = 7,
  isolation_duration_contact         = 21             # DPH: 21-day quarantine
)

## ---- DPH weekly cases (by onset week, published 2026-04-27) ----
obs <- data.frame(week_start = as.Date(c(
  "2025-09-21","2025-09-28","2025-10-05","2025-10-12","2025-10-19","2025-10-26","2025-11-02","2025-11-09",
  "2025-11-16","2025-11-23","2025-11-30","2025-12-07","2025-12-14","2025-12-21","2025-12-28","2026-01-04",
  "2026-01-11","2026-01-18","2026-01-25","2026-02-01","2026-02-08","2026-02-15","2026-02-22","2026-03-01",
  "2026-03-08")),
  new_cases = c(1,4,3,12,5,9,9,3,10,23,24,33,14,24,36,186,203,172,95,71,17,23,13,2,5))
obs$date <- obs$week_start + 6                  # last day (Saturday) of the week
if (sum(obs$new_cases) != 997) stop("obs: weekly cases do not add up to 997")

## ---- waves and cutoff ----
obs_cutoff  <- as.Date("2026-01-31")            # last week used (cases plateau after this): 866 cases
wave1_end   <- as.Date("2026-01-03")            # last day of wave 1: 210 cases
obs_w       <- obs[obs$date <= obs_cutoff, ]    # the 19 weeks used
obs_w$cum_cases <- cumsum(obs_w$new_cases)
n_weeks     <- nrow(obs_w)
week_cols   <- paste0("inc_", format(obs_w$date, "%Y%m%d"))   # weekly cases (model columns)
cum_cols    <- paste0("cum_", format(obs_w$date, "%Y%m%d"))   # cumulative cases (model columns)
# Cori windows: wave 1 starts in week 2 (week 1 has no earlier cases, so no infection pressure)
wave1_weeks <- which(obs_w$date <= wave1_end)[-1]                            # weeks 2-15
wave2_weeks <- which(obs_w$week_start > wave1_end & obs_w$date <= obs_cutoff)  # weeks 16-19: cases of wave 2
# Cori periods (onset weeks); wave 1 above
burst_weeks   <- which(obs_w$week_start == as.Date("2026-01-04"))                                           # week 16: Jan 4-10
rise_weeks    <- which(obs_w$week_start > wave1_end & obs_w$date <= as.Date("2026-01-17"))                  # weeks 16-17
decline_weeks <- which(obs_w$week_start >= as.Date("2026-01-18") & obs_w$date <= obs_cutoff)                # weeks 18-19
# growth phase of each wave (growth-rate method)
growth1_weeks <- which(obs_w$week_start >= as.Date("2025-09-28") & obs_w$date <= wave1_end)        # Sep 28 - Jan 3
growth2_weeks <- which(obs_w$week_start >= as.Date("2025-12-21") & obs_w$date <= as.Date("2026-01-17"))  # Dec 21 - Jan 17: rise to the peak
obs_rise2   <- sum(obs_w$new_cases[wave2_weeks])                              # 656
# model: waves by INFECTION date, for the transmission-tree R
# (onset ~9-18 days after infection, so wave-1 infections end ~2 weeks before wave1_end)
# (onset ~9-18 days, mean 12.8, after infection: these infection windows roughly
#  match the onset weeks of the Cori periods; the decline window ends Jan 12 so that
#  the persons infected by these cases are infected before the runs stop on Jan 31)
tree_wave1_inf   <- c(as.Date("2025-09-15"), as.Date("2025-12-19"))
tree_burst_inf   <- c(as.Date("2025-12-20"), as.Date("2025-12-31"))
tree_decline_inf <- c(as.Date("2026-01-05"), as.Date("2026-01-12"))
# simulation length: wave 1 runs (step W2) stop on Jan 10, so that the persons infected
# by the last wave-1 cases are in the event log (tree R); wave 2 runs (W3, W4) stop at
# the cutoff, Jan 31 (no simulated day after the cutoff)
num_days_wave1 <- as.numeric(as.Date("2026-01-10") - as.Date(fixed$start_date)) + 1   # 118
num_days_wave2 <- as.numeric(obs_cutoff - as.Date(fixed$start_date)) + 1              # 139

## ---- serial interval and Cori weights ----
si_mean <- 11.7    # days; Vink et al. 2014
si_sd   <- 2.6     # days; Chapin 1925 household data
cori_a  <- 1       # gamma prior for R: shape (EpiEstim default: mean 5, sd 5)
cori_b  <- 5       # gamma prior for R: scale
# daily serial-interval probabilities (days 1-60), grouped into week lags j = 1..8:
# lag j = days 7j-3 .. 7j+3; days 1-3 (lag 0) are dropped and the weights rescaled
si_days    <- 1:60
si_p_day   <- pgamma(si_days + 0.5, shape = (si_mean / si_sd)^2, rate = si_mean / si_sd^2) -
              pgamma(si_days - 0.5, shape = (si_mean / si_sd)^2, rate = si_mean / si_sd^2)
si_lag     <- round(si_days / 7)
si_w       <- tapply(si_p_day, factor(si_lag, levels = 0:9), sum)[as.character(1:8)]
si_w[is.na(si_w)] <- 0
si_w       <- si_w / sum(si_w)
# lag matrix: Lambda = cori_L %*% weekly cases
cori_L <- matrix(0, n_weeks, n_weeks)
for (k in seq_len(n_weeks)) for (j in seq_along(si_w)) if (k - j >= 1) cori_L[k, k - j] <- si_w[j]
cat("[W0] serial interval weights per week lag:", paste(sprintf("%d: %.3f", 1:3, si_w[1:3]), collapse = ", "), "\n")

## ---- other targets ----
target_share_in_quarantine <- 496 / 989   # 496 of 2,219 quarantined fell ill in quarantine; 989 cases (DPH, 2026-03-02)
target_adult_share         <- 87 / 997    # check only (fitted in step 3 of the main script)

## ---- outbreak runs ----
# A run counts when wave 1 took off: at least min_wave1_cases persons infected
# before the holiday windows (tree_wave1_inf). Imported cases in step W3 can start
# outbreaks of their own, so the total number of cases is not used for this.
min_wave1_cases   <- 50     # DPH: 210 cases by Jan 3
min_outbreak_runs <- 10     # settings with fewer outbreak runs get no score

## ---- step W2: wave 1 grid ----
grid_tracing_other <- c(0.10, 0.15, 0.20, 0.25, 0.30, 0.40)
num_seeds_wave1    <- 100   # 6 x 100 = 600 runs (to Jan 10)

## ---- step W3: wave 2 grid (windows are ASSUMPTIONS from press releases and the literature) ----
surge_community_dates <- c("2025-12-20", "2026-01-05")  # holiday gatherings during the school break
surge_school_dates    <- c("2026-01-02", "2026-01-24")  # first 3 weeks after schools reopened
surge_import_dates    <- c("2025-12-20", "2026-01-05")  # infected people travelling into the county
tracing_pause_dates   <- c("2025-12-22", "2026-01-05")  # contacts hard to trace over the holidays
# (a window runs from its first date up to the day before its second date)
grid_surge_community  <- c(3)                # extra community contacts (3 = 4 times normal)
grid_surge_school     <- c(1, 2)             # extra school contacts
grid_surge_imports    <- c(0, 1, 2)          # imported cases per day in the import window (16 days)
grid_tracing_pause    <- c(FALSE, TRUE)      # contact tracing paused?
num_seeds_wave2       <- 80                  # 1 x 2 x 3 x 2 = 12 combinations x 80 seeds = 960 runs (to Jan 31)

## ---- step W4: check run ----
num_seeds_check <- 100

## ---- STRIDE parameters shared by steps W2-W4 ----
waves_param <- get_default_param()
for (k in names(fixed)) waves_param[[k]] <- fixed[[k]]
waves_param$population_file                <- base_pop$pop_file
waves_param$disease_config_file            <- base_disease$disease_file
waves_param$immunity_distribution_file     <- base_adult$adult_file
waves_param$vaccine_hesitancy_uptake       <- base_2b$vaccine_hesitancy_uptake
waves_param$vaccine_hesitancy_num_clusters <- base_2b$vaccine_hesitancy_num_clusters
waves_param$vaccine_hesitancy_cluster_rate <- base_2b$vaccine_hesitancy_cluster_rate
waves_param$age_contact_matrix_file        <- contact_file
waves_param$holidays_file                  <- holidays_file
waves_param$contact_probability_rule       <- "Mean"
waves_param$event_log_level                <- "Transmissions"   # [PRIM]/[TRAN]/[TRACE] lines are read
waves_param$output_pop_snapshot            <- FALSE             # not needed here
waves_param$reference_hospital_data_file   <- NA
waves_param$reference_serology_data_file   <- NA
waves_param$immunity_profile               <- "AgeDependent"
waves_param$immunity_link_probability      <- 0
waves_param$contact_survey_dates           <- waves_param$start_date
waves_param$vaccine_profile                <- "AgeDependent"
waves_param$vaccine_distribution_file      <- child_file
waves_param$vaccine_min_age                <- 0
waves_param$vaccine_max_age                <- 17
waves_param$mass_immunize                  <- TRUE
waves_param$hosp_probability_factor        <- 1
waves_param$hospital_length_of_stay        <- 14
waves_param$hospital_probability_age       <- paste(0.18, 0.06, 0.12, sep = ',')
waves_param$hospital_category_age          <- paste(0, 5, 20, sep = ',')
waves_param$hospital_mean_delay_age        <- paste(2, 2, 5, sep = ',')

# Event-log fields (after splitting a line on spaces; field 1 is the tag):
#   [PRIM]/[TRAN]: 2 local_id, 3 infector_id (-1 for seeds and imported cases), 4 age,
#                  7 sim_day (infection day), 11 start_symptoms (days since infection)
#   [TRACE]:       2 person_id, 4 is_infected, 6 pool ("Index" = detected case, otherwise a traced contact)


#############################################################################
## STEP W1: EFFECTIVE R FROM THE DPH DATA                                 ####
#############################################################################
# PURPOSE  Estimate R per period (wave 1, burst, rise, decline) and per week
#          from the weekly DPH cases, with the methods described in the header.
#          Wave 1 and burst are the R targets of steps W2 and W3.
# INPUTS   obs_w, serial interval and windows (STEP W0)
# OUTPUTS  waves_dir/w1_data_R.csv (R per period: Cori and growth rate, with
#            95% intervals), waves_dir/w1_data_Rt.csv (R per week, 2-week window),
#          waves_dir/w1_data_R.pdf (weekly cases and R per week)
#
# CHECK BEFORE CONTINUING
#   - wave 1 R a little above 1 (1.3), burst R far above 1 (6.7), decline R < 1 (0.7)
#   - Cori and growth-rate R of wave 1 in the same range; the rise R (two weeks) is
#     about half the burst R (one week), because the second week is already past
#     the burst
#   - R per week: a jump in the week of Jan 4

w1_inc    <- obs_w$new_cases
w1_lambda <- as.vector(cori_L %*% w1_inc)
# per period (Cori)
w1_R <- data.frame()
for (period in c("wave 1", "burst", "rise", "decline")) {
  wk    <- list("wave 1" = wave1_weeks, "burst" = burst_weeks, "rise" = rise_weeks, "decline" = decline_weeks)[[period]]
  shape <- cori_a + sum(w1_inc[wk])
  scale <- 1 / (1 / cori_b + sum(w1_lambda[wk]))
  w1_R  <- rbind(w1_R, data.frame(period = period, method = "Cori", weeks = paste(format(obs_w$week_start[min(wk)]), "-", format(obs_w$date[max(wk)])),
                                  R = shape * scale, R_low = qgamma(0.025, shape = shape, scale = scale),
                                  R_high = qgamma(0.975, shape = shape, scale = scale), cases = sum(w1_inc[wk])))
}
# growth phases (growth rate)
for (period in c("wave 1", "rise")) {
  wk  <- if (period == "wave 1") growth1_weeks else growth2_weeks
  fit <- glm(w1_inc[wk] ~ seq_along(wk), family = poisson)
  r   <- coef(fit)[2] / 7 + c(0, -1.96, 1.96) * sqrt(vcov(fit)[2, 2]) / 7     # per day: estimate, 95% interval
  R   <- (1 + r * si_sd^2 / si_mean)^(si_mean^2 / si_sd^2)
  w1_R <- rbind(w1_R, data.frame(period = period, method = "growth rate", weeks = paste(format(obs_w$week_start[min(wk)]), "-", format(obs_w$date[max(wk)])),
                                 R = R[1], R_low = R[2], R_high = R[3], cases = sum(w1_inc[wk])))
}
write.csv(w1_R, file.path(waves_dir, "w1_data_R.csv"), row.names = FALSE)
print(w1_R, row.names = FALSE, digits = 3)

# per week (Cori, 2-week window ending in the week); shown once >= 12 cases have occurred before the window
w1_sumI <- w1_inc + c(0, head(w1_inc, -1))
w1_sumL <- w1_lambda + c(0, head(w1_lambda, -1))
w1_Rt   <- data.frame(week_end = obs_w$date, cases = w1_inc, lambda = w1_lambda,
                      R = (cori_a + w1_sumI) / (1 / cori_b + w1_sumL),
                      R_low = qgamma(0.025, shape = cori_a + w1_sumI, scale = 1 / (1 / cori_b + w1_sumL)),
                      R_high = qgamma(0.975, shape = cori_a + w1_sumI, scale = 1 / (1 / cori_b + w1_sumL)))
w1_Rt[cumsum(w1_inc) - w1_sumI < 12, c("R", "R_low", "R_high")] <- NA
write.csv(w1_Rt, file.path(waves_dir, "w1_data_Rt.csv"), row.names = FALSE)
print(w1_Rt, row.names = FALSE, digits = 3)

pdf(file.path(waves_dir, "w1_data_R.pdf"), 8, 7)
par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))
barplot(w1_inc, names.arg = format(obs_w$week_start, "%d %b"), las = 2, cex.names = 0.7, col = "grey70",
        ylab = "cases per onset week", main = "DPH weekly cases (wave 1 grey, wave 2 dark)",
        border = NA, space = 0.1, col.axis = "black")
barplot(ifelse(seq_len(n_weeks) %in% wave2_weeks, w1_inc, 0), add = TRUE, col = "grey30", border = NA, space = 0.1, axes = FALSE)
plot(w1_Rt$week_end, w1_Rt$R, type = "n", ylim = c(0, max(w1_Rt$R_high, na.rm = TRUE)), xlab = "end of week",
     ylab = "R (Cori, 2-week window)", main = "effective R per week")
polygon(c(w1_Rt$week_end, rev(w1_Rt$week_end))[!is.na(c(w1_Rt$R_low, rev(w1_Rt$R_high)))],
        c(w1_Rt$R_low, rev(w1_Rt$R_high))[!is.na(c(w1_Rt$R_low, rev(w1_Rt$R_high)))], col = "grey85", border = NA)
lines(w1_Rt$week_end, w1_Rt$R, lwd = 2)
abline(h = 1, lty = 2); abline(v = wave1_end + 0.5, lty = 3)
dev.off()


#############################################################################
## STEP W2: WAVE 1 - TRACING EFFICIENCY "OTHER"                           ####
#############################################################################
# PURPOSE  Choose tracing_efficiency_other from wave 1 only (Sep 21 - Jan 3).
#          Runs stop on Jan 10 (num_days_wave1). No surge.
#          Score (lower = better), over the runs in which wave 1 took off:
#            score_curve  mean squared log error of the cumulative cases at the 15 weeks to Jan 3
#            score_R1     squared log error of the Cori R of wave 1 vs the data (STEP W1)
#            score_traced squared log error of the share of the cases (onset to Jan 3)
#                         traced as contacts vs 0.502 (DPH, whole outbreak)
#          Settings with < 10 outbreak runs get no score.
# INPUTS   STEP W0, waves_dir/w1_data_R.csv
# OUTPUTS  waves_dir/w2_runs.csv (one row per run), waves_dir/w2_scores.csv
#          (one row per tracing value, best first), waves_dir/w2_best.csv
#
# CHECK BEFORE CONTINUING
#   - best row: >= 10 outbreak runs, cases by Jan 3 close to 210, R1 (Cori) close
#     to the data, R1 (tree) in the same range as R1 (Cori)
#   - not at the edge of the grid; top rows within ~0.2: seed noise

w1_R      <- read.csv(file.path(waves_dir, "w1_data_R.csv"), stringsAsFactors = FALSE)
data_R1   <- w1_R$R[w1_R$period == "wave 1" & w1_R$method == "Cori"]
w2_weeks  <- which(obs_w$date <= wave1_end)                   # weeks scored in this step
w2_param  <- waves_param
w2_param$num_rng_seeds            <- num_seeds_wave1
w2_param$num_days                 <- num_days_wave1
w2_param$tracing_efficiency_other <- grid_tracing_other        # scanned
w2_numeric <- unlist(w2_param[sapply(w2_param, is.numeric)])
if (any(abs(w2_numeric) >= 1e5, na.rm = TRUE)) stop("a numeric parameter >= 1e5 would be written as 1e+05 (read as 1 by STRIDE)")
set.seed(2026)
w2_design  <- .rstride$get_full_grid_exp_design(exp_param_list = w2_param, num_rng_seeds = w2_param$num_rng_seeds)
w2_project <- run_rStride(w2_design, '_waves_SC_W2_wave1_tracing', remove_run_output = FALSE, parse_log_data = FALSE,
                          num_parallel_workers = num_parallel_workers)

# W2-a. per run: weekly cases by onset, R of wave 1 (Cori, growth, tree), share traced
w2_summary <- read.csv(file.path(w2_project, paste0(basename(w2_project), "_summary.csv")), stringsAsFactors = FALSE)
w2_runs    <- data.frame()
for (i in seq_len(nrow(w2_summary))) {
  run_dir  <- w2_summary$output_prefix[i]
  log_txt  <- readLines(file.path(run_dir, "event_log.txt"), warn = FALSE)
  cases    <- strsplit(log_txt[startsWith(log_txt, "[PRIM]") | startsWith(log_txt, "[TRAN]")], " ", fixed = TRUE)
  id       <- as.integer(sapply(cases, `[`, 2))
  infector <- as.integer(sapply(cases, `[`, 3))
  age      <- as.integer(sapply(cases, `[`, 4))
  inf_date <- as.Date(fixed$start_date) + as.integer(sapply(cases, `[`, 7))
  ons_date <- inf_date + as.integer(sapply(cases, `[`, 11))
  trace    <- strsplit(log_txt[startsWith(log_txt, "[TRACE]")], " ", fixed = TRUE)
  traced   <- unique(as.integer(sapply(trace, `[`, 2))[sapply(trace, `[`, 6) != "Index" & sapply(trace, `[`, 4) == "true"])
  # weekly cases by onset week
  wk       <- findInterval(as.numeric(ons_date), as.numeric(obs_w$week_start))
  inc      <- tabulate(wk[wk >= 1 & ons_date <= obs_cutoff], nbins = n_weeks)
  lambda   <- as.vector(cori_L %*% inc)
  # tree R: mean number of persons infected by the cases infected in wave 1
  n_sec    <- as.vector(table(infector[infector >= 0])[as.character(id)])   # persons infected by each case
  n_sec[is.na(n_sec)] <- 0
  in_w1    <- inf_date >= tree_wave1_inf[1] & inf_date <= tree_wave1_inf[2]
  # growth rate of wave 1
  g1       <- if (sum(inc[growth1_weeks]) > 0) coef(glm(inc[growth1_weeks] ~ seq_along(growth1_weeks), family = poisson))[2] / 7 else NA
  on_time  <- ons_date <= wave1_end
  w2_runs  <- rbind(w2_runs, data.frame(
    run            = basename(run_dir),
    tracing_other  = w2_summary$tracing_efficiency_other[i],
    wave1_cases    = sum(in_w1),
    outbreak       = sum(in_w1) >= min_wave1_cases,
    R1_cori        = (cori_a + sum(inc[wave1_weeks])) / (1 / cori_b + sum(lambda[wave1_weeks])),
    R1_growth      = (1 + g1 * si_sd^2 / si_mean)^(si_mean^2 / si_sd^2),
    R1_tree        = if (sum(in_w1) > 0) mean(n_sec[in_w1]) else NA,
    adult_share    = mean(age[on_time] >= 18),
    share_traced   = mean(id[on_time] %in% traced),
    t(setNames(inc, week_cols)), t(setNames(cumsum(inc), cum_cols)), check.names = FALSE))
  if (!keep_run_output) unlink(run_dir, recursive = TRUE)   # run folder no longer needed
}
write.csv(w2_runs, file.path(waves_dir, "w2_runs.csv"), row.names = FALSE)

# W2-b. medians per tracing value (outbreak runs) and score
w2_scores      <- aggregate(cbind(n_outbreak = outbreak) ~ tracing_other, data = w2_runs, FUN = sum)
w2_scores$runs <- aggregate(outbreak ~ tracing_other, data = w2_runs, FUN = length)$outbreak
w2_ok  <- w2_runs[w2_runs$outbreak, ]
w2_med <- aggregate(w2_ok[, c("wave1_cases", "R1_cori", "R1_growth", "R1_tree", "adult_share", "share_traced", cum_cols)],
                    by = list(tracing_other = w2_ok$tracing_other), FUN = median, na.rm = TRUE)
w2_scores <- merge(w2_scores, w2_med, all.x = TRUE)
w2_scores$p_outbreak   <- w2_scores$n_outbreak / w2_scores$runs
w2_scores$score_curve  <- rowMeans((log1p(as.matrix(w2_scores[, cum_cols[w2_weeks]])) -
                                    matrix(log1p(obs_w$cum_cases[w2_weeks]), nrow(w2_scores), length(w2_weeks), byrow = TRUE))^2)
w2_scores$score_R1     <- (log(w2_scores$R1_cori) - log(data_R1))^2
w2_scores$score_traced <- (log(w2_scores$share_traced) - log(target_share_in_quarantine))^2
w2_scores$score        <- ifelse(w2_scores$n_outbreak >= min_outbreak_runs,
                                 w2_scores$score_curve + w2_scores$score_R1 + w2_scores$score_traced, NA)
w2_scores <- w2_scores[order(w2_scores$score, na.last = TRUE), ]
write.csv(w2_scores, file.path(waves_dir, "w2_scores.csv"), row.names = FALSE)
print(w2_scores[, c("tracing_other", "n_outbreak", "runs", cum_cols[max(w2_weeks)], "R1_cori", "R1_growth", "R1_tree",
                    "adult_share", "share_traced", "score_curve", "score_R1", "score_traced", "score")],
      row.names = FALSE, digits = 3)
cat(sprintf("DPH: %d cases by %s; R wave 1 (Cori) %.2f; share traced 0.50; adult share %.3f (check)\n",
            obs_w$cum_cases[max(w2_weeks)], wave1_end, data_R1, target_adult_share))

# W2-c. best tracing value
if (is.na(w2_scores$score[1])) stop("no tracing value has >= 10 outbreak runs: add seeds or change the grid")
w2_best <- data.frame(tracing_other = w2_scores$tracing_other[1], R1_cori = w2_scores$R1_cori[1],
                      R1_tree = w2_scores$R1_tree[1], score = w2_scores$score[1], project = basename(w2_project))
write.csv(w2_best, file.path(waves_dir, "w2_best.csv"), row.names = FALSE)
print(w2_best)
if (w2_best$tracing_other %in% range(grid_tracing_other)) message("CHECK: tracing other is at the edge of its grid")


#############################################################################
## STEP W3: WAVE 2 - THE HOLIDAY SURGE                                    ####
#############################################################################
# PURPOSE  With the wave-1 tracing value, choose the holiday mechanisms that
#          reproduce wave 2 (Jan 4-31): extra community contacts, extra school
#          contacts, imported cases and a pause in contact tracing (windows in
#          STEP W0). Runs stop at the cutoff, Jan 31 (num_days_wave2).
#          Score (lower = better), over the runs in which wave 1 took off:
#            score_curve  mean squared log error of the cumulative cases at the 19 weeks to Jan 31
#            score_rise   squared log error of the cases of Jan 4-31 vs 656
#            score_Rburst squared log error of the Cori R of the burst (Jan 4-10) vs the data (STEP W1)
#            score_traced squared log error of the share of the cases (onset to Jan 31)
#                         traced as contacts vs 0.502
# INPUTS   STEP W0, waves_dir/w1_data_R.csv, waves_dir/w2_best.csv
# OUTPUTS  waves_dir/calendar_waves_tracing.csv and ..._tracing_pause.csv
#            (contact-tracing days written out, without/with the pause),
#          waves_dir/w3_runs.csv, waves_dir/w3_scores.csv, waves_dir/w3_best.csv
#
# CHECK BEFORE CONTINUING
#   - best row: >= 10 outbreak runs, rise Jan 4-31 close to 656, burst R (Cori)
#     close to the data and to the burst R from the transmission tree, wave 1 (cases by Jan 3, R1) not changed much by the surge
#     (imported cases from Dec 20 can add onsets from ~Dec 29)
#   - not at the edge of the grids; top rows within ~0.2: seed noise

w1_R     <- read.csv(file.path(waves_dir, "w1_data_R.csv"), stringsAsFactors = FALSE)
data_Rburst <- w1_R$R[w1_R$period == "burst" & w1_R$method == "Cori"]
w2_best  <- read.csv(file.path(waves_dir, "w2_best.csv"), stringsAsFactors = FALSE)

# W3-a. calendar files with the contact-tracing days written out, without and with
#       the pause (rStride can only switch tracing on from one date onwards)
w3_cal       <- read.csv(holidays_file, stringsAsFactors = FALSE)
w3_cal       <- w3_cal[w3_cal$category != "contact_tracing", ]
w3_days      <- seq(as.Date(fixed$contact_tracing_date), max(as.Date(w3_cal$date)), by = 1)
w3_pause     <- seq(as.Date(tracing_pause_dates[1]), as.Date(tracing_pause_dates[2]) - 1, by = 1)
w3_cal_file  <- file.path(waves_dir, "calendar_waves_tracing.csv")
w3_cal_pause <- file.path(waves_dir, "calendar_waves_tracing_pause.csv")
write.csv(rbind(w3_cal, data.frame(category = "contact_tracing", date = as.character(w3_days),
                                   value = 1, type = "boolean", age = NA)),
          w3_cal_file, row.names = FALSE, quote = FALSE, na = "NA")
write.csv(rbind(w3_cal, data.frame(category = "contact_tracing", date = as.character(w3_days[!w3_days %in% w3_pause]),
                                   value = 1, type = "boolean", age = NA)),
          w3_cal_pause, row.names = FALSE, quote = FALSE, na = "NA")

# W3-b. run STRIDE for every combination
w3_param <- waves_param
w3_param$num_rng_seeds              <- num_seeds_wave2
w3_param$num_days                   <- num_days_wave2
w3_param$tracing_efficiency_other   <- w2_best$tracing_other
# calendar values as text "value at the first date,value at the second date";
# contacts: "-3,0" = 4 times the contacts, back to normal at the second date
w3_param$distancing_community_date  <- paste(surge_community_dates, collapse = ",")
w3_param$distancing_community_ratio <- paste0(-grid_surge_community, ",0")    # scanned
w3_param$distancing_community_delay <- "0,0"
w3_param$distancing_school_date     <- paste(surge_school_dates, collapse = ",")
w3_param$distancing_school_ratio    <- paste0(-grid_surge_school, ",0")       # scanned
w3_param$distancing_school_delay    <- "0,0"
# imported cases: "2,0" = 2 per day from the first date, none from the second
w3_param$imported_cases_date        <- paste(surge_import_dates, collapse = ",")
w3_param$imported_cases_number      <- paste0(grid_surge_imports, ",0")       # scanned
w3_param$imported_cases_delay       <- "0,0"
# tracing: the days are in the calendar file (with or without the pause)
w3_param$contact_tracing_date       <- NA
w3_param$holidays_file              <- c(w3_cal_file, w3_cal_pause)[c(FALSE, TRUE) %in% grid_tracing_pause]   # scanned
w3_numeric <- unlist(w3_param[sapply(w3_param, is.numeric)])
if (any(abs(w3_numeric) >= 1e5, na.rm = TRUE)) stop("a numeric parameter >= 1e5 would be written as 1e+05 (read as 1 by STRIDE)")
set.seed(2026)
w3_design  <- .rstride$get_full_grid_exp_design(exp_param_list = w3_param, num_rng_seeds = w3_param$num_rng_seeds)
w3_project <- run_rStride(w3_design, '_waves_SC_W3_wave2_surge', remove_run_output = FALSE, parse_log_data = FALSE,
                          num_parallel_workers = num_parallel_workers)

# W3-c. per run: as in step W2, for both waves
w3_summary <- read.csv(file.path(w3_project, paste0(basename(w3_project), "_summary.csv")), stringsAsFactors = FALSE)
w3_runs    <- data.frame()
for (i in seq_len(nrow(w3_summary))) {
  run_dir  <- w3_summary$output_prefix[i]
  log_txt  <- readLines(file.path(run_dir, "event_log.txt"), warn = FALSE)
  cases    <- strsplit(log_txt[startsWith(log_txt, "[PRIM]") | startsWith(log_txt, "[TRAN]")], " ", fixed = TRUE)
  id       <- as.integer(sapply(cases, `[`, 2))
  infector <- as.integer(sapply(cases, `[`, 3))
  age      <- as.integer(sapply(cases, `[`, 4))
  inf_date <- as.Date(fixed$start_date) + as.integer(sapply(cases, `[`, 7))
  ons_date <- inf_date + as.integer(sapply(cases, `[`, 11))
  trace    <- strsplit(log_txt[startsWith(log_txt, "[TRACE]")], " ", fixed = TRUE)
  traced   <- unique(as.integer(sapply(trace, `[`, 2))[sapply(trace, `[`, 6) != "Index" & sapply(trace, `[`, 4) == "true"])
  wk       <- findInterval(as.numeric(ons_date), as.numeric(obs_w$week_start))
  inc      <- tabulate(wk[wk >= 1 & ons_date <= obs_cutoff], nbins = n_weeks)
  lambda   <- as.vector(cori_L %*% inc)
  n_sec    <- as.vector(table(infector[infector >= 0])[as.character(id)])   # persons infected by each case
  n_sec[is.na(n_sec)] <- 0
  in_w1    <- inf_date >= tree_wave1_inf[1] & inf_date <= tree_wave1_inf[2]
  in_bu    <- inf_date >= tree_burst_inf[1] & inf_date <= tree_burst_inf[2]
  in_de    <- inf_date >= tree_decline_inf[1] & inf_date <= tree_decline_inf[2]
  g1       <- if (sum(inc[growth1_weeks]) > 0) coef(glm(inc[growth1_weeks] ~ seq_along(growth1_weeks), family = poisson))[2] / 7 else NA
  g2       <- if (sum(inc[growth2_weeks]) > 0) coef(glm(inc[growth2_weeks] ~ seq_along(growth2_weeks), family = poisson))[2] / 7 else NA
  on_time  <- ons_date <= obs_cutoff
  w3_runs  <- rbind(w3_runs, data.frame(
    run             = basename(run_dir),
    community_extra = -as.numeric(sub(",.*", "", w3_summary$distancing_community_ratio[i])),
    school_extra    = -as.numeric(sub(",.*", "", w3_summary$distancing_school_ratio[i])),
    imports_per_day = as.numeric(sub(",.*", "", w3_summary$imported_cases_number[i])),
    tracing_pause   = grepl("_tracing_pause", w3_summary$holidays_file[i]),   # run copy of the calendar file
    num_imported    = sum(infector < 0) - fixed$num_infected_seeds,
    wave1_cases     = sum(in_w1),
    outbreak        = sum(in_w1) >= min_wave1_cases,
    rise2           = sum(inc[wave2_weeks]),
    R1_cori         = (cori_a + sum(inc[wave1_weeks])) / (1 / cori_b + sum(lambda[wave1_weeks])),
    Rburst_cori     = (cori_a + sum(inc[burst_weeks])) / (1 / cori_b + sum(lambda[burst_weeks])),
    Rrise_cori      = (cori_a + sum(inc[rise_weeks])) / (1 / cori_b + sum(lambda[rise_weeks])),
    Rdecline_cori   = (cori_a + sum(inc[decline_weeks])) / (1 / cori_b + sum(lambda[decline_weeks])),
    R1_growth       = (1 + g1 * si_sd^2 / si_mean)^(si_mean^2 / si_sd^2),
    Rrise_growth    = (1 + g2 * si_sd^2 / si_mean)^(si_mean^2 / si_sd^2),
    R1_tree         = if (sum(in_w1) > 0) mean(n_sec[in_w1]) else NA,
    Rburst_tree     = if (sum(in_bu) > 0) mean(n_sec[in_bu]) else NA,
    Rdecline_tree   = if (sum(in_de) > 0) mean(n_sec[in_de]) else NA,
    adult_share     = mean(age[on_time] >= 18),
    share_traced    = mean(id[on_time] %in% traced),
    t(setNames(inc, week_cols)), t(setNames(cumsum(inc), cum_cols)), check.names = FALSE))
  if (!keep_run_output) unlink(run_dir, recursive = TRUE)   # run folder no longer needed
}
write.csv(w3_runs, file.path(waves_dir, "w3_runs.csv"), row.names = FALSE)

# W3-d. medians per combination (outbreak runs) and score
w3_scores      <- aggregate(cbind(n_outbreak = outbreak) ~ community_extra + school_extra + imports_per_day + tracing_pause,
                            data = w3_runs, FUN = sum)
w3_scores$runs <- aggregate(outbreak ~ community_extra + school_extra + imports_per_day + tracing_pause,
                            data = w3_runs, FUN = length)$outbreak
w3_ok  <- w3_runs[w3_runs$outbreak, ]
w3_med <- aggregate(w3_ok[, c("wave1_cases", "rise2", "R1_cori", "Rburst_cori", "Rrise_cori", "Rdecline_cori", "R1_growth",
                              "Rrise_growth", "R1_tree", "Rburst_tree", "Rdecline_tree",
                              "adult_share", "share_traced", cum_cols)],
                    by = list(community_extra = w3_ok$community_extra, school_extra = w3_ok$school_extra,
                              imports_per_day = w3_ok$imports_per_day, tracing_pause = w3_ok$tracing_pause),
                    FUN = median, na.rm = TRUE)
w3_scores <- merge(w3_scores, w3_med, all.x = TRUE)
w3_scores$p_outbreak   <- w3_scores$n_outbreak / w3_scores$runs
w3_scores$score_curve  <- rowMeans((log1p(as.matrix(w3_scores[, cum_cols])) -
                                    matrix(log1p(obs_w$cum_cases), nrow(w3_scores), n_weeks, byrow = TRUE))^2)
w3_scores$score_rise   <- (log(pmax(w3_scores$rise2, 1)) - log(obs_rise2))^2
w3_scores$score_Rburst <- (log(w3_scores$Rburst_cori) - log(data_Rburst))^2
w3_scores$score_traced <- (log(w3_scores$share_traced) - log(target_share_in_quarantine))^2
w3_scores$score        <- ifelse(w3_scores$n_outbreak >= min_outbreak_runs,
                                 w3_scores$score_curve + w3_scores$score_rise + w3_scores$score_Rburst + w3_scores$score_traced, NA)
w3_scores <- w3_scores[order(w3_scores$score, na.last = TRUE), ]
write.csv(w3_scores, file.path(waves_dir, "w3_scores.csv"), row.names = FALSE)
print(w3_scores[, c("community_extra", "school_extra", "imports_per_day", "tracing_pause", "n_outbreak", "runs",
                    cum_cols[max(wave1_weeks)], "rise2", cum_cols[n_weeks], "R1_cori", "Rburst_cori", "Rburst_tree", "Rrise_cori",
                    "Rdecline_cori", "share_traced", "score_curve", "score_rise", "score_Rburst", "score_traced", "score")],
      row.names = FALSE, digits = 3)
cat(sprintf("DPH: %d cases by %s, rise %d (Jan 4-31), %d by %s; R (Cori) burst %.2f, rise %.2f, decline %.2f\n",
            obs_w$cum_cases[max(wave1_weeks)], wave1_end, obs_rise2, obs_w$cum_cases[n_weeks], obs_cutoff, data_Rburst,
            w1_R$R[w1_R$period == "rise" & w1_R$method == "Cori"], w1_R$R[w1_R$period == "decline" & w1_R$method == "Cori"]))
cat(sprintf("[W3] imported cases per run (median): %s\n",
            paste(sprintf("%g/day -> %g", sort(unique(w3_runs$imports_per_day)),
                          tapply(w3_runs$num_imported, w3_runs$imports_per_day, median)), collapse = ", ")))

# W3-e. best combination
if (is.na(w3_scores$score[1])) stop("no combination has >= 10 outbreak runs: add seeds or change the grids")
w3_best <- data.frame(community_extra = w3_scores$community_extra[1], school_extra = w3_scores$school_extra[1],
                      imports_per_day = w3_scores$imports_per_day[1], tracing_pause = w3_scores$tracing_pause[1],
                      community_dates = paste(surge_community_dates, collapse = ","),
                      community_ratio = paste0(-w3_scores$community_extra[1], ",0"),
                      school_dates    = paste(surge_school_dates, collapse = ","),
                      school_ratio    = paste0(-w3_scores$school_extra[1], ",0"),
                      import_dates    = paste(surge_import_dates, collapse = ","),
                      pause_dates     = paste(tracing_pause_dates, collapse = ","),
                      holidays_file   = if (w3_scores$tracing_pause[1]) w3_cal_pause else w3_cal_file,
                      tracing_other   = w2_best$tracing_other,
                      rise2 = w3_scores$rise2[1], Rburst_cori = w3_scores$Rburst_cori[1], Rburst_tree = w3_scores$Rburst_tree[1],
                      score = w3_scores$score[1],
                      project = basename(w3_project))
write.csv(w3_best, file.path(waves_dir, "w3_best.csv"), row.names = FALSE)
print(w3_best)
if (length(grid_surge_community) > 1 && w3_best$community_extra == max(grid_surge_community)) message("CHECK: extra community contacts at the top of the grid")
if (length(grid_surge_school) > 1    && w3_best$school_extra == max(grid_surge_school))       message("CHECK: extra school contacts at the top of the grid")
if (length(grid_surge_imports) > 1   && w3_best$imports_per_day == max(grid_surge_imports))   message("CHECK: imported cases at the top of the grid")


#############################################################################
## STEP W4: CHECK RUN AND R PER PERIOD (data vs model)                    ####
#############################################################################
# PURPOSE  Run the chosen setting and the same model without the surge (100
#          seeds each, to Jan 31), and compare with the data: weekly cases and
#          R per period (wave 1, burst, rise, decline) and per week. Also measures the serial interval in the
#          model (onset infector -> onset infectee) next to the 11.7 days used.
# INPUTS   STEP W0, waves_dir/w1_data_R.csv, w1_data_Rt.csv, w2_best.csv, w3_best.csv
# OUTPUTS  waves_dir/w4_runs.csv, waves_dir/w4_R_by_period.csv (data and model),
#          waves_dir/w4_weekly_cases.pdf, waves_dir/w4_Rt.pdf,
#          waves_dir/waves_calibrated_parameters.csv (the values for the
#          simulation scripts and the region comparison)
#
# CHECK BEFORE USING THE VALUES
#   - >= 10 outbreak runs per setting
#   - weekly cases: the data inside the model's 90% band in most weeks
#   - R per period: data (Cori) inside the model's 90% range, above all for the
#     burst; tree R close to Cori R in the model (if not, the weekly estimator is
#     biased for this case: use the tree R for the region comparison)
#   - serial interval in the model close to 11.7 days; if not, consider using
#     the model's value for the model R

w1_R    <- read.csv(file.path(waves_dir, "w1_data_R.csv"), stringsAsFactors = FALSE)
w1_Rt   <- read.csv(file.path(waves_dir, "w1_data_Rt.csv"), stringsAsFactors = FALSE)
w2_best <- read.csv(file.path(waves_dir, "w2_best.csv"), stringsAsFactors = FALSE)
w3_best <- read.csv(file.path(waves_dir, "w3_best.csv"), stringsAsFactors = FALSE)

# W4-a. run both settings
w4_runs <- data.frame()
for (setting in c("no surge", "surge")) {
  w4_param <- waves_param
  w4_param$num_rng_seeds            <- num_seeds_check
  w4_param$num_days                 <- num_days_wave2
  w4_param$tracing_efficiency_other <- w2_best$tracing_other
  if (setting == "surge") {
    w4_param$distancing_community_date  <- w3_best$community_dates
    w4_param$distancing_community_ratio <- w3_best$community_ratio
    w4_param$distancing_community_delay <- "0,0"
    w4_param$distancing_school_date     <- w3_best$school_dates
    w4_param$distancing_school_ratio    <- w3_best$school_ratio
    w4_param$distancing_school_delay    <- "0,0"
    if (w3_best$imports_per_day > 0) {
      w4_param$imported_cases_date   <- w3_best$import_dates
      w4_param$imported_cases_number <- paste0(w3_best$imports_per_day, ",0")
      w4_param$imported_cases_delay  <- "0,0"
    }
    if (w3_best$tracing_pause) {
      w4_param$holidays_file        <- w3_best$holidays_file
      w4_param$contact_tracing_date <- NA
    }
  }
  set.seed(2026)
  w4_design  <- .rstride$get_full_grid_exp_design(exp_param_list = w4_param, num_rng_seeds = w4_param$num_rng_seeds)
  w4_project <- run_rStride(w4_design, paste0('_waves_SC_W4_check_', sub(" ", "_", setting)),
                            remove_run_output = FALSE, parse_log_data = FALSE, num_parallel_workers = num_parallel_workers)
  w4_summary <- read.csv(file.path(w4_project, paste0(basename(w4_project), "_summary.csv")), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(w4_summary))) {
    run_dir  <- w4_summary$output_prefix[i]
    log_txt  <- readLines(file.path(run_dir, "event_log.txt"), warn = FALSE)
    cases    <- strsplit(log_txt[startsWith(log_txt, "[PRIM]") | startsWith(log_txt, "[TRAN]")], " ", fixed = TRUE)
    id       <- as.integer(sapply(cases, `[`, 2))
    infector <- as.integer(sapply(cases, `[`, 3))
    age      <- as.integer(sapply(cases, `[`, 4))
    inf_date <- as.Date(fixed$start_date) + as.integer(sapply(cases, `[`, 7))
    ons_date <- inf_date + as.integer(sapply(cases, `[`, 11))
    trace    <- strsplit(log_txt[startsWith(log_txt, "[TRACE]")], " ", fixed = TRUE)
    traced   <- unique(as.integer(sapply(trace, `[`, 2))[sapply(trace, `[`, 6) != "Index" & sapply(trace, `[`, 4) == "true"])
    wk       <- findInterval(as.numeric(ons_date), as.numeric(obs_w$week_start))
    inc      <- tabulate(wk[wk >= 1 & ons_date <= obs_cutoff], nbins = n_weeks)
    lambda   <- as.vector(cori_L %*% inc)
    n_sec    <- as.vector(table(infector[infector >= 0])[as.character(id)])   # persons infected by each case
    n_sec[is.na(n_sec)] <- 0
    in_w1    <- inf_date >= tree_wave1_inf[1] & inf_date <= tree_wave1_inf[2]
    in_bu    <- inf_date >= tree_burst_inf[1] & inf_date <= tree_burst_inf[2]
    in_de    <- inf_date >= tree_decline_inf[1] & inf_date <= tree_decline_inf[2]
    g1       <- if (sum(inc[growth1_weeks]) > 0) coef(glm(inc[growth1_weeks] ~ seq_along(growth1_weeks), family = poisson))[2] / 7 else NA
    g2       <- if (sum(inc[growth2_weeks]) > 0) coef(glm(inc[growth2_weeks] ~ seq_along(growth2_weeks), family = poisson))[2] / 7 else NA
    on_time  <- ons_date <= obs_cutoff
    # serial interval: onset of the infectee minus onset of the infector (cases with onset to Jan 31)
    si_pair  <- as.numeric(ons_date[infector >= 0] - ons_date[match(infector[infector >= 0], id)])
    sum_I    <- inc + c(0, head(inc, -1))
    sum_L    <- lambda + c(0, head(lambda, -1))
    w4_runs  <- rbind(w4_runs, data.frame(
      setting       = setting,
      run           = basename(run_dir),
      wave1_cases   = sum(in_w1),
      outbreak      = sum(in_w1) >= min_wave1_cases,
      num_imported  = sum(infector < 0) - fixed$num_infected_seeds,
      rise2         = sum(inc[wave2_weeks]),
      R1_cori       = (cori_a + sum(inc[wave1_weeks])) / (1 / cori_b + sum(lambda[wave1_weeks])),
      Rburst_cori   = (cori_a + sum(inc[burst_weeks])) / (1 / cori_b + sum(lambda[burst_weeks])),
      Rrise_cori    = (cori_a + sum(inc[rise_weeks])) / (1 / cori_b + sum(lambda[rise_weeks])),
      Rdecline_cori = (cori_a + sum(inc[decline_weeks])) / (1 / cori_b + sum(lambda[decline_weeks])),
      R1_growth     = (1 + g1 * si_sd^2 / si_mean)^(si_mean^2 / si_sd^2),
      Rrise_growth  = (1 + g2 * si_sd^2 / si_mean)^(si_mean^2 / si_sd^2),
      R1_tree       = if (sum(in_w1) > 0) mean(n_sec[in_w1]) else NA,
      Rburst_tree   = if (sum(in_bu) > 0) mean(n_sec[in_bu]) else NA,
      Rdecline_tree = if (sum(in_de) > 0) mean(n_sec[in_de]) else NA,
      si_mean_model = mean(si_pair, na.rm = TRUE),
      si_sd_model   = sd(si_pair, na.rm = TRUE),
      adult_share   = mean(age[on_time] >= 18),
      share_traced  = mean(id[on_time] %in% traced),
      t(setNames(inc, week_cols)), t(setNames(cumsum(inc), cum_cols)),
      t(setNames((cori_a + sum_I) / (1 / cori_b + sum_L), paste0("Rt_", format(obs_w$date, "%Y%m%d")))),
      check.names = FALSE))
    if (!keep_run_output) unlink(run_dir, recursive = TRUE)   # run folder no longer needed
  }
}
write.csv(w4_runs, file.path(waves_dir, "w4_runs.csv"), row.names = FALSE)

# W4-b. R per period: data and model (median and 90% range of the outbreak runs)
w4_ok <- w4_runs[w4_runs$outbreak, ]
w4_R  <- data.frame(source = "data (DPH)", period = w1_R$period, method = w1_R$method,
                    R = w1_R$R, low = w1_R$R_low, high = w1_R$R_high, interval = "95% credible / confidence")
w4_cols <- c("wave 1" = "R1", "burst" = "Rburst", "rise" = "Rrise", "decline" = "Rdecline")
for (setting in c("no surge", "surge")) {
  x <- w4_ok[w4_ok$setting == setting, ]
  for (period in names(w4_cols)) for (m in c("cori", "growth", "tree")) {
    col <- paste0(w4_cols[period], "_", m)
    if (!col %in% names(x)) next                                        # e.g. no growth rate for the burst
    v    <- x[[col]]
    w4_R <- rbind(w4_R, data.frame(source = paste0("model, ", setting, " (", nrow(x), " runs)"), period = period,
                                   method = c(cori = "Cori", growth = "growth rate", tree = "transmission tree")[m],
                                   R = median(v, na.rm = TRUE), low = quantile(v, 0.05, na.rm = TRUE, names = FALSE),
                                   high = quantile(v, 0.95, na.rm = TRUE, names = FALSE), interval = "90% of runs"))
  }
}
w4_R <- w4_R[order(match(w4_R$period, names(w4_cols)), w4_R$method, w4_R$source), ]
write.csv(w4_R, file.path(waves_dir, "w4_R_by_period.csv"), row.names = FALSE)
print(w4_R, row.names = FALSE, digits = 3)
print(aggregate(cbind(wave1_cases, rise2, num_imported, adult_share, share_traced, si_mean_model, si_sd_model) ~ setting,
                data = w4_ok, FUN = median), digits = 3)
cat(sprintf("DPH: %d cases by %s, rise %d, %d by %s; serial interval used %.1f (sd %.1f) days\n",
            obs_w$cum_cases[max(wave1_weeks)], wave1_end, obs_rise2, obs_w$cum_cases[n_weeks], obs_cutoff, si_mean, si_sd))
cat(sprintf("[W4] outbreak runs: %s\n", paste(names(table(w4_ok$setting)), table(w4_ok$setting), collapse = ", ")))

# W4-c. weekly cases: data (red), model with surge (median, 50% and 90% bands), model without surge (blue)
w4_s <- w4_ok[w4_ok$setting == "surge", week_cols]
w4_n <- w4_ok[w4_ok$setting == "no surge", week_cols]
pdf(file.path(waves_dir, "w4_weekly_cases.pdf"), 8, 5)
plot(obs_w$date, obs_w$new_cases, type = "n", xlab = "end of onset week", ylab = "cases per week",
     ylim = c(0, max(c(obs_w$new_cases, apply(w4_s, 2, quantile, 0.95)))),
     main = sprintf("community +%g, school +%g, %g imported/day, tracing pause %s, tracing other %.2f",
                    w3_best$community_extra, w3_best$school_extra, w3_best$imports_per_day,
                    w3_best$tracing_pause, w2_best$tracing_other), cex.main = 0.85)
polygon(c(obs_w$date, rev(obs_w$date)), c(apply(w4_s, 2, quantile, 0.05), rev(apply(w4_s, 2, quantile, 0.95))), col = "grey90", border = NA)
polygon(c(obs_w$date, rev(obs_w$date)), c(apply(w4_s, 2, quantile, 0.25), rev(apply(w4_s, 2, quantile, 0.75))), col = "grey70", border = NA)
lines(obs_w$date, apply(w4_s, 2, median), lwd = 2)
lines(obs_w$date, apply(w4_n, 2, median), lwd = 2, col = "blue")
points(obs_w$date, obs_w$new_cases, pch = 16, col = "red")
abline(v = wave1_end + 0.5, lty = 3)
legend("topleft", c("model with surge: median, 50% and 90% of runs", "model without surge: median", "DPH"),
       col = c("black", "blue", "red"), lty = c(1, 1, NA), pch = c(NA, NA, 16), bty = "n", cex = 0.85)
dev.off()

# W4-d. R per week: data (red, 95% interval) and model with surge (median, 90% band)
rt_cols <- paste0("Rt_", format(obs_w$date, "%Y%m%d"))
w4_rt   <- w4_ok[w4_ok$setting == "surge", rt_cols]
w4_show <- w1_Rt$week_end >= min(w1_Rt$week_end[!is.na(w1_Rt$R)])          # weeks with enough data
pdf(file.path(waves_dir, "w4_Rt.pdf"), 8, 5)
plot(obs_w$date[w4_show], w1_Rt$R[w4_show], type = "n", xlab = "end of onset week", ylab = "R (Cori, 2-week window)",
     ylim = c(0, max(c(w1_Rt$R_high[w4_show], apply(w4_rt[, w4_show], 2, quantile, 0.95)), na.rm = TRUE)))
polygon(c(obs_w$date[w4_show], rev(obs_w$date[w4_show])),
        c(apply(w4_rt[, w4_show], 2, quantile, 0.05), rev(apply(w4_rt[, w4_show], 2, quantile, 0.95))), col = "grey85", border = NA)
lines(obs_w$date[w4_show], apply(w4_rt[, w4_show], 2, median), lwd = 2)
arrows(obs_w$date[w4_show], w1_Rt$R_low[w4_show], obs_w$date[w4_show], w1_Rt$R_high[w4_show], length = 0, col = "red")
points(obs_w$date[w4_show], w1_Rt$R[w4_show], pch = 16, col = "red")
abline(h = 1, lty = 2); abline(v = wave1_end + 0.5, lty = 3)
legend("topleft", c("model with surge: median and 90% of runs", "DPH: R and 95% interval"),
       col = c("black", "red"), lty = c(1, 1), pch = c(NA, 16), bty = "n", cex = 0.85)
dev.off()

# W4-e. values for the simulation scripts and the region comparison
waves_calibrated_parameters <- data.frame(
  parameter = c("population_file", "disease_config_file", "transmission_probability (r0 = 12)", "immunity_distribution_file",
                "vaccine_distribution_file", "vaccine_hesitancy_rate", "vaccine_hesitancy_uptake", "vaccine_hesitancy_num_clusters",
                "vaccine_hesitancy_cluster_rate", "vaccine_hesitancy_cluster_uptake", "tracing_efficiency_other",
                "distancing_community_date", "distancing_community_ratio", "distancing_school_date", "distancing_school_ratio",
                "imported_cases_date", "imported_cases_number", "tracing pause (holidays_file)", "start_date", "num_days"),
  value = c(base_pop$pop_file, base_disease$disease_file, round(base_disease$transmission_probability, 4), base_adult$adult_file,
            child_file, fixed$vaccine_hesitancy_rate, base_2b$vaccine_hesitancy_uptake, base_2b$vaccine_hesitancy_num_clusters,
            base_2b$vaccine_hesitancy_cluster_rate, fixed$vaccine_hesitancy_cluster_uptake, w2_best$tracing_other,
            w3_best$community_dates, w3_best$community_ratio, w3_best$school_dates, w3_best$school_ratio,
            w3_best$import_dates, paste0(w3_best$imports_per_day, ",0"),
            if (w3_best$tracing_pause) paste(w3_best$holidays_file, "(contact_tracing_date = NA)") else "no pause",
            fixed$start_date, num_days_wave2),
  source = c("step 1", "step 2", "step 2", "step 3", "input", "input (ASPE)", "step 2b", "step 1/2b", "step 2b",
             "fixed (scenario parameter)", "W2 (wave 1)", "W3 (window: assumption)", "W3", "W3 (window: assumption)", "W3",
             "W3 (window: assumption)", "W3", "W3 (window: assumption)", "fixed", "W0 (to Jan 31)"))
write.csv(waves_calibrated_parameters, file.path(waves_dir, "waves_calibrated_parameters.csv"), row.names = FALSE)
print(waves_calibrated_parameters, row.names = FALSE)


#############################################################################
## STEP W5: COMPARISON BETWEEN REGIONS (later)                            ####
#############################################################################
# Planned: run the calibrated SC model with the population, contact matrix,
# immunity and hesitancy values of CT, ME, MN, OH and TX (step 6 of
# rStride_measles_calibrate_sc.R gives the hesitancy values), with the same
# seeding, and compare R per period, above all the burst (Cori and
# transmission tree, as in W4),
# and the weekly cases between the regions.
