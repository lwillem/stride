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
#  You should have received a copy of the GNU General Public License,
#  along with the software. If not, see <http://www.gnu.org/licenses/>.
#  see http://www.gnu.org/licenses/.
#
#
#  Copyright 2026, Manansala R, Willem L
#############################################################################
#
# Summarise the county measles scenario runs (one rSTRIDE project per county x scenario).
# Per project it reports:
#   1. probability of an outbreak: share of runs with >= outbreak_threshold cases, with an
#      exact (Clopper-Pearson) 95% CI
#   2. size of outbreaks: median and 5-95% interval of cases in the runs that took off
#   3. mean cases over all runs (expected burden per introduction), with a bootstrap 95% CI
#   4. (optional) a check that the outbreaks had ended before the end of the simulation:
#      share of infections in the last 30 simulated days, in the runs that took off
#
# Call this script from the main project folder (containing bin, config, lib, ...)
# E.g.: path/to/stride $ ./bin/rStride_measles_scenario_summary.R
#
# Or source it and call summarise_measles_scenarios() with other settings, e.g.
#   summarise_measles_scenarios(project_pattern = '_measles_', outbreak_threshold = 100)
#
#############################################################################

# Summarise the cases of one rSTRIDE project.
#   project_dir:        e.g. 'sim_output/20261030_101536_measles_CT_P1_medical_only'
#   outbreak_threshold: number of cases that defines an outbreak
#   check_end:          read the event logs to measure infections in the last end_window days
summarise_measles_project <- function(project_dir, outbreak_threshold = 200, num_boot = 2000,
                                      check_end = TRUE, end_window = 30){

  run_tag      <- basename(project_dir)
  summary_file <- file.path(project_dir, paste0(run_tag, '_summary.csv'))
  if(!file.exists(summary_file)){
    warning('no project summary in ', project_dir, ' (run incomplete?): skipped')
    return(NULL)
  }
  project_summary <- read.csv(summary_file, stringsAsFactors = FALSE)
  cases     <- project_summary$num_cases
  num_runs  <- length(cases)
  num_days  <- unique(project_summary$num_days)

  # county from the population file name (pop_usa_<st>_<county>_...), scenario from the folder name
  pop_file <- basename(unique(project_summary$population_file))
  county   <- toupper(sub('^pop_usa_([a-z]{2})_.*$', '\\1', pop_file))
  scenario <- sub(paste0('^.*_measles_', county, '_'), '', run_tag)
  if(scenario == run_tag) scenario <- NA   # folder name does not follow <time>_measles_<ST>_<scenario>

  # 1. probability of an outbreak
  is_outbreak  <- cases >= outbreak_threshold
  num_outbreak <- sum(is_outbreak)
  p_ci         <- binom.test(num_outbreak, num_runs)$conf.int

  # 2. size of outbreaks (runs that took off)
  size_q <- if(num_outbreak > 0) quantile(cases[is_outbreak], c(0.5, 0.05, 0.95), names = FALSE) else rep(NA, 3)

  # 3. mean cases over all runs, bootstrap 95% CI
  boot_means <- replicate(num_boot, mean(sample(cases, replace = TRUE)))
  mean_ci    <- quantile(boot_means, c(0.025, 0.975), names = FALSE)

  # 4. infections in the last end_window days, in the runs that took off
  late_share <- NA
  if(check_end && num_outbreak > 0){
    late_by_run <- sapply(project_summary$output_prefix[is_outbreak], function(prefix){
      log_file <- file.path(project_dir, basename(prefix), 'event_log.txt')
      if(!file.exists(log_file)) return(NA)
      tran     <- grep('^\\[TRAN\\]', readLines(log_file), value = TRUE)
      # [TRAN] infected infector age_infected age_infector pool_type sim_day ...
      sim_day  <- as.numeric(sapply(strsplit(tran, ' '), '[', 7))
      mean(sim_day >= num_days - end_window)
    })
    late_share <- if(all(is.na(late_by_run))) NA else max(late_by_run, na.rm = TRUE)
  }

  data.frame(county                = county,
             scenario              = scenario,
             run_tag               = run_tag,
             num_days              = num_days,
             num_runs              = num_runs,
             outbreak_threshold    = outbreak_threshold,
             num_outbreaks         = num_outbreak,
             p_outbreak            = num_outbreak / num_runs,
             p_outbreak_lower      = p_ci[1],
             p_outbreak_upper      = p_ci[2],
             outbreak_size_median  = size_q[1],
             outbreak_size_p05     = size_q[2],
             outbreak_size_p95     = size_q[3],
             mean_cases_all_runs   = mean(cases),
             mean_cases_lower      = mean_ci[1],
             mean_cases_upper      = mean_ci[2],
             max_share_last_days   = late_share,
             stringsAsFactors      = FALSE)
}

# Summarise all projects in output_dir whose folder name contains project_pattern.
#   latest_only: if a county x scenario was run more than once, keep the most recent project
#   Writes the table to output_dir/measles_scenario_summary_<date>.csv and returns it.
summarise_measles_scenarios <- function(output_dir = 'sim_output', project_pattern = '_measles_',
                                        outbreak_threshold = 200, num_boot = 2000,
                                        check_end = TRUE, end_window = 30,
                                        latest_only = TRUE, seed = 2026){

  set.seed(seed)  # reproducible bootstrap intervals
  project_dirs <- list.dirs(output_dir, recursive = FALSE)
  project_dirs <- sort(project_dirs[grepl(project_pattern, basename(project_dirs), fixed = TRUE)])
  if(length(project_dirs) == 0) stop('no projects matching "', project_pattern, '" in ', output_dir)

  out <- do.call(rbind, lapply(project_dirs, summarise_measles_project,
                               outbreak_threshold = outbreak_threshold, num_boot = num_boot,
                               check_end = check_end, end_window = end_window))

  # folder names start with the date and time, so the last one per county x scenario is the latest
  if(latest_only){
    key <- paste(out$county, out$scenario)
    out <- out[!duplicated(key, fromLast = TRUE), ]
  }
  out <- out[order(out$scenario, out$county), ]
  rownames(out) <- NULL

  if(check_end && any(out$max_share_last_days > 0.05, na.rm = TRUE)){
    warning('in some projects >5% of infections in an outbreak run fell in the last ', end_window,
            ' days (column max_share_last_days): those outbreaks were still going at the end of the ',
            'simulation, so their size is an underestimate.')
  }

  summary_file <- file.path(output_dir, paste0('measles_scenario_summary_', format(Sys.Date(), '%Y%m%d'), '.csv'))
  write.csv(out, summary_file, row.names = FALSE)
  message('summary written to ', summary_file)
  return(out)
}

# run with the default settings when called as a script
if(sys.nframe() == 0){
  scenario_summary <- summarise_measles_scenarios(project_pattern = "P1_medical_only")
  print(scenario_summary, digits = 3)
}
