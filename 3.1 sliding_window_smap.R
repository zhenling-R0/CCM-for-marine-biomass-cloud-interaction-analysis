##### ============================================================
#####  Moving Window SMap
##### ============================================================


packages <- c('tidyverse', 'lubridate', 'rEDM',
              'doParallel', 'foreach')

lapply(packages, require, character.only = TRUE)


cores_all <- detectCores()
cores     <- ifelse(cores_all < 9, 4, cores_all - 7)
core_type <- 'PSOCK'


# ---- Moving window Parameters ----
window_ratio <- 0.48          # window width / observed time series ~ 70 months
min_window   <- 35           # minimum window width
step_size    <- 7           # moving window step
min_windows  <- 3            # minimum window number

# ---- Batch processing  ----
save_batch_size <- 100    

# ---- Moving-window Parameters ----
dis_var   <- 'Nd'            # target
plt_var   <- 'mean_chl_a'    # predictor
tp_values <- -2:0            # tiem lag

# ---- path ----
base_dir   <- "g:/ZhenLing/AI workflow/Paper long term trend marine bio and cloud/Sensitivity test"
input_path <- file.path(base_dir, "dataset",
                        "prepare for s_map data CHL long trends impact Nd sciadv range.RData")
output_dir      <- file.path(base_dir, "sliding_window_results")
checkpoint_file <- file.path(output_dir, "window_checkpoint.RData")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)


##### ============================================================
##### 1. load data
##### ============================================================

load(input_path)

smap_data  <- CHL_effect_Nd_smap_data
group_info <- unique(smap_data$group_id)
n_groups   <- length(group_info)



##### ============================================================
##### 2. function for Moving-window
##### ============================================================

# ---- 2a. prepare data ----
prepare_smap_input <- function(data, id, plt_col, dis_col, tp) {
  df <- data %>%
    filter(group_id == id) %>%
    mutate(plt_tp = lag(.data[[plt_col]], -tp)) %>%
    filter(!is.na(plt_tp)) %>%
    select(date, all_of(dis_col), plt_tp) %>%
    na.omit()

  df <- df[order(df$date), ]
  return(df)
}


# ---- 2b. Runing SMap ----
run_smap_window <- function(df, E_val, theta_val, plt_nm, dis_nm) {
  M <- nrow(df)
  min_required <- max(E_val + 10, 20)

  if (M < min_required) {
    return(list(mean_effect = NA_real_, rho = NA_real_,
                rmse = NA_real_, n_pred = 0L,
                error = sprintf("n=%d < min=%d", M, min_required)))
  }

  embed_mat <- tryCatch(
    Embed(dataFrame = df, E = E_val, tau = -1, columns = dis_nm),
    error = function(e) return(NULL)
  )
  if (is.null(embed_mat)) {
    return(list(mean_effect = NA_real_, rho = NA_real_,
                rmse = NA_real_, n_pred = 0L, error = "Embed failed"))
  }

  dataFrame <- cbind(
    df[E_val:M, 'date'],
    df[E_val:M, dis_nm],
    embed_mat[E_val:M, 1:(E_val - 1), drop = FALSE],
    df[E_val:M, 'plt_tp']
  ) %>% as.data.frame()

  names(dataFrame) <- c('date', dis_nm, letters[1:(E_val - 1)], plt_nm)
  dataFrame <- dataFrame[order(dataFrame$date), ]

  columns <- paste(
    paste(letters[1:(E_val - 1)], collapse = ' '),
    plt_nm, sep = ' '
  )

  m   <- nrow(dataFrame)
  lib <- data.frame(star = 1, lib = floor(m / 2))
  pred <- data.frame(pred = floor(m / 2) + 2, lib_out = m)

  smap <- tryCatch(
    SMap(dataFrame = dataFrame, embedded = TRUE,
         columns = columns, target = dis_nm,
         lib = lib, pred = pred, theta = theta_val,
         Tp = 1, E = E_val),
    error = function(e) return(NULL)
  )

  if (is.null(smap)) {
    return(list(mean_effect = NA_real_, rho = NA_real_,
                rmse = NA_real_, n_pred = 0L, error = "SMap failed"))
  }

  effect_vec  <- smap$coefficients[[2 + E_val]]
  mean_effect <- mean(effect_vec, na.rm = TRUE)

  pred_df    <- smap$predictions
  valid_rows <- complete.cases(pred_df$Observations, pred_df$Predictions)

  if (sum(valid_rows) < 5) {
    rho  <- NA_real_
    rmse <- NA_real_
  } else {
    rho  <- cor(pred_df$Observations[valid_rows],
                pred_df$Predictions[valid_rows])
    res  <- pred_df$Observations[valid_rows] - pred_df$Predictions[valid_rows]
    rmse <- sqrt(mean(res^2))
  }

  list(mean_effect = mean_effect, rho = rho, rmse = rmse,
       n_pred = sum(valid_rows), error = NA_character_)
}


##### ============================================================
##### 3. Setting task list
##### ============================================================

task_list <- list()
task_idx  <- 1

for (g in seq_along(group_info)) {
  group_id <- group_info[g]

  group_rows <- smap_data %>% filter(group_id == !!group_id)
  E_val      <- unique(group_rows$E)
  theta_val  <- unique(group_rows$theta)

  if (length(E_val) != 1 || length(theta_val) != 1) next
  if (E_val > 26) next

  for (tp in tp_values) {
    df_prepared <- prepare_smap_input(smap_data, group_id, plt_var, dis_var, tp)
    n <- nrow(df_prepared)

    window_width <- max(floor(n * window_ratio), min_window)
    window_width <- min(window_width, n)

    if (window_width < E_val + 10) next

    window_starts <- seq(1, n - window_width + 1, by = step_size)
    if (length(window_starts) < min_windows) {
      alt_step <- max(1, floor((n - window_width) / (min_windows - 1)))
      window_starts <- seq(1, n - window_width + 1, by = alt_step)
    }
    n_windows <- length(window_starts)

    if (n_windows < 2) next

    task_list[[task_idx]] <- list(
      group_id      = as.character(group_id),
      tp            = tp,
      E_val         = E_val,
      theta_val     = theta_val,
      n_obs         = n,
      window_width  = window_width,
      window_starts = window_starts,
      df_prepared   = df_prepared
    )
    task_idx <- task_idx + 1
  }

}


rm(smap_data, CHL_effect_Nd_smap_data, group_rows)
gc()


##### ============================================================
##### 4. check finished tasks
##### ============================================================

completed_tasks <- character(0)

if (file.exists(checkpoint_file)) {

  load(checkpoint_file)

} else {
  all_window_summaries <- list()
  all_window_details   <- list()
  run_log <- data.frame(
    group_id     = character(),
    tp_value     = integer(),
    n_obs        = integer(),
    window_width = integer(),
    n_windows    = integer(),
    n_ok         = integer(),
    n_fail       = integer(),
    stringsAsFactors = FALSE
  )
}

pending_idx <- which(!sapply(task_list, function(x) {
  paste(x$group_id, x$tp, sep = "_") %in% completed_tasks
}))



##### ============================================================
##### 5. Runing SMap with Moving-Window
##### ============================================================

if (length(pending_idx) > 0) {

  t_start_total <- Sys.time()

  n_pending <- length(pending_idx)

  for (i in seq_along(pending_idx)) {

    task_i   <- pending_idx[i]
    task     <- task_list[[task_i]]
    group_id <- task$group_id
    tp       <- task$tp
    E_val    <- task$E_val
    theta_val <- task$theta_val
    n_obs    <- task$n_obs
    window_width  <- task$window_width
    window_starts <- task$window_starts
    df_prepared   <- task$df_prepared
    n_windows     <- length(window_starts)


    window_results <- vector("list", n_windows)

    for (w in seq_along(window_starts)) {
      w_start <- window_starts[w]
      w_end   <- w_start + window_width - 1
      df_win  <- df_prepared[w_start:w_end, ]

      res <- run_smap_window(df_win, E_val, theta_val, plt_var, dis_var)

      window_results[[w]] <- data.frame(
        group_id     = group_id,
        dis          = dis_var,
        plt          = plt_var,
        tp_value     = tp,
        window_idx   = w,
        window_start = w_start,
        window_end   = w_end,
        window_mid   = (w_start + w_end) / 2,
        mean_effect  = res$mean_effect,
        rho          = res$rho,
        rmse         = res$rmse,
        n_pred       = res$n_pred,
        error        = if (is.na(res$error)) "" else res$error,
        stringsAsFactors = FALSE
      )
    }

    window_df <- bind_rows(window_results)
    n_ok   <- sum(!is.na(window_df$mean_effect))
    n_fail <- sum(is.na(window_df$mean_effect))


    if (n_ok >= 2) {
      ok_df <- window_df %>% filter(!is.na(mean_effect))

      mean_across <- mean(ok_df$mean_effect, na.rm = TRUE)
      sd_across   <- sd(ok_df$mean_effect, na.rm = TRUE)
      cv_across   <- ifelse(abs(mean_across) > 1e-10,
                            sd_across / abs(mean_across), NA_real_)

      if (n_ok >= 3) {
        trend_fit <- tryCatch(
          lm(mean_effect ~ window_mid, data = ok_df),
          error = function(e) NULL
        )
        if (!is.null(trend_fit)) {
          trend_slope     <- coef(trend_fit)["window_mid"]
          trend_pvalue    <- summary(trend_fit)$coefficients["window_mid", "Pr(>|t|)"]
          trend_r_squared <- summary(trend_fit)$r.squared
        } else {
          trend_slope <- trend_pvalue <- trend_r_squared <- NA_real_
        }
      } else {
        trend_slope <- trend_pvalue <- trend_r_squared <- NA_real_
      }

      sign_positive <- mean(ok_df$mean_effect > 0, na.rm = TRUE)

      if (all(!is.na(ok_df$rho)) && any(ok_df$rho > 0, na.rm = TRUE)) {
        weights <- pmax(ok_df$rho, 0)
        weighted_mean <- if (sum(weights) > 0) {
          weighted.mean(ok_df$mean_effect, weights, na.rm = TRUE)
        } else mean_across
      } else {
        weighted_mean <- mean_across
      }

      summary_df <- data.frame(
        group_id        = group_id,
        dis             = dis_var,
        plt             = plt_var,
        tp_value        = tp,
        n_obs           = n_obs,
        window_width    = window_width,
        step_used       = if (n_windows > 1) window_starts[2] - window_starts[1] else NA,
        n_windows       = n_windows,
        n_ok            = n_ok,
        n_fail          = n_fail,
        mean_across     = mean_across,
        sd_across       = sd_across,
        cv_across       = cv_across,
        min_effect      = min(ok_df$mean_effect, na.rm = TRUE),
        max_effect      = max(ok_df$mean_effect, na.rm = TRUE),
        q25_effect      = quantile(ok_df$mean_effect, 0.25, na.rm = TRUE),
        q75_effect      = quantile(ok_df$mean_effect, 0.75, na.rm = TRUE),
        weighted_mean   = weighted_mean,
        sign_positive   = sign_positive,
        mean_rho        = mean(ok_df$rho, na.rm = TRUE),
        min_rho         = min(ok_df$rho, na.rm = TRUE),
        trend_slope     = trend_slope,
        trend_pvalue    = trend_pvalue,
        trend_r_squared = trend_r_squared,
        E               = E_val,
        theta           = theta_val,
        stringsAsFactors = FALSE
      )

      status_icon <- if (!is.na(trend_pvalue) && trend_pvalue < 0.05) {
        if (trend_slope > 0) "↗" else "↘"
      } else if (!is.na(cv_across) && cv_across > 0.5) "~" else "="

    } else {
      status_icon <- "!"
      summary_df <- data.frame(
        group_id = group_id, dis = dis_var, plt = plt_var,
        tp_value = tp, n_obs = n_obs, window_width = window_width,
        step_used = NA, n_windows = n_windows, n_ok = n_ok, n_fail = n_fail,
        mean_across = NA, sd_across = NA, cv_across = NA,
        min_effect = NA, max_effect = NA,
        q25_effect = NA, q75_effect = NA,
        weighted_mean = NA, sign_positive = NA,
        mean_rho = NA, min_rho = NA,
        trend_slope = NA, trend_pvalue = NA, trend_r_squared = NA,
        E = E_val, theta = theta_val,
        stringsAsFactors = FALSE
      )
    }

    # ---- Save ----
    group_file <- file.path(output_dir,
                            sprintf("Group_%s_windows.RData", group_id))
    save(window_df, summary_df, file = group_file)

    all_window_summaries[[length(all_window_summaries) + 1]] <- summary_df
    all_window_details[[length(all_window_details) + 1]]     <- window_df

    run_log <- rbind(run_log, data.frame(
      group_id = group_id, tp_value = tp, n_obs = n_obs,
      window_width = window_width, n_windows = n_windows,
      n_ok = n_ok, n_fail = n_fail,
      stringsAsFactors = FALSE
    ))

    task_id <- paste(group_id, tp, sep = "_")
    completed_tasks <- c(completed_tasks, task_id)


    # ---- Checkpoint ----
    if (i %% save_batch_size == 0) {
      summaries_df <- bind_rows(all_window_summaries)
      details_df   <- bind_rows(all_window_details)
      save(summaries_df, details_df, run_log, completed_tasks,
           file = checkpoint_file)
    }

    rm(window_results, window_df, df_prepared)
    task_list[[task_i]]$df_prepared <- NULL
    gc(FALSE)
  }

  t_end_total <- Sys.time()
  total_mins <- difftime(t_end_total, t_start_total, units = "mins")
}


##### ============================================================
##### 6. Summary output
##### ============================================================


all_summaries_df <- bind_rows(all_window_summaries)
all_details_df   <- bind_rows(all_window_details)

save(all_summaries_df, all_details_df, run_log, completed_tasks,
     file = checkpoint_file)

write.csv(all_summaries_df,
          file = file.path(output_dir, "all_groups_window_summary.csv"),
          row.names = FALSE)

write.csv(run_log,
          file = file.path(output_dir, "window_run_log.csv"),
          row.names = FALSE)


