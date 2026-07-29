##### ============================================================
#####  Block Bootstrap SMap — Uncertainty Quantification
##### ============================================================


packages <- c('tidyverse', 'lubridate', 'rEDM',
              'doParallel', 'foreach')

lapply(packages, require, character.only = TRUE)


cores_all <- detectCores()
cores     <- ifelse(cores_all < 9, 4, cores_all - 7)
core_type <- 'PSOCK'



# ---- Bootstrap Parameters ----
B                <- 500      # bootstrap iterations
block_len_method <- 7   # block length
min_block_len    <- 3        # minimum block length
ci_level         <- 0.95     # Confidence interval
alpha            <- 1 - ci_level
ci_lower_prob    <- alpha / 2
ci_upper_prob    <- 1 - alpha / 2


# ---- Batch processing  ----
save_batch_size  <- 100      


# ---- variables setting ----
dis_var   <- 'Nd'            # target（effect variable）
plt_var   <- 'mean_chl_a'    # predictor（driver variable）
tp_values <- -2:0            # time delay

# ---- path ----
base_dir   <- "g:/ZhenLing/Sensitivity test"
input_path <- file.path(base_dir, "dataset",
                        "prepare for s_map data CHL long trends impact Nd sciadv range.RData")
output_dir <- file.path(base_dir, "bootstrap_results")
checkpoint_file <- file.path(output_dir, "bootstrap_checkpoint.RData")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)


##### ============================================================
##### 1. load data
##### ============================================================

load(input_path)

smap_data  <- CHL_effect_Nd_smap_data
group_info <- unique(smap_data$group_id)
n_groups   <- length(group_info)



##### ============================================================
##### 2. function for block bootstrap
##### ============================================================

# ---- 2a. check block length ----
determine_block_len <- function(n, method = "auto", min_len = 3) {
  if (is.numeric(method) && method == round(method) && method > 0) {
    return(method)
  }
  l <- floor(n^(1/3))
  l <- max(l, min_len)
  return(min(l, n))  
}


# ---- 2b. Moving Block Bootstrap ----
mbb_sample <- function(data, block_len) {
  n <- nrow(data)
  if (n <= block_len) {
    block_len <- max(2, floor(n / 2))
  }

  n_blocks <- ceiling(n / block_len)
  max_start <- max(1, n - block_len + 1)
  block_starts <- sample(max_start, n_blocks, replace = TRUE)

  boot_idx <- unlist(lapply(block_starts, function(s) {
    s:min(s + block_len - 1, n)
  }))
  boot_idx <- boot_idx[1:n]

  return(data[boot_idx, , drop = FALSE])
}


# ---- 2c. prepare data for time delay  ----
prepare_smap_input <- function(data, id, plt_col, dis_col, tp) {
  df <- data %>%
    filter(group_id == id) %>%
    dplyr::mutate(plt_tp = lag(.data[[plt_col]], -tp)) %>%
    filter(!is.na(plt_tp)) %>%
    select(date, all_of(dis_col), plt_tp) %>%
    na.omit()

  df <- df[order(df$date), ]
  return(df)
}


# ---- 2d. SMap  ----
run_smap_once <- function(df, E_val, theta_val, plt_nm, dis_nm) {
  M <- nrow(df)

  if (M < E_val + 5) {
    return(NA_real_)
  }


  embed_mat <- tryCatch(
    Embed(dataFrame = df, E = E_val, tau = -1, columns = dis_nm),
    error = function(e) return(NULL)
  )
  if (is.null(embed_mat)) return(NA_real_)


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
    plt_nm,
    sep = ' '
  )

  m   <- nrow(dataFrame)
  lib <- data.frame(star = 1, lib = floor(m / 2))
  pred <- data.frame(pred = floor(m / 2) + 2, lib_out = m)

  smap <- tryCatch(
    SMap(
      dataFrame = dataFrame,
      embedded  = TRUE,
      columns   = columns,
      target    = dis_nm,
      lib       = lib,
      pred      = pred,
      theta     = theta_val,
      Tp        = 1,
      E         = E_val
    ),
    error = function(e) return(NULL)
  )
  if (is.null(smap)) return(NA_real_)

  effect_vec <- smap$coefficients[[2 + E_val]]
  mean(effect_vec, na.rm = TRUE)
}


##### ============================================================
##### 3. prepare data: group by "group_id" & "tp" 
##### ============================================================


# task list：including group_id, tp, E, theta, df_prepared)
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

    if (n < 20) next

    task_list[[task_idx]] <- list(
      group_id    = as.character(group_id),
      tp          = tp,
      E_val       = E_val,
      theta_val   = theta_val,
      n_obs       = n,
      block_len   = determine_block_len(n, block_len_method, min_block_len),
      df_prepared = df_prepared
    )
    task_idx <- task_idx + 1
  }


}

n_tasks <- length(task_list)


rm(smap_data, CHL_effect_Nd_smap_data, group_rows)
gc()


##### ============================================================
##### 4. check finished tasks
##### ============================================================

completed_tasks <- character(0)

if (file.exists(checkpoint_file)) {
 
  load(checkpoint_file)  # load all_summaries, run_log, completed_tasks
  
} else {
  all_summaries <- list()
  run_log <- data.frame(
    group_id    = character(),
    tp_value    = integer(),
    n_obs       = integer(),
    block_len   = integer(),
    n_boot_ok   = integer(),
    n_boot_fail = integer(),
    stringsAsFactors = FALSE
  )
}

# filter out the finished tasks
pending_idx <- which(!sapply(task_list, function(x) {
  task_id <- paste(x$group_id, x$tp, sep = "_")
  task_id %in% completed_tasks
}))




##### ============================================================
##### 5. Running Block Bootstrap
##### ============================================================

if (length(pending_idx) > 0) {


  t_start_total <- Sys.time()


  cl <- makeCluster(cores, type = core_type)
  registerDoParallel(cl)


  clusterExport(cl, c("mbb_sample", "run_smap_once",
                       "plt_var", "dis_var"),
                envir = environment())

  n_pending <- length(pending_idx)

  for (i in seq_along(pending_idx)) {

    task_i  <- pending_idx[i]
    task    <- task_list[[task_i]]
    group_id <- task$group_id
    tp       <- task$tp
    E_val    <- task$E_val
    theta_val <- task$theta_val
    n_obs    <- task$n_obs
    block_len <- task$block_len
    df_prepared <- task$df_prepared


    boot_effects <- foreach(
      b       = 1:B,
      .packages = c("rEDM", "tidyverse", "lubridate"),
      .combine = c,
      .inorder = FALSE,
      .errorhandling = "pass"
    ) %dopar% {

      df_boot <- mbb_sample(df_prepared, block_len)

      run_smap_once(
        df        = df_boot,
        E_val     = E_val,
        theta_val = theta_val,
        plt_nm    = plt_var,
        dis_nm    = dis_var
      )
    }

  
    boot_effects_num <- as.numeric(boot_effects[!is.na(boot_effects) &
                                                is.finite(boot_effects)])
    n_ok   <- length(boot_effects_num)
    n_fail <- B - n_ok

    if (n_ok >= 50) {

      ci_lo <- quantile(boot_effects_num, probs = ci_lower_prob, na.rm = TRUE)
      ci_hi <- quantile(boot_effects_num, probs = ci_upper_prob, na.rm = TRUE)
      boot_mean   <- mean(boot_effects_num)
      boot_median <- median(boot_effects_num)
      boot_sd     <- sd(boot_effects_num)


      boot_df <- data.frame(
        group_id  = group_id,
        tp_value  = tp,
        boot_iter = seq_along(boot_effects_num),
        effect    = boot_effects_num,
        stringsAsFactors = FALSE
      )

      summary_df <- data.frame(
        group_id      = group_id,
        dis           = dis_var,
        plt           = plt_var,
        tp_value      = tp,
        n_obs         = n_obs,
        block_len     = block_len,
        E             = E_val,
        theta         = theta_val,
        mean_effect   = boot_mean,
        median_effect = boot_median,
        sd_effect     = boot_sd,
        ci_lower      = ci_lo,
        ci_upper      = ci_hi,
        ci_level      = ci_level,
        n_boot_ok     = n_ok,
        n_boot_fail   = n_fail,
        stringsAsFactors = FALSE
      )

      group_file <- file.path(output_dir,
                              sprintf("Group_%s_bootstrap.RData", group_id))
      save(boot_df, summary_df, file = group_file)

      all_summaries[[length(all_summaries) + 1]] <- summary_df

      status_icon <- if (ci_lo > 0) "+" else if (ci_hi < 0) "-" else "0"
    } else {
      status_icon <- "!"
      summary_df <- data.frame(
        group_id      = group_id,
        dis           = dis_var,
        plt           = plt_var,
        tp_value      = tp,
        n_obs         = n_obs,
        block_len     = block_len,
        E             = E_val,
        theta         = theta_val,
        mean_effect   = NA_real_,
        median_effect = NA_real_,
        sd_effect     = NA_real_,
        ci_lower      = NA_real_,
        ci_upper      = NA_real_,
        ci_level      = ci_level,
        n_boot_ok     = n_ok,
        n_boot_fail   = n_fail,
        stringsAsFactors = FALSE
      )
      all_summaries[[length(all_summaries) + 1]] <- summary_df
    }

    run_log <- rbind(run_log, data.frame(
      group_id = group_id, tp_value = tp,
      n_obs = n_obs, block_len = block_len,
      n_boot_ok = n_ok, n_boot_fail = n_fail,
      stringsAsFactors = FALSE
    ))

    
    task_id <- paste(group_id, tp, sep = "_")
    completed_tasks <- c(completed_tasks, task_id)



    # ---- save ----
    if (i %% save_batch_size == 0) {
      all_summaries_df <- bind_rows(all_summaries)
      save(all_summaries_df, run_log, completed_tasks,
           file = checkpoint_file)
      
    }

    
    rm(boot_effects, boot_effects_num, boot_df, df_prepared)
    task_list[[task_i]]$df_prepared <- NULL
    gc(FALSE)
  }

  stopCluster(cl)
  t_end_total <- Sys.time()
  total_mins <- difftime(t_end_total, t_start_total, units = "mins")

  
}


##### ============================================================
##### 6. output
##### ============================================================


all_summaries_df <- bind_rows(all_summaries)

save(all_summaries_df, run_log, completed_tasks,
     file = checkpoint_file)

write.csv(all_summaries_df,
          file = file.path(output_dir, "all_groups_bootstrap_summary.csv"),
          row.names = FALSE)

write.csv(run_log,
          file = file.path(output_dir, "bootstrap_run_log.csv"),
          row.names = FALSE)


