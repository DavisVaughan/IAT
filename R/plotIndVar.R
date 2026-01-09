#' Plot individual variability in the IAT
#' 
#' Plot mean participant reaction time with 95\% confidence intervals to see how reaction time varies by participant. The data is automatically cleaned
#' (i.e., no error trials, trials with RT > 10000 or < 180 are deleted) to avoid over/underinflation of mean estimates and only includes trials from
#' essential blocks.
#' 
#' @param my_data The raw dataframe to be used
#' @param session_id A string of the variable name identifying each unique participant.
#' @param block_name A string of the variable name for the blocks
#' @param trial_blocks A vector of the four essential blocks in the seven-block IAT (i.e., B3, B4, B6, and B7).
#' @param trial_latency A string of the variable name for the latency of each trial.
#' @param trial_error A string of the variable name identifying whether a trial was an error or not (1 = error)
#' @import ggplot2 dplyr
#' @importFrom stats reshape sd
#' @export

plotIndVar <- function(my_data, block_name, trial_blocks, session_id, trial_latency, trial_error){

  if(length(unique(my_data[, session_id])) > 100){

    sample_ids <- sample(unique(my_data[, session_id]), 100)

    my_data <- my_data %>%
      filter(.data[[session_id]] %in% sample_ids)

    warning("Your total sample size is > 100. A random subsample was taken for plotting.")

  }

  by_part <- my_data %>%
    group_by(.data[[session_id]]) %>%
    filter(.data[[trial_latency]] > 180 & .data[[trial_latency]] < 10000,
           .data[[trial_error]] == 0,
           .data[[block_name]] %in% trial_blocks) %>%
    summarise(mean_rt = mean(.data[[trial_latency]]),
              rt_se = sd(.data[[trial_latency]])/length(.data[[trial_latency]]), .groups = "drop") %>%
    mutate(session_id = factor(.data[[session_id]], levels = .data[[session_id]][order(mean_rt)]))

  ggplot(by_part, aes(x = session_id, y = mean_rt)) +
    geom_errorbar(aes(ymin =  by_part$mean_rt - 2 * by_part$rt_se,
                      ymax = by_part$mean_rt + 2 * by_part$rt_se), width = 0) +
    geom_point() +
    labs(x = "Session ID\n", y = "\nMean Reaction Time") +
    coord_flip() +
    theme_bw()

}
