#' Plot proportion of errors per item in the IAT
#' 
#' Plot proportion of errors in the IAT to see if any items yield high error rates. The data is automatically cleaned
#' (i.e., trials with RT > 10000 or < 180 are deleted) to avoid over/underinflation of mean error estimates
#' 
#' @param my_data The raw dataframe to be used
#' @param item_name A string of the variable identifying the items
#' @param trial_latency A string of the variable name for the latency of each trial.
#' @param trial_error A string of the variable name identifying whether a trial was an error or not (1 = error)
#' @import ggplot2 dplyr
#' @export

plotItemErr <- function(my_data, item_name, trial_latency, trial_error){

  by_item_error <- my_data %>%
    group_by(.data[[item_name]]) %>%
    filter(.data[[trial_latency]] > 180 & .data[[trial_latency]] < 10000) %>%
    summarise(prop_errors = sum(.data[[trial_error]] == 1)/length(.data[[trial_error]]), .groups = "drop") %>%
    mutate(item_name = factor(.data[[item_name]], levels = .data[[item_name]][order(prop_errors)]))

  ggplot(by_item_error, aes(x = item_name, y = prop_errors)) +
    geom_bar(fill = "dark gray", stat = "identity") +
    geom_hline(aes(yintercept = mean(by_item_error$prop_errors)), linewidth = 1.5) +
    labs(x = "Item\n", y = "\nProportion Errors") +
    coord_flip() +
    theme_bw()

}