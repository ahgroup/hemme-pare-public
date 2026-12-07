function_plot_concept_figures <- function(results_dirs, out_dir) {
  # simulate range of pre-vaccination titers on log2 scale
  pretiter_log2 <- seq(0, 12, length.out = 200)
  
  ## CONCEPT FIGURE 1 -----
  # PARE SHAPES
  # flat no change 
  flat_0 <- tibble::tibble(
    pretiter_log2 = pretiter_log2,
    titer_increase_log2 = 0,
    pattern = "No boost"
  )
  
  # flat 4 fold 
  flat_4 <- tibble::tibble(
    pretiter_log2 = pretiter_log2,
    titer_increase_log2 = 2,
    pattern = "4-fold boost"
  )
  
  # inverse linear relationship
  inv_linear <- tibble::tibble(
    pretiter_log2 = pretiter_log2,
    titer_increase_log2 = 6 - 0.75 * pretiter_log2, # bounded to [0,12]
    pattern = "Linear"
  )
  
  # smooth threshold effect using a logistic (sigmoid) decay
  threshold <- tibble::tibble(
    pretiter_log2 = pretiter_log2,
    titer_increase_log2 = 4 / (1 + exp(13 * (pretiter_log2 - 4))), # smoother drop-off
    pattern = "Threshold effect"
  )
  
  # non-monotonic relationship (fit natural cubic spline)
  spline_fit <- stats::lm(
    y ~ splines::ns(pretiter_log2, df = 5),  # df controls smoothness
    data = tibble::tibble(
      pretiter_log2 = pretiter_log2,
      bump = 5 * exp(-((pretiter_log2 - 3)^2) / (5 * 1.25^2)),
      decay = 1.5 * exp(-pretiter_log2 / 2),
      y = pmax(0, pmin(12, bump + decay))
    )
  )
  
  # generate spline-based values
  non_monotonic <- tibble::tibble(
    pretiter_log2 = pretiter_log2,
    titer_increase_log2 = stats::predict(spline_fit, new_data = pretiter_log2),
    pattern = "Non-monotonic"
  )
  
  # sigmoid relationship
  reverse_sigmoid <- tibble::tibble(
    pretiter_log2 = pretiter_log2,
    titer_increase_log2 = 4.5 / (1 + (pretiter_log2 / 4)^5),
    pattern = "Sigmoid"
  )
  
  # Combine all patterns into one dataset
  pare_data_sim <- dplyr::bind_rows(
    inv_linear,
    threshold,
    non_monotonic,
    reverse_sigmoid,
    flat_4,
    flat_0
  ) |>
    dplyr::mutate(
      posttiter_log2 = titer_increase_log2 + pretiter_log2,
      pattern = factor(
        pattern,
        levels = c(
          "No boost",
          "4-fold boost",
          "Linear",
          "Sigmoid",
          "Threshold effect",
          "Non-monotonic"
        )
      )
    ) |>
    dplyr::filter(pattern != "Threshold effect")
  
  # For each pattern, take the first x value (leftmost point)
  label_data <- pare_data_sim |>
    dplyr::group_by(pattern) |>
    dplyr::slice_min(order_by = pretiter_log2, n = 1) |> # Get first x per pattern
    dplyr::ungroup() |>
    dplyr::mutate(
      posttiter_log2 = titer_increase_log2 + pretiter_log2, # compute posttiter
      label_y = titer_increase_log2 + 0.25, # position slightly below the curve
      # label_y = dplyr::if_else(pattern == "Linear", titer_increase_log2, label_y)
    )
  
  # Plot all three patterns
  pare_plot <- pare_data_sim |>
    ggplot2::ggplot(
      ggplot2::aes(
        x = pretiter_log2,
        y = titer_increase_log2,
        color = pattern,
        linetype = pattern
      )
    ) +
    
    ggplot2::geom_line(size = 1.2) +
    
    ggplot2::labs(
      # title = "Potential relationships between pre-titer and titer increase (log scale)",
      # x = expression("Pre-titer (log"[2] * ")"),
      # y = expression("Titer increase (log"[2] * ")"),
      x = "Pre-titer",
      y = "Titer increase",
      color = "Relationship"
    ) +
    
    # ggplot2::geom_text(
    shadowtext::geom_shadowtext(
      data = label_data,
      ggplot2::aes(label = pattern, y = label_y),
      hjust = .01,
      vjust = 1.2,
      size = 5,
      fontface = "bold",
      bg.colour = "white",
      show.legend = FALSE
    ) +
    
    ggplot2::scale_x_continuous(
      breaks = seq(0, 12, by = 2),
      labels = 5 * 2^seq(0, 12, by = 2)
    ) +
    
    ggplot2::scale_y_continuous(
      breaks = seq(-2, 12, by = 2),
      labels = 2^seq(-2, 12, by = 2)
    ) +
    
    ggplot2::coord_cartesian(
      xlim = c(0, 10),
      ylim = c(-2, 6)
    ) +
    
    theme_ms(base_size = 10) +
    
    ggplot2::theme(
      legend.position = "none",
      panel.grid.minor = ggplot2::element_blank(),
      # # plot.title = ggplot2::element_text(size = 45),
      # axis.title = ggplot2::element_text(size = 90),
      # axis.text = ggplot2::element_text(size = 75),
      axis.text.x = ggplot2::element_text(angle = 90)
    ) +
    
    ggplot2::scale_color_manual(
      values = c(
        "slategray", # "#0072B2",
        "slategray", # "#D55E00",
        "#E69F00", # Linear
        "#56B4E9", # Sigmoid
        "#009E73" # Spline
      )
    ) +
    
    ggplot2::scale_linetype_manual(
      values = c(
        "longdash", # no boost
        "dashed", # four-fold boost
        "solid", # linear
        "twodash", # sigmoid
        "dotdash" # ncs
      )
    )
  
  # save the plot
  ggplot2::ggsave(
    pare_plot,
    filename = here::here(out_dir, "fig-potential-pare-shapes.png"),
    units = "mm",
    width = 180,
    height = 180 * (9/16),
    dpi = 300
  )
  
  ## CONCEPT FIGURE 2 -----
  # IMPACT OF VARYING SIGMOID PARAMETERS
  
  # Define parameter ranges to explore
  param_grid <- tibble::tibble(
    parameter = c(rep("c", 3), rep("b", 3), rep("a", 3), rep("d", 3)),
    value = c(2, 4, 6, 0.5, 2, 4, 2, 4, 6, 0, 1, 2)
  )
  
  # Lower asymptote (a), upper asymptote (d),
  # inflection point (c), slope (b)
  default_pars <- list(
    a = 4,
    d = 1,
    c = 4,
    b = 2
  )
  
  ## ---- 4-parameter logistic function ----
  # Returns expected titer increase (log2 scale)
  four_pl <- function(x, a, d, c, b) {
    d + (a - d) / (1 + (x / c)^b)
  }
  
  varying_sigmoid_dat <- param_grid |>
    dplyr::rowwise() |>
    dplyr::mutate(
      # Replace only the parameter being varied
      pars = list(utils::modifyList(
        default_pars,
        setNames(list(value), parameter)
      )),
      
      data = list(
        tibble::tibble(
          x = pretiter_log2,
          y = four_pl(
            x = pretiter_log2,
            a = pars$a,
            d = pars$d,
            c = pars$c,
            b = pars$b
          )
        )
      )
    ) |>
    tidyr::unnest(cols = data) |>
    dplyr::select(-pars) |>
    dplyr::mutate(
      parameter = factor(parameter, levels = c("a", "d", "b", "c"))
    ) |>
    dplyr::arrange(parameter)
  
  labels <- varying_sigmoid_dat |>
    dplyr::group_by(parameter, value) |>
    dplyr::filter(
      (parameter == "a" & x == min(x)) |
        (parameter != "a" & x == max(x))
    ) |>
    dplyr::mutate(
      hjust_value = dplyr::if_else(parameter == "a", 1.1, -0.1), # left for ymax, right for others
      # add vertical adjustment to avoid overlapping with value labels
      vjust_default = dplyr::if_else(parameter == "ymax", 1.5, -1.5)
    ) |>
    dplyr::full_join(
      varying_sigmoid_dat |>
        dplyr::group_by(parameter) |>
        dplyr::reframe(max_x = max(x), max_y = max(y)) |>
        dplyr::distinct()
    ) |>
    dplyr::ungroup()
  
  varying_sigmoid_plot <- varying_sigmoid_dat |>
    ggplot2::ggplot(ggplot2::aes(
      x = x,
      y = y,
      color = as.factor(value)
    )) +
    
    ggplot2::geom_line(linewidth = 1.2) +
    
    ggplot2::facet_wrap( ~ parameter, ncol = 2) +
    
    ggplot2::geom_text(
      data = labels,
      ggplot2::aes(label = value, hjust = hjust_value),
      vjust = 0.5,
      show.legend = FALSE,
      size = 5
    ) +
    
    ggplot2::labs(
      subtitle = "Default values: a = 4; d = 1; c = 4; b = 2",
      x = expression("Pre-titer (log"[2] * ")"),
      y = expression("Titer increase (log"[2] * ")"),
      # x = "Pre-titer",
      # y = "Titer increase",
      color = "Parameter value"
    ) +
    
    ggplot2::scale_x_continuous(
      breaks = seq(0, 12, by = 2),
      # labels = 5 * 2^seq(0, 12, by = 2)
    ) +
    
    ggplot2::scale_y_continuous(
      breaks = seq(-2, 12, by = 2),
      # labels = 2^seq(-2, 12, by = 2)
    ) +
    
    theme_ms(base_size = 10) +
    
    ggplot2::theme(
      legend.position = "none", # remove global legend
      strip.text = ggplot2::element_text(face = "bold")
    ) +
    
    ggplot2::coord_cartesian(clip = "off")
  
  # Save the plot
  ggplot2::ggsave(
    varying_sigmoid_plot,
    filename = here::here(out_dir,"fig-sigmoid-parameter-impact.png"),
    units = "mm",
    width = 180,
    height = 180 * (12/16),
    dpi = 300
  )
  
  return(
    list(
      pare_plot = pare_plot,
      varying_sigmoid_plot = varying_sigmoid_plot
    )
  )
}
