library(rlang)  #ggpubr needs to fix this but for now we just load it


trait_title <- list(
  "biomass" = bquote("Biomass [total]"),
  "root" = bquote("Biomass [root]"),
  "leaf" = bquote("Biomass [leaf]"),
  "stem" = bquote("Biomass [stem]"),
  "diameter" = bquote("Delta ~~ Diameter"),
  "height" = bquote("Delta ~~ Height"),
  "internodes" = bquote("Delta ~~ Internodes"),
  "height.end" = bquote("Height [end]"),
  "height.start" = bquote("Height [start]"),
  "diameter.end" = bquote("Diameter [end]"),
  "diameter.start" = bquote("Diameter [start]"),
  "internodes.start" = bquote("Internodes [start]"),
  "internodes.end" = bquote("Internodes [end]"),
  "A" = bquote("A[net]"),
  "Ci" = bquote("C[i]"),
  "ETR" = "ETR",
  "Gs" = bquote("g[s]")
)

trait_units <- list(
	"biomass" = "g.DW^-1",
	"leaf" = "g.DW^-1",
	"stem" = "g.DW^-1",
	"root" = "g.DW^-1",
	"height" = "mm",
	"height.start" = "mm",
	"height.end" = "mm",
	"diameter" = "mm",
	"diameter.start" = "mm",
	"diameter.end" = "mm",
	"internodes" = "count",
	"internodes.start" = "count",
	"internodes.end" = "count",
	"A" = bquote("mu*mol*.m^2*.s^-1"),
	"Ci" = bquote("mu*mol*.mol^-1"),
	"ETR" = bquote("mu*mol*.m^2*.s^-1"),
	"Gs" = bquote("mmol*.m^2*.s^-1")
)

coalesce <- dplyr::coalesce
bind_anovas <- function(anova_list) {
  anova_list |>
  dplyr::bind_rows() |>
  tibble::rownames_to_column("term") |>
  dplyr::mutate(
	term = stringr::str_extract(term, '.+(?=\\.\\.\\.)'),
	p.val = do.call(coalesce, dplyr::pick(dplyr::any_of(c("Pr..Chisq.", "Pr..F.", "Pr(>F)"))))
  ) |>
  dplyr::filter(term != "Residuals") |>
  dplyr::select(trait, term, p.val) |>
  tidyr::pivot_wider(values_from = p.val, names_from=term)
}


fit_temp <- function(trait, observations) {
  if (trait_units[[trait]] == "count") {
	m <- glm(
	  as.formula(paste(trait, "~", "temperature")),
	  observations,
	  family="poisson"
	)
  } else {
	m <- lm(
	  as.formula(paste(trait, "~", "temperature")),
	  observations
	)
  }
  return(m)
}

fit_group <- function(trait, observations) {
  if (trait_units[[trait]] == "count") {
	m <- glm(
	  as.formula(paste(trait, "~", "group")),
	  observations,
	  family="poisson"
	)
  } else {
	m <- lm(
	  as.formula(paste(trait, "~", "group")),
	  observations
	)
  }
  return(m)
}

fit_temp_var <- function(trait, observations, type="*") {
  if (trait_units[[trait]] == "count") {
	m <- glm(
	  as.formula(paste(trait, "~", "temperature ", type , " variety")),
	  observations,
	  family="poisson"
	)
  } else {
	m <- lm(
	  as.formula(paste(trait, "~", "temperature ", type , " variety")),
	  observations
	)
  }
  return(m)
}

fit_temp_var_random <- function(trait, observations) {
  if (trait_units[[trait]] == "count") {
	m <- lme4::glmer(
	  as.formula(paste(trait, "~", "temperature ", " + " , " (1|variety)")),
	  observations,
	  family="poisson"
	)
  } else {
	m <- lme4::lmer(
	  as.formula(paste(trait, "~", "temperature ", " + " , " (1|variety)")),
	  observations
	)
  }
  return(m)
}

fit_random_het_temp <- function(trait, observations, type="*") {
  f <- as.formula(
	  paste(trait, "~", "temperature ", type , " heterozygosity + (1|variety) ")
	)
  if (trait_units[[trait]] == "count") {
	m <- lme4::glmer(f, observations, family="poisson")
  } else {
	m <- lme4::lmer(f, observations)
  }
  return(m)
}

em_to_df <- function(em, trait) {
  if (trait_units[[trait]] == "count") {
	df <- em |>
	  as.data.frame() |>
	  dplyr::mutate(upper.CL = asymp.UCL, lower.CL = asymp.LCL)
  } else {
  	df <- em |>
  		as.data.frame()
  }
  return(df)
}

bracket_data <- function(em, max_value) {
  d <- pairs(em, adjust="tukey") |>
  	as.data.frame() |>
  	tidyr::separate_wider_delim(cols=contrast, delim = ' - ', names=c("group1", "group2")) |>
  	dplyr::mutate(
		y.position=max_value * 1.05,
		label=to_signif(p.value),
  	) |>
	dplyr::select(group1, group2, 3, p.value, y.position, label) |>
	dplyr::filter(p.value <= 0.05)
  if (nrow(d) > 1) {
	if (nrow(d) > 2) {
	  d$y.position <- seq(d$y.position[[1]], d$y.position[[1]] * 1.1, length.out=nrow(d))
	} else {
	  d$y.position <- c(d$y.position[[1]], d$y.position[[1]] * 1.05)
	}
  }
  return(d)
}



get_het_vars <- function(het_class, observations) {
  observations |>
	dplyr::filter(heterozygosity %in% het_class) |>
	dplyr::pull(variety) |>
	unique()
}

plot_trait_boxplot <- function(trait, observations, directory, colours, width=4, height=6) {
  observations <- observations |>
    dplyr::filter(!is.na(.data[[trait]]))

  # Fit model and obtain estimated marginal means
  if ("variety" %in% colnames(observations)) {

    m <- fit_temp_var(
      trait,
      observations,
      type = "*"
    )

    em <- emmeans::emmeans(
      m,
      ~ temperature | variety
    )

  } else {

    m <- fit_temp(
      trait,
      observations
    )

    em <- emmeans::emmeans(
      m,
      ~ temperature
    )
  }


  # Tukey pairwise comparisons
  var_pvals <- pairs(
    em,
    adjust = "tukey"
  ) |>
    as.data.frame() |>
    rbind()

  write.table(
    var_pvals,
    file.path(
      directory,
      paste0(trait, "_pvals_Tukey.tsv")
    ),
    sep = "\t",
    row.names = FALSE
  )


  # Determine upper y limit from data and p-value brackets
  max_value <- max(
    observations[[trait]],
    na.rm = TRUE
  )

  brackets <- bracket_data(
    em,
    max_value
  )

  if (nrow(brackets) >= 1) {
    if ("variety" %in% colnames(observations)) {
      # flatten to same y.pos if we are faceting
      brackets$y.position <- min(brackets$y.position)
    }
    max_value <- max(brackets$y.position)
  }

  # Calculate number of observations for each temperature within each facet
  if ("variety" %in% colnames(observations)) {

    n_df <- observations |>
      dplyr::group_by(
        temperature,
        variety
      ) |>
      dplyr::summarise(
        n = dplyr::n(),
        .groups = "drop"
      )

  } else {

    n_df <- observations |>
      dplyr::group_by(
        temperature
      ) |>
      dplyr::summarise(
        n = dplyr::n(),
        .groups = "drop"
      )
  }


  # Base plot
  p <- ggplot2::ggplot(
    observations,
    ggplot2::aes(
      x = temperature,
      y = .data[[trait]],
      colour = temperature
    )
  ) +

    ggplot2::geom_boxplot(outlier.shape = NA) +

    ggplot2::geom_jitter(width=0.1, alpha=0.6) +

    ggplot2::scale_color_manual(
      values = colours
    ) +

    ggplot2::ylab(
      parse(text = trait_units[[trait]])
    ) +

    ggplot2::ggtitle(
      parse(text = trait_title[[trait]])
    ) +

    ggplot2::xlab("") +

    ggplot2::theme(
      legend.position = "none"
    ) +

    # Create space at the bottom of every facet
    # for the n labels
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(
        mult = c(0.15, 0.05)
      )
    )


  # Add facets if variety is present
  if ("variety" %in% colnames(observations)) {

    p <- p +
      ggplot2::facet_wrap(
        ~ variety
      )
  }


  # Add brackets and n labels
  p <- p +

    ggpubr::stat_pvalue_manual(
      brackets,
      label = "label",
      inherit.aes = FALSE
    ) +

    # Number of replicates
    ggplot2::geom_text(
      data = n_df,
      ggplot2::aes(
        x = temperature,
        y = -Inf,
        label = paste0("n = ", n)
      ),
      vjust = -0.5,
      colour = "black",
      size = 3
    ) +

    # Keep bracket upper limit and allow annotations
    # to extend outside the panel if necessary
    ggplot2::coord_cartesian(
      ylim = c(NA, max_value * 1.05),
      clip = "off"
    ) +

    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        margin = ggplot2::margin(t = 8)
      ),
      plot.margin = ggplot2::margin(
        b = 20
      )
    )


  # Save plot
  ggplot2::ggsave(
    file.path(
      directory,
      paste0(trait, ".png")
    ),
    width = width,
    height = height,
    p
  )


  # Return ANOVA results
  return(
    data.frame(
      trait = trait,
      car::Anova(
        m,
        type = 2
      )
    )
  )
}

plot_temperature_trait <- function(trait, observations, directory, type = "+") {
  observations <- observations |>
    dplyr::filter(!is.na(.data[[trait]]))

  # Fit model
  m <- fit_temp_var(
    trait,
    observations,
    type = type
  )

  # Estimated marginal means
  em <- emmeans::emmeans(
    m,
    ~ temperature
  )

  df <- em_to_df(
    em,
    trait
  )

  # Number of non-NA observations contributing to each temperature
  n_df <- observations |>
    dplyr::group_by(temperature) |>
    dplyr::summarise(
      n = sum(!is.na(.data[[trait]])),
      .groups = "drop"
    )

  # Add n to EMM data frame
  df <- dplyr::left_join(
    df,
    n_df,
    by = "temperature"
  )

  # Pairwise comparison brackets
  brackets <- bracket_data(
    em,
    max(df$upper.CL)
  )

  # Plot
  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = temperature,
      y = emmean,
      ymin = lower.CL,
      ymax = upper.CL,
      colour = temperature
    )
  ) +

    ggplot2::geom_errorbar() +

    ggplot2::ylab(
      parse(text = trait_units[[trait]])
    ) +

    ggplot2::ggtitle(
      parse(text = trait_title[[trait]])
    ) +

    ggplot2::theme(
      legend.position = "none",
      axis.text.x = ggplot2::element_text(
        margin = ggplot2::margin(t = 8)
      )
    ) +

    ggplot2::xlab("") +

    ggplot2::scale_color_manual(
      values = colours_23_28
    ) +

    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0.15, 0.05))
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::geom_text(
      ggplot2::aes(
        y = -Inf,
        label = paste0("n = ", n)
      ),
      vjust = -1.5,
      colour = "black",
      size = 3
    ) +

    # Statistical comparisons
    ggpubr::stat_pvalue_manual(
      brackets,
      label = "label",
      inherit.aes = FALSE
    ) +

    ggplot2::theme(
      plot.margin = ggplot2::margin(b = 25)
    )

  # Save
  ggplot2::ggsave(
    file.path(
      directory,
      paste0(trait, "_temperature.png")
    ),
    width = 2,
    height = 4,
    p
  )

  # Return ANOVA results
  return(
    data.frame(
      trait = trait,
      car::Anova(
        m,
        type = 2
      )
    )
  )
}

plot_temperature_het_trait <- function(trait, observations, directory) {

  m <- fit_random_het_temp(trait, observations, "*")

  em <- emmeans::emmeans(
    m,
    ~ temperature | heterozygosity
  )

  het_pvals <- pairs(em, adjust = "tukey") |>
    as.data.frame() |>
    rbind()

  write.table(
    het_pvals,
    file.path(
      directory,
      paste0(trait, "_pvals_Tukey_heterozygosity.tsv")
    ),
    sep = "\t",
    row.names = FALSE
  )

  df <- em_to_df(em, trait)

  # Number of observations contributing to each
  # temperature × heterozygosity combination
  n_df <- observations |>
    dplyr::group_by(temperature, heterozygosity) |>
    dplyr::summarise(
      n = sum(!is.na(.data[[trait]])),
      .groups = "drop"
    )

  # Add n to the EMM dataframe
  df <- dplyr::left_join(
    df,
    n_df,
    by = c("temperature", "heterozygosity")
  )

  brackets <- bracket_data(
    em,
    max(df$upper.CL)
  )


  if (nrow(brackets) >= 1) {
    if ("variety" %in% colnames(observations)) {
      # flatten to same y.pos if we are faceting
      brackets$y.position <- min(brackets$y.position)
    }
  }


  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = temperature,
      y = emmean,
      ymin = lower.CL,
      ymax = upper.CL,
      colour = temperature
    )
  ) +
    ggplot2::geom_errorbar() +
    ggplot2::facet_wrap(~heterozygosity) +
    ggplot2::ylab(parse(text = trait_units[[trait]])) +
    ggplot2::ggtitle(parse(text = trait_title[[trait]])) +
    ggplot2::theme(
      legend.position = "none",
      axis.text.x = ggplot2::element_text(
        margin = ggplot2::margin(t = 8)
      )
    ) +
    ggplot2::xlab("") +
    ggplot2::scale_color_manual(
      values = colours_23_28
    ) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(
        mult = c(0.15, 0.05)
      )
    ) +
    ggplot2::coord_cartesian(
      clip = "off"
    ) +
    ggplot2::geom_text(
      ggplot2::aes(
        y = -Inf,
        label = paste0("n = ", n)
      ),
      vjust = -1.5,
      colour = "black",
      size = 3
    ) +
    ggpubr::stat_pvalue_manual(
      brackets,
      label = "label",
      inherit.aes = FALSE
    ) +
    ggplot2::theme(
      plot.margin = ggplot2::margin(b = 30)
    )

  ggplot2::ggsave(
    file.path(
      directory,
      paste0(trait, "_temperature_het.png")
    ),
    width = 4,
    height = 4,
    p
  )

  return(
    data.frame(
      trait = trait,
      car::Anova(m, type = 2)
    )
  )
}

plot_temperature_het_trait_emmean <- function(trait, observations, directory) {

  m <- fit_random_het_temp(
    trait,
    observations,
    "*"
  )

  em <- emmeans::emmeans(
    m,
    ~ temperature
  )

  df <- em_to_df(
    em,
    trait
  )

  # Number of observations at each temperature
  n_df <- observations |>
    dplyr::group_by(temperature) |>
    dplyr::summarise(
      n = sum(!is.na(.data[[trait]])),
      .groups = "drop"
    )

  # Add n to the EMM dataframe
  df <- dplyr::left_join(
    df,
    n_df,
    by = "temperature"
  )

  brackets <- bracket_data(
    em,
    max(df$upper.CL)
  )

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = temperature,
      y = emmean,
      ymin = lower.CL,
      ymax = upper.CL,
      colour = temperature
    )
  ) +
    ggplot2::geom_errorbar() +
    ggplot2::ylab(
      parse(text = trait_units[[trait]])
    ) +
    ggplot2::ggtitle(
      parse(text = trait_title[[trait]])
    ) +
    ggplot2::theme(
      legend.position = "none",
      axis.text.x = ggplot2::element_text(
        margin = ggplot2::margin(t = 8)
      )
    ) +
    ggplot2::xlab("") +
    ggplot2::scale_color_manual(
      values = colours_23_28
    ) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(
        mult = c(0.15, 0.05)
      )
    ) +
    ggplot2::coord_cartesian(
      clip = "off"
    ) +
    ggplot2::geom_text(
      ggplot2::aes(
        y = -Inf,
        label = paste0("n = ", n)
      ),
      vjust = -1.5,
      colour = "black",
      size = 3
    ) +
    ggpubr::stat_pvalue_manual(
      brackets,
      label = "label",
      inherit.aes = FALSE
    ) +
    ggplot2::theme(
      plot.margin = ggplot2::margin(b = 30)
    )

  ggplot2::ggsave(
    file.path(
      directory,
      paste0(trait, "_temperature_het_emmean.png")
    ),
    width = 2,
    height = 4,
    p
  )

  return(
    data.frame(
      trait = trait,
      car::Anova(m, type = 2)
    )
  )
}

variety_from_fam_het <- function(family_name, heterozygosity_class, var_details) {
  var_details |>
	dplyr::filter(family == family_name, heterozygosity == heterozygosity_class) |>
	dplyr::pull(variety) |>
	unique() |>
	as.character()
}


assess_trait_for_heterosis <- function(trait, observations, directory) {

  m <- fit_temp_var(trait, observations)

  em <- emmeans::emmeans(
    m,
    ~ temperature * variety
  )

  true_names <- rownames(em@grid)
  varieties <- levels(observations$variety)

  effect_contrasts <- coef(
    pairs(em, by = "variety", reverse = TRUE)
  )

  colnames(effect_contrasts)[
    (ncol(effect_contrasts) - length(varieties) + 1):ncol(effect_contrasts)
  ] <- varieties

  effect_contrasts_list <- lapply(varieties, function(var) {
    l <- setNames(
      effect_contrasts[, var],
      as.character(true_names)
    )
  })

  names(effect_contrasts_list) <- varieties

  em2 <- summary(
    emmeans::contrast(
      em,
      method = effect_contrasts_list
    ),
    infer = TRUE,
    level = alpha
  )

  df <- em_to_df(em2, trait) |>
    dplyr::rename(variety = contrast) |>
    dplyr::left_join(
      dplyr::distinct(
        observations[, c("variety", "family", "heterozygosity")]
      ),
      by = "variety"
    )

  # Number of observations for each family × heterozygosity combination
  n_df <- observations |>
    dplyr::group_by(family, heterozygosity) |>
    dplyr::summarise(
      n = sum(!is.na(.data[[trait]])),
      .groups = "drop"
    )

  contrast_heterosis <- list(
    "Family A: Hybrid - Wild" =
      effect_contrasts[, variety_from_fam_het("A", "Hybrid", observations)] -
      effect_contrasts[, variety_from_fam_het("A", "Wild", observations)],

    "Family A: Hybrid - Pure" =
      effect_contrasts[, variety_from_fam_het("A", "Hybrid", observations)] -
      effect_contrasts[, variety_from_fam_het("A", "Pure", observations)],

    "Family B: Hybrid - Wild" =
      effect_contrasts[, variety_from_fam_het("B", "Hybrid", observations)] -
      effect_contrasts[, variety_from_fam_het("B", "Wild", observations)],

    "Family B: Hybrid - Pure" =
      effect_contrasts[, variety_from_fam_het("B", "Hybrid", observations)] -
      effect_contrasts[, variety_from_fam_het("B", "Pure", observations)],

    "Family C: Hybrid - Wild" =
      effect_contrasts[, variety_from_fam_het("C", "Hybrid", observations)] -
      effect_contrasts[, variety_from_fam_het("C", "Wild", observations)],

    "Family C: Hybrid - Pure" =
      effect_contrasts[, variety_from_fam_het("C", "Hybrid", observations)] -
      effect_contrasts[, variety_from_fam_het("C", "Pure", observations)]
  )

  true_names <- rownames(em@grid)

  contrast_heterosis_named <- lapply(
    contrast_heterosis,
    function(x) {
      names(x) <- as.character(true_names)
      x
    }
  )

  em3 <- summary(
    emmeans::contrast(
      em,
      method = contrast_heterosis_named,
      adjust = "mvt"
    ),
    level = alpha
  )

  max_value <- max(df$upper.CL)

  brackets <- as.data.frame(em3) |>
    tidyr::separate_wider_delim(
      cols = contrast,
      delim = ": ",
      names = c("family", "contrast")
    ) |>
    tidyr::separate_wider_delim(
      cols = contrast,
      delim = " - ",
      names = c("group1", "group2")
    ) |>
    dplyr::mutate(
      family = substr(family, 8, 8),
      y.position = max_value * 1.05,
      label = to_signif(p.value)
    ) |>
    dplyr::select(
      family,
      group1,
      group2,
      3,
      p.value,
      y.position,
      label
    ) |>
    dplyr::filter(
      p.value <= 0.05
    )

  if (nrow(brackets) > 1) {
    if (nrow(brackets) > 2) {
      brackets$y.position <- seq(
        brackets$y.position[[1]],
        brackets$y.position[[1]] * 1.1,
        length.out = nrow(brackets)
      )
    } else {
      brackets$y.position <- c(
        brackets$y.position[[1]],
        brackets$y.position[[1]] * 1.05
      )
    }
  }

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = heterozygosity,
      y = estimate,
      ymin = lower.CL,
      ymax = upper.CL
    )
  ) +
    ggplot2::geom_errorbar() +
    ggplot2::facet_wrap(~family) +
    ggplot2::ylab(
      parse(text = trait_units[[trait]])
    ) +
    ggplot2::ggtitle(
      parse(text = trait_title[[trait]])
    ) +
    ggplot2::theme(
      legend.position = "none",
      axis.text.x = ggplot2::element_text(
        angle = 45,
        vjust = 1,
        hjust = 1,
        margin = ggplot2::margin(t = 8)
      )
    ) +
    ggplot2::xlab("") +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(
        mult = c(0.15, 0.05)
      )
    ) +
    ggplot2::coord_cartesian(
      clip = "off"
    ) +
    ggplot2::geom_text(
      data = n_df,
      ggplot2::aes(
        x = heterozygosity,
        y = -Inf,
        label = paste0("n=", n)
      ),
      vjust = -1.5,
      colour = "black",
      size = 3,
      inherit.aes = FALSE
    ) +
    ggpubr::stat_pvalue_manual(
      brackets,
      label = "label",
      inherit.aes = FALSE
    ) +
    ggplot2::theme(
      plot.margin = ggplot2::margin(b = 30)
    )

  ggplot2::ggsave(
    file.path(
      directory,
      paste0(trait, "_temperature_effects.png")
    ),
    width = 3,
    height = 4,
    p
  )

  brackets
}

assess_trait_for_heterosis_mixed <- function(trait, observations, directory) {
  m <- fit_random_het_temp(trait, observations, "*")
  em <- emmeans::emmeans(m, ~ temperature * heterozygosity)

  true_names <- rownames(em@grid)
  heterozygosities <- levels(observations$heterozygosity)

  effect_contrasts <- coef(pairs(em, by="heterozygosity", reverse=TRUE))
  colnames(effect_contrasts)[(ncol(effect_contrasts)-length(heterozygosities)+1):ncol(effect_contrasts)] <- heterozygosities
  effect_contrasts_list <- lapply(heterozygosities, function(het) {
	l <- setNames(effect_contrasts[,het], as.character(true_names))
  })
  names(effect_contrasts_list) <- heterozygosities
  em2 <- summary(emmeans::contrast(em, method=effect_contrasts_list), infer=T, level=alpha)
  df <- em_to_df(em2, trait) |>
	dplyr::rename(heterozygosity=contrast) |>
	dplyr::mutate(heterozygosity=factor(heterozygosity, levels = heterozygosities))

  contrast_heterosis <- list(
	"Hybrid - Wild" = effect_contrasts[,"Hybrid"] - effect_contrasts[,"Wild"],
	"Hybrid - Pure" = effect_contrasts[,"Hybrid"] - effect_contrasts[,"Pure"]
  )
  true_names <- rownames(em@grid)
  contrast_heterosis_named <- lapply(contrast_heterosis, function(x) {
	names(x) <- as.character(true_names)      # assign true names
	x
  })

  em3 <- summary(emmeans::contrast(em, method=contrast_heterosis_named, adjust="mvt"), level=alpha)
  max_value <- max(df$upper.CL)

  brackets <- as.data.frame(em3) |>
	tidyr::separate_wider_delim(cols=contrast, delim = ' - ', names=c("group1", "group2")) |>
	dplyr::mutate(
	  y.position=max_value * 1.05,
	  label=to_signif(p.value),
	) |>
	dplyr::select(group1, group2, 3, p.value, y.position, label) |>
	dplyr::filter(p.value <= 0.05)
  if (nrow(brackets) > 1) {
	if (nrow(brackets) > 2) {
	  brackets$y.position <- seq(brackets$y.position[[1]], brackets$y.position[[1]] * 1.1, length.out=nrow(brackets))
	} else {
	  brackets$y.position <- c(brackets$y.position[[1]], brackets$y.position[[1]] * 1.05)
	}
  }
  p <- ggplot2::ggplot(
  	df,
  	ggplot2::aes(x=heterozygosity, y=estimate, ymin=lower.CL, ymax=upper.CL)
  ) +
  	ggplot2::geom_errorbar() +
  	ggplot2::ylab(parse(text=trait_units[[trait]])) +
	ggplot2::ggtitle(parse(text=trait_title[[trait]])) +
  	ggplot2::theme(legend.position='none') +
  	ggplot2::xlab("") +
	ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45, vjust=1, hjust=1)) +
	ggpubr::stat_pvalue_manual(brackets, label='label', inherit.aes = F)
  ggplot2::ggsave(file.path(directory, paste0(trait, "_temperature_effects_mixed_model.png")), width=2.2, height=4, p)
  brackets
}