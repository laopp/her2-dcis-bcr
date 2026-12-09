# Helpers for the per-cell HER2 FISH signal counts.

#' Read every <sample>_probe_rates.csv (columns: cell id, green, red, yellow),
#' drop the yellow column and keep cells with more than 2 green + red signals.
#'
#' REVIEW: the comment in the original said "remove cells with less than 2
#' green+red signals", but `> 2` also removes cells with exactly 2 signals.
#' Kept as published.
read_probe_rates <- function(dir) {
  files <- list.files(dir, pattern = "_probe_rates\\.csv$")
  pr <- lapply(setNames(file.path(dir, files), make.names(gsub("_probe_rates.csv", "", files))),
               read.csv)
  names(pr) <- gsub("X", "", names(pr))
  lapply(pr, function(x) {
    x <- x[, -4]
    x <- x[rowSums(x[, -1]) > 2, ]
    colnames(x)[2:3] <- sub("X.", "", colnames(x)[2:3])
    x
  })
}

#' Number and fraction of cells with 0..10 green signals.
signal_table <- function(green, signals = 0:10) {
  counts <- vapply(signals, function(s) length(which(green == s)), numeric(1))
  data.frame(signal = signals, counts = counts, probability = round(counts / sum(counts), digits = 2))
}

#' Pool the cells of the named reference regions.
#'
#' REVIEW: names come from make.names(), which turns "-" into ".", so reference
#' names written with "-" never match. They are reported, not fixed.
reference_cells <- function(pr, regions) {
  missing <- setdiff(regions, names(pr))
  if (length(missing) > 0) {
    warning(length(missing), " reference regions have no matching file and are skipped: ",
            paste(missing, collapse = ", "))
  }
  out <- do.call(rbind, lapply(pr[names(pr) %in% regions], function(x) x[, 2:3]))
  colnames(out) <- c("green", "red")
  rownames(out) <- NULL
  out
}

#' Marginal probability of a cell having n signals, exactly as published.
#'
#' REVIEW: row n (signal n - 1) goes into marginP[n], which matches how it is
#' used (marginP[n + 1] for signal n), but signal 10 is never filled, and the
#' small value meant "for zeros" overwrites marginP[10] (signal 9). After
#' rounding both are 0, which is why Suppl. Table 1 shows Inf at 9 and 10.
marginal_as_published <- function(prob_list, prior) {
  marginP <- rep(0, 11)
  for (n in 0:10) {
    for (i in seq_along(prob_list)) {
      marginP[n] <- marginP[n] + prob_list[[i]][n, 3] * prior[i]
    }
  }
  marginP[10] <- 0.000000001
  round(marginP / sum(marginP), digits = 8)
}

#' Posterior P(non-amplified | n) and P(amplified | n) for n = 0..10.
posterior_table <- function(nc_table, amp_table, prior, marginP) {
  dens <- merge(nc_table, amp_table, by = "signal", all = TRUE)
  colnames(dens) <- c("signal", "nc_counts", "nc_prob", "amp_counts", "amp_prob")
  dens[is.na(dens)] <- 0
  dens <- dens[match(0:10, dens$signal), ]
  postP <- data.frame(signal = 0:10,
                      nc = round(dens$nc_prob * prior[1] / marginP, digits = 2),
                      amp = round(dens$amp_prob * prior[2] / marginP, digits = 2))
  postP$nc[is.na(postP$nc)] <- 0
  postP
}

#' Offset ("ridgeline") kernel densities of green signals per group.
offset_densities <- function(df, group, offset = 0.4) {
  res <- plyr::dlply(na.omit(df), group, function(x) density(x$green))
  dd <- plyr::ldply(res, function(z) {
    data.frame(Values = z[["x"]], V1_density = z[["y"]], V1_count = z[["y"]] * z[["n"]])
  })
  dd$offest <- -as.numeric(dd[[group]]) * offset
  dd$V1_density_offest <- dd$V1_density + dd$offest
  dd
}

plot_offset_densities <- function(dd, group, xlab, ylab, alpha, title = NULL) {
  ggplot2::ggplot(dd, ggplot2::aes(Values, V1_density_offest, color = .data[[group]])) +
    ggplot2::geom_line() +
    ggplot2::xlab(xlab) + ggplot2::ylab(ylab) + ggplot2::ggtitle(title) +
    ggplot2::geom_ribbon(ggplot2::aes(Values, ymin = offest, ymax = V1_density_offest,
                                      fill = .data[[group]]), alpha = alpha) +
    ggplot2::scale_y_continuous(breaks = NULL) +
    ggplot2::theme(legend.title = ggplot2::element_blank(), text = ggplot2::element_text(size = 15)) +
    ggplot2::xlim(0, 10)
}

#' Region name = last "_"-separated token of a file name, e.g. "DCIS3".
region_name <- function(x) stringr::str_match(x, "([^_]+)(?:_[^_]+){0}$")[, 2]

#' Join the per-region signal distributions of one patient; regions sampled
#' twice (same name) are averaged.
#'
#' REVIEW: duplicates are found with grepl(name, colnames), a substring match
#' ("DCIS1" also matches "DCIS10"-"DCIS19"), and only names that occur exactly
#' twice are merged, at most two of them. Kept as published, with a warning.
region_distributions <- function(regions) {
  prob <- purrr::reduce(lapply(regions, function(y) signal_table(y$green)[, -2]),
                        dplyr::full_join, by = "signal")
  colnames(prob)[2:ncol(prob)] <- region_name(names(regions))
  prob <- prob[, colSums(is.na(prob)) == 0]
  tt <- table(gsub("\\..*", "", colnames(prob)))
  for (d in head(names(tt)[which(as.data.frame(tt)$Freq == 2)], 2)) {
    dup.index <- grepl(d, colnames(prob))
    if (sum(dup.index) != 2) {
      warning(sprintf("Averaging '%s' picks up %d columns: %s", d, sum(dup.index),
                      paste(colnames(prob)[dup.index], collapse = ", ")))
    }
    prob <- cbind(prob[, -which(dup.index)], rowMeans(prob[, which(dup.index)]))
    colnames(prob)[ncol(prob)] <- d
  }
  prob
}
