# Purpose: Shared spatial map helpers: display orientation, scale bar, gene expression layers and colour scale
# Inputs:  None (function definitions only)
# Outputs: None

# Mirror x, then rotate anticlockwise about centre; display = list(rotate, mirror) from cell_type_embedding.spatial.display
orient_display <- function(d, display, centre = c(mean(range(d$x)), mean(range(d$y)))) {
  display <- display %||% list()
  x <- d$x - centre[1]; y <- d$y - centre[2]
  if (isTRUE(display$mirror)) x <- -x
  a <- (display$rotate %||% 0) * pi / 180
  d$x <- x * cos(a) - y * sin(a)
  d$y <- x * sin(a) + y * cos(a)
  d
}

# Bar with end caps, bottom right of the square window [-half, half]
scale_bar <- function(half, bar_um) {
  bar_x <- half * 0.92 - c(bar_um, 0)
  bar_y <- -half * 0.92
  cap <- 0.03 * half
  tibble::tibble(x = c(bar_x[1], bar_x[1], bar_x[2]), xend = c(bar_x[2], bar_x[1], bar_x[2]),
                 y = c(bar_y, bar_y - cap, bar_y - cap), yend = c(bar_y, bar_y + cap, bar_y + cap))
}

pow_trans <- function(p) scales::trans_new(paste0("pow-", p), \(x) x^p, \(x) x^(1 / p), domain = c(0, Inf))

# Upper colour limit: upper_q quantile of logexpr in detected units (counts >= min_count)
expression_upper <- function(d, min_count, upper_q) unname(quantile(d$logexpr[d$counts >= min_count], upper_q))

# All units in grey, then detected units in ascending expression, coloured 0..upper (emap: cell_type_embedding.expression.map)
expression_layers <- function(d, emap, min_count, upper, zero_pointsize, pointsize, pixels,
                              title = "Log-normalised\nexpression") {
  pos <- d |> dplyr::filter(counts >= min_count) |> dplyr::arrange(logexpr)
  list(
    geom_scattermore(colour = emap$zero_colour, alpha = emap$zero_alpha,
                     pointsize = zero_pointsize, pixels = rep(pixels, 2)),
    geom_scattermore(data = pos, aes(colour = logexpr), pointsize = pointsize, pixels = rep(pixels, 2)),
    scale_colour_gradientn(colours = unlist(emap$colours), values = unlist(emap$values), limits = c(0, upper),
                           breaks = c(0, upper), labels = c("0", sprintf("%.1f", upper)),
                           oob = scales::squish, transform = pow_trans(emap$power), name = title),
    guides(colour = guide_colourbar(barwidth = unit(2, "mm"), barheight = unit(15, "mm"), ticks.colour = "black"))
  )
}

# Strip backgrounds of a facet_grid grob as rounded rectangles: left strips in left_fills order (top to bottom), top in top_fill
round_strips <- function(g, left_fills, top_fill, r = unit(0.6, "mm")) {
  for (side in c("t", "l")) {
    idx <- grep(paste0("^strip-", side), g$layout$name)
    idx <- idx[map_lgl(idx, \(i) inherits(g$grobs[[i]], "gtable"))]
    idx <- idx[if (side == "t") order(g$layout$l[idx]) else order(g$layout$t[idx])]
    for (k in seq_along(idx)) {
      fill <- if (side == "l") left_fills[[k]] else top_fill
      g$grobs[[idx[k]]]$grobs[[1]]$children[[1]] <- grid::roundrectGrob(r = r, gp = grid::gpar(fill = fill, col = NA))
    }
  }
  g
}
