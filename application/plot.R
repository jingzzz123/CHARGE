# Row order determines the SNP selection order.
gene_layout <- rbind(
  PPARG   = c(140,  44), CEBPD  = c(238, 174), FASN   = c( 50, 199),
  ACACA   = c(115, 168), FADS1  = c( 87, 119), FABP4  = c(270,  60),
  LEPR    = c(312, 215), TNF    = c(170, 149), IRS2   = c(316, 125),
  APOB    = c(153, 225), ACOX2  = c( 46,  63), ELOVL6 = c( 82, 255),
  CH25H   = c(205,  95), PLA2G7 = c(169, 301), PLA2G10 = c(258, 284)
)
gene_layout[, 2] <- 360 - gene_layout[, 2]

draw_dag <- function(edges, xy) {
  radius <- 10.465
  edge_color <- "#F18F60"
  gap <- function(label, direction, tip) {
    r <- radius + if (tip) 1.25 else 0.85
    w <- strwidth(label) / 2 + if (tip) 2.5 else 2.05
    h <- if (tip) 8.4 else 6.6
    max(r, min(w / abs(direction[1]), h / abs(direction[2])))
  }
  for (i in seq_len(nrow(edges))) {
    from <- edges$from[i]
    to <- edges$to[i]
    u <- xy[from, ]
    v <- xy[to, ]
    d <- (v - u) / sqrt(sum((v - u)^2))
    normal <- c(-d[2], d[1])
    start <- u + gap(from, d, FALSE) * d
    end <- v - gap(to, d, TRUE) * d
    shaft <- end - 1.4 * d
    segments(start[1], start[2], shaft[1], shaft[2], col = edge_color, lwd = 1.7)
    head <- rbind(end, end - 4.17*d + 1.06*normal, end - 9.07*d + 3.16*normal,
                  end - 8.12*d, end - 9.07*d - 3.16*normal, end - 4.17*d - 1.06*normal)
    polygon(head[, 1], head[, 2], border = NA, col = edge_color)
  }
  symbols(xy[, 1], xy[, 2], circles = rep(radius, nrow(xy)), inches = FALSE,
          bg = "#E0DFC6", fg = NA, add = TRUE)
  text(xy[, 1], xy[, 2], labels = rownames(xy), col = "#121311", family = "Helvetica")
}

plot_network <- function(edges, path) {
  pdf(path, width = 5, height = 5, pointsize = 11, family = "Helvetica",
      title = "", useDingbats = FALSE)
  on.exit(dev.off())
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", lend = "round", ljoin = "round", xpd = NA)
  plot.new()
  plot.window(xlim = c(0, 360), ylim = c(0, 360), asp = 1)
  draw_dag(edges, gene_layout)
}
