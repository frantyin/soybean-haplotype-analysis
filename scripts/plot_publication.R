#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

parse_args <- function(args) {
  values <- list(dpi = "600", gff3 = "")
  i <- 1
  while (i <= length(args)) {
    key <- args[[i]]
    if (!startsWith(key, "--") || i == length(args)) stop("Invalid argument: ", key)
    values[[substring(key, 3)]] <- args[[i + 1]]
    i <- i + 2
  }
  required <- c("gene-dir", "gene-id", "annotation-id", "gene-start", "gene-end", "strand", "ld-start", "ld-end")
  missing <- required[!required %in% names(values)]
  if (length(missing)) stop("Missing arguments: ", paste(missing, collapse = ", "))
  values
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
gene_dir <- normalizePath(args[["gene-dir"]], mustWork = TRUE)
gene_id <- args[["gene-id"]]
annotation_id <- args[["annotation-id"]]
gene_start <- as.numeric(args[["gene-start"]])
gene_end <- as.numeric(args[["gene-end"]])
strand <- args[["strand"]]
ld_start <- as.numeric(args[["ld-start"]])
ld_end <- as.numeric(args[["ld-end"]])
dpi <- as.numeric(args$dpi)
fig_dir <- file.path(gene_dir, "05_figures")
plot_data_dir <- file.path(gene_dir, "04_plot_data")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_data_dir, recursive = TRUE, showWarnings = FALSE)

read_tsv <- function(path) {
  read.delim(path, check.names = FALSE, quote = "", comment.char = "", stringsAsFactors = FALSE)
}

ld <- read.table(file.path(gene_dir, "02_ld", "ld_calculation.ld"), header = TRUE, check.names = FALSE)
bim <- read.table(file.path(gene_dir, "01_qc", "genotypes.bim"), header = FALSE)
colnames(bim) <- c("chromosome", "variant_id", "cm", "position", "allele1", "allele2")
matrix_data <- read_tsv(file.path(gene_dir, "03_haplotypes", "haplotype_matrix.tsv"))
frequency <- read_tsv(file.path(gene_dir, "03_haplotypes", "haplotype_frequency.tsv"))
display_frequency <- read_tsv(file.path(gene_dir, "03_haplotypes", "haplotype_display_frequency.tsv"))
variants <- read_tsv(file.path(gene_dir, "03_haplotypes", "variants.tsv"))
population_path <- file.path(gene_dir, "03_haplotypes", "population_frequency.tsv")
population <- if (file.exists(population_path)) {
  candidate <- read_tsv(population_path)
  if (nrow(candidate)) candidate else NULL
} else NULL

ld$distance_bp <- abs(ld$BP_B - ld$BP_A)
write.table(ld, file.path(plot_data_dir, "ld_pairs.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(matrix_data, file.path(plot_data_dir, "haplotype_matrix.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(display_frequency, file.path(plot_data_dir, "haplotype_display_frequency.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

gene_features <- data.frame(type = "gene", start = gene_start, end = gene_end)
if (nzchar(args$gff3) && file.exists(args$gff3)) {
  lines <- readLines(args$gff3, warn = FALSE)
  lines <- lines[!startsWith(lines, "#") & nzchar(lines)]
  fields <- strsplit(lines, "\t", fixed = TRUE)
  keep <- vapply(fields, function(x) length(x) >= 9 && grepl(gene_id, x[[9]], fixed = TRUE) || length(x) >= 9 && grepl(annotation_id, x[[9]], fixed = TRUE), logical(1))
  fields <- fields[keep]
  if (length(fields)) {
    parsed <- do.call(rbind, lapply(fields, function(x) data.frame(type = x[[3]], start = as.numeric(x[[4]]), end = as.numeric(x[[5]]))))
    parsed <- parsed[parsed$type %in% c("gene", "exon", "CDS", "five_prime_UTR", "three_prime_UTR"), , drop = FALSE]
    if (nrow(parsed)) gene_features <- parsed
  }
}
write.table(gene_features, file.path(plot_data_dir, "gene_features.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

hap_order <- frequency$haplotype[frequency$display_category != "Other"]
hap_order <- unique(hap_order)
matrix_data$haplotype <- factor(matrix_data$haplotype, levels = hap_order)
allele_colors <- c(A = "#009E73", C = "#0072B2", G = "#E69F00", T = "#D55E00")
hap_colors <- c("#4477AA", "#66CCEE", "#228833", "#CCBB44", "#EE6677", "#AA3377", "#BBBBBB")

panel_label <- function(label) {
  usr <- par("usr")
  text(usr[1], usr[4], label, adj = c(-0.1, 1.1), font = 2, cex = 1.05, xpd = NA)
}

draw_locus <- function(label = "A") {
  n_hap <- max(1, length(hap_order))
  par(mar = c(3.4, 5.5, 1.4, 1.0), family = "sans")
  plot(NA, xlim = c(0, 1), ylim = c(0.3, n_hap + 3.2), axes = FALSE, xlab = "", ylab = "", xaxs = "i")
  panel_label(label)
  locus_min <- min(c(gene_start, variants$position), na.rm = TRUE)
  locus_max <- max(c(gene_end, variants$position), na.rm = TRUE)
  if (!is.finite(locus_min) || !is.finite(locus_max) || locus_min == locus_max) {
    locus_min <- gene_start - 1; locus_max <- gene_end + 1
  }
  map_position <- function(x) 0.10 + 0.80 * (x - locus_min) / (locus_max - locus_min)
  gene_y <- n_hap + 2.5
  segments(0.08, gene_y, 0.92, gene_y, col = "#BDBDBD", lwd = 0.7)
  rect(map_position(gene_start), gene_y - 0.14, map_position(gene_end), gene_y + 0.14, col = "#222222", border = NA)
  feature_rows <- gene_features[gene_features$type %in% c("exon", "CDS", "five_prime_UTR", "three_prime_UTR"), , drop = FALSE]
  if (nrow(feature_rows)) {
    for (i in seq_len(nrow(feature_rows))) {
      height <- if (feature_rows$type[[i]] %in% c("exon", "CDS")) 0.30 else 0.18
      rect(map_position(feature_rows$start[[i]]), gene_y - height, map_position(feature_rows$end[[i]]), gene_y + height, col = "#111111", border = NA)
    }
  }
  arrow_x <- map_position(if (strand == "+") gene_end else gene_start)
  arrows(arrow_x - ifelse(strand == "+", 0.04, -0.04), gene_y,
         arrow_x, gene_y, length = 0.07, lwd = 1.0)
  text(mean(map_position(c(gene_start, gene_end))), gene_y + 0.48, paste0(gene_id, "  (", strand, ")"), cex = 0.8)
  if (nrow(variants)) {
    gene_x <- map_position(variants$position)
    slots <- seq(0.34, 0.76, length.out = nrow(variants))
    segments(gene_x, gene_y - 0.18, slots, n_hap + 0.72, col = "#777777", lwd = 0.55)
    text(slots, 0.42, format(variants$position, scientific = FALSE), srt = 55, adj = 1, cex = 0.52, xpd = NA)
  }
  if (nrow(matrix_data)) {
    positions <- sort(unique(matrix_data$position))
    slots <- seq(0.34, 0.76, length.out = length(positions))
    names(slots) <- as.character(positions)
    cell_width <- min(0.055, if (length(slots) > 1) min(diff(slots)) * 0.40 else 0.055)
    for (h in seq_along(hap_order)) {
      name <- hap_order[[h]]
      y <- n_hap - h + 1
      rows <- matrix_data[as.character(matrix_data$haplotype) == name, , drop = FALSE]
      for (i in seq_len(nrow(rows))) {
        allele <- rows$allele[[i]]
        color <- if (allele %in% names(allele_colors)) allele_colors[[allele]] else "#999999"
        cell_x <- slots[[as.character(rows$position[[i]])]]
        rect(cell_x - cell_width, y - 0.34, cell_x + cell_width, y + 0.34, col = color, border = "white", lwd = 0.4)
        text(cell_x, y, allele, cex = 0.58, col = "white", font = 2)
      }
      freq <- frequency$frequency[match(name, frequency$haplotype)]
      text(0.27, y, sprintf("%s  %.1f%%", name, 100 * freq), adj = 1, cex = 0.68, xpd = NA)
    }
  } else {
    text(0.5, n_hap / 2, "Haplotype matrix unavailable")
  }
  mtext("Physical positions of haplotype variants (bp)", side = 1, line = 2.2, cex = 0.72)
}

draw_ld <- function(label = "B") {
  par(mar = c(3.5, 3.6, 1.4, 1.0), family = "sans")
  positions <- sort(unique(bim$position))
  n <- length(positions)
  plot(NA, xlim = c(0.5, n + 0.5), ylim = c(0.5, n + 0.5), axes = FALSE, xlab = "", ylab = "", asp = 1)
  panel_label(label)
  palette <- colorRampPalette(c("#F7FBFF", "#6BAED6", "#08306B"))(101)
  if (nrow(ld)) {
    for (i in seq_len(nrow(ld))) {
      x <- match(ld$BP_A[[i]], positions)
      y <- match(ld$BP_B[[i]], positions)
      if (is.na(x) || is.na(y)) next
      value <- max(0, min(1, ld$R2[[i]]))
      rect(x - 0.48, y - 0.48, x + 0.48, y + 0.48, col = palette[1 + round(value * 100)], border = "white", lwd = 0.25)
    }
  }
  axis(1, at = seq_len(n), labels = format(positions, scientific = FALSE), las = 2, cex.axis = 0.48)
  axis(2, at = seq_len(n), labels = FALSE, tck = -0.02)
  mtext(expression(r^2), side = 3, line = 0.0, cex = 0.78)
}

draw_ld_distance <- function(label = "") {
  par(mar = c(3.5, 3.8, 1.2, 0.8), family = "sans")
  plot(ld$distance_bp / 1000, ld$R2, pch = 16, cex = 0.6, col = adjustcolor("#4477AA", 0.55),
       xlab = "Physical distance (kb)", ylab = expression(r^2), ylim = c(0, 1), bty = "l")
  if (nrow(ld) >= 3 && length(unique(ld$distance_bp)) >= 2) {
    smooth <- lowess(ld$distance_bp / 1000, ld$R2, f = 2 / 3)
    lines(smooth, col = "#CC3311", lwd = 1.8)
  }
  abline(h = 0.2, lty = 3, col = "#777777")
  if (nzchar(label)) panel_label(label)
}

network_algorithm <- "fallback"
draw_network <- function(label = "C") {
  par(mar = c(1.0, 1.0, 1.4, 1.0), family = "sans")
  fasta <- file.path(gene_dir, "03_haplotypes", "network_haplotypes.fasta")
  plotted <- FALSE
  if (requireNamespace("pegas", quietly = TRUE) && requireNamespace("ape", quietly = TRUE)) {
    dna <- tryCatch(ape::read.dna(fasta, format = "fasta"), error = function(e) NULL)
    if (!is.null(dna) && nrow(dna) >= 2) {
      net <- tryCatch(pegas::mjn(dna), error = function(e) NULL)
      if (!is.null(net)) {
        sizes <- sqrt(frequency$count[match(attr(net, "labels"), frequency$haplotype)])
        sizes[is.na(sizes)] <- 1
        plot(net, size = pmax(1.2, sizes / max(sizes) * 5), bg = c("#4477AA", "#FFFFFF"), labels = TRUE, show.mutation = 1, legend = FALSE)
        network_algorithm <<- "mjn"
        plotted <- TRUE
      } else {
        h <- tryCatch(pegas::haplotype(dna), error = function(e) NULL)
        parsimony <- if (!is.null(h)) tryCatch(pegas::haploNet(h), error = function(e) NULL) else NULL
        if (!is.null(parsimony)) {
          plot(parsimony, size = 3, bg = hap_colors, labels = TRUE, show.mutation = 1, legend = FALSE)
          network_algorithm <<- "haploNet"
          plotted <- TRUE
        }
      }
    }
  }
  if (!plotted) {
    n <- max(1, nrow(frequency))
    theta <- seq(0, 2 * pi, length.out = n + 1)[-1]
    x <- cos(theta); y <- sin(theta)
    plot(NA, xlim = c(-1.4, 1.4), ylim = c(-1.4, 1.4), axes = FALSE, xlab = "", ylab = "", asp = 1)
    if (n > 1) segments(x[-n], y[-n], x[-1], y[-1], lwd = 1.1, col = "#444444")
    size <- sqrt(frequency$count / max(frequency$count)) * 7
    symbols(x, y, circles = size / 12, inches = FALSE, add = TRUE, bg = rep(hap_colors, length.out = n), fg = "#333333")
    text(x, y + size / 70 + 0.1, frequency$haplotype, cex = 0.7)
    network_algorithm <<- "fallback"
  }
  panel_label(label)
  mtext(paste("Network:", network_algorithm), side = 1, line = -0.4, cex = 0.62, col = "#555555")
}

draw_frequency <- function(label = "D") {
  par(mar = c(3.8, 3.8, 1.4, 0.8), family = "sans")
  values <- rev(display_frequency$frequency)
  names(values) <- rev(display_frequency$category)
  limit <- max(values) * 1.38
  barplot(values, horiz = TRUE, las = 1, col = rev(rep(hap_colors, length.out = length(values))),
          border = NA, xlim = c(0, limit), xlab = "Frequency", cex.names = 0.72)
  text(values + limit * 0.025, seq_along(values) - 0.5, sprintf("%.1f%%", 100 * values), adj = 0, cex = 0.62)
  panel_label(label)
}

draw_population <- function(label = "E") {
  par(mar = c(4.5, 4.0, 1.4, 1.0), family = "sans")
  if (is.null(population) || !nrow(population)) {
    plot.new(); text(0.5, 0.5, "Population metadata unavailable")
  } else {
    tab <- xtabs(frequency ~ haplotype + population, population)
    barplot(tab, beside = FALSE, col = rep(hap_colors, length.out = nrow(tab)), las = 2,
            ylab = "Haplotype frequency", legend.text = rownames(tab), args.legend = list(cex = 0.6, bty = "n"))
  }
  panel_label(label)
}

open_device <- function(path, extension, width_mm, height_mm, dpi) {
  width_in <- width_mm / 25.4; height_in <- height_mm / 25.4
  if (extension == "pdf") pdf(path, width = width_in, height = height_in, family = "Helvetica", useDingbats = FALSE, bg = "white")
  else if (extension == "svg") svg(path, width = width_in, height = height_in, family = "sans", bg = "white")
  else if (extension == "png") png(path, width = width_in, height = height_in, units = "in", res = dpi, bg = "white", type = if (capabilities("cairo")) "cairo" else "Xlib")
  else if (extension == "tiff") tiff(path, width = width_in, height = height_in, units = "in", res = dpi, compression = "lzw", bg = "white", type = if (capabilities("cairo")) "cairo" else "Xlib")
}

save_all <- function(stem, width_mm, height_mm, draw) {
  for (extension in c("pdf", "svg", "png", "tiff")) {
    open_device(file.path(fig_dir, paste0(stem, ".", extension)), extension, width_mm, height_mm, dpi)
    draw()
    dev.off()
  }
}

save_all("panel_a_locus_haplotypes", 180, 95, function() draw_locus("A"))
save_all("panel_b_ld_heatmap", 100, 95, function() draw_ld("B"))
save_all("panel_c_haplotype_network", 110, 95, function() draw_network("C"))
save_all("panel_d_haplotype_frequency", 90, 95, function() draw_frequency("D"))
save_all("ld_vs_distance", 100, 75, function() draw_ld_distance())
if (!is.null(population)) save_all("panel_e_population_frequency", 120, 90, function() draw_population("E"))

draw_main <- function() {
  if (is.null(population)) {
    layout(matrix(c(1, 1, 2, 3, 3, 4), nrow = 2, byrow = TRUE), widths = c(1, 1, 0.9), heights = c(1, 1))
    draw_locus("A"); draw_ld("B"); draw_network("C"); draw_frequency("D")
  } else {
    layout(matrix(c(1, 1, 2, 3, 4, 5), nrow = 2, byrow = TRUE), widths = c(1, 1, 1), heights = c(1, 1))
    draw_locus("A"); draw_ld("B"); draw_network("C"); draw_frequency("D"); draw_population("E")
  }
}
save_all("figure_main", 180, 150, draw_main)

status <- list(
  status = if (network_algorithm == "mjn") "verified" else "warning",
  network_algorithm = network_algorithm,
  formats = c("pdf", "svg", "png", "tiff"),
  dpi = dpi,
  population_panel = !is.null(population),
  gene_model = if (nrow(gene_features) > 1) "gff3" else "gene_body"
)
writeLines(jsonlite_or_base <- paste0(
  "{\n",
  '  "status": "', status$status, '",\n',
  '  "network_algorithm": "', status$network_algorithm, '",\n',
  '  "dpi": ', dpi, ',\n',
  '  "population_panel": ', tolower(as.character(status$population_panel)), ',\n',
  '  "gene_model": "', status$gene_model, '"\n',
  "}\n"
), file.path(gene_dir, "plot_status.json"))
