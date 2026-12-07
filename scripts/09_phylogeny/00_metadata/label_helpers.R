# label_helpers.R — italicise taxon names in figure text (rule: every species name in italics).
# Needs ggtext. Usage: source("<path>/00_metadata/label_helpers.R")
suppressMessages(library(ggtext))
# Wrap Latin names in <i></i> for ggtext (element_markdown / geom_richtext).
#  "Bombus griseocollis" -> "<i>Bombus griseocollis</i>";  "B. atratus" -> "<i>B. atratus</i>"
#  "S. alvi (novel Apis gr.1)" -> "<i>S. alvi</i> (novel <i>Apis</i> gr.1)";  "Homo sapiens (oral)" -> "<i>Homo sapiens</i> (oral)"
#  "Neisseriaceae (Snodgrassella)" -> "Neisseriaceae (<i>Snodgrassella</i>)";  "Stingless bee", "Freshwater", "C1" unchanged
ital_sp <- function(x) {
  x <- as.character(x); out <- x
  bin <- "^([A-Z][a-z]*\\.?) ([a-z][A-Za-z0-9_]*(?: [a-z]+)?)"        # Genus/abbrev + epithet (+ subspecies)
  has_bin <- grepl(bin, x, perl = TRUE) & !grepl("^Stingless|^Freshwater", x)
  out[has_bin] <- sub(bin, "<i>\\1 \\2</i>", x[has_bin], perl = TRUE)
  out <- gsub("\\b(Apis|Bombus|Snodgrassella|Gilliamella|Euglossa)\\b(?![^<]*</i>)", "<i>\\1</i>", out, perl = TRUE)  # bare genus names
  out
}
# ggtree tip labels as rich text, aligned like geom_tiplab (hjust 0, offset in x units)
tiplab_md <- function(p, label_col, offset = 0, size = 3, colour_col = NULL, ...) {
  d <- p$data[p$data$isTip, ]
  if (is.null(colour_col))
    ggtext::geom_richtext(data = d, aes(x = x + offset, y = y, label = .data[[label_col]]), hjust = 0, size = size,
                          fill = NA, label.colour = NA, label.padding = grid::unit(0, "pt"), inherit.aes = FALSE, ...)
  else
    list(ggtext::geom_richtext(data = d, aes(x = x + offset, y = y, label = .data[[label_col]], colour = .data[[colour_col]]), hjust = 0, size = size,
                               fill = NA, label.colour = NA, label.padding = grid::unit(0, "pt"), inherit.aes = FALSE, show.legend = FALSE, ...),
         scale_colour_identity())
}
# Axis labels: element_markdown() does not render on axes with this ggtext/ggplot2 combination,
# so convert the <i></i> markup to plotmath expressions instead:  "<i>B. huntii</i>" -> italic("B. huntii");
# "<i>Homo sapiens</i> (oral)" -> italic("Homo sapiens") * " (oral)".  Use: scale_x_discrete(labels = axis_sp)
md_to_plotmath <- function(x) {
  sapply(ital_sp(x), function(s) {
    parts <- regmatches(s, gregexpr("<i>[^<]*</i>|[^<]+", s))[[1]]
    paste(ifelse(grepl("^<i>", parts), sprintf('italic("%s")', gsub("</?i>", "", parts)), sprintf('"%s"', parts)), collapse = " * ")
  }, USE.NAMES = FALSE)
}
axis_sp <- function(x) parse(text = md_to_plotmath(x))

# Short host-species codes for talk figures (Nickole 2026-12-07): first four letters, as in the sample codes (rubi_COL_01).
# "Bombus vosnesenskii" / "B. vosnesenskii" / "vosnesenskii" -> "vosn". The host species tree shows the key.
host_code <- function(x) substr(sub("^(Bombus |B\\. )", "", x), 1, 4)
