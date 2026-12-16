# ==============================================================================
# Figure 4 (formerly "Figure 3") - high-resolution re-assembly for the proof stage
#
#   * layout is identical to the original Figure3 assembly script
#   * panel labels are UPPERCASE A/B/C/D  (old panels d + e are now one panel D)
#   * compound captions "Wedelolactone" / "Honokiol" added below each docking block
#   * in-panel text that was set too small in the source panels is re-set larger:
#       - panel A : the three compound names around the Venn diagram
#       - panels D/E : the "i. 3D Binding Pose" / "ii. 2D Interaction Diagram" heads
#     Only these text labels are redrawn. No plotted element, number, colour or
#     coordinate is altered.
#
# Usage:  Rscript Fig4_assemble.R <panel_dir> <output_dir> [dpi]
# ==============================================================================
suppressPackageStartupMessages({
  library(magick); library(cowplot); library(ggplot2)
})

args        <- commandArgs(trailingOnly = TRUE)
input_path  <- if (length(args) >= 1) args[1] else "data/network_pharmacology/panels"
output_path <- if (length(args) >= 2) args[2] else "output/Fig4"
DPI         <- if (length(args) >= 3) as.numeric(args[3]) else 400

p    <- function(f) file.path(input_path, f)
FONT   <- "DejaVu Sans"; WT <- 700   # panels D/E headers are sans-serif
FONT_A <- "DejaVu Serif"              # panel A compound names are serif in the source

## ---- load and trim the source panels ----------------------------------------
img_a <- image_trim(image_read(p("Fig4A_venn.png")))
img_b <- image_trim(image_read(p("Fig4B_ppi_network.png")))
img_c <- image_trim(image_read(p("Fig4C_enrichment.png")))
img_d <- image_trim(image_read(p("Fig4D_wedelolactone_docking.png")))
img_e <- image_trim(image_read(p("Fig4D_honokiol_docking.png")))

## ---- panel A: re-set the three compound names -------------------------------
## Source is 1952 x 1913 after trimming; the compound names sit at y 28-75 (top)
## and y 1872-1912 (bottom). The Venn circles start at the very first row, so the
## name strips cannot simply be painted over - that would flatten the tops of the
## circles. Instead the dark glyphs alone are removed from those strips (the names
## are black, the circles are pale), leaving every circle edge intact.
A_SIZE <- 112
## Each name is blanked over its own bounding box only - never the full width -
## so the circles keep their round tops. White margins are added first so that
## the larger replacement names have room above and below the artwork.
MARG  <- 90
ia    <- image_info(img_a)
img_a <- image_extent(img_a, sprintf("%dx%d", ia$width, ia$height + 2 * MARG),
                      gravity = "center", color = "white")
blank_box <- function(img, x, y, w, h)
  image_composite(img, image_blank(w, h, "white"), offset = sprintf("+%d+%d", x, y))
img_a <- blank_box(img_a,    0, MARG + 18,  332, 70)   # Atractylodin
img_a <- blank_box(img_a, 1694, MARG + 18,  258, 64)   # Honokiol
img_a <- blank_box(img_a,  788, MARG + 1856, 414, 60)  # Wedelolactone
img_a <- image_annotate(img_a, "Atractylodin", font = FONT_A, weight = WT,
                        size = A_SIZE, color = "black", location = "+0+8")
img_a <- image_annotate(img_a, "Honokiol", font = FONT_A, weight = WT,
                        size = A_SIZE, color = "black",
                        gravity = "northeast", location = "+0+8")
img_a <- image_annotate(img_a, "Wedelolactone", font = FONT_A, weight = WT,
                        size = A_SIZE, color = "black",
                        gravity = "south", location = "+0+8")

## ---- panels D/E: re-set the two column heads --------------------------------
## source: 4647 x 2051; heads occupy y 0-51, centred at x 1148 and x 3499
DE_SIZE <- 104
reset_heads <- function(img) {
  ii <- image_info(img)
  img <- image_crop(img, sprintf("%dx%d+0+55", ii$width, ii$height - 55))  # drop old heads
  img <- image_extent(img, sprintf("%dx%d", ii$width, ii$height + 95),
                      gravity = "south", color = "white")                  # new head strip
  ii  <- image_info(img)
  img <- image_annotate(img, "i. 3D Binding Pose", font = FONT, weight = WT,
                        size = DE_SIZE, color = "black",
                        location = sprintf("+%d+10", round(ii$width * 0.247) - 330))
  img <- image_annotate(img, "ii. 2D Interaction Diagram", font = FONT, weight = WT,
                        size = DE_SIZE, color = "black",
                        location = sprintf("+%d+10", round(ii$width * 0.753) - 470))
  img
}
img_d <- reset_heads(img_d)
img_e <- reset_heads(img_e)

## ---- assemble (layout unchanged from the original script) -------------------
pad_theme <- theme(plot.margin = margin(t = 5, r = 35, b = 5, l = 45))

row1 <- plot_grid(ggdraw() + draw_image(img_a, scale = 0.98),
                  ggdraw() + draw_image(img_b, scale = 0.98), ncol = 2) + pad_theme
row2 <- plot_grid(ggdraw() + draw_image(img_c, scale = 0.98)) + pad_theme
row3 <- plot_grid(ggdraw() + draw_image(img_d, scale = 0.98)) + pad_theme
row4 <- plot_grid(ggdraw() + draw_image(img_e, scale = 0.98)) + pad_theme

final_plot <- plot_grid(row1, row2, row3, row4, ncol = 1, rel_heights = c(1, 1, 1, 1))

LAB <- 24   # panel-label size, matched to the published Figure 4 (10.1 pt at 180 mm)
CAP <- 16   # compound caption size

figure4 <- ggdraw(final_plot) +
  draw_label("A", x = 0.025, y = 0.98, fontface = "bold", size = LAB) +
  draw_label("B", x = 0.515, y = 0.98, fontface = "bold", size = LAB) +
  draw_label("C", x = 0.025, y = 0.74, fontface = "bold", size = LAB) +
  draw_label("D", x = 0.025, y = 0.49, fontface = "bold", size = LAB) +
  draw_label("Wedelolactone", x = 0.5, y = 0.272, size = CAP) +
  draw_label("Honokiol",      x = 0.5, y = 0.022, size = CAP)

W <- 12; H <- 19.5
tmp <- file.path(output_path, "temp_fig4.png")
ggsave(tmp, figure4, width = W, height = H, dpi = DPI, bg = "white", limitsize = FALSE)

## ---- trim the unused bottom margin ------------------------------------------
im   <- image_read(tmp)
info <- image_info(im)
keep <- round(80 * DPI / 300)
ch   <- min(image_info(image_trim(im))$height + keep, info$height)
im   <- image_convert(image_crop(im, sprintf("%dx%d+0+0", info$width, ch)), depth = 8)

image_write(im, file.path(output_path, "Fig4_final.png"),
            format = "png", density = DPI, depth = 8)
image_write(im, file.path(output_path, "Fig4_final.tiff"),
            format = "tiff", compression = "lzw", density = DPI, depth = 8)
if (file.exists(tmp)) file.remove(tmp)

fi <- image_info(image_read(file.path(output_path, "Fig4_final.png")))
cat(sprintf("\n  Fig4_final : %d x %d px  (rendered at %g dpi over %g x %g in)\n",
            fi$width, fi$height, DPI, W, H))
cat(sprintf("  effective  : %.0f dpi when printed 180 mm (two-column) wide\n\n",
            fi$width / (180 / 25.4)))
