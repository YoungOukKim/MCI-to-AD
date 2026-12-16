# ==============================================================================
# Figure 5 - murine validation; high-resolution re-assembly for the proof stage
#
# Layout, panel order, labels and annotations are EXACTLY those of the script
# that produced the published figure. The only changes are:
#   * paths are taken as arguments (relative paths, for the public repository)
#   * the section title reads "Inflection", matching the published Fig. 5
#     (an earlier draft of this script said "Checkpoint")
#   * output resolution is chosen so the source panels are not over-enlarged
#   * a TIFF (LZW) is written alongside the PNG
#
# Usage:  Rscript Fig5_assemble.R <panel_dir> <output_dir> [dpi]
# ==============================================================================
suppressPackageStartupMessages({
  library(ggplot2); library(cowplot); library(magick)
})

## Label font: use Arial where it exists (Windows), otherwise Liberation Sans,
## which is metric-compatible with Arial. Without this the labels pick up
## whatever the machine calls "sans" and come out a different size.
FF <- tryCatch({
  fams <- systemfonts::system_fonts()$family
  if ("Arial" %in% fams) "Arial" else if ("Liberation Sans" %in% fams) "Liberation Sans" else ""
}, error = function(e) "")

args        <- commandArgs(trailingOnly = TRUE)
img_path    <- if (length(args) >= 1) args[1] else "data/murine/panels"
output_path <- if (length(args) >= 2) args[2] else "output/Fig5"
DPI         <- if (length(args) >= 3) as.numeric(args[3]) else 400

get_img <- function(f) {
  if (file.exists(file.path(img_path, f))) {
    ggdraw() + draw_image(file.path(img_path, f))
  } else {
    ggdraw() + draw_label(paste(f, "\nMissing"), size = 9, color = "red")
  }
}

## ---- panels (NOR removed, as in the published figure) -----------------------
pA <- get_img("ymt-1.png")        # Y-maze spontaneous alternation
pB <- get_img("pat-1.png")        # passive avoidance retention latency

pC_img <- get_img("LCN2.png")
pD_img <- plot_grid(get_img("TNFa.png"), get_img("IL6.png"),
                    get_img("IL1B.png"), ncol = 3)
pE_img <- plot_grid(get_img("BDNF.png"), get_img("NGFR.png"), ncol = 2)
pF_img <- plot_grid(get_img("Keap1.png"), get_img("APOE.png"),
                    get_img("ABCA.png"), ncol = 3)

## ---- layout (unchanged) -----------------------------------------------------
upper_grid <- plot_grid(pA, pB, ncol = 2, align = "hv")
mid_grid   <- plot_grid(pC_img, pD_img, ncol = 2, rel_widths = c(1, 2.5), scale = 1.0)
low_grid   <- plot_grid(pE_img, pF_img, ncol = 2, rel_widths = c(1, 2.5), scale = 1.0)

final_plot_structure <- plot_grid(upper_grid, NULL, mid_grid, low_grid,
                                  ncol = 1, rel_heights = c(1, 0.1, 1, 1))

## ---- labels (unchanged sizes and positions) ---------------------------------
label_size_heavy  <- 36
title_size_heavy  <- 24
footer_size_heavy <- 18

final_fig5 <- ggdraw(final_plot_structure) +
  draw_label("A", x = 0.019, y = 0.98, fontface = "bold", size = label_size_heavy, fontfamily = FF) +
  draw_label("B", x = 0.509, y = 0.98, fontface = "bold", size = label_size_heavy, fontfamily = FF) +
  draw_label("Downstream Effectors of the PTGDS Inflection",
             x = 0.5, y = 0.63, fontface = "bold", size = title_size_heavy, fontfamily = FF) +
  draw_label("C", x = 0.019, y = 0.6, fontface = "bold", size = label_size_heavy, fontfamily = FF) +
  draw_label("D", x = 0.509, y = 0.6, fontface = "bold", size = label_size_heavy, fontfamily = FF) +
  draw_label("E", x = 0.019, y = 0.27, fontface = "bold", size = label_size_heavy, fontfamily = FF) +
  draw_label("F", x = 0.509, y = 0.27, fontface = "bold", size = label_size_heavy, fontfamily = FF) +
  draw_label("LCN2", x = 0.14, y = 0.37, size = 20, fontface = "bold", fontfamily = FF) +
  draw_label("Inflammatory Cytokines (TNF-\u03b1, IL-6, IL-1\u03b2)",
             x = 0.64, y = 0.37, size = 20, fontface = "bold", fontfamily = FF) +
  draw_label("BDNF & NGFR", x = 0.14, y = 0.06, size = 20, fontface = "bold", fontfamily = FF) +
  draw_label("Keap1 & APOE/ABCA1", x = 0.64, y = 0.06, size = 20, fontface = "bold", fontfamily = FF) +
  draw_label("*p < 0.05, ***p < 0.001 vs. Sham; #p < 0.05, ##p < 0.01, ###p < 0.001 vs. A\u03b2",
             x = 0.5, y = 0.025, size = footer_size_heavy, fontface = "italic", fontfamily = FF)

## ---- save -------------------------------------------------------------------
W <- 18; H <- 16
png_file <- file.path(output_path, "Fig5_final.png")
ggsave(png_file, final_fig5, width = W, height = H, dpi = DPI,
       bg = "white", limitsize = FALSE)

im <- image_convert(image_read(png_file), depth = 8)
image_write(im, png_file, format = "png", density = DPI, depth = 8)
image_write(im, file.path(output_path, "Fig5_final.tiff"),
            format = "tiff", compression = "lzw", density = DPI, depth = 8)

fi <- image_info(im)
cat(sprintf("\n  Fig5_final : %d x %d px  (%g x %g in at %g dpi)\n",
            fi$width, fi$height, W, H, DPI))
cat(sprintf("  effective  : %.0f dpi when printed 180 mm (two-column) wide\n",
            fi$width / (180 / 25.4)))
cat(sprintf("  source panels are 620 px wide -> widest cell enlarges them %.2fx\n\n",
            fi$width * 0.286 / 620))
