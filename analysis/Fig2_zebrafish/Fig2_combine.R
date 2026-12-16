# Fig2_combine.R
#
# Assembles the eight panels written by Fig2A_H_panels.R into Figure 2.
#
# The previous version used cowplot::draw_image, which fits a panel to its cell
# by filling and cropping. After the proof revision enlarged the lettering that
# cropped away the axis labels and caption of panel G. This version composites
# with magick: every panel keeps its aspect ratio and is placed whole inside
# its cell, so nothing can be clipped.
#
# Layout (15 x 26 in @ 300 dpi):
#   Row 1  A              full width       h = 4.0
#   Row 2  B | C          1 : 1            h = 6.0
#   Row 3  D | E          1 : 1.5          h = 6.0
#   Row 4  F | G          1 : 1.2          h = 6.0
#   Row 5  H              full width       h = 4.0
#
# Paper : Kim Y et al. (2026). https://github.com/YoungOukKim/MCI-to-AD
# Usage : Rscript analysis/Fig2_zebrafish/Fig2_combine.R
# Requirements : R >= 4.3.2 | magick
# ==============================================================================

# The default ImageMagick memory limit (1 GiB) is too small for a 4500 x 7800
# composite. These must be set before magick is loaded.
Sys.setenv(MAGICK_MEMORY_LIMIT = "8GiB",
           MAGICK_MAP_LIMIT    = "8GiB",
           MAGICK_DISK_LIMIT   = "16GiB",
           MAGICK_AREA_LIMIT   = "2GP")

suppressPackageStartupMessages({
  library(magick)
})

IMG_DIR <- Sys.getenv("FIG2_OUT", unset = "output/Fig2")
OUT_DIR <- IMG_DIR
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

DPI   <- 300
W_IN  <- 15
H_IN  <- 26
W     <- as.integer(W_IN * DPI)        # 4500
H     <- as.integer(H_IN * DPI)        # 7800

px     <- function(points) as.integer(round(points * DPI / 72))
PAD_LR <- px(35)                       # left/right margin, as in the original pad
PAD_TB <- px(10)                       # top/bottom margin
SCALE  <- 0.97                         # same as the original load_panel(scale = 0.97)
LSIZE  <- px(32)                       # panel label size

# row heights (inches), as in the original
h_in   <- c(4.0, 6.0, 6.0, 6.0, 4.0)
row_h  <- as.integer(round(h_in / sum(h_in) * H))
row_y  <- c(0L, cumsum(row_h)[-length(row_h)])

canvas <- image_blank(W, H, color = "white")

# ------------------------------------------------------------------------------
# place one panel inside cell (x0, y0, w, h), aspect ratio preserved, centred
# ------------------------------------------------------------------------------
place <- function(cv, fname, x0, y0, w, h, trim = FALSE) {
  path <- file.path(IMG_DIR, fname)
  if (!file.exists(path)) stop("Panel not found: ", path)
  img <- image_read(path)
  if (trim) img <- image_trim(img)
  tw  <- as.integer(round(w * SCALE))
  th  <- as.integer(round(h * SCALE))
  img <- image_resize(img, paste0(tw, "x", th))   # fits entirely inside the cell
  i   <- image_info(img)
  ox  <- x0 + as.integer(round((w - i$width) / 2))
  oy  <- y0 + as.integer(round((h - i$height) / 2))
  out <- image_composite(cv, img, offset = sprintf("+%d+%d", ox, oy))
  rm(img, cv); invisible(gc(verbose = FALSE))
  out
}

# cell coordinates for one row, split by the given ratios
cols <- function(ri, ratios) {
  x0 <- PAD_LR
  wtot <- W - 2L * PAD_LR
  ws <- as.integer(round(wtot * ratios / sum(ratios)))
  xs <- c(x0, x0 + cumsum(ws)[-length(ws)])
  list(x = xs, w = ws,
       y = row_y[ri] + PAD_TB,
       h = row_h[ri] - 2L * PAD_TB)
}

message(">>> Placing panels ...")

## Most of the H schematic PNG is blank margin (9000 x 2280, content 6962 x 866).
## Trimming it keeps H in its own row without overlapping F/G and shortens the
## whole figure to roughly the submitted aspect ratio.
c5     <- cols(5, 1)
hinfo  <- image_info(image_trim(image_read(file.path(IMG_DIR, "Fig2H_schematic.png"))))
h_w    <- as.integer(round(c5$w[1] * SCALE))
h_h    <- as.integer(round(h_w * hinfo$height / hinfo$width))
h_top  <- row_y[5] + PAD_TB
canvas <- place(canvas, "Fig2H_schematic.png", c5$x[1], h_top, c5$w[1], h_h, trim = TRUE)
H_KEEP <- h_top + h_h + PAD_TB

c1 <- cols(1, 1)
canvas <- place(canvas, "Fig2A_timeline.png",    c1$x[1], c1$y, c1$w[1], c1$h)

c2 <- cols(2, c(1, 1))
canvas <- place(canvas, "Fig2B_avoidance.png",   c2$x[1], c2$y, c2$w[1], c2$h)
canvas <- place(canvas, "Fig2C_BLBP_quant.png",  c2$x[2], c2$y, c2$w[2], c2$h)

c3 <- cols(3, c(1, 1.5))
canvas <- place(canvas, "Fig2D_Nestin_quant.png", c3$x[1], c3$y, c3$w[1], c3$h)
canvas <- place(canvas, "Fig2E_WIF_images.png",   c3$x[2], c3$y, c3$w[2], c3$h)

c4 <- cols(4, c(1, 1.2))
canvas <- place(canvas, "Fig2F_qPCR.png",  c4$x[1], c4$y, c4$w[1], c4$h)
canvas <- place(canvas, "Fig2G_ELISA.png", c4$x[2], c4$y, c4$w[2], c4$h)

# ------------------------------------------------------------------------------
# panel labels (A-H), top-left of each cell
# ------------------------------------------------------------------------------
message(">>> Adding labels ...")

lab <- function(cv, text, x, y) {
  image_annotate(cv, text, color = "black", size = LSIZE,
                 font = "sans", weight = 700,
                 location = sprintf("+%d+%d", as.integer(x), as.integer(y)))
}

LX <- px(14)                            # label offset from the cell edge
LY <- px(2)

canvas <- lab(canvas, "A", LX,                 row_y[1] + LY)
canvas <- lab(canvas, "B", LX,                 row_y[2] + LY)
canvas <- lab(canvas, "C", c2$x[2] - px(24),   row_y[2] + LY)
canvas <- lab(canvas, "D", LX,                 row_y[3] + LY)
canvas <- lab(canvas, "E", c3$x[2] - px(24),   row_y[3] + LY)
canvas <- lab(canvas, "F", LX,                 row_y[4] + LY)
canvas <- lab(canvas, "G", c4$x[2] - px(24),   row_y[4] + LY)
canvas <- lab(canvas, "H", LX,                 h_top + LY)

# ------------------------------------------------------------------------------
# trim only the empty area below H; no content is cropped
# ------------------------------------------------------------------------------
keep   <- min(H, H_KEEP)
canvas <- image_crop(canvas, geometry = sprintf("%dx%d+0+0", W, keep))

out_png  <- file.path(OUT_DIR, "Fig2_final.png")
out_tiff <- file.path(OUT_DIR, "Fig2_final.tiff")

## depth = 8; without it magick writes 16-bit and the files are ~5x larger.
canvas <- image_convert(canvas, depth = 8)
image_write(canvas, out_png,  format = "png",  density = DPI, depth = 8)
image_write(canvas, out_tiff, format = "tiff", compression = "LZW", density = DPI, depth = 8)

info <- image_info(canvas)
message("\n", strrep("=", 60))
message("  Done! PNG : ", out_png)
message("  Done! TIFF: ", out_tiff)
message("  Size: ", info$width, " x ", info$height, " px @ ", DPI, " dpi")
message(strrep("=", 60))
