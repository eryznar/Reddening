# PURPOSE: Reddening project — main analysis script
# Author: Mike Litzow
#
# Sections:
#   1. Reference map — North Pacific study areas

library(ggplot2)
library(dplyr)
library(maps)
library(ncdf4)
library(tidyr)
library(patchwork)

# ============================================================
# SHARED: MANUSCRIPT FIGURE STYLE (GRL) + MAP PROJECTION HELPERS
# ============================================================
# Style targets Geophysical Research Letters:
#   - Column widths: 95 mm (single) / 190 mm (full). Use grl.width.*.
#   - Sans-serif (Helvetica/Arial), 8 pt base, 6 pt hard minimum.
#   - No plot titles — GRL figures carry captions, not in-figure titles.
#   - Hairline strokes (<= 0.4 pt) and no heavy panel gridlines.
# Projection helpers implement a spherical north polar stereographic
# transform directly (no sf/mapproj dependency) so that map panels can be
# drawn in a projection appropriate for high-latitude North Pacific fields.

grl.width.single <- 95  / 25.4   # inches
grl.width.full   <- 190 / 25.4   # inches

theme_grl <- function(base_size = 8, base_family = "sans") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      text             = element_text(colour = "black"),
      axis.text        = element_text(size = base_size - 1, colour = "black"),
      axis.ticks       = element_line(linewidth = 0.25, colour = "black"),
      legend.title     = element_text(size = base_size),
      legend.text      = element_text(size = base_size - 1),
      legend.key.width = unit(3.5, "mm"),
      legend.background = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey92", linewidth = 0.2),
      panel.border     = element_rect(colour = "black", linewidth = 0.4, fill = NA),
      plot.title       = element_text(size = base_size + 1, hjust = 0),
      plot.subtitle    = element_text(size = base_size - 1, hjust = 0),
      plot.margin      = margin(2, 2, 2, 2, "mm"),
      strip.background = element_rect(fill = "grey95", colour = "black", linewidth = 0.3),
      strip.text       = element_text(size = base_size))
}

# Map variant: graticule and labels are drawn as data, so panel axes,
# gridlines and border are all switched off.
theme_grl_map <- function(base_size = 8, base_family = "sans") {
  theme_grl(base_size, base_family) +
    theme(axis.text         = element_blank(),
          axis.ticks        = element_blank(),
          axis.title        = element_blank(),
          panel.grid.major  = element_blank(),
          panel.grid.minor  = element_blank(),
          panel.border      = element_blank())
}

# --- North polar stereographic (spherical) --------------------------------
# lon/lat in degrees (lon in 0-360 space); lon0 = central meridian, drawn
# pointing straight down from the pole. Returns x/y in Earth radii, pole at
# the origin. East of lon0 falls to the right, matching a view from above
# the North Pole.
ps_project <- function(lon, lat, lon0 = 205) {
  lam <- (lon - lon0) * pi / 180
  r   <- 2 * tan(pi / 4 - (lat * pi / 180) / 2)
  data.frame(x = r * sin(lam), y = -r * cos(lam))
}

# Insert intermediate vertices so that straight lon/lat edges render as the
# curves they actually are once projected.
densify_lonlat <- function(lon, lat, max.step = 0.5) {
  n <- length(lon)
  if (n < 2) return(list(lon = lon, lat = lat))
  k    <- pmax(1, ceiling(pmax(abs(diff(lon)), abs(diff(lat))) / max.step))
  idx  <- rep(seq_len(n - 1), k)
  frac <- unlist(lapply(k, function(m) seq(0, 1, length.out = m + 1)[-(m + 1)]))
  list(lon = c(lon[idx] + frac * (lon[idx + 1] - lon[idx]), lon[n]),
       lat = c(lat[idx] + frac * (lat[idx + 1] - lat[idx]), lat[n]))
}

# Sutherland-Hodgman clip of a polygon against a lon/lat rectangle. Keeps
# coastlines from spilling outside the mapped domain once projected.
clip_lonlat <- function(lon, lat, lon.rng, lat.rng) {
  clip1 <- function(px, py, keep, cut) {
    n <- length(px)
    if (n < 3) return(list(x = numeric(0), y = numeric(0)))
    j  <- c(n, seq_len(n - 1))
    ci <- keep(px, py); cj <- ci[j]
    it <- cut(px[j], py[j], px, py)
    xs <- rbind(it$x, px); ys <- rbind(it$y, py)
    sel <- rbind(ci != cj, ci)
    list(x = xs[sel], y = ys[sel])
  }
  cut_x <- function(xc) function(x1, y1, x2, y2) {
    t <- (xc - x1) / (x2 - x1); list(x = rep(xc, length(t)), y = y1 + t * (y2 - y1))
  }
  cut_y <- function(yc) function(x1, y1, x2, y2) {
    t <- (yc - y1) / (y2 - y1); list(x = x1 + t * (x2 - x1), y = rep(yc, length(t)))
  }
  p <- list(x = lon, y = lat)
  for (e in list(
    list(k = function(x, y) x >= lon.rng[1], c = cut_x(lon.rng[1])),
    list(k = function(x, y) x <= lon.rng[2], c = cut_x(lon.rng[2])),
    list(k = function(x, y) y >= lat.rng[1], c = cut_y(lat.rng[1])),
    list(k = function(x, y) y <= lat.rng[2], c = cut_y(lat.rng[2])))) {
    p <- clip1(p$x, p$y, e$k, e$c)
    if (!length(p$x)) break
  }
  p
}

# Coastline polygons clipped to a lon/lat window, densified and projected.
# The ring is closed (first vertex repeated) BEFORE densifying: geom_polygon
# closes a ring with a straight segment in projected space, and along the
# northern clip edge that chord bows outside the curved boundary, spilling
# land past the map outline. Densifying the closing edge removes it.
ps_coast <- function(map.df, lon.rng, lat.rng, lon0 = 205) {
  parts <- lapply(split(map.df, map.df$group), function(g) {
    cp <- clip_lonlat(g$long, g$lat, lon.rng, lat.rng)
    if (length(cp$x) < 3) return(NULL)
    d <- densify_lonlat(c(cp$x, cp$x[1]), c(cp$y, cp$y[1]))
    cbind(ps_project(d$lon, d$lat, lon0), group = g$group[1])
  })
  bind_rows(parts[!vapply(parts, is.null, logical(1))])
}

# Densify a lon/lat path, then project it.
ps_path <- function(lon, lat, lon0 = 205, n = 200) {
  i  <- seq_along(lon)
  ii <- seq(1, length(lon), length.out = n)
  ps_project(approx(i, lon, ii)$y, approx(i, lat, ii)$y, lon0)
}

# Expand cell centres into projected quadrilaterals. `half` is half the cell
# size in degrees; `value` is carried through for the fill aesthetic. Cells on
# the domain edge are centred on the boundary, so their corners are clamped to
# lon.rng/lat.rng — without this the field overhangs the map outline by half a
# cell. Quads are axis-aligned in lon/lat, so clamping corners clips exactly.
ps_cells <- function(lon, lat, value, half = 0.25, lon0 = 205,
                     lon.rng = NULL, lat.rng = NULL) {
  n     <- length(lon)
  dlon  <- c(-half,  half, half, -half)
  dlat  <- c(-half, -half, half,  half)
  lonc  <- rep(lon, each = 4) + rep(dlon, n)
  latc  <- rep(lat, each = 4) + rep(dlat, n)
  if (!is.null(lon.rng)) lonc <- pmin(pmax(lonc, lon.rng[1]), lon.rng[2])
  if (!is.null(lat.rng)) latc <- pmin(pmax(latc, lat.rng[1]), lat.rng[2])
  xy <- ps_project(lonc, latc, lon0)
  data.frame(x = xy$x, y = xy$y,
             id = rep(seq_len(n), each = 4),
             value = rep(value, each = 4))
}

# Text with a white halo, so labels stay legible over a filled field without
# an opaque label box hiding data. Returns a list of layers: `n` offset copies
# in the halo colour, then the text itself. `r` is the halo radius in data
# units (projected Earth radii). A `hjust` column in `data` aligns each label;
# `...` passes further fixed parameters (vjust, lineheight) to geom_text().
geom_text_halo <- function(data, size = 7 / .pt, colour = "black",
                           halo = "white", r = 0.0028, n = 12,
                           fontface = "bold", ...) {
  map <- if ("hjust" %in% names(data))
    aes(x = x, y = y, label = lab, hjust = hjust) else aes(x = x, y = y, label = lab)
  ang <- seq(0, 2 * pi, length.out = n + 1)[-(n + 1)]
  bg  <- lapply(ang, function(a) {
    d <- data; d$x <- d$x + r * cos(a); d$y <- d$y + r * sin(a)
    geom_text(data = d, map, colour = halo, size = size, fontface = fontface, ...)
  })
  c(bg, list(geom_text(data = data, map, colour = colour, size = size,
                       fontface = fontface, ...)))
}

# Clean 0-360 world map used by every projected map panel.
mapWorld.clean <- map_data("world2")

# Complete manuscript map panel: a cellwise regression field drawn on the
# north polar stereographic projection, with the FDR contour, clipped
# coastlines, graticule, EBS/GOA polygons and the AL box. Every regression
# map in the manuscript goes through this so the panels are guaranteed to
# share a projection, domain and layout. `grid` is a regular lon/lat data
# frame carrying `beta` and optionally `qval`. Study polygons and the AL box
# are read from the global environment, as elsewhere in the script.
# `land.fill = NA` leaves land unfilled so an atmospheric field shows
# through it. `fill.scale` replaces the default diverging scale.
# `grat.size` and `line.scale` enlarge the lat/lon labels and every stroke
# for maps drawn bigger than a journal panel (the slides of Section 27).
# `study.areas = FALSE` leaves out the EBS/GOA polygons and their labels.
# `pad` (left, right, bottom, top, in projected units) is the room around the
# domain for lat/lon labels; a domain reaching far north needs more on top.
ps_regression_map <- function(grid, fill.name, col.lim,
                              lon.rng = c(160, 250), lat.rng = c(20, 66),
                              lon0 = 205, cell.half = 0.25, q.level = 0.05,
                              sig.colour = "#1B7837",
                              label.size = 7 / .pt,     # EBS/GOA/AL Index labels
                              grat.size  = 7 / .pt,     # lat/lon labels
                              line.scale = 1,           # multiplies every stroke
                              study.areas = TRUE,
                              pad = c(0.13, 0.03, 0.10, 0.02),
                              land.fill = "grey85",
                              fill.scale = NULL) {
  # Cells are drawn 20% oversize so neighbours overlap: exactly abutting
  # polygons leave hairline anti-aliasing seams in both PNG and PDF output.
  # Colour boundaries move by a tenth of a cell, which is not visible.
  cells <- grid %>% filter(!is.na(beta)) %>%
    { ps_cells(.$lon, .$lat, .$beta, half = cell.half * 1.2, lon0 = lon0,
               lon.rng = lon.rng, lat.rng = lat.rng) }

  # Significance is contoured, in a colour that separates it from the black
  # study polygons and the dashed AL box — stippling at this figure scale is
  # too fine to register. The contour is traced on the lon/lat grid and only
  # then projected, so reprojection cannot alter the statistics shown.
  qpath <- NULL
  if ("qval" %in% names(grid) && any(!is.na(grid$qval))) {
    q.lon <- sort(unique(grid$lon)); q.lat <- sort(unique(grid$lat))
    q.mat <- matrix(NA_real_, nrow = length(q.lon), ncol = length(q.lat))
    q.mat[cbind(match(grid$lon, q.lon), match(grid$lat, q.lat))] <- grid$qval
    q.lines <- contourLines(x = q.lon, y = q.lat, z = q.mat, levels = q.level)
    if (length(q.lines))
      qpath <- bind_rows(lapply(seq_along(q.lines), function(i)
        cbind(ps_project(q.lines[[i]]$x, q.lines[[i]]$y, lon0), seg = i)))
  }

  coast <- ps_coast(mapWorld.clean, lon.rng, lat.rng, lon0)
  areas <- bind_rows(
    cbind(ps_path(c(goa.poly$lon, goa.poly$lon[1]),
                  c(goa.poly$lat, goa.poly$lat[1]), lon0, n = 500), area = "GOA"),
    cbind(ps_path(c(ebs.poly$lon, ebs.poly$lon[1]),
                  c(ebs.poly$lat, ebs.poly$lat[1]), lon0, n = 500), area = "EBS"))
  # Anchored toward each polygon's top-right, at the most top-right position
  # whose whole text extent still clears the mainland coast. Extent is wider
  # in degrees than it looks: meridians converge poleward, so "EBS" spans
  # about +/-4 deg of longitude at 63N. EBS cannot sit at its true top-right
  # corner, which is mainland Alaska. "AL Index" spans ~10 deg at 47N, so its
  # anchor is the leftmost point keeping the whole label inside the AL box.
  area.lab <- bind_rows(
    cbind(ps_project(217.0, 58.5, lon0), lab = "GOA"),
    cbind(ps_project(190.5, 63.5, lon0), lab = "EBS"),
    cbind(ps_project(198.0, 46.8, lon0), lab = "AL Index"))
  if (!study.areas) area.lab <- filter(area.lab, lab == "AL Index")
  al.box <- ps_path(al.box.df$x, al.box.df$y, lon0, n = 400)
  domain <- ps_path(lon.rng[c(1, 2, 2, 1, 1)], lat.rng[c(1, 1, 2, 2, 1)],
                    lon0, n = 800)
  grat   <- ps_graticule(lon.rng, lat.rng, lon.by = 20, lat.by = 10, lon0 = lon0)

  xlim <- range(domain$x) + c(-pad[1], pad[2])   # room for lat labels
  ylim <- range(domain$y) + c(-pad[3], pad[4])   # room for lon labels

  ggplot() +
    geom_polygon(data = cells, aes(x = x, y = y, group = id, fill = value)) +
    { if (!is.null(qpath))
        geom_path(data = qpath, aes(x = x, y = y, group = seg),
                  colour = sig.colour, linewidth = 0.45 * line.scale) } +
    geom_polygon(data = coast, aes(x = x, y = y, group = group),
                 fill = land.fill, colour = "grey30", linewidth = 0.2 * line.scale) +
    geom_path(data = grat$lines, aes(x = x, y = y, group = grat),
              colour = "grey45", linewidth = 0.15 * line.scale, linetype = "dotted") +
    geom_path(data = al.box, aes(x = x, y = y),
              colour = "black", linewidth = 0.25 * line.scale, linetype = "dashed") +
    { if (study.areas)
        geom_path(data = areas, aes(x = x, y = y, group = area),
                  colour = "black", linewidth = 0.4 * line.scale) } +
    geom_path(data = domain, aes(x = x, y = y),
              colour = "black", linewidth = 0.4 * line.scale) +
    geom_text(data = grat$labels, aes(x = x, y = y, label = lab),
              size = grat.size, colour = "black") +
    geom_text_halo(area.lab, size = label.size) +
    { if (is.null(fill.scale))
        scale_fill_gradient2(low = "steelblue4", mid = "white",
                             high = "darkorange4", midpoint = 0,
                             limits = c(-col.lim, col.lim), name = fill.name,
                             oob = scales::squish)
      else fill.scale } +
    coord_equal(xlim = xlim, ylim = ylim, expand = FALSE) +
    guides(fill = guide_colourbar(barwidth  = unit(55, "mm"),
                                  barheight = unit(3, "mm"),
                                  title.position = "left",
                                  title.vjust = 1,
                                  frame.colour = "black",
                                  frame.linewidth = 0.3,
                                  ticks.colour = "black")) +
    theme_grl_map() +
    theme(legend.position  = "bottom",
          legend.direction = "horizontal",
          legend.margin    = margin(1, 0, 0, 0, "mm"),
          legend.box.spacing = unit(1, "mm"))
}

# Graticule as projected paths. Labels are pushed a fixed distance outside
# the domain edge in projected units — a constant offset in degrees would
# crowd the high-latitude labels, where the meridians converge.
ps_graticule <- function(lon.rng, lat.rng, lon.by = 20, lat.by = 10,
                         lon0 = 205, off = 0.055) {
  mers <- seq(ceiling(lon.rng[1] / lon.by) * lon.by, lon.rng[2], by = lon.by)
  pars <- seq(ceiling(lat.rng[1] / lat.by) * lat.by, lat.rng[2], by = lat.by)
  lines <- bind_rows(
    bind_rows(lapply(mers, function(L)
      cbind(ps_path(c(L, L), lat.rng, lon0), grat = paste0("m", L)))),
    bind_rows(lapply(pars, function(P)
      cbind(ps_path(lon.rng, c(P, P), lon0), grat = paste0("p", P)))))

  # Unit vectors at each anchor: radial (outward, away from the pole) and
  # tangential (eastward). Meridian labels step radially outward past the
  # southern arc; parallel labels step west of the domain's western edge.
  lam.m <- (mers - lon0) * pi / 180
  lam.p <- (lon.rng[1] - lon0) * pi / 180
  m.xy  <- ps_project(mers, lat.rng[1], lon0)
  p.xy  <- ps_project(lon.rng[1], pars, lon0)

  labs <- bind_rows(
    data.frame(x = m.xy$x + off * sin(lam.m),
               y = m.xy$y - off * cos(lam.m),
               lab = lon_label(mers), edge = "lon"),
    data.frame(x = p.xy$x - off * cos(lam.p),
               y = p.xy$y - off * sin(lam.p),
               lab = paste0(pars, "°N"), edge = "lat"))
  list(lines = lines, labels = labs)
}

# Normalise longitude to 0-360, whichever convention a file supplies.
to360 <- function(x) ifelse(x < 0, x + 360, x)

# Generic right-aligned rolling window: the base-R equivalent of
# zoo::rollapply(x, width, fill = NA, align = "right", FUN = FUN).
roll_right <- function(x, width, FUN, ...) {
  n <- length(x); out <- rep(NA_real_, n)
  if (n < width) return(out)
  for (i in width:n) out[i] <- FUN(x[(i - width + 1):i], ...)
  out
}

# Leading `nv` singular triplets of a tall matrix, replacing irlba::irlba.
# Every use here has far fewer columns (times) than rows (cells), so the
# Gram matrix t(A) %*% A is small and its eigen-decomposition gives the
# thin SVD directly. Returns d/u/v like irlba, so sign conventions are
# still fixed downstream where the script flips EOFs explicitly.
partial_svd <- function(A, nv) {
  e <- eigen(crossprod(A), symmetric = TRUE)
  k <- seq_len(nv)
  d <- sqrt(pmax(e$values[k], 0))
  v <- e$vectors[, k, drop = FALSE]
  list(d = d, u = A %*% v %*% diag(1 / d, nv, nv), v = v)
}

# coord_map(projection = "rectangular", parameters = lat0) without mapproj:
# that projection is just x = lon * cos(lat0), y = lat, i.e. a fixed aspect.
coord_rect <- function(xlim, ylim, lat0 = 55) {
  coord_fixed(ratio = 1 / cos(lat0 * pi / 180), xlim = xlim, ylim = ylim)
}

# --- Small numeric helpers (base R, so no zoo/sf dependency) --------------
# Vectorised ray-casting point-in-polygon: mask many grid cells at once.
inpoly_vec <- function(x, y, px, py) {
  n <- length(px); inside <- rep(FALSE, length(x)); j <- n
  for (i in seq_len(n)) {
    cond <- ((py[i] > y) != (py[j] > y)) &
            (x < (px[j] - px[i]) * (y - py[i]) / (py[j] - py[i]) + px[i])
    inside <- xor(inside, cond %in% TRUE)
    j <- i
  }
  inside
}

# Linear detrend, NA-safe.
detrend_lin <- function(x) {
  i <- seq_along(x); ok <- !is.na(x); out <- rep(NA_real_, length(x))
  out[ok] <- residuals(lm(x[ok] ~ i[ok]))
  out
}

# --- Vectorized cell-by-cell helpers (Sections 28 and 32) -----------------
# Lag-1 autocorrelation of every row of a cells x years matrix, in
# right-aligned windows: acf()'s estimate (window mean removed, lag
# products over the window's sum of squares), vectorized across rows.
# Constant windows give NaN.
roll_ar1_rows <- function(m, width = 15) {
  nw  <- ncol(m) - width + 1
  out <- matrix(NA_real_, nrow(m), nw)
  for (j in seq_len(nw)) {
    w <- m[, j:(j + width - 1), drop = FALSE]
    w <- w - rowMeans(w)
    out[, j] <- rowSums(w[, -width, drop = FALSE] * w[, -1, drop = FALSE]) /
                rowSums(w^2)
  }
  out
}

# Linear detrend of every row (NA rows stay NA)
detrend_rows <- function(m) {
  X <- cbind(1, seq_len(ncol(m)))
  m - m %*% X %*% solve(crossprod(X)) %*% t(X)
}

# Months x winters averaging matrix: column k averages winter k's months
winter_matrix <- function(dates, months, year.of) {
  mo <- as.integer(format(dates, "%m")); yr <- as.integer(format(dates, "%Y"))
  wy <- ifelse(mo %in% months, year.of(yr, mo), NA)
  yrs <- as.integer(names(which(table(wy) == length(months))))   # complete winters
  A <- sapply(yrs, function(y) (wy %in% y) / length(months))
  colnames(A) <- yrs
  A
}

# Right-aligned rolling lag-1 autocorrelation, matching Section 3's
# rollapply(..., align = "right") without requiring zoo.
roll_ar1_right <- function(x, width = 15) {
  roll_right(x, width,
             function(v) acf(v, lag.max = 1, plot = FALSE,
                             na.action = na.pass)$acf[2])
}

# ============================================================
# SECTION 1: REFERENCE MAP — North Pacific study areas
# ============================================================
# Polygons in 0-360 longitude space:
#   GOA polygon : irregular (from CESM_obs_comparison.R)
#   EBS polygon : irregular (from CESM_obs_comparison.R)

mapWorld <- map_data("world", wrap = c(20, 380))

# --- Build polygon data frames (all in 0-360 lon space) ---

# GOA: vertices follow the irregular polygon used for masking
goa.poly <- data.frame(
  lon  = c(191, 191, 203, 205, 208, 223, 234),
  lat  = c(50,  53,  57.5, 59,  61,  61,  50),
  area = "GOA"
)

# EBS: vertices follow the irregular polygon used for masking
ebs.poly <- data.frame(
  lon  = c(183, 183, 203, 203, 191),
  lat  = c(53,  65,  65,  57.5, 53),
  area = "EBS"
)

all.areas <- bind_rows(goa.poly, ebs.poly) %>%
  mutate(area = factor(area, levels = c("GOA", "EBS")))

# --- Axis label helper: convert 0-360 lon to ±180 notation ---
lon_label <- function(x) {
  ifelse(x > 180, paste0(360 - x, "\u00b0W"),
  ifelse(x == 180, "180\u00b0",
         paste0(x, "\u00b0E")))
}

area.colors    <- c("GOA" = "darkorange4",
                    "EBS" = "steelblue4")

area.linetypes <- c("GOA" = "solid",
                    "EBS" = "solid")

area.linewidths <- c("GOA" = 0.9,
                     "EBS" = 0.9)

area.labels <- c(
  "GOA" = "Gulf of Alaska (GOA)",
  "EBS" = "Eastern Bering Sea (EBS)"
)

region.fills <- c("GOA" = "darkorange", "EBS" = "steelblue")

ref.map <- ggplot() +
  geom_polygon(data = mapWorld,
               aes(x = long, y = lat, group = group),
               fill = "gray85", color = "gray55", linewidth = 0.2) +
  geom_polygon(data = filter(all.areas, area %in% c("GOA", "EBS")),
               aes(x = lon, y = lat, group = area, fill = area),
               color = NA, alpha = 0.25) +
  scale_fill_manual(values = region.fills, guide = "none") +
  geom_polygon(data = all.areas,
               aes(x = lon, y = lat, group = area,
                   color = area, linetype = area, linewidth = area),
               fill = NA) +
  scale_color_manual(name = NULL, values = area.colors, labels = area.labels) +
  scale_linetype_manual(name = NULL, values = area.linetypes, labels = area.labels) +
  scale_linewidth_manual(name = NULL, values = area.linewidths, labels = area.labels) +
  coord_rect(xlim = c(120, 250), ylim = c(20, 66)) +
  scale_x_continuous(
    breaks = seq(120, 250, 30),
    labels = lon_label
  ) +
  scale_y_continuous(
    breaks = seq(20, 60, 10),
    labels = function(y) paste0(y, "\u00b0N")
  ) +
  labs(title = "North Pacific Study Regions", x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(
    legend.position  = "bottom",
    legend.direction = "vertical",
    legend.text      = element_text(size = 9),
    legend.key.width = unit(1.8, "cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  ) +
  guides(color    = guide_legend(override.aes = list(linewidth = 1)),
         linetype = guide_legend(override.aes = list(linewidth = 1)),
         linewidth = "none")

ggsave("./Figures/NP_reference_map.png",
       plot = ref.map, width = 8, height = 6, dpi = 300)
message("Saved: Figures/NP_reference_map.png")

# ============================================================
# SECTION 2: ERA5 SST WINTER ANOMALY TIME SERIES
# ============================================================
# Calculates monthly SST anomalies (1950-1979 climatology) for GOA, EBS,
# and full North Pacific (20-66N, 110-250E). Summarises as annual winter
# (Nov-Mar) means and plots non-detrended time series for 1950-2026.

# --- Load ERA5 SST (use 2026 file if available, otherwise 2025) ---
sst.file <- if (file.exists("./Data/era5_sst_NP_1950_2026.nc")) {
  "./Data/era5_sst_NP_1950_2026.nc"
} else {
  "./Data/era5_sst_NP_1950_2025.nc"
}
message("Loading SST from: ", sst.file)

nc   <- nc_open(sst.file)
sst  <- ncvar_get(nc, "sst")
lons <- ncvar_get(nc, "longitude")
lats <- ncvar_get(nc, "latitude")
time <- ncvar_get(nc, "valid_time")
nc_close(nc)

dates  <- as.Date(as.POSIXct(time, origin = "1970-01-01", tz = "UTC"))
months <- as.integer(format(dates, "%m"))
years  <- as.integer(format(dates, "%Y"))
sst    <- sst - 273.15   # K → °C

# --- Study-area polygons (same vertices as CESM_obs_comparison.R) ---
goa.x <- c(191, 191, 203, 205, 208, 223, 234)
goa.y <- c(50,  53,  57.5, 59,  61,  61,  50)
ebs.x <- c(183, 183, 203, 203, 191)
ebs.y <- c(53,  65,  65,  57.5, 53)

# Grid and polygons are both held in 0-360 space. A previous version
# converted the polygons to -180/180 while the grid kept the file's own
# longitudes -- which the 2026 ERA5 file supplies as 110-250 -- so polygons
# and grid never overlapped and both masks came back empty. to360() now
# normalises the grid, so either file convention works.
grid <- expand.grid(lon = to360(as.vector(lons)), lat = as.vector(lats))

in.goa <- inpoly_vec(grid$lon, grid$lat, goa.x, goa.y)
in.ebs <- inpoly_vec(grid$lon, grid$lat, ebs.x, ebs.y)
in.np  <- !is.na(as.vector(sst[,,1]))   # all non-land ocean cells

weights <- cos(grid$lat * pi / 180)

weighted_region_mean <- function(mask) {
  w <- weights[mask]
  apply(sst, 3, function(slice) {
    vals <- as.vector(slice)[mask]
    if (all(is.na(vals))) return(NA_real_)
    weighted.mean(vals, w, na.rm = TRUE)
  })
}

message("Computing area-weighted SST means...")
goa.sst <- weighted_region_mean(in.goa)
ebs.sst <- weighted_region_mean(in.ebs)
np.sst  <- weighted_region_mean(in.np)

monthly.sst <- data.frame(year = years, month = months,
                           GOA = goa.sst, EBS = ebs.sst, NP = np.sst)

# --- Monthly climatology (1950-1979) ---
clim.sst <- monthly.sst %>%
  filter(year >= 1950, year <= 1979) %>%
  group_by(month) %>%
  summarise(GOA.clim = mean(GOA, na.rm = TRUE),
            EBS.clim = mean(EBS, na.rm = TRUE),
            NP.clim  = mean(NP,  na.rm = TRUE),
            .groups = "drop")

# --- Anomalies (non-detrended, stored for plotting) ---
monthly.anom <- monthly.sst %>%
  left_join(clim.sst, by = "month") %>%
  mutate(GOA.anom = GOA - GOA.clim,
         EBS.anom = EBS - EBS.clim,
         NP.anom  = NP  - NP.clim,
         date     = as.Date(paste(year, month, "15", sep = "-"))) %>%
  select(date, year, month, GOA.anom, EBS.anom, NP.anom)

region.colors <- c("GOA" = "darkorange4", "EBS" = "steelblue4", "NP" = "forestgreen")
region.labels <- c("GOA" = "Gulf of Alaska", "EBS" = "Eastern Bering Sea",
                   "NP"  = "North Pacific")

# --- All-months anomaly time series plot ---
end.mo <- max(monthly.anom$date, na.rm = TRUE)

p.monthly.anom <- monthly.anom %>%
  pivot_longer(cols = c(GOA.anom, EBS.anom, NP.anom),
               names_to = "region", values_to = "anom") %>%
  mutate(region = recode(region,
                         "GOA.anom" = "GOA",
                         "EBS.anom" = "EBS",
                         "NP.anom"  = "NP"),
         region = factor(region, levels = c("GOA", "EBS", "NP"))) %>%
  ggplot(aes(x = date, y = anom, color = region)) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "gray60") +
  geom_line(linewidth = 0.35) +
  scale_color_manual(values = region.colors, labels = region.labels) +
  facet_wrap(~ region, ncol = 1, scales = "free_y",
             labeller = labeller(region = region.labels)) +
  labs(title   = paste0("Monthly SST Anomaly, 1950\u2013", format(end.mo, "%Y")),
       x = "Year", y = "SST Anomaly (\u00b0C)") +
  theme_bw(base_size = 11) +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text       = element_text(face = "bold"))

ggsave("./Figures/ERA5_SST_monthly_anom_ts.png",
       plot = p.monthly.anom, width = 7, height = 8, dpi = 300)
message("Saved: Figures/ERA5_SST_monthly_anom_ts.png")

# --- N. Pacific only version (single panel) ---
p.monthly.anom.np <- monthly.anom %>%
  ggplot(aes(x = date, y = NP.anom)) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "gray60") +
  geom_line(linewidth = 0.4, color = region.colors[["NP"]]) +
  labs(title = paste0("N. Pacific Monthly SST Anomaly, 1950\u2013", format(end.mo, "%Y")),
       x = "Year", y = "SST Anomaly (\u00b0C)") +
  theme_bw(base_size = 11)

ggsave("./Figures/ERA5_SST_monthly_anom_NP_only.png",
       plot = p.monthly.anom.np, width = 8, height = 3.5, dpi = 300)
message("Saved: Figures/ERA5_SST_monthly_anom_NP_only.png")

# --- Annual winter (Nov-Mar) means, year = January year ---
winter.anom <- monthly.anom %>%
  filter(month %in% c(11, 12, 1, 2, 3)) %>%
  mutate(win.year = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
  group_by(win.year) %>%
  summarise(GOA = mean(GOA.anom, na.rm = TRUE),
            EBS = mean(EBS.anom, na.rm = TRUE),
            NP  = mean(NP.anom,  na.rm = TRUE),
            .groups = "drop") %>%
  rename(year = win.year) %>%
  arrange(year)

# --- Plot ---
end.yr <- max(winter.anom$year, na.rm = TRUE)

p.win.anom <- winter.anom %>%
  pivot_longer(-year, names_to = "region", values_to = "anom") %>%
  mutate(region = factor(region, levels = c("GOA", "EBS", "NP"))) %>%
  ggplot(aes(x = year, y = anom, color = region)) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "gray60") +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.4) +
  scale_color_manual(values = region.colors, labels = region.labels) +
  facet_wrap(~ region, ncol = 1, scales = "free_y",
             labeller = labeller(region = region.labels)) +
  scale_x_continuous(breaks = seq(1950, end.yr, 10)) +
  labs(title   = paste0("Winter (Nov\u2013Mar) SST Anomaly, 1950\u2013", end.yr),
       x = "Year", y = "SST Anomaly (\u00b0C)") +
  theme_bw(base_size = 11) +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text       = element_text(face = "bold"))

ggsave("./Figures/ERA5_SST_winter_anom_ts.png",
       plot = p.win.anom, width = 7, height = 8, dpi = 300)
message("Saved: Figures/ERA5_SST_winter_anom_ts.png")

# ============================================================
# SECTION 3: 15-YEAR ROLLING AR(1) AND SD — GOA AND EBS
# ============================================================
# Detrend the winter anomaly series for each region, then compute
# right-aligned 15-year rolling AR(1) and SD. Four-panel plot: AR(1)
# and SD for GOA (top row) and EBS (bottom row).

detrend <- function(x) residuals(lm(x ~ seq_along(x)))

roll_ar1 <- function(x, width = 15) {
  roll_right(x, width, FUN = function(v) acf(v, lag.max = 1, plot = FALSE, na.action = na.pass)$acf[2])
}
roll_sd <- function(x, width = 15) {
  roll_right(x, width, FUN = sd)
}

winter.detr <- winter.anom %>%
  mutate(GOA = detrend(GOA),
         EBS = detrend(EBS),
         NP  = detrend(NP))

winter.roll <- winter.detr %>%
  mutate(GOA.ar1 = roll_ar1(GOA),
         EBS.ar1 = roll_ar1(EBS),
         GOA.sd  = roll_sd(GOA),
         EBS.sd  = roll_sd(EBS))

# Four panels: GOA AR1, EBS AR1, GOA SD, EBS SD
p.goa.ar1 <- ggplot(winter.roll, aes(x = year, y = GOA.ar1)) +
  geom_line(color = "darkorange4") +
  geom_point(color = "darkorange4", size = 1.4) +
  labs(title = "Gulf of Alaska", x = NULL, y = "AR(1)") +
  theme_bw(base_size = 11)

p.ebs.ar1 <- ggplot(winter.roll, aes(x = year, y = EBS.ar1)) +
  geom_line(color = "steelblue4") +
  geom_point(color = "steelblue4", size = 1.4) +
  labs(title = "Eastern Bering Sea", x = NULL, y = "AR(1)") +
  theme_bw(base_size = 11)

p.goa.sd <- ggplot(winter.roll, aes(x = year, y = GOA.sd)) +
  geom_line(color = "darkorange4") +
  geom_point(color = "darkorange4", size = 1.4) +
  labs(x = "Year", y = "SD (\u00b0C)") +
  theme_bw(base_size = 11)

p.ebs.sd <- ggplot(winter.roll, aes(x = year, y = EBS.sd)) +
  geom_line(color = "steelblue4") +
  geom_point(color = "steelblue4", size = 1.4) +
  labs(x = "Year", y = "SD (\u00b0C)") +
  theme_bw(base_size = 11)

p.roll <- (p.goa.ar1 | p.ebs.ar1) / (p.goa.sd | p.ebs.sd) +
  plot_annotation(
    title   = "15-yr Rolling Winter SST AR(1) and SD (right-aligned)",
    theme   = theme(plot.title = element_text(size = 12, hjust = 0.5))
  )

ggsave("./Figures/ERA5_SST_AR1_SD_15yr_rolling.png",
       plot = p.roll, width = 10, height = 6.5, dpi = 300)
message("Saved: Figures/ERA5_SST_AR1_SD_15yr_rolling.png")

# ============================================================
# SECTION 3B: 15-YEAR ROLLING WINTER SST CV (SD / mean)
# ============================================================
# Revisits the Section 3 SD series as a coefficient of variation.
# CV requires a meaningful (non-zero) mean, so it is computed on the
# RAW winter-mean SST (deg C) -- NOT the detrended anomaly used in
# Section 3 (whose mean is ~0 and would make SD/mean undefined).
# Per right-aligned 15-yr window: mean and SD of the raw winter SST,
# CV = SD / mean. Two-panel plot, one ecosystem per panel.
#
# NOTE: SST in deg C is an interval (not ratio) scale, so the absolute
# CV magnitude depends on the deg-C zero point; read each panel as
# relative change through time within a system, not as a cross-system
# absolute ratio. The EBS winter mean can run cold (near 0 deg C), which
# can inflate/destabilise its CV -- inspect before over-interpreting.

# Raw winter (Nov-Mar, year = Jan) mean SST from monthly.sst (deg C)
winter.raw <- monthly.sst %>%
  filter(month %in% c(11, 12, 1, 2, 3)) %>%
  mutate(win.year = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
  group_by(win.year) %>%
  summarise(GOA = mean(GOA, na.rm = TRUE),
            EBS = mean(EBS, na.rm = TRUE),
            .groups = "drop") %>%
  rename(year = win.year) %>%
  arrange(year)

roll_mean <- function(x, width = 15) {
  roll_right(x, width, FUN = mean)
}
# roll_sd() is defined in Section 3 and reused here.

winter.cv <- winter.raw %>%
  mutate(GOA.cv = roll_sd(GOA) / roll_mean(GOA),
         EBS.cv = roll_sd(EBS) / roll_mean(EBS))

p.goa.cv <- ggplot(winter.cv, aes(x = year, y = GOA.cv)) +
  geom_line(color = "darkorange4") +
  geom_point(color = "darkorange4", size = 1.4) +
  labs(title = "Gulf of Alaska", x = "Year", y = "Winter SST CV (SD / mean)") +
  theme_bw(base_size = 11)

p.ebs.cv <- ggplot(winter.cv, aes(x = year, y = EBS.cv)) +
  geom_line(color = "steelblue4") +
  geom_point(color = "steelblue4", size = 1.4) +
  labs(title = "Eastern Bering Sea", x = "Year", y = "Winter SST CV (SD / mean)") +
  theme_bw(base_size = 11)

p.cv <- (p.goa.cv / p.ebs.cv) +
  plot_annotation(
    title = "15-yr Rolling Winter SST CV (right-aligned)",
    theme = theme(plot.title = element_text(size = 12, hjust = 0.5))
  )

ggsave("./Figures/ERA5_SST_CV_15yr_rolling.png",
       plot = p.cv, width = 7, height = 6.5, dpi = 300)
message("Saved: Figures/ERA5_SST_CV_15yr_rolling.png")

# ============================================================
# SECTION 4: SLP EOF1 LOADINGS MAP — MERCATOR PROJECTION
# ============================================================
# Reproduces the EOF1 analysis from ERA5_SLP_download.R and plots
# the spatial loadings on a Mercator projection, with the Aleutian
# Low box (192.5-207.5E, 45-55N; Litzow et al. 2020 PNAS) overlaid.
# Sign is flipped if needed so the AL box region holds positive loadings.


slp.file <- if (file.exists("./Data/era5_slp_NP_1950_2026.nc")) {
  "./Data/era5_slp_NP_1950_2026.nc"
} else {
  "./Data/era5_slp_NP_1950_2025.nc"
}
message("Loading SLP from: ", slp.file)

nc.slp   <- nc_open(slp.file)
slp      <- ncvar_get(nc.slp, "msl")
lons.slp <- ncvar_get(nc.slp, "longitude")
lats.slp <- ncvar_get(nc.slp, "latitude")
time.slp <- ncvar_get(nc.slp, "valid_time")
nc_close(nc.slp)

slp        <- slp / 100   # Pa → hPa
dates.slp  <- as.Date(as.POSIXct(time.slp, origin = "1970-01-01", tz = "UTC"))
months.slp <- as.integer(format(dates.slp, "%m"))
years.slp  <- as.integer(format(dates.slp, "%Y"))
n.time.slp <- dim(slp)[3]

# --- Step 1: monthly anomalies (1950-1979 climatology) ---
slp.anom <- array(NA_real_, dim = dim(slp))
base.slp <- years.slp >= 1950 & years.slp <= 1979

for (m in 1:12) {
  t.base <- which(base.slp & months.slp == m)
  t.all  <- which(months.slp == m)
  clim.m <- apply(slp[, , t.base, drop = FALSE], c(1, 2), mean, na.rm = TRUE)
  for (t in t.all) slp.anom[, , t] <- slp[, , t] - clim.m
}

# --- Step 2: detrend each cell ---
X.slp    <- cbind(1, seq_len(n.time.slp))
IH.slp   <- diag(n.time.slp) - X.slp %*% solve(t(X.slp) %*% X.slp) %*% t(X.slp)
anom.mat.slp  <- matrix(slp.anom,
                        nrow = length(lons.slp) * length(lats.slp),
                        ncol = n.time.slp)
detrend.slp <- anom.mat.slp %*% t(IH.slp)

# --- Step 3: area-weight and truncated SVD for EOF1 only ---
grid.slp <- expand.grid(lon = lons.slp, lat = lats.slp)
w.slp    <- sqrt(cos(grid.slp$lat * pi / 180))
sv.slp   <- partial_svd(sweep(detrend.slp, 1, w.slp, "*"), nv = 1)
eof1.slp <- sv.slp$u[, 1] / w.slp

# Flip sign so AL box (192.5-207.5E, 45-55N; Litzow et al. 2020 PNAS)
# has positive mean loading.
# grid.slp$lon is in 0-360 space (ERA5 returns 120-250E for this domain).
al.box.mask <- grid.slp$lon >= 192.5 & grid.slp$lon <= 207.5 &
               grid.slp$lat >=  45   & grid.slp$lat <=  55
al.box.mean <- mean(eof1.slp[al.box.mask], na.rm = TRUE)
if (!is.na(al.box.mean) && al.box.mean < 0) eof1.slp <- -eof1.slp

# Convert lons to 0-360 for Pacific-centered plot
eof.df.slp <- grid.slp %>%
  mutate(lon  = ifelse(lon < 0, lon + 360, lon),
         EOF1 = eof1.slp)

# AL box in 0-360 space (Litzow et al. 2020 PNAS: 192.5-207.5E, 45-55N)
al.box.df <- data.frame(
  x = c(192.5, 207.5, 207.5, 192.5, 192.5),
  y = c(45,    45,    55,    55,    45)
)

mapWorld.slp <- map_data("world", wrap = c(20, 380))

eof1.map <- ggplot() +
  geom_raster(data = eof.df.slp, aes(x = lon, y = lat, fill = EOF1)) +
  geom_polygon(data = mapWorld.slp,
               aes(x = long, y = lat, group = group),
               fill = NA, color = "gray30", linewidth = 0.2) +
  geom_path(data = al.box.df, aes(x = x, y = y),
            color = "black", linewidth = 0.9) +
  scale_fill_distiller(palette = "RdBu", direction = -1, name = "Loading") +
  coord_rect(xlim = c(120, 250), ylim = c(20, 66)) +
  scale_x_continuous(breaks = seq(120, 250, 30),
                     labels = lon_label) +
  scale_y_continuous(breaks = seq(20, 60, 10),
                     labels = function(y) paste0(y, "\u00b0N")) +
  labs(title = "ERA5 SLP EOF1 Loadings",
       x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray90", linewidth = 0.3))

ggsave("./Figures/ERA5_SLP_EOF1_loadings.png",
       plot = eof1.map, width = 8, height = 6, dpi = 300)
message("Saved: Figures/ERA5_SLP_EOF1_loadings.png")

# ============================================================
# SECTION 5: AL SLP SD vs SST AR(1) — 15-yr dual-axis plot
# ============================================================
# Computes AL winter SLP anomaly inline from the detrended monthly
# anomaly matrix built in Section 4 (al.box.mask = Litzow et al. 2020
# PNAS box, 192.5-207.5E / 45-55N). Calculates 15-yr rolling SD
# (z-scored), joins with SST AR(1) from Section 3, and plots
# dual-axis time series for GOA and EBS.

al.monthly <- data.frame(
  year  = years.slp,
  month = months.slp,
  SLP   = apply(detrend.slp[al.box.mask, ], 2, mean, na.rm = TRUE)
)

al <- al.monthly %>%
  filter(month %in% c(11, 12, 1, 2, 3)) %>%
  mutate(win.year = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
  group_by(win.year) %>%
  summarise(SLP = mean(SLP, na.rm = TRUE), .groups = "drop") %>%
  rename(year = win.year) %>%
  arrange(year) %>%
  mutate(AL.sd = roll_sd(SLP),
         AL.sd = as.numeric(scale(AL.sd)))

al.sst <- winter.roll %>%
  select(year, GOA.ar1, EBS.ar1) %>%
  left_join(al %>% select(year, AL.sd), by = "year") %>%
  filter(!is.na(AL.sd))

al.sd.range   <- range(al.sst$AL.sd,   na.rm = TRUE)
goa.ar1.range <- range(al.sst$GOA.ar1, na.rm = TRUE)
ebs.ar1.range <- range(al.sst$EBS.ar1, na.rm = TRUE)

# --- Modified Chelton method (Pyper & Peterman 1998) ---
# Effective sample size accounts for autocorrelation in both series:
#   1/N* ≈ 1/N + (2/N) * Σ_{j=1}^{N/5} (1 - j/N) * ρ_xx(j) * ρ_yy(j)
# t = r * sqrt(N* - 2) / sqrt(1 - r²), one-sided p from t-distribution.
chelton_test <- function(x, y) {
  n       <- length(x)
  r.obs   <- cor(x, y, use = "complete.obs")
  max.lag <- floor(n / 5)

  acf.x <- acf(x, lag.max = max.lag, plot = FALSE, na.action = na.pass)$acf[-1]
  acf.y <- acf(y, lag.max = max.lag, plot = FALSE, na.action = na.pass)$acf[-1]

  j     <- seq_len(max.lag)
  n.eff <- n / (1 + 2 * sum((1 - j / n) * acf.x * acf.y))
  n.eff <- max(3, min(n, n.eff))   # clamp to [3, n]

  t.obs <- r.obs * sqrt(n.eff - 2) / sqrt(1 - r.obs^2)
  df    <- n.eff - 2
  pval  <- pt(t.obs, df = df, lower.tail = FALSE)   # one-sided

  list(r.obs = r.obs, t.obs = t.obs, n.eff = n.eff, df = df, pval = pval)
}

dat.goa  <- al.sst %>% filter(!is.na(GOA.ar1), !is.na(AL.sd))
dat.ebs  <- al.sst %>% filter(!is.na(EBS.ar1), !is.na(AL.sd))

chel.goa <- chelton_test(dat.goa$GOA.ar1, dat.goa$AL.sd)
chel.ebs <- chelton_test(dat.ebs$EBS.ar1, dat.ebs$AL.sd)

message(sprintf("GOA Chelton: r = %.2f, N* = %.1f, t = %.2f, p = %.4f",
                chel.goa$r.obs, chel.goa$n.eff, chel.goa$t.obs, chel.goa$pval))
message(sprintf("EBS Chelton: r = %.2f, N* = %.1f, t = %.2f, p = %.4f",
                chel.ebs$r.obs, chel.ebs$n.eff, chel.ebs$t.obs, chel.ebs$pval))

make_dual_axis_plot <- function(dat, ar1.col, ar1.color, region.label, ar1.range, chel) {
  k <- diff(ar1.range) / diff(al.sd.range)
  b <- ar1.range[1] - k * al.sd.range[1]

  dat <- dat %>% filter(!is.na(.data[[ar1.col]]), !is.na(AL.sd))

  lbl <- sprintf("r = %.2f, N* = %.1f\nt = %.2f, p = %.3f",
                 chel$r.obs, chel$n.eff, chel$t.obs, chel$pval)

  ggplot(dat, aes(x = year)) +
    geom_line(aes(y = .data[[ar1.col]], color = "SST AR(1)"), linewidth = 0.7) +
    geom_point(aes(y = .data[[ar1.col]], color = "SST AR(1)"), size = 1.5) +
    geom_line(aes(y = k * AL.sd + b, color = "AL SLP SD"),
              linewidth = 0.7, linetype = "dashed") +
    geom_point(aes(y = k * AL.sd + b, color = "AL SLP SD"), size = 1.5, shape = 1) +
    annotate("text", x = Inf, y = -Inf, label = lbl,
             hjust = 1.1, vjust = -0.4, size = 3.5, lineheight = 1.3) +
    scale_y_continuous(
      name     = "SST AR(1)",
      sec.axis = sec_axis(~ (. - b) / k, name = "AL SLP SD (z-scored)")
    ) +
    scale_color_manual(values = c("SST AR(1)" = ar1.color, "AL SLP SD" = "gray30")) +
    labs(title = region.label, x = "Year", color = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position    = "bottom",
          axis.title.y.left  = element_text(color = ar1.color),
          axis.text.y.left   = element_text(color = ar1.color),
          axis.title.y.right = element_text(color = "gray30"),
          axis.text.y.right  = element_text(color = "gray30"))
}

p.goa.dual <- make_dual_axis_plot(al.sst, "GOA.ar1", "darkorange4", "GOA", goa.ar1.range, chel.goa)
p.ebs.dual <- make_dual_axis_plot(al.sst, "EBS.ar1", "steelblue4", "EBS", ebs.ar1.range, chel.ebs)

p.dual <- p.goa.dual / p.ebs.dual +
  plot_annotation(
    title = "15-yr Rolling AL SLP SD vs. SST AR(1) \u2014 Winter (Nov\u2013Mar)",
    theme = theme(plot.title = element_text(hjust = 0.5, size = 12))
  )

ggsave("./Figures/AL_SD_SST_AR1_15yr_dual_axis.png",
       plot = p.dual, width = 7, height = 7, dpi = 300)
message("Saved: Figures/AL_SD_SST_AR1_15yr_dual_axis.png")

make_chelton_panel <- function(t.obs, df, n.eff, pval, region.label) {
  t.range <- seq(-4, max(4, t.obs + 0.5), length.out = 500)
  lbl <- sprintf("p = %.4f\nN* = %.1f", pval, n.eff)
  ggplot(data.frame(t = t.range, d = dt(t.range, df = df)), aes(x = t, y = d)) +
    geom_area(fill = "gray80", color = "gray50", linewidth = 0.3) +
    geom_vline(xintercept = t.obs, linetype = "dashed", linewidth = 0.9) +
    annotate("text", x = Inf, y = Inf, label = lbl,
             hjust = 1.1, vjust = 1.5, size = 3.5, lineheight = 1.3) +
    labs(title = paste(region.label, "— Chelton method"),
         x = sprintf("t  (df = %.1f)", df), y = "Density") +
    theme_bw(base_size = 11)
}

p.goa.chel <- make_chelton_panel(chel.goa$t.obs, chel.goa$df, chel.goa$n.eff, chel.goa$pval, "GOA")
p.ebs.chel <- make_chelton_panel(chel.ebs$t.obs, chel.ebs$df, chel.ebs$n.eff, chel.ebs$pval, "EBS")

p.chelton <- p.goa.chel / p.ebs.chel +
  plot_annotation(
    title = "Chelton significance test: AL SLP SD vs. SST AR(1)",
    theme = theme(plot.title = element_text(hjust = 0.5, size = 12))
  )

ggsave("./Figures/AL_SD_SST_AR1_chelton_dist.png",
       plot = p.chelton, width = 5, height = 7, dpi = 300)
message("Saved: Figures/AL_SD_SST_AR1_chelton_dist.png")

# ============================================================
# SECTION 5B: MLD EOF MODES 1-2 — WINTER (NDJFM)
# ============================================================
# Leading two EOF modes of winter (NDJFM) mixed-layer depth over the
# N. Pacific basin domain used elsewhere (110-250E, 20-66N; the SLP
# EOF1 / MLD-regression domain). Built from the same detrended cellwise
# winter-month MLD anomalies used in the regression sections
# (oras5_mld_NP_detr_anom_winmon.nc, already detrended per cell), here
# averaged to NDJFM winter-year means (year = January year). Cells are
# area-weighted by sqrt(cos(lat)); only the first five modes are
# extracted (truncated SVD, irlba). Outputs:
#   - North et al. (1982) eigenvalue error-bar plot, modes 1-5
#   - 4-panel figure: EOF1/EOF2 loadings + PC1/PC2 time series
# NOTE: domain matches Section 6 (includes the western Pacific). If
# EOF1 is dominated by the high-variance NW Pacific, trim to >=160E.

mld.winmon.file    <- "./Data/oras5_mld_NP_detr_anom_winmon.nc"
mld.eof.domain     <- list(lon = c(110, 250), lat = c(20, 66))
mld.eof.eig.cache  <- "./Output/mld_eof_eigenvalues.csv"
mld.eof.load.cache <- "./Output/mld_eof_loadings.csv"
mld.eof.pc.cache   <- "./Output/mld_eof_PCs.csv"

if (all(file.exists(c(mld.eof.eig.cache, mld.eof.load.cache, mld.eof.pc.cache)))) {
  message("Loading cached MLD EOF results...")
  north.df <- read.csv(mld.eof.eig.cache)
  load.df  <- read.csv(mld.eof.load.cache)
  pc.df    <- read.csv(mld.eof.pc.cache)
} else {
  message("Loading detrended winter-month MLD anomalies for EOF...")
  nc.e   <- nc_open(mld.winmon.file)
  mld.e  <- ncvar_get(nc.e, "somxl030")
  lons.e <- ncvar_get(nc.e, "nav_lon")
  lats.e <- ncvar_get(nc.e, "nav_lat")
  time.e <- ncvar_get(nc.e, "time_counter")
  tun.e  <- ncatt_get(nc.e, "time_counter", "units")$value
  nc_close(nc.e)

  mld.e[mld.e > 1e10] <- NA
  origin.e <- sub(".*since ", "", tun.e)
  dates.e  <- as.Date(as.POSIXct(time.e, origin = origin.e, tz = "UTC"))
  years.e  <- as.integer(format(dates.e, "%Y"))
  months.e <- as.integer(format(dates.e, "%m"))
  winyr.e  <- ifelse(months.e %in% c(11, 12), years.e + 1L, years.e)
  lon.e360 <- ifelse(lons.e < 0, lons.e + 360, lons.e)

  nx.e <- dim(mld.e)[1]; ny.e <- dim(mld.e)[2]; nt.e <- dim(mld.e)[3]
  mat.e <- matrix(mld.e, nrow = nx.e * ny.e, ncol = nt.e)
  rm(mld.e); gc()

  # --- NDJFM winter-year means (year = January year) ---
  uwy   <- sort(unique(winyr.e))
  win.e <- matrix(NA_real_, nrow = nx.e * ny.e, ncol = length(uwy))
  for (k in seq_along(uwy)) {
    ti <- which(winyr.e == uwy[k])
    win.e[, k] <- rowMeans(mat.e[, ti, drop = FALSE], na.rm = TRUE)
  }
  rm(mat.e); gc()

  # Keep only winters with full Nov-Mar coverage so the time axis is balanced
  mo.per.wy <- tapply(months.e, winyr.e, function(m) length(unique(m)))
  full.wy   <- as.integer(names(mo.per.wy)[mo.per.wy >= 5])
  keep.t    <- which(uwy %in% full.wy)
  win.e     <- win.e[, keep.t, drop = FALSE]
  eof.years <- uwy[keep.t]
  n.time.e  <- length(eof.years)

  # --- Restrict to basin domain and fully-observed ocean cells (SVD needs no NA) ---
  coord.lon <- as.vector(lon.e360)
  coord.lat <- as.vector(lats.e)
  in.dom    <- coord.lon >= mld.eof.domain$lon[1] & coord.lon <= mld.eof.domain$lon[2] &
               coord.lat >= mld.eof.domain$lat[1] & coord.lat <= mld.eof.domain$lat[2]
  ocean     <- rowSums(is.na(win.e)) == 0
  use.cell  <- which(in.dom & ocean)
  message(sprintf("MLD EOF: %d ocean cells x %d winters (%d-%d)",
                  length(use.cell), n.time.e, min(eof.years), max(eof.years)))

  # --- Center each cell in time, area-weight, truncated SVD (5 modes) ---
  A    <- win.e[use.cell, , drop = FALSE]
  A    <- A - rowMeans(A)                          # covariance EOF (center in time)
  w.e  <- sqrt(cos(coord.lat[use.cell] * pi / 180))
  Aw   <- sweep(A, 1, w.e, "*")
  sv.e <- partial_svd(Aw, nv = 5)

  # Eigenvalues, % variance, North et al. (1982) sampling error
  lambda  <- sv.e$d^2 / (n.time.e - 1)
  tot.var <- sum(Aw^2) / (n.time.e - 1)            # trace of weighted covariance
  pct.var <- 100 * lambda / tot.var
  N.eff   <- n.time.e                              # # winters (independent realizations)
  pct.err <- pct.var * sqrt(2 / N.eff)             # dlambda ~ lambda * sqrt(2/N)

  north.df <- data.frame(mode = 1:5, pct = pct.var, err = pct.err, N = N.eff)

  # --- De-weighted loadings + PC time series for modes 1-2 (fix arbitrary sign) ---
  flip <- function(load, pc) {
    i <- which.max(abs(load))
    if (load[i] < 0) list(load = -load, pc = -pc) else list(load = load, pc = pc)
  }
  m1 <- flip(sv.e$u[, 1] / w.e, sv.e$d[1] * sv.e$v[, 1])
  m2 <- flip(sv.e$u[, 2] / w.e, sv.e$d[2] * sv.e$v[, 2])

  # Loadings to 0.5-deg grid for raster (ORAS5 grid is irregular)
  load.df <- data.frame(lon = coord.lon[use.cell], lat = coord.lat[use.cell],
                        EOF1 = m1$load, EOF2 = m2$load) %>%
    mutate(lon = round(lon / 0.5) * 0.5, lat = round(lat / 0.5) * 0.5) %>%
    group_by(lon, lat) %>%
    summarise(EOF1 = mean(EOF1, na.rm = TRUE),
              EOF2 = mean(EOF2, na.rm = TRUE), .groups = "drop")

  pc.df <- data.frame(year = eof.years, PC1 = m1$pc, PC2 = m2$pc)

  write.csv(north.df, mld.eof.eig.cache,  row.names = FALSE)
  write.csv(load.df,  mld.eof.load.cache, row.names = FALSE)
  write.csv(pc.df,    mld.eof.pc.cache,   row.names = FALSE)
  message("Saved: Output/mld_eof_{eigenvalues,loadings,PCs}.csv")
}

# Common plotting variables
pct.var   <- north.df$pct
eof.years <- pc.df$year
N.eff     <- north.df$N[1]

# --- North et al. (1982) eigenvalue error-bar plot (modes 1-5) ---
p.north <- ggplot(north.df, aes(x = factor(mode), y = pct)) +
  geom_point(size = 2.4, color = "steelblue4") +
  geom_errorbar(aes(ymin = pct - err, ymax = pct + err),
                width = 0.18, color = "steelblue4") +
  labs(title = "MLD EOF eigenvalue spectrum — North et al. (1982) error bars",
       subtitle = sprintf("Winter (NDJFM) %d–%d, N = %d winters",
                          min(eof.years), max(eof.years), N.eff),
       x = "EOF mode", y = "Variance explained (%)") +
  theme_bw(base_size = 11)

ggsave("./Figures/MLD_EOF_North_errorbars.png",
       plot = p.north, width = 6, height = 4.5, dpi = 300)
message("Saved: Figures/MLD_EOF_North_errorbars.png")

# --- 4-panel: EOF1/EOF2 loadings + PC1/PC2 time series ---
goa.path   <- data.frame(x = c(goa.x, goa.x[1]), y = c(goa.y, goa.y[1]))
ebs.path   <- data.frame(x = c(ebs.x, ebs.x[1]), y = c(ebs.y, ebs.y[1]))
mapWorld.e <- map_data("world2")

loadings_map <- function(col, ttl, pctv) {
  lim <- max(abs(load.df[[col]]), na.rm = TRUE)
  ggplot() +
    geom_raster(data = load.df, aes(x = lon, y = lat, fill = .data[[col]])) +
    geom_polygon(data = mapWorld.e, aes(x = long, y = lat, group = group),
                 fill = "gray85", color = "gray40", linewidth = 0.2) +
    geom_path(data = goa.path, aes(x = x, y = y), color = "black", linewidth = 0.4) +
    geom_path(data = ebs.path, aes(x = x, y = y), color = "black", linewidth = 0.4) +
    scale_fill_gradient2(low = "steelblue4", mid = "white", high = "darkorange4",
                         midpoint = 0, limits = c(-lim, lim), name = "Loading") +
    coord_rect(xlim = mld.eof.domain$lon, ylim = mld.eof.domain$lat) +
    scale_x_continuous(breaks = seq(120, 240, 30), labels = lon_label) +
    scale_y_continuous(breaks = seq(20, 60, 10),
                       labels = function(y) paste0(y, "°N")) +
    labs(title = sprintf("%s (%.1f%% var)", ttl, pctv), x = NULL, y = NULL) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank())
}

pc_ts_plot <- function(col, ttl, color) {
  ggplot(pc.df, aes(x = year, y = .data[[col]])) +
    geom_hline(yintercept = 0, color = "gray60", linewidth = 0.3) +
    geom_line(color = color, linewidth = 0.6) +
    geom_point(color = color, size = 1.2) +
    labs(title = ttl, x = "Year", y = "PC (std. units)") +
    theme_bw(base_size = 10)
}

p.mld.eof <- (loadings_map("EOF1", "MLD EOF1", pct.var[1]) |
              loadings_map("EOF2", "MLD EOF2", pct.var[2])) /
             (pc_ts_plot("PC1", "MLD PC1", "darkorange4") |
              pc_ts_plot("PC2", "MLD PC2", "steelblue4")) +
  plot_annotation(
    title = sprintf("Winter (NDJFM) MLD EOF modes 1–2, %d–%d",
                    min(eof.years), max(eof.years)),
    theme = theme(plot.title = element_text(size = 12, hjust = 0.5))
  )

ggsave("./Figures/MLD_EOF1-2_loadings_PCs.png",
       plot = p.mld.eof, width = 11, height = 7.5, dpi = 300)
message("Saved: Figures/MLD_EOF1-2_loadings_PCs.png")

# ============================================================
# SECTION 6: WINTER MLD REGRESSED ON WINTER AL SLP (full EOF domain)
# ============================================================
# Cellwise regression of detrended winter-mean MLD anomaly (y) on the
# annual Nov-Mar mean AL-box SLP anomaly (x; al$SLP from Section 5,
# single-year winter means, year = January year). Spatial domain matches
# the SLP EOF1 domain (20-66N, 110-250E). Full series through winter 2026.
# GLS with AR(1) residuals (nlme::gls + corAR1), then Benjamini-Hochberg
# FDR (Wilks 2016, BAMS). Contour drawn around cells with q <= 0.05.

library(nlme)

mld.winmon.file <- "./Data/oras5_mld_NP_detr_anom_winmon.nc"
mld.reg.cache   <- "./Output/mld_al_slp_regression.csv"

if (file.exists(mld.reg.cache)) {
  message("Loading cached MLD ~ AL SLP SD regression from: ", mld.reg.cache)
  mld.reg.df <- read.csv(mld.reg.cache)
} else {
  message("Loading detrended winter-month MLD anomalies (full NP domain)...")
  nc.m   <- nc_open(mld.winmon.file)
  mld.w  <- ncvar_get(nc.m, "somxl030")
  lons.m <- ncvar_get(nc.m, "nav_lon")
  lats.m <- ncvar_get(nc.m, "nav_lat")
  time.m <- ncvar_get(nc.m, "time_counter")
  tun.m  <- ncatt_get(nc.m, "time_counter", "units")$value
  nc_close(nc.m)

  mld.w[mld.w > 1e10] <- NA
  origin.m  <- sub(".*since ", "", tun.m)
  dates.m   <- as.Date(as.POSIXct(time.m, origin = origin.m, tz = "UTC"))
  years.m   <- as.integer(format(dates.m, "%Y"))
  months.m  <- as.integer(format(dates.m, "%m"))
  winyrs.m  <- ifelse(months.m %in% c(11, 12), years.m + 1L, years.m)
  lons.m360 <- ifelse(lons.m < 0, lons.m + 360, lons.m)

  nx <- dim(mld.w)[1]; ny <- dim(mld.w)[2]; nt <- dim(mld.w)[3]
  mat <- matrix(mld.w, nrow = nx * ny, ncol = nt)
  rm(mld.w); gc()

  uy <- sort(unique(winyrs.m))
  win.mld <- matrix(NA_real_, nrow = nx * ny, ncol = length(uy))
  for (k in seq_along(uy)) {
    ti <- which(winyrs.m == uy[k])
    win.mld[, k] <- rowMeans(mat[, ti, drop = FALSE], na.rm = TRUE)
  }
  rm(mat); gc()

  # Align years with al$SLP (annual Nov-Mar mean AL-box SLP anomaly, single-year)
  al.df   <- al %>% select(year, SLP) %>% filter(!is.na(SLP))
  yr.use  <- intersect(uy, al.df$year)
  x.vec   <- al.df$SLP[match(yr.use, al.df$year)]
  win.mld <- win.mld[, match(yr.use, uy), drop = FALSE]
  n.yrs   <- length(yr.use)
  message(sprintf("Regression years: %d-%d (%d years)",
                  min(yr.use), max(yr.use), n.yrs))

  good.cells <- which(rowSums(!is.na(win.mld)) >= max(10, 0.5 * n.yrs))
  message(sprintf("Fitting GLS AR(1) at %d cells over %d years (slow)...",
                  length(good.cells), n.yrs))

  beta.vec <- rep(NA_real_, length(good.cells))
  pval.vec <- rep(NA_real_, length(good.cells))
  df.reg   <- data.frame(y = NA_real_, x = x.vec)

  for (k in seq_along(good.cells)) {
    y <- win.mld[good.cells[k], ]
    if (sum(!is.na(y)) < 10) next
    df.reg$y <- y
    fit <- tryCatch(
      gls(y ~ x, data = df.reg,
          correlation = corAR1(form = ~ 1),
          method = "ML", na.action = na.omit),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    s <- summary(fit)$tTable
    if (nrow(s) < 2) next
    beta.vec[k] <- s[2, 1]
    pval.vec[k] <- s[2, 4]
  }

  beta.full <- rep(NA_real_, nx * ny)
  pval.full <- rep(NA_real_, nx * ny)
  beta.full[good.cells] <- beta.vec
  pval.full[good.cells] <- pval.vec

  mld.reg.df <- data.frame(
    lon  = as.vector(lons.m360),
    lat  = as.vector(lats.m),
    beta = beta.full,
    pval = pval.full
  ) %>% filter(!is.na(beta))

  write.csv(mld.reg.df, mld.reg.cache, row.names = FALSE)
  message("Saved: ", mld.reg.cache)
}

# Restrict to SLP EOF1 domain
mld.reg.df <- mld.reg.df %>%
  filter(lon >= 110, lon <= 250, lat >= 20, lat <= 66)

# --- Benjamini-Hochberg FDR (Wilks 2016, BAMS) ---
mld.reg.df$qval <- p.adjust(mld.reg.df$pval, method = "BH")

n.sig.raw <- sum(mld.reg.df$pval <= 0.05, na.rm = TRUE)
n.sig.fdr <- sum(mld.reg.df$qval <= 0.05, na.rm = TRUE)
message(sprintf("Raw p<=0.05: %d cells | BH-FDR q<=0.05: %d cells (of %d)",
                n.sig.raw, n.sig.fdr, nrow(mld.reg.df)))

# Regular 0.5-deg grid for the projected field + FDR contouring (ORAS5 is
# irregular). Restricted to the Section 17 map domain so the two manuscript
# maps share identical lat/lon limits. Note mld.reg.df itself keeps its full
# 110-250E extent: Section 6C still plots that field from 150E.
# FDR is recomputed over the plotted cells alone: correcting across the full
# 110-250E field would penalise this map for tests it never shows. (Section
# 6C still uses the wider-domain qval carried on mld.reg.df.)
mld.reg.plot <- mld.reg.df %>% filter(lon >= 160, lon <= 250)
mld.reg.plot$qval <- p.adjust(mld.reg.plot$pval, method = "BH")
message(sprintf("Plotted domain only: BH-FDR q<=0.05: %d of %d cells",
                sum(mld.reg.plot$qval <= 0.05, na.rm = TRUE), nrow(mld.reg.plot)))

mld.reg.grid <- mld.reg.plot %>%
  mutate(lon = round(lon / 0.5) * 0.5,
         lat = round(lat / 0.5) * 0.5) %>%
  group_by(lon, lat) %>%
  summarise(beta = mean(beta, na.rm = TRUE),
            qval = mean(qval, na.rm = TRUE),
            .groups = "drop") %>%
  complete(lon = seq(160, 250, by = 0.5),
           lat = seq(20,  66,  by = 0.5))

# Colour limit clipped at the 98th percentile of |beta| (values beyond are
# squished to the end colours). max|beta| is set by a thin tail and leaves
# the bulk of the field washed out.
col.lim.mld <- as.numeric(quantile(abs(mld.reg.plot$beta), 0.98, na.rm = TRUE))

p.mld.reg <- ps_regression_map(
  mld.reg.grid,
  fill.name = expression(beta~"(m / hPa)"),
  col.lim   = col.lim.mld)

ggsave("./Figures/MLD_AL_SLP_regression.png",
       plot = p.mld.reg, width = grl.width.full, height = 4.8,
       dpi = 400, bg = "white")
message("Saved: Figures/MLD_AL_SLP_regression.png")

# ============================================================
# SECTION 6B: WINTER SST REGRESSED ON WINTER AL SLP (full EOF domain)
# ============================================================
# Mirror of Section 6 with cellwise winter-mean SST anomaly (y) as the
# response instead of MLD. x is the same annual Nov-Mar mean AL-box SLP
# anomaly (al$SLP from Section 5). SST cells: monthly anomalies vs the
# 1950-1979 climatology, averaged to NDJFM winter-year means (year =
# January), then detrended per cell (matching the MLD pre-detrending and
# the Section 3 SST convention). GLS with AR(1) residuals; BH-FDR contour
# (Wilks 2016). Reuses the in-memory ERA5 `sst` array from Section 2.

sst.reg.cache <- "./Output/sst_al_slp_regression.csv"

if (file.exists(sst.reg.cache)) {
  message("Loading cached SST ~ AL SLP regression from: ", sst.reg.cache)
  sst.reg.df <- read.csv(sst.reg.cache)
} else {
  message("Computing cellwise winter-mean SST anomalies...")
  nx.s <- dim(sst)[1]; ny.s <- dim(sst)[2]
  base.s  <- years >= 1950 & years <= 1979
  winyr.s <- ifelse(months %in% c(11, 12), years + 1L, years)

  # Monthly climatology (1950-1979) per cell
  clim.s <- vector("list", 12)
  for (m in 1:12) {
    tb <- which(base.s & months == m)
    clim.s[[m]] <- apply(sst[, , tb, drop = FALSE], c(1, 2), mean, na.rm = TRUE)
  }

  # NDJFM winter-year mean anomaly per cell (built slice-wise to limit memory)
  uy.s    <- sort(unique(winyr.s))
  win.sst <- matrix(NA_real_, nrow = nx.s * ny.s, ncol = length(uy.s))
  for (k in seq_along(uy.s)) {
    ti <- which(winyr.s == uy.s[k] & months %in% c(11, 12, 1, 2, 3))
    if (!length(ti)) next
    acc <- matrix(0, nx.s, ny.s); cnt <- matrix(0, nx.s, ny.s)
    for (t in ti) {
      a    <- sst[, , t] - clim.s[[months[t]]]
      good <- is.finite(a)
      acc[good] <- acc[good] + a[good]
      cnt[good] <- cnt[good] + 1
    }
    wm <- acc / cnt; wm[cnt == 0] <- NA
    win.sst[, k] <- as.vector(wm)
  }

  # Align years with al$SLP (annual Nov-Mar mean AL-box SLP anomaly)
  al.df   <- al %>% select(year, SLP) %>% filter(!is.na(SLP))
  yr.use  <- intersect(uy.s, al.df$year)
  x.vec   <- al.df$SLP[match(yr.use, al.df$year)]
  win.sst <- win.sst[, match(yr.use, uy.s), drop = FALSE]
  n.yrs   <- length(yr.use)
  message(sprintf("Regression years: %d-%d (%d years)",
                  min(yr.use), max(yr.use), n.yrs))

  good.cells <- which(rowSums(!is.na(win.sst)) >= max(10, 0.5 * n.yrs))
  message(sprintf("Fitting GLS AR(1) at %d cells over %d years (slow)...",
                  length(good.cells), n.yrs))

  beta.vec <- rep(NA_real_, length(good.cells))
  pval.vec <- rep(NA_real_, length(good.cells))
  df.reg   <- data.frame(y = NA_real_, x = x.vec)
  tt       <- seq_len(n.yrs)

  for (k in seq_along(good.cells)) {
    y  <- win.sst[good.cells[k], ]
    ok <- is.finite(y)
    if (sum(ok) < 10) next
    yd     <- rep(NA_real_, n.yrs)            # detrend the winter series per cell
    yd[ok] <- residuals(lm(y[ok] ~ tt[ok]))
    df.reg$y <- yd
    fit <- tryCatch(
      gls(y ~ x, data = df.reg,
          correlation = corAR1(form = ~ 1),
          method = "ML", na.action = na.omit),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    s <- summary(fit)$tTable
    if (nrow(s) < 2) next
    beta.vec[k] <- s[2, 1]
    pval.vec[k] <- s[2, 4]
  }

  beta.full <- rep(NA_real_, nx.s * ny.s)
  pval.full <- rep(NA_real_, nx.s * ny.s)
  beta.full[good.cells] <- beta.vec
  pval.full[good.cells] <- pval.vec

  grid.s   <- expand.grid(lon = lons, lat = lats)
  lon.s360 <- ifelse(grid.s$lon < 0, grid.s$lon + 360, grid.s$lon)

  sst.reg.df <- data.frame(
    lon  = lon.s360,
    lat  = grid.s$lat,
    beta = beta.full,
    pval = pval.full
  ) %>% filter(!is.na(beta))

  write.csv(sst.reg.df, sst.reg.cache, row.names = FALSE)
  message("Saved: ", sst.reg.cache)
}

# Restrict to SLP EOF1 domain
sst.reg.df <- sst.reg.df %>%
  filter(lon >= 110, lon <= 250, lat >= 20, lat <= 66)

# --- Benjamini-Hochberg FDR (Wilks 2016, BAMS) ---
sst.reg.df$qval <- p.adjust(sst.reg.df$pval, method = "BH")

n.sig.raw.s <- sum(sst.reg.df$pval <= 0.05, na.rm = TRUE)
n.sig.fdr.s <- sum(sst.reg.df$qval <= 0.05, na.rm = TRUE)
message(sprintf("Raw p<=0.05: %d cells | BH-FDR q<=0.05: %d cells (of %d)",
                n.sig.raw.s, n.sig.fdr.s, nrow(sst.reg.df)))

# Regular 0.5-deg grid for continuous raster + FDR contouring
sst.reg.grid <- sst.reg.df %>%
  mutate(lon = round(lon / 0.5) * 0.5,
         lat = round(lat / 0.5) * 0.5) %>%
  group_by(lon, lat) %>%
  summarise(beta = mean(beta, na.rm = TRUE),
            qval = mean(qval, na.rm = TRUE),
            .groups = "drop") %>%
  complete(lon = seq(110, 250, by = 0.5),
           lat = seq(20,  66,  by = 0.5))

col.lim.sst <- max(abs(sst.reg.df$beta), na.rm = TRUE)

p.sst.reg <- ggplot() +
  geom_raster(data = filter(sst.reg.grid, !is.na(beta)),
              aes(x = lon, y = lat, fill = beta)) +
  geom_contour(data = filter(sst.reg.grid, !is.na(qval)),
               aes(x = lon, y = lat, z = qval),
               breaks = 0.05, color = "black", linewidth = 0.4) +
  geom_polygon(data = mapWorld.clean,
               aes(x = long, y = lat, group = group),
               fill = "gray85", color = "gray30", linewidth = 0.25) +
  geom_path(data = al.box.df, aes(x = x, y = y),
            color = "black", linewidth = 0.7, linetype = "dashed") +
  scale_fill_gradient2(low = "steelblue4", mid = "white",
                       high = "darkorange4", midpoint = 0,
                       limits = c(-col.lim.sst, col.lim.sst),
                       name = "β (°C / hPa)") +
  coord_rect(xlim = c(110, 250), ylim = c(20, 66)) +
  scale_x_continuous(breaks = seq(120, 250, 30), labels = lon_label) +
  scale_y_continuous(breaks = seq(20, 60, 10),
                     labels = function(y) paste0(y, "°N")) +
  labs(title    = "Winter SST regressed on winter AL SLP (annual Nov–Mar means)",
       subtitle = "GLS AR(1); contour = Benjamini-Hochberg FDR q ≤ 0.05 (Wilks 2016)",
       x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
        plot.subtitle    = element_text(size = 9))

ggsave("./Figures/SST_AL_SLP_regression.png",
       plot = p.sst.reg, width = 9, height = 6, dpi = 300)
message("Saved: Figures/SST_AL_SLP_regression.png")

# ============================================================
# SECTION 6C: COMBINED SST + MLD ~ AL SLP REGRESSION (NE Pacific)
# ============================================================
# Stacks the Section 6B SST regression (top) and Section 6 MLD regression
# (bottom) into one figure, restricted to the NE Pacific (east of 150E).
# Each panel keeps its own diverging scale (units differ: °C/hPa vs m/hPa)
# and colour limits computed from the shown (east-of-150E) cells only.
# Reuses sst.reg.df (Section 6B) and mld.reg.df (Section 6); both carry
# cellwise beta + BH-FDR qval. Same GLS AR(1) / FDR workflow throughout.

nep_reg_panel <- function(df, fill.lab, ttl) {
  d <- df %>% filter(lon >= 150, lon <= 250, lat >= 20, lat <= 66)
  g <- d %>%
    mutate(lon = round(lon / 0.5) * 0.5, lat = round(lat / 0.5) * 0.5) %>%
    group_by(lon, lat) %>%
    summarise(beta = mean(beta, na.rm = TRUE),
              qval = mean(qval, na.rm = TRUE), .groups = "drop") %>%
    complete(lon = seq(150, 250, by = 0.5), lat = seq(20, 66, by = 0.5))
  lim <- max(abs(d$beta), na.rm = TRUE)

  ggplot() +
    geom_raster(data = filter(g, !is.na(beta)), aes(x = lon, y = lat, fill = beta)) +
    geom_contour(data = filter(g, !is.na(qval)), aes(x = lon, y = lat, z = qval),
                 breaks = 0.05, color = "black", linewidth = 0.4) +
    geom_polygon(data = mapWorld.clean, aes(x = long, y = lat, group = group),
                 fill = "gray85", color = "gray30", linewidth = 0.25) +
    geom_path(data = al.box.df, aes(x = x, y = y),
              color = "black", linewidth = 0.7, linetype = "dashed") +
    scale_fill_gradient2(low = "steelblue4", mid = "white", high = "darkorange4",
                         midpoint = 0, limits = c(-lim, lim), name = fill.lab) +
    coord_rect(xlim = c(150, 250), ylim = c(20, 66)) +
    scale_x_continuous(breaks = seq(150, 250, 20), labels = lon_label) +
    scale_y_continuous(breaks = seq(20, 60, 10),
                       labels = function(y) paste0(y, "°N")) +
    labs(title = ttl, x = NULL, y = NULL) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(color = "gray90", linewidth = 0.3))
}

p.sst.nep <- nep_reg_panel(sst.reg.df, "β (°C / hPa)",
                           "Winter SST regressed on winter AL SLP")
p.mld.nep <- nep_reg_panel(mld.reg.df, "β (m / hPa)",
                           "Winter MLD regressed on winter AL SLP")

p.sst.mld.nep <- (p.sst.nep / p.mld.nep) +
  plot_annotation(
    title    = "NE Pacific (east of 150°E): SST (top) and MLD (bottom) ~ winter AL SLP",
    subtitle = "GLS AR(1); contour = Benjamini-Hochberg FDR q ≤ 0.05 (Wilks 2016)",
    theme    = theme(plot.title    = element_text(size = 12, hjust = 0.5),
                     plot.subtitle = element_text(size = 9,  hjust = 0.5))
  )

ggsave("./Figures/SST_MLD_AL_SLP_regression_NEP.png",
       plot = p.sst.mld.nep, width = 8, height = 9, dpi = 300)
message("Saved: Figures/SST_MLD_AL_SLP_regression_NEP.png")

# ============================================================
# SECTION 7: 15-YR ROLLING AL SLP SD vs. MLD AR(1) — dual axis
# ============================================================
# Mirrors Section 5 (SST AR(1) dual-axis) but uses winter-mean MLD
# anomaly (detrended) for GOA and EBS. Loads pre-extracted ORAS5
# MLD box NetCDFs, masks to the GOA/EBS polygons (goa.poly / ebs.poly
# from Section 2), computes area-weighted monthly series, detrends
# monthly anomalies, then rolls 15-yr right-aligned AR(1). AL SLP
# SD is the same 15-yr rolling z-scored series from Section 5.

mld.ts.cache <- "./Output/oras5_mld_GOA_EBS_winter_anom.csv"

if (file.exists(mld.ts.cache)) {
  message("Loading cached GOA/EBS winter MLD anomaly from: ", mld.ts.cache)
  mld.win <- read.csv(mld.ts.cache)
} else {
  load_mld_box <- function(file) {
    nc   <- nc_open(file)
    m    <- ncvar_get(nc, "somxl030")
    lons <- ncvar_get(nc, "nav_lon")
    lats <- ncvar_get(nc, "nav_lat")
    tv   <- ncvar_get(nc, "time_counter")
    tu   <- ncatt_get(nc, "time_counter", "units")$value
    nc_close(nc)
    m[m > 1e10] <- NA
    origin <- sub(".*since ", "", tu)
    dates  <- as.Date(as.POSIXct(tv, origin = origin, tz = "UTC"))
    list(mld = m, lons = lons, lats = lats, dates = dates)
  }

  region_ts_mld <- function(d, poly.lon, poly.lat) {
    lons.v <- as.vector(d$lons); lats.v <- as.vector(d$lats)
    in.poly <- inpoly_vec(to360(lons.v), lats.v, poly.lon, poly.lat)
    if (!any(in.poly)) stop("no MLD cells inside polygon")
    w  <- cos(lats.v[in.poly] * pi / 180)
    nt <- dim(d$mld)[3]
    mat <- matrix(d$mld, nrow = prod(dim(d$mld)[1:2]), ncol = nt)
    sapply(seq_len(nt), function(t) {
      v <- mat[in.poly, t]
      if (all(is.na(v))) NA_real_ else weighted.mean(v, w = w, na.rm = TRUE)
    })
  }

  message("Loading GOA / EBS MLD boxes and masking to polygons...")
  goa.d <- load_mld_box("./Data/oras5_mld_GOA_box.nc")
  ebs.d <- load_mld_box("./Data/oras5_mld_EBS_box.nc")

  goa.mld.ts <- region_ts_mld(goa.d, goa.poly$lon, goa.poly$lat)
  ebs.mld.ts <- region_ts_mld(ebs.d, ebs.poly$lon, ebs.poly$lat)

  dates.mld  <- goa.d$dates
  years.mld  <- as.integer(format(dates.mld, "%Y"))
  months.mld <- as.integer(format(dates.mld, "%m"))

  monthly_anom <- function(ts) {
    df <- data.frame(year = years.mld, month = months.mld, mld = ts)
    clim <- df %>% group_by(month) %>%
      summarise(clim = mean(mld, na.rm = TRUE), .groups = "drop")
    df %>% left_join(clim, by = "month") %>%
      mutate(anom      = mld - clim,
             anom.detr = residuals(lm(anom ~ seq_along(anom))))
  }

  winter_from_monthly <- function(df) {
    df %>%
      filter(month %in% c(11, 12, 1, 2, 3)) %>%
      mutate(win.year = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
      group_by(win.year) %>%
      summarise(anom.detr = mean(anom.detr, na.rm = TRUE), .groups = "drop") %>%
      rename(year = win.year) %>%
      arrange(year)
  }

  goa.mld.win <- winter_from_monthly(monthly_anom(goa.mld.ts)) %>%
    rename(GOA = anom.detr)
  ebs.mld.win <- winter_from_monthly(monthly_anom(ebs.mld.ts)) %>%
    rename(EBS = anom.detr)
  mld.win <- inner_join(goa.mld.win, ebs.mld.win, by = "year")

  write.csv(mld.win, mld.ts.cache, row.names = FALSE)
  message("Saved: ", mld.ts.cache)
}

mld.roll <- mld.win %>%
  arrange(year) %>%
  mutate(GOA.ar1 = roll_ar1(GOA),
         EBS.ar1 = roll_ar1(EBS))

al.mld <- mld.roll %>%
  select(year, GOA.ar1, EBS.ar1) %>%
  left_join(al %>% select(year, AL.sd), by = "year") %>%
  filter(!is.na(AL.sd))

mld.al.sd.range   <- range(al.mld$AL.sd,   na.rm = TRUE)
goa.mld.ar1.range <- range(al.mld$GOA.ar1, na.rm = TRUE)
ebs.mld.ar1.range <- range(al.mld$EBS.ar1, na.rm = TRUE)

dat.goa.mld <- al.mld %>% filter(!is.na(GOA.ar1), !is.na(AL.sd))
dat.ebs.mld <- al.mld %>% filter(!is.na(EBS.ar1), !is.na(AL.sd))

chel.goa.mld <- chelton_test(dat.goa.mld$GOA.ar1, dat.goa.mld$AL.sd)
chel.ebs.mld <- chelton_test(dat.ebs.mld$EBS.ar1, dat.ebs.mld$AL.sd)

message(sprintf("MLD GOA Chelton: r = %.2f, N* = %.1f, t = %.2f, p = %.4f",
                chel.goa.mld$r.obs, chel.goa.mld$n.eff,
                chel.goa.mld$t.obs, chel.goa.mld$pval))
message(sprintf("MLD EBS Chelton: r = %.2f, N* = %.1f, t = %.2f, p = %.4f",
                chel.ebs.mld$r.obs, chel.ebs.mld$n.eff,
                chel.ebs.mld$t.obs, chel.ebs.mld$pval))

make_mld_dual_axis_plot <- function(dat, ar1.col, ar1.color, region.label,
                                    ar1.range, chel) {
  k <- diff(ar1.range) / diff(mld.al.sd.range)
  b <- ar1.range[1] - k * mld.al.sd.range[1]

  dat <- dat %>% filter(!is.na(.data[[ar1.col]]), !is.na(AL.sd))

  lbl <- sprintf("r = %.2f, N* = %.1f\nt = %.2f, p = %.3f",
                 chel$r.obs, chel$n.eff, chel$t.obs, chel$pval)

  ggplot(dat, aes(x = year)) +
    geom_line(aes(y = .data[[ar1.col]], color = "MLD AR(1)"), linewidth = 0.7) +
    geom_point(aes(y = .data[[ar1.col]], color = "MLD AR(1)"), size = 1.5) +
    geom_line(aes(y = k * AL.sd + b, color = "AL SLP SD"),
              linewidth = 0.7, linetype = "dashed") +
    geom_point(aes(y = k * AL.sd + b, color = "AL SLP SD"), size = 1.5, shape = 1) +
    annotate("text", x = Inf, y = -Inf, label = lbl,
             hjust = 1.1, vjust = -0.4, size = 3.5, lineheight = 1.3) +
    scale_y_continuous(
      name     = "MLD AR(1)",
      sec.axis = sec_axis(~ (. - b) / k, name = "AL SLP SD (z-scored)")
    ) +
    scale_color_manual(values = c("MLD AR(1)" = ar1.color, "AL SLP SD" = "gray30")) +
    labs(title = region.label, x = "Year", color = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position    = "bottom",
          axis.title.y.left  = element_text(color = ar1.color),
          axis.text.y.left   = element_text(color = ar1.color),
          axis.title.y.right = element_text(color = "gray30"),
          axis.text.y.right  = element_text(color = "gray30"))
}

p.goa.mld.dual <- make_mld_dual_axis_plot(al.mld, "GOA.ar1", "darkorange4", "GOA",
                                          goa.mld.ar1.range, chel.goa.mld)
p.ebs.mld.dual <- make_mld_dual_axis_plot(al.mld, "EBS.ar1", "steelblue4",  "EBS",
                                          ebs.mld.ar1.range, chel.ebs.mld)

p.mld.dual <- p.goa.mld.dual / p.ebs.mld.dual +
  plot_annotation(
    title = "15-yr Rolling AL SLP SD vs. MLD AR(1) \u2014 Winter (Nov\u2013Mar)",
    theme = theme(plot.title = element_text(hjust = 0.5, size = 12))
  )

ggsave("./Figures/AL_SD_MLD_AR1_15yr_dual_axis.png",
       plot = p.mld.dual, width = 7, height = 7, dpi = 300)
message("Saved: Figures/AL_SD_MLD_AR1_15yr_dual_axis.png")

# ============================================================
# SECTION 8: 15-YR ROLLING AL SLP SD vs. MLD ANOMALY — dual axis
# ============================================================
# Same style as Section 7, but the response is the 15-yr right-
# aligned rolling MEAN of winter detrended MLD anomaly (instead of
# AR(1)). AL SLP SD is the same 15-yr rolling z-score from Section 5.
# Inputs reuse mld.win (winter detrended MLD anomaly) built above.

roll_mean_15 <- function(x, width = 15) {
  roll_right(x, width, FUN = mean, na.rm = TRUE)
}

mld.anom.roll <- mld.win %>%
  arrange(year) %>%
  mutate(GOA.anom = roll_mean_15(GOA),
         EBS.anom = roll_mean_15(EBS))

al.mld.anom <- mld.anom.roll %>%
  select(year, GOA.anom, EBS.anom) %>%
  left_join(al %>% select(year, AL.sd), by = "year") %>%
  filter(!is.na(AL.sd))

mld.anom.al.sd.range <- range(al.mld.anom$AL.sd,    na.rm = TRUE)
goa.mld.anom.range   <- range(al.mld.anom$GOA.anom, na.rm = TRUE)
ebs.mld.anom.range   <- range(al.mld.anom$EBS.anom, na.rm = TRUE)

dat.goa.manom <- al.mld.anom %>% filter(!is.na(GOA.anom), !is.na(AL.sd))
dat.ebs.manom <- al.mld.anom %>% filter(!is.na(EBS.anom), !is.na(AL.sd))

chel.goa.manom <- chelton_test(dat.goa.manom$GOA.anom, dat.goa.manom$AL.sd)
chel.ebs.manom <- chelton_test(dat.ebs.manom$EBS.anom, dat.ebs.manom$AL.sd)

message(sprintf("MLD anom GOA Chelton: r = %.2f, N* = %.1f, t = %.2f, p = %.4f",
                chel.goa.manom$r.obs, chel.goa.manom$n.eff,
                chel.goa.manom$t.obs, chel.goa.manom$pval))
message(sprintf("MLD anom EBS Chelton: r = %.2f, N* = %.1f, t = %.2f, p = %.4f",
                chel.ebs.manom$r.obs, chel.ebs.manom$n.eff,
                chel.ebs.manom$t.obs, chel.ebs.manom$pval))

make_mld_anom_dual_plot <- function(dat, anom.col, anom.color, region.label,
                                    anom.range, chel) {
  k <- diff(anom.range) / diff(mld.anom.al.sd.range)
  b <- anom.range[1] - k * mld.anom.al.sd.range[1]

  dat <- dat %>% filter(!is.na(.data[[anom.col]]), !is.na(AL.sd))

  lbl <- sprintf("r = %.2f, N* = %.1f\nt = %.2f, p = %.3f",
                 chel$r.obs, chel$n.eff, chel$t.obs, chel$pval)

  ggplot(dat, aes(x = year)) +
    geom_line(aes(y = .data[[anom.col]], color = "MLD anomaly"), linewidth = 0.7) +
    geom_point(aes(y = .data[[anom.col]], color = "MLD anomaly"), size = 1.5) +
    geom_line(aes(y = k * AL.sd + b, color = "AL SLP SD"),
              linewidth = 0.7, linetype = "dashed") +
    geom_point(aes(y = k * AL.sd + b, color = "AL SLP SD"), size = 1.5, shape = 1) +
    annotate("text", x = Inf, y = -Inf, label = lbl,
             hjust = 1.1, vjust = -0.4, size = 3.5, lineheight = 1.3) +
    scale_y_continuous(
      name     = "MLD anomaly (m)",
      sec.axis = sec_axis(~ (. - b) / k, name = "AL SLP SD (z-scored)")
    ) +
    scale_color_manual(values = c("MLD anomaly" = anom.color,
                                  "AL SLP SD"    = "gray30")) +
    labs(title = region.label, x = "Year", color = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position    = "bottom",
          axis.title.y.left  = element_text(color = anom.color),
          axis.text.y.left   = element_text(color = anom.color),
          axis.title.y.right = element_text(color = "gray30"),
          axis.text.y.right  = element_text(color = "gray30"))
}

p.goa.manom.dual <- make_mld_anom_dual_plot(al.mld.anom, "GOA.anom", "darkorange4",
                                            "GOA", goa.mld.anom.range, chel.goa.manom)
p.ebs.manom.dual <- make_mld_anom_dual_plot(al.mld.anom, "EBS.anom", "steelblue4",
                                            "EBS", ebs.mld.anom.range, chel.ebs.manom)

p.manom.dual <- p.goa.manom.dual / p.ebs.manom.dual +
  plot_annotation(
    title = "15-yr Rolling AL SLP SD vs. MLD Anomaly \u2014 Winter (Nov\u2013Mar)",
    theme = theme(plot.title = element_text(hjust = 0.5, size = 12))
  )

ggsave("./Figures/AL_SD_MLD_anom_15yr_dual_axis.png",
       plot = p.manom.dual, width = 7, height = 7, dpi = 300)
message("Saved: Figures/AL_SD_MLD_anom_15yr_dual_axis.png")

# ============================================================
# SECTION 8B: CHECKS — AL & MLD ROLLING SD vs. AR(1)
# ============================================================
# Rules out an alternate reading of the SD-driven results: that the AL
# SD signal is really the AL forcing itself reddening (SD confounded with
# AR(1)), and likewise that MLD SD tracks MLD AR(1). Each panel shows the
# 15-yr right-aligned rolling SD (dashed/open, left axis) and AR(1) (solid,
# right axis) on dual y-axes. Produces two figures:
#   (1) AL_SD_vs_AR1_check.png  — standalone Aleutian Low panel (al$SLP
#       from Section 5; SD in hPa, not the z-scored series).
#   (2) MLD_SD_vs_AR1_check.png — two panels, GOA (top) and EBS (bottom),
#       from mld.win (Section 7).
# The per-series Pearson r(SD, AR(1)) is annotated: |r| small => SD and
# AR(1) carry distinct information (alternate signal ruled out).

# --- Rolling series (reuse roll_ar1 / roll_sd from Section 3) ---
al.chk <- al %>% arrange(year) %>%
  mutate(AL.sd = roll_sd(SLP), AL.ar1 = roll_ar1(SLP))

mld.chk <- mld.win %>% arrange(year) %>%
  mutate(GOA.sd = roll_sd(GOA), GOA.ar1 = roll_ar1(GOA),
         EBS.sd = roll_sd(EBS), EBS.ar1 = roll_ar1(EBS))

# --- Dual-axis SD-vs-AR(1) panel builder (single series) ---
sd_ar1_panel <- function(dat, sd.col, ar1.col, ttl, sd.name, ar1.name, ar1.color) {
  sd.rng  <- range(dat[[sd.col]],  na.rm = TRUE)
  ar1.rng <- range(dat[[ar1.col]], na.rm = TRUE)
  k <- diff(sd.rng) / diff(ar1.rng)
  b <- sd.rng[1] - k * ar1.rng[1]
  rlab <- sprintf("r(SD, AR1) = %.2f",
                  cor(dat[[sd.col]], dat[[ar1.col]], use = "complete.obs"))
  ggplot(dat, aes(x = year)) +
    geom_line(aes(y = .data[[sd.col]], color = "SD"), linetype = "dashed", linewidth = 0.7) +
    geom_point(aes(y = .data[[sd.col]], color = "SD"), shape = 1, size = 1.5) +
    geom_line(aes(y = k * .data[[ar1.col]] + b, color = "AR(1)"), linewidth = 0.7) +
    geom_point(aes(y = k * .data[[ar1.col]] + b, color = "AR(1)"), size = 1.5) +
    annotate("text", x = -Inf, y = Inf, label = rlab, hjust = -0.1, vjust = 1.4, size = 3.5) +
    scale_y_continuous(name = sd.name, sec.axis = sec_axis(~ (. - b) / k, name = ar1.name)) +
    scale_color_manual(values = c("SD" = "gray30", "AR(1)" = ar1.color)) +
    labs(title = ttl, x = "Year", color = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom")
}

# --- Figure 1: Aleutian Low (standalone) ---
p.al.chk <- sd_ar1_panel(al.chk, "AL.sd", "AL.ar1",
                         "Aleutian Low: 15-yr rolling SD vs AR(1)",
                         "AL SLP SD (hPa)", "AL SLP AR(1)", "firebrick")
ggsave("./Figures/AL_SD_vs_AR1_check.png",
       plot = p.al.chk, width = 8, height = 4.5, dpi = 300)
message("Saved: Figures/AL_SD_vs_AR1_check.png")

# --- Figure 2: MLD, one panel per ecosystem (GOA top, EBS bottom) ---
p.goa.chk <- sd_ar1_panel(mld.chk, "GOA.sd", "GOA.ar1",
                          "Gulf of Alaska MLD", "MLD SD (m)", "MLD AR(1)", "darkorange4")
p.ebs.chk <- sd_ar1_panel(mld.chk, "EBS.sd", "EBS.ar1",
                          "Eastern Bering Sea MLD", "MLD SD (m)", "MLD AR(1)", "steelblue4")

p.mld.checks <- (p.goa.chk / p.ebs.chk) +
  plot_annotation(
    title = "MLD checks: 15-yr rolling SD vs AR(1) by ecosystem",
    theme = theme(plot.title = element_text(size = 12, hjust = 0.5)))

ggsave("./Figures/MLD_SD_vs_AR1_check.png",
       plot = p.mld.checks, width = 8, height = 9, dpi = 300)
message("Saved: Figures/MLD_SD_vs_AR1_check.png")

# ============================================================
# SECTION 8C: CHECKS — AL SD vs MLD SD; SST AR(1) ~ MLD SD + MLD AR(1)
# ============================================================
# Check 1: 15-yr rolling AL SLP SD vs MLD SD, one panel per ecosystem,
#   same dual-axis format as Section 7 (AL SD vs MLD AR(1)). Uses al$AL.sd
#   (Section 5) and the rolling MLD SD from mld.chk (Section 8B).
# Check 2: multiple regression of SST AR(1) (winter.roll, Section 3) on
#   MLD SD and MLD AR(1) for GOA and EBS, GLS with AR(1) residuals
#   (nlme::gls + corAR1). Disentangles whether SST reddening tracks MLD
#   reddening (AR(1)) or MLD variability (SD) once both are included.
#   Predictors are z-scored so coefficients are comparable. Saves the
#   coefficient table (Output) and a forest plot.

# ---- Check 1: AL SD vs MLD SD dual-axis, one panel per ecosystem ----
al.mldsd <- mld.chk %>% select(year, GOA.sd, EBS.sd) %>%
  left_join(al %>% select(year, AL.sd), by = "year") %>%
  filter(!is.na(AL.sd))

mldsd.al.range  <- range(al.mldsd$AL.sd,  na.rm = TRUE)
goa.mldsd.range <- range(al.mldsd$GOA.sd, na.rm = TRUE)
ebs.mldsd.range <- range(al.mldsd$EBS.sd, na.rm = TRUE)

dg.sd <- al.mldsd %>% filter(!is.na(GOA.sd), !is.na(AL.sd))
de.sd <- al.mldsd %>% filter(!is.na(EBS.sd), !is.na(AL.sd))
chel.goa.sd <- chelton_test(dg.sd$GOA.sd, dg.sd$AL.sd)
chel.ebs.sd <- chelton_test(de.sd$EBS.sd, de.sd$AL.sd)

make_mldsd_dual_plot <- function(dat, sd.col, sd.color, region.label, sd.range, chel) {
  k <- diff(sd.range) / diff(mldsd.al.range)
  b <- sd.range[1] - k * mldsd.al.range[1]
  dat <- dat %>% filter(!is.na(.data[[sd.col]]), !is.na(AL.sd))
  lbl <- sprintf("r = %.2f, N* = %.1f\nt = %.2f, p = %.3f",
                 chel$r.obs, chel$n.eff, chel$t.obs, chel$pval)
  ggplot(dat, aes(x = year)) +
    geom_line(aes(y = .data[[sd.col]], color = "MLD SD"), linewidth = 0.7) +
    geom_point(aes(y = .data[[sd.col]], color = "MLD SD"), size = 1.5) +
    geom_line(aes(y = k * AL.sd + b, color = "AL SLP SD"),
              linewidth = 0.7, linetype = "dashed") +
    geom_point(aes(y = k * AL.sd + b, color = "AL SLP SD"), size = 1.5, shape = 1) +
    annotate("text", x = Inf, y = -Inf, label = lbl,
             hjust = 1.1, vjust = -0.4, size = 3.5, lineheight = 1.3) +
    scale_y_continuous(name = "MLD SD (m)",
                       sec.axis = sec_axis(~ (. - b) / k, name = "AL SLP SD (z-scored)")) +
    scale_color_manual(values = c("MLD SD" = sd.color, "AL SLP SD" = "gray30")) +
    labs(title = region.label, x = "Year", color = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position    = "bottom",
          axis.title.y.left  = element_text(color = sd.color),
          axis.text.y.left   = element_text(color = sd.color),
          axis.title.y.right = element_text(color = "gray30"),
          axis.text.y.right  = element_text(color = "gray30"))
}

p.goa.mldsd <- make_mldsd_dual_plot(al.mldsd, "GOA.sd", "darkorange4", "GOA",
                                    goa.mldsd.range, chel.goa.sd)
p.ebs.mldsd <- make_mldsd_dual_plot(al.mldsd, "EBS.sd", "steelblue4",  "EBS",
                                    ebs.mldsd.range, chel.ebs.sd)

p.mldsd.dual <- p.goa.mldsd / p.ebs.mldsd +
  plot_annotation(
    title = "15-yr Rolling AL SLP SD vs. MLD SD — Winter (Nov–Mar)",
    theme = theme(plot.title = element_text(hjust = 0.5, size = 12)))

ggsave("./Figures/AL_SD_MLD_SD_15yr_dual_axis.png",
       plot = p.mldsd.dual, width = 7, height = 7, dpi = 300)
message("Saved: Figures/AL_SD_MLD_SD_15yr_dual_axis.png")

# ---- Check 2: SST AR(1) ~ MLD SD + MLD AR(1) (GLS, AR(1) residuals) ----
chk2 <- winter.roll %>%
  select(year, SST.GOA = GOA.ar1, SST.EBS = EBS.ar1) %>%
  inner_join(mld.chk %>% select(year, GOA.sd, GOA.ar1, EBS.sd, EBS.ar1), by = "year")

fit_mld_reg <- function(sst.col, sd.col, ar1.col, sys) {
  d <- chk2 %>%
    transmute(year,
              y       = .data[[sst.col]],
              MLD.sd  = as.numeric(scale(.data[[sd.col]])),   # z-scored
              MLD.ar1 = as.numeric(scale(.data[[ar1.col]]))) %>%
    filter(complete.cases(.))
  fit <- gls(y ~ MLD.sd + MLD.ar1, data = d,
             correlation = corAR1(form = ~ 1), method = "ML")
  s <- summary(fit)$tTable
  data.frame(system = sys, term = rownames(s),
             beta = s[, 1], se = s[, 2], t = s[, 3], p = s[, 4],
             n = nrow(d), row.names = NULL)
}

reg.mld <- bind_rows(
  fit_mld_reg("SST.GOA", "GOA.sd", "GOA.ar1", "GOA"),
  fit_mld_reg("SST.EBS", "EBS.sd", "EBS.ar1", "EBS"))

write.csv(reg.mld, "./Output/sst_ar1_on_mld_sd_ar1_regression.csv", row.names = FALSE)
message("Saved: Output/sst_ar1_on_mld_sd_ar1_regression.csv")
message("SST AR(1) ~ MLD SD + MLD AR(1) (GLS AR(1); standardized predictors):")
print(reg.mld)

p.reg.mld <- reg.mld %>%
  filter(term != "(Intercept)") %>%
  mutate(term = recode(term, "MLD.sd" = "MLD SD", "MLD.ar1" = "MLD AR(1)")) %>%
  ggplot(aes(x = beta, y = term, color = system)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_pointrange(aes(xmin = beta - 1.96 * se, xmax = beta + 1.96 * se),
                  position = position_dodge(width = 0.4), linewidth = 0.7) +
  scale_color_manual(values = c("GOA" = "darkorange4", "EBS" = "steelblue4")) +
  labs(title = "SST AR(1) ~ MLD SD + MLD AR(1)  (GLS, AR(1) residuals)",
       subtitle = "Standardized predictors; bars = 95% CI",
       x = "Standardized coefficient (per 1 SD predictor)", y = NULL, color = "System") +
  theme_bw(base_size = 11)

ggsave("./Figures/SST_AR1_on_MLD_SD_AR1_coefs.png",
       plot = p.reg.mld, width = 7, height = 4, dpi = 300)
message("Saved: Figures/SST_AR1_on_MLD_SD_AR1_coefs.png")

# ============================================================
# SECTION 9: Cellwise regression of MLD AR(1) on AL SLP SD
# ============================================================
# Same style as Section 6 MLD ~ AL SLP regression map, but both
# variables are 15-yr right-aligned rolling windows of winter values.
# x variable: al$AL.sd  (rolling SD of winter AL SLP anomaly, z-scored)
# y variable: cellwise 15-yr rolling AR(1) of winter-mean detrended
#             MLD anomaly. GLS with corAR1(), BH-FDR contour at q<=0.05.

mld.ar1.reg.cache <- "./Output/mld_ar1_al_slp_sd_regression.csv"

if (file.exists(mld.ar1.reg.cache)) {
  message("Loading cached MLD AR(1) ~ AL SLP SD regression from: ",
          mld.ar1.reg.cache)
  mld.ar1.reg.df <- read.csv(mld.ar1.reg.cache)
} else {
  message("Loading detrended winter-month MLD anomalies (full NP domain)...")
  nc.m    <- nc_open(mld.winmon.file)
  mld.w   <- ncvar_get(nc.m, "somxl030")
  lons.m  <- ncvar_get(nc.m, "nav_lon")
  lats.m  <- ncvar_get(nc.m, "nav_lat")
  time.m  <- ncvar_get(nc.m, "time_counter")
  tun.m   <- ncatt_get(nc.m, "time_counter", "units")$value
  nc_close(nc.m)

  mld.w[mld.w > 1e10] <- NA
  origin.m  <- sub(".*since ", "", tun.m)
  dates.m   <- as.Date(as.POSIXct(time.m, origin = origin.m, tz = "UTC"))
  years.m   <- as.integer(format(dates.m, "%Y"))
  months.m  <- as.integer(format(dates.m, "%m"))
  winyrs.m  <- ifelse(months.m %in% c(11, 12), years.m + 1L, years.m)
  lons.m360 <- ifelse(lons.m < 0, lons.m + 360, lons.m)

  nx <- dim(mld.w)[1]; ny <- dim(mld.w)[2]; nt <- dim(mld.w)[3]
  mat <- matrix(mld.w, nrow = nx * ny, ncol = nt)
  rm(mld.w); gc()

  uy <- sort(unique(winyrs.m))
  win.mld <- matrix(NA_real_, nrow = nx * ny, ncol = length(uy))
  for (k in seq_along(uy)) {
    ti <- which(winyrs.m == uy[k])
    win.mld[, k] <- rowMeans(mat[, ti, drop = FALSE], na.rm = TRUE)
  }
  rm(mat); gc()

  safe_ar1 <- function(v) {
    if (any(is.na(v))) return(NA_real_)
    suppressWarnings(acf(v, lag.max = 1, plot = FALSE)$acf[2])
  }
  roll_ar1_cell <- function(x, width = 15) {
    roll_right(x, width, FUN = safe_ar1)
  }

  # AL SLP SD from Section 5 (already 15-yr rolling, z-scored)
  al.df   <- al %>% select(year, AL.sd) %>% filter(!is.na(AL.sd))
  yr.use  <- intersect(uy, al.df$year)
  x.vec   <- al.df$AL.sd[match(yr.use, al.df$year)]
  col.idx <- match(yr.use, uy)
  n.yrs   <- length(yr.use)
  message(sprintf("Regression years: %d-%d (%d years)",
                  min(yr.use), max(yr.use), n.yrs))

  # Cells with enough winter data (need a long-enough unbroken series for rolling AR(1))
  good.cells <- which(rowSums(!is.na(win.mld)) >= max(25, 0.5 * length(uy)))
  message(sprintf("Computing cellwise 15-yr rolling AR(1) at %d cells...",
                  length(good.cells)))

  # Per-cell AR(1) series aligned on uy, then subset to yr.use
  ar1.mat <- matrix(NA_real_, nrow = length(good.cells), ncol = length(yr.use))
  for (k in seq_along(good.cells)) {
    a <- roll_ar1_cell(win.mld[good.cells[k], ])
    ar1.mat[k, ] <- a[col.idx]
  }
  rm(win.mld); gc()

  message(sprintf("Fitting GLS AR(1) on %d-cell rolling AR(1) series vs AL SLP SD...",
                  length(good.cells)))

  beta.vec <- rep(NA_real_, length(good.cells))
  pval.vec <- rep(NA_real_, length(good.cells))
  df.reg   <- data.frame(y = NA_real_, x = x.vec)

  for (k in seq_along(good.cells)) {
    y <- ar1.mat[k, ]
    if (sum(!is.na(y)) < 10) next
    df.reg$y <- y
    fit <- tryCatch(
      gls(y ~ x, data = df.reg,
          correlation = corAR1(form = ~ 1),
          method = "ML", na.action = na.omit),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    s <- summary(fit)$tTable
    if (nrow(s) < 2) next
    beta.vec[k] <- s[2, 1]
    pval.vec[k] <- s[2, 4]
  }

  beta.full <- rep(NA_real_, nx * ny)
  pval.full <- rep(NA_real_, nx * ny)
  beta.full[good.cells] <- beta.vec
  pval.full[good.cells] <- pval.vec

  mld.ar1.reg.df <- data.frame(
    lon  = as.vector(lons.m360),
    lat  = as.vector(lats.m),
    beta = beta.full,
    pval = pval.full
  ) %>% filter(!is.na(beta))

  write.csv(mld.ar1.reg.df, mld.ar1.reg.cache, row.names = FALSE)
  message("Saved: ", mld.ar1.reg.cache)
}

mld.ar1.reg.df <- mld.ar1.reg.df %>%
  filter(lon >= 160, lon <= 250, lat >= 20, lat <= 66)

mld.ar1.reg.df$qval <- p.adjust(mld.ar1.reg.df$pval, method = "BH")

n.sig.raw <- sum(mld.ar1.reg.df$pval <= 0.05, na.rm = TRUE)
n.sig.fdr <- sum(mld.ar1.reg.df$qval <= 0.05, na.rm = TRUE)
message(sprintf("Raw p<=0.05: %d cells | BH-FDR q<=0.05: %d cells (of %d)",
                n.sig.raw, n.sig.fdr, nrow(mld.ar1.reg.df)))

mld.ar1.reg.grid <- mld.ar1.reg.df %>%
  mutate(lon = round(lon / 0.5) * 0.5,
         lat = round(lat / 0.5) * 0.5) %>%
  group_by(lon, lat) %>%
  summarise(beta = mean(beta, na.rm = TRUE),
            qval = mean(qval, na.rm = TRUE),
            .groups = "drop") %>%
  complete(lon = seq(160, 250, by = 0.5),
           lat = seq(20,  66,  by = 0.5))

col.lim.ar1 <- max(abs(mld.ar1.reg.df$beta), na.rm = TRUE)

p.mld.ar1.reg <- ggplot() +
  geom_raster(data = filter(mld.ar1.reg.grid, !is.na(beta)),
              aes(x = lon, y = lat, fill = beta)) +
  geom_contour(data = filter(mld.ar1.reg.grid, !is.na(qval)),
               aes(x = lon, y = lat, z = qval),
               breaks = 0.05, color = "black", linewidth = 0.4) +
  geom_polygon(data = mapWorld.clean,
               aes(x = long, y = lat, group = group),
               fill = "gray85", color = "gray30", linewidth = 0.25) +
  geom_path(data = al.box.df, aes(x = x, y = y),
            color = "black", linewidth = 0.7, linetype = "dashed") +
  scale_fill_gradient2(low = "steelblue4", mid = "white",
                       high = "darkorange4", midpoint = 0,
                       limits = c(-col.lim.ar1, col.lim.ar1),
                       name = "\u03b2 (AR(1) / z)") +
  # Revision: trim western boundary to 160E. Use coord_cartesian
  # (NOT coord_map) so world polygons don't get mangled and overdraw
  # the data area; matches Section 17 SST AR(1) treatment.
  coord_cartesian(xlim = c(160, 250), ylim = c(20, 66)) +
  scale_x_continuous(breaks = seq(160, 250, 20), labels = lon_label) +
  scale_y_continuous(breaks = seq(20, 60, 10),
                     labels = function(y) paste0(y, "\u00b0N")) +
  labs(title    = "Winter MLD AR(1) regressed on AL SLP SD (15-yr rolling windows)",
       subtitle = "GLS AR(1); contour = Benjamini-Hochberg FDR q \u2264 0.05 (Wilks 2016)",
       x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
        plot.subtitle    = element_text(size = 9))

ggsave("./Figures/MLD_AR1_AL_SLP_SD_regression.png",
       plot = p.mld.ar1.reg, width = 9, height = 6, dpi = 300)
message("Saved: Figures/MLD_AR1_AL_SLP_SD_regression.png")

# ============================================================
# SECTION 10: 1-DEG AGGREGATED MLD AR(1) regressed on AL SLP SD
# ============================================================
# Same workflow as Section 9, but raw MLD is first averaged into
# 1 deg x 1 deg spatial blocks BEFORE computing climatology,
# anomaly, detrending, winter means, rolling AR(1), and GLS fit.

mld.1deg.reg.cache <- "./Output/mld_ar1_al_slp_sd_regression_1deg.csv"
raw.mld.file       <- "./Data/oras5_mld_NP_1958_2026.nc"

if (file.exists(mld.1deg.reg.cache)) {
  message("Loading cached 1-deg MLD AR(1) ~ AL SLP SD regression from: ",
          mld.1deg.reg.cache)
  mld.1deg.reg.df <- read.csv(mld.1deg.reg.cache)
} else {
  message("Loading raw MLD NC (streaming, aggregating to 1-deg) ...")
  nc.r   <- nc_open(raw.mld.file)
  lons.r <- ncvar_get(nc.r, "nav_lon")
  lats.r <- ncvar_get(nc.r, "nav_lat")
  time.r <- ncvar_get(nc.r, "time_counter")
  tun.r  <- ncatt_get(nc.r, "time_counter", "units")$value
  origin.r <- sub(".*since ", "", tun.r)
  dates.r  <- as.Date(as.POSIXct(time.r, origin = origin.r, tz = "UTC"))
  years.r  <- as.integer(format(dates.r, "%Y"))
  months.r <- as.integer(format(dates.r, "%m"))

  lons.r360 <- ifelse(as.vector(lons.r) < 0, as.vector(lons.r) + 360,
                      as.vector(lons.r))
  lats.v    <- as.vector(lats.r)

  # Restrict to NP domain (20-66N, 110-250E) and build 1-deg bin IDs
  in.domain <- lons.r360 >= 110 & lons.r360 <= 250 &
               lats.v    >= 20  & lats.v    <= 66
  bin.lon <- floor(lons.r360) + 0.5
  bin.lat <- floor(lats.v)    + 0.5
  bin.key <- ifelse(in.domain, paste(bin.lon, bin.lat, sep = "_"), NA)

  uniq.keys <- sort(unique(stats::na.omit(bin.key)))
  bin.idx   <- match(bin.key, uniq.keys)   # NA for out-of-domain cells
  nbin      <- length(uniq.keys)

  nx <- dim(lons.r)[1]; ny <- dim(lons.r)[2]; nt <- length(time.r)
  bin.coords <- do.call(rbind, strsplit(uniq.keys, "_"))
  bin.lon.v  <- as.numeric(bin.coords[, 1])
  bin.lat.v  <- as.numeric(bin.coords[, 2])

  # Stream in chunks to limit memory; accumulate 1-deg means (unweighted)
  chunk.size <- 120
  starts     <- seq(1, nt, by = chunk.size)
  mat.bin    <- matrix(NA_real_, nrow = nbin, ncol = nt)

  for (s in starts) {
    n.read <- min(chunk.size, nt - s + 1)
    cat(sprintf("  chunk %d-%d / %d\n", s, s + n.read - 1, nt))
    chunk <- ncvar_get(nc.r, "somxl030",
                       start = c(1, 1, s), count = c(-1, -1, n.read))
    chunk[chunk > 1e10] <- NA
    chunk.mat <- matrix(chunk, nrow = nx * ny, ncol = n.read)
    rm(chunk)
    # Aggregate each timestep by 1-deg bin
    valid <- !is.na(bin.idx)
    for (tt in seq_len(n.read)) {
      v  <- chunk.mat[, tt]
      ok <- valid & !is.na(v)
      if (!any(ok)) next
      sums   <- tapply(v[ok], bin.idx[ok], sum)
      counts <- tapply(v[ok], bin.idx[ok], length)
      keys.t <- as.integer(names(sums))
      mat.bin[keys.t, s + tt - 1] <- sums / counts
    }
    rm(chunk.mat); gc()
  }
  nc_close(nc.r)

  # Climatology + monthly anomaly + detrend per 1-deg cell
  message("Computing climatology, anomalies, detrending, winter means per 1-deg cell...")
  clim.mat <- matrix(NA_real_, nrow = nbin, ncol = 12)
  for (m in 1:12) {
    ti <- which(months.r == m)
    clim.mat[, m] <- rowMeans(mat.bin[, ti, drop = FALSE], na.rm = TRUE)
  }
  anom.mat <- mat.bin - clim.mat[, months.r]
  rm(mat.bin); gc()

  # Detrend each row (NA-safe)
  tvec <- seq_len(nt)
  for (k in seq_len(nbin)) {
    y <- anom.mat[k, ]
    ok <- !is.na(y)
    if (sum(ok) < 24) { anom.mat[k, ] <- NA_real_; next }
    f  <- lm(y ~ tvec, subset = ok)
    anom.mat[k, ok] <- residuals(f)
  }

  # Winter annual means per 1-deg cell
  winyrs.r <- ifelse(months.r %in% c(11, 12), years.r + 1L, years.r)
  in.win   <- months.r %in% c(11, 12, 1, 2, 3)
  uy       <- sort(unique(winyrs.r[in.win]))
  win.mld.1 <- matrix(NA_real_, nrow = nbin, ncol = length(uy))
  for (k in seq_along(uy)) {
    ti <- which(winyrs.r == uy[k] & in.win)
    if (length(ti) == 0) next
    win.mld.1[, k] <- rowMeans(anom.mat[, ti, drop = FALSE], na.rm = TRUE)
  }
  rm(anom.mat); gc()

  safe_ar1 <- function(v) {
    if (any(is.na(v))) return(NA_real_)
    suppressWarnings(acf(v, lag.max = 1, plot = FALSE)$acf[2])
  }
  roll_ar1_cell <- function(x, width = 15) {
    roll_right(x, width, FUN = safe_ar1)
  }

  al.df   <- al %>% select(year, AL.sd) %>% filter(!is.na(AL.sd))
  yr.use  <- intersect(uy, al.df$year)
  x.vec   <- al.df$AL.sd[match(yr.use, al.df$year)]
  col.idx <- match(yr.use, uy)

  good.cells <- which(rowSums(!is.na(win.mld.1)) >= max(25, 0.5 * length(uy)))
  message(sprintf("Computing 15-yr rolling AR(1) + GLS at %d one-degree bins...",
                  length(good.cells)))

  ar1.mat <- matrix(NA_real_, nrow = length(good.cells), ncol = length(yr.use))
  for (k in seq_along(good.cells)) {
    a <- roll_ar1_cell(win.mld.1[good.cells[k], ])
    ar1.mat[k, ] <- a[col.idx]
  }
  rm(win.mld.1); gc()

  beta.vec <- rep(NA_real_, length(good.cells))
  pval.vec <- rep(NA_real_, length(good.cells))
  df.reg   <- data.frame(y = NA_real_, x = x.vec)
  for (k in seq_along(good.cells)) {
    y <- ar1.mat[k, ]
    if (sum(!is.na(y)) < 10) next
    df.reg$y <- y
    fit <- tryCatch(
      gls(y ~ x, data = df.reg, correlation = corAR1(form = ~ 1),
          method = "ML", na.action = na.omit),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    s <- summary(fit)$tTable
    if (nrow(s) < 2) next
    beta.vec[k] <- s[2, 1]
    pval.vec[k] <- s[2, 4]
  }

  beta.full <- rep(NA_real_, nbin); pval.full <- rep(NA_real_, nbin)
  beta.full[good.cells] <- beta.vec
  pval.full[good.cells] <- pval.vec

  mld.1deg.reg.df <- data.frame(
    lon  = bin.lon.v,
    lat  = bin.lat.v,
    beta = beta.full,
    pval = pval.full
  ) %>% filter(!is.na(beta))

  write.csv(mld.1deg.reg.df, mld.1deg.reg.cache, row.names = FALSE)
  message("Saved: ", mld.1deg.reg.cache)
}

mld.1deg.reg.df <- mld.1deg.reg.df %>%
  filter(lon >= 110, lon <= 250, lat >= 20, lat <= 66)
mld.1deg.reg.df$qval <- p.adjust(mld.1deg.reg.df$pval, method = "BH")

n.sig.raw <- sum(mld.1deg.reg.df$pval <= 0.05, na.rm = TRUE)
n.sig.fdr <- sum(mld.1deg.reg.df$qval <= 0.10, na.rm = TRUE)
message(sprintf("1-deg regression: raw p<=0.05: %d | BH-FDR q<=0.10: %d (of %d)",
                n.sig.raw, n.sig.fdr, nrow(mld.1deg.reg.df)))

mld.1deg.grid <- mld.1deg.reg.df %>%
  complete(lon = seq(110.5, 249.5, by = 1),
           lat = seq(20.5,  65.5,  by = 1))

col.lim.1deg <- max(abs(mld.1deg.reg.df$beta), na.rm = TRUE)

p.mld.1deg <- ggplot() +
  geom_raster(data = filter(mld.1deg.grid, !is.na(beta)),
              aes(x = lon, y = lat, fill = beta)) +
  geom_contour(data = filter(mld.1deg.grid, !is.na(qval)),
               aes(x = lon, y = lat, z = qval),
               breaks = 0.10, color = "black", linewidth = 0.4) +
  geom_polygon(data = mapWorld.clean,
               aes(x = long, y = lat, group = group),
               fill = "gray85", color = "gray30", linewidth = 0.25) +
  geom_path(data = al.box.df, aes(x = x, y = y),
            color = "black", linewidth = 0.7, linetype = "dashed") +
  scale_fill_gradient2(low = "steelblue4", mid = "white",
                       high = "darkorange4", midpoint = 0,
                       limits = c(-col.lim.1deg, col.lim.1deg),
                       name = "\u03b2 (AR(1) / z)") +
  # Revision: trim western boundary to 160E. Use coord_cartesian
  # (NOT coord_map) so world polygons don't get mangled and overdraw
  # the data area; matches Section 17 SST AR(1) treatment.
  coord_cartesian(xlim = c(160, 250), ylim = c(20, 66)) +
  scale_x_continuous(breaks = seq(160, 250, 20), labels = lon_label) +
  scale_y_continuous(breaks = seq(20, 60, 10),
                     labels = function(y) paste0(y, "\u00b0N")) +
  labs(title    = "1\u00b0-aggregated winter MLD AR(1) regressed on AL SLP SD (15-yr rolling)",
       subtitle = "GLS AR(1); contour = Benjamini-Hochberg FDR q \u2264 0.10",
       x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
        plot.subtitle    = element_text(size = 9))

ggsave("./Figures/MLD_AR1_AL_SLP_SD_regression_1deg.png",
       plot = p.mld.1deg, width = 9, height = 6, dpi = 300)
message("Saved: Figures/MLD_AR1_AL_SLP_SD_regression_1deg.png")

# ============================================================
# SECTION 11: 2-DEG AGGREGATED MLD AR(1) regressed on AL SLP SD
# ============================================================
# Identical pipeline to Section 10 but with MLD averaged into
# 2 deg x 2 deg spatial blocks before anomaly/detrend/AR(1)/GLS.

mld.2deg.reg.cache <- "./Output/mld_ar1_al_slp_sd_regression_2deg.csv"

if (file.exists(mld.2deg.reg.cache)) {
  message("Loading cached 2-deg MLD AR(1) ~ AL SLP SD regression from: ",
          mld.2deg.reg.cache)
  mld.2deg.reg.df <- read.csv(mld.2deg.reg.cache)
} else {
  message("Loading raw MLD NC (streaming, aggregating to 2-deg) ...")
  nc.r   <- nc_open(raw.mld.file)
  lons.r <- ncvar_get(nc.r, "nav_lon")
  lats.r <- ncvar_get(nc.r, "nav_lat")
  time.r <- ncvar_get(nc.r, "time_counter")
  tun.r  <- ncatt_get(nc.r, "time_counter", "units")$value
  origin.r <- sub(".*since ", "", tun.r)
  dates.r  <- as.Date(as.POSIXct(time.r, origin = origin.r, tz = "UTC"))
  years.r  <- as.integer(format(dates.r, "%Y"))
  months.r <- as.integer(format(dates.r, "%m"))

  lons.r360 <- ifelse(as.vector(lons.r) < 0, as.vector(lons.r) + 360,
                      as.vector(lons.r))
  lats.v    <- as.vector(lats.r)

  in.domain <- lons.r360 >= 110 & lons.r360 <= 250 &
               lats.v    >= 20  & lats.v    <= 66
  # 2-deg bin centers: 111, 113, ..., 249 (lon) and 21, 23, ..., 65 (lat)
  bin.lon <- floor(lons.r360 / 2) * 2 + 1
  bin.lat <- floor(lats.v    / 2) * 2 + 1
  bin.key <- ifelse(in.domain, paste(bin.lon, bin.lat, sep = "_"), NA)

  uniq.keys <- sort(unique(stats::na.omit(bin.key)))
  bin.idx   <- match(bin.key, uniq.keys)
  nbin      <- length(uniq.keys)

  nx <- dim(lons.r)[1]; ny <- dim(lons.r)[2]; nt <- length(time.r)
  bin.coords <- do.call(rbind, strsplit(uniq.keys, "_"))
  bin.lon.v  <- as.numeric(bin.coords[, 1])
  bin.lat.v  <- as.numeric(bin.coords[, 2])

  chunk.size <- 120
  starts     <- seq(1, nt, by = chunk.size)
  mat.bin    <- matrix(NA_real_, nrow = nbin, ncol = nt)

  for (s in starts) {
    n.read <- min(chunk.size, nt - s + 1)
    cat(sprintf("  chunk %d-%d / %d\n", s, s + n.read - 1, nt))
    chunk <- ncvar_get(nc.r, "somxl030",
                       start = c(1, 1, s), count = c(-1, -1, n.read))
    chunk[chunk > 1e10] <- NA
    chunk.mat <- matrix(chunk, nrow = nx * ny, ncol = n.read)
    rm(chunk)
    valid <- !is.na(bin.idx)
    for (tt in seq_len(n.read)) {
      v  <- chunk.mat[, tt]
      ok <- valid & !is.na(v)
      if (!any(ok)) next
      sums   <- tapply(v[ok], bin.idx[ok], sum)
      counts <- tapply(v[ok], bin.idx[ok], length)
      keys.t <- as.integer(names(sums))
      mat.bin[keys.t, s + tt - 1] <- sums / counts
    }
    rm(chunk.mat); gc()
  }
  nc_close(nc.r)

  message("Computing climatology, anomalies, detrending, winter means per 2-deg cell...")
  clim.mat <- matrix(NA_real_, nrow = nbin, ncol = 12)
  for (m in 1:12) {
    ti <- which(months.r == m)
    clim.mat[, m] <- rowMeans(mat.bin[, ti, drop = FALSE], na.rm = TRUE)
  }
  anom.mat <- mat.bin - clim.mat[, months.r]
  rm(mat.bin); gc()

  tvec <- seq_len(nt)
  for (k in seq_len(nbin)) {
    y <- anom.mat[k, ]
    ok <- !is.na(y)
    if (sum(ok) < 24) { anom.mat[k, ] <- NA_real_; next }
    f  <- lm(y ~ tvec, subset = ok)
    anom.mat[k, ok] <- residuals(f)
  }

  winyrs.r <- ifelse(months.r %in% c(11, 12), years.r + 1L, years.r)
  in.win   <- months.r %in% c(11, 12, 1, 2, 3)
  uy       <- sort(unique(winyrs.r[in.win]))
  win.mld.2 <- matrix(NA_real_, nrow = nbin, ncol = length(uy))
  for (k in seq_along(uy)) {
    ti <- which(winyrs.r == uy[k] & in.win)
    if (length(ti) == 0) next
    win.mld.2[, k] <- rowMeans(anom.mat[, ti, drop = FALSE], na.rm = TRUE)
  }
  rm(anom.mat); gc()

  safe_ar1 <- function(v) {
    if (any(is.na(v))) return(NA_real_)
    suppressWarnings(acf(v, lag.max = 1, plot = FALSE)$acf[2])
  }
  roll_ar1_cell <- function(x, width = 15) {
    roll_right(x, width, FUN = safe_ar1)
  }

  al.df   <- al %>% select(year, AL.sd) %>% filter(!is.na(AL.sd))
  yr.use  <- intersect(uy, al.df$year)
  x.vec   <- al.df$AL.sd[match(yr.use, al.df$year)]
  col.idx <- match(yr.use, uy)

  good.cells <- which(rowSums(!is.na(win.mld.2)) >= max(25, 0.5 * length(uy)))
  message(sprintf("Computing 15-yr rolling AR(1) + GLS at %d two-degree bins...",
                  length(good.cells)))

  ar1.mat <- matrix(NA_real_, nrow = length(good.cells), ncol = length(yr.use))
  for (k in seq_along(good.cells)) {
    a <- roll_ar1_cell(win.mld.2[good.cells[k], ])
    ar1.mat[k, ] <- a[col.idx]
  }
  rm(win.mld.2); gc()

  beta.vec <- rep(NA_real_, length(good.cells))
  pval.vec <- rep(NA_real_, length(good.cells))
  df.reg   <- data.frame(y = NA_real_, x = x.vec)
  for (k in seq_along(good.cells)) {
    y <- ar1.mat[k, ]
    if (sum(!is.na(y)) < 10) next
    df.reg$y <- y
    fit <- tryCatch(
      gls(y ~ x, data = df.reg, correlation = corAR1(form = ~ 1),
          method = "ML", na.action = na.omit),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    s <- summary(fit)$tTable
    if (nrow(s) < 2) next
    beta.vec[k] <- s[2, 1]
    pval.vec[k] <- s[2, 4]
  }

  beta.full <- rep(NA_real_, nbin); pval.full <- rep(NA_real_, nbin)
  beta.full[good.cells] <- beta.vec
  pval.full[good.cells] <- pval.vec

  mld.2deg.reg.df <- data.frame(
    lon  = bin.lon.v,
    lat  = bin.lat.v,
    beta = beta.full,
    pval = pval.full
  ) %>% filter(!is.na(beta))

  write.csv(mld.2deg.reg.df, mld.2deg.reg.cache, row.names = FALSE)
  message("Saved: ", mld.2deg.reg.cache)
}

mld.2deg.reg.df <- mld.2deg.reg.df %>%
  filter(lon >= 110, lon <= 250, lat >= 20, lat <= 66)
mld.2deg.reg.df$qval <- p.adjust(mld.2deg.reg.df$pval, method = "BH")

n.sig.raw <- sum(mld.2deg.reg.df$pval <= 0.05, na.rm = TRUE)
n.sig.fdr <- sum(mld.2deg.reg.df$qval <= 0.10, na.rm = TRUE)
message(sprintf("2-deg regression: raw p<=0.05: %d | BH-FDR q<=0.10: %d (of %d)",
                n.sig.raw, n.sig.fdr, nrow(mld.2deg.reg.df)))

mld.2deg.grid <- mld.2deg.reg.df %>%
  complete(lon = seq(111, 249, by = 2),
           lat = seq(21,  65,  by = 2))

col.lim.2deg <- max(abs(mld.2deg.reg.df$beta), na.rm = TRUE)

p.mld.2deg <- ggplot() +
  geom_raster(data = filter(mld.2deg.grid, !is.na(beta)),
              aes(x = lon, y = lat, fill = beta)) +
  geom_contour(data = filter(mld.2deg.grid, !is.na(qval)),
               aes(x = lon, y = lat, z = qval),
               breaks = 0.10, color = "black", linewidth = 0.4) +
  geom_polygon(data = mapWorld.clean,
               aes(x = long, y = lat, group = group),
               fill = "gray85", color = "gray30", linewidth = 0.25) +
  geom_path(data = al.box.df, aes(x = x, y = y),
            color = "black", linewidth = 0.7, linetype = "dashed") +
  scale_fill_gradient2(low = "steelblue4", mid = "white",
                       high = "darkorange4", midpoint = 0,
                       limits = c(-col.lim.2deg, col.lim.2deg),
                       name = "\u03b2 (AR(1) / z)") +
  # Revision: trim western boundary to 160E. Use coord_cartesian
  # (NOT coord_map) so world polygons don't get mangled and overdraw
  # the data area; matches Section 17 SST AR(1) treatment.
  coord_cartesian(xlim = c(160, 250), ylim = c(20, 66)) +
  scale_x_continuous(breaks = seq(160, 250, 20), labels = lon_label) +
  scale_y_continuous(breaks = seq(20, 60, 10),
                     labels = function(y) paste0(y, "\u00b0N")) +
  labs(title    = "2\u00b0-aggregated winter MLD AR(1) regressed on AL SLP SD (15-yr rolling)",
       subtitle = "GLS AR(1); contour = Benjamini-Hochberg FDR q \u2264 0.10",
       x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
        plot.subtitle    = element_text(size = 9))

ggsave("./Figures/MLD_AR1_AL_SLP_SD_regression_2deg.png",
       plot = p.mld.2deg, width = 9, height = 6, dpi = 300)
message("Saved: Figures/MLD_AR1_AL_SLP_SD_regression_2deg.png")

# ============================================================
# SECTION 12: Cellwise regression of MLD anomaly on AL SLP SD
# ============================================================
# Same pipeline as Section 9 but the response is the per-cell
# 15-yr right-aligned rolling MEAN of winter detrended MLD
# anomaly, NOT the rolling AR(1).

mld.anom.reg.cache <- "./Output/mld_anom_al_slp_sd_regression.csv"

if (file.exists(mld.anom.reg.cache)) {
  message("Loading cached MLD anomaly ~ AL SLP SD regression from: ",
          mld.anom.reg.cache)
  mld.anom.reg.df <- read.csv(mld.anom.reg.cache)
} else {
  message("Loading detrended winter-month MLD anomalies (full NP domain)...")
  nc.m    <- nc_open(mld.winmon.file)
  mld.w   <- ncvar_get(nc.m, "somxl030")
  lons.m  <- ncvar_get(nc.m, "nav_lon")
  lats.m  <- ncvar_get(nc.m, "nav_lat")
  time.m  <- ncvar_get(nc.m, "time_counter")
  tun.m   <- ncatt_get(nc.m, "time_counter", "units")$value
  nc_close(nc.m)

  mld.w[mld.w > 1e10] <- NA
  origin.m  <- sub(".*since ", "", tun.m)
  dates.m   <- as.Date(as.POSIXct(time.m, origin = origin.m, tz = "UTC"))
  years.m   <- as.integer(format(dates.m, "%Y"))
  months.m  <- as.integer(format(dates.m, "%m"))
  winyrs.m  <- ifelse(months.m %in% c(11, 12), years.m + 1L, years.m)
  lons.m360 <- ifelse(lons.m < 0, lons.m + 360, lons.m)

  nx <- dim(mld.w)[1]; ny <- dim(mld.w)[2]; nt <- dim(mld.w)[3]
  mat <- matrix(mld.w, nrow = nx * ny, ncol = nt)
  rm(mld.w); gc()

  uy <- sort(unique(winyrs.m))
  win.mld <- matrix(NA_real_, nrow = nx * ny, ncol = length(uy))
  for (k in seq_along(uy)) {
    ti <- which(winyrs.m == uy[k])
    win.mld[, k] <- rowMeans(mat[, ti, drop = FALSE], na.rm = TRUE)
  }
  rm(mat); gc()

  safe_mean <- function(v) {
    if (any(is.na(v))) return(NA_real_)
    mean(v)
  }
  roll_mean_cell <- function(x, width = 15) {
    roll_right(x, width, FUN = safe_mean)
  }

  al.df   <- al %>% select(year, AL.sd) %>% filter(!is.na(AL.sd))
  yr.use  <- intersect(uy, al.df$year)
  x.vec   <- al.df$AL.sd[match(yr.use, al.df$year)]
  col.idx <- match(yr.use, uy)
  message(sprintf("Regression years: %d-%d (%d years)",
                  min(yr.use), max(yr.use), length(yr.use)))

  good.cells <- which(rowSums(!is.na(win.mld)) >= max(25, 0.5 * length(uy)))
  message(sprintf("Computing cellwise 15-yr rolling MEAN at %d cells...",
                  length(good.cells)))

  rmean.mat <- matrix(NA_real_, nrow = length(good.cells), ncol = length(yr.use))
  for (k in seq_along(good.cells)) {
    a <- roll_mean_cell(win.mld[good.cells[k], ])
    rmean.mat[k, ] <- a[col.idx]
  }
  rm(win.mld); gc()

  message(sprintf("Fitting GLS AR(1) on %d-cell rolling MEAN series vs AL SLP SD...",
                  length(good.cells)))

  beta.vec <- rep(NA_real_, length(good.cells))
  pval.vec <- rep(NA_real_, length(good.cells))
  df.reg   <- data.frame(y = NA_real_, x = x.vec)

  for (k in seq_along(good.cells)) {
    y <- rmean.mat[k, ]
    if (sum(!is.na(y)) < 10) next
    df.reg$y <- y
    fit <- tryCatch(
      gls(y ~ x, data = df.reg,
          correlation = corAR1(form = ~ 1),
          method = "ML", na.action = na.omit),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    s <- summary(fit)$tTable
    if (nrow(s) < 2) next
    beta.vec[k] <- s[2, 1]
    pval.vec[k] <- s[2, 4]
  }

  beta.full <- rep(NA_real_, nx * ny)
  pval.full <- rep(NA_real_, nx * ny)
  beta.full[good.cells] <- beta.vec
  pval.full[good.cells] <- pval.vec

  mld.anom.reg.df <- data.frame(
    lon  = as.vector(lons.m360),
    lat  = as.vector(lats.m),
    beta = beta.full,
    pval = pval.full
  ) %>% filter(!is.na(beta))

  write.csv(mld.anom.reg.df, mld.anom.reg.cache, row.names = FALSE)
  message("Saved: ", mld.anom.reg.cache)
}

mld.anom.reg.df <- mld.anom.reg.df %>%
  filter(lon >= 160, lon <= 250, lat >= 20, lat <= 66)

mld.anom.reg.df$qval <- p.adjust(mld.anom.reg.df$pval, method = "BH")

n.sig.raw <- sum(mld.anom.reg.df$pval <= 0.05, na.rm = TRUE)
n.sig.fdr <- sum(mld.anom.reg.df$qval <= 0.05, na.rm = TRUE)
message(sprintf("MLD anom: raw p<=0.05: %d cells | BH-FDR q<=0.05: %d cells (of %d)",
                n.sig.raw, n.sig.fdr, nrow(mld.anom.reg.df)))

mld.anom.reg.grid <- mld.anom.reg.df %>%
  mutate(lon = round(lon / 0.5) * 0.5,
         lat = round(lat / 0.5) * 0.5) %>%
  group_by(lon, lat) %>%
  summarise(beta = mean(beta, na.rm = TRUE),
            qval = mean(qval, na.rm = TRUE),
            .groups = "drop") %>%
  complete(lon = seq(160, 250, by = 0.5),
           lat = seq(20,  66,  by = 0.5))

col.lim.anom <- max(abs(mld.anom.reg.df$beta), na.rm = TRUE)

p.mld.anom.reg <- ggplot() +
  geom_raster(data = filter(mld.anom.reg.grid, !is.na(beta)),
              aes(x = lon, y = lat, fill = beta)) +
  geom_contour(data = filter(mld.anom.reg.grid, !is.na(qval)),
               aes(x = lon, y = lat, z = qval),
               breaks = 0.05, color = "black", linewidth = 0.4) +
  geom_polygon(data = mapWorld.clean,
               aes(x = long, y = lat, group = group),
               fill = "gray85", color = "gray30", linewidth = 0.25) +
  geom_path(data = al.box.df, aes(x = x, y = y),
            color = "black", linewidth = 0.7, linetype = "dashed") +
  scale_fill_gradient2(low = "steelblue4", mid = "white",
                       high = "darkorange4", midpoint = 0,
                       limits = c(-col.lim.anom, col.lim.anom),
                       name = "\u03b2 (m / z)") +
  coord_cartesian(xlim = c(160, 250), ylim = c(20, 66)) +
  scale_x_continuous(breaks = seq(160, 250, 20), labels = lon_label) +
  scale_y_continuous(breaks = seq(20, 60, 10),
                     labels = function(y) paste0(y, "\u00b0N")) +
  labs(title    = "Winter MLD anomaly regressed on AL SLP SD (15-yr rolling windows)",
       subtitle = "GLS AR(1); contour = Benjamini-Hochberg FDR q \u2264 0.05 (Wilks 2016)",
       x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
        plot.subtitle    = element_text(size = 9))

ggsave("./Figures/MLD_anom_AL_SLP_SD_regression.png",
       plot = p.mld.anom.reg, width = 9, height = 6, dpi = 300)
message("Saved: Figures/MLD_anom_AL_SLP_SD_regression.png")

# ============================================================
# SECTION 13: 1-DEG AGGREGATED MLD anomaly regressed on AL SLP SD
# ============================================================
# Same workflow as Section 10 but the response is the per-cell
# 15-yr right-aligned rolling MEAN of winter detrended MLD anomaly.

mld.anom.1deg.cache <- "./Output/mld_anom_al_slp_sd_regression_1deg.csv"

if (file.exists(mld.anom.1deg.cache)) {
  message("Loading cached 1-deg MLD anom ~ AL SLP SD regression from: ",
          mld.anom.1deg.cache)
  mld.anom.1deg.df <- read.csv(mld.anom.1deg.cache)
} else {
  message("Loading raw MLD NC (streaming, aggregating to 1-deg) ...")
  nc.r   <- nc_open(raw.mld.file)
  lons.r <- ncvar_get(nc.r, "nav_lon")
  lats.r <- ncvar_get(nc.r, "nav_lat")
  time.r <- ncvar_get(nc.r, "time_counter")
  tun.r  <- ncatt_get(nc.r, "time_counter", "units")$value
  origin.r <- sub(".*since ", "", tun.r)
  dates.r  <- as.Date(as.POSIXct(time.r, origin = origin.r, tz = "UTC"))
  years.r  <- as.integer(format(dates.r, "%Y"))
  months.r <- as.integer(format(dates.r, "%m"))

  lons.r360 <- ifelse(as.vector(lons.r) < 0, as.vector(lons.r) + 360,
                      as.vector(lons.r))
  lats.v    <- as.vector(lats.r)

  in.domain <- lons.r360 >= 110 & lons.r360 <= 250 &
               lats.v    >= 20  & lats.v    <= 66
  bin.lon <- floor(lons.r360) + 0.5
  bin.lat <- floor(lats.v)    + 0.5
  bin.key <- ifelse(in.domain, paste(bin.lon, bin.lat, sep = "_"), NA)

  uniq.keys <- sort(unique(stats::na.omit(bin.key)))
  bin.idx   <- match(bin.key, uniq.keys)
  nbin      <- length(uniq.keys)

  nx <- dim(lons.r)[1]; ny <- dim(lons.r)[2]; nt <- length(time.r)
  bin.coords <- do.call(rbind, strsplit(uniq.keys, "_"))
  bin.lon.v  <- as.numeric(bin.coords[, 1])
  bin.lat.v  <- as.numeric(bin.coords[, 2])

  chunk.size <- 120
  starts     <- seq(1, nt, by = chunk.size)
  mat.bin    <- matrix(NA_real_, nrow = nbin, ncol = nt)

  for (s in starts) {
    n.read <- min(chunk.size, nt - s + 1)
    cat(sprintf("  chunk %d-%d / %d\n", s, s + n.read - 1, nt))
    chunk <- ncvar_get(nc.r, "somxl030",
                       start = c(1, 1, s), count = c(-1, -1, n.read))
    chunk[chunk > 1e10] <- NA
    chunk.mat <- matrix(chunk, nrow = nx * ny, ncol = n.read)
    rm(chunk)
    valid <- !is.na(bin.idx)
    for (tt in seq_len(n.read)) {
      v  <- chunk.mat[, tt]
      ok <- valid & !is.na(v)
      if (!any(ok)) next
      sums   <- tapply(v[ok], bin.idx[ok], sum)
      counts <- tapply(v[ok], bin.idx[ok], length)
      keys.t <- as.integer(names(sums))
      mat.bin[keys.t, s + tt - 1] <- sums / counts
    }
    rm(chunk.mat); gc()
  }
  nc_close(nc.r)

  message("Computing climatology, anomalies, detrending, winter means per 1-deg cell...")
  clim.mat <- matrix(NA_real_, nrow = nbin, ncol = 12)
  for (m in 1:12) {
    ti <- which(months.r == m)
    clim.mat[, m] <- rowMeans(mat.bin[, ti, drop = FALSE], na.rm = TRUE)
  }
  anom.mat <- mat.bin - clim.mat[, months.r]
  rm(mat.bin); gc()

  tvec <- seq_len(nt)
  for (k in seq_len(nbin)) {
    y <- anom.mat[k, ]
    ok <- !is.na(y)
    if (sum(ok) < 24) { anom.mat[k, ] <- NA_real_; next }
    f  <- lm(y ~ tvec, subset = ok)
    anom.mat[k, ok] <- residuals(f)
  }

  winyrs.r <- ifelse(months.r %in% c(11, 12), years.r + 1L, years.r)
  in.win   <- months.r %in% c(11, 12, 1, 2, 3)
  uy       <- sort(unique(winyrs.r[in.win]))
  win.mld.1 <- matrix(NA_real_, nrow = nbin, ncol = length(uy))
  for (k in seq_along(uy)) {
    ti <- which(winyrs.r == uy[k] & in.win)
    if (length(ti) == 0) next
    win.mld.1[, k] <- rowMeans(anom.mat[, ti, drop = FALSE], na.rm = TRUE)
  }
  rm(anom.mat); gc()

  safe_mean <- function(v) {
    if (any(is.na(v))) return(NA_real_)
    mean(v)
  }
  roll_mean_cell <- function(x, width = 15) {
    roll_right(x, width, FUN = safe_mean)
  }

  al.df   <- al %>% select(year, AL.sd) %>% filter(!is.na(AL.sd))
  yr.use  <- intersect(uy, al.df$year)
  x.vec   <- al.df$AL.sd[match(yr.use, al.df$year)]
  col.idx <- match(yr.use, uy)

  good.cells <- which(rowSums(!is.na(win.mld.1)) >= max(25, 0.5 * length(uy)))
  message(sprintf("Computing 15-yr rolling MEAN + GLS at %d one-degree bins...",
                  length(good.cells)))

  rmean.mat <- matrix(NA_real_, nrow = length(good.cells), ncol = length(yr.use))
  for (k in seq_along(good.cells)) {
    a <- roll_mean_cell(win.mld.1[good.cells[k], ])
    rmean.mat[k, ] <- a[col.idx]
  }
  rm(win.mld.1); gc()

  beta.vec <- rep(NA_real_, length(good.cells))
  pval.vec <- rep(NA_real_, length(good.cells))
  df.reg   <- data.frame(y = NA_real_, x = x.vec)
  for (k in seq_along(good.cells)) {
    y <- rmean.mat[k, ]
    if (sum(!is.na(y)) < 10) next
    df.reg$y <- y
    fit <- tryCatch(
      gls(y ~ x, data = df.reg, correlation = corAR1(form = ~ 1),
          method = "ML", na.action = na.omit),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    s <- summary(fit)$tTable
    if (nrow(s) < 2) next
    beta.vec[k] <- s[2, 1]
    pval.vec[k] <- s[2, 4]
  }

  beta.full <- rep(NA_real_, nbin); pval.full <- rep(NA_real_, nbin)
  beta.full[good.cells] <- beta.vec
  pval.full[good.cells] <- pval.vec

  mld.anom.1deg.df <- data.frame(
    lon  = bin.lon.v,
    lat  = bin.lat.v,
    beta = beta.full,
    pval = pval.full
  ) %>% filter(!is.na(beta))

  write.csv(mld.anom.1deg.df, mld.anom.1deg.cache, row.names = FALSE)
  message("Saved: ", mld.anom.1deg.cache)
}

mld.anom.1deg.df <- mld.anom.1deg.df %>%
  filter(lon >= 160, lon <= 250, lat >= 20, lat <= 66)
mld.anom.1deg.df$qval <- p.adjust(mld.anom.1deg.df$pval, method = "BH")

n.sig.raw <- sum(mld.anom.1deg.df$pval <= 0.05, na.rm = TRUE)
n.sig.fdr <- sum(mld.anom.1deg.df$qval <= 0.10, na.rm = TRUE)
message(sprintf("1-deg MLD anom: raw p<=0.05: %d | BH-FDR q<=0.10: %d (of %d)",
                n.sig.raw, n.sig.fdr, nrow(mld.anom.1deg.df)))

mld.anom.1deg.grid <- mld.anom.1deg.df %>%
  complete(lon = seq(160.5, 249.5, by = 1),
           lat = seq(20.5,  65.5,  by = 1))

col.lim.anom.1 <- max(abs(mld.anom.1deg.df$beta), na.rm = TRUE)

p.mld.anom.1deg <- ggplot() +
  geom_raster(data = filter(mld.anom.1deg.grid, !is.na(beta)),
              aes(x = lon, y = lat, fill = beta)) +
  geom_contour(data = filter(mld.anom.1deg.grid, !is.na(qval)),
               aes(x = lon, y = lat, z = qval),
               breaks = 0.10, color = "black", linewidth = 0.4) +
  geom_polygon(data = mapWorld.clean,
               aes(x = long, y = lat, group = group),
               fill = "gray85", color = "gray30", linewidth = 0.25) +
  geom_path(data = al.box.df, aes(x = x, y = y),
            color = "black", linewidth = 0.7, linetype = "dashed") +
  scale_fill_gradient2(low = "steelblue4", mid = "white",
                       high = "darkorange4", midpoint = 0,
                       limits = c(-col.lim.anom.1, col.lim.anom.1),
                       name = "\u03b2 (m / z)") +
  coord_cartesian(xlim = c(160, 250), ylim = c(20, 66)) +
  scale_x_continuous(breaks = seq(160, 250, 20), labels = lon_label) +
  scale_y_continuous(breaks = seq(20, 60, 10),
                     labels = function(y) paste0(y, "\u00b0N")) +
  labs(title    = "1\u00b0-aggregated winter MLD anomaly regressed on AL SLP SD (15-yr rolling)",
       subtitle = "GLS AR(1); contour = Benjamini-Hochberg FDR q \u2264 0.10",
       x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
        plot.subtitle    = element_text(size = 9))

ggsave("./Figures/MLD_anom_AL_SLP_SD_regression_1deg.png",
       plot = p.mld.anom.1deg, width = 9, height = 6, dpi = 300)
message("Saved: Figures/MLD_anom_AL_SLP_SD_regression_1deg.png")

# ============================================================
# SECTION 14: 2-DEG AGGREGATED MLD anomaly regressed on AL SLP SD
# ============================================================
# Identical pipeline to Section 13 but with MLD averaged into
# 2 deg x 2 deg spatial blocks.

mld.anom.2deg.cache <- "./Output/mld_anom_al_slp_sd_regression_2deg.csv"

if (file.exists(mld.anom.2deg.cache)) {
  message("Loading cached 2-deg MLD anom ~ AL SLP SD regression from: ",
          mld.anom.2deg.cache)
  mld.anom.2deg.df <- read.csv(mld.anom.2deg.cache)
} else {
  message("Loading raw MLD NC (streaming, aggregating to 2-deg) ...")
  nc.r   <- nc_open(raw.mld.file)
  lons.r <- ncvar_get(nc.r, "nav_lon")
  lats.r <- ncvar_get(nc.r, "nav_lat")
  time.r <- ncvar_get(nc.r, "time_counter")
  tun.r  <- ncatt_get(nc.r, "time_counter", "units")$value
  origin.r <- sub(".*since ", "", tun.r)
  dates.r  <- as.Date(as.POSIXct(time.r, origin = origin.r, tz = "UTC"))
  years.r  <- as.integer(format(dates.r, "%Y"))
  months.r <- as.integer(format(dates.r, "%m"))

  lons.r360 <- ifelse(as.vector(lons.r) < 0, as.vector(lons.r) + 360,
                      as.vector(lons.r))
  lats.v    <- as.vector(lats.r)

  in.domain <- lons.r360 >= 110 & lons.r360 <= 250 &
               lats.v    >= 20  & lats.v    <= 66
  bin.lon <- floor(lons.r360 / 2) * 2 + 1
  bin.lat <- floor(lats.v    / 2) * 2 + 1
  bin.key <- ifelse(in.domain, paste(bin.lon, bin.lat, sep = "_"), NA)

  uniq.keys <- sort(unique(stats::na.omit(bin.key)))
  bin.idx   <- match(bin.key, uniq.keys)
  nbin      <- length(uniq.keys)

  nx <- dim(lons.r)[1]; ny <- dim(lons.r)[2]; nt <- length(time.r)
  bin.coords <- do.call(rbind, strsplit(uniq.keys, "_"))
  bin.lon.v  <- as.numeric(bin.coords[, 1])
  bin.lat.v  <- as.numeric(bin.coords[, 2])

  chunk.size <- 120
  starts     <- seq(1, nt, by = chunk.size)
  mat.bin    <- matrix(NA_real_, nrow = nbin, ncol = nt)

  for (s in starts) {
    n.read <- min(chunk.size, nt - s + 1)
    cat(sprintf("  chunk %d-%d / %d\n", s, s + n.read - 1, nt))
    chunk <- ncvar_get(nc.r, "somxl030",
                       start = c(1, 1, s), count = c(-1, -1, n.read))
    chunk[chunk > 1e10] <- NA
    chunk.mat <- matrix(chunk, nrow = nx * ny, ncol = n.read)
    rm(chunk)
    valid <- !is.na(bin.idx)
    for (tt in seq_len(n.read)) {
      v  <- chunk.mat[, tt]
      ok <- valid & !is.na(v)
      if (!any(ok)) next
      sums   <- tapply(v[ok], bin.idx[ok], sum)
      counts <- tapply(v[ok], bin.idx[ok], length)
      keys.t <- as.integer(names(sums))
      mat.bin[keys.t, s + tt - 1] <- sums / counts
    }
    rm(chunk.mat); gc()
  }
  nc_close(nc.r)

  message("Computing climatology, anomalies, detrending, winter means per 2-deg cell...")
  clim.mat <- matrix(NA_real_, nrow = nbin, ncol = 12)
  for (m in 1:12) {
    ti <- which(months.r == m)
    clim.mat[, m] <- rowMeans(mat.bin[, ti, drop = FALSE], na.rm = TRUE)
  }
  anom.mat <- mat.bin - clim.mat[, months.r]
  rm(mat.bin); gc()

  tvec <- seq_len(nt)
  for (k in seq_len(nbin)) {
    y <- anom.mat[k, ]
    ok <- !is.na(y)
    if (sum(ok) < 24) { anom.mat[k, ] <- NA_real_; next }
    f  <- lm(y ~ tvec, subset = ok)
    anom.mat[k, ok] <- residuals(f)
  }

  winyrs.r <- ifelse(months.r %in% c(11, 12), years.r + 1L, years.r)
  in.win   <- months.r %in% c(11, 12, 1, 2, 3)
  uy       <- sort(unique(winyrs.r[in.win]))
  win.mld.2 <- matrix(NA_real_, nrow = nbin, ncol = length(uy))
  for (k in seq_along(uy)) {
    ti <- which(winyrs.r == uy[k] & in.win)
    if (length(ti) == 0) next
    win.mld.2[, k] <- rowMeans(anom.mat[, ti, drop = FALSE], na.rm = TRUE)
  }
  rm(anom.mat); gc()

  safe_mean <- function(v) {
    if (any(is.na(v))) return(NA_real_)
    mean(v)
  }
  roll_mean_cell <- function(x, width = 15) {
    roll_right(x, width, FUN = safe_mean)
  }

  al.df   <- al %>% select(year, AL.sd) %>% filter(!is.na(AL.sd))
  yr.use  <- intersect(uy, al.df$year)
  x.vec   <- al.df$AL.sd[match(yr.use, al.df$year)]
  col.idx <- match(yr.use, uy)

  good.cells <- which(rowSums(!is.na(win.mld.2)) >= max(25, 0.5 * length(uy)))
  message(sprintf("Computing 15-yr rolling MEAN + GLS at %d two-degree bins...",
                  length(good.cells)))

  rmean.mat <- matrix(NA_real_, nrow = length(good.cells), ncol = length(yr.use))
  for (k in seq_along(good.cells)) {
    a <- roll_mean_cell(win.mld.2[good.cells[k], ])
    rmean.mat[k, ] <- a[col.idx]
  }
  rm(win.mld.2); gc()

  beta.vec <- rep(NA_real_, length(good.cells))
  pval.vec <- rep(NA_real_, length(good.cells))
  df.reg   <- data.frame(y = NA_real_, x = x.vec)
  for (k in seq_along(good.cells)) {
    y <- rmean.mat[k, ]
    if (sum(!is.na(y)) < 10) next
    df.reg$y <- y
    fit <- tryCatch(
      gls(y ~ x, data = df.reg, correlation = corAR1(form = ~ 1),
          method = "ML", na.action = na.omit),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    s <- summary(fit)$tTable
    if (nrow(s) < 2) next
    beta.vec[k] <- s[2, 1]
    pval.vec[k] <- s[2, 4]
  }

  beta.full <- rep(NA_real_, nbin); pval.full <- rep(NA_real_, nbin)
  beta.full[good.cells] <- beta.vec
  pval.full[good.cells] <- pval.vec

  mld.anom.2deg.df <- data.frame(
    lon  = bin.lon.v,
    lat  = bin.lat.v,
    beta = beta.full,
    pval = pval.full
  ) %>% filter(!is.na(beta))

  write.csv(mld.anom.2deg.df, mld.anom.2deg.cache, row.names = FALSE)
  message("Saved: ", mld.anom.2deg.cache)
}

mld.anom.2deg.df <- mld.anom.2deg.df %>%
  filter(lon >= 160, lon <= 250, lat >= 20, lat <= 66)
mld.anom.2deg.df$qval <- p.adjust(mld.anom.2deg.df$pval, method = "BH")

n.sig.raw <- sum(mld.anom.2deg.df$pval <= 0.05, na.rm = TRUE)
n.sig.fdr <- sum(mld.anom.2deg.df$qval <= 0.10, na.rm = TRUE)
message(sprintf("2-deg MLD anom: raw p<=0.05: %d | BH-FDR q<=0.10: %d (of %d)",
                n.sig.raw, n.sig.fdr, nrow(mld.anom.2deg.df)))

mld.anom.2deg.grid <- mld.anom.2deg.df %>%
  complete(lon = seq(161, 249, by = 2),
           lat = seq(21,  65,  by = 2))

col.lim.anom.2 <- max(abs(mld.anom.2deg.df$beta), na.rm = TRUE)

p.mld.anom.2deg <- ggplot() +
  geom_raster(data = filter(mld.anom.2deg.grid, !is.na(beta)),
              aes(x = lon, y = lat, fill = beta)) +
  geom_contour(data = filter(mld.anom.2deg.grid, !is.na(qval)),
               aes(x = lon, y = lat, z = qval),
               breaks = 0.10, color = "black", linewidth = 0.4) +
  geom_polygon(data = mapWorld.clean,
               aes(x = long, y = lat, group = group),
               fill = "gray85", color = "gray30", linewidth = 0.25) +
  geom_path(data = al.box.df, aes(x = x, y = y),
            color = "black", linewidth = 0.7, linetype = "dashed") +
  scale_fill_gradient2(low = "steelblue4", mid = "white",
                       high = "darkorange4", midpoint = 0,
                       limits = c(-col.lim.anom.2, col.lim.anom.2),
                       name = "\u03b2 (m / z)") +
  coord_cartesian(xlim = c(160, 250), ylim = c(20, 66)) +
  scale_x_continuous(breaks = seq(160, 250, 20), labels = lon_label) +
  scale_y_continuous(breaks = seq(20, 60, 10),
                     labels = function(y) paste0(y, "\u00b0N")) +
  labs(title    = "2\u00b0-aggregated winter MLD anomaly regressed on AL SLP SD (15-yr rolling)",
       subtitle = "GLS AR(1); contour = Benjamini-Hochberg FDR q \u2264 0.10",
       x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
        plot.subtitle    = element_text(size = 9))

ggsave("./Figures/MLD_anom_AL_SLP_SD_regression_2deg.png",
       plot = p.mld.anom.2deg, width = 9, height = 6, dpi = 300)
message("Saved: Figures/MLD_anom_AL_SLP_SD_regression_2deg.png")

# ============================================================
# SECTION 15: Cellwise CORRELATION of MLD AR(1) with AL SLP SD
# ============================================================
# Same inputs as Section 9 (native-resolution winter detrended MLD
# anomaly; AL SLP SD 15-yr rolling z-scored) but stores Pearson r and
# per-cell p-values from the Modified Chelton (Pyper & Peterman 1998)
# effective-sample-size adjustment, then BH-FDR control.

mld.ar1.cor.cache <- "./Output/mld_ar1_al_slp_sd_correlation_chelton.csv"

if (file.exists(mld.ar1.cor.cache)) {
  message("Loading cached MLD AR(1) ~ AL SLP SD correlation from: ",
          mld.ar1.cor.cache)
  mld.ar1.cor.df <- read.csv(mld.ar1.cor.cache)
} else {
  message("Loading detrended winter-month MLD anomalies for correlation map...")
  nc.m    <- nc_open(mld.winmon.file)
  mld.w   <- ncvar_get(nc.m, "somxl030")
  lons.m  <- ncvar_get(nc.m, "nav_lon")
  lats.m  <- ncvar_get(nc.m, "nav_lat")
  time.m  <- ncvar_get(nc.m, "time_counter")
  tun.m   <- ncatt_get(nc.m, "time_counter", "units")$value
  nc_close(nc.m)

  mld.w[mld.w > 1e10] <- NA
  origin.m  <- sub(".*since ", "", tun.m)
  dates.m   <- as.Date(as.POSIXct(time.m, origin = origin.m, tz = "UTC"))
  years.m   <- as.integer(format(dates.m, "%Y"))
  months.m  <- as.integer(format(dates.m, "%m"))
  winyrs.m  <- ifelse(months.m %in% c(11, 12), years.m + 1L, years.m)
  lons.m360 <- ifelse(lons.m < 0, lons.m + 360, lons.m)

  nx <- dim(mld.w)[1]; ny <- dim(mld.w)[2]; nt <- dim(mld.w)[3]
  mat <- matrix(mld.w, nrow = nx * ny, ncol = nt)
  rm(mld.w); gc()

  uy <- sort(unique(winyrs.m))
  win.mld <- matrix(NA_real_, nrow = nx * ny, ncol = length(uy))
  for (k in seq_along(uy)) {
    ti <- which(winyrs.m == uy[k])
    win.mld[, k] <- rowMeans(mat[, ti, drop = FALSE], na.rm = TRUE)
  }
  rm(mat); gc()

  safe_ar1 <- function(v) {
    if (any(is.na(v))) return(NA_real_)
    suppressWarnings(acf(v, lag.max = 1, plot = FALSE)$acf[2])
  }
  roll_ar1_cell <- function(x, width = 15) {
    roll_right(x, width, FUN = safe_ar1)
  }

  al.df   <- al %>% select(year, AL.sd) %>% filter(!is.na(AL.sd))
  yr.use  <- intersect(uy, al.df$year)
  x.vec   <- al.df$AL.sd[match(yr.use, al.df$year)]
  col.idx <- match(yr.use, uy)

  # Two-sided Modified Chelton test: uses existing chelton_test() helper
  # (Section 5) for n.eff and t-stat, then converts upper-tail one-sided
  # pval to two-sided so negative correlations are scored symmetrically.
  chelton_pval_two_sided <- function(x, y) {
    ct <- tryCatch(chelton_test(x, y), error = function(e) NULL)
    if (is.null(ct) || !is.finite(ct$t.obs) || !is.finite(ct$df)) {
      return(c(r = NA_real_, p = NA_real_))
    }
    p2 <- 2 * pt(-abs(ct$t.obs), df = ct$df)
    c(r = ct$r.obs, p = p2)
  }

  good.cells <- which(rowSums(!is.na(win.mld)) >= max(25, 0.5 * length(uy)))
  message(sprintf("Computing cellwise r (Modified Chelton) at %d cells...",
                  length(good.cells)))

  r.vec   <- rep(NA_real_, length(good.cells))
  p.vec   <- rep(NA_real_, length(good.cells))
  for (k in seq_along(good.cells)) {
    a <- roll_ar1_cell(win.mld[good.cells[k], ])
    y <- a[col.idx]
    ok <- !is.na(y) & !is.na(x.vec)
    if (sum(ok) < 10) next
    rp <- chelton_pval_two_sided(x.vec[ok], y[ok])
    r.vec[k] <- rp["r"]
    p.vec[k] <- rp["p"]
  }
  rm(win.mld); gc()

  r.full <- rep(NA_real_, nx * ny); p.full <- rep(NA_real_, nx * ny)
  r.full[good.cells] <- r.vec
  p.full[good.cells] <- p.vec

  mld.ar1.cor.df <- data.frame(
    lon  = as.vector(lons.m360),
    lat  = as.vector(lats.m),
    r    = r.full,
    pval = p.full
  ) %>% filter(!is.na(r))

  write.csv(mld.ar1.cor.df, mld.ar1.cor.cache, row.names = FALSE)
  message("Saved: ", mld.ar1.cor.cache)
}

mld.ar1.cor.df <- mld.ar1.cor.df %>%
  filter(lon >= 110, lon <= 250, lat >= 20, lat <= 66)
mld.ar1.cor.df$qval <- p.adjust(mld.ar1.cor.df$pval, method = "BH")

n.sig.raw <- sum(mld.ar1.cor.df$pval <= 0.05, na.rm = TRUE)
n.sig.fdr <- sum(mld.ar1.cor.df$qval <= 0.05, na.rm = TRUE)
message(sprintf("Correlation (Modified Chelton): raw p<=0.05: %d | BH-FDR q<=0.05: %d (of %d)",
                n.sig.raw, n.sig.fdr, nrow(mld.ar1.cor.df)))

mld.ar1.cor.grid <- mld.ar1.cor.df %>%
  mutate(lon = round(lon / 0.5) * 0.5,
         lat = round(lat / 0.5) * 0.5) %>%
  group_by(lon, lat) %>%
  summarise(r = mean(r, na.rm = TRUE),
            qval = mean(qval, na.rm = TRUE),
            .groups = "drop") %>%
  complete(lon = seq(110, 250, by = 0.5),
           lat = seq(20,  66,  by = 0.5))

p.mld.ar1.cor <- ggplot() +
  geom_raster(data = filter(mld.ar1.cor.grid, !is.na(r)),
              aes(x = lon, y = lat, fill = r)) +
  geom_contour(data = filter(mld.ar1.cor.grid, !is.na(qval)),
               aes(x = lon, y = lat, z = qval),
               breaks = 0.05, color = "black", linewidth = 0.4) +
  geom_polygon(data = mapWorld.clean,
               aes(x = long, y = lat, group = group),
               fill = "gray85", color = "gray30", linewidth = 0.25) +
  geom_path(data = al.box.df, aes(x = x, y = y),
            color = "black", linewidth = 0.7, linetype = "dashed") +
  scale_fill_gradient2(low = "steelblue4", mid = "white",
                       high = "darkorange4", midpoint = 0,
                       limits = c(-1, 1), name = "r") +
  coord_rect(xlim = c(110, 250), ylim = c(20, 66)) +
  scale_x_continuous(breaks = seq(120, 250, 30), labels = lon_label) +
  scale_y_continuous(breaks = seq(20, 60, 10),
                     labels = function(y) paste0(y, "\u00b0N")) +
  labs(title    = "Cellwise correlation: winter MLD AR(1) vs AL SLP SD (15-yr rolling)",
       subtitle = "Pearson r; Modified Chelton p-values with BH-FDR contour at q \u2264 0.05",
       x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
        plot.subtitle    = element_text(size = 9))

ggsave("./Figures/MLD_AR1_AL_SLP_SD_correlation.png",
       plot = p.mld.ar1.cor, width = 9, height = 6, dpi = 300)
message("Saved: Figures/MLD_AR1_AL_SLP_SD_correlation.png")

# ============================================================
# SECTION 16: ERA-DIFFERENCE MAPS — SST AR(1), MLD AR(1), MLD mean
# ============================================================
# Three-panel cellwise map of era 2 minus era 1 for:
#   1. SST AR(1)   (winter Nov-Mar detrended anomalies)
#   2. MLD AR(1)   (winter Nov-Mar detrended anomalies)
#   3. MLD mean    (era mean of winter detrended MLD anomalies, m)
# Era 1: 1989-2006 (18 winters); Era 2: 2007-2024 (18 winters).
# Ported from ORAS5_MLD_summary.R.

era1.yrs <- 1989:2006
era2.yrs <- 2007:2024
stopifnot(length(era1.yrs) == 18, length(era2.yrs) == 18)

sst.src         <- "./Data/era5_sst_NP_1950_2026.nc"
sst.winmon.file <- "./Data/era5_sst_NP_detr_anom_winmon.nc"
cdo             <- "cdo"

if (!file.exists(sst.winmon.file)) {
  message("CDO: building ERA5 SST detrended winter-month anomalies...")
  system(paste(
    cdo, "selmon,11,12,1,2,3 -detrend -ymonsub", sst.src,
    paste0("-ymonmean ", sst.src),
    sst.winmon.file
  ))
}

compute_era_ar1 <- function(win.mat, all.yrs, era.yrs, min.n = 10) {
  idx <- which(all.yrs %in% era.yrs)
  apply(win.mat[, idx, drop = FALSE], 1, function(v) {
    v <- v[!is.na(v)]
    if (length(v) < min.n) return(NA_real_)
    tryCatch(acf(v, lag.max = 1, plot = FALSE)$acf[2],
             error = function(e) NA_real_)
  })
}
compute_era_mean <- function(win.mat, all.yrs, era.yrs, min.n = 10) {
  idx <- which(all.yrs %in% era.yrs)
  apply(win.mat[, idx, drop = FALSE], 1, function(v) {
    v <- v[!is.na(v)]
    if (length(v) < min.n) return(NA_real_)
    mean(v)
  })
}

era.diff.cache <- "./Output/era_diff_sst_ar1_mld_ar1_mld_mean.csv"

if (file.exists(era.diff.cache)) {
  message("Loading cached era-difference maps: ", era.diff.cache)
  era.diff <- read.csv(era.diff.cache)
} else {
  # --- SST ---
  message("Loading ERA5 SST detrended winter anomalies...")
  nc.s      <- nc_open(sst.winmon.file)
  sst.w     <- ncvar_get(nc.s, "sst")
  lons.s    <- ncvar_get(nc.s, "longitude")
  lats.s    <- ncvar_get(nc.s, "latitude")
  all.names <- c(names(nc.s$var), names(nc.s$dim))
  time.var  <- intersect(c("valid_time", "time"), all.names)[1]
  time.s    <- ncvar_get(nc.s, time.var)
  tun.s     <- ncatt_get(nc.s, time.var, "units")$value
  nc_close(nc.s)

  origin.s   <- sub(".*since ", "", tun.s)
  dates.s    <- as.Date(as.POSIXct(time.s, origin = origin.s, tz = "UTC"))
  years.s    <- as.integer(format(dates.s, "%Y"))
  months.s   <- as.integer(format(dates.s, "%m"))
  winyears.s <- ifelse(months.s %in% c(11, 12), years.s + 1L, years.s)
  lons.s360  <- ifelse(lons.s < 0, lons.s + 360, lons.s)

  lon.idx.s <- which(lons.s360 >= 110 & lons.s360 <= 250)
  lat.idx.s <- which(lats.s   >= 20  & lats.s   <= 66)
  sst.w     <- sst.w[lon.idx.s, lat.idx.s, ]
  lons.s360 <- lons.s360[lon.idx.s]
  lats.s    <- lats.s[lat.idx.s]

  stopifnot(all(era1.yrs %in% winyears.s), all(era2.yrs %in% winyears.s))

  nlon.s <- length(lons.s360); nlat.s <- length(lats.s)
  sst.mat <- matrix(sst.w, nrow = nlon.s * nlat.s, ncol = dim(sst.w)[3])
  rm(sst.w); gc()

  all.wyrs.s <- sort(unique(winyears.s))
  sst.win    <- matrix(NA_real_, nrow = nlon.s * nlat.s,
                       ncol = length(all.wyrs.s))
  for (k in seq_along(all.wyrs.s)) {
    ti <- which(winyears.s == all.wyrs.s[k])
    sst.win[, k] <- rowMeans(sst.mat[, ti, drop = FALSE], na.rm = TRUE)
  }
  rm(sst.mat); gc()

  sst.ar1.diff <- compute_era_ar1(sst.win, all.wyrs.s, era2.yrs) -
                  compute_era_ar1(sst.win, all.wyrs.s, era1.yrs)
  rm(sst.win); gc()

  sst.df <- expand.grid(lon = lons.s360, lat = lats.s) %>%
    mutate(diff = sst.ar1.diff, variable = "SST_AR1") %>%
    filter(!is.na(diff))

  # --- MLD (AR(1) and mean) ---
  message("Loading ORAS5 MLD detrended winter anomalies...")
  nc.m   <- nc_open(mld.winmon.file)
  mld.w  <- ncvar_get(nc.m, "somxl030")
  lons.m <- ncvar_get(nc.m, "nav_lon")
  lats.m <- ncvar_get(nc.m, "nav_lat")
  time.m <- ncvar_get(nc.m, "time_counter")
  tun.m  <- ncatt_get(nc.m, "time_counter", "units")$value
  nc_close(nc.m)

  mld.w[mld.w > 1e10] <- NA
  origin.m   <- sub(".*since ", "", tun.m)
  dates.m    <- as.Date(as.POSIXct(time.m, origin = origin.m, tz = "UTC"))
  years.m    <- as.integer(format(dates.m, "%Y"))
  months.m   <- as.integer(format(dates.m, "%m"))
  winyears.m <- ifelse(months.m %in% c(11, 12), years.m + 1L, years.m)
  lons.m360  <- ifelse(lons.m < 0, lons.m + 360, lons.m)

  nx.m <- dim(mld.w)[1]; ny.m <- dim(mld.w)[2]; nt.m <- dim(mld.w)[3]
  np.mask.m <- as.vector(lons.m360 >= 110 & lons.m360 <= 250 &
                         lats.m    >= 20  & lats.m    <= 66)
  mld.mat   <- matrix(mld.w, nrow = nx.m * ny.m, ncol = nt.m)
  good.m    <- which(np.mask.m & rowSums(!is.na(mld.mat)) > nt.m * 0.5)
  rm(mld.w); gc()

  all.wyrs.m <- sort(unique(winyears.m))
  mld.win    <- matrix(NA_real_, nrow = length(good.m),
                       ncol = length(all.wyrs.m))
  for (k in seq_along(all.wyrs.m)) {
    ti <- which(winyears.m == all.wyrs.m[k])
    mld.win[, k] <- rowMeans(mld.mat[good.m, ti, drop = FALSE], na.rm = TRUE)
  }
  rm(mld.mat); gc()

  mld.ar1.diff  <- compute_era_ar1(mld.win,  all.wyrs.m, era2.yrs) -
                   compute_era_ar1(mld.win,  all.wyrs.m, era1.yrs)
  mld.mean.diff <- compute_era_mean(mld.win, all.wyrs.m, era2.yrs) -
                   compute_era_mean(mld.win, all.wyrs.m, era1.yrs)
  rm(mld.win); gc()

  ar1.full  <- rep(NA_real_, nx.m * ny.m)
  mean.full <- rep(NA_real_, nx.m * ny.m)
  ar1.full[good.m]  <- mld.ar1.diff
  mean.full[good.m] <- mld.mean.diff

  mld.ar1.df <- data.frame(
    lon      = as.vector(lons.m360),
    lat      = as.vector(lats.m),
    diff     = ar1.full,
    variable = "MLD_AR1"
  ) %>% filter(!is.na(diff), lon >= 110, lon <= 250, lat >= 20, lat <= 66)

  mld.mean.df <- data.frame(
    lon      = as.vector(lons.m360),
    lat      = as.vector(lats.m),
    diff     = mean.full,
    variable = "MLD_MEAN"
  ) %>% filter(!is.na(diff), lon >= 110, lon <= 250, lat >= 20, lat <= 66)

  era.diff <- bind_rows(sst.df, mld.ar1.df, mld.mean.df)
  write.csv(era.diff, era.diff.cache, row.names = FALSE)
  message("Saved: ", era.diff.cache)
}

# Plot domain: N. Pacific 160-250E, 20-66N (western edge trimmed)
era.plot.sst <- era.diff %>% filter(variable == "SST_AR1", lon >= 160)
era.plot.mar <- era.diff %>% filter(variable == "MLD_AR1", lon >= 160)
era.plot.mme <- era.diff %>% filter(variable == "MLD_MEAN", lon >= 160)

goa.line.df <- data.frame(lon = c(goa.x, goa.x[1]),
                          lat = c(goa.y, goa.y[1]),
                          grp = "GOA")
ebs.line.df <- data.frame(lon = c(ebs.x, ebs.x[1]),
                          lat = c(ebs.y, ebs.y[1]),
                          grp = "EBS")
message("GOA poly range: lon ", paste(range(goa.line.df$lon), collapse = "-"),
        "  lat ", paste(range(goa.line.df$lat), collapse = "-"))
message("EBS poly range: lon ", paste(range(ebs.line.df$lon), collapse = "-"),
        "  lat ", paste(range(ebs.line.df$lat), collapse = "-"))

col.sst <- max(abs(era.plot.sst$diff), na.rm = TRUE)
col.mar <- max(abs(era.plot.mar$diff), na.rm = TRUE)
col.mme <- max(abs(era.plot.mme$diff), na.rm = TRUE)

make_era_panel <- function(df, col.lim, title.label, legend.label) {
  ggplot() +
    geom_point(data = df, aes(x = lon, y = lat, color = diff),
               shape = 15, size = 0.3) +
    geom_polygon(data = mapWorld.clean,
                 aes(x = long, y = lat, group = group),
                 fill = "gray85", color = "gray30", linewidth = 0.25) +
    scale_color_gradient2(low = "steelblue4", mid = "white",
                          high = "darkorange4", midpoint = 0,
                          limits = c(-col.lim, col.lim),
                          name = legend.label) +
    geom_path(data = goa.line.df,
              aes(x = lon, y = lat),
              color = "black", linewidth = 1.0,
              inherit.aes = FALSE) +
    geom_path(data = ebs.line.df,
              aes(x = lon, y = lat),
              color = "black", linewidth = 1.0,
              inherit.aes = FALSE) +
    coord_cartesian(xlim = c(160, 250), ylim = c(20, 66)) +
    scale_x_continuous(breaks = seq(160, 250, 20), labels = lon_label) +
    scale_y_continuous(breaks = seq(20, 60, 10),
                       labels = function(y) paste0(y, "\u00b0N")) +
    labs(title = title.label, x = NULL, y = NULL) +
    theme_bw(base_size = 10) +
    theme(plot.title      = element_text(hjust = 0.5, size = 10),
          legend.position = "right",
          panel.grid.minor = element_blank())
}

p.era.sst <- make_era_panel(era.plot.sst, col.sst,
                            "\u0394 SST AR(1)",  "\u0394AR(1)")
p.era.mar <- make_era_panel(era.plot.mar, col.mar,
                            "\u0394 MLD AR(1)",  "\u0394AR(1)")
p.era.mme <- make_era_panel(era.plot.mme, col.mme,
                            "\u0394 MLD mean",   "\u0394MLD (m)")

p.era3 <- (p.era.sst | p.era.mar | p.era.mme) +
  plot_annotation(
    title    = "Era differences (era 2 \u2212 era 1)",
    subtitle = paste0("Era 1: 1989\u20132006 (n = 18)  |  ",
                      "Era 2: 2007\u20132024 (n = 18)  |  ",
                      "winter (Nov\u2013Mar) annual means"),
    theme = theme(plot.title    = element_text(hjust = 0.5),
                  plot.subtitle = element_text(hjust = 0.5, size = 9))
  )

ggsave("./Figures/ERA_diff_SST_AR1_MLD_AR1_MLD_mean.png",
       plot = p.era3, width = 16, height = 5, dpi = 150)
message("Saved: Figures/ERA_diff_SST_AR1_MLD_AR1_MLD_mean.png")

# ============================================================
# SECTION 17: Cellwise regression of SST AR(1) on AL SLP SD
# ============================================================
# Same workflow as Section 9 but with SST AR(1) as the response.
# x: al$AL.sd (15-yr rolling SD of winter AL SLP anomaly, z-scored)
# y: per-cell 15-yr right-aligned rolling AR(1) of winter-mean
#    detrended SST anomaly (from sst.winmon.file).
# No significance overlay.

sst.ar1.reg.cache <- "./Output/sst_ar1_al_slp_sd_regression.csv"

if (file.exists(sst.ar1.reg.cache)) {
  message("Loading cached SST AR(1) ~ AL SLP SD regression: ",
          sst.ar1.reg.cache)
  sst.ar1.reg.df <- read.csv(sst.ar1.reg.cache)
} else {
  message("Loading ERA5 detrended winter-month SST anomalies...")
  nc.s      <- nc_open(sst.winmon.file)
  sst.w     <- ncvar_get(nc.s, "sst")
  lons.s    <- ncvar_get(nc.s, "longitude")
  lats.s    <- ncvar_get(nc.s, "latitude")
  all.names <- c(names(nc.s$var), names(nc.s$dim))
  time.var  <- intersect(c("valid_time", "time"), all.names)[1]
  time.s    <- ncvar_get(nc.s, time.var)
  tun.s     <- ncatt_get(nc.s, time.var, "units")$value
  nc_close(nc.s)

  origin.s   <- sub(".*since ", "", tun.s)
  dates.s    <- as.Date(as.POSIXct(time.s, origin = origin.s, tz = "UTC"))
  years.s    <- as.integer(format(dates.s, "%Y"))
  months.s   <- as.integer(format(dates.s, "%m"))
  winyears.s <- ifelse(months.s %in% c(11, 12), years.s + 1L, years.s)
  lons.s360  <- ifelse(lons.s < 0, lons.s + 360, lons.s)

  lon.idx.s <- which(lons.s360 >= 160 & lons.s360 <= 250)
  lat.idx.s <- which(lats.s   >= 20  & lats.s   <= 66)
  sst.w     <- sst.w[lon.idx.s, lat.idx.s, ]
  lons.s360 <- lons.s360[lon.idx.s]
  lats.s    <- lats.s[lat.idx.s]

  nlon.s <- length(lons.s360); nlat.s <- length(lats.s)
  sst.mat <- matrix(sst.w, nrow = nlon.s * nlat.s, ncol = dim(sst.w)[3])
  rm(sst.w); gc()

  all.wyrs.s <- sort(unique(winyears.s))
  sst.win    <- matrix(NA_real_, nrow = nlon.s * nlat.s,
                       ncol = length(all.wyrs.s))
  for (k in seq_along(all.wyrs.s)) {
    ti <- which(winyears.s == all.wyrs.s[k])
    sst.win[, k] <- rowMeans(sst.mat[, ti, drop = FALSE], na.rm = TRUE)
  }
  rm(sst.mat); gc()

  safe_ar1 <- function(v) {
    if (any(is.na(v))) return(NA_real_)
    suppressWarnings(acf(v, lag.max = 1, plot = FALSE)$acf[2])
  }
  roll_ar1_cell <- function(x, width = 15) {
    roll_right(x, width, FUN = safe_ar1)
  }

  al.df   <- al %>% select(year, AL.sd) %>% filter(!is.na(AL.sd))
  yr.use  <- intersect(all.wyrs.s, al.df$year)
  x.vec   <- al.df$AL.sd[match(yr.use, al.df$year)]
  col.idx <- match(yr.use, all.wyrs.s)
  message(sprintf("SST regression years: %d-%d (%d years)",
                  min(yr.use), max(yr.use), length(yr.use)))

  good.cells <- which(rowSums(!is.na(sst.win)) >= max(25, 0.5 * length(all.wyrs.s)))
  message(sprintf("Computing cellwise 15-yr rolling AR(1) at %d cells...",
                  length(good.cells)))

  ar1.mat <- matrix(NA_real_, nrow = length(good.cells), ncol = length(yr.use))
  for (k in seq_along(good.cells)) {
    a <- roll_ar1_cell(sst.win[good.cells[k], ])
    ar1.mat[k, ] <- a[col.idx]
  }
  rm(sst.win); gc()

  message(sprintf("Fitting GLS AR(1) at %d cells...", length(good.cells)))
  beta.vec <- rep(NA_real_, length(good.cells))
  pval.vec <- rep(NA_real_, length(good.cells))
  df.reg   <- data.frame(y = NA_real_, x = x.vec)
  for (k in seq_along(good.cells)) {
    y <- ar1.mat[k, ]
    if (sum(!is.na(y)) < 10) next
    df.reg$y <- y
    fit <- tryCatch(
      gls(y ~ x, data = df.reg,
          correlation = corAR1(form = ~ 1),
          method = "ML", na.action = na.omit),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    s <- summary(fit)$tTable
    if (nrow(s) < 2) next
    beta.vec[k] <- s[2, 1]
    pval.vec[k] <- s[2, 4]
  }

  beta.full <- rep(NA_real_, nlon.s * nlat.s)
  pval.full <- rep(NA_real_, nlon.s * nlat.s)
  beta.full[good.cells] <- beta.vec
  pval.full[good.cells] <- pval.vec

  lonlat <- expand.grid(lon = lons.s360, lat = lats.s)
  sst.ar1.reg.df <- data.frame(lon  = lonlat$lon,
                               lat  = lonlat$lat,
                               beta = beta.full,
                               pval = pval.full) %>%
    filter(!is.na(beta))

  write.csv(sst.ar1.reg.df, sst.ar1.reg.cache, row.names = FALSE)
  message("Saved: ", sst.ar1.reg.cache)
}

sst.ar1.reg.df <- sst.ar1.reg.df %>% filter(lon >= 160, lon <= 250)
sst.ar1.reg.df$qval <- p.adjust(sst.ar1.reg.df$pval, method = "BH")

n.sig.raw.sst <- sum(sst.ar1.reg.df$pval <= 0.05, na.rm = TRUE)
n.sig.fdr.sst <- sum(sst.ar1.reg.df$qval <= 0.05, na.rm = TRUE)
message(sprintf("SST AR(1) ~ AL SLP SD: raw p<=0.05: %d | BH-FDR q<=0.05: %d (of %d)",
                n.sig.raw.sst, n.sig.fdr.sst, nrow(sst.ar1.reg.df)))

# --- Regrid to 0.5 deg for plotting ---
sst.ar1.reg.grid <- sst.ar1.reg.df %>%
  mutate(lon = round(lon / 0.5) * 0.5,
         lat = round(lat / 0.5) * 0.5) %>%
  group_by(lon, lat) %>%
  summarise(beta = mean(beta, na.rm = TRUE),
            qval = mean(qval, na.rm = TRUE),
            .groups = "drop") %>%
  complete(lon = seq(160, 250, by = 0.5),
           lat = seq(20,  66,  by = 0.5))

col.lim.sst <- max(abs(sst.ar1.reg.df$beta), na.rm = TRUE)

# --- Polar stereographic rendering (GRL manuscript style) ------------------
# Layout, projection and domain all live in ps_regression_map() so this panel
# and the other manuscript maps cannot drift apart.

p.sst.ar1.reg <- ps_regression_map(
  sst.ar1.reg.grid,
  fill.name = expression(beta~"(AR(1) per SD)"),
  col.lim   = col.lim.sst)

ggsave("./Figures/SST_AR1_AL_SLP_SD_regression.png",
       plot = p.sst.ar1.reg, width = grl.width.full, height = 4.8,
       dpi = 400, bg = "white")
message("Saved: Figures/SST_AR1_AL_SLP_SD_regression.png")

# ============================================================
# SECTION 18: SEASONAL LAG SENSITIVITY (Newman et al. 2016, J. Climate)
# ============================================================
# Same dual-axis plots as Section 5 (15-yr AL SLP SD vs SST AR(1) for
# GOA and EBS), but with a seasonal lag between AL forcing and ocean
# response: AL SLP SD uses Nov-Dec-Jan means; SST AR(1) uses Feb-Mar-Apr
# means. Year = January year for both, so they refer to the same winter.

# --- AL SLP SD with N-D-J season ---
al.ndj <- al.monthly %>%
  filter(month %in% c(11, 12, 1)) %>%
  mutate(win.year = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
  group_by(win.year) %>%
  summarise(SLP = mean(SLP, na.rm = TRUE), .groups = "drop") %>%
  rename(year = win.year) %>%
  arrange(year) %>%
  mutate(AL.sd = roll_sd(SLP),
         AL.sd = as.numeric(scale(AL.sd)))

# --- SST AR(1) with F-M-A season (year = calendar year = January year) ---
fma.anom <- monthly.anom %>%
  filter(month %in% c(2, 3, 4)) %>%
  group_by(year) %>%
  summarise(GOA = mean(GOA.anom, na.rm = TRUE),
            EBS = mean(EBS.anom, na.rm = TRUE),
            .groups = "drop") %>%
  arrange(year)

fma.detr <- fma.anom %>%
  mutate(GOA = detrend(GOA),
         EBS = detrend(EBS))

fma.roll <- fma.detr %>%
  mutate(GOA.ar1 = roll_ar1(GOA),
         EBS.ar1 = roll_ar1(EBS))

al.sst.lag <- fma.roll %>%
  select(year, GOA.ar1, EBS.ar1) %>%
  left_join(al.ndj %>% select(year, AL.sd), by = "year") %>%
  filter(!is.na(AL.sd))

al.sd.range.lag   <- range(al.sst.lag$AL.sd,   na.rm = TRUE)
goa.ar1.range.lag <- range(al.sst.lag$GOA.ar1, na.rm = TRUE)
ebs.ar1.range.lag <- range(al.sst.lag$EBS.ar1, na.rm = TRUE)

dat.goa.lag <- al.sst.lag %>% filter(!is.na(GOA.ar1), !is.na(AL.sd))
dat.ebs.lag <- al.sst.lag %>% filter(!is.na(EBS.ar1), !is.na(AL.sd))

chel.goa.lag <- chelton_test(dat.goa.lag$GOA.ar1, dat.goa.lag$AL.sd)
chel.ebs.lag <- chelton_test(dat.ebs.lag$EBS.ar1, dat.ebs.lag$AL.sd)

message(sprintf("GOA NDJ-FMA Chelton: r = %.2f, N* = %.1f, t = %.2f, p = %.4f",
                chel.goa.lag$r.obs, chel.goa.lag$n.eff, chel.goa.lag$t.obs, chel.goa.lag$pval))
message(sprintf("EBS NDJ-FMA Chelton: r = %.2f, N* = %.1f, t = %.2f, p = %.4f",
                chel.ebs.lag$r.obs, chel.ebs.lag$n.eff, chel.ebs.lag$t.obs, chel.ebs.lag$pval))

make_dual_axis_plot_lag <- function(dat, ar1.col, ar1.color, region.label, ar1.range, chel) {
  k <- diff(ar1.range) / diff(al.sd.range.lag)
  b <- ar1.range[1] - k * al.sd.range.lag[1]

  dat <- dat %>% filter(!is.na(.data[[ar1.col]]), !is.na(AL.sd))

  lbl <- sprintf("r = %.2f, N* = %.1f\nt = %.2f, p = %.3f",
                 chel$r.obs, chel$n.eff, chel$t.obs, chel$pval)

  ggplot(dat, aes(x = year)) +
    geom_line(aes(y = .data[[ar1.col]], color = "SST AR(1) [FMA]"), linewidth = 0.7) +
    geom_point(aes(y = .data[[ar1.col]], color = "SST AR(1) [FMA]"), size = 1.5) +
    geom_line(aes(y = k * AL.sd + b, color = "AL SLP SD [NDJ]"),
              linewidth = 0.7, linetype = "dashed") +
    geom_point(aes(y = k * AL.sd + b, color = "AL SLP SD [NDJ]"), size = 1.5, shape = 1) +
    annotate("text", x = Inf, y = -Inf, label = lbl,
             hjust = 1.1, vjust = -0.4, size = 3.5, lineheight = 1.3) +
    scale_y_continuous(
      name     = "SST AR(1)  [FMA]",
      sec.axis = sec_axis(~ (. - b) / k, name = "AL SLP SD (z-scored)  [NDJ]")
    ) +
    scale_color_manual(values = c("SST AR(1) [FMA]" = ar1.color,
                                  "AL SLP SD [NDJ]" = "gray30")) +
    labs(title = region.label, x = "Year", color = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position    = "bottom",
          axis.title.y.left  = element_text(color = ar1.color),
          axis.text.y.left   = element_text(color = ar1.color),
          axis.title.y.right = element_text(color = "gray30"),
          axis.text.y.right  = element_text(color = "gray30"))
}

p.goa.dual.lag <- make_dual_axis_plot_lag(al.sst.lag, "GOA.ar1", "darkorange4",
                                           "GOA", goa.ar1.range.lag, chel.goa.lag)
p.ebs.dual.lag <- make_dual_axis_plot_lag(al.sst.lag, "EBS.ar1", "steelblue4",
                                           "EBS", ebs.ar1.range.lag, chel.ebs.lag)

p.dual.lag <- p.goa.dual.lag / p.ebs.dual.lag +
  plot_annotation(
    title = "15-yr Rolling AL SLP SD (NDJ) vs. SST AR(1) (FMA) \u2014 Newman et al. 2016 lag",
    theme = theme(plot.title = element_text(hjust = 0.5, size = 12))
  )

ggsave("./Figures/AL_SD_NDJ_SST_AR1_FMA_15yr_dual_axis.png",
       plot = p.dual.lag, width = 7, height = 7, dpi = 300)
message("Saved: Figures/AL_SD_NDJ_SST_AR1_FMA_15yr_dual_axis.png")

# ------------------------------------------------------------
# Section 18 INDEPENDENT CHECKS
# ------------------------------------------------------------
# Verify: (1) month filtering & year-alignment; (2) recompute one
# NDJ mean from monthly table; (3) recompute one rolling SD value
# by hand; (4) compare NDJ vs NDJFM AL series; (5) overlay plot.

message("\n========== Section 18: Independent checks ==========")

# --- Check 1: month counts per year for NDJ and FMA ---
ndj.counts <- al.monthly %>%
  filter(month %in% c(11, 12, 1)) %>%
  mutate(win.year = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
  count(win.year, name = "n.months")

fma.counts <- monthly.anom %>%
  filter(month %in% c(2, 3, 4)) %>%
  count(year, name = "n.months")

message(sprintf("NDJ month counts: years with 3 months = %d; <3 months = %d (edge years: %s)",
                sum(ndj.counts$n.months == 3),
                sum(ndj.counts$n.months <  3),
                paste(ndj.counts$win.year[ndj.counts$n.months < 3], collapse = ", ")))
message(sprintf("FMA month counts: years with 3 months = %d; <3 months = %d (edge years: %s)",
                sum(fma.counts$n.months == 3),
                sum(fma.counts$n.months <  3),
                paste(fma.counts$year[fma.counts$n.months < 3], collapse = ", ")))

# --- Check 2: hand-recompute one NDJ mean (target year = 2000 if available) ---
target.yr <- 2000
ndj.hand <- mean(al.monthly$SLP[
  (al.monthly$year == target.yr - 1L & al.monthly$month %in% c(11, 12)) |
  (al.monthly$year == target.yr      & al.monthly$month == 1)
], na.rm = TRUE)
ndj.code <- al.ndj$SLP[al.ndj$year == target.yr]
message(sprintf("NDJ %d hand=%.6f | code=%.6f | diff=%.2e",
                target.yr, ndj.hand, ndj.code, ndj.hand - ndj.code))

# --- Check 3: hand-recompute one rolling-SD value (right-aligned 15-yr) ---
# For year y, roll_sd uses years (y-14) through y of the SLP series (pre-scale).
y.test <- 2010
slp.window <- al.ndj %>% filter(year >= y.test - 14, year <= y.test) %>% pull(SLP)
sd.hand <- if (length(slp.window) == 15) sd(slp.window) else NA_real_
sd.code.raw <- roll_sd(al.ndj$SLP)[al.ndj$year == y.test]
message(sprintf("Rolling SD %d window length=%d | hand=%.6f | code=%.6f | diff=%.2e",
                y.test, length(slp.window), sd.hand, sd.code.raw, sd.hand - sd.code.raw))

# --- Check 4: compare NDJ (3-mo) annual SLP vs NDJFM (5-mo) annual SLP ---
slp.compare <- al %>%
  select(year, SLP.ndjfm = SLP) %>%
  left_join(al.ndj %>% select(year, SLP.ndj = SLP), by = "year") %>%
  filter(!is.na(SLP.ndj), !is.na(SLP.ndjfm))

cor.slp <- cor(slp.compare$SLP.ndj, slp.compare$SLP.ndjfm)
message(sprintf("Correlation of annual mean SLP, NDJ vs NDJFM: r = %.3f (n=%d) -- expect high (~0.85-0.95)",
                cor.slp, nrow(slp.compare)))

sd.compare <- al %>%
  select(year, sd.ndjfm = AL.sd) %>%
  left_join(al.ndj %>% select(year, sd.ndj = AL.sd), by = "year") %>%
  filter(!is.na(sd.ndj), !is.na(sd.ndjfm))

cor.sd <- cor(sd.compare$sd.ndj, sd.compare$sd.ndjfm)
message(sprintf("Correlation of 15-yr rolling AL SD (z-scored), NDJ vs NDJFM: r = %.3f (n=%d)",
                cor.sd, nrow(sd.compare)))

# --- Check 4b: same correlation on RAW (pre-scale) rolling SDs, in case
#     scale() amplified noise, plus side-by-side preview every 5 yrs ---
raw.sd.compare <- data.frame(
  year         = al$year,
  raw.sd.ndjfm = roll_sd(al$SLP)
) %>%
  left_join(data.frame(year = al.ndj$year,
                       raw.sd.ndj = roll_sd(al.ndj$SLP)),
            by = "year") %>%
  filter(!is.na(raw.sd.ndjfm), !is.na(raw.sd.ndj))

cor.sd.raw <- cor(raw.sd.compare$raw.sd.ndj, raw.sd.compare$raw.sd.ndjfm)
message(sprintf("Correlation of 15-yr rolling AL SD on RAW (pre-scale) SLP: r = %.3f (n=%d)",
                cor.sd.raw, nrow(raw.sd.compare)))

# Lag check: does shifting NDJ by +/-1 yr improve agreement?
y.both <- raw.sd.compare %>% arrange(year)
cor.lag.m1 <- cor(y.both$raw.sd.ndj[-1], y.both$raw.sd.ndjfm[-nrow(y.both)])
cor.lag.p1 <- cor(y.both$raw.sd.ndj[-nrow(y.both)], y.both$raw.sd.ndjfm[-1])
message(sprintf("  NDJ shifted -1 yr: r = %.3f | NDJ shifted +1 yr: r = %.3f (large diff => alignment bug)",
                cor.lag.m1, cor.lag.p1))

message("Rolling SD preview (every 5 yr) -- year | raw.NDJFM | raw.NDJ:")
preview <- raw.sd.compare[seq(1, nrow(raw.sd.compare), by = 5), ]
for (i in seq_len(nrow(preview))) {
  message(sprintf("  %4d  %7.4f   %7.4f",
                  preview$year[i], preview$raw.sd.ndjfm[i], preview$raw.sd.ndj[i]))
}

# --- Check 5: post-scale AL.sd should have mean ~0, sd ~1 (NaNs ignored) ---
sd.vals <- al.ndj$AL.sd[!is.na(al.ndj$AL.sd)]
message(sprintf("NDJ AL.sd post-scale: mean = %.4f, sd = %.4f (target: 0, 1)",
                mean(sd.vals), sd(sd.vals)))

# --- Diagnostic overlay plot: NDJ vs NDJFM AL SD ---
sd.long <- bind_rows(
  al     %>% select(year, AL.sd) %>% mutate(season = "NDJFM (5-mo)"),
  al.ndj %>% select(year, AL.sd) %>% mutate(season = "NDJ (3-mo)")
) %>% filter(!is.na(AL.sd))

p.sd.overlay <- ggplot(sd.long, aes(x = year, y = AL.sd, color = season)) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "gray60") +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.3) +
  scale_color_manual(values = c("NDJFM (5-mo)" = "gray30",
                                "NDJ (3-mo)"   = "firebrick")) +
  labs(title = "AL SLP SD: NDJ vs NDJFM (15-yr rolling, z-scored)",
       subtitle = sprintf("r = %.3f over overlapping years", cor.sd),
       x = "Year", y = "AL SLP SD (z-scored)", color = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("./Figures/AL_SD_NDJ_vs_NDJFM_check.png",
       plot = p.sd.overlay, width = 7, height = 4, dpi = 300)
message("Saved: Figures/AL_SD_NDJ_vs_NDJFM_check.png")

# --- Check 6: drop partial-coverage years from NDJ before rolling SD ---
# Edge year 1950 has only Jan; recomputing rolling SD on full-3-month
# years only should remove any 1964-window inflation.
ndj.full.years <- ndj.counts$win.year[ndj.counts$n.months == 3]
al.ndj.full <- al.ndj %>%
  filter(year %in% ndj.full.years) %>%
  arrange(year) %>%
  mutate(AL.sd.full = roll_sd(SLP))

cmp.full <- al %>%
  select(year, sd.ndjfm = AL.sd) %>%
  left_join(al.ndj.full %>%
              mutate(sd.ndj.full = as.numeric(scale(AL.sd.full))) %>%
              select(year, sd.ndj.full),
            by = "year") %>%
  filter(!is.na(sd.ndjfm), !is.na(sd.ndj.full))

cor.sd.full <- cor(cmp.full$sd.ndj.full, cmp.full$sd.ndjfm)
message(sprintf("NDJ rolling SD (full-coverage years only) vs NDJFM: r = %.3f (n=%d)",
                cor.sd.full, nrow(cmp.full)))
ndj.1964 <- al.ndj.full$AL.sd.full[al.ndj.full$year == 1964]
message(sprintf("  1964 NDJ rolling SD (full-coverage): %.4f (was 7.74 with partial 1950)",
                ifelse(length(ndj.1964) == 0, NA_real_, ndj.1964)))

# --- Check 7: FMA (Feb-Mar-Apr) AL SLP SD vs NDJFM ---
# If NDJFM's decadal signal is dominated by late winter, FMA should track it.
al.fma <- al.monthly %>%
  filter(month %in% c(2, 3, 4)) %>%
  group_by(year) %>%
  summarise(SLP = mean(SLP, na.rm = TRUE), .groups = "drop") %>%
  arrange(year) %>%
  mutate(AL.sd = roll_sd(SLP),
         AL.sd = as.numeric(scale(AL.sd)))

cmp.fma <- al %>%
  select(year, sd.ndjfm = AL.sd) %>%
  left_join(al.fma %>% select(year, sd.fma = AL.sd), by = "year") %>%
  filter(!is.na(sd.ndjfm), !is.na(sd.fma))

cor.sd.fma <- cor(cmp.fma$sd.fma, cmp.fma$sd.ndjfm)
message(sprintf("FMA AL SLP SD vs NDJFM: r = %.3f (n=%d) -- if high, NDJFM signal is driven by late winter",
                cor.sd.fma, nrow(cmp.fma)))

cmp.ndj.fma <- al.ndj %>%
  select(year, sd.ndj = AL.sd) %>%
  left_join(al.fma %>% select(year, sd.fma = AL.sd), by = "year") %>%
  filter(!is.na(sd.ndj), !is.na(sd.fma))

cor.ndj.fma <- cor(cmp.ndj.fma$sd.ndj, cmp.ndj.fma$sd.fma)
message(sprintf("NDJ AL SLP SD vs FMA: r = %.3f (n=%d) -- if low, early/late winter volatility decouples",
                cor.ndj.fma, nrow(cmp.ndj.fma)))

# Three-season overlay plot
sd.three <- bind_rows(
  al     %>% select(year, AL.sd) %>% mutate(season = "NDJFM (5-mo)"),
  al.ndj %>% select(year, AL.sd) %>% mutate(season = "NDJ (3-mo)"),
  al.fma %>% select(year, AL.sd) %>% mutate(season = "FMA (3-mo)")
) %>% filter(!is.na(AL.sd))

p.sd.three <- ggplot(sd.three, aes(x = year, y = AL.sd, color = season)) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "gray60") +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.3) +
  scale_color_manual(values = c("NDJFM (5-mo)" = "gray30",
                                "NDJ (3-mo)"   = "firebrick",
                                "FMA (3-mo)"   = "steelblue4")) +
  labs(title = "AL SLP SD by season (15-yr rolling, z-scored)",
       subtitle = sprintf("NDJFM~NDJ r=%.2f | NDJFM~FMA r=%.2f | NDJ~FMA r=%.2f",
                          cor.sd, cor.sd.fma, cor.ndj.fma),
       x = "Year", y = "AL SLP SD (z-scored)", color = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("./Figures/AL_SD_three_seasons_check.png",
       plot = p.sd.three, width = 8, height = 4, dpi = 300)
message("Saved: Figures/AL_SD_three_seasons_check.png")
message("===================================================\n")

# ============================================================
# SECTION 19: MLD AR(1) regression vs. PDO (SST EOF1) pattern
# ============================================================
# Compares the cellwise MLD AR(1) ~ AL SLP SD regression map
# (native resolution, from Section 9) against the leading EOF
# of winter (Nov-Mar) detrended monthly ERA5 SST anomalies over
# the same time domain - NO rolling windows for the EOF.
#
# EOF1 of winter monthly NDJFM detrended SST anomalies is the
# canonical PDO-like leading mode of N. Pacific variability.
# Computed on cos(lat)-weighted covariance via truncated SVD
# (irlba), sign flipped to match conventional PDO (negative
# loading in central N. Pacific, positive along NA coast).
#
# Spatial coherence is evaluated on the native MLD-regression grid
# (nearest-neighbor join of EOF cells, no spatial aggregation) via
# THREE robust methods:
#   (1) Pearson r of paired cellwise (beta, EOF1) values, with
#       p-value from spatial-block bootstrap (1000 reps, 5x5-deg
#       blocks) to handle spatial autocorrelation. This is the
#       standard practical approach when raw cells are not
#       independent (Wilks 2011, ch. 14).
#   (2) Tucker congruence coefficient (uncentered cosine; phi).
#       phi >= 0.95 = essentially identical patterns; 0.85-0.94
#       = fair similarity; < 0.85 = patterns differ. Robust to
#       sign and scale; standard in factor-pattern comparison
#       (Lorenzo-Seva & ten Berge 2006, Methodology).
#   (3) Sign-agreement fraction: proportion of common cells
#       where beta and EOF1 share sign. Tested against the null
#       expectation of 0.5 with a binomial test using the
#       spatially effective sample size (Bretherton et al. 1999,
#       J. Climate, eq. for spatial DOF from EOF eigenvalues).


# --- (a) Load Section 9 MLD AR(1) regression map (native res) ---
mld.ar1.reg.cache <- "./Output/mld_ar1_al_slp_sd_regression.csv"
stopifnot(file.exists(mld.ar1.reg.cache))
mld.beta <- read.csv(mld.ar1.reg.cache) %>%
  filter(lon >= 180, lon <= 250, lat >= 30, lat <= 66, !is.na(beta))

# Time domain that underlies Section 9 (winter years used as the
# regression series; we re-derive from the cached MLD winter file
# so the EOF spans the same calendar window).
nc.m9   <- nc_open(mld.winmon.file)
time.m9 <- ncvar_get(nc.m9, "time_counter")
tun.m9  <- ncatt_get(nc.m9, "time_counter", "units")$value
nc_close(nc.m9)
origin.m9 <- sub(".*since ", "", tun.m9)
dates.m9  <- as.Date(as.POSIXct(time.m9, origin = origin.m9, tz = "UTC"))
mld.years <- as.integer(format(dates.m9, "%Y"))
mld.mons  <- as.integer(format(dates.m9, "%m"))
mld.winyr <- ifelse(mld.mons %in% c(11, 12), mld.years + 1L, mld.years)
sec19.win.range <- range(mld.winyr)
message(sprintf("Section 19: EOF time domain = winter years %d-%d (matches Sec 9 source)",
                sec19.win.range[1], sec19.win.range[2]))

# --- (b) Load winter monthly NDJFM detrended SST anomalies ---
# sst.winmon.file already contains -selmon,11,12,1,2,3 -detrend -ymonsub
# (built in Section 16). No rolling windows.
nc.s   <- nc_open(sst.winmon.file)
sst.w  <- ncvar_get(nc.s, "sst")
lons.s <- ncvar_get(nc.s, "longitude")
lats.s <- ncvar_get(nc.s, "latitude")
all.names.s <- c(names(nc.s$var), names(nc.s$dim))
time.var.s  <- intersect(c("valid_time", "time"), all.names.s)[1]
time.s <- ncvar_get(nc.s, time.var.s)
tun.s  <- ncatt_get(nc.s, time.var.s, "units")$value
nc_close(nc.s)

origin.s <- sub(".*since ", "", tun.s)
dates.s  <- as.Date(as.POSIXct(time.s, origin = origin.s, tz = "UTC"))
years.s  <- as.integer(format(dates.s, "%Y"))
mons.s   <- as.integer(format(dates.s, "%m"))
winyrs.s <- ifelse(mons.s %in% c(11, 12), years.s + 1L, years.s)
lons.s360 <- ifelse(lons.s < 0, lons.s + 360, lons.s)

# Restrict to plotting domain (matches MLD AR(1) map: 180-250E, 30-66N)
lon.idx <- which(lons.s360 >= 180 & lons.s360 <= 250)
lat.idx <- which(lats.s   >= 30  & lats.s   <= 66)
sst.w   <- sst.w[lon.idx, lat.idx, ]
lons.s360 <- lons.s360[lon.idx]
lats.s    <- lats.s[lat.idx]

# Restrict time to winters that overlap MLD window (full time domain
# of Section 9 source, no rolling-window restriction).
t.keep <- which(winyrs.s >= sec19.win.range[1] & winyrs.s <= sec19.win.range[2])
sst.w  <- sst.w[, , t.keep]
nlon <- length(lons.s360); nlat <- length(lats.s); nt <- dim(sst.w)[3]
message(sprintf("Section 19: %d winter months across %d cells for SST EOF",
                nt, nlon * nlat))

# --- (c) Cellwise EOF1 via cos(lat)-weighted truncated SVD ---
sst.mat <- matrix(sst.w, nrow = nlon * nlat, ncol = nt)
rm(sst.w); gc()

# Drop cells with any NA across the time series (land/ice mask)
ok.cells <- which(rowSums(is.na(sst.mat)) == 0)
sst.ok   <- sst.mat[ok.cells, , drop = FALSE]

grid.sst <- expand.grid(lon = lons.s360, lat = lats.s)
w.sst    <- sqrt(cos(grid.sst$lat[ok.cells] * pi / 180))
sv.sst   <- partial_svd(sweep(sst.ok, 1, w.sst, "*"), nv = 3)

# EOF1 spatial loadings (un-weighted), variance fraction
eof1.sst <- sv.sst$u[, 1] / w.sst
var.frac <- (sv.sst$d^2) / sum(apply(sst.ok, 1, var, na.rm = TRUE) *
                               (nt - 1))   # rough variance share
message(sprintf("Section 19: EOF1 explains ~%.1f%% of total winter SST variance",
                100 * var.frac[1]))

# Sign convention: PDO has negative loading in the central N. Pacific
# (around 180E-200E, 35-50N) and positive along the North American coast.
# Flip if mean loading in central box is positive.
cen.mask <- grid.sst$lon[ok.cells] >= 180 & grid.sst$lon[ok.cells] <= 200 &
            grid.sst$lat[ok.cells] >=  35 & grid.sst$lat[ok.cells] <=  50
if (mean(eof1.sst[cen.mask], na.rm = TRUE) > 0) eof1.sst <- -eof1.sst

eof.full <- rep(NA_real_, nlon * nlat)
eof.full[ok.cells] <- eof1.sst
eof.df <- grid.sst %>%
  mutate(EOF1 = eof.full) %>%
  filter(!is.na(EOF1))

# --- (d) Plot EOF1 map in same format as Section 9 regression ---
col.lim.eof <- max(abs(eof.df$EOF1), na.rm = TRUE)

p.sst.eof1 <- ggplot() +
  geom_raster(data = eof.df, aes(x = lon, y = lat, fill = EOF1)) +
  geom_polygon(data = mapWorld.clean,
               aes(x = long, y = lat, group = group),
               fill = "gray85", color = "gray30", linewidth = 0.25) +
  geom_path(data = al.box.df, aes(x = x, y = y),
            color = "black", linewidth = 0.7, linetype = "dashed") +
  scale_fill_gradient2(low = "steelblue4", mid = "white",
                       high = "darkorange4", midpoint = 0,
                       limits = c(-col.lim.eof, col.lim.eof),
                       name = "EOF1 loading") +
  coord_cartesian(xlim = c(180, 250), ylim = c(30, 66)) +
  scale_x_continuous(breaks = seq(180, 250, 20), labels = lon_label) +
  scale_y_continuous(breaks = seq(30, 60, 10),
                     labels = function(y) paste0(y, "\u00b0N")) +
  labs(title    = sprintf("ERA5 SST EOF1 (PDO-like): winter NDJFM, %d-%d",
                          sec19.win.range[1], sec19.win.range[2]),
       subtitle = sprintf("Leading mode of detrended monthly anomalies; explains ~%.1f%% of total variance",
                          100 * var.frac[1]),
       x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
        plot.subtitle    = element_text(size = 9))

ggsave("./Figures/SST_EOF1_PDO_pattern.png",
       plot = p.sst.eof1, width = 9, height = 6, dpi = 300)
message("Saved: Figures/SST_EOF1_PDO_pattern.png")

# --- (e) Match patterns on the original spatial grid (no aggregation) -
# Pair each native MLD-regression cell with its nearest SST-EOF cell
# (the two reanalyses live on slightly different native grids of
# similar resolution, so we use a nearest-neighbor join with a small
# tolerance rather than averaging into coarse blocks).
mld.native <- mld.beta %>%
  filter(is.finite(beta)) %>%
  select(lon, lat, beta)
eof.native <- eof.df %>%
  filter(is.finite(EOF1)) %>%
  select(lon, lat, EOF1)

# For each MLD cell, find nearest EOF cell.
eof.lons <- sort(unique(eof.native$lon))
eof.lats <- sort(unique(eof.native$lat))
nn.lon <- eof.lons[ pmax(1, pmin(length(eof.lons),
                                 findInterval(mld.native$lon, eof.lons,
                                              all.inside = TRUE))) ]
nn.lat <- eof.lats[ pmax(1, pmin(length(eof.lats),
                                 findInterval(mld.native$lat, eof.lats,
                                              all.inside = TRUE))) ]
# findInterval gives the floor; pick whichever neighbor is closer
nn.lon.up  <- eof.lons[ pmin(length(eof.lons),
                             findInterval(mld.native$lon, eof.lons,
                                          all.inside = TRUE) + 1) ]
nn.lat.up  <- eof.lats[ pmin(length(eof.lats),
                             findInterval(mld.native$lat, eof.lats,
                                          all.inside = TRUE) + 1) ]
nn.lon <- ifelse(abs(mld.native$lon - nn.lon.up) <
                 abs(mld.native$lon - nn.lon),  nn.lon.up, nn.lon)
nn.lat <- ifelse(abs(mld.native$lat - nn.lat.up) <
                 abs(mld.native$lat - nn.lat),  nn.lat.up, nn.lat)
match.tol <- 0.30   # degrees; native grids are ~0.25 deg
keep <- abs(mld.native$lon - nn.lon) <= match.tol &
        abs(mld.native$lat - nn.lat) <= match.tol
paired <- mld.native[keep, ] %>%
  mutate(eof.lon = nn.lon[keep], eof.lat = nn.lat[keep]) %>%
  inner_join(eof.native,
             by = c("eof.lon" = "lon", "eof.lat" = "lat")) %>%
  filter(is.finite(beta), is.finite(EOF1))
n.cells <- nrow(paired)
message(sprintf("Section 19: %d paired native-grid cells for coherence stats",
                n.cells))

# (1) Pearson r with spatial-block bootstrap p-value
r.obs <- cor(paired$beta, paired$EOF1)

set.seed(42)
n.boot <- 1000
block.size <- 5     # 5-deg lon/lat blocks (~500 km mid-lats)
paired$lon.blk <- block.size * floor(paired$lon / block.size)
paired$lat.blk <- block.size * floor(paired$lat / block.size)
paired$blk     <- paste(paired$lon.blk, paired$lat.blk, sep = "_")
blocks         <- unique(paired$blk)
n.blk          <- length(blocks)

r.boot <- replicate(n.boot, {
  shuf <- sample(blocks)
  lookup <- setNames(shuf, blocks)
  paired$blk2 <- lookup[paired$blk]
  shuffled <- paired %>%
    group_by(blk2) %>%
    mutate(EOF1.s = EOF1[sample(seq_len(n()))]) %>%
    ungroup()
  cor(paired$beta, shuffled$EOF1.s)
})
p.boot <- mean(abs(r.boot) >= abs(r.obs))
message(sprintf("(1) Pearson r(beta, EOF1) = %+.3f, n = %d, block-bootstrap p = %.3f",
                r.obs, n.cells, p.boot))

# (2) Tucker congruence coefficient (uncentered cosine)
tucker.phi <- sum(paired$beta * paired$EOF1) /
              sqrt(sum(paired$beta^2) * sum(paired$EOF1^2))
phi.label <- if (abs(tucker.phi) >= 0.95) "essentially identical"  else
             if (abs(tucker.phi) >= 0.85) "fair similarity"        else
                                          "patterns differ"
message(sprintf("(2) Tucker congruence phi = %+.3f (%s)",
                tucker.phi, phi.label))

# (3) Sign-agreement fraction; binomial test with spatial DOF
sign.agree <- mean(sign(paired$beta) == sign(paired$EOF1))
# Spatial DOF from EOF eigenvalue spread (Bretherton et al. 1999 eq. 31):
# N_eff ~= n.cells * (sum(lambda)^2 / sum(lambda^2)), capped at n.cells.
lambda.full <- (sv.sst$d^2)
n.eff <- min(n.cells,
             round(n.cells * (sum(lambda.full)^2 / sum(lambda.full^2))))
k.agree <- round(sign.agree * n.eff)
p.sign  <- binom.test(k.agree, n.eff, p = 0.5, alternative = "two.sided")$p.value
message(sprintf("(3) Sign agreement = %.1f%% (%d/%d cells), N_eff = %d, p = %.4f",
                100 * sign.agree, sum(sign(paired$beta) == sign(paired$EOF1)),
                n.cells, n.eff, p.sign))

# Save coherence metrics to CSV
coh.summary <- data.frame(
  metric    = c("pearson_r", "block_bootstrap_p", "tucker_phi",
                "sign_agreement_frac", "binomial_p_Neff"),
  value     = c(r.obs, p.boot, tucker.phi, sign.agree, p.sign),
  notes     = c(sprintf("n=%d cells (native grid, nearest-neighbor join)", n.cells),
                sprintf("%d block-shuffles, %d-deg blocks", n.boot, block.size),
                phi.label,
                sprintf("%d agree of %d cells", sum(sign(paired$beta) == sign(paired$EOF1)), n.cells),
                sprintf("Bretherton 1999 N_eff = %d", n.eff))
)
write.csv(coh.summary, "./Output/mld_ar1_vs_pdo_coherence.csv", row.names = FALSE)
message("Saved: Output/mld_ar1_vs_pdo_coherence.csv")

# --- (f) Side-by-side composite figure ---
mld.ar1.for.plot <- read.csv(mld.ar1.reg.cache) %>%
  filter(lon >= 180, lon <= 250, lat >= 30, lat <= 66) %>%
  mutate(lon = round(lon / 0.5) * 0.5,
         lat = round(lat / 0.5) * 0.5) %>%
  group_by(lon, lat) %>%
  summarise(beta = mean(beta, na.rm = TRUE), .groups = "drop") %>%
  complete(lon = seq(180, 250, by = 0.5),
           lat = seq(30,  66,  by = 0.5))
col.lim.ar1.r <- max(abs(mld.ar1.for.plot$beta), na.rm = TRUE)

p.mld.ar1.bare <- ggplot() +
  geom_raster(data = filter(mld.ar1.for.plot, !is.na(beta)),
              aes(x = lon, y = lat, fill = beta)) +
  geom_polygon(data = mapWorld.clean,
               aes(x = long, y = lat, group = group),
               fill = "gray85", color = "gray30", linewidth = 0.25) +
  geom_path(data = al.box.df, aes(x = x, y = y),
            color = "black", linewidth = 0.7, linetype = "dashed") +
  scale_fill_gradient2(low = "steelblue4", mid = "white",
                       high = "darkorange4", midpoint = 0,
                       limits = c(-col.lim.ar1.r, col.lim.ar1.r),
                       name = "\u03b2 (AR(1)/z)") +
  coord_cartesian(xlim = c(180, 250), ylim = c(30, 66)) +
  scale_x_continuous(breaks = seq(180, 250, 20), labels = lon_label) +
  scale_y_continuous(breaks = seq(30, 60, 10),
                     labels = function(y) paste0(y, "\u00b0N")) +
  labs(title = "MLD AR(1) ~ AL SLP SD (Section 9)", x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray90", linewidth = 0.3))

p.eof.bare <- p.sst.eof1 +
  labs(title = "ERA5 SST EOF1 (PDO-like)", subtitle = NULL)

p.compare <- p.mld.ar1.bare + p.eof.bare +
  plot_annotation(
    title    = "MLD AR(1) regression on AL SLP SD vs PDO spatial pattern",
    subtitle = sprintf("Pearson r = %+.2f (block-bootstrap p = %.3f) | Tucker \u03c6 = %+.2f | sign agreement = %.0f%% (p = %.3f)",
                       r.obs, p.boot, tucker.phi, 100 * sign.agree, p.sign)
  )

ggsave("./Figures/MLD_AR1_vs_PDO_pattern_comparison.png",
       plot = p.compare, width = 14, height = 6, dpi = 300)
message("Saved: Figures/MLD_AR1_vs_PDO_pattern_comparison.png")
message("===================================================\n")

# ============================================================
# SECTION 20: AR(1) effect on extreme event risk (simulation)
# ============================================================
# Motivation: how does decadal-scale change in winter SST AR(1)
# alter the probability of extreme heatwaves and cold spells?
#
# Workflow:
#   (a) Fit a linear trend to GOA and EBS winter (Nov-Mar) mean SST
#       anomaly (winter.anom from Section 2). Plot with the linear
#       trend overlaid; save trend + SD per system.
#   (b) Simulate 1000 winter time series per system under three
#       AR(1) conditions: min observed (Sec 3), 0, max observed.
#       Marginal SD of simulated series = observed SD; innovation
#       SD = obs.sd * sqrt(1 - rho^2). Mean trajectory = fitted
#       linear trend.
#   (c) 1950-1979 climatology (mean + SD) of the observed winter
#       anomaly. Heatwave threshold = clim.mean + 2*clim.sd;
#       cold-spell threshold = clim.mean - 2*clim.sd.
#   (d) For each year, compute % of 1000 sims above heatwave
#       threshold and below cold-spell threshold.
#   (e) Four-panel plot: 2 systems x {heatwave %, cold spell %};
#       color-coded by AR(1) condition.

# --- (a) Linear trends + SDs (saved for downstream use) -------

trend.tbl <- bind_rows(
  data.frame(region = "GOA", winter.anom %>% select(year, anom = GOA)),
  data.frame(region = "EBS", winter.anom %>% select(year, anom = EBS))
) %>%
  filter(!is.na(anom))

trend.fits <- trend.tbl %>%
  group_by(region) %>%
  summarise(intercept = coef(lm(anom ~ year))[1],
            slope     = coef(lm(anom ~ year))[2],
            obs.sd    = sd(anom),
            .groups   = "drop")

write.csv(trend.fits, "./Output/winter_SST_anom_trend_sd.csv", row.names = FALSE)
message("Saved: Output/winter_SST_anom_trend_sd.csv")
message("Linear trend & SD per system:")
print(trend.fits)

p.win.lin <- trend.tbl %>%
  mutate(region = factor(region, levels = c("GOA", "EBS"))) %>%
  ggplot(aes(x = year, y = anom, color = region)) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "gray60") +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.4) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              color = "black", linewidth = 0.8) +
  scale_color_manual(values = region.colors, labels = region.labels) +
  facet_wrap(~ region, ncol = 1, scales = "free_y",
             labeller = labeller(region = region.labels)) +
  scale_x_continuous(breaks = seq(1950, end.yr, 10)) +
  labs(title    = paste0("Winter (Nov\u2013Mar) SST Anomaly with Linear Trend, 1950\u2013", end.yr),
       subtitle = "Black line = OLS linear fit; trend + SD saved for AR(1) simulations",
       x = "Year", y = "SST Anomaly (\u00b0C)") +
  theme_bw(base_size = 11) +
  theme(legend.position  = "none",
        strip.background = element_blank(),
        strip.text       = element_text(face = "bold"),
        plot.subtitle    = element_text(size = 9))

ggsave("./Figures/ERA5_SST_winter_anom_linear.png",
       plot = p.win.lin, width = 7, height = 6, dpi = 300)
message("Saved: Figures/ERA5_SST_winter_anom_linear.png")

# --- (b) AR(1) extremes per system (min, ~0, max from Section 3 rolling)
# Marginal SD is held fixed at the full time series SD (trend.fits$obs.sd)
# so the conditions differ ONLY in rho. This isolates the AR(1) effect:
# AR(1) does not change the marginal per-year exceedance probability,
# but it does change the probability of CONSECUTIVE exceedance years.

ar1.range <- winter.roll %>%
  summarise(GOA.min = min(GOA.ar1, na.rm = TRUE),
            GOA.max = max(GOA.ar1, na.rm = TRUE),
            EBS.min = min(EBS.ar1, na.rm = TRUE),
            EBS.max = max(EBS.ar1, na.rm = TRUE))
message("Observed 15-yr rolling AR(1) extremes:")
print(ar1.range)

ar1.conditions <- list(
  GOA = c(min = ar1.range$GOA.min, max = ar1.range$GOA.max),
  EBS = c(min = ar1.range$EBS.min, max = ar1.range$EBS.max)
)

# --- (c) 1950-1979 climatology (mean + SD) per system --------

clim.tbl <- trend.tbl %>%
  filter(year >= 1950, year <= 1979) %>%
  group_by(region) %>%
  summarise(clim.mean = mean(anom),
            clim.sd   = sd(anom),
            .groups   = "drop")
message("1950-1979 climatology per system:")
print(clim.tbl)

# --- (d) Simulations -----------------------------------------

set.seed(42)
n.sim   <- 10000
sim.years <- sort(unique(trend.tbl$year))
n.t     <- length(sim.years)

simulate_ar1 <- function(rho, n, sd.marginal) {
  # AR(1) with marginal SD = sd.marginal: innovation sd = sd.marg * sqrt(1 - rho^2)
  if (abs(rho) >= 1) stop("|rho| must be < 1")
  sd.inn <- sd.marginal * sqrt(1 - rho^2)
  x <- numeric(n)
  x[1] <- rnorm(1, 0, sd.marginal)
  for (i in 2:n) x[i] <- rho * x[i - 1] + rnorm(1, 0, sd.inn)
  x
}

results <- list()
for (sys in c("GOA", "EBS")) {
  fit.s  <- trend.fits %>% filter(region == sys)
  cl.s   <- clim.tbl   %>% filter(region == sys)
  trend.line <- fit.s$intercept + fit.s$slope * sim.years
  hi.thr <- cl.s$clim.mean + 2 * cl.s$clim.sd
  lo.thr <- cl.s$clim.mean - 2 * cl.s$clim.sd
  sd.fix <- fit.s$obs.sd

  for (cond in c("min", "max")) {
    rho <- ar1.conditions[[sys]][[cond]]
    # n.t x n.sim matrix of simulated anomalies (trend + AR(1) noise)
    sim.mat <- replicate(n.sim,
      trend.line + simulate_ar1(rho = rho, n = n.t,
                                sd.marginal = sd.fix))
    above <- sim.mat > hi.thr   # n.t x n.sim logical
    below <- sim.mat < lo.thr
    # Probability that year y is the SECOND of >= 2 consecutive
    # exceedance years: indicator that years (y-1, y) both exceed.
    pair.hi <- above[-1, ] & above[-n.t, ]   # (n.t-1) x n.sim
    pair.lo <- below[-1, ] & below[-n.t, ]
    n.hi <- c(NA, rowSums(pair.hi))
    n.lo <- c(NA, rowSums(pair.lo))
    pct.hi <- 100 * n.hi / n.sim
    pct.lo <- 100 * n.lo / n.sim
    # Wilson 95% CI on each binomial proportion (n.sim Bernoulli trials)
    wilson <- function(k, n, conf = 0.95) {
      z <- qnorm(1 - (1 - conf) / 2)
      p <- k / n
      denom <- 1 + z^2 / n
      ctr   <- (p + z^2 / (2 * n)) / denom
      hw    <- (z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / denom
      list(lo = 100 * (ctr - hw), hi = 100 * (ctr + hw))
    }
    ci.hi <- wilson(n.hi, n.sim)
    ci.lo <- wilson(n.lo, n.sim)
    results[[paste(sys, cond, sep = "_")]] <- data.frame(
      region    = sys,
      condition = cond,
      rho       = as.numeric(rho),
      sd.fixed  = sd.fix,
      year      = sim.years,
      pct.hot      = pct.hi,
      pct.hot.lo   = ci.hi$lo,
      pct.hot.hi   = ci.hi$hi,
      pct.cold     = pct.lo,
      pct.cold.lo  = ci.lo$lo,
      pct.cold.hi  = ci.lo$hi
    )
  }
}
sim.out <- bind_rows(results)
write.csv(sim.out, "./Output/AR1_extreme_event_simulation.csv", row.names = FALSE)
message("Saved: Output/AR1_extreme_event_simulation.csv")

# --- (e) Four-panel plot: 2 systems x {heatwave %, cold spell %}

# Colorblind palette (Wong 2011) — pick min = blue (#0072B2), max = vermillion (#D55E00)
cb <- c("#999999", "#E69F00", "#56B4E9", "#009E73",
        "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
cond.labels <- c(min = "AR(1) = min observed",
                 max = "AR(1) = max observed")
cond.colors <- c(min = cb[6], max = cb[7])

extreme.levels <- c("% \u2265 2 consecutive heatwave years (> +2 SD)",
                    "% \u2265 2 consecutive cold-spell years (< -2 SD)")

sim.long <- bind_rows(
  sim.out %>%
    transmute(region, condition, year,
              extreme = extreme.levels[1],
              pct = pct.hot, pct.lo = pct.hot.lo, pct.hi = pct.hot.hi),
  sim.out %>%
    transmute(region, condition, year,
              extreme = extreme.levels[2],
              pct = pct.cold, pct.lo = pct.cold.lo, pct.hi = pct.cold.hi)
) %>%
  mutate(extreme   = factor(extreme, levels = extreme.levels),
         region    = factor(region, levels = c("GOA", "EBS")),
         condition = factor(condition, levels = c("min", "max")))

p.extreme <- ggplot(sim.long,
                    aes(x = year, y = pct,
                        color = condition, fill = condition)) +
  geom_ribbon(aes(ymin = pct.lo, ymax = pct.hi),
              alpha = 0.25, color = NA) +
  geom_line(linewidth = 0.6) +
  scale_color_manual(values = cond.colors, labels = cond.labels,
                     name = NULL) +
  scale_fill_manual(values = cond.colors, labels = cond.labels,
                    name = NULL) +
  facet_grid(extreme ~ region, scales = "free_y",
             labeller = labeller(region = region.labels)) +
  scale_x_continuous(breaks = seq(1950, end.yr, 10)) +
  labs(title    = sprintf("Effect of AR(1) on consecutive-extreme-year risk (%s simulations)",
                          format(n.sim, big.mark = ",")),
       subtitle = "Mean = OLS trend; marginal SD = full-series SD (held fixed across AR(1) conditions); thresholds = 1950-1979 mean +/- 2 SD; ribbons = Wilson 95% CI",
       x = "Year",
       y = "% of simulations with year y and y-1 both exceeding threshold") +
  theme_bw(base_size = 11) +
  theme(legend.position  = "bottom",
        strip.background = element_blank(),
        strip.text       = element_text(face = "bold"),
        plot.subtitle    = element_text(size = 9))

ggsave("./Figures/AR1_extreme_event_simulation.png",
       plot = p.extreme, width = 10, height = 7, dpi = 300)
message("Saved: Figures/AR1_extreme_event_simulation.png")
message("===================================================\n")

# ============================================================
# SECTION 21: MANUSCRIPT FIGURES 1-2 — study site map + SST time series
# ============================================================
# Fig. 1: a standalone study-site map, drawn through ps_regression_map() so
# it shares the projection and domain of Figs. 4a/5a. It shows Section 4's
# SLP EOF1 loadings with the EBS and GOA polygons and the AL Index box.
# Fig. 2: GOA and EBS winter SST and its rolling AR(1).

# --- Figure 1: study site map -----------------------------------------------
# Section 4's EOF1 is on the 0.25-deg 120-250E grid. It is thinned to the
# 0.5-deg cells of Figs. 4a/5a and cut to the map domain; the field is smooth,
# so thinning loses nothing visible. SLP is an atmospheric field, so land is
# left unfilled and the loadings show over it.
# Colours follow Findings_summary Fig. 4: RdBu stretched over the data range
# (about -0.001 to 0.011), so white sits near mid-range rather than at zero.
# Blue therefore marks weak loadings, not negative ones -- the field is
# one-signed apart from the far southwest -- which the caption should state.
fig1.eof <- eof.df.slp %>%
  filter(lon >= 160, lon <= 250, lat >= 20, lat <= 66,
         lon %% 0.5 == 0, lat %% 0.5 == 0) %>%
  rename(beta = EOF1)

# Share of the (sqrt-cos-weighted, detrended) monthly SLP variance in EOF1,
# for the caption
fig1.var <- sv.slp$d[1]^2 / sum(rowSums(detrend.slp^2) * w.slp^2)
message(sprintf("Fig. 1: SLP EOF1 explains %.1f%% of variance", 100 * fig1.var))

p.fig1 <- ps_regression_map(fig1.eof,
                            fill.name  = "SLP EOF1 loading",
                            col.lim    = max(abs(fig1.eof$beta)),
                            label.size = 6 / .pt,
                            land.fill  = NA,
                            fill.scale = scale_fill_distiller(
                              palette = "RdBu", direction = -1,
                              name = "SLP EOF1 loading"))

# GRL single-column width, so it prints unscaled. Height is the map's
# projected aspect at that width plus room for the colour bar, so the page
# carries no slack around the map.
fig1.map.w <- grl.width.single - 0.16   # less the 2-mm plot margins
fig1.map.h <- fig1.map.w * diff(p.fig1$coordinates$limits$y) /
                           diff(p.fig1$coordinates$limits$x)
for (ext in c("png", "pdf"))
  ggsave(paste0("./Figures/Fig_1.", ext), plot = p.fig1,
         width = grl.width.single, height = fig1.map.h + 0.55,
         dpi = 400, bg = "white")
message("Saved: Figures/Fig_1.png and .pdf")

# --- Figure 2: GOA and EBS winter SST and rolling AR(1) --------------------
# Region means are recomputed here rather than reused from Section 2, which
# masks with sf::st_within. This uses a dependency-free ray-casting mask and
# reads only the GOA/EBS bounding box out of the ERA5 file, so the whole
# panel set builds from a small cache.

fig2.sst.cache <- "./Output/era5_sst_goa_ebs_monthly.csv"

if (file.exists(fig2.sst.cache)) {
  message("Loading cached GOA/EBS monthly SST: ", fig2.sst.cache)
  fig2.monthly <- read.csv(fig2.sst.cache)
} else {
  sst.f <- if (file.exists("./Data/era5_sst_NP_1950_2026.nc"))
    "./Data/era5_sst_NP_1950_2026.nc" else "./Data/era5_sst_NP_1950_2025.nc"
  message("Computing GOA/EBS monthly SST means from: ", sst.f)
  nc.f  <- nc_open(sst.f)
  lon.f <- ncvar_get(nc.f, "longitude"); lat.f <- ncvar_get(nc.f, "latitude")
  tv    <- intersect(c("valid_time", "time"),
                     c(names(nc.f$var), names(nc.f$dim)))[1]
  t.f   <- ncvar_get(nc.f, tv)

  # Read only the block covering both polygons
  li <- which(lon.f >= 182 & lon.f <= 235)
  ai <- which(lat.f >= 49  & lat.f <= 66)
  sub <- ncvar_get(nc.f, "sst",
                   start = c(min(li), min(ai), 1),
                   count = c(length(li), length(ai), -1)) - 273.15
  nc_close(nc.f)

  # as.vector: ncvar_get returns 1-D arrays, and a dim attribute on the
  # weights makes the matrix arithmetic below non-conformable.
  lon.s <- as.vector(lon.f[li]); lat.s <- as.vector(lat.f[ai])
  g   <- expand.grid(lon = lon.s, lat = lat.s)   # lon varies fastest
  m.goa <- inpoly_vec(g$lon, g$lat, goa.poly$lon, goa.poly$lat)
  m.ebs <- inpoly_vec(g$lon, g$lat, ebs.poly$lon, ebs.poly$lat)
  message(sprintf("  mask cells: GOA %d, EBS %d", sum(m.goa), sum(m.ebs)))

  mat <- matrix(sub, nrow = length(lon.s) * length(lat.s))
  rm(sub); gc()
  wt  <- as.vector(cos(g$lat * pi / 180))

  # Note the parentheses around (!is.na(x)): `!` binds looser than `*` in R,
  # so `!is.na(x) * w` would negate the product and give a wrong denominator.
  area_mean <- function(mask) {
    x <- mat[mask, , drop = FALSE]; w <- wt[mask]
    colSums(x * w, na.rm = TRUE) / colSums((!is.na(x)) * w)
  }
  dts <- as.Date(as.POSIXct(t.f, origin = "1970-01-01", tz = "UTC"))
  fig2.monthly <- data.frame(year  = as.integer(format(dts, "%Y")),
                             month = as.integer(format(dts, "%m")),
                             GOA   = area_mean(m.goa),
                             EBS   = area_mean(m.ebs))
  rm(mat); gc()
  write.csv(fig2.monthly, fig2.sst.cache, row.names = FALSE)
  message("Saved: ", fig2.sst.cache)
}

# --- Winter (Nov-Mar, year = January) mean SST, in degrees C ------------
# Raw SST rather than anomalies: panels (a)/(c) show absolute winter means.
# AR(1) is unaffected by the choice -- a winter anomaly differs from a raw
# winter mean by a constant (the same five climatological months every
# year), and detrending removes constants -- so panels (b)/(d) are identical
# either way. Years without all five months are dropped, so the partial
# winter of 1950 and the partial 2026 do not masquerade as full seasons.
fig2.winter <- fig2.monthly %>%
  mutate(win.year = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
  filter(month %in% c(11, 12, 1, 2, 3)) %>%
  group_by(year = win.year) %>%
  filter(n() == 5) %>%
  summarise(GOA = mean(GOA), EBS = mean(EBS), .groups = "drop")

# --- Rolling AR(1) on the detrended winter series (Section 3 method) -----
fig2.ar1 <- function(d, col) {
  x <- detrend_lin(d[[col]])
  data.frame(year = d$year, ar1 = roll_ar1_right(x))
}

fig2.ts <- fig2.winter %>%
  tidyr::pivot_longer(c(GOA, EBS), names_to = "region", values_to = "sst")

fig2.roll <- bind_rows(
  cbind(fig2.ar1(fig2.winter, "GOA"), region = "GOA"),
  cbind(fig2.ar1(fig2.winter, "EBS"), region = "EBS"))

# Colour encodes region, matching the GOA/EBS colours used in Figs. 3-5.
# Series colour is set directly rather than mapped, so the figure carries no
# legend; the row headers name the ecosystems. Tags are set per panel with
# labs(tag=) so the spanning row headers stay untagged.
fig2.zero <- function() geom_hline(yintercept = 0, colour = "grey70",
                                   linewidth = 0.25)
# Tags take the default top-left slot above each panel, as in Figs. 4-5;
# inside the plot area they collide with the top y tick label
fig2.panel.theme <- theme(plot.margin = margin(0.5, 1, 0.5, 1, "mm"),
                          plot.tag    = element_text(size = 9, face = "bold"))

ts_panel <- function(reg, tag) {
  ggplot(filter(fig2.ts, region == reg), aes(x = year, y = sst)) +
    geom_line(linewidth = 0.4, colour = area.colors[[reg]]) +
    geom_point(size = 0.5, colour = area.colors[[reg]]) +
    labs(x = NULL, y = "SST (°C)", tag = tag) +
    theme_grl() + fig2.panel.theme
}

ar1_panel <- function(reg, tag) {
  ggplot(filter(fig2.roll, region == reg, !is.na(ar1)), aes(x = year, y = ar1)) +
    fig2.zero() +
    geom_line(linewidth = 0.4, colour = area.colors[[reg]]) +
    geom_point(size = 0.5, colour = area.colors[[reg]]) +
    labs(x = "Year", y = "AR(1), 15-yr window", tag = tag) +
    theme_grl() + fig2.panel.theme
}

p.fig2a <- ts_panel("GOA", "(a)")
p.fig2b <- ar1_panel("GOA", "(b)")
p.fig2c <- ts_panel("EBS", "(c)")
p.fig2d <- ar1_panel("EBS", "(d)")

# Row headers span both columns, so each ecosystem name sits centred over its
# pair of panels rather than over the left-hand one only.
fig2.hdr <- function(txt)
  wrap_elements(full = grid::textGrob(txt, gp = grid::gpar(fontsize = 9)))

# GOA on the top pair and EBS on the bottom, each under its own spanning
# header. Built at GRL's full page width so it prints unscaled; the height
# keeps the panels' earlier ~0.75 height:width.
fig2.design <- "
EE
AB
FF
CD
"

p.fig2 <- p.fig2a + p.fig2b + p.fig2c + p.fig2d +
  fig2.hdr("Gulf of Alaska") + fig2.hdr("Eastern Bering Sea") +
  plot_layout(design = fig2.design, heights = c(0.04, 1, 0.04, 1))

for (ext in c("png", "pdf"))
  ggsave(paste0("./Figures/Fig_2.", ext), plot = p.fig2,
         width = grl.width.full, height = 6.1, dpi = 400, bg = "white")
message("Saved: Figures/Fig_2.png and .pdf")

# ============================================================
# SECTION 22: BOREAL LME WINTER SST AR(1) — DYNAMIC FACTOR ANALYSIS
# ============================================================
# Is the reddening seen in the GOA and EBS shared across boreal LMEs?
# Re-runs the LME DFA (Figures/lme.AR1.DFA.png) with the manuscript AR(1)
# in place of annual means and centred windows: complete Nov-Mar winters
# (year = January), linear detrend, then 15-yr right-aligned rolling AR(1),
# i.e. the Section 21 (Fig. 2) method. As in that figure, the DFA is fit to
# the LMEs alone, so comparing the GOA and EBS series with the shared trend
# is not circular. The LMEs are those in ERA5_processing_LMEs.R: LMEs north
# of 40N less six high-Arctic LMEs (which the original figure still had),
# and less the Black Sea, dropped on 2026-10-24.
#
# Ice check: ERA5 holds SST at 271.46 K (-1.69 C) under sea ice, so winter
# AR(1) in ice-covered LMEs partly tracks ice cover. The DFA is re-run
# without the LMEs that extend north of the EBS polygon (65N), and each
# series' winter ice fraction (share of ocean area at 271.46 K) is listed.
#
# ./Data/era5_sst_LME_1950_2026.nc (downloads.R Section 5) and the LME
# shapefile are read only when the monthly cache below is missing. GOA/EBS
# SST comes from the Section 21 cache, so their AR(1) matches Fig. 2.

lme.numbers <- c(1, 2, 8, 9, 18, 19, 20, 21, 22, 23, 24, 51, 52, 53, 54,
                 55, 56, 57, 58, 59, 60, 62, 63, 64)
lme.drop    <- c("Laptev Sea", "Kara Sea", "Canadian Eastern Arctic - West Greenland",
                 "Beaufort Sea", "Central Arctic", "East Siberian Sea",
                 "East Bering Sea", "Gulf of Alaska",   # EBS/GOA: study polygons
                 "Black Sea")                           # dropped 2026-10-24
ice.sst.K   <- 271.465           # ERA5 sea-ice SST is 271.46 K; margin for float noise
lme.north   <- max(ebs.poly$lat) # 65N, the northern edge of the EBS polygon

# Minimal polygon shapefile reader (no sf): one data frame of vertices per
# record, with a ring id so multi-part LMEs and holes can be masked.
read_shp_rings <- function(shp) {
  con <- file(shp, "rb"); on.exit(close(con))
  invisible(readBin(con, "raw", 100))                          # file header
  out <- list()
  repeat {
    hdr <- readBin(con, "integer", 2, size = 4, endian = "big")
    if (length(hdr) < 2) break
    rc   <- rawConnection(readBin(con, "raw", 2 * hdr[2]))    # length in 16-bit words
    type <- readBin(rc, "integer", 1, size = 4, endian = "little")
    if (type == 5) {                                           # polygon
      invisible(readBin(rc, "double", 4, size = 8, endian = "little"))  # bbox
      n     <- readBin(rc, "integer", 2, size = 4, endian = "little")   # parts, points
      parts <- readBin(rc, "integer", n[1], size = 4, endian = "little")
      xy    <- readBin(rc, "double", 2 * n[2], size = 8, endian = "little")
      out[[length(out) + 1]] <- data.frame(x = xy[c(TRUE, FALSE)],
                                           y = xy[c(FALSE, TRUE)],
                                           ring = findInterval(seq_len(n[2]) - 1, parts))
    } else {
      out[length(out) + 1] <- list(NULL)
    }
    close(rc)
  }
  out
}

# Even-odd rule across all rings, so a point in a hole sits inside two rings
in_rings <- function(x, y, rings) {
  inside <- rep(FALSE, length(x))
  for (r in split(rings, rings$ring)) {
    cand <- x >= min(r$x) & x <= max(r$x) & y >= min(r$y) & y <= max(r$y)
    if (any(cand))
      inside[cand] <- xor(inside[cand], inpoly_vec(x[cand], y[cand], r$x, r$y))
  }
  inside
}

# --- Monthly area-weighted SST and ice fraction per region (cached) ------
lme.sst.cache <- "./Output/era5_sst_lme_monthly.csv"

if (file.exists(lme.sst.cache)) {
  message("Loading cached LME monthly SST: ", lme.sst.cache)
  lme.monthly <- read.csv(lme.sst.cache)
} else {
  message("Computing LME monthly SST from ./Data/era5_sst_LME_1950_2026.nc")
  lme.dbf   <- foreign::read.dbf("./Data/LME shapefiles/LMEs66.dbf", as.is = TRUE)
  lme.rings <- read_shp_rings("./Data/LME shapefiles/LMEs66.shp")
  lme.keep  <- which(lme.dbf$LME_NUMBER %in% lme.numbers &
                     !lme.dbf$LME_NAME %in% lme.drop)

  nc.l  <- nc_open("./Data/era5_sst_LME_1950_2026.nc")
  lon.l <- as.vector(ncvar_get(nc.l, "longitude"))   # -180 to 179.5, as the shapefile
  lat.l <- as.vector(ncvar_get(nc.l, "latitude"))
  t.l   <- ncvar_get(nc.l, "valid_time")
  mat.l <- matrix(ncvar_get(nc.l, "sst"), nrow = length(lon.l) * length(lat.l))
  nc_close(nc.l)

  g.l  <- expand.grid(lon = lon.l, lat = lat.l)      # lon varies fastest, as sst
  wt.l <- cos(g.l$lat * pi / 180)
  dt.l <- as.Date(as.POSIXct(t.l, origin = "1970-01-01", tz = "UTC"))

  # Same NA-safe weighting as Section 21's area_mean(); ice is the share of
  # ocean area sitting at ERA5's sea-ice SST
  region_stats <- function(mask, region, lat.max) {
    x <- mat.l[mask, , drop = FALSE]; w <- wt.l[mask]
    ocean <- colSums((!is.na(x)) * w)
    data.frame(region = region, lat.max = lat.max, n.cells = sum(!is.na(x[, 1])),
               year  = as.integer(format(dt.l, "%Y")),
               month = as.integer(format(dt.l, "%m")),
               sst   = colSums(x * w, na.rm = TRUE) / ocean - 273.15,
               ice   = colSums((x <= ice.sst.K) * w, na.rm = TRUE) / ocean)
  }

  lme.monthly <- bind_rows(
    lapply(lme.keep, function(k)
      region_stats(in_rings(g.l$lon, g.l$lat, lme.rings[[k]]),
                   lme.dbf$LME_NAME[k], max(lme.rings[[k]]$y))),
    # Study polygons on the same 0.5-deg grid: their ice fraction, and a
    # check of this pipeline against Fig. 2's AR(1)
    region_stats(inpoly_vec(to360(g.l$lon), g.l$lat, ebs.poly$lon, ebs.poly$lat),
                 "EBS", max(ebs.poly$lat)),
    region_stats(inpoly_vec(to360(g.l$lon), g.l$lat, goa.poly$lon, goa.poly$lat),
                 "GOA", max(goa.poly$lat)))
  rm(mat.l); gc()

  write.csv(lme.monthly, lme.sst.cache, row.names = FALSE)
  message("Saved: ", lme.sst.cache)
}

# The drop list is applied again here so that it also holds for a cache
# written before an LME was dropped (the cache still carries the Black Sea)
lme.monthly <- filter(lme.monthly, !region %in% lme.drop)
lme.meta    <- distinct(lme.monthly, region, lat.max, n.cells)

# --- Winter means and rolling AR(1), as in Section 21 --------------------
winter_means <- function(d) {
  d %>%
    filter(month %in% c(11, 12, 1, 2, 3)) %>%
    mutate(year = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
    group_by(region, year) %>%
    filter(n() == 5) %>%                     # complete winters only
    summarise(across(any_of(c("sst", "ice")), mean), .groups = "drop")
}

winter_ar1 <- function(d) {
  d %>%
    group_by(region) %>%
    arrange(year, .by_group = TRUE) %>%
    mutate(ar1 = roll_ar1_right(detrend_lin(sst))) %>%
    ungroup()
}

lme.winter <- winter_means(lme.monthly)

goa.ebs.winter <- read.csv("./Output/era5_sst_goa_ebs_monthly.csv") %>%
  pivot_longer(c(GOA, EBS), names_to = "region", values_to = "sst") %>%
  winter_means()

# DFA input is the LMEs only; GOA/EBS AR(1), from Fig. 2's series, is
# compared with the fitted trend afterwards
lme.ar1   <- winter_ar1(filter(lme.winter, !region %in% c("EBS", "GOA")))
study.ar1 <- winter_ar1(goa.ebs.winter)

# Check: the 0.5-deg pipeline should reproduce Fig. 2's GOA/EBS AR(1)
lme.pipe.check <- inner_join(
  winter_ar1(filter(lme.winter, region %in% c("EBS", "GOA"))),
  study.ar1,
  by = c("region", "year"), suffix = c(".lme", ".fig2")) %>%
  filter(!is.na(ar1.lme), !is.na(ar1.fig2)) %>%
  group_by(region) %>%
  summarise(r = cor(ar1.lme, ar1.fig2),
            max.abs.diff = max(abs(ar1.lme - ar1.fig2)), .groups = "drop")
message("Check, 0.5-deg LME pipeline vs Fig. 2 GOA/EBS AR(1):")
print(lme.pipe.check)

# --- Winter ice fraction per region --------------------------------------
lme.ice <- lme.winter %>%
  group_by(region) %>%
  summarise(ice.mean  = mean(ice),
            ice.51.80 = mean(ice[year <= 1980]),
            ice.97.26 = mean(ice[year >= 1997]), .groups = "drop") %>%
  left_join(lme.meta, by = "region") %>%
  mutate(north.of.ebs = lat.max > lme.north) %>%
  arrange(desc(ice.mean))
write.csv(lme.ice, "./Output/LME_winter_ice_fraction.csv", row.names = FALSE)
message("Winter ice fraction (share of ocean area at ERA5 sea-ice SST):")
print(as.data.frame(mutate(lme.ice, across(starts_with("ice"), ~ round(.x, 3)))))

# --- One-trend DFA, all LMEs and without those north of 65N --------------
ar1.wide <- lme.ar1 %>%
  filter(!is.na(ar1)) %>%
  select(region, year, ar1) %>%
  pivot_wider(names_from = year, values_from = ar1)
ar1.mat <- as.matrix(ar1.wide[, -1])
rownames(ar1.mat) <- ar1.wide$region

# Same model, R-matrix candidates and EM settings as calculate.ar1.sd.LME.R
dfa.control <- list(minit = 200, maxit = 30000, allow.degen = FALSE,
                    conv.test.slope.tol = 0.1, abstol = 0.0001)

fit_dfa_1trend <- function(y, run) {
  R.forms <- c("diagonal and equal", "diagonal and unequal", "equalvarcov")
  fits <- lapply(R.forms, function(R)
    MARSS::MARSS(y, model = list(A = "zero", R = R, m = 1), form = "dfa",
                 z.score = TRUE, control = dfa.control, silent = TRUE))
  sel <- data.frame(run = run, R = R.forms,
                    AICc = sapply(fits, function(f) f$AICc),
                    converged = sapply(fits, function(f) f$convergence == 0),
                    min.eig.R = sapply(fits, function(f)
                      min(eigen(coef(f, type = "matrix")$R, symmetric = TRUE,
                                only.values = TRUE)$values)))
  sel$dAICc <- sel$AICc - min(sel$AICc)
  # Boundary fits pin the trend to the data instead of estimating it: in
  # "diagonal and unequal" one series' error variance goes to ~0 and the
  # trend becomes that series; in "equalvarcov" the error correlation can
  # reach its floor of -1/(n-1), making the cross-series mean noise-free.
  # Either way the error covariance R is (near) singular and the trend SE
  # collapses, and such a trend cannot show whether reddening is shared.
  # AICc is therefore compared only among converged fits whose R has all
  # eigenvalues above 0.01 (data are z-scored).
  sel$usable <- sel$converged & sel$min.eig.R > 0.01
  if (!any(sel$usable)) stop(run, ": no usable DFA fit")
  best.i <- which(sel$usable)[which.min(sel$AICc[sel$usable])]
  sel$selected <- seq_along(R.forms) == best.i
  best <- fits[[best.i]]
  ci <- MARSS::MARSSparamCIs(best)
  # With one trend, loadings and trend share an arbitrary sign: orient the
  # trend with the majority of series (loadings summing positive)
  s  <- if (sum(ci$par$Z) < 0) -1 else 1
  lo <- s * as.vector(ci$par.lowCI$Z); up <- s * as.vector(ci$par.upCI$Z)
  list(selection = sel,
       loadings  = data.frame(run = run, region = rownames(y),
                              loading = s * as.vector(ci$par$Z),
                              lower = pmin(lo, up), upper = pmax(lo, up)),
       trend     = data.frame(run = run, year = as.integer(colnames(y)),
                              trend = s * as.vector(best$states),
                              se = as.vector(best$states.se)))
}

run.labels <- c(all   = "All LMEs",
                south = "Excluding LMEs extending north of 65°N")
lme.south  <- lme.meta$region[lme.meta$lat.max <= lme.north]

message("Fitting DFA: all LMEs (", nrow(ar1.mat), " series)...")
dfa.all <- fit_dfa_1trend(ar1.mat, run.labels[["all"]])
message("Fitting DFA: without LMEs north of 65N (",
        sum(rownames(ar1.mat) %in% lme.south), " series)...")
dfa.south <- fit_dfa_1trend(ar1.mat[rownames(ar1.mat) %in% lme.south, ],
                            run.labels[["south"]])

# A trend's sign is arbitrary, and with loadings of both signs the
# sum-of-loadings rule can orient the two runs oppositely, so the ice-check
# run is aligned with the all-LMEs run before they are compared
flip_dfa <- function(d) {
  lo <- d$loadings$lower
  d$loadings$lower   <- -d$loadings$upper
  d$loadings$upper   <- -lo
  d$loadings$loading <- -d$loadings$loading
  d$trend$trend      <- -d$trend$trend
  d
}
if (cor(dfa.all$trend$trend, dfa.south$trend$trend) < 0)
  dfa.south <- flip_dfa(dfa.south)

r.trend <- cor(dfa.all$trend$trend, dfa.south$trend$trend)
message(sprintf("Shared trend, all LMEs vs without north of 65N: r = %.2f", r.trend))
print(bind_rows(dfa.all$selection, dfa.south$selection))

# --- GOA/EBS AR(1) vs the shared LME trend -------------------------------
# Modified Chelton effective sample size from Section 5, since both series
# are heavily autocorrelated 15-yr rolling statistics. The test is
# two-sided because the trend's sign is arbitrary.
study_vs_trend <- function(dfa) {
  study.ar1 %>%
    inner_join(dfa$trend, by = "year") %>%
    group_by(run, region) %>%
    summarise(ct = list(chelton_test(ar1, trend)), .groups = "drop") %>%
    mutate(r     = sapply(ct, `[[`, "r.obs"),
           n.eff = sapply(ct, `[[`, "n.eff"),
           p     = sapply(ct, function(x) 2 * pt(-abs(x$t.obs), x$df))) %>%
    select(-ct)
}
lme.study.cor <- bind_rows(study_vs_trend(dfa.all), study_vs_trend(dfa.south))
message("GOA/EBS AR(1) vs shared LME trend (modified Chelton, two-sided):")
print(as.data.frame(lme.study.cor))
write.csv(lme.study.cor, "./Output/LME_winter_AR1_DFA_EBS_GOA_correlation.csv",
          row.names = FALSE)

write.csv(bind_rows(study.ar1, lme.ar1), "./Output/LME_winter_AR1_series.csv",
          row.names = FALSE)
write.csv(bind_rows(dfa.all$selection, dfa.south$selection),
          "./Output/LME_winter_AR1_DFA_model_selection.csv", row.names = FALSE)
write.csv(bind_rows(dfa.all$loadings, dfa.south$loadings),
          "./Output/LME_winter_AR1_DFA_loadings.csv", row.names = FALSE)
write.csv(bind_rows(dfa.all$trend, dfa.south$trend),
          "./Output/LME_winter_AR1_DFA_trend.csv", row.names = FALSE)
message("Saved: Output/LME_winter_AR1_*.csv, Output/LME_winter_ice_fraction.csv")

# --- Figures ---------------------------------------------------------------
# LMEs are neutral grey; GOA/EBS keep their Fig. 2 colours.
lme_label <- function(r) recode(r, EBS = "Eastern Bering Sea", GOA = "Gulf of Alaska")
lme.order <- lme_label(dfa.all$loadings$region[order(dfa.all$loadings$loading)])
lme.panel.theme <- theme(plot.tag = element_text(size = 9, face = "bold"))

# DFA trend units are arbitrary, so trends are shown standardized, with the
# SE scaled by the same factor
std_trend <- function(tr) {
  tr %>%
    group_by(run) %>%
    mutate(k = sd(trend), z = (trend - mean(trend)) / k,
           lo = z - 1.96 * se / k, hi = z + 1.96 * se / k) %>%
    ungroup()
}
fmt_p <- function(p) ifelse(p < 0.01, "p < 0.01", sprintf("p = %.2f", p))

dfa_loadings_panel <- function(ld, tag) {
  ld %>%
    mutate(label = factor(lme_label(region), levels = lme.order)) %>%
    ggplot(aes(x = label, y = loading)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.25) +
    geom_col(fill = "grey65", width = 0.7) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.3, linewidth = 0.3) +
    coord_flip() +
    labs(x = NULL, y = "Loading on shared trend", tag = tag) +
    theme_grl() + lme.panel.theme
}

# Shared LME trend with the GOA/EBS AR(1) series laid over it, all
# standardized; the legend carries each series' r with the trend
dfa_overlay_panel <- function(dfa, tag) {
  tr <- std_trend(dfa$trend)
  st <- study.ar1 %>%
    filter(year %in% tr$year) %>%
    group_by(region) %>%
    mutate(z = (ar1 - mean(ar1)) / sd(ar1)) %>%
    ungroup() %>%
    mutate(series = lme_label(region))
  cr   <- filter(lme.study.cor, run == dfa$trend$run[1])
  cols <- c("Shared LME trend"   = "black",
            "Eastern Bering Sea" = area.colors[["EBS"]],
            "Gulf of Alaska"     = area.colors[["GOA"]])
  labs.r <- setNames(sprintf("%s (r = %.2f, %s)", lme_label(cr$region), cr$r,
                             fmt_p(cr$p)), lme_label(cr$region))
  ggplot() +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
    geom_ribbon(data = tr, aes(x = year, ymin = lo, ymax = hi), fill = "grey85") +
    geom_line(data = st, aes(x = year, y = z, colour = series), linewidth = 0.4) +
    geom_line(data = tr, aes(x = year, y = z, colour = "Shared LME trend"),
              linewidth = 0.6) +
    scale_colour_manual(values = cols, breaks = names(cols), name = NULL,
                        labels = c("Shared LME trend" = "Shared LME trend (±1.96 SE)",
                                   labs.r[names(cols)[-1]])) +
    labs(x = "Year (end of 15-yr window)", y = "Winter SST AR(1), standardized",
         tag = tag) +
    theme_grl() + lme.panel.theme
}

p.lme.dfa <- (dfa_loadings_panel(dfa.all$loadings, "(a)") |
                dfa_overlay_panel(dfa.all, "(b)")) +
  plot_layout(widths = c(1, 1.15), guides = "collect") &
  theme(legend.position = "bottom")

ggsave("./Figures/LME_winter_AR1_DFA.png", plot = p.lme.dfa,
       width = grl.width.full, height = 3.4, dpi = 400, bg = "white")
message("Saved: Figures/LME_winter_AR1_DFA.png")

# Ice check: both runs' loadings and trends on shared axes
run.colors <- setNames(c("#2a78d6", "#eb6834"), run.labels)

p.ice.a <- bind_rows(dfa.all$loadings, dfa.south$loadings) %>%
  mutate(label = factor(lme_label(region), levels = lme.order),
         run   = factor(run, levels = run.labels)) %>%
  ggplot(aes(x = label, y = loading, colour = run)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.25) +
  geom_pointrange(aes(ymin = lower, ymax = upper),
                  position = position_dodge(width = 0.6),
                  size = 0.12, linewidth = 0.3) +
  scale_colour_manual(values = run.colors, name = NULL, guide = "none") +
  coord_flip() +
  labs(x = NULL, y = "Loading on shared trend", tag = "(a)") +
  theme_grl() + lme.panel.theme

p.ice.b <- std_trend(bind_rows(dfa.all$trend, dfa.south$trend)) %>%
  mutate(run = factor(run, levels = run.labels)) %>%
  ggplot(aes(x = year, y = z, colour = run, fill = run)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.4) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.15, vjust = 1.6, size = 7 / .pt,
           label = sprintf("r = %.2f", r.trend)) +
  scale_colour_manual(values = run.colors, name = NULL) +
  scale_fill_manual(values = run.colors, name = NULL) +
  labs(x = "Year (end of 15-yr window)", y = "Shared trend, standardized",
       tag = "(b)") +
  theme_grl() + lme.panel.theme

p.lme.ice <- (p.ice.a | p.ice.b) +
  plot_layout(widths = c(1, 1.15), guides = "collect") &
  theme(legend.position = "bottom")

ggsave("./Figures/LME_winter_AR1_DFA_ice_check.png", plot = p.lme.ice,
       width = grl.width.full, height = 3.8, dpi = 400, bg = "white")
message("Saved: Figures/LME_winter_AR1_DFA_ice_check.png")

# Diagnostic: GOA/EBS, then the DFA inputs ordered by loading, each with its
# winter ice fraction
wrap_name <- function(x, width = 22)
  vapply(strwrap(x, width, simplify = FALSE), paste, "", collapse = "\n")

lme.series.dat <- bind_rows(study.ar1, lme.ar1) %>%
  filter(!is.na(ar1)) %>%
  left_join(select(lme.ice, region, ice.mean, north.of.ebs), by = "region") %>%
  mutate(strip = paste0(wrap_name(lme_label(region)), "\nice ",
                        round(100 * ice.mean), "%",
                        ifelse(north.of.ebs, ", >65°N", "")),
         col   = ifelse(region %in% names(area.colors),
                        area.colors[region], "grey20"))
lme.series.dat$strip <- factor(
  lme.series.dat$strip,
  levels = unique(lme.series.dat$strip[order(match(
    lme_label(lme.series.dat$region),
    c("Eastern Bering Sea", "Gulf of Alaska", rev(lme.order))))]))

p.lme.series <- ggplot(lme.series.dat, aes(x = year, y = ar1)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_line(aes(colour = col), linewidth = 0.35) +
  scale_colour_identity() +
  facet_wrap(~ strip, ncol = 6) +
  labs(x = "Year (end of 15-yr window)", y = "Winter SST AR(1), 15-yr window") +
  theme_grl(base_size = 7)

ggsave("./Figures/LME_winter_AR1_series.png", plot = p.lme.series,
       width = grl.width.full, height = 5.0, dpi = 400, bg = "white")
message("Saved: Figures/LME_winter_AR1_series.png")

# ============================================================
# SECTION 23: CMIP6 WINTER SST AR(1) — SSP2-4.5 vs PREINDUSTRIAL CONTROL
# ============================================================
# Is increased reddening an expression of climate change? Replots
# CMIP6SST.AR1.png (CMIP6.ar1.sd.R) with the manuscript AR(1): Nov-Mar means
# (year = January) over this study's GOA and EBS polygons, cos(lat)
# weighted, then 15-yr right-aligned rolling AR(1). Each of the 20 SSP2-4.5
# models is paired with its own piControl run (stored in its SSP5-8.5 file)
# and both are processed identically; models are averaged with the
# region-specific skill weights from CMIP6-attribution.
#
# As for the observed series (Section 21), each model series is linearly
# detrended over its full length (winters 1851-2099) before the rolling
# AR(1). Forced warming is curved over 250 years, but what a straight line
# leaves within 15-yr windows barely matters: the loess detrend used in
# CMIP6.ar1.sd.R changes the weighted mean AR(1) by at most 0.02.
# piControl years (1850-2099) are labels only.
#
# ./Data/CMIP6 (downloads.R Section 6) is read only when the monthly cache
# below is missing. The GOA polygon differs from the smaller coastal GOA box
# used to derive the model weights; the EBS polygons are identical.

cmip6.dir   <- "./Data/CMIP6"
cmip6.cache <- "./Output/cmip6_sst_ebs_goa_monthly.csv"

if (file.exists(cmip6.cache)) {
  message("Loading cached CMIP6 GOA/EBS monthly SST: ", cmip6.cache)
  cmip6.monthly <- read.csv(cmip6.cache)
} else {
  message("Computing CMIP6 GOA/EBS monthly SST from ", cmip6.dir)
  cmip6.models <- sub("_245\\.nc$", "", list.files(file.path(cmip6.dir, "ssp245"),
                                                    pattern = "_245\\.nc$"))
  cmip6.monthly <- bind_rows(lapply(cmip6.models, function(model) {
    runs <- c(hist_ssp245 = file.path(cmip6.dir, "ssp245", paste0(model, "_245.nc")),
              piControl   = file.path(cmip6.dir, "ssp585", paste0(model, ".nc")))
    bind_rows(lapply(names(runs), function(ex) {
      nc  <- nc_open(runs[[ex]])
      j   <- match(ex, ncvar_get(nc, "experiment"))
      if (is.na(j)) stop(ex, " not found in ", runs[[ex]])
      lon <- as.vector(ncvar_get(nc, "lon")); lat <- as.vector(ncvar_get(nc, "lat"))
      dts <- as.Date(ncvar_get(nc, "time"), origin = "1970-01-01")
      tos <- ncvar_get(nc, "tos", start = c(j, 1, 1, 1), count = c(1, -1, -1, -1))
      nc_close(nc)
      if (max(tos, na.rm = TRUE) > 200) tos <- tos - 273.15   # K -> C

      g   <- expand.grid(lon = lon, lat = lat)   # lon varies fastest, as tos
      mat <- matrix(tos, nrow = nrow(g))
      wt  <- cos(g$lat * pi / 180)
      # Same NA-safe area weighting as Section 21's area_mean()
      area_mean <- function(mask) {
        x <- mat[mask, , drop = FALSE]; w <- wt[mask]
        colSums(x * w, na.rm = TRUE) / colSums((!is.na(x)) * w)
      }
      data.frame(model = model, experiment = ex,
                 year  = as.integer(format(dts, "%Y")),
                 month = as.integer(format(dts, "%m")),
                 EBS = area_mean(inpoly_vec(g$lon, g$lat, ebs.poly$lon, ebs.poly$lat)),
                 GOA = area_mean(inpoly_vec(g$lon, g$lat, goa.poly$lon, goa.poly$lat)))
    }))
  }))
  write.csv(cmip6.monthly, cmip6.cache, row.names = FALSE)
  message("Saved: ", cmip6.cache)
}

# Check: every run should be 3000 consecutive months, Jan 1850 - Dec 2099
cmip6.span <- cmip6.monthly %>%
  group_by(model, experiment) %>%
  summarise(ok = n() == 3000 && all(diff(12 * year + month) == 1) &&
              min(year) == 1850 && max(year) == 2099, .groups = "drop")
if (!all(cmip6.span$ok))
  stop("CMIP6 runs with unexpected time axes: ",
       paste(with(filter(cmip6.span, !ok), paste(model, experiment)), collapse = ", "))
message(sprintf("CMIP6: %d models x %d experiments, all Jan 1850 - Dec 2099",
                n_distinct(cmip6.monthly$model), n_distinct(cmip6.monthly$experiment)))

# --- Winter means, linear detrend, rolling AR(1) ----------------------------
cmip6.ar1 <- cmip6.monthly %>%
  pivot_longer(c(EBS, GOA), names_to = "region", values_to = "sst") %>%
  filter(month %in% c(11, 12, 1, 2, 3)) %>%
  mutate(year = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
  group_by(model, experiment, region, year) %>%
  filter(n() == 5) %>%                           # complete winters only
  summarise(sst = mean(sst), .groups = "drop_last") %>%
  arrange(year, .by_group = TRUE) %>%
  mutate(ar1 = roll_ar1_right(detrend_lin(sst))) %>%
  ungroup()

# --- Skill-weighted mean across models --------------------------------------
cmip6.wts <- read.csv(file.path(cmip6.dir, "normalized_CMIP6_weights.csv")) %>%
  filter(region %in% c("Eastern_Bering_Sea", "Gulf_of_Alaska")) %>%
  mutate(region = recode(region, Eastern_Bering_Sea = "EBS", Gulf_of_Alaska = "GOA")) %>%
  select(region, model, weight = normalized_weight)

missing.wts <- setdiff(unique(cmip6.ar1$model), cmip6.wts$model)
if (length(missing.wts)) stop("No weights for: ", paste(missing.wts, collapse = ", "))

cmip6.wtd <- cmip6.ar1 %>%
  filter(!is.na(ar1)) %>%
  inner_join(cmip6.wts, by = c("region", "model")) %>%
  group_by(experiment, region, year) %>%
  summarise(ar1.wmean = weighted.mean(ar1, weight),
            ar1.wsd   = sqrt(sum(weight * (ar1 - weighted.mean(ar1, weight))^2) /
                               sum(weight)),
            n.models  = n(), .groups = "drop")

# Forced minus control, per model: mean AR(1) over each period of the forced
# run against the model's own mean control AR(1), then weighted across models
cmip6.ctrl <- cmip6.ar1 %>%
  filter(experiment == "piControl", !is.na(ar1)) %>%
  group_by(model, region) %>%
  summarise(control = mean(ar1), .groups = "drop")

cmip6.change <- bind_rows(lapply(list(c(1965, 2026), c(2012, 2026), c(2070, 2099)),
                                 function(p) {
  cmip6.ar1 %>%
    filter(experiment == "hist_ssp245", year >= p[1], year <= p[2]) %>%
    group_by(model, region) %>%
    summarise(forced = mean(ar1), .groups = "drop") %>%
    inner_join(cmip6.ctrl, by = c("model", "region")) %>%
    inner_join(cmip6.wts,  by = c("model", "region")) %>%
    group_by(region) %>%
    summarise(period          = paste(p, collapse = "-"),
              forced.wmean    = weighted.mean(forced, weight),
              control.wmean   = weighted.mean(control, weight),
              diff.wmean      = weighted.mean(forced - control, weight),
              n.models.higher = sum(forced > control),
              n.models        = n(), .groups = "drop")
}))
message("CMIP6 winter AR(1), SSP2-4.5 vs each model's own control (weighted):")
print(as.data.frame(mutate(cmip6.change, across(ends_with("wmean"), ~ round(.x, 3)))))

write.csv(cmip6.wtd, "./Output/CMIP6_winter_AR1_weighted_mean.csv", row.names = FALSE)
write.csv(cmip6.change, "./Output/CMIP6_winter_AR1_ssp245_vs_piControl.csv",
          row.names = FALSE)

# --- Figure -------------------------------------------------------------------
# Weighted model mean, with a +/- 1 weighted SD band across models
cmip6.cols <- c(piControl = "#2a78d6", hist_ssp245 = "#eb6834")
cmip6.labs <- c(piControl = "Preindustrial control", hist_ssp245 = "Historical + SSP2-4.5")

p.cmip6 <- cmip6.wtd %>%
  mutate(region     = factor(region, levels = c("GOA", "EBS"),
                             labels = c("Gulf of Alaska", "Eastern Bering Sea")),
         experiment = factor(experiment, levels = names(cmip6.cols))) %>%
  ggplot(aes(x = year, y = ar1.wmean, colour = experiment, fill = experiment)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_ribbon(aes(ymin = ar1.wmean - ar1.wsd, ymax = ar1.wmean + ar1.wsd),
              alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.4) +
  facet_wrap(~ region, nrow = 1) +
  scale_colour_manual(values = cmip6.cols, labels = cmip6.labs, name = NULL) +
  scale_fill_manual(values = cmip6.cols, labels = cmip6.labs, name = NULL) +
  labs(x = "Year (end of 15-yr window)",
       y = "Winter SST AR(1), weighted model mean") +
  theme_grl() +
  theme(legend.position = "bottom")

ggsave("./Figures/CMIP6_winter_AR1_ssp245_piControl.png", plot = p.cmip6,
       width = grl.width.full, height = 3.0, dpi = 400, bg = "white")
message("Saved: Figures/CMIP6_winter_AR1_ssp245_piControl.png")

# ============================================================
# SECTION 24: MANUSCRIPT FIGURE 3 — LME DFA (a-b) + CMIP6 AR(1) (c-d)
# ============================================================
# Top row, Section 22: (a) boreal-LME loadings on the shared winter AR(1)
# trend, (b) that trend with the GOA/EBS AR(1) laid over it. Bottom row,
# Section 23: CMIP6 winter AR(1), SSP2-4.5 vs preindustrial control, for
# (c) GOA and (d) EBS on a common y axis, with the observed (ERA5, Fig. 2)
# AR(1) for each region added. Each row keeps its own legend, so the rows
# are assembled separately and then stacked.

fig3.legend.theme <- theme(legend.position    = "bottom",
                           legend.margin      = margin(0, 0, 0, 0),
                           legend.box.spacing = unit(1, "mm"))

fig3.row1 <- (dfa_loadings_panel(dfa.all$loadings, "(a)") |
                dfa_overlay_panel(dfa.all, "(b)")) +
  plot_layout(widths = c(1, 1.15), guides = "collect") &
  fig3.legend.theme

fig3.obs <- filter(study.ar1, !is.na(ar1))

fig3.cmip6.ylim <- range(c(cmip6.wtd$ar1.wmean - cmip6.wtd$ar1.wsd,
                           cmip6.wtd$ar1.wmean + cmip6.wtd$ar1.wsd, fig3.obs$ar1))

# Observed series join the colour legend; the fill scale carries the same
# levels (observed unfilled) so the two legends merge into one
fig3.levels <- c(names(cmip6.cols), "observed")
fig3.cols   <- c(cmip6.cols, observed = "black")
fig3.labs   <- c(cmip6.labs, observed = "Observed (ERA5)")

# One region per panel, so each carries its own tag; the region name sits in
# a strip as in the standalone CMIP6 figure. `observed = FALSE` leaves out the
# ERA5 series (and its legend key) on the same axes, for the first step of
# the slide build in Section 27.
cmip6_panel <- function(reg, reg.label, tag, y.title = TRUE, observed = TRUE) {
  levs <- if (observed) fig3.levels else names(cmip6.cols)
  cmip6.wtd %>%
    filter(region == reg) %>%
    mutate(experiment = factor(experiment, levels = names(cmip6.cols)),
           panel      = reg.label) %>%
    ggplot(aes(x = year, y = ar1.wmean, colour = experiment, fill = experiment)) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
    geom_ribbon(aes(ymin = ar1.wmean - ar1.wsd, ymax = ar1.wmean + ar1.wsd),
                alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.4) +
    { if (observed)
        geom_line(data = filter(fig3.obs, region == reg),
                  aes(x = year, y = ar1, colour = "observed"),
                  inherit.aes = FALSE, linewidth = 0.5) } +
    facet_wrap(~ panel) +
    scale_colour_manual(values = fig3.cols, limits = levs,
                        labels = fig3.labs[levs], name = NULL) +
    scale_fill_manual(values = c(cmip6.cols, observed = NA), limits = levs,
                      labels = fig3.labs[levs], name = NULL) +
    coord_cartesian(ylim = fig3.cmip6.ylim) +
    labs(x = "Year (end of 15-yr window)",
         y = if (y.title) "Winter SST AR(1), 15-yr window" else NULL,
         tag = tag) +
    theme_grl() + lme.panel.theme
}

fig3.row2 <- (cmip6_panel("GOA", "Gulf of Alaska", "(c)") |
                cmip6_panel("EBS", "Eastern Bering Sea", "(d)", y.title = FALSE)) +
  plot_layout(guides = "collect") &
  fig3.legend.theme

p.fig3 <- wrap_elements(full = fig3.row1) / wrap_elements(full = fig3.row2) +
  plot_layout(heights = c(1.15, 1))

ggsave("./Figures/Fig_3.png", plot = p.fig3,
       width = grl.width.full, height = 6.2, dpi = 400, bg = "white")
message("Saved: Figures/Fig_3.png")

# ============================================================
# SECTION 25: MANUSCRIPT FIGURE 4 — SST AR(1) and AL SLP SD
# ============================================================
# (a) Section 17's cellwise regression of SST AR(1) on AL SLP SD. (b) GOA
# and (c) EBS: 15-yr rolling AL SLP SD and SST AR(1) on dual axes, as in
# Section 5 but from complete winters only, like Figs. 2-3. Both panels use
# one AR(1) range and one AL SD range, so the axes match across the row and
# each axis title is drawn once: AR(1) at left, AL SD at right, year beneath.
# The figure is built at GRL's full page width (190 mm), so it prints with
# no scaling and 8-pt text stays 8 pt. The map row is taller than the
# time-series row; the map keeps its projection's shape and is centred.
# Saved as PNG and as a PDF at the same physical size, for checking font
# sizes at 100% zoom.

# Section 17's map, redrawn with 6-pt area labels: at this panel size the
# default 7-pt labels run over the EBS polygon and the AL box
p.fig4a <- ps_regression_map(sst.ar1.reg.grid,
                             fill.name  = expression(beta~"(AR(1) per SD)"),
                             col.lim    = col.lim.sst,
                             label.size = 6 / .pt) +
  labs(tag = "(a)") +
  theme(plot.tag = element_text(size = 9, face = "bold"))

# --- Complete winters only (all five Nov-Mar months) ------------------------
# SST AR(1) is Fig. 2's series (Section 21). The AL series drops the partial
# winter of 1950 before the rolling SD, so both series start in 1965.
fig4.al <- al.monthly %>%
  mutate(year = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
  filter(month %in% c(11, 12, 1, 2, 3)) %>%
  group_by(year) %>%
  filter(n() == 5) %>%
  summarise(SLP = mean(SLP), .groups = "drop") %>%
  arrange(year) %>%
  mutate(AL.sd = as.numeric(scale(roll_sd(SLP))))

fig4.dat <- fig2.roll %>%
  pivot_wider(names_from = region, values_from = ar1, names_glue = "{region}.ar1") %>%
  inner_join(select(fig4.al, year, AL.sd), by = "year") %>%
  filter(!is.na(GOA.ar1), !is.na(EBS.ar1), !is.na(AL.sd))

fig4.chel.goa <- chelton_test(fig4.dat$GOA.ar1, fig4.dat$AL.sd)
fig4.chel.ebs <- chelton_test(fig4.dat$EBS.ar1, fig4.dat$AL.sd)
message(sprintf("Fig. 4, complete winters %d-%d: GOA r = %.2f, p = %.3f; EBS r = %.2f, p = %.3f",
                min(fig4.dat$year), max(fig4.dat$year),
                fig4.chel.goa$r.obs, fig4.chel.goa$pval,
                fig4.chel.ebs$r.obs, fig4.chel.ebs$pval))

fig4.al.sd.range <- range(fig4.dat$AL.sd)
fig4.ar1.range   <- range(c(fig4.dat$GOA.ar1, fig4.dat$EBS.ar1))
fig4.k <- diff(fig4.ar1.range) / diff(fig4.al.sd.range)   # AL SD onto the AR(1) axis
fig4.b <- fig4.ar1.range[1] - fig4.k * fig4.al.sd.range[1]

# --- Shared by Figs. 4-5 -----------------------------------------------------
# One dual-axis panel: a region's 15-yr AR(1) on the left axis and AL SLP SD
# on the right, mapped onto the AR(1) axis by k and b. `d` holds year,
# GOA.ar1, EBS.ar1 and AL.sd; `series` names the GOA, EBS and AL series.
# Both panels of a figure carry all three series in their scales, so their
# legends are identical and collect into one.
dual_ar1_panel <- function(d, reg, reg.label, chel, tag, series, k, b, ar1.range,
                           left.title = NULL, right.title = NULL) {
  cols   <- setNames(c(area.colors[["GOA"]], area.colors[["EBS"]], "grey30"), series)
  ltys   <- setNames(c("solid", "solid", "dashed"), series)
  shapes <- setNames(c(16, 16, 1), series)
  d.long <- bind_rows(
    data.frame(year = d$year, y = d[[paste0(reg, ".ar1")]], series = series[[reg]]),
    data.frame(year = d$year, y = k * d$AL.sd + b, series = series[["AL"]])) %>%
    mutate(panel = reg.label)
  lbl <- sprintf("r = %.2f, p = %.3f\nN* = %.1f", chel$r.obs, chel$pval, chel$n.eff)

  # show.legend = TRUE: ggplot otherwise keys only the series present in
  # each panel, and the two legends would then differ and not collect
  ggplot(d.long, aes(x = year, y = y, colour = series, linetype = series,
                     shape = series)) +
    geom_line(linewidth = 0.4, show.legend = TRUE) +
    geom_point(size = 0.8, show.legend = TRUE) +
    annotate("text", x = min(d.long$year), y = -Inf, label = lbl, hjust = 0,
             vjust = -0.35, size = 7 / .pt, lineheight = 1) +
    facet_wrap(~ panel) +
    scale_colour_manual(values = cols, limits = unname(series), name = NULL) +
    scale_linetype_manual(values = ltys, limits = unname(series), name = NULL) +
    scale_shape_manual(values = shapes, limits = unname(series), name = NULL) +
    scale_y_continuous(name = left.title, limits = ar1.range,
                       sec.axis = sec_axis(~ (. - b) / k, name = right.title)) +
    labs(x = "Year (end of 15-yr window)", tag = tag) +
    theme_grl() +
    theme(plot.tag = element_text(size = 9, face = "bold"))
}

# Assemble and save a three-panel figure at GRL's full page width (190 mm),
# so it prints unscaled: (a) map on top, centred; (b)-(c) below with one
# legend and shared axis titles. Panel sizes are in inches: (b)-(c) are as
# wide as two dual-axis panels allow within 190 mm and 0.71 as tall as
# wide; the map is taller and keeps its projection's aspect. Saved as PNG
# and as a PDF at the same physical size, for checking fonts at 100% zoom.
save_map_dual_figure <- function(p.map, p.b, p.c, file.stem,
                                 map.h = 2.6, dual.w = 2.75, dual.h = 1.95) {
  map.w <- map.h * diff(p.map$coordinates$limits$x) /
                   diff(p.map$coordinates$limits$y)
  row1 <- p.map +
    plot_layout(widths = unit(map.w, "in"), heights = unit(map.h, "in"))
  row2 <- (p.b | p.c) +
    plot_layout(widths  = unit(rep(dual.w, 2), "in"),
                heights = unit(dual.h, "in"),
                guides = "collect", axis_titles = "collect_x") &
    theme(legend.position    = "bottom",
          legend.margin      = margin(0, 0, 0, 0),
          legend.box.spacing = unit(1, "mm"))
  # Each row: its panel plus the space its labels, strip, colour bar and
  # legend need around it
  row.h <- c(map.h + 0.80, dual.h + 1.00)
  fig <- wrap_elements(full = row1) / wrap_elements(full = row2) +
    plot_layout(heights = row.h)
  # Standard pdf() device: cairo_pdf needs XQuartz, which this machine lacks
  for (ext in c("png", "pdf"))
    ggsave(paste0(file.stem, ".", ext), plot = fig, width = grl.width.full,
           height = sum(row.h), dpi = 400, bg = "white")
  message(sprintf("Saved: %s.png and .pdf (%.0f x %.0f mm)", file.stem,
                  grl.width.full * 25.4, sum(row.h) * 25.4))
  invisible(fig)
}

fig4.series <- c(GOA = "Gulf of Alaska SST AR(1)",
                 EBS = "Eastern Bering Sea SST AR(1)",
                 AL  = "AL SLP SD")

p.fig4 <- save_map_dual_figure(
  p.fig4a,
  dual_ar1_panel(fig4.dat, "GOA", "Gulf of Alaska", fig4.chel.goa, "(b)",
                 fig4.series, fig4.k, fig4.b, fig4.ar1.range,
                 left.title = "SST AR(1)"),
  dual_ar1_panel(fig4.dat, "EBS", "Eastern Bering Sea", fig4.chel.ebs, "(c)",
                 fig4.series, fig4.k, fig4.b, fig4.ar1.range,
                 right.title = "AL SLP SD (z-scored)"),
  "./Figures/Fig_4")

# ============================================================
# SECTION 26: MANUSCRIPT FIGURE 5 — MLD and AL SLP
# ============================================================
# Same layout and size as Fig. 4. (a) Section 6's cellwise regression of
# winter MLD anomaly on winter AL SLP anomaly. (b) GOA and (c) EBS: 15-yr
# rolling MLD AR(1), from Section 7's detrended winter MLD anomalies, with
# the complete-winter AL SLP SD used in Fig. 4.
# Complete winters only: ORAS5 starts in Jan 1958, so winter 1958 (Jan-Mar)
# is dropped and MLD AR(1) starts in 1973. Winter 2026 is kept: the ORAS5
# update in downloads.R Section 4 requested Jan-Mar 2026, but the cached
# winter series cannot confirm that March is present.

p.fig5a <- ps_regression_map(mld.reg.grid,
                             fill.name  = expression(beta~"(m / hPa)"),
                             col.lim    = col.lim.mld,
                             label.size = 6 / .pt) +
  labs(tag = "(a)") +
  theme(plot.tag = element_text(size = 9, face = "bold"))

fig5.dat <- mld.win %>%
  filter(year > 1958) %>%
  arrange(year) %>%
  mutate(GOA.ar1 = roll_ar1_right(GOA),
         EBS.ar1 = roll_ar1_right(EBS)) %>%
  select(year, GOA.ar1, EBS.ar1) %>%
  inner_join(select(fig4.al, year, AL.sd), by = "year") %>%
  filter(!is.na(GOA.ar1), !is.na(EBS.ar1), !is.na(AL.sd))

fig5.chel.goa <- chelton_test(fig5.dat$GOA.ar1, fig5.dat$AL.sd)
fig5.chel.ebs <- chelton_test(fig5.dat$EBS.ar1, fig5.dat$AL.sd)
message(sprintf("Fig. 5, complete winters %d-%d: GOA r = %.2f, p = %.3f; EBS r = %.2f, p = %.3f",
                min(fig5.dat$year), max(fig5.dat$year),
                fig5.chel.goa$r.obs, fig5.chel.goa$pval,
                fig5.chel.ebs$r.obs, fig5.chel.ebs$pval))

fig5.ar1.range <- range(c(fig5.dat$GOA.ar1, fig5.dat$EBS.ar1))
fig5.k <- diff(fig5.ar1.range) / diff(range(fig5.dat$AL.sd))
fig5.b <- fig5.ar1.range[1] - fig5.k * min(fig5.dat$AL.sd)
fig5.series <- c(GOA = "Gulf of Alaska MLD AR(1)",
                 EBS = "Eastern Bering Sea MLD AR(1)",
                 AL  = "AL SLP SD")

p.fig5 <- save_map_dual_figure(
  p.fig5a,
  dual_ar1_panel(fig5.dat, "GOA", "Gulf of Alaska", fig5.chel.goa, "(b)",
                 fig5.series, fig5.k, fig5.b, fig5.ar1.range,
                 left.title = "MLD AR(1)"),
  dual_ar1_panel(fig5.dat, "EBS", "Eastern Bering Sea", fig5.chel.ebs, "(c)",
                 fig5.series, fig5.k, fig5.b, fig5.ar1.range,
                 right.title = "AL SLP SD (z-scored)"),
  "./Figures/Fig_5")

# ============================================================
# SECTION 27: PRESENTATION FIGURES — slide versions of Figs. 1-5
# ============================================================
# Versions of the manuscript figures for a PowerPoint talk, written to
# ./presentation_figs. Each is drawn at the size it will be shown on a 16:9
# slide (13.33 x 7.5 in): 5.75 in tall, which fills the slide below a title,
# and at most 12.3 in wide. Inserted at 100%, the text is the point size it
# shows at -- 18-pt axis titles, 16-pt tick labels -- legible from the back
# of a room. Compared with the manuscript versions:
#   - Multi-panel figures are split so each slide carries one result, and
#     panel tags are dropped, as there is no caption for them to refer to.
#   - Strokes are heavier and the CMIP6 bands darker, to survive a projector;
#     facet strips lose their grey boxes and read as panel titles.
#   - Fig. 3 opens with a map of the DFA's LMEs, and its CMIP6 panels come
#     as a two-step build: models first, then the observed series added on
#     identical axes, so the step doesn't jump.
# The panels come from the manuscript builders (Sections 21-26), restyled,
# so data, colours and statistics stay identical to the manuscript.
# PNG at 300 dpi, which PowerPoint inserts at its true size.
# Requires Sections 1-7, 17 and 21-26.

talk.dir <- "./presentation_figs"
dir.create(talk.dir, showWarnings = FALSE)

talk.w <- 12.3    # in: slide width less margins
talk.h <- 5.75    # in: slide height less a title
talk.regions <- c(GOA = "Gulf of Alaska", EBS = "Eastern Bering Sea")

theme_talk <- function(base_size = 18) {
  theme_grl(base_size) +
    theme(axis.text          = element_text(size = base_size - 2, colour = "black"),
          axis.ticks         = element_line(linewidth = 0.5, colour = "black"),
          axis.ticks.length  = unit(2, "mm"),
          legend.text        = element_text(size = base_size - 2),
          legend.key.width   = unit(12, "mm"),
          legend.position    = "bottom",
          legend.margin      = margin(0, 0, 0, 0),
          legend.box.spacing = unit(2, "mm"),
          panel.grid.major   = element_line(colour = "grey90", linewidth = 0.4),
          panel.border       = element_rect(colour = "black", linewidth = 0.8, fill = NA),
          plot.title         = element_text(size = base_size + 2, hjust = 0.5),
          strip.background   = element_blank(),
          strip.text         = element_text(size = base_size + 2,
                                            margin = margin(0, 0, 2, 0, "mm")),
          plot.margin        = margin(2, 4, 2, 4, "mm"))
}

# Restyle a manuscript panel for a slide: thicker strokes and points,
# annotation text scaled from the manuscript's 7 pt to 16 pt, darker bands,
# no panel tag and the slide theme. Layers are changed in place, so pass a
# panel built for the slide, never one a manuscript figure still uses.
talkify <- function(p, line.k = 2.5, text.k = 16 / 7, alpha.k = 1.7,
                    base_size = 18) {
  for (l in p$layers) {
    ap <- l$aes_params
    if (inherits(l$geom, "GeomText")) {
      if (!is.null(ap$size)) ap$size <- ap$size * text.k
    } else {
      for (a in intersect(c("linewidth", "size"), names(ap))) ap[[a]] <- ap[[a]] * line.k
      if (!is.null(ap$alpha)) ap$alpha <- min(1, ap$alpha * alpha.k)
    }
    l$aes_params <- ap
  }
  p + labs(tag = NULL) + theme_talk(base_size)
}

talk_save <- function(p, name, width = talk.w, height = talk.h, bg = "white") {
  f <- file.path(talk.dir, paste0(name, ".png"))
  ggsave(f, plot = p, width = width, height = height, dpi = 300, bg = bg)
  message(sprintf("Saved: %s (%.2f x %.2f in)", f, width, height))
}

# --- Maps: Figs. 1, 4a, 5a ---------------------------------------------------
# ps_regression_map() at slide scale, with the colour bar upright at the
# right so the map takes the full height. The figure width is solved from
# the map's fixed aspect and the measured width of everything else (labels,
# colour bar), so the saved figure has no slack beside the map.
# `legend.side = "bottom"` lays the colour bar flat under the map instead,
# its title to the left
talk_map <- function(grid, fill.name, col.lim, ..., legend.side = "right") {
  bottom <- legend.side == "bottom"
  ps_regression_map(grid, fill.name = fill.name, col.lim = col.lim,
                    label.size = 14 / .pt, grat.size = 15 / .pt,
                    line.scale = 2.4, ...) +
    guides(fill = guide_colourbar(theme = theme(
      legend.title.position = if (bottom) "left" else "top",
      legend.key.width      = unit(if (bottom) 90 else 6, "mm"),
      legend.key.height     = unit(if (bottom) 6 else 90, "mm"),
      legend.frame          = element_rect(colour = "black", linewidth = 0.5),
      legend.ticks          = element_line(colour = "black", linewidth = 0.5),
      legend.ticks.length   = unit(1.5, "mm")))) +
    theme(legend.position  = legend.side,
          legend.direction = if (bottom) "horizontal" else "vertical",
          legend.title     = element_text(size = 16, vjust = if (bottom) 0.75,
                                          hjust = if (bottom) 1),
          legend.text      = element_text(size = 16),
          legend.box.spacing = unit(4, "mm"),
          plot.margin      = margin(2, 2, 2, 2, "mm"))
}

talk_map_width <- function(p, height = talk.h) {
  gt   <- ggplotGrob(p)
  fixd <- function(u, conv) sum(conv(u[grid::unitType(u) != "null"], "in",
                                     valueOnly = TRUE))
  asp  <- diff(p$coordinates$limits$x) / diff(p$coordinates$limits$y)
  fixd(gt$widths, grid::convertWidth) +
    (height - fixd(gt$heights, grid::convertHeight)) * asp
}

save_talk_map <- function(p, name) talk_save(p, name, width = talk_map_width(p))

# Fig. 1: colours as in the manuscript (RdBu stretched over the data range),
# so blue marks weak positive loadings, not negative ones
save_talk_map(talk_map(fig1.eof, "SLP EOF1\nloading", max(abs(fig1.eof$beta)),
                       land.fill  = NA,
                       fill.scale = scale_fill_distiller(
                         palette = "RdBu", direction = -1,
                         name = "SLP EOF1\nloading")),
              "Fig1_study_site_map")

# Fig4_1_SST_AR1_regression_map is saved with the SLP EOF1 map at the end of
# this section, on whose exact layout it is built so the two can be faded

save_talk_map(talk_map(mld.reg.grid, "β\n(m / hPa)", col.lim.mld),
              "Fig5_1_MLD_regression_map")

# --- Fig. 2: winter SST, then its rolling AR(1) -------------------------------
# One variable per slide, GOA and EBS side by side, or stacked with GOA on
# top (`stack = TRUE`). Each y axis is scaled to its own panel as in the
# manuscript; stacked panels share the year axis, drawn once at the bottom.
talk_region_pair <- function(panel_fn, ..., stack = FALSE) {
  p.goa <- talkify(panel_fn("GOA", NULL) + labs(title = talk.regions[["GOA"]], ...))
  p.ebs <- talkify(panel_fn("EBS", NULL) + labs(title = talk.regions[["EBS"]], ...))
  if (stack)
    (p.goa / p.ebs) + plot_layout(axis_titles = "collect", axes = "collect_x")
  else
    (p.goa | p.ebs) + plot_layout(axis_titles = "collect")
}

# Winter SST with a GAM trend line over each region's series, for
# illustration only: no band and no test. REML reduces both smooths to
# straight lines (edf 1), so the trend is linear.
ts_gam_panel <- function(reg, tag)
  ts_panel(reg, tag) +
    geom_smooth(method = "gam", formula = y ~ s(x),
                method.args = list(method = "REML"), se = FALSE,
                colour = "black", linewidth = 0.5) +
    talk.decades

# Year ticks every 10 years on the stacked SST slides
talk.decades <- scale_x_continuous(breaks = seq(1950, 2020, by = 10))

# Residuals from those trend lines, from the same REML GAM per region. With
# edf 1 they are the linearly detrended series (detrend_lin) that Fig. 2's
# rolling AR(1) is computed from, so this slide sits between the two.
talk.sst.resid <- fig2.ts %>%
  group_by(region) %>%
  mutate(resid = as.numeric(residuals(mgcv::gam(sst ~ s(year), method = "REML",
                                                data = pick(year, sst))))) %>%
  ungroup()
message(sprintf("Fig2_2 residuals vs linear detrending: max |diff| = %.1e",
                max(abs(talk.sst.resid$resid -
                        ave(talk.sst.resid$sst, talk.sst.resid$region,
                            FUN = detrend_lin)))))

resid_panel <- function(reg, tag)
  ggplot(filter(talk.sst.resid, region == reg), aes(x = year, y = resid)) +
    fig2.zero() +
    geom_line(linewidth = 0.4, colour = area.colors[[reg]]) +
    geom_point(size = 0.5, colour = area.colors[[reg]]) +
    talk.decades +
    labs(x = NULL, y = "SST residual (°C)", tag = tag) +
    theme_grl()

# Stacked, the SST slides are taller and narrower than the others; 6.5 in
# still fits a 7.5-in slide under a one-line title. The SST slide is a
# further 15% narrower than the residual slide (7.65 vs 9 in), per request.
talk_save(talk_region_pair(ts_gam_panel, x = "Year", y = "Winter SST (°C)",
                           stack = TRUE),
          "Fig2_1_winter_SST", width = 9 * 0.85, height = 6.5)
talk_save(talk_region_pair(resid_panel, x = "Year",
                           y = "Winter SST residual (°C)", stack = TRUE),
          "Fig2_2_SST_residuals", width = 9, height = 6.5)
# The AR(1) slide is full slide width (13.33 in), with decadal year ticks
talk_save(talk_region_pair(ar1_panel, x = "Year (end of 15-yr window)",
                           y = "Winter SST AR(1), 15-yr window") & talk.decades,
          "Fig2_3_SST_AR1", width = 13.33)

# --- Fig. 3 context: map of the boreal LMEs ---------------------------------
# The LMEs of the Section 22 DFA, outlined on the polar stereographic
# projection of Figs. 1, 4 and 5 (Pacific at the bottom), with the EBS and GOA
# study polygons shaded in their figure colours. Land is drawn over the
# shading, so only the polygons' ocean is coloured. Labels sit in two columns
# beside the map, each joined to its region by a leader line: the European
# LMEs are too small to carry their own.
lme.map.lat <- 38       # southern edge of the map; the LMEs reach 40.8N
lme.map.R   <- -ps_project(0, lme.map.lat, lon0 = 0)$y  # its radius
lme.dbf   <- foreign::read.dbf("./Data/LME shapefiles/LMEs66.dbf", as.is = TRUE)
lme.rings <- read_shp_rings("./Data/LME shapefiles/LMEs66.shp")
lme.keep  <- which(lme.dbf$LME_NUMBER %in% lme.numbers &
                   !lme.dbf$LME_NAME %in% lme.drop)

# Outlines as projected paths, broken wherever an edge runs along the 180
# meridian: the shapefile cuts the Northern Bering - Chukchi Seas there, and
# drawing the cut would put a false boundary through it
lme_outline <- function(k) {
  bind_rows(lapply(split(lme.rings[[k]], lme.rings[[k]]$ring), function(g) {
    seam <- abs(g$x) > 179.999
    runs <- split(g, cumsum(c(FALSE, seam[-1] & seam[-nrow(g)])))
    bind_rows(lapply(names(runs), function(j) {
      if (nrow(runs[[j]]) < 2) return(NULL)
      d <- densify_lonlat(runs[[j]]$x, runs[[j]]$y)
      cbind(ps_project(d$lon, d$lat), grp = paste(k, g$ring[1], j))
    }))
  }))
}

# Label anchor: the in-LME point of a coarse grid nearest the median of all
# such points, so it falls inside even a concave or multi-part LME
lme_anchor <- function(k) {
  r <- lme.rings[[k]]
  g <- expand.grid(x = seq(min(r$x), max(r$x), length.out = 60),
                   y = seq(min(r$y), max(r$y), length.out = 60))
  g <- g[in_rings(g$x, g$y, r), ]
  g[which.min((g$x - median(g$x))^2 + (g$y - median(g$y))^2), ]
}

lme.lines <- bind_rows(lapply(lme.keep, lme_outline))
lme.labs  <- bind_rows(
  lapply(lme.keep, function(k)
    cbind(lme_anchor(k), lab = lme.dbf$LME_NAME[k], face = "plain")),
  # Study polygons: fixed points in their open ocean. GOA's is at the
  # polygon's western end, so its leader passes below the EBS polygon.
  data.frame(x = c(186, 200), y = c(58.5, 52),
             lab = unname(talk.regions[c("EBS", "GOA")]), face = "bold"))
lme.labs[c("x", "y")] <- ps_project(lme.labs$x, lme.labs$y)
lme.labs$lab[lme.labs$lab == "Northern Bering - Chukchi Seas"] <-
  "Northern Bering -\nChukchi Seas"
# Left column: the anchors left of the pole, plus the Baltic (just right of
# the pole) to even the columns up, and GOA so the two study systems sit
# together, GOA under EBS
lme.labs$left <- lme.labs$x < 0 |
  lme.labs$lab %in% c("Baltic Sea", talk.regions[["GOA"]])

lme.study <- bind_rows(lapply(c("EBS", "GOA"), function(a) {
  poly <- if (a == "EBS") ebs.poly else goa.poly
  cbind(ps_path(c(poly$lon, poly$lon[1]), c(poly$lat, poly$lat[1]), n = 500),
        area = a)
}))
lme.coast  <- ps_coast(mapWorld.clean, c(0, 360), c(lme.map.lat, 90))
lme.edge   <- ps_path(c(0, 360), rep(lme.map.lat, 2), n = 1000)
lme.grat   <- bind_rows(
  bind_rows(lapply(c(40, 60, 80), function(P)
    cbind(ps_path(c(0, 360), c(P, P), n = 600), grp = paste0("p", P)))),
  bind_rows(lapply(seq(0, 330, 30), function(L)
    cbind(ps_path(c(L, L), c(lme.map.lat, 80)), grp = paste0("m", L)))))

# Panel limits: the disc plus a label column each side, both as wide as the
# longest label, converted from inches at the scale the 5.75-in height sets.
# Equal columns put the pole at the centre of the figure.
lme.lab.size <- 14
lab_width <- function(lab, face)
  max(mapply(function(l, f) grid::convertWidth(grid::grobWidth(grid::textGrob(
    l, gp = grid::gpar(fontsize = lme.lab.size, fontface = f))), "in",
    valueOnly = TRUE), lab, face))
lme.seg.gap <- 0.06                                # disc to leader-line end
lme.txt.pad <- 0.012                               # leader-line end to text
lme.gap     <- lme.seg.gap + lme.txt.pad
lme.ylim    <- c(-1, 1) * (lme.map.R + 0.02)
lme.in.per.unit <- (talk.h - 0.16) / diff(lme.ylim) # less the 2-mm margins
lme.xlim  <- c(-1, 1) * (lme.map.R + lme.gap + 0.02 +
                         lab_width(lme.labs$lab, lme.labs$face) / lme.in.per.unit)

# Each column keeps its labels in the order of their anchors, pushing
# overlapping neighbours apart evenly until none overlap, inside the panel.
# A leader line runs straight from each anchor to its label.
lme.line.h <- lme.lab.size / 72 * 1.2 / lme.in.per.unit   # one text line
lme_label_column <- function(d, left) {
  d  <- d[order(-d$y), ]
  n  <- nrow(d)
  h  <- lme.line.h * (1 + lengths(regmatches(d$lab, gregexpr("\n", d$lab))))
  ly <- d$y
  for (it in 1:1000) {
    need <- (h[-n] + h[-1]) / 2 - (ly[-n] - ly[-1])   # overlap of each pair
    if (all(need <= 1e-9)) break
    i <- which(need > 1e-9)
    ly[i]     <- ly[i]     + need[i] / 2
    ly[i + 1] <- ly[i + 1] - need[i] / 2
    ly <- pmin(pmax(ly, lme.ylim[1] + h / 2), lme.ylim[2] - h / 2)
  }
  side <- if (left) -1 else 1
  d$ly <- ly
  d$seg.x <- side * (lme.map.R + lme.seg.gap)
  d$txt.x <- side * (lme.map.R + lme.gap)
  list(geom_segment(data = d, aes(x = x, y = y, xend = seg.x, yend = ly),
                    colour = "grey35", linewidth = 0.4),
       geom_text(data = d, aes(x = txt.x, y = ly, label = lab, fontface = face),
                 hjust = if (left) 1 else 0, size = lme.lab.size / .pt,
                 lineheight = 0.9))
}

p.talk.lme.map <- ggplot() +
  geom_polygon(data = lme.study, aes(x = x, y = y, group = area, fill = area),
               alpha = 0.6) +
  # Land outlined in its own fill colour: world2 cuts land at 0/360, and a
  # contrasting outline would draw that cut through Britain and France
  geom_polygon(data = lme.coast, aes(x = x, y = y, group = group),
               fill = "grey85", colour = "grey85", linewidth = 0.2) +
  geom_path(data = lme.grat, aes(x = x, y = y, group = grp),
            colour = "grey55", linewidth = 0.3, linetype = "dotted") +
  geom_path(data = lme.lines, aes(x = x, y = y, group = grp),
            colour = "grey20", linewidth = 0.45) +
  geom_path(data = lme.study, aes(x = x, y = y, group = area, colour = area),
            linewidth = 1) +
  geom_path(data = lme.edge, aes(x = x, y = y), colour = "black", linewidth = 0.8) +
  geom_point(data = lme.labs, aes(x = x, y = y), size = 1.3, colour = "grey15") +
  lme_label_column(filter(lme.labs, left), TRUE) +
  lme_label_column(filter(lme.labs, !left), FALSE) +
  scale_fill_manual(values = area.colors, guide = "none") +
  scale_colour_manual(values = area.colors, guide = "none") +
  coord_equal(xlim = lme.xlim, ylim = lme.ylim, expand = FALSE) +
  theme_grl_map() +
  theme(plot.margin = margin(2, 2, 2, 2, "mm"))

talk_save(p.talk.lme.map, "Fig3_1_LME_map",
          width = diff(lme.xlim) * lme.in.per.unit + 0.16)

# --- Fig. 3: LME DFA, then CMIP6 vs observed --------------------------------
# Collected legends take their position from the patchwork, not the panels,
# hence the `& theme()` on each multi-panel slide.
talk.collect <- theme(legend.position = "bottom")

# The trend legend sits in its own cell under the trend panel, one entry per
# row (each carries its r and p, too long to share a row at 16 pt), while
# the loadings panel spans the full height beside both. The trend panel is
# then too short for its y title on one line.
p.talk.lme <- talkify(dfa_loadings_panel(dfa.all$loadings, NULL)) +
  (talkify(dfa_overlay_panel(dfa.all, NULL)) +
     labs(y = "Winter SST AR(1),\nstandardized") +
     guides(colour = guide_legend(ncol = 1))) +
  guide_area() +
  plot_layout(design = "AB\nAC", widths = c(1, 1.5),
              heights = unit(c(1, 0.95), c("null", "in")), guides = "collect")
talk_save(p.talk.lme, "Fig3_2_LME_DFA")

talk_cmip6 <- function(observed)
  (talkify(cmip6_panel("GOA", talk.regions[["GOA"]], NULL, observed = observed)) |
     talkify(cmip6_panel("EBS", talk.regions[["EBS"]], NULL, y.title = FALSE,
                         observed = observed))) +
  plot_layout(guides = "collect", axis_titles = "collect_x") & talk.collect

talk_save(talk_cmip6(observed = FALSE), "Fig3_3_CMIP6_models")
talk_save(talk_cmip6(observed = TRUE),  "Fig3_4_CMIP6_models_observed")

# --- Figs. 4-5: AR(1) vs AL SLP SD, dual axes --------------------------------
talk_dual <- function(d, chel.goa, chel.ebs, series, k, b, ar1.range, left.title)
  (talkify(dual_ar1_panel(d, "GOA", talk.regions[["GOA"]], chel.goa, NULL,
                          series, k, b, ar1.range, left.title = left.title)) |
     talkify(dual_ar1_panel(d, "EBS", talk.regions[["EBS"]], chel.ebs, NULL,
                            series, k, b, ar1.range,
                            right.title = "AL SLP SD (z-scored)"))) +
  plot_layout(guides = "collect", axis_titles = "collect_x") & talk.collect

talk_save(talk_dual(fig4.dat, fig4.chel.goa, fig4.chel.ebs, fig4.series,
                    fig4.k, fig4.b, fig4.ar1.range, "SST AR(1)"),
          "Fig4_2_SST_AR1_AL_SD")
talk_save(talk_dual(fig5.dat, fig5.chel.goa, fig5.chel.ebs, fig5.series,
                    fig5.k, fig5.b, fig5.ar1.range, "MLD AR(1)"),
          "Fig5_2_MLD_AR1_AL_SD")

# --- Context: Alaska fishery disasters since 2014, declared and pending -------
# Federal fishery resource disaster determinations for Alaska, from NOAA's
# Fishery Resource Disaster Online System (disasters.fisheries.noaa.gov,
# read 2026-10-24; all 38 Alaska requests are saved in
# Data/noaa_fishery_disasters_alaska.csv). Mapped: the 22 approved
# (declared) disasters, all for fishing years 2016-2023 -- none was declared
# for 2014 or 2015 -- and the 14 requests still pending (2023-2025), which
# are labelled the same way with their seasons starred. Not mapped: the 2
# not approved. A request can cover several fisheries; each is placed at its
# fishery area, and areas share one label listing their fisheries and
# seasons. The GOA Pacific cod and Bering Sea crab markers stand for
# fisheries spread across those seas.
ak.dis.noaa <- read.csv("./Data/noaa_fishery_disasters_alaska.csv")

# number = NOAA disaster number; area keys index ak.dis.areas below
ak.dis <- data.frame(rbind(
  c(72,  "kod",   "pink salmon",     "2016"),
  c(72,  "pws",   "pink salmon",     "2016"),
  c(72,  "chig",  "pink salmon",     "2016"),
  c(72,  "lci",   "pink salmon",     "2016"),
  c(72,  "sap",   "pink salmon",     "2016"),
  c(72,  "sea",   "pink salmon",     "2016"),
  c(72,  "yak",   "pink salmon",     "2016"),
  c(81,  "cod",   "Pacific cod",     "2018"),
  c(85,  "chig",  "sockeye salmon",  "2018"),
  c(96,  "nort",  "red king crab",   "2019"),
  c(106, "uci",   "salmon",          "2018"),   # East Side Set Net
  c(106, "uci",   "salmon",          "2020"),
  c(107, "pws",   "salmon",          "2018"),   # Copper River
  c(107, "pws",   "salmon",          "2020"),
  c(108, "tann",  "Tanner crab",     "2019/20"),
  c(109, "cod",   "Pacific cod",     "2020"),
  c(110, "nort",  "salmon",          "2020"),
  c(110, "yuk",   "salmon",          "2020"),
  c(110, "chig",  "salmon",          "2020"),
  c(110, "kusk",  "salmon",          "2020"),
  c(110, "sea",   "salmon",          "2020"),
  c(110, "yuk",   "salmon",          "2021"),
  c(115, "chig",  "salmon",          "2021"),
  c(116, "bbrkc", "red king crab",   "2021/22"),
  c(116, "snow",  "snow crab",       "2021/22"),
  c(118, "nort",  "salmon",          "2021"),
  c(119, "nort",  "red king crab",   "2020"),
  c(119, "nort",  "red king crab",   "2021"),
  c(121, "kusk",  "salmon",          "2021"),
  c(123, "pws",   "salmon",          "2020"),   # Copper River/PWS coho and pink
  c(126, "bbrkc", "red king crab",   "2022/23"),
  c(126, "snow",  "snow crab",       "2022/23"),
  c(127, "yuk",   "salmon",          "2022"),
  c(136, "kusk",  "salmon",          "2022"),
  c(138, "uci",   "salmon",          "2021"),   # East Side Setnet
  c(138, "uci",   "salmon",          "2022"),
  c(138, "nel",   "salmon",          "2022"),
  c(140, "snow",  "snow crab",       "2023/24"),
  c(141, "chig",  "salmon",          "2022"),
  c(142, "uci",   "salmon",          "2023")),  # East Side Setnet
  stringsAsFactors = FALSE)
names(ak.dis) <- c("number", "area", "fishery", "season")
ak.dis$status <- "declared"

# Pending requests. The Alaska Peninsula sockeye requests (158, 169) do not
# split the peninsula, so like 72 they are listed under both its areas; the
# North Peninsula area also holds the declared 2022 Nelson Lagoon disaster.
ak.dis.pending <- data.frame(rbind(
  c(145, "nel",   "salmon",          "2023"),   # North Peninsula drift gillnet
  c(151, "kotz",  "chum salmon",     "2024"),
  c(154, "pws",   "salmon",          "2024"),   # pink and chum
  c(155, "lci",   "pink salmon",     "2024"),
  c(156, "kod",   "pink salmon",     "2024"),
  c(157, "chig",  "salmon",          "2024"),
  c(158, "nel",   "salmon",          "2024"),   # Alaska Peninsula sockeye
  c(158, "sap",   "salmon",          "2024"),   # ... and South Alaska pink
  c(164, "uci",   "salmon",          "2024"),   # East Side Setnet
  c(166, "yuk",   "salmon",          "2024"),
  c(167, "snow",  "snow crab",       "2024/25"),
  c(169, "nel",   "salmon",          "2025"),   # Alaska Peninsula sockeye
  c(169, "sap",   "salmon",          "2025"),
  c(171, "pws",   "salmon",          "2025"),   # set gillnet sockeye
  c(172, "yuk",   "salmon",          "2023"),   # Algaaciq Tribe request
  c(172, "yuk",   "salmon",          "2024"),
  c(172, "yuk",   "salmon",          "2025"),
  c(173, "sea",   "salmon",          "2025")),  # Metlakatla, Annette Island
  stringsAsFactors = FALSE)
names(ak.dis.pending) <- c("number", "area", "fishery", "season")
ak.dis.pending$status <- "pending"
ak.dis <- rbind(ak.dis, ak.dis.pending)
ak.dis$number <- as.integer(ak.dis$number)
# The mapped requests must be exactly NOAA's approved and pending ones
stopifnot(
  setequal(ak.dis$number[ak.dis$status == "declared"],
           ak.dis.noaa$number[ak.dis.noaa$determination == "Approved"]),
  setequal(ak.dis$number[ak.dis$status == "pending"],
           ak.dis.noaa$number[ak.dis.noaa$determination == "Pending"]))

# Area points (lon/lat, 0-360) and their labels. Labels are placed by hand
# in projected map units: the Bering Sea and Yukon-Kuskokwim areas in a
# right-aligned column over the western Bering Sea, the Alaska Peninsula and
# Gulf areas along the open North Pacific, Cook Inlet and Prince William
# Sound over interior Alaska. hjust 1 puts a label left of its position, 0
# right of it; the leader line ends at that position.
ak.dis.areas <- data.frame(rbind(
  c("kotz",  "Kotzebue Sound",                      197.4, 66.9, -0.040, -0.400, 0),
  c("nort",  "Norton Sound",                        196.5, 64.0, -0.205, -0.415, 1),
  c("yuk",   "Yukon River",                         197.0, 62.0, -0.205, -0.465, 1),
  c("kusk",  "Kuskokwim River",                     198.2, 60.8, -0.205, -0.500, 1),
  c("snow",  "Bering Sea",                          188.5, 59.0, -0.205, -0.535, 1),
  c("tann",  "Bering Sea",                          193.5, 56.8, -0.205, -0.578, 1),
  c("bbrkc", "Bristol Bay",                         197.5, 57.4, -0.205, -0.612, 1),
  c("nel",   "North Alaska Peninsula",              198.8, 56.0, -0.080, -0.650, 1),
  c("sap",   "South Alaska Peninsula",              199.6, 55.2, -0.080, -0.685, 1),
  c("chig",  "Chignik",                             201.6, 56.3, -0.030, -0.685, 0),
  c("kod",   "Kodiak",                              207.3, 57.5,  0.030, -0.655, 0),
  c("cod",   "Gulf of Alaska",                      211.0, 57.0,  0.165, -0.655, 0),
  c("lci",   "Lower Cook Inlet",                    208.3, 59.4,  0.075, -0.565, 0),
  c("uci",   "Upper Cook Inlet",                    208.7, 60.6,  0.000, -0.440, 0),
  c("pws",   "Prince William Sound / Copper River", 214.0, 60.5,  0.090, -0.475, 0),
  c("yak",   "Yakutat",                             220.3, 59.5,  0.190, -0.510, 0),
  c("sea",   "Southeast Alaska",                    225.5, 57.0,  0.160, -0.598, 0)),
  stringsAsFactors = FALSE)
names(ak.dis.areas) <- c("area", "place", "lon", "lat", "lx", "ly", "hjust")
ak.dis.areas[3:7] <- lapply(ak.dis.areas[3:7], as.numeric)

# Seasons as items with runs of consecutive years as ranges: 2020, 2021,
# 2022 -> 2020-22; 2021/22, 2022/23 -> 2021/22-2022/23
season_items <- function(s) {
  if (!length(s)) return(character(0))
  s <- sort(unique(s)); split.yr <- grepl("/", s[1])
  y <- as.integer(substr(s, 1, 4))
  runs <- split(seq_along(y), cumsum(c(1, diff(y) != 1)))
  unname(vapply(runs, function(i) {
    if (length(i) == 1) s[i]
    else if (split.yr) paste0(s[i[1]], "\u2013", s[i[length(i)]])
    else sprintf("%d\u2013%02d", y[i[1]], y[i[length(i)]] %% 100)
  }, ""))
}
# Declared seasons, then pending ones starred (in every area the pending
# seasons postdate the declared ones). wrap_line() breaks a label line
# longer than `width` characters after a comma.
season_list <- function(s, pending) {
  d <- unique(s[!pending]); p <- setdiff(unique(s[pending]), d)
  c(season_items(d), if (length(p)) paste0(season_items(p), "*"))
}
wrap_line <- function(x, width = 34) {
  if (nchar(x) <= width) return(x)
  cut <- gregexpr(", ", x)[[1]]
  cut <- cut[cut > 0 & cut + 1 <= width]
  if (!length(cut)) return(x)
  k <- max(cut)
  paste0(substr(x, 1, k), "\n", substr(x, k + 2, nchar(x)))
}

# One label per area: place name, then a line per fishery. An area's salmon
# disasters share one line, naming the species only when they all agree.
ak.dis.labs <- ak.dis %>%
  mutate(group = ifelse(grepl("salmon", fishery), "salmon", fishery)) %>%
  group_by(area, group) %>%
  summarise(fishery = if (n_distinct(fishery) == 1) fishery[1] else "salmon",
            seasons = paste(season_list(season, status == "pending"),
                            collapse = ", "), .groups = "drop") %>%
  mutate(line = vapply(paste(fishery, seasons), wrap_line, "")) %>%
  group_by(area) %>%
  summarise(detail = paste(line, collapse = "\n"), .groups = "drop") %>%
  inner_join(ak.dis.areas, by = "area")
ak.dis.labs[c("x", "y")] <- ps_project(ak.dis.labs$lon, ak.dis.labs$lat)
ak.dis.labs$seg.x <- ak.dis.labs$lx + ifelse(ak.dis.labs$hjust == 1, 0.004, -0.004)

# A rectangle of the polar stereographic projection, so the map fills the
# panel; land, graticule and study polygons are clipped by the panel
ak.xlim  <- c(-0.36, 0.30); ak.ylim <- c(-0.705, -0.385)
ak.coast <- ps_coast(mapWorld.clean, c(150, 250), c(45, 75))
ak.grat  <- bind_rows(
  bind_rows(lapply(seq(50, 70, 5), function(P)
    cbind(ps_path(c(150, 250), c(P, P), n = 400), grp = paste0("p", P)))),
  bind_rows(lapply(seq(160, 240, 10), function(L)
    cbind(ps_path(c(L, L), c(45, 75)), grp = paste0("m", L)))))

p.talk.ak.dis <- ggplot() +
  geom_polygon(data = lme.study, aes(x = x, y = y, group = area, fill = area),
               alpha = 0.3) +
  geom_polygon(data = ak.coast, aes(x = x, y = y, group = group),
               fill = "grey88", colour = "grey55", linewidth = 0.3) +
  geom_path(data = ak.grat, aes(x = x, y = y, group = grp),
            colour = "grey60", linewidth = 0.3, linetype = "dotted") +
  geom_path(data = lme.study, aes(x = x, y = y, group = area, colour = area),
            linewidth = 0.8) +
  geom_segment(data = ak.dis.labs, aes(x = x, y = y, xend = seg.x, yend = ly),
               colour = "grey30", linewidth = 0.45) +
  geom_point(data = ak.dis.labs, aes(x = x, y = y), shape = 21, size = 3,
             fill = "grey10", colour = "white", stroke = 0.8) +
  # Haloed, as the study-polygon outlines pass under some labels
  geom_text_halo(transmute(ak.dis.labs, x = lx, y = ly, lab = place, hjust),
                 size = 14 / .pt, r = 0.0012, n = 16, vjust = -0.15) +
  geom_text_halo(transmute(ak.dis.labs, x = lx, y = ly, lab = detail, hjust),
                 size = 13 / .pt, r = 0.0012, n = 16, fontface = "plain",
                 vjust = 1.15, lineheight = 0.95) +
  annotate("text", x = ak.xlim[1] + 0.006, y = ak.ylim[1] + 0.006,
           label = "* request pending", hjust = 0, vjust = 0, size = 13 / .pt) +
  scale_fill_manual(values = area.colors, guide = "none") +
  scale_colour_manual(values = area.colors, guide = "none") +
  coord_equal(xlim = ak.xlim, ylim = ak.ylim, expand = FALSE) +
  theme_grl_map() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
        plot.margin  = margin(2, 2, 2, 2, "mm"))

talk_save(p.talk.ak.dis, "AK_fishery_disasters_map",
          width = talk_map_width(p.talk.ak.dis))

# --- Concept: white vs red noise ---------------------------------------------
# The white- vs red-noise example of Scripts/run.AR1.simulations.R
# (Figures/white.v.red.png): AR(1) of 0 and 0.9, innovation SD 0.5 and a
# trend of 0.011 per step, first 100 steps of that script's GOA pair. The
# series are regenerated with its seed and draw order, so they are the same.
# One change: the red series' AR(1) component is scaled by sqrt(1 - 0.9^2),
# giving both series the same marginal SD (0.5), as the Findings summary
# caption describes. With equal innovation SDs, as in the original, red noise
# is 2.3x as variable, which shows a variance change alongside persistence.
set.seed(999)
noise.ar  <- c(0.0001, 0.9, 0.0001, 0.9)      # the script's EBS, then GOA, pairs
noise.sim <- bind_rows(lapply(seq_along(noise.ar), function(i) {
  e <- as.vector(arima.sim(model = list(ar = noise.ar[i]), n = 10000, sd = 0.5))
  data.frame(run = i, ar = noise.ar[i], time = 1:10000,
             temperature = 0.011 * (1:10000) + e * sqrt(1 - noise.ar[i]^2))
})) %>%
  filter(run %in% 3:4, time <= 100)

# One y range for both panels, so their spread compares directly; the trend
# line is for illustration, as on the SST slide
noise_panel <- function(phi, title, col)
  ggplot(filter(noise.sim, ar == phi), aes(x = time, y = temperature)) +
    geom_line(colour = col, linewidth = 0.45) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                colour = "black", linewidth = 0.5) +
    coord_cartesian(ylim = range(noise.sim$temperature)) +
    labs(title = title, x = "Time", y = "Temperature (°C)") +
    theme_grl()

# Full slide width (13.33 in) and text 4 pt larger than the other slides,
# per request: 20-pt tick labels, 22-pt axis titles, 24-pt panel titles
talk_save((talkify(noise_panel(0.0001, "White noise: AR(1) = 0", "darkslateblue"),
                   base_size = 22) |
             talkify(noise_panel(0.9, "Red noise: AR(1) = 0.9", "brown3"),
                     base_size = 22)) +
            plot_layout(axis_titles = "collect"),
          "Fig0_white_vs_red_noise", width = 13.33)

# --- Context: Bering Sea borealization ----------------------------------------
# Data/borealization_temporal_trend.rds: an annual borealization index,
# 1958-2025, as the median (Med) and 95% interval (lwr, upr) for three
# groups: BS (Bering Sea), EBS (eastern) and NBS (northern Bering Sea). Top
# row: the index; bottom row: its 15-yr right-aligned rolling AR(1) on the
# linearly detrended median, the Fig. 2 method. EBS keeps its study-system
# colour, the other two are neutral. The rows share each column's year axis.
boreal <- readRDS("./Data/borealization_temporal_trend.rds") %>%
  ungroup() %>%
  mutate(across(c(lwr, upr, Med), as.numeric)) %>%
  arrange(Group2, Year) %>%
  group_by(Group2) %>%
  mutate(ar1 = roll_ar1_right(detrend_lin(Med))) %>%
  ungroup()
stopifnot(all(table(boreal$Group2) == diff(range(boreal$Year)) + 1))  # no gaps

boreal.groups <- c(BS = "Bering Sea", EBS = "Eastern Bering Sea",
                   NBS = "Northern Bering Sea")
boreal.cols   <- c(BS = "grey25", EBS = area.colors[["EBS"]], NBS = "grey25")
boreal.x      <- scale_x_continuous(limits = range(boreal$Year),
                                    breaks = seq(1960, 2020, by = 20))

boreal_index_panel <- function(g)
  ggplot(filter(boreal, Group2 == g), aes(x = Year, y = Med)) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), fill = boreal.cols[[g]], alpha = 0.15) +
    geom_line(linewidth = 0.4, colour = boreal.cols[[g]]) +
    geom_point(size = 0.5, colour = boreal.cols[[g]]) +
    boreal.x +
    labs(title = boreal.groups[[g]], x = NULL, y = "Borealization\nindex") +
    theme_grl()

boreal_ar1_panel <- function(g)
  ggplot(filter(boreal, Group2 == g, !is.na(ar1)), aes(x = Year, y = ar1)) +
    fig2.zero() +
    geom_line(linewidth = 0.4, colour = boreal.cols[[g]]) +
    geom_point(size = 0.5, colour = boreal.cols[[g]]) +
    boreal.x +
    labs(x = "Year", y = "AR(1),\n15-yr window") +
    theme_grl()

# Row titles are wrapped: on one line each is as long as its row is tall
p.talk.boreal <- wrap_plots(c(lapply(names(boreal.groups), function(g) talkify(boreal_index_panel(g))),
                              lapply(names(boreal.groups), function(g) talkify(boreal_ar1_panel(g)))),
                            nrow = 2) +
  plot_layout(axis_titles = "collect", axes = "collect_x")
talk_save(p.talk.boreal, "Borealization_index_AR1")

# --- Context: SLP EOF1 map ------------------------------------------------------
# Section 4's SLP EOF1 loadings with the AL Index box but not the study
# polygons, on the domain and projection of the other maps (160-250E,
# 20-66N, lon0 = 205): the Fig. 1 slide without EBS/GOA. The field is
# thinned to 0.5 deg and coloured as in Fig. 1, with land unfilled.
slp.eof.map <- eof.df.slp %>%
  filter(lon >= 160, lon <= 250, lat >= 20, lat <= 66,
         lon %% 0.5 == 0, lat %% 0.5 == 0) %>%
  rename(beta = EOF1)
p.talk.eof <- talk_map(slp.eof.map, "SLP EOF1 loading", max(abs(slp.eof.map$beta)),
                       study.areas = FALSE, land.fill = NA, legend.side = "bottom",
                       fill.scale = scale_fill_distiller(
                         palette = "RdBu", direction = -1,
                         name = "SLP EOF1 loading"))
save_talk_map(p.talk.eof, "SLP_EOF1_map")

# The SST AR(1) regression map (Fig. 4a) on exactly this layout, so the two
# overlay for a fade: same size, map and colour bar position. The legend's
# columns are copied from the EOF map: its title is narrower and the legend
# is centred, so the bar would otherwise shift (titles are right-aligned,
# so the narrower one still sits against its bar). Both grobs are built
# inside ggsave(), on its device, like the Fig. 4/5 fade frames.
match_legend <- function(g, ref) {
  box <- function(x) which(x$layout$name == "guide-box-bottom")
  stopifnot(length(box(g)) == 1, identical(g$widths, ref$widths))
  gb <- g$grobs[[box(g)]]; rb <- ref$grobs[[box(ref)]]
  gl <- which(gb$layout$name == "guides"); rl <- which(rb$layout$name == "guides")
  gb$widths <- rb$widths
  gb$grobs[[gl]]$widths <- rb$grobs[[rl]]$widths
  g$grobs[[box(g)]] <- gb
  g
}
p.talk.sst.map <- talk_map(sst.ar1.reg.grid, "β (AR(1) per SD)", col.lim.sst,
                           legend.side = "bottom")
talk_save(match_legend(ggplotGrob(p.talk.sst.map), ggplotGrob(p.talk.eof)),
          "Fig4_1_SST_AR1_regression_map", width = talk_map_width(p.talk.eof))

# --- Fig. 4 alternative: the Section 5 layout ---------------------------------
# Fig. 4b-c in the layout first drawn in Section 5
# (Figures/AL_SD_SST_AR1_15yr_dual_axis.png): GOA over EBS, each on its own
# AR(1) axis, AL SLP SD dashed on the right axis, and the
# modified Chelton statistics in the corner. Data and statistics are the
# complete-winter series of manuscript Fig. 4, so the numbers match it.
# `ar1 = FALSE` draws the AR(1) series, its axis text, ticks and title, and
# the Chelton text in transparent ink: nothing moves, so this frame and the
# full one line up exactly, for fading the AR(1) series in on a slide.
# `var = "MLD"` puts Fig. 5's MLD AR(1) (1973-2026) on the same axes: each
# panel's AR(1) axis is always the SST AR(1) range, which holds the MLD
# series too, so AL SD, gridlines and tick labels sit exactly where they do
# in the SST frames.
# `stats.top = TRUE` moves the Chelton text to the top-right corner.
talk_dual_stack_panel <- function(reg, chel, ar1 = TRUE, var = "SST",
                                  stats.top = FALSE) {
  rng <- range(fig4.dat[[paste0(reg, ".ar1")]])
  k   <- diff(rng) / diff(fig4.al.sd.range)          # AL SD onto this AR(1) axis
  b   <- rng[1] - k * fig4.al.sd.range[1]
  a.dat  <- if (var == "SST") fig4.dat else fig5.dat
  series <- if (var == "SST") fig4.series else fig5.series
  stopifnot(all(range(a.dat[[paste0(reg, ".ar1")]]) >= rng[1] &
                range(a.dat[[paste0(reg, ".ar1")]]) <= rng[2]))
  ink <- function(col) if (ar1) col else "transparent"
  # All three series in every panel's scales, so the two legends collect
  cols   <- setNames(c(ink(area.colors[["GOA"]]), ink(area.colors[["EBS"]]), "grey30"),
                     series)
  ltys   <- setNames(c("solid", "solid", "dashed"), series)
  shapes <- setNames(c(16, 16, 1), series)
  d <- bind_rows(
    data.frame(year = a.dat$year, y = a.dat[[paste0(reg, ".ar1")]],
               series = series[[reg]]),
    data.frame(year = fig4.dat$year, y = k * fig4.dat$AL.sd + b,   # 1965-2026
               series = series[["AL"]]))
  lbl <- sprintf("r = %.2f, N* = %.1f\nt = %.2f, p = %.3f",
                 chel$r.obs, chel$n.eff, chel$t.obs, chel$pval)
  p <- ggplot(d, aes(x = year, y = y, colour = series, linetype = series,
                     shape = series)) +
    geom_line(linewidth = 0.4, show.legend = TRUE) +
    geom_point(size = 0.8, show.legend = TRUE) +
    annotate("text", x = Inf, y = if (stats.top) Inf else -Inf, label = lbl,
             hjust = 1.04, vjust = if (stats.top) 1.3 else -0.3,
             size = 7 / .pt, lineheight = 1, colour = ink("black")) +
    scale_colour_manual(values = cols, limits = unname(series), name = NULL) +
    scale_linetype_manual(values = ltys, limits = unname(series), name = NULL) +
    scale_shape_manual(values = shapes, limits = unname(series), name = NULL) +
    scale_y_continuous(name = paste(var, "AR(1)"),
                       sec.axis = sec_axis(~ (. - b) / k, name = "AL SLP SD\n(z-scored)")) +
    talk.decades +
    labs(title = talk.regions[[reg]], x = "Year") +
    theme_grl()
  # Axis text and titles in black, as on the other slides
  talkify(p) +
    if (!ar1) theme(axis.text.y.left  = element_text(colour = "transparent"),
                    axis.title.y.left = element_text(colour = "transparent"),
                    axis.ticks.y.left = element_line(colour = "transparent"))
}

# Draws text grobs whose label is in `labs` in transparent ink, anywhere in
# a gtable: used for legend labels, which a theme cannot colour one by one
hide_text_grobs <- function(g, labs) {
  if (inherits(g, "text") && any(g$label %in% labs)) {
    if (is.null(g$gp)) g$gp <- grid::gpar()
    g$gp$col <- "transparent"
  }
  if (inherits(g, "gtable")) {
    g$grobs <- lapply(g$grobs, hide_text_grobs, labs)
  } else if (inherits(g, "gTree")) {
    for (n in names(g$children)) g$children[[n]] <- hide_text_grobs(g$children[[n]], labs)
  }
  g
}

talk_fig4_stack <- function(ar1, var = "SST") {
  chel <- if (var == "SST") list(fig4.chel.goa, fig4.chel.ebs) else
                            list(fig5.chel.goa, fig5.chel.ebs)
  # In the MLD frame the EBS series dips under the bottom-right corner
  patchworkGrob(
    (talk_dual_stack_panel("GOA", chel[[1]], ar1, var) /
       talk_dual_stack_panel("EBS", chel[[2]], ar1, var, stats.top = var == "MLD")) +
      plot_layout(guides = "collect", axes = "collect_x", axis_titles = "collect_x") &
      talk.collect)
}

# Give frame `g` the layout of frame `ref`: the figure's rows and columns and
# the legend's columns. "MLD" labels are a little wider than "SST" ones, and
# the legend is centred, so without this the AL SLP SD entry would shift.
match_frame <- function(g, ref) {
  stopifnot(identical(dim(g), dim(ref)), identical(g$layout$name, ref$layout$name))
  g$widths <- ref$widths; g$heights <- ref$heights
  box <- function(x) which(x$layout$name == "guide-box")
  gb <- g$grobs[[box(g)]]; rb <- ref$grobs[[box(ref)]]
  gl <- which(gb$layout$name == "guides"); rl <- which(rb$layout$name == "guides")
  gb$widths <- rb$widths
  gb$grobs[[gl]]$widths <- rb$grobs[[rl]]$widths
  g$grobs[[box(g)]] <- gb
  g
}

# All frames go through patchworkGrob(), so they are rendered identically.
# Build: the AL-only frame, then the SST or the MLD frame faded in over it.
# patchworkGrob() measures the layout on whichever device is open, so every
# frame is built inside ggsave() (talk_save's `plot` is evaluated lazily, once
# its PNG device is open), never beforehand: a function, not a stored grob.
talk_al_only <- function()
  hide_text_grobs(talk_fig4_stack(FALSE), fig4.series[c("GOA", "EBS")])
talk_save(talk_fig4_stack(TRUE), "Fig4_3_SST_AR1_AL_SD_stacked", width = 9, height = 6.5)
talk_save(talk_al_only(), "Fig4_3_SST_AR1_AL_SD_stacked_AL_only", width = 9, height = 6.5)
talk_save(match_frame(talk_fig4_stack(TRUE, "MLD"), talk_al_only()),
          "Fig5_3_MLD_AR1_AL_SD_stacked", width = 9, height = 6.5)

# --- Concept: the hypothesis, as a picture -------------------------------------
# Variable vs steady Aleutian Low (rows); columns: the AL, ocean memory in the
# mixed layer, and SST. Schematic: simulated series, no data, no statistics.
# Arrows show what is known. Mixed layer -> SST is solid: established physics
# (Hasselmann 1976; Frankignoul & Hasselmann 1977; re-emergence, Alexander &
# Deser 1995). AL -> mixed layer is dashed with a "?": the link is observed
# (AL SD vs MLD and SST AR(1)) but has no mechanism, and in a linear ocean
# forcing amplitude alone does not change AR(1). The lows vary in strength in
# no particular order: the AL got louder, not redder (its own rolling AR(1)
# is unrelated to AL SD or SST AR(1)). The mixed-layer column draws
# re-emergence: a winter anomaly stored under the shallow summer layer and
# re-entrained the next winter (top row), or lost over the summer (bottom).
# Colour is the temperature anomaly throughout: warm red, cool blue.
set.seed(2026)
concept.n.sst <- 50    # years in the SST strip
concept.warm  <- "#d6604d"; concept.cool <- "#4393c3"   # anomaly colours
concept_ar1 <- function(n, phi) {
  x <- as.vector(arima.sim(model = list(ar = phi), n = n))
  (x - mean(x)) / sd(x)
}
concept.rows <- list(
  # winters: the anomaly each winter's mixed layer holds; memory: e-folding
  # time (years) of the anomaly stored below the summer mixed layer
  variable = list(lows = c(0.42, 1.00, 0.62, 0.95, 0.38, 0.80),
                  winters = c(1, 0.92, 0.85), memory = 4,
                  sst  = concept_ar1(concept.n.sst, 0.9), label = "Variable"),
  steady   = list(lows = c(0.66, 0.70, 0.67, 0.71, 0.68, 0.69),
                  winters = c(1, -0.85, 0.7), memory = 0.08,
                  sst  = concept_ar1(concept.n.sst, 0.0001), label = "Steady"))

# A block of lows, one per winter, read left to right: three nested isobars
# each, darker toward the centre, sized by the low's strength
concept_lows <- function(s) {
  t   <- seq(0, 2 * pi, length.out = 100)
  pos <- data.frame(x = rep(1:3, 2), y = rep(c(1.1, 0), each = 3), s = s)
  rings <- bind_rows(lapply(seq_along(s), function(i)
    bind_rows(lapply(c(1, 0.67, 0.34), function(f)
      data.frame(id = paste(i, f), x = pos$x[i] + 0.5 * s[i] * f * cos(t),
                 y = pos$y[i] + 0.5 * s[i] * f * sin(t))))))
  ggplot(rings, aes(x = x, y = y, group = id)) +
    geom_polygon(fill = "#55657a", alpha = 0.28, colour = "#3b4656", linewidth = 0.6) +
    annotate("text", x = pos$x, y = pos$y, label = "L", colour = "white",
             fontface = "bold", size = 15 * s / .pt) +
    coord_equal(xlim = c(0.45, 3.55), ylim = c(-0.55, 1.65), expand = FALSE) +
    theme_void()
}

# Re-emergence through three winters (x = 0, 1, 2) and two summers: depth
# down, temperature anomaly as colour (warm red, cool blue). The mixed layer
# (above the dark line) deepens each winter and shoals each summer, leaving
# the winter anomaly stored beneath it, where it decays with e-folding time
# `memory` until the next winter's mixed layer re-entrains it.
concept_reemerge <- function(winters, memory) {
  h.max <- 0.82                                    # winter mixed-layer depth
  ml_h  <- function(x) 0.16 + (h.max - 0.16) * (cos(2 * pi * x) + 1) / 2
  g <- expand.grid(x = seq(-0.12, 2.12, by = 0.005), z = seq(0.0025, 0.995, by = 0.005))
  k <- pmin(pmax(round(g$x), 0), 2)                # the nearest winter
  w <- (cos(2 * pi * g$x) + 1) / 2                 # 1 in winter, 0 in summer
  last <- pmin(pmax(floor(g$x), 0), 2)             # the most recent winter
  stored <- winters[last + 1] * exp(-pmax(g$x - last, 0) / memory)
  g$t <- ifelse(g$z <= ml_h(g$x), winters[k + 1] * w,
                ifelse(g$z <= h.max & g$x > 0, stored, NA))
  ml <- data.frame(x = seq(-0.12, 2.12, by = 0.005))
  ml$z <- ml_h(ml$x)
  ggplot(g, aes(x = x, y = -z)) +
    geom_raster(aes(fill = t)) +
    geom_line(data = ml, aes(x = x, y = -z), colour = "#1d3f5e", linewidth = 1) +
    annotate("segment", x = -0.12, xend = 2.12, y = 0, yend = 0,
             colour = "#1d3f5e", linewidth = 1.2) +
    scale_fill_gradient2(low = concept.cool, mid = "white", high = concept.warm,
                         midpoint = 0, limits = c(-1, 1), na.value = "#eef3f8",
                         guide = "none") +
    coord_cartesian(xlim = c(-0.12, 2.12), ylim = c(-1, 0.02), expand = FALSE) +
    theme_void()
}

# SST anomalies through time, shaded warm above zero and cool below, in the
# mixed-layer colours, so persistence shows as long runs of one colour
concept_sst <- function(z) {
  f <- approx(seq_along(z), z, n = 4000)
  d <- data.frame(x = f$x, z = f$y)
  ggplot(d, aes(x = x)) +
    geom_ribbon(aes(ymin = 0, ymax = pmax(z, 0)), fill = concept.warm) +
    geom_ribbon(aes(ymin = pmin(z, 0), ymax = 0), fill = concept.cool) +
    geom_line(aes(y = z), colour = "grey20", linewidth = 0.5) +
    geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.5) +
    coord_cartesian(ylim = c(-3, 3)) +
    theme_void()
}

# Solid arrow: established physics. Open dashed arrow with a "?": an
# observed link with no known mechanism.
concept_arrow <- function(open = FALSE) {
  ax <- c(0, 0.5, 0.5, 1, 0.5, 0.5, 0)
  ay <- c(-0.16, -0.16, -0.38, 0, 0.38, 0.16, 0.16)
  ggplot() +
    { if (open)
        annotate("polygon", x = ax, y = ay, fill = "white", colour = "grey40",
                 linewidth = 1.4, linetype = "32")
      else annotate("polygon", x = ax, y = ay, fill = "grey60") } +
    { if (open)
        annotate("text", x = 0.5, y = 0.78, label = "?", size = 40 / .pt,
                 fontface = "bold", colour = "grey25") } +
    coord_fixed(xlim = c(-0.05, 1.05), ylim = c(-1.1, 1.1), expand = FALSE) +
    theme_void()
}

# y = 0.68 puts column headers level with the mixed-layer header, whose
# season icons take the bottom of the cell
concept_text <- function(txt, size, face = "plain", rot = 0, y = 0.68)
  wrap_elements(full = grid::textGrob(txt, rot = rot, y = y,
                                      gp = grid::gpar(fontsize = size, fontface = face)))

# Mixed-layer header with season icons over the strips, in the strips' own
# x units (-0.12 to 2.12): a snowflake over each winter (x = 0, 1, 2), a sun
# over each summer (x = 0.5, 1.5). The strip panels share the header's width.
concept_ml_header <- function() {
  t  <- seq(0, 2 * pi, length.out = 60)
  sy <- 0.17; r <- 0.07                    # icon centre height, radius
  sun <- bind_rows(lapply(c(0.5, 1.5), function(x0) data.frame(
    x0 = x0, x = x0 + 0.55 * r * cos(t), y = sy + 0.55 * r * sin(t) * 2.4)))
  ray.a <- seq(0, 2 * pi, length.out = 9)[-9]
  rays  <- expand.grid(x0 = c(0.5, 1.5), a = ray.a) %>%
    mutate(x = x0 + 0.8 * r * cos(a), xend = x0 + 1.25 * r * cos(a),
           y = sy + 0.8 * r * sin(a) * 2.4, yend = sy + 1.25 * r * sin(a) * 2.4)
  flake <- expand.grid(x0 = c(0, 1, 2), a = seq(0, pi, length.out = 4)[-4]) %>%
    mutate(x = x0 - 1.2 * r * cos(a), xend = x0 + 1.2 * r * cos(a),
           y = sy - 1.2 * r * sin(a) * 2.4, yend = sy + 1.2 * r * sin(a) * 2.4)
  ggplot() +
    annotate("text", x = 1, y = 0.68, label = "Mixed layer", size = 22 / .pt,
             fontface = "bold") +
    geom_polygon(data = sun, aes(x = x, y = y, group = x0), fill = "#e8a33d") +
    geom_segment(data = rays, aes(x = x, y = y, xend = xend, yend = yend),
                 colour = "#e8a33d", linewidth = 1, lineend = "round") +
    geom_segment(data = flake, aes(x = x, y = y, xend = xend, yend = yend),
                 colour = "#4a7fb0", linewidth = 1.1, lineend = "round") +
    coord_cartesian(xlim = c(-0.12, 2.12), ylim = c(0, 1), expand = FALSE) +
    theme_void()
}

# Row labels with a two-way arrow between them: the system switches between
# the two states over decades
concept.side <- ggplot() +
  annotate("text", x = 0, y = c(0.78, 0.22), label = c("Variable", "Steady"),
           size = 20 / .pt, fontface = "bold") +
  annotate("segment", x = 0, xend = 0, y = 0.64, yend = 0.36, linewidth = 1,
           colour = "grey45", arrow = arrow(ends = "both", length = unit(3, "mm"),
                                            type = "closed")) +
  coord_cartesian(xlim = c(-1, 1), ylim = c(0, 1), expand = FALSE) +
  theme_void()

concept.cells <- list(
  A = concept_text("Aleutian Low", 22, "bold"),
  B = concept_ml_header(),
  C = concept_text("SST", 22, "bold"),
  S = concept.side)
for (r in names(concept.rows)) {
  k  <- if (r == "variable") c("D", "E", "F", "G", "H") else c("I", "J", "K", "L", "M")
  cr <- concept.rows[[r]]
  concept.cells[k] <- list(concept_lows(cr$lows), concept_arrow(open = TRUE),
                           concept_reemerge(cr$winters, cr$memory),
                           concept_arrow(), concept_sst(cr$sst))
}
concept.design <- "
#A#B#C
SDEFGH
SIJKLM
"
p.concept <- wrap_plots(concept.cells[c("A", "B", "C", "S", LETTERS[4:13])],
                        design = concept.design) +
  plot_layout(widths = c(1.5, 3.2, 0.8, 3.2, 0.8, 3.2), heights = c(0.32, 1, 1)) &
  theme(plot.margin = margin(4, 4, 4, 4, "mm"))
talk_save(p.concept, "Concept_AL_MLD_SST")

# --- Extremes: AR(1) and back-to-back heatwaves --------------------------------
# Section 20's simulation (Figures/AR1_extreme_event_simulation.png): the
# share of 10,000 simulated winter SST series in which a winter and the one
# before both lie above +2 SD (heatwave) of the 1950-1979 climatology (the
# slide leaves out the cold spells), at the lowest and highest observed AR(1),
# with the same trend and variance otherwise. Colours follow the noise
# slide: low AR(1) blue, high AR(1) red. The Monte Carlo 95% intervals are
# left out: at 10,000 runs they are no wider than the lines. Requires
# Section 20.
ext.cols <- c(min = "darkslateblue", max = "brown3")
ext.labs <- c(min = "Lowest observed AR(1)", max = "Highest observed AR(1)")

ext_panel <- function(reg, var, title = NULL, y.title = NULL)
  sim.out %>%
    filter(region == reg, !is.na(.data[[var]])) %>%
    mutate(condition = factor(condition, levels = names(ext.cols))) %>%
    ggplot(aes(x = year, y = .data[[var]], colour = condition)) +
    geom_line(linewidth = 0.5) +
    expand_limits(y = 0) +
    scale_colour_manual(values = ext.cols, labels = ext.labs, name = NULL) +
    talk.decades +
    labs(title = title, x = "Year", y = y.title) +
    theme_grl()

# Heatwaves only, GOA and EBS side by side, per request. Each panel keeps its
# own y range (25% vs 60% by 2026); the year title is drawn once.
p.talk.ext <- (talkify(ext_panel("GOA", "pct.hot", talk.regions[["GOA"]],
                                 "Back-to-back heatwaves (%)")) |
                 talkify(ext_panel("EBS", "pct.hot", talk.regions[["EBS"]]))) +
  plot_layout(guides = "collect", axis_titles = "collect_x") &
  talk.collect
talk_save(p.talk.ext, "AR1_heatwaves")

# --- Concept: wrap-up, as hypothetical time series -----------------------------
# Quiet (low-SD) vs loud (high-SD) Aleutian Low SLP anomalies, both white
# noise. Each AL series has arrows out to its mixed-layer depth (MLD, top)
# and SST (bottom) responses: white-shifted under the quiet AL, red-shifted
# under the loud AL. SST carries the same warming trend in both states, MLD
# none. Simulated series: no data, no statistics. Each variable has one y
# range across the two states, so amplitude and persistence compare
# directly. Black background; all MLD and SST lines light blue, so the
# states differ only in their series' shape.
set.seed(11)
wrap.n     <- 60
wrap.trend <- seq(-1.4, 1.4, length.out = wrap.n)      # SST warming, in SDs
wrap_ar1   <- function(phi) {
  x <- as.vector(arima.sim(model = list(ar = phi), n = wrap.n))
  (x - mean(x)) / sd(x)
}
wrap.bg   <- "black"
wrap.ink  <- "grey88"                                   # text, frames, arrows
wrap.resp <- "#8ecdf5"                                  # MLD and SST lines, light blue
wrap <- list(
  quiet = list(label = "\u201cQuiet\u201d\nAleutian\nLow", shift = "White-shifted",
               col = wrap.resp,
               al = 0.4 * rnorm(wrap.n), mld = wrap_ar1(0.05),
               sst = wrap_ar1(0.05) + wrap.trend),
  loud  = list(label = "\u201cLoud\u201d\nAleutian\nLow", shift = "Red-shifted",
               col = wrap.resp,
               al = 1.3 * rnorm(wrap.n), mld = wrap_ar1(0.9),
               sst = wrap_ar1(0.9) + wrap.trend))
# Quiet responses use negative AR(1), -0.5 (the lowest observed 15-yr SST
# AR(1) are -0.40 GOA and -0.61 EBS): each winter tends to undo the last, so
# multi-year extremes are rare. They are drawn from their own seed after the
# list is built, so the loud series are unchanged; this seed's draws show
# their -0.5 (sample lag-1 -0.49 MLD, -0.51 detrended SST) with no
# same-sign back-to-back excursion beyond 1.5 SD.
set.seed(23)
wrap$quiet$mld <- wrap_ar1(-0.5)
wrap$quiet$sst <- wrap_ar1(-0.5) + wrap.trend
# The SLP series get many more time steps, so they read as white noise. They
# are drawn from their own seed after the rest, so the MLD and SST series
# are unchanged from the first version of this slide.
set.seed(12)
wrap$quiet$al <- 0.4 * rnorm(400)
wrap$loud$al  <- 1.3 * rnorm(400)
wrap.ylim <- lapply(c(al = "al", mld = "mld", sst = "sst"), function(v)
  range(unlist(lapply(wrap, `[[`, v))) * 1.05)

# `title` goes above the panel, `ytitle` up its left side
wrap_panel <- function(y, col, ylim, title = NULL, ytitle = NULL)
  ggplot(data.frame(t = seq_along(y), y = y), aes(x = t, y = y)) +
    geom_hline(yintercept = 0, colour = "grey35", linewidth = 0.6) +
    geom_line(colour = col, linewidth = if (length(y) > 100) 0.7 else 1.2) +
    coord_cartesian(ylim = ylim) +
    labs(title = title, y = ytitle) +
    theme_void() +
    theme(plot.title = element_text(size = 16, face = "bold", colour = wrap.ink,
                                    hjust = 0, margin = margin(0, 0, 2, 0, "mm")),
          axis.title.y = element_text(size = 16, face = "bold", colour = wrap.ink,
                                      angle = 90, margin = margin(0, 2, 0, 0, "mm")),
          panel.border = element_rect(colour = "grey45", fill = NA, linewidth = 0.6))

# Two arrows angling out from the AL panel to the MLD (up) and SST (down)
# panels, aimed at their centres
wrap_arrows <- function()
  ggplot() +
    annotate("segment", x = 0.06, xend = 0.92, y = 0.47, yend = c(0.79, 0.2),
             colour = "grey70", linewidth = 2.2,
             arrow = arrow(length = unit(5, "mm"), type = "closed")) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void()

wrap_label <- function(txt)
  wrap_elements(full = grid::textGrob(txt, gp = grid::gpar(fontsize = 22, fontface = "bold",
                                                           col = "white", lineheight = 0.95)))

wrap.cells <- list()
for (st in names(wrap)) {
  w <- wrap[[st]]
  k <- if (st == "quiet") c("A", "B", "C", "D", "E") else c("F", "G", "H", "I", "J")
  wrap.cells[k] <- list(
    wrap_label(w$label),
    wrap_panel(w$al, "grey60", wrap.ylim$al, "SLP"),
    wrap_arrows(),
    wrap_panel(w$mld, w$col, wrap.ylim$mld, title = w$shift, ytitle = "MLD"),
    wrap_panel(w$sst, w$col, wrap.ylim$sst, ytitle = "SST"))
}
wrap.design <- "
ABCD
ABCE
####
FGHI
FGHJ
"
p.wrap <- wrap_plots(wrap.cells[LETTERS[1:10]], design = wrap.design) +
  plot_layout(widths = c(1, 3.4, 1.1, 4.6), heights = c(1, 1, 0.22, 1, 1)) &
  theme(plot.margin = margin(2, 3, 2, 3, "mm"),
        plot.background = element_rect(fill = wrap.bg, colour = NA))
talk_save(p.wrap, "Concept_wrapup_time_series", bg = wrap.bg)

# ============================================================
# SECTION 28: GLOBAL WINTER SST AR(1) — 60S-65N, 15-yr rolling windows
# ============================================================
# Every 0.25-deg ocean cell from 60S to 65N (downloads.R Section 7: the
# 60S-60N file plus a 60.25-65N strip), with the Fig. 2 method: winter
# means from complete winters only, a linear detrend over the full record,
# then 15-yr right-aligned rolling AR(1). Winter is Nov-Mar (year =
# January) north of the equator, and the austral equivalent May-Sep (five
# months centred on July) south of it; the equator row is treated as
# northern. That gives 76 complete winters everywhere (1951-2026 north,
# 1950-2025 south) and 62 rolling windows per cell. Raw SST is used: a
# winter mean differs from a winter anomaly by a constant, which detrending
# removes, so AR(1) is the same either way (Section 21).
#
# Summaries per cell, over its rolling windows: mean, median, mean of the
# ten highest and mean of the ten lowest. The windows overlap, so each set
# of ten comes from a few adjacent stretches of years.
#
# Figure: the four summaries for the Northern Hemisphere, 20-65N, drawn in
# a 10-70N frame so the data has an empty border. The SLP EOF1 palette
# (RdBu, stretched over each panel's own data range, so white sits at the
# midpoint of that panel's values), with the GOA and EBS polygons outlined.
#
# Caveat: under sea ice ERA5 holds SST at 271.46 K, so in seasonally
# ice-covered cells (Sea of Okhotsk, northern Bering Sea, Hudson Bay,
# Baltic, Labrador coast) AR(1) partly tracks ice cover (cf. Section 22).
# Windows of constant SST give no AR(1); cells with fewer than 20 valid
# windows are left out.
#
# The per-cell result is cached in ./Data (gitignored, as are the inputs).
# Requires Section 1 (polygons) and Section 21 (fig2.roll).

glob.sst.files <- c("./Data/era5_sst_global60_1950_2026.nc",
                    "./Data/era5_sst_6065N_1950_2026.nc")
glob.cache     <- "./Data/era5_sst_global65_ar1_summary.rds"

# roll_ar1_rows(), detrend_rows() and winter_matrix() are in the preamble.

# Mean, median, mean of the ten highest and of the ten lowest of each row's
# finite values
ar1_summaries <- function(ar, k = 10, min.n = 20) {
  t(apply(ar, 1, function(v) {
    v <- sort(v[is.finite(v)]); n <- length(v)
    if (n < min.n) return(rep(NA_real_, 4))
    c(mean(v), (v[ceiling(n / 2)] + v[floor(n / 2) + 1]) / 2,
      mean(tail(v, k)), mean(head(v, k)))
  }))
}

# All cells of one file, read and processed 40 latitude rows at a time
# (~0.5 GB as doubles)
glob_file_ar1 <- function(f) {
  nc.g  <- nc_open(f); on.exit(nc_close(nc.g))
  lon.g <- as.vector(ncvar_get(nc.g, "longitude"))
  lat.g <- as.vector(ncvar_get(nc.g, "latitude"))
  dt.g  <- as.Date(as.POSIXct(ncvar_get(nc.g, "valid_time"),
                              origin = "1970-01-01", tz = "UTC"))
  A.nh <- winter_matrix(dt.g, c(11, 12, 1, 2, 3),
                        function(y, m) ifelse(m %in% c(11, 12), y + 1L, y))
  A.sh <- winter_matrix(dt.g, 5:9, function(y, m) y)
  message(sprintf("%s: %d x %d cells, %d months; winters NH %s-%s (%d), SH %s-%s (%d)",
                  basename(f), length(lon.g), length(lat.g), length(dt.g),
                  colnames(A.nh)[1], tail(colnames(A.nh), 1), ncol(A.nh),
                  colnames(A.sh)[1], tail(colnames(A.sh), 1), ncol(A.sh)))
  rows <- split(seq_along(lat.g), ceiling(seq_along(lat.g) / 40))
  bind_rows(lapply(rows, function(r) {
    x <- ncvar_get(nc.g, "sst", start = c(1, min(r), 1),
                   count = c(-1, length(r), -1), collapse_degen = FALSE)
    m <- matrix(x, ncol = length(dt.g))              # rows: lon fastest, then lat
    cell.lat <- rep(lat.g[r], each = length(lon.g))
    out <- data.frame(lon = to360(rep(lon.g, length(r))), lat = cell.lat,
                      mean = NA_real_, median = NA_real_,
                      top10 = NA_real_, bottom10 = NA_real_)
    for (hem in c("N", "S")) {
      i <- if (hem == "N") cell.lat >= 0 else cell.lat < 0
      i <- i & rowSums(is.na(m)) == 0                 # ocean cells with every month
      if (!any(i)) next
      w <- m[i, , drop = FALSE] %*% (if (hem == "N") A.nh else A.sh)
      out[i, c("mean", "median", "top10", "bottom10")] <-
        ar1_summaries(roll_ar1_rows(detrend_rows(w)))
    }
    out
  }))
}

if (file.exists(glob.cache)) {
  message("Loading cached global AR(1) summaries: ", glob.cache)
  glob.ar1 <- readRDS(glob.cache)
} else {
  stopifnot(all(file.exists(glob.sst.files)))
  glob.ar1 <- bind_rows(lapply(glob.sst.files, glob_file_ar1)) %>%
    filter(!is.na(mean))
  saveRDS(glob.ar1, glob.cache, compress = "xz")
  message("Saved: ", glob.cache)
}

# --- GOA and EBS: the same summaries, from Fig. 2's series and from the
# cells inside each polygon -------------------------------------------------
glob.in <- list(GOA = inpoly_vec(glob.ar1$lon, glob.ar1$lat, goa.poly$lon, goa.poly$lat),
                EBS = inpoly_vec(glob.ar1$lon, glob.ar1$lat, ebs.poly$lon, ebs.poly$lat))
glob.study <- bind_rows(lapply(c("GOA", "EBS"), function(reg) {
  v <- sort(fig2.roll$ar1[fig2.roll$region == reg & !is.na(fig2.roll$ar1)])
  cells <- glob.ar1[glob.in[[reg]], ]
  data.frame(region = reg, source = c("region-mean series", "median of cells"),
             n.cells = c(NA, nrow(cells)),
             mean = c(mean(v), median(cells$mean)),
             median = c(median(v), median(cells$median)),
             top10 = c(mean(tail(v, 10)), median(cells$top10)),
             bottom10 = c(mean(head(v, 10)), median(cells$bottom10)))
}))
message("Rolling winter SST AR(1) summaries, GOA and EBS:")
print(mutate(glob.study, across(where(is.double), ~ round(.x, 3))))
write.csv(glob.study, "./Output/global_sst_ar1_GOA_EBS.csv", row.names = FALSE)

# --- Figure: four summaries, 20-65N ------------------------------------------
glob.nh    <- filter(glob.ar1, lat >= 20, lat <= 65)
glob.coast <- map_data("world2")
glob.polys <- bind_rows(
  data.frame(goa.poly[c("lon", "lat")], area = "GOA")[c(seq_len(nrow(goa.poly)), 1), ],
  data.frame(ebs.poly[c("lon", "lat")], area = "EBS")[c(seq_len(nrow(ebs.poly)), 1), ])

glob_panel <- function(var, title, tag, x.labels = FALSE)
  ggplot(glob.nh, aes(x = lon, y = lat)) +
    geom_raster(aes(fill = .data[[var]])) +
    geom_polygon(data = glob.coast, aes(x = long, y = lat, group = group),
                 fill = "grey80", colour = NA) +
    geom_path(data = glob.polys, aes(x = lon, y = lat, group = area),
              colour = "black", linewidth = 0.3) +
    # SLP EOF1 palette, stretched over this panel's data range
    scale_fill_distiller(palette = "RdBu", direction = -1, name = "AR(1)") +
    scale_x_continuous(breaks = seq(60, 300, 60), labels = lon_label) +
    scale_y_continuous(breaks = c(20, 40, 60), labels = function(y) paste0(y, "\u00b0N")) +
    coord_fixed(xlim = c(0, 360), ylim = c(10, 70), expand = FALSE) +
    guides(fill = guide_colourbar(barwidth = unit(3, "mm"), barheight = unit(20, "mm"),
                                  frame.colour = "black", ticks.colour = "black")) +
    labs(title = paste(tag, title), x = NULL, y = NULL) +       # tag in the title line
    theme_grl() +
    theme(panel.grid.major = element_blank(),
          axis.text.x = if (x.labels) element_text(size = 7) else element_blank(),
          axis.ticks.x = if (x.labels) element_line(linewidth = 0.25) else element_blank(),
          plot.title = element_text(size = 8, margin = margin(0, 0, 1, 0, "mm")),
          legend.box.spacing = unit(1, "mm"))

p.glob <- glob_panel("mean", "Mean of rolling AR(1)", "(a)") /
  glob_panel("median", "Median of rolling AR(1)", "(b)") /
  glob_panel("top10", "Mean of the 10 highest windows", "(c)") /
  glob_panel("bottom10", "Mean of the 10 lowest windows", "(d)", x.labels = TRUE)

ggsave("./Figures/Global_SST_AR1_NH_summary_maps.png", plot = p.glob,
       width = grl.width.full, height = 5.6, dpi = 400, bg = "white")
message("Saved: Figures/Global_SST_AR1_NH_summary_maps.png")

# ============================================================
# SECTION 29: MOM6 NEP10k HINDCAST — AL SD vs SST and MLD AR(1)
# ============================================================
# Does NOAA CEFI's MOM6-SIS2-COBALT Northeast Pacific hindcast (downloads.R
# Section 8; Drenkard et al. 2025, GMD) reproduce the observed link between
# AL SLP SD and winter SST AR(1), and does its mixed layer redden with it?
# The hindcast is forced by ERA5 (hourly, bulk formulae) with no interior
# nudging or assimilation, so its atmosphere -- and the AL SD -- is the
# observed one; the ocean's response is the model's own.
#
# Method as in Figs. 2, 4 and 5: GOA and EBS polygon means (area-weighted,
# on the regular 0.29 x 0.086 deg regrid), complete Nov-Mar winters (1994-
# 2025; the hindcast runs Jan 1993 - Dec 2025), linear detrend, then 15-yr
# right-aligned rolling AR(1): 18 windows, ending 2008-2025. Observed
# counterparts are recomputed on the same winters (ERA5 SST from Section 21,
# ORAS5 MLD from Section 7; both 0.03 kg/m3 MLD criterion) so the detrending
# matches; AL SD is Fig. 4's complete-winter series (Section 25).
# Correlations use the modified Chelton test (Section 5, one-sided).
#
# Caveats:
#   - The 18 windows span only the rise from the 2000s AR(1) minimum to the
#     2010s-20s maximum, so correlations over them are dominated by one
#     shared rise (N* ~5-8).
#   - The bulk formulae compute heat fluxes from ERA5 air temperature and
#     humidity, which were produced over the observed SST, so they pull the
#     model's SST toward the observed one (winter means r ~ 0.99). Agreement
#     in SST AR(1) is therefore weak evidence about mechanism. Mixed-layer
#     depth is not constrained that way and is the more independent test.
# Requires Sections 1, 5, 7, 21, 25 and 26.

mom6.files <- setNames(
  sprintf("./Data/MOM6_NEP/%s.nep.full.hcast.monthly.regrid.r20260701.199301-202512.nc",
          c("tos", "MLD_003")), c("tos", "MLD_003"))
mom6.cache <- "./Output/MOM6_NEP_hindcast_GOA_EBS_monthly.csv"

if (file.exists(mom6.cache)) {
  message("Loading cached MOM6 hindcast GOA/EBS monthly series: ", mom6.cache)
  mom6.monthly <- read.csv(mom6.cache)
} else {
  nc.m  <- nc_open(mom6.files[["tos"]])
  lon.m <- as.vector(ncvar_get(nc.m, "lon"))
  lat.m <- as.vector(ncvar_get(nc.m, "lat"))
  dt.m  <- as.Date("1993-01-01") + as.vector(ncvar_get(nc.m, "time"))   # days since 1993-01-01
  nc_close(nc.m)
  g.m <- expand.grid(lon = lon.m, lat = lat.m)                          # lon fastest, as the data
  # Cell area ~ cos(lat) * dlon * dlat; dlon and dlat are uniform on this grid
  w.m <- cos(g.m$lat * pi / 180)
  masks <- list(GOA = inpoly_vec(g.m$lon, g.m$lat, goa.poly$lon, goa.poly$lat),
                EBS = inpoly_vec(g.m$lon, g.m$lat, ebs.poly$lon, ebs.poly$lat))
  message(sprintf("MOM6 regrid: %d x %d, %s to %s; mask cells GOA %d, EBS %d",
                  length(lon.m), length(lat.m), format(min(dt.m), "%b %Y"),
                  format(max(dt.m), "%b %Y"), sum(masks$GOA), sum(masks$EBS)))
  region_means <- function(f, v) {
    nc <- nc_open(f); x <- ncvar_get(nc, v); nc_close(nc)
    m <- matrix(x, ncol = length(dt.m)); rm(x)
    sapply(masks, function(k) {
      y <- m[k, , drop = FALSE]; ww <- w.m[k]
      colSums(y * ww, na.rm = TRUE) / colSums((!is.na(y)) * ww)
    })
  }
  sst.m <- region_means(mom6.files[["tos"]], "tos")
  mld.m <- region_means(mom6.files[["MLD_003"]], "MLD_003")
  mom6.monthly <- data.frame(year  = as.integer(format(dt.m, "%Y")),
                             month = as.integer(format(dt.m, "%m")),
                             GOA.sst = sst.m[, "GOA"], EBS.sst = sst.m[, "EBS"],
                             GOA.mld = mld.m[, "GOA"], EBS.mld = mld.m[, "EBS"])
  write.csv(mom6.monthly, mom6.cache, row.names = FALSE)
  message("Saved: ", mom6.cache)
}

# --- Complete winters and rolling AR(1) ---------------------------------------
mom6.winter <- mom6.monthly %>%
  mutate(year = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
  filter(month %in% c(11, 12, 1, 2, 3)) %>%
  group_by(year) %>%
  filter(n() == 5) %>%
  summarise(across(-month, mean), .groups = "drop")
mom6.years <- mom6.winter$year

ar1_same <- function(x) roll_ar1_right(detrend_lin(x))
mom6.ar1 <- bind_rows(lapply(c("GOA", "EBS"), function(reg) {
  obs.sst <- fig2.winter[[reg]][match(mom6.years, fig2.winter$year)]
  obs.mld <- mld.win[[reg]][match(mom6.years, mld.win$year)]
  stopifnot(!anyNA(obs.sst), !anyNA(obs.mld))
  data.frame(region = reg, year = mom6.years,
             mom6.sst = ar1_same(mom6.winter[[paste0(reg, ".sst")]]),
             obs.sst  = ar1_same(obs.sst),
             mom6.mld = ar1_same(mom6.winter[[paste0(reg, ".mld")]]),
             obs.mld  = ar1_same(obs.mld))
})) %>%
  filter(!is.na(mom6.sst)) %>%
  left_join(select(fig4.al, year, AL.sd), by = "year")

# --- Statistics ---------------------------------------------------------------
chel_row <- function(reg, x, y, label) {
  d <- filter(mom6.ar1, region == reg)
  ct <- chelton_test(d[[x]], d[[y]])
  data.frame(region = reg, comparison = label, r = ct$r.obs, n.eff = ct$n.eff,
             p.one.sided = ct$pval, n.windows = nrow(d))
}
mom6.stats <- bind_rows(lapply(c("GOA", "EBS"), function(reg) {
  bind_rows(
    data.frame(region = reg, comparison = "winter SST, MOM6 vs ERA5 (detrended)",
               r = cor(detrend_lin(mom6.winter[[paste0(reg, ".sst")]]),
                       detrend_lin(fig2.winter[[reg]][match(mom6.years, fig2.winter$year)])),
               n.eff = NA, p.one.sided = NA, n.windows = NA),
    data.frame(region = reg, comparison = "winter MLD, MOM6 vs ORAS5 (detrended)",
               r = cor(detrend_lin(mom6.winter[[paste0(reg, ".mld")]]),
                       detrend_lin(mld.win[[reg]][match(mom6.years, mld.win$year)])),
               n.eff = NA, p.one.sided = NA, n.windows = NA),
    chel_row(reg, "mom6.sst", "obs.sst", "SST AR(1), MOM6 vs ERA5"),
    chel_row(reg, "mom6.mld", "obs.mld", "MLD AR(1), MOM6 vs ORAS5"),
    chel_row(reg, "mom6.sst", "AL.sd",   "SST AR(1) vs AL SD, MOM6"),
    chel_row(reg, "obs.sst",  "AL.sd",   "SST AR(1) vs AL SD, ERA5"),
    chel_row(reg, "mom6.mld", "AL.sd",   "MLD AR(1) vs AL SD, MOM6"),
    chel_row(reg, "obs.mld",  "AL.sd",   "MLD AR(1) vs AL SD, ORAS5"),
    chel_row(reg, "mom6.mld", "mom6.sst", "SST AR(1) vs MLD AR(1), MOM6"))
}))
message(sprintf("MOM6 hindcast vs observations, windows %d-%d:",
                min(mom6.ar1$year), max(mom6.ar1$year)))
print(mutate(mom6.stats, across(c(r, n.eff, p.one.sided), ~ round(.x, 3))))
write.csv(mom6.stats, "./Output/MOM6_NEP_hindcast_AR1_stats.csv", row.names = FALSE)

# --- Figure -------------------------------------------------------------------
# Top: AL SLP SD (complete winters), with the hindcast's 18 windows shaded.
# Below: SST AR(1) (row 2) and MLD AR(1) (row 3) for GOA and EBS. Observed
# AR(1) over the full record in grey (Figs. 2 and 5), observed AR(1) on the
# hindcast's winters in black, and MOM6 in the region colour.
mom6.regions <- c(GOA = "Gulf of Alaska", EBS = "Eastern Bering Sea")
mom6.span  <- range(mom6.ar1$year)
mom6.shade <- annotate("rect", xmin = mom6.span[1] - 0.5, xmax = mom6.span[2] + 0.5,
                       ymin = -Inf, ymax = Inf, fill = "grey93")
mom6.xlim  <- c(1964, 2027)
mom6.x     <- scale_x_continuous(limits = mom6.xlim, breaks = seq(1970, 2020, 10))
mom6.theme <- theme_grl() + theme(plot.tag = element_text(size = 9, face = "bold"))

p.mom6.al <- ggplot(filter(fig4.al, !is.na(AL.sd)), aes(x = year, y = AL.sd)) +
  mom6.shade +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_line(colour = "grey30", linewidth = 0.4, linetype = "dashed") +
  geom_point(colour = "grey30", size = 0.7, shape = 1) +
  mom6.x +
  labs(x = NULL, y = "AL SLP SD\n(z-scored)", tag = "(a)") +
  mom6.theme

mom6_panel <- function(reg, var, tag, y.title = NULL) {
  full <- if (var == "sst") filter(fig2.roll, region == reg, !is.na(ar1)) %>% select(year, ar1)
          else transmute(fig5.dat, year, ar1 = .data[[paste0(reg, ".ar1")]])
  d <- filter(mom6.ar1, region == reg)
  st <- filter(mom6.stats, region == reg)
  r.obs <- st$r[st$comparison == if (var == "sst") "SST AR(1), MOM6 vs ERA5" else "MLD AR(1), MOM6 vs ORAS5"]
  r.al  <- st[st$comparison == paste0(toupper(var), " AR(1) vs AL SD, MOM6"), ]
  lbl <- sprintf("MOM6 vs obs. r = %.2f\nMOM6 vs AL SD r = %.2f, p = %.3f",
                 r.obs, r.al$r, r.al$p.one.sided)
  series <- c(full = "Observed, full record", same = "Observed, hindcast years",
              mom6 = "MOM6 hindcast (GOA orange, EBS blue)")
  ggplot() +
    mom6.shade +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
    geom_line(data = full, aes(x = year, y = ar1, colour = "full"), linewidth = 0.35) +
    geom_line(data = d, aes(x = year, y = .data[[paste0("obs.", var)]], colour = "same"),
              linewidth = 0.45) +
    geom_line(data = d, aes(x = year, y = .data[[paste0("mom6.", var)]], colour = "mom6"),
              linewidth = 0.6) +
    annotate("text", x = mom6.xlim[1] + 1, y = -Inf, label = lbl, hjust = 0,
             vjust = -0.3, size = 6.5 / .pt, lineheight = 1) +
    scale_colour_manual(values = c(full = "grey65", same = "black", mom6 = area.colors[[reg]]),
                        breaks = names(series), labels = series, name = NULL) +
    mom6.x +
    labs(x = NULL, y = y.title, tag = tag,
         title = if (var == "sst") mom6.regions[[reg]] else NULL) +
    # One legend, from the GOA SST panel: the MOM6 colour differs by region,
    # so the panels' legends would not collect into one
    { if (!(reg == "GOA" && var == "sst")) guides(colour = "none") } +
    mom6.theme +
    theme(plot.title = element_text(size = 9, hjust = 0.5))
}

p.mom6 <- p.mom6.al /
  (mom6_panel("GOA", "sst", "(b)", "SST AR(1)") | mom6_panel("EBS", "sst", "(c)")) /
  (mom6_panel("GOA", "mld", "(d)", "MLD AR(1)") | mom6_panel("EBS", "mld", "(e)")) +
  plot_layout(heights = c(0.6, 1, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"))
ggsave("./Figures/MOM6_hindcast_AR1_comparison.png", plot = p.mom6,
       width = grl.width.full, height = 6.4, dpi = 400, bg = "white")
message("Saved: Figures/MOM6_hindcast_AR1_comparison.png")

# ============================================================
# SECTION 30: MOM6 HINDCAST MIXED-LAYER HEAT BUDGET — WHAT SETS SST AR(1)
# ============================================================
# What carries winter-to-winter SST memory in the MOM6 NEP10k hindcast
# (Section 29)? In each grid cell the monthly change in SST is split into
# the heating of the mixed layer by the net surface heat flux,
#   dT_F = Q dt / (rho cp h)     (Q = hfds, h = MLD_003, both averaged
#                                 over consecutive monthly means)
# and the residual dT_E = dT - dT_F: entrainment at the mixed-layer base,
# advection, mixing, and every approximation (SST stands in for the
# mixed-layer mean temperature, shortwave that passes below a shallow
# summer mixed layer, monthly means). The hindcast has no entrainment or
# temperature-tendency output, so the residual cannot be split further
# without its 3-D temperature (thetao, 4.6 GB). dT_F is split once more into
# the turbulent (latent + sensible, hflso + hfsso) part, which the bulk
# formulae compute from ERA5 air temperature and humidity, and the rest
# (radiation and minor terms).
#
# Winter-to-winter decomposition. The change in winter (Nov-Mar) mean SST
# from one winter to the next is exactly the mean, over the five winter
# months, of the twelve monthly increments since the same month a year
# earlier, so it splits exactly into summed increments by season and term.
# With T the linearly detrended winter mean (1994-2025, as in Section 29),
# the persistence coefficient
#   phi = cov(T_y, T_y-1) / var(T_y-1) = 1 + b_MarAug + b_SepFeb,
#   b_X = cov(S_X(y), T_y-1) / var(T_y-1),
# where S_X is the sum of one season's increments: b says how strongly that
# season erodes (negative) or rebuilds (positive) last winter's anomaly, and
# phi = 1 would be perfect memory. phi is a regression slope, close to but
# not the same as the acf-based AR(1). The season totals are just SST
# changes, so they do not depend on the budget split. Each season is then
# split into surface flux (b_F, with its turbulent part) and residual (b_E).
# That split is reliable in Sep-Feb, when the mixed layer is deep, but not
# in Mar-Aug: over a shallow summer mixed layer Q/(rho cp h) is large, and
# shortwave passing below it, plus the difference between SST and the
# layer's mean temperature, land in the residual (mean summer F and E are
# several degC per month, of opposite sign). Computed over all years and in
# the 18 rolling 15-winter windows of Section 29.
#
# Caveat: the turbulent fluxes respond to ERA5 air temperature, which
# follows the observed SST, so a persistent surface flux can be the
# atmosphere carrying memory rather than the ocean (Section 29).
# Requires Sections 1 and 29.

ml.cache <- "./Output/MOM6_NEP_hindcast_GOA_EBS_ml_budget_monthly.csv"
ml.rho <- 1025; ml.cp <- 3992          # MOM6's reference density and heat capacity

if (file.exists(ml.cache)) {
  message("Loading cached MOM6 mixed-layer budget terms: ", ml.cache)
  ml.monthly <- read.csv(ml.cache)
} else {
  mf <- function(v) sprintf("./Data/MOM6_NEP/%s.nep.full.hcast.monthly.regrid.r20260701.199301-202512.nc", v)
  nc.b  <- nc_open(mf("tos"))
  lon.b <- as.vector(ncvar_get(nc.b, "lon")); lat.b <- as.vector(ncvar_get(nc.b, "lat"))
  dt.b  <- as.Date("1993-01-01") + as.vector(ncvar_get(nc.b, "time"))
  nc_close(nc.b)
  # Read only the box holding both polygons
  bi <- which(lon.b >= 182 & lon.b <= 235); bj <- which(lat.b >= 49 & lat.b <= 66)
  g.b <- expand.grid(lon = lon.b[bi], lat = lat.b[bj])
  read_box <- function(v) {
    nc <- nc_open(mf(v)); on.exit(nc_close(nc))
    matrix(ncvar_get(nc, v, start = c(min(bi), min(bj), 1),
                     count = c(length(bi), length(bj), -1)), ncol = length(dt.b))
  }
  T.b <- read_box("tos"); h.b <- read_box("MLD_003"); Q.b <- read_box("hfds")
  Qt.b <- read_box("hflso") + read_box("hfsso")
  # Increment j (j = 2..n) runs from mid-month j-1 to mid-month j; fluxes and
  # depths are averaged over the two months
  n.b   <- length(dt.b)
  days  <- as.numeric(diff(seq(as.Date(format(dt.b[1], "%Y-%m-01")), by = "month",
                               length.out = n.b + 1)))
  dtsec <- (days[-n.b] + days[-1]) / 2 * 86400
  pair  <- function(m) (m[, -n.b, drop = FALSE] + m[, -1, drop = FALSE]) / 2
  hm    <- pair(h.b)
  F.b   <- sweep(pair(Q.b), 2, dtsec, "*") / (ml.rho * ml.cp * hm)
  Ft.b  <- sweep(pair(Qt.b), 2, dtsec, "*") / (ml.rho * ml.cp * hm)
  dT.b  <- T.b[, -1, drop = FALSE] - T.b[, -n.b, drop = FALSE]
  ok.b  <- rowSums(is.na(T.b) | is.na(h.b) | is.na(Q.b) | is.na(Qt.b)) == 0
  w.b   <- cos(g.b$lat * pi / 180)
  ml.monthly <- bind_rows(lapply(c("GOA", "EBS"), function(reg) {
    poly <- if (reg == "GOA") goa.poly else ebs.poly
    k <- ok.b & inpoly_vec(g.b$lon, g.b$lat, poly$lon, poly$lat)
    wm <- function(m) colSums(m[k, , drop = FALSE] * w.b[k]) / sum(w.b[k])
    data.frame(region = reg,
               year  = as.integer(format(dt.b, "%Y")),
               month = as.integer(format(dt.b, "%m")),
               T  = wm(T.b), dT = c(NA, wm(dT.b)),
               F  = c(NA, wm(F.b)), F.turb = c(NA, wm(Ft.b)), n.cells = sum(k))
  }))
  write.csv(ml.monthly, ml.cache, row.names = FALSE)
  message("Saved: ", ml.cache)
}

# Region SST here should be Section 29's (same masks and weights; cells with
# any missing month are dropped here)
ml.check <- ml.monthly %>%
  inner_join(transmute(mom6.monthly, year, month, GOA = GOA.sst, EBS = EBS.sst), by = c("year", "month")) %>%
  mutate(s29 = ifelse(region == "GOA", GOA, EBS)) %>%
  group_by(region) %>% summarise(max.diff = max(abs(T - s29)), .groups = "drop")
message("Mixed-layer budget SST vs Section 29 SST, max |diff| (degC):")
print(as.data.frame(ml.check))

# --- Winter means and the summed increments between consecutive winters -----
ml.seasons <- list(SepFeb = c(9:12, 1, 2), MarAug = 3:8)   # month an increment ends
ml_decompose <- function(d) {
  d <- arrange(d, year, month)
  d$E <- d$dT - d$F
  idx <- function(y, m) which(d$year == y & d$month == m)
  win.months <- list(c(-1, 11), c(-1, 12), c(0, 1), c(0, 2), c(0, 3))
  years <- (min(d$year) + 1):max(d$year)
  years <- years[sapply(years, function(y) all(sapply(win.months, function(wm)
    length(idx(y + wm[1], wm[2])) == 1)))]
  wT <- sapply(years, function(y) mean(sapply(win.months, function(wm) d$T[idx(y + wm[1], wm[2])])))
  sums <- function(y, col, months = 1:12) mean(sapply(win.months, function(wm) {
    i <- idx(y + wm[1], wm[2]); j <- (i - 11):i
    sum(d[[col]][j] * (d$month[j] %in% months))
  }))
  out <- data.frame(year = years, T = wT)
  later <- years[-1]
  out$S.dT <- c(NA, sapply(later, sums, col = "dT"))
  for (sn in names(ml.seasons)) for (col in c("dT", "F", "F.turb", "E"))
    out[[paste("S", col, sn, sep = ".")]] <- c(NA, sapply(later, sums, col = col,
                                                          months = ml.seasons[[sn]]))
  out
}
ml.winter <- bind_rows(lapply(split(ml.monthly, ml.monthly$region), function(d)
  cbind(region = d$region[1], ml_decompose(d))))
ml.closure <- ml.winter %>% group_by(region) %>%
  summarise(max.diff = max(abs(S.dT - c(NA, diff(T))), na.rm = TRUE), .groups = "drop")
message("Closure, summed increments vs change in winter-mean SST, max |diff|:")
print(as.data.frame(ml.closure))

# Regression of each summed term on last winter's anomaly, over the pairs of
# consecutive winters in `w` (Td: detrended over the full record)
ml_coefs <- function(w) {
  w <- w %>% mutate(Tprev = lag(Td)) %>% filter(!is.na(Tprev))
  b <- function(x) cov(x, w$Tprev) / var(w$Tprev)
  out <- data.frame(phi = b(w$Td), n.pairs = nrow(w))
  for (sn in names(ml.seasons)) {
    out[[paste0("b.", sn)]]          <- b(w[[paste0("S.dT.", sn)]])
    out[[paste0("b.F.", sn)]]        <- b(w[[paste0("S.F.", sn)]])
    out[[paste0("b.F.turb.", sn)]]   <- b(w[[paste0("S.F.turb.", sn)]])
    out[[paste0("b.E.", sn)]]        <- b(w[[paste0("S.E.", sn)]])
  }
  out
}
ml.winter <- ml.winter %>% group_by(region) %>% mutate(Td = detrend_lin(T)) %>% ungroup()
ml.full <- bind_rows(lapply(split(ml.winter, ml.winter$region), function(w)
  cbind(region = w$region[1], window.end = NA, ml_coefs(w))))
# Rolling windows: winters e-14..e and the 14 consecutive pairs inside them
ml.roll <- bind_rows(lapply(split(ml.winter, ml.winter$region), function(w)
  bind_rows(lapply((min(w$year) + 14):max(w$year), function(e)
    cbind(region = w$region[1], window.end = e,
          ml_coefs(filter(w, year >= e - 14, year <= e))))))) %>%
  left_join(transmute(mom6.ar1, region, window.end = year, ar1 = mom6.sst),
            by = c("region", "window.end"))
for (x in list(ml.full, ml.roll))
  stopifnot(isTRUE(all.equal(x$phi, 1 + x$b.SepFeb + x$b.MarAug)),
            isTRUE(all.equal(x$b.SepFeb, x$b.F.SepFeb + x$b.E.SepFeb)),
            isTRUE(all.equal(x$b.MarAug, x$b.F.MarAug + x$b.E.MarAug)))

ml.terms.all <- c("phi", "b.MarAug", "b.SepFeb", "b.F.SepFeb", "b.F.turb.SepFeb",
                  "b.E.SepFeb", "b.F.MarAug", "b.F.turb.MarAug", "b.E.MarAug")
ml.change <- ml.roll %>% group_by(region) %>%
  summarise(r.phi.ar1 = cor(phi, ar1),
            across(all_of(ml.terms.all), ~ last(.x) - first(.x), .names = "d.{.col}"),
            .groups = "drop")
message("Persistence decomposition, all winters 1994-2025:")
print(as.data.frame(mutate(ml.full, across(where(is.double), ~ round(.x, 2)))))
message("Change from the first (2008) to the last (2025) window:")
print(as.data.frame(mutate(ml.change, across(where(is.double), ~ round(.x, 2)))))
write.csv(bind_rows(ml.full, select(ml.roll, -ar1)),
          "./Output/MOM6_NEP_ml_budget_persistence.csv", row.names = FALSE)

# --- Figure -------------------------------------------------------------------
# Top row: persistence phi and the season totals it is made of. Bottom row:
# the autumn-winter (Sep-Feb) total split into surface heat flux, its
# turbulent part, and the residual. Colours avoid the GOA/EBS colours.
ml_panel <- function(reg, terms, labs, cols, ltys, y.title = NULL, title = TRUE)
  ml.roll %>%
    filter(region == reg) %>%
    select(window.end, all_of(names(terms))) %>%
    pivot_longer(-window.end, names_to = "term") %>%
    mutate(term = factor(term, levels = names(terms))) %>%
    ggplot(aes(x = window.end, y = value, colour = term, linetype = term)) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
    geom_line(linewidth = 0.55) +
    scale_colour_manual(values = cols, labels = terms, name = NULL) +
    scale_linetype_manual(values = ltys, labels = terms, name = NULL) +
    scale_x_continuous(breaks = seq(2008, 2024, 4)) +
    labs(title = if (title) mom6.regions[[reg]] else NULL,
         x = "Year (end of 15-yr window)", y = y.title) +
    theme_grl() +
    theme(plot.title = element_text(size = 9, hjust = 0.5))

ml.top <- c(phi = "Persistence φ = 1 + Mar-Aug + Sep-Feb",
            b.MarAug = "Mar-Aug change", b.SepFeb = "Sep-Feb change")
ml.bot <- c(b.SepFeb = "Sep-Feb change =", b.F.SepFeb = "surface heat flux",
            b.F.turb.SepFeb = "  of which latent + sensible", b.E.SepFeb = "+ residual (entrainment, advection, mixing)")
row_of <- function(terms, cols, ltys, y.title, title)
  (ml_panel("GOA", terms, NULL, cols, ltys, y.title, title) |
     ml_panel("EBS", terms, NULL, cols, ltys, NULL, title)) +
  plot_layout(guides = "collect", axis_titles = "collect_x") &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"), legend.key.width = unit(6, "mm"))
p.ml <- wrap_elements(full = row_of(ml.top, c(phi = "black", b.MarAug = "#CC79A7", b.SepFeb = "#009E73"),
                                    c(phi = "solid", b.MarAug = "solid", b.SepFeb = "solid"),
                                    "Contribution to winter-to-\nwinter SST persistence", TRUE)) /
  wrap_elements(full = row_of(ml.bot, c(b.SepFeb = "#009E73", b.F.SepFeb = "#6a3d9a",
                                        b.F.turb.SepFeb = "#6a3d9a", b.E.SepFeb = "grey45"),
                              c(b.SepFeb = "solid", b.F.SepFeb = "solid",
                                b.F.turb.SepFeb = "22", b.E.SepFeb = "solid"),
                              "Sep-Feb contribution", FALSE))
ggsave("./Figures/MOM6_ml_budget_persistence.png", plot = p.ml,
       width = grl.width.full, height = 5.2, dpi = 400, bg = "white")
message("Saved: Figures/MOM6_ml_budget_persistence.png")

# ============================================================
# SECTION 31: ADF&G COMMERCIAL SALMON CATCH — 15-YR ROLLING AR(1)
# ============================================================
# Commercial salmon catch (numbers of fish) by ADF&G management area and
# species, 1950-2025, for testing whether biological responses have
# reddened along with SST. No single ADF&G file covers the period, so three
# ADF&G-derived sources (downloads.R Section 9) are spliced:
#   - 1950-1997  Byerly et al. (1999), ADF&G RIR 5J99-05 (subareas summed).
#   - 1998-2016  ADF&G annual management report compilation (KNB/SASAP)
#                for all areas but Southeast and PWS, which come from ADF&G
#                fish-ticket totals (KNB/SASAP). The compilation ends in 2015
#                for the AYK areas, so 2016 is missing there.
#   - 2017-2025  ADF&G preliminary season summary tables.
# Yukon switches to the compilation in 1995, not 1998: it and Byerly disagree
# there (chum by ~4x), and the compilation matches ADF&G's modern tables.
# Areas: Southeast (incl. Yakutat), Prince William Sound (incl. Copper and
# Bering rivers), Cook Inlet, Kodiak, Chignik, Alaska Peninsula (North and
# South Peninsula and Aleutians), Bristol Bay, Kuskokwim, Yukon, Norton
# Sound, Kotzebue.
#
# Splice checks against ADF&G's own 2013 and 2014 tables are printed: area
# totals agree within ~3% except Southeast and PWS, where fish tickets run
# 2-10% low (likely hatchery cost-recovery catch), so those two series may
# step up slightly at 2016/2017.
#
# Analysis (per Mike's notes of 2026-10-30):
#   - Areas north of Bristol Bay (Kuskokwim, Yukon, Norton Sound, Kotzebue)
#     are left out; their catch is kept in the output file only.
#   - Ecosystems: GOA = Southeast, PWS, Cook Inlet, Kodiak, Chignik;
#     EBS = Bristol Bay and the Alaska Peninsula (North and South, as asked).
#   - Species: GOA odd- and even-year pink (by catch year), sockeye, chum
#     and coho; EBS sockeye only.
#   - Each catch is moved to its approximate year of ocean entry: pink and
#     coho 1 year before catch, sockeye 2 (mostly x.2 and x.3 ages, mean
#     ~2.4 ocean years), chum 3 (mostly 0.3). A uniform lag moves a series
#     along the time axis without changing its AR(1).
#   - Per series (one area, or the ecosystem total of catches), log catch is
#     linearly detrended over its record, then a right-aligned rolling AR(1)
#     over 15 years: 15 annual values, or 8 values for a pink line (one per
#     generation), so pink AR(1) is generation to generation and noisy.
#   - A zero or missing catch has no log; any window containing one gets
#     no AR(1).
#   - AR(1) is also computed on log catch without detrending (ar1.raw), as
#     the persistence stakeholders experience: a trend within a window then
#     counts as persistence.
#   - Series end at 2025 minus the ocean-entry lag on the time axis: the
#     last catch year is 2025 (2024 for even-year pink). ADF&G's 2026 table
#     was not yet posted on 2026-10-30.

salmon.dir   <- "./Data/ADFG_salmon"
salmon.areas <- c("Southeast", "Prince William Sound", "Cook Inlet", "Kodiak", "Chignik",
                  "Alaska Peninsula", "Bristol Bay", "Kuskokwim", "Yukon", "Norton Sound", "Kotzebue")
salmon.sp    <- c("chinook", "sockeye", "coho", "pink", "chum")

# --- ADF&G annual harvest tables (PDF) ---------------------------------------
# One block per area; each species row gives average weight, price, number
# of fish, pounds and value. A species row without numbers is a zero catch
# ("No Harvest", or no fishery) unless the block says "Confidential".
parse_adfg_harvest <- function(f, year) {
  L <- trimws(unlist(strsplit(paste(pdftools::pdf_text(f), collapse = "\n"), "\n")))
  thousands <- any(grepl("IN THOUSANDS", L, ignore.case = TRUE))
  keys <- c("SOUTHEAST" = "Southeast", "PRINCE WILLIAM SOUND" = "Prince William Sound",
            "COOK INLET" = "Cook Inlet", "BRISTOL BAY" = "Bristol Bay", "KODIAK" = "Kodiak",
            "CHIGNIK" = "Chignik", "ALASKA PENINSULA" = "Alaska Peninsula",
            "KUSKOKWIM" = "Kuskokwim", "YUKON" = "Yukon", "NORTON SOUND" = "Norton Sound",
            "KOTZEBUE" = "Kotzebue", "ALASKA TOTALS" = "STOP")
  area <- NA; rows <- list(); conf <- character(0)
  for (s in L) {
    hit <- names(keys)[startsWith(toupper(s), names(keys))]
    if (length(hit)) {
      area <- keys[[hit[which.max(nchar(hit))]]]
      if (area == "STOP") break                       # area subtotals follow
    }
    if (is.na(area)) next
    if (grepl("confidential", s, ignore.case = TRUE)) conf <- union(conf, area)
    sp <- regmatches(toupper(s), regexpr("\\b(CHINOOK|SOCKEYE|COHO|PINK|CHUM)\\b", toupper(s)))
    if (!length(sp)) next
    rest <- sub(paste0(".*\\b", sp, "\\b"), "", toupper(s))
    if (grepl("[A-Z]", rest)) next                    # a note ("NO MAJOR BUYER ..."): no catch
    tok  <- regmatches(rest, gregexpr("\\$?[0-9][0-9,]*(\\.[0-9]+)?", rest))[[1]]
    nums <- as.numeric(gsub(",", "", tok[!startsWith(tok, "$")]))   # weight, fish, pounds
    if (length(nums) == 0) next                       # no catch reported
    if (length(nums) < 3) stop(basename(f), ": cannot read ", area, " ", sp, ": ", s)
    rows[[length(rows) + 1]] <- data.frame(area = area, species = tolower(sp),
                                           catch = nums[2] * if (thousands) 1000 else 1)
  }
  got <- aggregate(catch ~ area + species, do.call(rbind, rows), sum)   # AK Pen N + S
  expand.grid(area = salmon.areas, species = salmon.sp, stringsAsFactors = FALSE) %>%
    left_join(got, by = c("area", "species")) %>%
    mutate(year = year,
           catch = ifelse(is.na(catch), ifelse(area %in% conf, NA, 0), catch),
           source = "ADF&G harvest table")
}

# --- 1950-1997: Byerly et al. (1999), thousands of fish ------------------------
byerly.map <- c(NSE = "Southeast", SSE = "Southeast", YAK = "Southeast", GSE = "Southeast",
                PWS = "Prince William Sound", COP = "Prince William Sound", BER = "Prince William Sound",
                CKI = "Cook Inlet", KOD = "Kodiak", CHG = "Chignik", NOP = "Alaska Peninsula",
                SOP = "Alaska Peninsula", ALU = "Alaska Peninsula", BRB = "Bristol Bay",
                KSK = "Kuskokwim", YUK = "Yukon", NRS = "Norton Sound", KTZ = "Kotzebue")
byerly <- read.csv(file.path(salmon.dir, "byerly_1999_catch_by_area.csv"))
stopifnot(all(byerly$Region %in% names(byerly.map)))
salmon.byerly <- bind_rows(lapply(salmon.sp, function(s) {
  v <- byerly[[tools::toTitleCase(s)]]
  # one non-numeric cell (unallocated Southeast chinook, 1955: "I") counts as 0
  data.frame(year = byerly$Year, area = byerly.map[byerly$Region], species = s,
             catch = 1000 * suppressWarnings(as.numeric(ifelse(v == "I", "0", v))))
})) %>%
  group_by(year, area, species) %>% summarise(catch = sum(catch), .groups = "drop") %>%
  filter(year >= 1950, year <= 1997, !(area == "Yukon" & year >= 1995)) %>%
  mutate(source = "Byerly et al. 1999")

# --- 1998-2016: ADF&G management report compilation; fish tickets for SE/PWS ---
sasap.map <- c("Alaska Peninsula and Aleutian Islands" = "Alaska Peninsula", "Bristol Bay" = "Bristol Bay",
               "Chignik" = "Chignik", "Cook Inlet" = "Cook Inlet", "Kodiak" = "Kodiak",
               "Kotzebue" = "Kotzebue", "Kuskokwim" = "Kuskokwim", "Norton Sound" = "Norton Sound",
               "Yukon" = "Yukon")
salmon.sasap <- read.csv(file.path(salmon.dir, "sasap_commercial_harvest_reports.csv")) %>%
  filter(SASAP.Region %in% names(sasap.map)) %>%
  mutate(area = unname(sasap.map[SASAP.Region])) %>%
  group_by(year, area, species) %>% summarise(catch = sum(harvest), .groups = "drop") %>%
  filter(year <= 2016, year >= ifelse(area == "Yukon", 1995, 1998)) %>%
  # These files list only species that were caught: a species missing from
  # an area-year that has other records is a zero catch
  complete(nesting(year, area), species = salmon.sp, fill = list(catch = 0)) %>%
  mutate(source = "ADF&G management reports (SASAP)")
ticket.map <- c("Juneau Hanies" = "Southeast", "Ketchikan Craig" = "Southeast",
                "Petersburg Wrangell" = "Southeast", "Sitka Pelican" = "Southeast", "Yakutat" = "Southeast",
                "PWS excluding CRBRED" = "Prince William Sound", "PWS Copper Bering Rivers" = "Prince William Sound",
                "PWS Eastern District" = "Prince William Sound")
salmon.tickets <- read.csv(file.path(salmon.dir, "sasap_fish_tickets_area_by_year.csv")) %>%
  filter(AREA %in% names(ticket.map), Species %in% salmon.sp) %>%
  mutate(area = unname(ticket.map[AREA])) %>%
  group_by(year = YEAR, area, species = Species) %>%
  summarise(catch = sum(No_of_Fish, na.rm = TRUE), .groups = "drop") %>%
  complete(nesting(year, area), species = salmon.sp, fill = list(catch = 0)) %>%
  mutate(source = "ADF&G fish tickets (SASAP)")

# --- 2017-2025, and 2013-2014 for the splice check -----------------------------
salmon.tables <- bind_rows(lapply(c(2013, 2014, 2017:2025), function(y)
  parse_adfg_harvest(file.path(salmon.dir, sprintf("adfg_harvest_%d.pdf", y)), y)))

salmon.check <- inner_join(
  filter(salmon.tables, year %in% c(2013, 2014)),
  bind_rows(filter(salmon.tickets, year %in% c(2013, 2014)), filter(salmon.sasap, year %in% c(2013, 2014))),
  by = c("year", "area", "species"), suffix = c(".adfg", ".splice")) %>%
  group_by(area, year) %>%
  summarise(ratio = sum(catch.splice) / sum(catch.adfg, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = year, values_from = ratio, names_prefix = "splice/ADF&G ")
message("Splice check, 1998-2016 sources vs ADF&G's own 2013 and 2014 tables (area totals):")
print(as.data.frame(mutate(salmon.check, across(where(is.numeric), ~ round(.x, 3)))))

# --- Spliced series, 1950-2025 ------------------------------------------------
salmon.catch <- bind_rows(
  salmon.byerly,
  salmon.sasap,
  filter(salmon.tickets, year >= 1998, year <= 2016),
  filter(salmon.tables, year >= 2017)) %>%
  right_join(expand.grid(year = 1950:2025, area = salmon.areas, species = salmon.sp,
                         stringsAsFactors = FALSE), by = c("year", "area", "species")) %>%
  mutate(area = factor(area, levels = salmon.areas), species = factor(species, levels = salmon.sp)) %>%
  arrange(area, species, year)
stopifnot(!anyDuplicated(salmon.catch[c("year", "area", "species")]))
salmon.catch <- bind_rows(
  salmon.catch,
  salmon.catch %>% group_by(year, area) %>%
    summarise(catch = if (anyNA(catch)) NA_real_ else sum(catch),
              source = paste(unique(na.omit(source)), collapse = "; "), .groups = "drop") %>%
    mutate(species = factor("all species", levels = c(salmon.sp, "all species")))) %>%
  mutate(species = factor(species, levels = c(salmon.sp, "all species")))
write.csv(salmon.catch, "./Output/ADFG_salmon_catch_by_area_1950_2025.csv", row.names = FALSE)

# --- Ecosystem series: lag to ocean entry, aggregate, detrend, rolling AR(1) ---
salmon.eco  <- c("Southeast" = "GOA", "Prince William Sound" = "GOA", "Cook Inlet" = "GOA",
                 "Kodiak" = "GOA", "Chignik" = "GOA", "Bristol Bay" = "EBS", "Alaska Peninsula" = "EBS")
salmon.lag  <- c(pink = 1, coho = 1, sockeye = 2, chum = 3)   # years from ocean entry to catch
salmon.sets <- data.frame(eco = c("GOA", "GOA", "GOA", "GOA", "GOA", "EBS"),
                          species = c("pink", "pink", "sockeye", "chum", "coho", "sockeye"),
                          line = c("odd", "even", "all", "all", "all", "all"))
salmon.sets$panel <- with(salmon.sets, paste(eco, ifelse(line == "all", species,
                                                         paste0(line, "-year pink"))))

roll_ar1_strict <- function(x, width)
  roll_right(x, width, function(v) if (anyNA(v)) NA_real_ else
    acf(v, lag.max = 1, plot = FALSE)$acf[2])

salmon.series <- bind_rows(lapply(seq_len(nrow(salmon.sets)), function(k) {
  st <- salmon.sets[k, ]
  d  <- salmon.catch %>%
    filter(as.character(species) == st$species, as.character(area) %in% names(salmon.eco),
           salmon.eco[as.character(area)] == st$eco) %>%
    mutate(area = as.character(area),
           line = ifelse(year %% 2 == 1, "odd", "even")) %>%
    filter(st$line == "all" | line == st$line)
  # each area, and the ecosystem total (strict: missing if any area is)
  d <- bind_rows(select(d, year, area, catch),
                 d %>% group_by(year) %>%
                   summarise(catch = if (anyNA(catch)) NA_real_ else sum(catch), .groups = "drop") %>%
                   mutate(area = paste(st$eco, "total")))
  d %>%
    mutate(eco = st$eco, species = st$species, line = st$line, panel = st$panel,
           ocean.entry = year - salmon.lag[[st$species]]) %>%
    group_by(area) %>%
    arrange(ocean.entry, .by_group = TRUE) %>%
    mutate(log.catch = ifelse(!is.na(catch) & catch > 0, log(catch), NA),
           log.detr  = detrend_lin(log.catch),
           ar1       = roll_ar1_strict(log.detr, if (st$line == "all") 15 else 8),
           ar1.raw   = roll_ar1_strict(log.catch, if (st$line == "all") 15 else 8)) %>%
    ungroup()
}))
# Check the detrending: no linear trend is left in any detrended series
salmon.trend.left <- salmon.series %>% group_by(panel, area) %>%
  summarise(slope = coef(lm(log.detr ~ ocean.entry))[2], .groups = "drop")
stopifnot(max(abs(salmon.trend.left$slope)) < 1e-10)
message(sprintf("Detrending check: max |remaining slope| = %.1e per year (%d series)",
                max(abs(salmon.trend.left$slope)), nrow(salmon.trend.left)))

write.csv(select(salmon.series, panel, eco, species, line, area, catch.year = year, ocean.entry,
                 catch, log.catch, log.detr, ar1, ar1.raw),
          "./Output/ADFG_salmon_catch_AR1_ecosystem.csv", row.names = FALSE)
message("Rolling AR(1) windows per series (ocean-entry years of the last window):")
print(as.data.frame(salmon.series %>% filter(!is.na(ar1)) %>% group_by(panel, area) %>%
                      summarise(windows = n(), first = min(ocean.entry), last = max(ocean.entry),
                                .groups = "drop")))

# --- Figures: species x ecosystem ------------------------------------------------
# One panel per species and ecosystem; thin lines are areas, the heavy black
# line the ecosystem total. Area colours avoid the GOA/EBS figure colours.
# Pink lines are drawn at their own two-year spacing; missing values are
# kept, so lines break at gaps.
salmon.area.cols <- c("Southeast" = "#1b9e77", "Prince William Sound" = "#7570b3",
                      "Cook Inlet" = "#e7298a", "Kodiak" = "#66a61e", "Chignik" = "#a6761d",
                      "Bristol Bay" = "#e6ab02", "Alaska Peninsula" = "#666666")
salmon.plot <- salmon.series %>%
  mutate(panel = factor(panel, levels = salmon.sets$panel),
         total = grepl("total$", area),
         area  = factor(ifelse(total, "Ecosystem total", area),
                        levels = c(names(salmon.area.cols), "Ecosystem total")))
salmon_fig <- function(var, y.title, file, x.title, x.lim, ref = NULL) {
  p <- ggplot(salmon.plot, aes(x = ocean.entry, y = .data[[var]], group = area)) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
    geom_line(data = filter(salmon.plot, !total), aes(colour = area), linewidth = 0.35, na.rm = TRUE) +
    { if (!is.null(ref))      # the detrended ecosystem AR(1), for comparison
        geom_line(data = filter(salmon.plot, total), aes(y = .data[[ref]]), colour = "black",
                  linewidth = 0.5, linetype = "22", na.rm = TRUE) } +
    geom_line(data = filter(salmon.plot, total), colour = "black", linewidth = 0.9, na.rm = TRUE) +
    facet_wrap(~ panel, ncol = 3) +
    scale_colour_manual(values = salmon.area.cols, name = NULL, drop = TRUE) +
    scale_x_continuous(limits = x.lim, breaks = seq(1950, 2020, 10)) +
    labs(x = x.title, y = y.title) +
    theme_grl() +
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(1, "mm")) +
    guides(colour = guide_legend(nrow = 1))
  ggsave(file, plot = p, width = grl.width.full, height = 4.4, dpi = 400, bg = "white")
  message("Saved: ", file)
}
salmon_fig("ar1", "AR(1) of detrended log catch, 15-yr window",
           "./Figures/Salmon_catch_AR1_ecosystem.png",
           "Year of ocean entry (end of 15-yr window)", c(1960, 2024))
salmon_fig("log.detr", "Log catch, linearly detrended",
           "./Figures/Salmon_catch_detrended_ecosystem.png",
           "Year of ocean entry", c(1946, 2024))
salmon_fig("ar1.raw", "AR(1) of log catch, not detrended, 15-yr window\n(dashed: ecosystem total, detrended)",
           "./Figures/Salmon_catch_AR1_ecosystem_not_detrended.png",
           "Year of ocean entry (end of 15-yr window)", c(1960, 2024), ref = "ar1")

# ============================================================
# SECTION 32: OBSERVATIONS vs MOM6 — SST AND MLD REGRESSED ON THE AL
# ============================================================
# Three regression maps -- SST AR(1) on AL SLP SD (Fig. 4a, Section 17),
# winter MLD anomaly on winter AL SLP anomaly (Fig. 5a, Section 6) and MLD
# AR(1) on AL SLP SD (Section 9) -- computed side by side from observations
# (ERA5 SST, ORAS5 MLD) and from the MOM6 NEP10k hindcast (downloads.R
# Sections 8 and 10).
# Everything but the spatial domain is identical between the two: one
# function handles every source and variable.
#   - Months Jan 1993 - Dec 2025 (the hindcast's span); per cell, monthly
#     anomalies from that period's monthly climatology, then a linear
#     detrend of the monthly anomalies
#   - Nov-Mar winter means (year = January), complete winters 1994-2025
#   - SST and MLD AR(1): 15-yr right-aligned rolling AR(1) (windows ending
#     2008-2025), regressed on Section 5's AL SLP SD (al$AL.sd), as in
#     Sections 17 and 9
#   - MLD anomaly: regressed on Section 5's winter AL SLP anomaly (al$SLP,
#     32 winters), as in Section 6
#   - GLS with AR(1) errors (ML) per cell; Benjamini-Hochberg FDR over each
#     map's cells; averaged to 0.5 deg for plotting, q <= 0.05 contour
#   - Colour limits shared across each row: max |beta| for the AR(1) maps
#     (Sections 17 and 9), the 98th percentile of |beta| for the MLD anomaly
#     (Section 6)
# Domain: the observed maps' domain (160-250E, 20-66N) for both: ERA5 0.25
# deg and ORAS5 ORCA025 cells, and the MOM6 cells inside it (CEFI's regular
# grid; the hindcast's own domain extends to 11-81N and is cropped). FDR is
# computed over each map's plotted cells, as in Section 6. The hindcast is
# forced by ERA5, so the AL indices are the same for both.
# The common period gives the AR(1) maps only 18 windows, spanning the rise
# from the late-2000s minimum in AL SD and SST AR(1): regressions over them
# are dominated by that one rise. The observed maps over 1964-2026 (Figs. 4a,
# 5a) are a different, longer test.
# Requires Sections 1, 4 and 5.

cmp.cache  <- "./Data/MOM6_NEP/obs_vs_mom6_AL_regressions.rds"   # gitignored
cmp.period <- as.Date(c("1993-01-01", "2025-12-31"))
cmp.win    <- 1994:2025                          # complete Nov-Mar winters
cmp.ends   <- cmp.win[15:length(cmp.win)]        # 15-yr window ends
cmp.x <- list(sst.ar1 = al$AL.sd[match(cmp.ends, al$year)],
              mld     = al$SLP[match(cmp.win, al$year)],
              mld.ar1 = al$AL.sd[match(cmp.ends, al$year)])
stopifnot(!anyNA(unlist(cmp.x)))

# One pipeline for every source: m is cells x months. Winter means of the
# detrended monthly anomalies (cells x 1994-2025 winters), for the ocean
# cells (`ok`) with every month
cmp_winter <- function(m, dates) {
  in.p <- dates >= cmp.period[1] & dates <= cmp.period[2]
  stopifnot(sum(in.p) == 396)                   # 33 years x 12 months
  m <- m[, in.p, drop = FALSE]; dates <- dates[in.p]
  ok <- rowSums(is.na(m)) == 0                   # ocean cells with every month
  m  <- m[ok, , drop = FALSE]
  mo <- as.integer(format(dates, "%m"))
  for (k in 1:12) { j <- mo == k; m[, j] <- m[, j] - rowMeans(m[, j, drop = FALSE]) }
  A <- winter_matrix(dates, c(11, 12, 1, 2, 3),
                     function(y, mm) ifelse(mm %in% c(11, 12), y + 1L, y))
  stopifnot(identical(as.integer(colnames(A)), cmp.win))
  list(W = detrend_rows(m) %*% A, ok = ok)
}
cmp_regress <- function(m, dates, lon, lat, var, source) {
  w  <- cmp_winter(m, dates); ok <- w$ok
  Y  <- if (grepl("ar1", var)) roll_ar1_rows(w$W) else w$W
  x <- cmp.x[[var]]
  # GLS per cell, in parallel; windows of constant SST (held at the
  # freezing point under sea ice) give no AR(1)
  fit_cell <- function(y) {
    okc <- is.finite(y)
    if (sum(okc) < 10) return(c(NA_real_, NA_real_))
    fit <- tryCatch(nlme::gls(y ~ x, data = data.frame(y = y[okc], x = x[okc]),
                              correlation = nlme::corAR1(form = ~ 1), method = "ML"),
                    error = function(e) NULL)
    if (is.null(fit)) return(c(NA_real_, NA_real_))
    s <- summary(fit)$tTable
    c(s[2, 1], s[2, 4])
  }
  chunks <- split(seq_len(nrow(Y)), cut(seq_len(nrow(Y)), 64, labels = FALSE))
  b <- do.call(rbind, parallel::mclapply(chunks, function(i) t(apply(Y[i, , drop = FALSE], 1, fit_cell)),
                                         mc.cores = max(1, parallel::detectCores() - 2)))
  message(sprintf("  %s %s: %d cells", source, var, nrow(Y)))
  data.frame(source = source, var = var, lon = lon[ok], lat = lat[ok],
             beta = b[, 1], pval = b[, 2]) %>% filter(!is.na(beta))
}

# Inputs, loaded only when a map is not yet in the cache
cmp_input <- function(source, var) {
  if (source == "obs" && startsWith(var, "sst")) {
    nc.e  <- nc_open("./Data/era5_sst_NP_1950_2026.nc"); on.exit(nc_close(nc.e))
    lon.e <- as.vector(ncvar_get(nc.e, "longitude")); lat.e <- as.vector(ncvar_get(nc.e, "latitude"))
    ei <- which(to360(lon.e) >= 160 & to360(lon.e) <= 250); ej <- which(lat.e >= 20 & lat.e <= 66)
    g  <- expand.grid(lon = to360(lon.e[ei]), lat = lat.e[ej])
    list(m = matrix(ncvar_get(nc.e, "sst", start = c(min(ei), min(ej), 1),
                              count = c(length(ei), length(ej), -1)), nrow = nrow(g)),
         dates = as.Date(as.POSIXct(ncvar_get(nc.e, "valid_time"), origin = "1970-01-01", tz = "UTC")),
         lon = g$lon, lat = g$lat)
  } else if (source == "obs") {
    o5 <- readRDS("./Data/ORAS5/oras5_mld_NP_1993_2025.rds")
    oi <- o5$lon >= 160 & o5$lon <= 250 & o5$lat >= 20 & o5$lat <= 66
    list(m = o5$mld[oi, ], dates = o5$dates, lon = o5$lon[oi], lat = o5$lat[oi])
  } else {
    v  <- if (startsWith(var, "sst")) "tos" else "MLD_003"
    nc <- nc_open(sprintf("./Data/MOM6_NEP/%s.nep.full.hcast.monthly.regrid.r20260701.199301-202512.nc", v))
    on.exit(nc_close(nc))
    g  <- expand.grid(lon = as.vector(ncvar_get(nc, "lon")), lat = as.vector(ncvar_get(nc, "lat")))
    list(m = matrix(ncvar_get(nc, v), nrow = nrow(g)),
         dates = as.Date("1993-01-01") + as.vector(ncvar_get(nc, "time")),
         lon = g$lon, lat = g$lat)
  }
}
cmp.vars <- c("sst.ar1", "mld", "mld.ar1")
cmp.reg  <- if (file.exists(cmp.cache)) readRDS(cmp.cache) else
  data.frame(source = character(0), var = character(0))
cmp.todo <- expand.grid(source = c("obs", "mom6"), var = cmp.vars, stringsAsFactors = FALSE) %>%
  anti_join(distinct(cmp.reg, source, var), by = c("source", "var"))
if (nrow(cmp.todo)) {
  t0 <- Sys.time()
  message("Regressions on the AL indices, Jan 1993 - Dec 2025:")
  for (k in seq_len(nrow(cmp.todo))) {
    inp <- cmp_input(cmp.todo$source[k], cmp.todo$var[k])
    cmp.reg <- bind_rows(cmp.reg, cmp_regress(inp$m, inp$dates, inp$lon, inp$lat,
                                              cmp.todo$var[k], cmp.todo$source[k]))
    rm(inp); gc()
  }
  saveRDS(cmp.reg, cmp.cache, compress = "xz")
  message(sprintf("Saved: %s (%.1f min)", cmp.cache, as.numeric(Sys.time() - t0, units = "mins")))
} else message("Loading cached obs vs MOM6 regressions: ", cmp.cache)

# The cache keeps MOM6's full domain; maps and statistics use the observed
# maps' domain for both sources
cmp.reg <- cmp.reg %>%
  filter(lon >= 160, lon <= 250, lat >= 20, lat <= 66) %>%
  group_by(source, var) %>%
  mutate(qval = p.adjust(pval, method = "BH")) %>% ungroup()

# --- Summary: significance, GOA/EBS means, and obs-MOM6 pattern agreement ------
cmp_grid <- function(src, v, lon.rng, lat.rng)
  cmp.reg %>% filter(source == src, var == v) %>%
    mutate(lon = round(lon / 0.5) * 0.5, lat = round(lat / 0.5) * 0.5) %>%
    group_by(lon, lat) %>%
    summarise(beta = mean(beta), qval = mean(qval), .groups = "drop") %>%
    complete(lon = seq(lon.rng[1], lon.rng[2], by = 0.5),
             lat = seq(lat.rng[1], lat.rng[2], by = 0.5))
cmp.dom <- list(obs = list(lon = c(160, 250), lat = c(20, 66)),
                mom6 = list(lon = c(160, 250), lat = c(20, 66)))
cmp.pattern <- sapply(cmp.vars, function(v) {
  j <- inner_join(cmp_grid("obs", v, cmp.dom$obs$lon, cmp.dom$obs$lat),
                  cmp_grid("mom6", v, cmp.dom$obs$lon, cmp.dom$obs$lat),
                  by = c("lon", "lat"), suffix = c(".obs", ".mom6")) %>%
    filter(!is.na(beta.obs), !is.na(beta.mom6))
  cor(j$beta.obs, j$beta.mom6)
})
cmp.summary <- cmp.reg %>% group_by(source, var) %>%
  summarise(cells = n(), raw.p.05 = sum(pval <= 0.05), fdr.q.05 = sum(qval <= 0.05),
            GOA.mean.beta = mean(beta[inpoly_vec(lon, lat, goa.poly$lon, goa.poly$lat)]),
            EBS.mean.beta = mean(beta[inpoly_vec(lon, lat, ebs.poly$lon, ebs.poly$lat)]),
            .groups = "drop") %>%
  mutate(pattern.r.obs.mom6 = unname(cmp.pattern[var]))
message("Obs vs MOM6, regressions on the AL indices (1994-2025 winters):")
print(as.data.frame(mutate(cmp.summary, across(where(is.double), ~ round(.x, 3)))))
write.csv(cmp.summary, "./Output/obs_vs_mom6_AL_regression_summary.csv", row.names = FALSE)

# --- Six-panel figure -------------------------------------------------------------
# Rows: the three regressions, each labelled at left and sharing one colour
# scale; columns: observations, MOM6.
cmp.lim <- list(
  sst.ar1 = max(abs(filter(cmp.reg, var == "sst.ar1")$beta)),
  mld     = as.numeric(quantile(abs(filter(cmp.reg, var == "mld")$beta), 0.98)),
  mld.ar1 = max(abs(filter(cmp.reg, var == "mld.ar1")$beta)))
cmp.fill <- list(sst.ar1 = expression(beta~"(AR(1) per SD)"), mld = expression(beta~"(m / hPa)"),
                 mld.ar1 = expression(beta~"(AR(1) per SD)"))
cmp.rows <- c(sst.ar1 = "SST AR(1) on\nAL SLP SD",
              mld     = "MLD anomaly on\nAL SLP anomaly",
              mld.ar1 = "MLD AR(1) on\nAL SLP SD")
cmp.cols <- c(obs = "Observations", mom6 = "MOM6")
cmp_map <- function(src, v, tag) {
  d <- cmp.dom[[src]]
  ps_regression_map(cmp_grid(src, v, d$lon, d$lat), fill.name = cmp.fill[[v]],
                    col.lim = cmp.lim[[v]], lon.rng = d$lon, lat.rng = d$lat,
                    label.size = 6 / .pt) +
    labs(tag = tag) +
    theme(plot.tag = element_text(size = 9, face = "bold"))
}
cmp_text <- function(txt, rot = 0, size = 10)
  wrap_elements(full = grid::textGrob(txt, rot = rot, gp = grid::gpar(fontsize = size)))
cmp_row <- function(v, tags)
  (cmp_text(cmp.rows[[v]], rot = 90) | cmp_map("obs", v, tags[1]) | cmp_map("mom6", v, tags[2])) +
  plot_layout(widths = c(0.12, 1, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"))
cmp.header <- (plot_spacer() | cmp_text(cmp.cols[["obs"]]) | cmp_text(cmp.cols[["mom6"]])) +
  plot_layout(widths = c(0.12, 1, 1))
cmp.asp <- with(cmp.dom$obs, {
  p <- cmp_map("obs", "sst.ar1", NULL)
  diff(p$coordinates$limits$x) / diff(p$coordinates$limits$y)
})
cmp.map.h <- (grl.width.full - 0.4) / (2 + 0.12) / cmp.asp   # map height, inches
p.cmp <- wrap_elements(full = cmp.header) /
  wrap_elements(full = cmp_row("sst.ar1", c("(a)", "(b)"))) /
  wrap_elements(full = cmp_row("mld",     c("(c)", "(d)"))) /
  wrap_elements(full = cmp_row("mld.ar1", c("(e)", "(f)"))) +
  plot_layout(heights = c(0.25, rep(cmp.map.h + 0.75, 3)))
ggsave("./Figures/Obs_vs_MOM6_AL_regressions.png", plot = p.cmp,
       width = grl.width.full, height = 0.25 + 3 * (cmp.map.h + 0.75), dpi = 400, bg = "white")
message("Saved: Figures/Obs_vs_MOM6_AL_regressions.png")

# ============================================================
# SECTION 33: OBSERVATIONS vs MOM6 — TRENDS IN SST AND MLD AR(1)
# ============================================================
# Has persistence itself trended over the windows observations and MOM6
# share, regardless of the AL? Per cell, the 15-yr rolling AR(1) of winter
# SST and of winter MLD (windows ending 2008-2025) is regressed on time (OLS,
# per decade), from Section 32's winter series: same months, anomalies,
# detrending and complete winters, on the observed maps' domain (160-250E,
# 20-66N).
# Significance is a Monte Carlo test, not GLS. The 18 windows share 14 of
# their 15 winters, a dependence AR(1) errors do not capture: simulated
# without any trend, GLS with AR(1) errors gives p <= 0.05 for about half of
# the cells. Instead each cell's trend is compared with the trends of 4999
# surrogate series: stationary AR(1) with the cell's own 1994-2025 lag-1
# autocorrelation, detrended and put through the same rolling AR(1) and fit.
# Simulated the same way, this test holds its 5% level (slightly below it
# for strongly persistent cells). Then Benjamini-Hochberg FDR per map and
# the q <= 0.05 contour.
# Requires Section 32 (and through it Sections 1, 4 and 5).

trd.vars  <- c("sst.ar1.trend", "mld.ar1.trend")
trd.cache <- "./Data/MOM6_NEP/obs_vs_mom6_AR1_trend_mc.rds"   # gitignored
trd.x     <- (cmp.ends - min(cmp.ends)) / 10                    # decades

# OLS slope of each row of R on x, over the row's windows in mask M; windows
# of constant SST (held at the freezing point under sea ice) give no AR(1)
trd_slope <- function(R, x, M) {
  R[!M] <- 0
  X  <- matrix(x, nrow(R), length(x), byrow = TRUE)
  Xc <- (X - rowSums(X * M) / rowSums(M)) * M
  b  <- rowSums(Xc * R) / rowSums(Xc^2)
  b[rowSums(M) < 10] <- NA
  b
}
# Trend in rolling AR(1) and its Monte Carlo p-value, per row of W (cells x
# winters); the surrogates use each cell's observed windows
trd_mc <- function(W, x, B = 4999, cores = max(1, parallel::detectCores() - 2)) {
  R   <- roll_ar1_rows(W); M <- is.finite(R)
  b   <- trd_slope(R, x, M)
  phi <- pmin(pmax(roll_ar1_rows(W, ncol(W))[, 1], -0.95), 0.95)
  phi[!is.finite(phi)] <- 0
  reps <- split(seq_len(B), cut(seq_len(B), cores, labels = FALSE))
  ex <- Reduce(`+`, parallel::mclapply(reps, function(r) {
    n <- numeric(nrow(W))
    for (k in r) {
      S <- matrix(rnorm(length(W)), nrow(W))
      S[, 1] <- S[, 1] / sqrt(1 - phi^2)
      for (t in 2:ncol(W)) S[, t] <- phi * S[, t - 1] + S[, t]
      n <- n + (abs(trd_slope(roll_ar1_rows(detrend_rows(S)), x, M)) >= abs(b))
    }
    n
  }, mc.cores = cores, mc.set.seed = TRUE))
  data.frame(beta = b, pval = (ex + 1) / (B + 1))
}

if (file.exists(trd.cache)) {
  message("Loading cached AR(1) trends: ", trd.cache)
  trd.reg <- readRDS(trd.cache)
} else {
  t0 <- Sys.time()
  old.rng <- RNGkind("L'Ecuyer-CMRG")[1]; set.seed(33)
  message("Trends in rolling AR(1), windows ending 2008-2025:")
  trd.reg <- NULL
  for (src in c("obs", "mom6")) for (v in trd.vars) {
    inp <- cmp_input(src, v)
    d   <- inp$lon >= 160 & inp$lon <= 250 & inp$lat >= 20 & inp$lat <= 66
    w   <- cmp_winter(inp$m[d, , drop = FALSE], inp$dates)
    trd.reg <- bind_rows(trd.reg,
                         data.frame(source = src, var = v, lon = inp$lon[d][w$ok],
                                    lat = inp$lat[d][w$ok], trd_mc(w$W, trd.x)))
    message(sprintf("  %s %s: %d cells", src, v, sum(w$ok)))
    rm(inp, w); gc()
  }
  RNGkind(old.rng)
  trd.reg <- filter(trd.reg, !is.na(beta))
  saveRDS(trd.reg, trd.cache, compress = "xz")
  message(sprintf("Saved: %s (%.1f min)", trd.cache, as.numeric(Sys.time() - t0, units = "mins")))
}
trd.reg <- trd.reg %>%
  group_by(source, var) %>%
  mutate(qval = p.adjust(pval, method = "BH")) %>% ungroup()

trd_grid <- function(src, v)
  trd.reg %>% filter(source == src, var == v) %>%
    mutate(lon = round(lon / 0.5) * 0.5, lat = round(lat / 0.5) * 0.5) %>%
    group_by(lon, lat) %>%
    summarise(beta = mean(beta), qval = mean(qval), .groups = "drop") %>%
    complete(lon = seq(160, 250, by = 0.5), lat = seq(20, 66, by = 0.5))
trd.pattern <- sapply(trd.vars, function(v) {
  j <- inner_join(trd_grid("obs", v), trd_grid("mom6", v), by = c("lon", "lat"),
                  suffix = c(".obs", ".mom6")) %>% filter(!is.na(beta.obs), !is.na(beta.mom6))
  cor(j$beta.obs, j$beta.mom6)
})
trd.summary <- trd.reg %>% group_by(source, var) %>%
  summarise(cells = n(), raw.p.05 = sum(pval <= 0.05), fdr.q.05 = sum(qval <= 0.05),
            share.positive = mean(beta > 0),
            GOA.mean.trend = mean(beta[inpoly_vec(lon, lat, goa.poly$lon, goa.poly$lat)]),
            EBS.mean.trend = mean(beta[inpoly_vec(lon, lat, ebs.poly$lon, ebs.poly$lat)]),
            .groups = "drop") %>%
  mutate(pattern.r.obs.mom6 = unname(trd.pattern[var]))
message("Trends in rolling AR(1) per decade, windows ending 2008-2025:")
print(as.data.frame(mutate(trd.summary, across(where(is.double), ~ round(.x, 3)))))
write.csv(trd.summary, "./Output/obs_vs_mom6_AR1_trend_summary.csv", row.names = FALSE)

# --- Four-panel figure: rows SST and MLD AR(1) trend, columns obs and MOM6 ---
# Colour limits shared across each row, max |trend| as for the AR(1) maps
trd.lim  <- sapply(trd.vars, function(v) max(abs(filter(trd.reg, var == v)$beta)))
trd.rows <- c(sst.ar1.trend = "Trend in\nSST AR(1)", mld.ar1.trend = "Trend in\nMLD AR(1)")
trd_map <- function(src, v, tag)
  ps_regression_map(trd_grid(src, v), fill.name = expression("AR(1) per decade"),
                    col.lim = trd.lim[[v]], label.size = 6 / .pt) +
    labs(tag = tag) + theme(plot.tag = element_text(size = 9, face = "bold"))
trd_row <- function(v, tags)
  (cmp_text(trd.rows[[v]], rot = 90) | trd_map("obs", v, tags[1]) | trd_map("mom6", v, tags[2])) +
  plot_layout(widths = c(0.12, 1, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"))
p.trd <- wrap_elements(full = cmp.header) /
  wrap_elements(full = trd_row("sst.ar1.trend", c("(a)", "(b)"))) /
  wrap_elements(full = trd_row("mld.ar1.trend", c("(c)", "(d)"))) +
  plot_layout(heights = c(0.25, rep(cmp.map.h + 0.75, 2)))
ggsave("./Figures/Obs_vs_MOM6_AR1_trends.png", plot = p.trd,
       width = grl.width.full, height = 0.25 + 2 * (cmp.map.h + 0.75), dpi = 400, bg = "white")
message("Saved: Figures/Obs_vs_MOM6_AR1_trends.png")

# ============================================================
# SECTION 34: NON-MLD MECHANISMS 1 — HEAT-FLUX FEEDBACK, AIR-SEA CONTRAST, WIND
# ============================================================
# If mixed-layer depth does not carry the link from AL SD to SST AR(1), the
# surface heat budget must. In a Hasselmann model, SST AR(1) is set by the
# damping rate alpha / (rho cp h), where alpha is the heat-flux feedback. A
# louder AL scales the forcing but leaves AR(1) unchanged unless it also
# weakens alpha, reddens the forcing or acts through a nonlinearity. In the
# MOM6 budget (Section 30 and Section 35's flux/depth split), the GOA's gain
# in persistence came mostly from weaker autumn-winter turbulent damping.
# Test 1 asks whether that damping, and the processes that set it, vary with
# AL SD and SST AR(1) in observations and in MOM6. Per 15-winter window
# (windows ending 2008-2025, MOM6's span), for the GOA and EBS polygons:
#   - alpha, the heat-flux feedback (W m-2 K-1), turbulent (latent +
#     sensible) and radiative (net shortwave + longwave), by the lagged-
#     covariance method (Frankignoul et al. 1998, J. Climate):
#       alpha = -cov(Q(t), T(t-1)) / cov(T(t), T(t-1)),
#     monthly anomalies, Q positive downward, flux months Nov-Mar with SST
#     tau months earlier. With SST leading, the atmosphere's own noise drops
#     out and what remains is the flux response to SST; positive = damping.
#     That holds only if the atmospheric forcing has no memory beyond tau.
#     Windows with a high AL SD have large winter-long AL anomalies, which
#     persist across the months of a winter: the lag-1 autocorrelation of
#     monthly AL anomalies pooled over a window's winters tracks AL SD
#     (observed r = 0.87, 1965-2026; CESM1 controls 0.66-0.70, Section 36).
#     So at tau = 1 the estimate is biased low exactly where AL SD is high.
#     In the CESM1 controls the lag-1 alpha falls with AL SD but the lag-2
#     and lag-3 alpha do not. So alpha is given for tau = 1, 2 and 3 months,
#     and tau >= 2 is the test.
#   - AL within-winter lag-1 r: the month-scale persistence of the AL, with
#     the year-to-year variation excluded (Section 37's winter measure):
#     per winter, the lag-1 autocorrelation of the Nov-Mar monthly AL
#     anomalies (standardised by calendar month) after removing that
#     winter's mean, averaged over the window's 15 winters. The pooled
#     measure above is not used: its link to AL SD comes from the winter
#     means, i.e. from AL SD itself.
#   - air-sea contrast: slope of the (SST - 2 m air temperature) anomaly,
#     and of the sea-air specific humidity difference, on the SST anomaly
#     (Nov-Mar months). 1 = the air ignores the ocean; 0 = the air follows it
#     fully, and the turbulent flux stops damping (reduced thermal damping;
#     Barsugli & Battisti 1998, JAS).
#   - wind: Nov-Mar mean 10 m wind speed, which alpha scales with in the
#     bulk formulae, and its within-month SD from 6-hourly winds. Wind-speed
#     fluctuations act as multiplicative noise, which lowers the effective
#     damping (Sardeshmukh & Sura 2009, J. Climate).
# Observations: ERA5 fields (NCAR GDEX's copy, downloads.R Section 14) and
# ERA5 SST. MOM6: the hindcast's SST and fluxes (downloads.R Section 8); its
# air temperature, humidity and wind are ERA5's, which force it, so the contrast
# and wind series are ERA5's only.
# Monthly anomalies: the period's monthly climatology removed, then a linear
# detrend (as in Section 32). Each window series is correlated with AL SD
# (Fig. 4's complete-winter series) and with the same source's SST AR(1).
# p-values for AL SD come from 9999 permutations of the 32 winter AL values
# (the AL is close to white noise, lag-1 r = 0.07): each permutation's
# rolling SD is correlated with the observed series, which keeps that
# series' own smoothness, so overlapping windows are accounted for (unlike
# GLS, Section 33). Correlations with SST AR(1) are descriptive.
# Requires Sections 1, 5, 21, 25 and 29.

nm.period <- c(1993L, 2025L)                     # MOM6's span
nm.ends   <- (nm.period[1] + 15L):nm.period[2]   # windows of 15 winters: 2008-2025
nm.winmo  <- c(11, 12, 1, 2, 3)
qsat_gkg  <- function(t.c, p = 1013.25) {        # saturation specific humidity, g/kg
  e <- 6.112 * exp(17.67 * t.c / (t.c + 243.5))
  1000 * 0.622 * e / (p - 0.378 * e)
}

# --- ERA5 polygon means, 1979-2025 ---------------------------------------------
# From NCAR GDEX's copy of ERA5 on the 0.5-deg GOA/EBS box (downloads.R
# Section 14; Section 11 would give the same fields from the CDS back to
# 1950). Ocean cells (sea-ice cover is defined over the ocean only),
# area-weighted. SST per cell from the ERA5 SST file (Section 21's source),
# for the humidity difference.
era5f.cache <- "./Output/ERA5_GOA_EBS_surface_monthly.csv"
era5f.gdex  <- "./Data/ERA5_NP_fields/era5_gdex_GOA_EBS_monthly_1979_2025.rds"
if (file.exists(era5f.cache)) {
  message("Loading cached ERA5 GOA/EBS surface fields: ", era5f.cache)
  era5f.monthly <- read.csv(era5f.cache)
} else {
  gx <- readRDS(era5f.gdex)
  ym <- data.frame(year = as.integer(substr(gx$ym, 1, 4)), month = as.integer(substr(gx$ym, 5, 6)))
  ocean <- !is.na(gx$x$ci[, 1])
  k.f <- list(GOA = ocean & inpoly_vec(gx$lon, gx$lat, goa.poly$lon, goa.poly$lat),
              EBS = ocean & inpoly_vec(gx$lon, gx$lat, ebs.poly$lon, ebs.poly$lat))
  w.f <- cos(gx$lat * pi / 180)
  # SST on the same cells and months (the 0.5-deg points lie on ERA5's
  # 0.25-deg grid)
  nc.s  <- nc_open("./Data/era5_sst_NP_1950_2026.nc")
  lon.s <- to360(as.vector(ncvar_get(nc.s, "longitude"))); lat.s <- as.vector(ncvar_get(nc.s, "latitude"))
  t.s   <- format(as.Date(as.POSIXct(ncvar_get(nc.s, "valid_time"), origin = "1970-01-01", tz = "UTC")), "%Y%m")
  g.s   <- expand.grid(lon = lon.s, lat = lat.s)
  sst.s <- matrix(ncvar_get(nc.s, "sst"), ncol = length(t.s)); nc_close(nc.s)
  row.s <- match(paste(gx$lon, gx$lat), paste(g.s$lon, g.s$lat)); col.s <- match(gx$ym, t.s)
  stopifnot(!anyNA(row.s[ocean]), !anyNA(col.s))
  sst.c <- sst.s[row.s, col.s] - 273.15; rm(sst.s); gc()
  # Cells where ERA5 SST is missing in some month drop out of every field, so
  # all series share their cells
  okc <- rowSums(is.na(sst.c)) == 0 & rowSums(is.na(gx$x$ci)) == 0
  k.f <- lapply(k.f, function(k) k & okc)
  stopifnot(sum(k.f$GOA) > 50, sum(k.f$EBS) > 50)
  dq <- 0.98 * qsat_gkg(sst.c) - qsat_gkg(gx$x$d2m - 273.15)
  era5f.monthly <- bind_rows(lapply(names(k.f), function(reg) {
    kk <- k.f[[reg]]; ww <- w.f[kk]
    rm1 <- function(m) colSums(m[kk, , drop = FALSE] * ww) / sum(ww)
    data.frame(region = reg, ym,
               sst = rm1(sst.c), lh = rm1(gx$x$lh), sh = rm1(gx$x$sh),     # W m-2, positive down
               sw = rm1(gx$x$sw), lw = rm1(gx$x$lw), t2m = rm1(gx$x$t2m) - 273.15, dq = rm1(dq),
               wind = rm1(gx$x$si10), ice = rm1(gx$x$ci), n.cells = sum(kk))
  }))
  write.csv(era5f.monthly, era5f.cache, row.names = FALSE)
  message("Saved: ", era5f.cache)
  rm(gx, sst.c, dq); gc()
}
# The polygon SST should be Fig. 2's (Section 21), up to the ocean mask
era5f.check <- era5f.monthly %>%
  inner_join(pivot_longer(fig2.monthly, c(GOA, EBS), names_to = "region", values_to = "fig2"),
             by = c("region", "year", "month")) %>%
  group_by(region) %>% summarise(r = cor(sst, fig2), max.diff = max(abs(sst - fig2)), .groups = "drop")
message("ERA5 polygon SST vs Fig. 2's:"); print(as.data.frame(era5f.check))

# --- MOM6 polygon means of the hindcast's surface fluxes and sea ice ----------
mom6f.cache <- "./Output/MOM6_NEP_hindcast_GOA_EBS_fluxes_monthly.csv"
mom6f.vars  <- c("tos", "hflso", "hfsso", "rsntds", "rlntds", "hfds", "siconc")
if (file.exists(mom6f.cache)) {
  message("Loading cached MOM6 GOA/EBS surface fluxes: ", mom6f.cache)
  mom6f.monthly <- read.csv(mom6f.cache)
} else {
  mf <- function(v) sprintf("./Data/MOM6_NEP/%s.nep.full.hcast.monthly.regrid.r20260701.199301-202512.nc", v)
  nc <- nc_open(mf("tos"))
  g.m  <- expand.grid(lon = as.vector(ncvar_get(nc, "lon")), lat = as.vector(ncvar_get(nc, "lat")))
  dt.m <- as.Date("1993-01-01") + as.vector(ncvar_get(nc, "time")); nc_close(nc)
  k.m  <- list(GOA = inpoly_vec(g.m$lon, g.m$lat, goa.poly$lon, goa.poly$lat),
               EBS = inpoly_vec(g.m$lon, g.m$lat, ebs.poly$lon, ebs.poly$lat))
  k.any <- k.m$GOA | k.m$EBS
  x <- lapply(setNames(mom6f.vars, mom6f.vars), function(v) {
    nc <- nc_open(mf(v)); on.exit(nc_close(nc))
    matrix(ncvar_get(nc, v), ncol = length(dt.m))[k.any, ]
  })
  # Cells with every month of every variable (siconc is 0 in open water)
  okc <- Reduce(`&`, lapply(x, function(m) rowSums(is.na(m)) == 0))
  w.m <- cos(g.m$lat[k.any] * pi / 180)
  mom6f.monthly <- bind_rows(lapply(names(k.m), function(reg) {
    kk <- k.m[[reg]][k.any] & okc; ww <- w.m[kk]
    out <- data.frame(region = reg, year = as.integer(format(dt.m, "%Y")),
                      month = as.integer(format(dt.m, "%m")))
    for (v in mom6f.vars) out[[v]] <- colSums(x[[v]][kk, , drop = FALSE] * ww) / sum(ww)
    out$n.cells <- sum(kk)
    out
  })) %>%
    transmute(region, year, month, sst = tos, lh = hflso, sh = hfsso, sw = rsntds, lw = rlntds,
              other = hfds - hflso - hfsso - rsntds - rlntds, ice = siconc, n.cells)   # siconc is 0-1
  write.csv(mom6f.monthly, mom6f.cache, row.names = FALSE)
  message("Saved: ", mom6f.cache)
  rm(x); gc()
}

# --- Window metrics --------------------------------------------------------------
# Monthly anomalies over the period: monthly climatology out, then a linear
# detrend; d holds one region's consecutive months
nm_anom <- function(d, cols, period = nm.period) {
  d <- d %>% filter(year >= period[1], year <= period[2]) %>% arrange(year, month)
  stopifnot(all(diff(d$year * 12 + d$month) == 1))      # consecutive months
  for (cl in cols) {                                    # NA months stay NA
    x <- d[[cl]] - ave(d[[cl]], d$month, FUN = function(z) mean(z, na.rm = TRUE))
    d[[cl]] <- as.numeric(residuals(lm(x ~ seq_along(x), na.action = na.exclude)))
  }
  d$win <- ifelse(d$month %in% c(11, 12), d$year + 1L, d$year)
  d
}
# Rows of the window's Nov-Mar months (complete winters only)
nm_rows <- function(a, e, lag = 0) {
  k <- which(a$month %in% nm.winmo & a$win >= e - 14 & a$win <= e)
  k[k > lag]
}
nm_alpha <- function(a, q, e, lag = 1) {
  k <- nm_rows(a, e, lag)
  -cov(a[[q]][k], a$sst[k - lag]) / cov(a$sst[k], a$sst[k - lag])
}
# AL within-winter lag-1 r, per winter (Section 37's winter measure), from
# Section 5's monthly AL anomaly standardised by calendar month
nm.al.winter <- al.monthly %>%
  arrange(year, month) %>%
  mutate(z = SLP / ave(SLP, month, FUN = sd)) %>%
  filter(month %in% nm.winmo) %>%
  mutate(win = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
  group_by(win) %>%
  filter(n() == 5) %>%
  summarise(r1 = { x <- z - mean(z); sum(x[-5] * x[-1]) / sum(x^2) }, .groups = "drop")
nm_al_acf <- function(e) {                 # window mean of the winters' values
  r <- nm.al.winter$r1[nm.al.winter$win >= e - 14 & nm.al.winter$win <= e]
  stopifnot(length(r) == 15)
  mean(r)
}
nm_slope <- function(a, y, e) { k <- nm_rows(a, e); cov(a[[y]][k], a$sst[k]) / var(a$sst[k]) }
nm_ar1 <- function(d, ends = nm.ends, W = 15) {     # winter SST AR(1), as Section 29; W-winter windows
  w <- d %>% mutate(win = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
    filter(month %in% nm.winmo) %>% group_by(win) %>% filter(n() == 5) %>%
    summarise(sst = mean(sst), .groups = "drop") %>%
    filter(win >= min(ends) - (W - 1), win <= max(ends))
  stopifnot(identical(w$win, as.integer((min(ends) - (W - 1)):max(ends))))
  roll_ar1_right(detrend_lin(w$sst), width = W)[w$win %in% ends]
}

# 6-hourly wind: region means of the within-month SD (downloads.R Section 14,
# as Section 12), on the same 0.5-deg cells as the monthly fields
wind6 <- readRDS("./Data/ERA5_NP_fields/era5_gdex_wind6h_GOA_EBS_1993_2025.rds")
wind6.ocean <- with(readRDS(era5f.gdex), !is.na(x$ci[match(paste(wind6$lon, wind6$lat), paste(lon, lat)), 1]))
wind6.ym <- data.frame(year = as.integer(substr(wind6$ym, 1, 4)), month = as.integer(substr(wind6$ym, 5, 6)))
wind6.reg <- bind_rows(lapply(c("GOA", "EBS"), function(reg) {
  poly <- if (reg == "GOA") goa.poly else ebs.poly
  k  <- wind6.ocean & inpoly_vec(wind6$lon, wind6$lat, poly$lon, poly$lat) & rowSums(is.na(wind6$sd)) == 0
  ww <- cos(wind6$lat[k] * pi / 180)
  data.frame(region = reg, wind6.ym,
             wind.sd = colSums(wind6$sd[k, , drop = FALSE] * ww) / sum(ww), n.cells = sum(k))
}))

nm.win <- bind_rows(lapply(c("GOA", "EBS"), function(reg) {
  e5 <- filter(era5f.monthly, region == reg) %>%
    mutate(turb = lh + sh, rad = sw + lw, dT = sst - t2m)
  m6 <- filter(mom6f.monthly, region == reg) %>% mutate(turb = lh + sh, rad = sw + lw)
  a5 <- nm_anom(e5, c("sst", "turb", "rad", "dT", "dq"))
  a6 <- nm_anom(m6, c("sst", "turb", "rad"))
  ws <- filter(wind6.reg, region == reg) %>%
    mutate(win = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
    filter(month %in% nm.winmo) %>% group_by(win) %>% filter(n() == 5) %>%
    summarise(wind.sd = mean(wind.sd), .groups = "drop")
  wm <- e5 %>% mutate(win = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
    filter(month %in% nm.winmo) %>% group_by(win) %>% filter(n() == 5) %>%
    summarise(wind = mean(wind), .groups = "drop")
  bind_rows(
    data.frame(source = "ERA5", region = reg, end = nm.ends,
               ar1 = nm_ar1(filter(e5, year <= nm.period[2])),
               AL.acf     = sapply(nm.ends, nm_al_acf),
               alpha.turb = sapply(nm.ends, nm_alpha, a = a5, q = "turb"),
               alpha.turb.lag2 = sapply(nm.ends, nm_alpha, a = a5, q = "turb", lag = 2),
               alpha.turb.lag3 = sapply(nm.ends, nm_alpha, a = a5, q = "turb", lag = 3),
               alpha.rad  = sapply(nm.ends, nm_alpha, a = a5, q = "rad"),
               alpha.rad.lag2 = sapply(nm.ends, nm_alpha, a = a5, q = "rad", lag = 2),
               gamma.T    = sapply(nm.ends, nm_slope, a = a5, y = "dT"),
               gamma.q    = sapply(nm.ends, nm_slope, a = a5, y = "dq"),
               wind.mean  = sapply(nm.ends, function(e) mean(wm$wind[wm$win >= e - 14 & wm$win <= e])),
               wind.sd    = sapply(nm.ends, function(e) mean(ws$wind.sd[ws$win >= e - 14 & ws$win <= e]))),
    data.frame(source = "MOM6", region = reg, end = nm.ends,
               ar1 = nm_ar1(m6),
               alpha.turb = sapply(nm.ends, nm_alpha, a = a6, q = "turb"),
               alpha.turb.lag2 = sapply(nm.ends, nm_alpha, a = a6, q = "turb", lag = 2),
               alpha.turb.lag3 = sapply(nm.ends, nm_alpha, a = a6, q = "turb", lag = 3),
               alpha.rad  = sapply(nm.ends, nm_alpha, a = a6, q = "rad"),
               alpha.rad.lag2 = sapply(nm.ends, nm_alpha, a = a6, q = "rad", lag = 2)))
})) %>%
  left_join(transmute(fig4.al, end = year, AL.sd), by = "end")
# SST AR(1) here should be Section 29's
nm.ar1.check <- nm.win %>%
  inner_join(transmute(mom6.ar1, region, end = year, s29.obs = obs.sst, s29.mom6 = mom6.sst),
             by = c("region", "end")) %>%
  summarise(max.diff.ERA5 = max(abs(ar1 - s29.obs)[source == "ERA5"]),
            max.diff.MOM6 = max(abs(ar1 - s29.mom6)[source == "MOM6"]))
message("Window SST AR(1) vs Section 29's (ERA5 uses its own polygon mean):"); print(nm.ar1.check)

# --- Correlations: with AL SD (permutation p) and with SST AR(1) -------------------
# Permutations of the winter AL series behind the windows
nm_perm_sd <- function(ends, B = 9999, seed = 34, W = 15) {   # W-winter rolling SD
  al.w <- fig4.al$SLP[match((min(ends) - (W - 1)):max(ends), fig4.al$year)]
  stopifnot(!anyNA(al.w))
  set.seed(seed)
  sd.obs <- roll_sd(al.w, width = W)[-(1:(W - 1))]
  list(obs = sd.obs, perm = replicate(B, roll_sd(sample(al.w), width = W)[-(1:(W - 1))]))
}
nm.perm <- nm_perm_sd(nm.ends)
stopifnot(isTRUE(all.equal(cor(nm.perm$obs, fig4.al$AL.sd[match(nm.ends, fig4.al$year)]), 1)))
nm_cor <- function(d, perm) {
  long <- d %>% pivot_longer(-c(source, region, end, AL.sd, ar1), names_to = "metric") %>%
    filter(!is.na(value))
  bind_rows(lapply(split(long, list(long$source, long$region, long$metric), drop = TRUE), function(x) {
    x <- arrange(x, end)
    stopifnot(identical(x$end, d$end[d$source == x$source[1] & d$region == x$region[1]]))
    r  <- cor(x$value, perm$obs)
    rp <- cor(x$value, perm$perm)
    data.frame(source = x$source[1], region = x$region[1], metric = x$metric[1],
               r.AL.sd = r, p.AL.sd = (1 + sum(abs(rp) >= abs(r))) / (1 + length(rp)),
               r.SST.ar1 = cor(x$value, x$ar1),
               first = x$value[1], last = x$value[nrow(x)], n.windows = nrow(x))
  }))
}
nm.cor <- nm_cor(nm.win, nm.perm)
# SST AR(1) itself vs AL SD, for reference
nm.cor <- bind_rows(nm.cor, nm.win %>% group_by(source, region) %>% arrange(end, .by_group = TRUE) %>%
  summarise(metric = "SST AR(1)", r.AL.sd = cor(ar1, nm.perm$obs),
            p.AL.sd = (1 + sum(abs(cor(ar1, nm.perm$perm)) >= abs(r.AL.sd))) / (1 + ncol(nm.perm$perm)),
            r.SST.ar1 = 1, first = first(ar1), last = last(ar1), n.windows = n(), .groups = "drop"))
message("Test 1, windows ending 2008-2025: correlations with AL SD and SST AR(1)")
print(as.data.frame(mutate(arrange(nm.cor, metric, region, source), across(where(is.double), ~ round(.x, 3)))))
write.csv(nm.win, "./Output/nonMLD_test1_window_metrics_1993_2025.csv", row.names = FALSE)
write.csv(nm.cor, "./Output/nonMLD_test1_correlations_1993_2025.csv", row.names = FALSE)

# --- Figure: the window series, GOA and EBS -----------------------------------------
# Observations black, MOM6 in the region colour (as Section 29); AL SD on top.
nm.labels <- c(AL.sd = "AL SLP SD\n(z-scored)", AL.acf = "AL within-\nwinter lag-1 r",
               ar1 = "SST AR(1)",
               alpha.turb = "Turbulent α, lag 1\n(W m⁻² K⁻¹)",
               alpha.turb.lag2 = "Turbulent α, lag 2\n(W m⁻² K⁻¹)",
               alpha.rad.lag2  = "Radiative α, lag 2\n(W m⁻² K⁻¹)",
               gamma.T    = "Sea-air ΔT\nper K of SST",
               gamma.q    = "Sea-air Δq\n(g kg⁻¹)\nper K of SST",
               wind.mean  = "Wind speed\n(m s⁻¹)",
               wind.sd    = "Within-month\nwind SD\n(m s⁻¹)")
nm.regions <- c(GOA = "Gulf of Alaska", EBS = "Eastern Bering Sea")
nm_plot_data <- function(win, labels) {
  long <- win %>% pivot_longer(-c(source, region, end), names_to = "metric") %>%
    filter(!is.na(value), metric %in% names(labels), metric != "AL.sd") %>%
    mutate(key = ifelse(source == "MOM6", paste0("MOM6.", region), source))
  al <- win %>% filter(source == "ERA5") %>% distinct(region, end, AL.sd) %>%
    transmute(source = "AL", region, end, metric = "AL.sd", value = AL.sd, key = "AL")
  bind_rows(al, long) %>%
    mutate(metric = factor(labels[metric], levels = labels),
           region = factor(nm.regions[region], levels = nm.regions))
}
nm_plot <- function(d, x.breaks) {
  ggplot(d, aes(x = end, y = value, colour = key)) +
    geom_line(aes(linetype = key == "AL"), linewidth = 0.45) +
    geom_point(size = 0.6) +
    facet_grid(metric ~ region, scales = "free_y", switch = "y") +
    scale_colour_manual(values = c(AL = "grey40", ERA5 = "black", MOM6.GOA = area.colors[["GOA"]],
                                   MOM6.EBS = area.colors[["EBS"]]),
                        breaks = c("ERA5", "MOM6.GOA", "MOM6.EBS"),
                        labels = c("Observations (ERA5)", "MOM6 hindcast, GOA", "MOM6 hindcast, EBS"),
                        name = NULL) +
    scale_linetype_manual(values = c(`TRUE` = "dashed", `FALSE` = "solid"), guide = "none") +
    scale_x_continuous(breaks = x.breaks) +
    labs(x = "Last winter of the 15-winter window", y = NULL) +
    theme_grl() +
    theme(strip.placement = "outside", strip.background.y = element_blank(),
          strip.text.y.left = element_text(angle = 90, size = 7), legend.position = "bottom",
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))
}
p.nm <- nm_plot(nm_plot_data(nm.win, nm.labels), seq(2008, 2024, 4))
ggsave("./Figures/NonMLD_test1_flux_feedback_1993_2025.png", plot = p.nm,
       width = grl.width.full * 0.75, height = 9.4, dpi = 400, bg = "white")
message("Saved: Figures/NonMLD_test1_flux_feedback_1993_2025.png")

# ============================================================
# SECTION 35: NON-MLD MECHANISMS 2 — RADIATION, SEA ICE AND THE MOM6 BUDGET
# ============================================================
# Test 2. In the MOM6 budget (Section 30) the EBS's whole gain in
# persistence came in Mar-Aug, in the non-turbulent part of the surface
# heating. Three parts, for the GOA and EBS, windows of 15 winters ending
# 2008-2025 with 14 consecutive pairs of winters each (as Section 30):
#  (a) MOM6 budget. Section 30's surface heating F = Q dt / (rho cp h) is
#      split exactly into flux parts Q_k' dt / (rho cp h), one per component
#      k -- turbulent (latent + sensible), net shortwave, net longwave and
#      other (hfds minus those: ice-ocean heat exchange, frazil, and the heat
#      of precipitation and runoff) -- and a depth part
#      Qc dt / (rho cp) (1/h - 1/hc): the depth anomaly acting on the normal
#      seasonal flux, which is how a mixed-layer-depth mechanism would show.
#      Q' is the anomaly from the monthly climatology Qc, hc the climatology
#      of h; the remaining Qc dt / (rho cp hc) is the same every year (up to
#      leap days) and drops out of the regressions. Then Section 30's
#      winter-to-winter regressions, with E = dT - F the residual.
#  (b) Flux response to last winter's SST anomaly, W m-2 K-1, in
#      observations (ERA5) and MOM6 alike: the mean Mar-Aug and Sep-Feb flux
#      anomaly after winter w, regressed on winter w's SST anomaly. Positive
#      = the flux rebuilds the anomaly (persistence), negative = it damps it.
#      This is Section 30's b_F in flux units, without dividing by h.
#  (c) Sea ice: the Mar-May ice fraction anomaly regressed on the winter's
#      SST anomaly, and the Mar-Aug shortwave anomaly on that ice anomaly.
#      Ice clamps SST at freezing, blocks spring shortwave and takes up melt
#      heat, so fewer icy winters can remove a reset of SST memory.
# Anomalies as in Section 34 (period climatology, linear detrend). Window
# series are correlated with AL SD (permutation p, Section 34) and SST AR(1).
# Requires Sections 1, 29, 30 and 34.

# --- (a) MOM6 budget, flux parts and depth part ----------------------------------
mlp.cache <- "./Output/MOM6_NEP_hindcast_GOA_EBS_ml_budget_parts_monthly.csv"
mlp.parts <- c("turb.flux", "sw.flux", "lw.flux", "other.flux", "depth")
if (file.exists(mlp.cache)) {
  message("Loading cached MOM6 budget parts: ", mlp.cache)
  mlp.monthly <- read.csv(mlp.cache)
} else {
  mf <- function(v) sprintf("./Data/MOM6_NEP/%s.nep.full.hcast.monthly.regrid.r20260701.199301-202512.nc", v)
  nc <- nc_open(mf("tos"))
  lon.b <- as.vector(ncvar_get(nc, "lon")); lat.b <- as.vector(ncvar_get(nc, "lat"))
  dt.b  <- as.Date("1993-01-01") + as.vector(ncvar_get(nc, "time")); nc_close(nc)
  bi <- which(lon.b >= 182 & lon.b <= 235); bj <- which(lat.b >= 49 & lat.b <= 66)   # as Section 30
  g.b <- expand.grid(lon = lon.b[bi], lat = lat.b[bj])
  read_box <- function(v) {
    nc <- nc_open(mf(v)); on.exit(nc_close(nc))
    matrix(ncvar_get(nc, v, start = c(min(bi), min(bj), 1), count = c(length(bi), length(bj), -1)),
           ncol = length(dt.b))
  }
  T.b <- read_box("tos"); h.b <- read_box("MLD_003"); Q.b <- read_box("hfds")
  Qk <- list(turb = read_box("hflso") + read_box("hfsso"), sw = read_box("rsntds"), lw = read_box("rlntds"))
  Qk$other <- Q.b - Qk$turb - Qk$sw - Qk$lw
  n.b   <- length(dt.b)
  days  <- as.numeric(diff(seq(as.Date(format(dt.b[1], "%Y-%m-01")), by = "month", length.out = n.b + 1)))
  dtsec <- (days[-n.b] + days[-1]) / 2 * 86400
  pair  <- function(m) (m[, -n.b, drop = FALSE] + m[, -1, drop = FALSE]) / 2
  mo    <- as.integer(format(dt.b[-1], "%m"))                 # month each increment ends
  clim  <- function(m) { for (k in 1:12) { j <- mo == k; m[, j] <- rowMeans(m[, j, drop = FALSE]) }; m }
  hm <- pair(h.b); hc <- clim(hm); Qm <- pair(Q.b)
  heat <- function(q, h) sweep(q, 2, dtsec, "*") / (ml.rho * ml.cp * h)
  parts <- c(list(F = heat(Qm, hm)),
             setNames(lapply(Qk, function(q) { q <- pair(q); heat(q - clim(q), hm) }), paste0(names(Qk), ".flux")),
             list(depth = heat(clim(Qm), hm) - heat(clim(Qm), hc)))
  dT.b <- T.b[, -1] - T.b[, -n.b]
  ok.b <- rowSums(is.na(T.b) | is.na(h.b) | is.na(Q.b) | Reduce(`|`, lapply(Qk, is.na))) == 0
  w.b  <- cos(g.b$lat * pi / 180)
  mlp.monthly <- bind_rows(lapply(c("GOA", "EBS"), function(reg) {
    poly <- if (reg == "GOA") goa.poly else ebs.poly
    k <- ok.b & inpoly_vec(g.b$lon, g.b$lat, poly$lon, poly$lat)
    wm <- function(m) colSums(m[k, , drop = FALSE] * w.b[k]) / sum(w.b[k])
    out <- data.frame(region = reg, year = as.integer(format(dt.b, "%Y")),
                      month = as.integer(format(dt.b, "%m")), T = wm(T.b), dT = c(NA, wm(dT.b)))
    for (p in names(parts)) out[[p]] <- c(NA, wm(parts[[p]]))
    out$n.cells <- sum(k)
    out
  }))
  write.csv(mlp.monthly, mlp.cache, row.names = FALSE)
  message("Saved: ", mlp.cache)
  rm(T.b, h.b, Q.b, Qk, parts, hm, hc, Qm, dT.b); gc()
}
# F should be Section 30's, and the parts should add up to it (up to the
# constant, which is the same every year apart from leap days)
mlp.check <- mlp.monthly %>%
  inner_join(select(ml.monthly, region, year, month, F30 = F), by = c("region", "year", "month")) %>%
  summarise(max.diff.F = max(abs(F - F30), na.rm = TRUE))
message("MOM6 budget parts: max |F - Section 30's F| = ", signif(mlp.check$max.diff.F, 3))

# Section 30's winter-to-winter decomposition, for any set of columns
mlp_decompose <- function(d, cols) {
  d <- arrange(d, year, month)
  idx <- function(y, m) which(d$year == y & d$month == m)
  win.months <- list(c(-1, 11), c(-1, 12), c(0, 1), c(0, 2), c(0, 3))
  years <- (min(d$year) + 1):max(d$year)
  years <- years[sapply(years, function(y) all(sapply(win.months, function(wm) length(idx(y + wm[1], wm[2])) == 1)))]
  out <- data.frame(year = years,
                    T = sapply(years, function(y) mean(sapply(win.months, function(wm) d$T[idx(y + wm[1], wm[2])]))))
  for (sn in names(ml.seasons)) for (cl in cols)
    out[[paste(cl, sn, sep = ".")]] <- c(NA, sapply(years[-1], function(y) mean(sapply(win.months, function(wm) {
      i <- idx(y + wm[1], wm[2]); j <- (i - 11):i
      sum(d[[cl]][j] * (d$month[j] %in% ml.seasons[[sn]]))
    }))))
  out
}
mlp_coefs <- function(w) {
  w <- w %>% mutate(Tprev = lag(Td)) %>% filter(!is.na(Tprev))
  b <- function(x) cov(x, w$Tprev) / var(w$Tprev)
  cols <- grep("\\.(SepFeb|MarAug)$", names(w), value = TRUE)
  as.data.frame(c(list(phi = b(w$Td)), setNames(lapply(cols, function(cl) b(w[[cl]])), cols)))
}
mlp.cols <- c("dT", "F", "E", mlp.parts)
mlp.winter <- bind_rows(lapply(split(mlp.monthly, mlp.monthly$region), function(d)
  cbind(region = d$region[1], mlp_decompose(mutate(d, E = dT - F), mlp.cols)))) %>%
  group_by(region) %>% mutate(Td = detrend_lin(T)) %>% ungroup()
mlp.roll <- bind_rows(lapply(split(mlp.winter, mlp.winter$region), function(w)
  bind_rows(lapply(nm.ends, function(e)
    cbind(region = w$region[1], end = e, mlp_coefs(filter(w, year >= e - 14, year <= e)))))))
# Exactness: phi = 1 + seasons; season = F + E; F = flux parts + depth (the
# constant contributes ~0)
for (sn in names(ml.seasons)) {
  stopifnot(isTRUE(all.equal(mlp.roll[[paste0("dT.", sn)]], mlp.roll[[paste0("F.", sn)]] + mlp.roll[[paste0("E.", sn)]])))
  stopifnot(max(abs(mlp.roll[[paste0("F.", sn)]] - rowSums(mlp.roll[, paste0(mlp.parts, ".", sn)]))) < 0.01)
}
stopifnot(isTRUE(all.equal(mlp.roll$phi, 1 + mlp.roll$dT.SepFeb + mlp.roll$dT.MarAug)))
mlp.table <- mlp.roll %>% filter(end %in% range(nm.ends)) %>%
  pivot_longer(-c(region, end), names_to = "term") %>%
  pivot_wider(names_from = end, names_prefix = "window.", values_from = value) %>%
  mutate(change = .data[[paste0("window.", max(nm.ends))]] - .data[[paste0("window.", min(nm.ends))]])
message("MOM6 budget, flux parts and depth part (b, per K of last winter's anomaly):")
print(as.data.frame(mutate(mlp.table, across(where(is.double), ~ round(.x, 2)))))
write.csv(mlp.roll, "./Output/MOM6_NEP_ml_budget_parts_persistence.csv", row.names = FALSE)

# --- (b, c) Flux and sea-ice response to last winter's SST anomaly, ERA5 and MOM6 ----
fr.comps <- c("turb", "sw", "lw")
# Winter SST anomaly T (Nov-Mar mean of the monthly anomalies) for winters
# w, the mean flux anomaly over Mar-Aug of year w and over Sep w - Feb w+1,
# and the Mar-May ice anomaly of year w
fr_seasonal <- function(d, comps = fr.comps, period = nm.period) {
  a <- nm_anom(d, c("sst", comps, "ice"), period)
  yrs <- (period[1] + 1L):period[2]
  mm <- function(cl, w, m.w, m.w1 = integer(0))         # months missing from the source are skipped
    mean(c(a[[cl]][a$year == w & a$month %in% m.w], a[[cl]][a$year == w + 1 & a$month %in% m.w1]), na.rm = TRUE)
  out <- data.frame(win = yrs, T = sapply(yrs, function(w) mean(a$sst[a$win == w & a$month %in% nm.winmo])))
  for (cl in comps) {
    out[[paste0(cl, ".MarAug")]] <- sapply(yrs, function(w) mm(cl, w, 3:8))
    out[[paste0(cl, ".SepFeb")]] <- sapply(yrs, function(w) if (w == period[2]) NA else mm(cl, w, 9:12, 1:2))
  }
  out$ice.MarMay <- sapply(yrs, function(w) mm("ice", w, 3:5))
  out
}
# Per window ending e: the 14 winters w = e-14 .. e-1 whose following
# seasons fall before winter e, as Section 30's pairs (W - 1 winters for a
# W-winter window)
fr_window <- function(s, d.raw, e, W = 15) {
  w <- filter(s, win >= e - (W - 1), win <= e - 1)
  b <- function(y, x = w$T) cov(y, x) / var(x)
  out <- list(end = e)
  for (cl in grep("\\.(MarAug|SepFeb)$", names(w), value = TRUE)) out[[paste0("b.", cl)]] <- b(w[[cl]])
  out$b.ice.MarMay <- b(w$ice.MarMay)
  # shortwave on ice, only where there is ice to vary
  out$b.sw.on.ice <- if (sd(w$ice.MarMay) > 0.01) b(w$sw.MarAug, w$ice.MarMay) else NA
  ice.w <- d.raw %>% mutate(win = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
    filter(month %in% nm.winmo, win >= e - (W - 1), win <= e)
  out$ice.NDJFM <- mean(ice.w$ice)
  as.data.frame(out)
}
fr.win <- bind_rows(lapply(c("GOA", "EBS"), function(reg) {
  e5 <- filter(era5f.monthly, region == reg) %>% mutate(turb = lh + sh)
  m6 <- filter(mom6f.monthly, region == reg) %>% mutate(turb = lh + sh)
  s5 <- fr_seasonal(e5); s6 <- fr_seasonal(m6, c(fr.comps, "other"))
  bind_rows(
    cbind(source = "ERA5", region = reg,
          bind_rows(lapply(nm.ends, fr_window, s = s5, d.raw = filter(e5, year >= nm.period[1], year <= nm.period[2])))),
    cbind(source = "MOM6", region = reg,
          bind_rows(lapply(nm.ends, fr_window, s = s6, d.raw = m6))))
})) %>%
  left_join(select(nm.win, source, region, end, ar1, AL.sd), by = c("source", "region", "end"))
fr.cor <- nm_cor(fr.win, nm.perm)
message("Test 2, windows ending 2008-2025: flux and ice response to last winter's SST anomaly")
print(as.data.frame(mutate(arrange(fr.cor, region, metric, source), across(where(is.double), ~ round(.x, 3)))))
write.csv(fr.win, "./Output/nonMLD_test2_window_metrics_1993_2025.csv", row.names = FALSE)
write.csv(fr.cor, "./Output/nonMLD_test2_correlations_1993_2025.csv", row.names = FALSE)

# --- (d) The longer record: ERA5 only -------------------------------------------
# The paper's full record, Jan 1950 - Mar 2026 (winters 1951-2026, windows
# ending 1965-2026), from the CDS fields of downloads.R Section 11 once
# all five are present; until then NCAR GDEX's ERA5, which starts in 1979
# (downloads.R Section 14: winters 1980-2025, windows ending 1994-2025).
# MOM6 has no counterpart before 1993. The same metrics, anomalies over the
# record, and permutation p for AL SD. For reference, the headline relation
# (Fig. 4: SST AR(1) vs AL SD, windows ending 1965-2026) gets the same
# permutation test. Before 1979 ERA5's sea ice and fluxes rest on far fewer
# observations (no satellite sea ice, sparse marine data).
era5c.vars  <- c(lh = "slhf", sh = "sshf", sw = "ssr", lw = "str", ice = "siconc")
era5c.files <- unlist(lapply(era5c.vars, function(v)
  sprintf("./Data/ERA5_NP_fields/era5_%s_NP_%s.nc", v, c("1950_2025", "2026_update"))))
era5c.cache <- "./Output/ERA5_GOA_EBS_surface_monthly_1950_2026.csv"
if (!file.exists(era5c.cache) && all(file.exists(era5c.files))) {
  # GOA/EBS polygon means of the CDS fields (0.25 deg), as era5f.monthly
  era5c_read <- function(v) {
    parts <- lapply(sprintf("./Data/ERA5_NP_fields/era5_%s_NP_%s.nc", v, c("1950_2025", "2026_update")), function(f) {
      nc <- nc_open(f); on.exit(nc_close(nc))
      tt <- format(as.Date(as.POSIXct(ncvar_get(nc, "valid_time"), origin = "1970-01-01", tz = "UTC")), "%Y%m")
      g  <- expand.grid(lon = to360(as.vector(ncvar_get(nc, "longitude"))), lat = as.vector(ncvar_get(nc, "latitude")))
      list(lon = g$lon, lat = g$lat, ym = tt, x = matrix(ncvar_get(nc, v), nrow = nrow(g)))
    })
    stopifnot(identical(parts[[1]]$lon, parts[[2]]$lon), identical(parts[[1]]$lat, parts[[2]]$lat))
    list(lon = parts[[1]]$lon, lat = parts[[1]]$lat, ym = c(parts[[1]]$ym, parts[[2]]$ym),
         x = cbind(parts[[1]]$x, parts[[2]]$x))
  }
  ice <- era5c_read("siconc")
  stopifnot(identical(ice$ym, format(seq(as.Date("1950-01-01"), by = "month", length.out = length(ice$ym)), "%Y%m")))
  k.c <- list(GOA = !is.na(ice$x[, 1]) & inpoly_vec(ice$lon, ice$lat, goa.poly$lon, goa.poly$lat),
              EBS = !is.na(ice$x[, 1]) & inpoly_vec(ice$lon, ice$lat, ebs.poly$lon, ebs.poly$lat))
  k.any <- k.c$GOA | k.c$EBS
  fld <- list(ice = ice$x[k.any, ])
  for (v in names(era5c.vars)[1:4]) {
    z <- era5c_read(era5c.vars[[v]])
    stopifnot(identical(z$ym, ice$ym), identical(z$lon, ice$lon))
    fld[[v]] <- z$x[k.any, ] / 86400                       # J m-2 per day -> W m-2, positive down
  }
  nc.s  <- nc_open("./Data/era5_sst_NP_1950_2026.nc")
  g.s   <- expand.grid(lon = to360(as.vector(ncvar_get(nc.s, "longitude"))), lat = as.vector(ncvar_get(nc.s, "latitude")))
  t.s   <- format(as.Date(as.POSIXct(ncvar_get(nc.s, "valid_time"), origin = "1970-01-01", tz = "UTC")), "%Y%m")
  sst.s <- matrix(ncvar_get(nc.s, "sst"), nrow = nrow(g.s)); nc_close(nc.s)
  fld$sst <- sst.s[match(paste(ice$lon, ice$lat)[k.any], paste(g.s$lon, g.s$lat)), match(ice$ym, t.s)] - 273.15
  rm(sst.s); gc()
  okc <- Reduce(`&`, lapply(fld, function(m) rowSums(is.na(m)) == 0))
  w.c <- cos(ice$lat[k.any] * pi / 180)
  era5c.monthly <- bind_rows(lapply(names(k.c), function(reg) {
    kk <- k.c[[reg]][k.any] & okc; ww <- w.c[kk]
    out <- data.frame(region = reg, year = as.integer(substr(ice$ym, 1, 4)), month = as.integer(substr(ice$ym, 5, 6)))
    for (v in c("sst", "lh", "sh", "sw", "lw", "ice")) out[[v]] <- colSums(fld[[v]][kk, , drop = FALSE] * ww) / sum(ww)
    out$n.cells <- sum(kk)
    out
  }))
  write.csv(era5c.monthly, era5c.cache, row.names = FALSE)
  message("Saved: ", era5c.cache)
  rm(fld, ice); gc()
}
if (file.exists(era5c.cache)) {
  fr.long.src    <- read.csv(era5c.cache)
  fr.long.period <- c(1950L, 2026L)
  # The CDS and GDEX copies should agree where they overlap
  fr.long.check <- inner_join(fr.long.src, era5f.monthly, by = c("region", "year", "month"), suffix = c(".cds", ".gdex")) %>%
    group_by(region) %>%
    summarise(r.lh = cor(lh.cds, lh.gdex), r.sw = cor(sw.cds, sw.gdex), r.ice = cor(ice.cds, ice.gdex),
              r.sst = cor(sst.cds, sst.gdex), .groups = "drop")
  message("CDS (0.25 deg) vs GDEX (0.5 deg) polygon means, 1979-2025:"); print(as.data.frame(fr.long.check))
} else {
  message("CDS fields for 1950-1978 not all present; the longer record uses GDEX, 1979-2025")
  fr.long.src    <- era5f.monthly
  fr.long.period <- c(1979L, 2025L)
}
fr.long.span   <- paste(fr.long.period, collapse = "_")
fr.long.ends   <- (fr.long.period[1] + 15L):fr.long.period[2]
fr.long.perm   <- nm_perm_sd(fr.long.ends)
fr.long <- bind_rows(lapply(c("GOA", "EBS"), function(reg) {
  e5 <- filter(fr.long.src, region == reg) %>% mutate(turb = lh + sh)
  data.frame(source = "ERA5", region = reg,
             bind_rows(lapply(fr.long.ends, fr_window, s = fr_seasonal(e5, period = fr.long.period),
                              d.raw = filter(e5, year >= fr.long.period[1], year <= fr.long.period[2]))),
             ar1 = nm_ar1(filter(e5, year <= fr.long.period[2]), fr.long.ends))
})) %>%
  left_join(transmute(fig4.al, end = year, AL.sd), by = "end")
nm_cor_ar1 <- function(d, perm) d %>% group_by(source, region) %>% arrange(end, .by_group = TRUE) %>%
  summarise(metric = "SST AR(1)", r.AL.sd = cor(ar1, perm$obs),
            p.AL.sd = (1 + sum(abs(cor(ar1, perm$perm)) >= abs(r.AL.sd))) / (1 + ncol(perm$perm)),
            r.SST.ar1 = 1, first = first(ar1), last = last(ar1), n.windows = n(), .groups = "drop")
fr.long.cor <- bind_rows(nm_cor(fr.long, fr.long.perm), nm_cor_ar1(fr.long, fr.long.perm))
fig4.perm <- nm_perm_sd(fig4.dat$year)
fr.long.cor <- bind_rows(fr.long.cor,
  nm_cor_ar1(bind_rows(transmute(fig4.dat, source = "ERA5 (Fig. 4)", region = "GOA", end = year, ar1 = GOA.ar1),
                       transmute(fig4.dat, source = "ERA5 (Fig. 4)", region = "EBS", end = year, ar1 = EBS.ar1)),
             fig4.perm))
message(sprintf("Test 2, longer record (windows ending %d-%d, ERA5); Fig. 4's relation (1965-2026) at the end:",
                min(fr.long.ends), max(fr.long.ends)))
print(as.data.frame(mutate(arrange(fr.long.cor, region, metric, source), across(where(is.double), ~ round(.x, 3)))))
write.csv(fr.long, sprintf("./Output/nonMLD_test2_window_metrics_%s.csv", fr.long.span), row.names = FALSE)
write.csv(fr.long.cor, sprintf("./Output/nonMLD_test2_correlations_%s.csv", fr.long.span), row.names = FALSE)

# --- Figure (a): MOM6 budget terms per window ---------------------------------------
mlp.terms <- c(dT = "Net (SST change)", turb.flux = "Turbulent flux", sw.flux = "Shortwave flux",
               lw.flux = "Longwave flux", other.flux = "Other flux (ice, frazil, precipitation)",
               depth = "Depth anomaly × normal flux", E = "Residual (entrainment, advection, ...)")
mlp.pal <- c(dT = "black", turb.flux = "#1B9E77", sw.flux = "#E6AB02", lw.flux = "#7570B3",
             other.flux = "grey65", depth = "#E7298A", E = "grey35")
mlp.long <- mlp.roll %>%
  pivot_longer(-c(region, end, phi), names_to = c("term", "season"), names_pattern = "(.*)\\.(SepFeb|MarAug)$") %>%
  filter(term %in% names(mlp.terms)) %>%
  mutate(term = factor(term, levels = names(mlp.terms)),
         season = factor(c(SepFeb = "Sep-Feb (autumn-winter)", MarAug = "Mar-Aug (spring-summer)")[season],
                         levels = c("Sep-Feb (autumn-winter)", "Mar-Aug (spring-summer)")),
         region = factor(nm.regions[region], levels = nm.regions))
p.mlp <- ggplot(mlp.long, aes(x = end, y = value, colour = term)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_line(aes(linewidth = term == "dT")) +
  facet_grid(season ~ region) +
  scale_colour_manual(values = mlp.pal, labels = mlp.terms, name = NULL) +
  scale_linewidth_manual(values = c(`TRUE` = 0.9, `FALSE` = 0.5), guide = "none") +
  scale_x_continuous(breaks = seq(2008, 2024, 4)) +
  labs(x = "Last winter of the 15-winter window",
       y = "Contribution to winter-to-winter persistence\n(b, per K of last winter's anomaly)") +
  guides(colour = guide_legend(ncol = 4)) +
  theme_grl() +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
        legend.key.height = unit(3, "mm"))
ggsave("./Figures/NonMLD_test2_MOM6_budget_terms.png", plot = p.mlp,
       width = grl.width.full, height = 4.6, dpi = 400, bg = "white")
message("Saved: Figures/NonMLD_test2_MOM6_budget_terms.png")

# --- Figure (b): flux and ice response, ERA5 and MOM6 ---------------------------------
fr.labels <- c(b.turb.SepFeb = "Turbulent\nSep-Feb\n(W m⁻² K⁻¹)",
               b.sw.SepFeb   = "Shortwave\nSep-Feb\n(W m⁻² K⁻¹)",
               b.lw.SepFeb   = "Longwave\nSep-Feb\n(W m⁻² K⁻¹)",
               b.turb.MarAug = "Turbulent\nMar-Aug\n(W m⁻² K⁻¹)",
               b.sw.MarAug   = "Shortwave\nMar-Aug\n(W m⁻² K⁻¹)",
               b.lw.MarAug   = "Longwave\nMar-Aug\n(W m⁻² K⁻¹)",
               b.ice.MarMay  = "Mar-May ice\nper K of SST",
               b.sw.on.ice   = "Mar-Aug\nshortwave per\nunit ice (W m⁻²)",
               ice.NDJFM     = "Nov-Mar ice\nfraction")
p.fr <- nm_plot(filter(nm_plot_data(fr.win, c(AL.sd = "AL SLP SD\n(z-scored)", fr.labels)), metric != "AL SLP SD\n(z-scored)") %>%
                  mutate(metric = droplevels(metric)),
                seq(2008, 2024, 4)) +
  geom_hline(data = data.frame(metric = factor(fr.labels[1:6], levels = fr.labels)), aes(yintercept = 0),
             colour = "grey70", linewidth = 0.25)
ggsave("./Figures/NonMLD_test2_flux_ice_response_1993_2025.png", plot = p.fr,
       width = grl.width.full * 0.75, height = 8.6, dpi = 400, bg = "white")
message("Saved: Figures/NonMLD_test2_flux_ice_response_1993_2025.png")

# --- Figure (d): the longer record ---------------------------------------------------
fr.long.labels <- c(AL.sd = "AL SLP SD\n(z-scored)", ar1 = "SST AR(1)",
                    fr.labels[c("b.turb.SepFeb", "b.turb.MarAug", "b.sw.MarAug", "b.lw.MarAug",
                                "b.ice.MarMay", "ice.NDJFM")])
p.fr.long <- nm_plot(filter(nm_plot_data(fr.long, fr.long.labels),        # no ice in the GOA
                            !(region == "Gulf of Alaska" & grepl("ice", metric))), seq(1965, 2025, 10)) +
  geom_hline(data = data.frame(metric = factor(fr.long.labels[3:6], levels = fr.long.labels)),
             aes(yintercept = 0), colour = "grey70", linewidth = 0.25) +
  guides(colour = "none")
ggsave(sprintf("./Figures/NonMLD_test2_longer_record_%s.png", fr.long.span), plot = p.fr.long,
       width = grl.width.full * 0.75, height = 7.4, dpi = 400, bg = "white")
message(sprintf("Saved: Figures/NonMLD_test2_longer_record_%s.png", fr.long.span))

# --- Figure (c): every window series' correlation with AL SD and SST AR(1) ------------
# Filled: permutation p <= 0.05 for AL SD (Section 34); correlations with
# SST AR(1) have no test and are drawn open.
cor.labels <- c(`SST AR(1)` = "SST AR(1)", AL.acf = "AL within-winter lag-1 r",
                alpha.turb = "Turbulent α, lag 1", alpha.turb.lag2 = "Turbulent α, lag 2",
                alpha.turb.lag3 = "Turbulent α, lag 3", alpha.rad = "Radiative α, lag 1",
                alpha.rad.lag2 = "Radiative α, lag 2",
                gamma.T = "Sea-air ΔT per K", gamma.q = "Sea-air Δq per K",
                wind.mean = "Wind speed", wind.sd = "Within-month wind SD",
                b.turb.SepFeb = "Turbulent response, Sep-Feb", b.sw.SepFeb = "Shortwave response, Sep-Feb",
                b.lw.SepFeb = "Longwave response, Sep-Feb", b.turb.MarAug = "Turbulent response, Mar-Aug",
                b.sw.MarAug = "Shortwave response, Mar-Aug", b.lw.MarAug = "Longwave response, Mar-Aug",
                b.ice.MarMay = "Spring ice per K", b.sw.on.ice = "Shortwave per unit ice",
                ice.NDJFM = "Winter ice fraction")
cor.long <- bind_rows(nm.cor, fr.cor) %>%
  filter(metric %in% names(cor.labels),
         !(region == "GOA" & metric %in% c("b.ice.MarMay", "b.sw.on.ice", "ice.NDJFM"))) %>%   # no GOA ice
  pivot_longer(c(r.AL.sd, r.SST.ar1), names_to = "with", values_to = "r") %>%
  filter(!(metric == "SST AR(1)" & with == "r.SST.ar1")) %>%
  mutate(filled = with == "r.AL.sd" & p.AL.sd <= 0.05,
         key = ifelse(source == "MOM6", paste0("MOM6.", region), source),
         metric = factor(cor.labels[metric], levels = rev(cor.labels)),
         region = factor(nm.regions[region], levels = nm.regions),
         with = factor(c(r.AL.sd = "r with AL SD", r.SST.ar1 = "r with SST AR(1)")[with],
                       levels = c("r with AL SD", "r with SST AR(1)")))
p.cor <- ggplot(cor.long, aes(x = r, y = metric, colour = key, shape = source)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_point(aes(fill = ifelse(filled, key, NA)), size = 1.8, stroke = 0.5,
             position = position_dodge(width = 0.5)) +
  facet_grid(. ~ region + with) +
  scale_colour_manual(values = c(ERA5 = "black", MOM6.GOA = area.colors[["GOA"]], MOM6.EBS = area.colors[["EBS"]]),
                      labels = c(ERA5 = "Observations (ERA5)", MOM6.GOA = "MOM6, GOA", MOM6.EBS = "MOM6, EBS"),
                      name = NULL) +
  scale_fill_manual(values = c(ERA5 = "black", MOM6.GOA = area.colors[["GOA"]], MOM6.EBS = area.colors[["EBS"]]),
                    na.value = "white", guide = "none") +
  scale_shape_manual(values = c(ERA5 = 21, MOM6 = 24), guide = "none") +
  scale_x_continuous(limits = c(-1, 1), breaks = c(-1, -0.5, 0, 0.5, 1), labels = c("-1", "", "0", "", "1")) +
  labs(x = "Correlation across the 18 windows ending 2008-2025", y = NULL) +
  theme_grl() +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))
ggsave("./Figures/NonMLD_tests1_2_correlations_1993_2025.png", plot = p.cor,
       width = grl.width.full, height = 4.2, dpi = 400, bg = "white")
message("Saved: Figures/NonMLD_tests1_2_correlations_1993_2025.png")

# ============================================================
# SECTION 36: NON-MLD MECHANISMS 3 — CESM1 SLAB-OCEAN vs FULLY COUPLED CONTROL
# ============================================================
# Test 3. In a slab-ocean model the mixed layer's depth is a fixed seasonal
# climatology (from the coupled control) and there are no ocean dynamics:
# SST changes only through surface heat fluxes and a fixed seasonal heat
# flux. If AL SD tracks SST AR(1) there, neither mixed-layer depth
# variability nor ocean dynamics is needed for the link. Both runs are pre-
# industrial controls with the same CAM5 atmosphere (CESM1 Large Ensemble,
# downloads.R Section 13): slab ocean, years 101-1001; fully coupled, years
# 400-2200.
# Method as for observations (Sections 5, 21 and 34):
#   - AL: Nov-Mar mean SLP anomaly over the AL box (192.5-207.5E, 45-55N),
#     15-yr rolling SD
#   - SST: surface temperature over the ocean (cells less than half land),
#     held at freezing (-1.8 C) where colder, i.e. under ice, as ERA5 does;
#     GOA and EBS polygon means, Nov-Mar means, linear detrend over the run,
#     15-yr rolling AR(1)
#   - turbulent heat-flux feedback alpha (Section 34's estimator), from
#     LHFLX + SHFLX, in the same 15-winter windows, at lags of 1-3 months,
#     and the AL's month-to-month autocorrelation within winters
# Statistics:
#   - over each whole run: r between rolling AL SD and rolling SST AR(1)
#     (and alpha); p from 999 permutations of the winter AL series, which
#     keeps the AR(1) series' smoothness
#   - in non-overlapping segments as long as the observed records: 76
#     winters (62 windows, as 1951-2026) and 32 winters (18 windows, as
#     MOM6's 1994-2025): the distribution of r, against the observed r
#   - alpha by decile of AL SD: one estimate per decile, pooling the lagged
#     pairs of every winter in that decile's windows (per-window estimates
#     at lags of 2-3 months are too noisy to show a trend); the statistic is
#     r between decile rank and alpha, with p from 999 permutations of the
#     winter AL series
# Requires Sections 1, 25 and 34.

c1.dir    <- "./Data/CESM1_controls"
c1.runs   <- c(som = "e.e11.E1850C5CN.f09_g16.001", coupled = "b.e11.B1850C5CN.f09_g16.005")
c1.labels <- c(som = "Slab ocean", coupled = "Fully coupled")
c1.cache  <- "./Output/CESM1_controls_GOA_EBS_AL_monthly.csv"

# All century files of one variable, joined; year and month from each
# month's averaging period (noleap calendar)
c1_read <- function(case, v) {
  fs <- sort(list.files(c1.dir, full.names = TRUE,
                        pattern = sprintf("^%s\\.cam\\.h0\\.%s\\.[0-9]{6}-[0-9]{6}\\.nc$",
                                          gsub(".", "\\.", case, fixed = TRUE), v)))
  stopifnot(length(fs) > 0)
  parts <- lapply(fs, function(f) {
    nc <- nc_open(f); on.exit(nc_close(nc))
    x <- ncvar_get(nc, v)
    list(lon = as.vector(ncvar_get(nc, "lon")), lat = as.vector(ncvar_get(nc, "lat")),
         start = as.numeric(ncvar_get(nc, "time_bounds")[1, ]), x = matrix(x, ncol = dim(x)[3]))
  })
  start <- unlist(lapply(parts, `[[`, "start"))
  yr <- floor(start / 365) + 1
  mo <- findInterval(start - (yr - 1) * 365, cumsum(c(0, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30)))
  stopifnot(all(diff(yr * 12 + mo) == 1))
  list(lon = parts[[1]]$lon, lat = parts[[1]]$lat, year = yr, month = mo,
       x = do.call(cbind, lapply(parts, `[[`, "x")))
}

if (file.exists(c1.cache)) {
  message("Loading cached CESM1 control series: ", c1.cache)
  c1.monthly <- read.csv(c1.cache)
} else {
  lf <- list.files(c1.dir, pattern = "LANDFRAC", full.names = TRUE)
  nc <- nc_open(lf[1]); land <- as.vector(ncvar_get(nc, "LANDFRAC")[, , 1]); nc_close(nc)
  c1.monthly <- bind_rows(lapply(names(c1.runs), function(run) {
    x <- lapply(c(PSL = "PSL", TS = "TS", ICEFRAC = "ICEFRAC", LHFLX = "LHFLX", SHFLX = "SHFLX"),
                function(v) c1_read(c1.runs[[run]], v))
    stopifnot(all(sapply(x, function(z) identical(z$year, x$PSL$year) && identical(z$lon, x$PSL$lon) &&
                                       identical(z$lat, x$PSL$lat))))
    g <- expand.grid(lon = x$PSL$lon, lat = x$PSL$lat)
    stopifnot(length(land) == nrow(g))
    w <- cos(g$lat * pi / 180)
    k <- list(AL  = g$lon >= 192.5 & g$lon <= 207.5 & g$lat >= 45 & g$lat <= 55,
              GOA = land < 0.5 & inpoly_vec(g$lon, g$lat, goa.poly$lon, goa.poly$lat),
              EBS = land < 0.5 & inpoly_vec(g$lon, g$lat, ebs.poly$lon, ebs.poly$lat))
    wm <- function(m, kk) colSums(m[kk, , drop = FALSE] * w[kk]) / sum(w[kk])
    sst  <- pmax(x$TS$x - 273.15, -1.8)
    turb <- -(x$LHFLX$x + x$SHFLX$x)                   # positive downward, as ERA5
    message(sprintf("CESM1 %s: %d months, cells AL %d, GOA %d, EBS %d", run, ncol(sst),
                    sum(k$AL), sum(k$GOA), sum(k$EBS)))
    data.frame(run = run, year = x$PSL$year, month = x$PSL$month, AL = wm(x$PSL$x / 100, k$AL),
               GOA.sst = wm(sst, k$GOA), EBS.sst = wm(sst, k$EBS),
               GOA.turb = wm(turb, k$GOA), EBS.turb = wm(turb, k$EBS),
               GOA.ice = wm(x$ICEFRAC$x, k$GOA), EBS.ice = wm(x$ICEFRAC$x, k$EBS))
  }))
  write.csv(c1.monthly, c1.cache, row.names = FALSE)
  message("Saved: ", c1.cache)
}

# --- Winter series, rolling statistics and alpha per window -------------------------
roll_sd_fast <- function(x, width = 15) {          # = roll_sd(), vectorized by cumulative sums
  s1 <- cumsum(c(0, x)); s2 <- cumsum(c(0, x^2)); n <- length(x)
  i <- width:n
  m <- (s1[i + 1] - s1[i + 1 - width]) / width
  c(rep(NA, width - 1), sqrt(((s2[i + 1] - s2[i + 1 - width]) - width * m^2) / (width - 1)))
}
c1.win <- bind_rows(lapply(names(c1.runs), function(run) {
  d <- filter(c1.monthly, run == !!run) %>% arrange(year, month)
  # monthly anomalies over the run, linear detrend (Section 34's nm_anom)
  a <- nm_anom(d, c("AL", "GOA.sst", "EBS.sst", "GOA.turb", "EBS.turb"), period = range(d$year))
  wint <- a %>% filter(month %in% nm.winmo) %>% group_by(win) %>% filter(n() == 5) %>%
    summarise(AL = mean(AL), .groups = "drop")
  wsst <- d %>% mutate(win = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
    filter(month %in% nm.winmo) %>% group_by(win) %>% filter(n() == 5) %>%
    summarise(across(c(GOA.sst, EBS.sst, GOA.ice, EBS.ice), mean), .groups = "drop")
  stopifnot(identical(wint$win, wsst$win), all(diff(wint$win) == 1))
  out <- data.frame(run = run, end = wint$win, AL = wint$AL, AL.sd = roll_sd_fast(wint$AL))
  out$AL.acf <- NA
  out$AL.acf[!is.na(out$AL.sd)] <- sapply(out$end[!is.na(out$AL.sd)], function(e) {
    k <- nm_rows(a, e, lag = 1); cor(a$AL[k], a$AL[k - 1]) })
  for (reg in c("GOA", "EBS")) {
    out[[paste0(reg, ".ar1")]] <- roll_ar1_right(detrend_lin(wsst[[paste0(reg, ".sst")]]))
    ar <- transmute(a, year, month, win, sst = .data[[paste0(reg, ".sst")]], turb = .data[[paste0(reg, ".turb")]])
    ends <- out$end[!is.na(out$AL.sd)]
    for (lag in 1:3)
      out[[paste0(reg, ".alpha.turb", if (lag > 1) paste0(".lag", lag))]] <-
        c(rep(NA, sum(is.na(out$AL.sd))), sapply(ends, nm_alpha, a = ar, q = "turb", lag = lag))
    out[[paste0(reg, ".ice")]] <- wsst[[paste0(reg, ".ice")]]
  }
  out
}))
stopifnot(isTRUE(all.equal(roll_sd_fast(c1.win$AL[1:40]), roll_sd(c1.win$AL[1:40]))))

# --- Statistics ----------------------------------------------------------------
c1_perm_r <- function(al, y, B = 999, seed = 36) {   # r(rolling AL SD, y) and permutation p
  ok <- !is.na(y) & !is.na(roll_sd_fast(al))
  r <- cor(roll_sd_fast(al)[ok], y[ok])
  set.seed(seed)
  rp <- replicate(B, cor(roll_sd_fast(sample(al))[ok], y[ok]))
  c(r = r, p = (1 + sum(abs(rp) >= abs(r))) / (1 + B))
}
c1.stats <- bind_rows(lapply(names(c1.runs), function(run) {
  d <- filter(c1.win, run == !!run)
  bind_rows(lapply(c("GOA", "EBS"), function(reg) {
    ar <- d[[paste0(reg, ".ar1")]]
    s1 <- c1_perm_r(d$AL, ar)
    out <- data.frame(run = run, region = reg, n.winters = nrow(d),
                      r.ar1.AL.sd = s1[["r"]], p.ar1.AL.sd = s1[["p"]],
                      r.AL.acf.AL.sd = cor(d$AL.acf, d$AL.sd, use = "complete.obs"),
                      mean.ar1 = mean(ar, na.rm = TRUE), mean.ice.NDJFM = mean(d[[paste0(reg, ".ice")]]))
    for (lag in 1:3) {
      al <- d[[paste0(reg, ".alpha.turb", if (lag > 1) paste0(".lag", lag))]]
      s2 <- c1_perm_r(d$AL, al); ok <- !is.na(ar) & !is.na(al)
      out[[paste0("r.alpha.lag", lag, ".AL.sd")]] <- s2[["r"]]
      out[[paste0("p.alpha.lag", lag, ".AL.sd")]] <- s2[["p"]]
      out[[paste0("r.alpha.lag", lag, ".ar1")]]   <- cor(ar[ok], al[ok])
      out[[paste0("median.alpha.lag", lag)]]      <- median(al, na.rm = TRUE)
    }
    out
  }))
}))
message("CESM1 controls, whole runs:")
print(as.data.frame(mutate(c1.stats, across(where(is.double), ~ round(.x, 3)))))

# alpha by decile of AL SD, pooled: per-winter sums of the lagged products
# (flux months Nov-Mar), so any set of winters can be pooled exactly
c1_pool_sums <- function(a, lag) {
  k <- which(a$month %in% nm.winmo); k <- k[k > lag]
  data.frame(win = a$win[k], n = 1, q = a$turb[k], s0 = a$sst[k], sl = a$sst[k - lag],
             q.sl = a$turb[k] * a$sst[k - lag], s0.sl = a$sst[k] * a$sst[k - lag]) %>%
    group_by(win) %>% summarise(across(everything(), sum), .groups = "drop")
}
c1_pool_alpha <- function(S, wins) {
  x <- S[S$win %in% wins, ]; n <- sum(x$n)
  -(sum(x$q.sl) - sum(x$q) * sum(x$sl) / n) / (sum(x$s0.sl) - sum(x$s0) * sum(x$sl) / n)
}
c1_decile_alpha <- function(S, ends, al.sd) {
  dq <- ntile(al.sd, 10)
  sapply(1:10, function(q) c1_pool_alpha(S, unique(unlist(lapply(ends[dq == q], function(e) (e - 14):e)))))
}
c1.dec <- bind_rows(lapply(names(c1.runs), function(run) {
  d <- filter(c1.monthly, run == !!run) %>% arrange(year, month)
  a <- nm_anom(d, c("AL", "GOA.sst", "EBS.sst", "GOA.turb", "EBS.turb"), period = range(d$year))
  w <- filter(c1.win, run == !!run)
  ok <- !is.na(w$AL.sd); ends <- w$end[ok]
  set.seed(36)
  perms <- replicate(999, roll_sd_fast(sample(w$AL))[ok])
  bind_rows(lapply(c("GOA", "EBS"), function(reg) {
    ar <- transmute(a, year, month, win, sst = .data[[paste0(reg, ".sst")]], turb = .data[[paste0(reg, ".turb")]])
    bind_rows(lapply(1:3, function(lag) {
      S <- c1_pool_sums(ar, lag)
      al <- c1_decile_alpha(S, ends, w$AL.sd[ok])
      rp <- apply(perms, 2, function(x) cor(1:10, c1_decile_alpha(S, ends, x)))
      r  <- cor(1:10, al)
      data.frame(run = run, region = reg, lag = lag, decile = 1:10,
                 AL.sd = tapply(w$AL.sd[ok], ntile(w$AL.sd[ok], 10), mean), alpha = al,
                 r.decile = r, p.decile = (1 + sum(abs(rp) >= abs(r))) / 1000)
    }))
  }))
}))
message("CESM1 controls, turbulent alpha pooled by decile of AL SD (lowest, highest decile; r with decile rank):")
print(as.data.frame(c1.dec %>% group_by(run, region, lag) %>%
  summarise(alpha.low = alpha[decile == 1], alpha.high = alpha[decile == 10],
            r.decile = first(r.decile), p.decile = first(p.decile), .groups = "drop") %>%
  mutate(across(where(is.double), ~ round(.x, 3)))))
write.csv(c1.dec, "./Output/nonMLD_test3_CESM1_alpha_by_AL_SD_decile.csv", row.names = FALSE)

# Segments as long as the observed records
c1.obs <- data.frame(region = rep(c("GOA", "EBS"), 2), record = rep(c("1951-2026", "1994-2025"), each = 2),
                     r = c(cor(fig4.dat$GOA.ar1, fig4.dat$AL.sd), cor(fig4.dat$EBS.ar1, fig4.dat$AL.sd),
                           with(filter(nm.win, source == "ERA5", region == "GOA"), cor(ar1, AL.sd)),
                           with(filter(nm.win, source == "ERA5", region == "EBS"), cor(ar1, AL.sd))))
c1.seg <- bind_rows(lapply(names(c1.runs), function(run) {
  d <- filter(c1.win, run == !!run)
  bind_rows(lapply(c(`1951-2026` = 76L, `1994-2025` = 32L), function(len) {
    n.seg <- floor(nrow(d) / len)
    bind_rows(lapply(seq_len(n.seg), function(s) {
      x <- d[((s - 1) * len + 1):(s * len), ]
      x <- x[15:len, ]                                 # windows wholly inside the segment
      bind_rows(lapply(c("GOA", "EBS"), function(reg) {
        y <- x[[paste0(reg, ".ar1")]]
        sd.seg <- roll_sd_fast(d$AL[((s - 1) * len + 1):(s * len)])[15:len]
        data.frame(run = run, record = if (len == 76) "1951-2026" else "1994-2025",
                   segment = s, region = reg, r = cor(sd.seg, y))
      }))
    }))
  }))
}))
c1.seg.sum <- c1.seg %>% left_join(rename(c1.obs, r.obs = r), by = c("region", "record")) %>%
  group_by(run, record, region) %>%
  summarise(n.segments = n(), median.r = median(r), q10 = quantile(r, 0.1), q90 = quantile(r, 0.9),
            r.obs = first(r.obs), share.ge.obs = mean(r >= r.obs), .groups = "drop")
message("CESM1 controls, segments as long as the observed records:")
print(as.data.frame(mutate(c1.seg.sum, across(where(is.double), ~ round(.x, 3)))))
write.csv(c1.stats, "./Output/nonMLD_test3_CESM1_whole_run_stats.csv", row.names = FALSE)
write.csv(c1.seg.sum, "./Output/nonMLD_test3_CESM1_segment_stats.csv", row.names = FALSE)

# --- Figure ------------------------------------------------------------------------
# (a) r(AL SD, SST AR(1)) in each segment, against the observed r (dashed);
# (b) whole runs, by decile of AL SD: the median window's SST AR(1), and the
# turbulent alpha pooled over each decile's winters at lags of 1-3 months
c1.pal <- c(som = "#7570B3", coupled = "grey30")
c1.rec <- c(`1951-2026` = "76 winters\n(as 1951-2026)", `1994-2025` = "32 winters\n(as 1994-2025)")
p.c1a <- ggplot(mutate(c1.seg, region = factor(nm.regions[region], levels = nm.regions),
                       record = factor(c1.rec[record], levels = c1.rec),
                       run = factor(c1.labels[run], levels = c1.labels)),
                aes(x = r, y = run, colour = run)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_jitter(height = 0.15, width = 0, size = 0.8, alpha = 0.7) +
  stat_summary(fun = median, geom = "point", shape = 124, size = 5, colour = "black") +
  geom_vline(data = mutate(c1.obs, region = factor(nm.regions[region], levels = nm.regions),
                           record = factor(c1.rec[record], levels = c1.rec)),
             aes(xintercept = r), linetype = "dashed", linewidth = 0.4) +
  facet_grid(record ~ region) +
  scale_colour_manual(values = setNames(c1.pal, c1.labels), guide = "none") +
  labs(x = "r, AL SLP SD vs SST AR(1), per segment (dashed: observed)", y = NULL, tag = "(a)") +
  theme_grl() + theme(plot.tag = element_text(size = 9, face = "bold"))
c1.bins <- bind_rows(
  c1.win %>%
    pivot_longer(c(GOA.ar1, EBS.ar1), names_to = "region", names_pattern = "(GOA|EBS)\\..*") %>%
    filter(!is.na(value), !is.na(AL.sd)) %>%
    group_by(run, region) %>% mutate(decile = ntile(AL.sd, 10)) %>%
    group_by(run, region, decile) %>%
    summarise(AL.sd = mean(AL.sd), mean = median(value), .groups = "drop") %>%
    mutate(metric = "ar1"),
  transmute(c1.dec, run, region, decile, AL.sd, mean = alpha, metric = paste0("alpha.lag", lag))) %>%
  mutate(region = factor(nm.regions[region], levels = nm.regions),
         metric = factor(c(ar1 = "SST AR(1),\nmedian window", alpha.lag1 = "Turbulent α, lag 1\n(W m⁻² K⁻¹)",
                           alpha.lag2 = "Turbulent α, lag 2\n(W m⁻² K⁻¹)", alpha.lag3 = "Turbulent α, lag 3\n(W m⁻² K⁻¹)")[metric],
                         levels = c("SST AR(1),\nmedian window", "Turbulent α, lag 1\n(W m⁻² K⁻¹)",
                                    "Turbulent α, lag 2\n(W m⁻² K⁻¹)", "Turbulent α, lag 3\n(W m⁻² K⁻¹)")),
         run = factor(c1.labels[run], levels = c1.labels))
p.c1b <- ggplot(c1.bins, aes(x = AL.sd, y = mean, colour = run)) +
  geom_line(linewidth = 0.45) + geom_point(size = 1) +
  facet_grid(metric ~ region, scales = "free_y", switch = "y") +
  scale_colour_manual(values = setNames(c1.pal, c1.labels), name = NULL) +
  labs(x = "15-yr AL SLP SD (hPa), mean of each decile", y = NULL, tag = "(b)") +
  theme_grl() +
  theme(strip.placement = "outside", strip.background.y = element_blank(),
        plot.tag = element_text(size = 9, face = "bold"), legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))
p.c1 <- p.c1a / p.c1b + plot_layout(heights = c(1, 2))
ggsave("./Figures/NonMLD_test3_CESM1_slab_vs_coupled.png", plot = p.c1,
       width = grl.width.full, height = 8.6, dpi = 400, bg = "white")
message("Saved: Figures/NonMLD_test3_CESM1_slab_vs_coupled.png")

# ============================================================
# SECTION 37: MONTH-SCALE AR(1) OF THE ALEUTIAN LOW, 1950-2026
# ============================================================
# Has the AL become more persistent from month to month (as distinct from
# year to year), as a possible driver of winter-to-winter SST AR(1)?
# A lag-1 autocorrelation of monthly AL anomalies pooled over a window's
# winters also carries interannual variance: winters with large mean
# anomalies raise it, which ties it to AL SD (the SD of winter means; r =
# 0.87, Section 34). Here the interannual scale is removed (Section 34 now
# uses this section's winter measure):
#   - Monthly AL SLP anomaly from Section 5 (AL box 192.5-207.5E, 45-55N;
#     monthly climatology removed, linear detrend), Jan 1950 - Mar 2026,
#     standardised by each calendar month's SD, so the 3-4-fold seasonal
#     cycle of variance does not weight the annual estimate toward winter.
#   - Three seasons, each complete season of each year on its own: winter
#     Nov-Mar (5 months; year = January's), spring-summer Apr-Sep (6
#     months), annual Nov-Oct (12 months; year = the January inside it).
#   - Within each season-year the season's own mean is removed and the lag-1
#     autocorrelation of the remaining deviations is taken (acf estimator:
#     lag products over the sum of squares): one value per season and year,
#     free of interannual variation. That is the unsmoothed series.
#   - 15-yr right-aligned rolling mean of those values, as elsewhere, and a
#     pooled estimate (the window's lag products over its sums of squares),
#     which weights every month equally and is less noisy.
# Short seasons bias the estimator low (white noise gives about -1/n, -0.2
# for 5 months), so the levels differ between seasons; each season's white-
# noise expectation is drawn for reference, and changes, not levels,
# compare. The grey band is the central 95% of the 15-yr rolling mean when
# the years are shuffled, i.e. what a 15-yr mean does with no change.
# Time scale: for windows of 5-35 years, the SD of the rolling mean is
# compared with its distribution when the years are shuffled (9999
# permutations). Stationary persistence gives a ratio near 1; slow changes
# raise it, most at the scale they act on. Trend: OLS slope of the
# unsmoothed values on year, with p from the same permutations.
# Requires Sections 5, 21 and 25.

alm.seasons <- list(winter       = list(months = c(11, 12, 1, 2, 3), label = "Winter\n(Nov-Mar)"),
                    springsummer = list(months = 4:9,                label = "Spring-summer\n(Apr-Sep)"),
                    annual       = list(months = c(11, 12, 1:10),    label = "Annual\n(Nov-Oct)"))
alm.L <- c(5, 7, 10, 15, 20, 25, 30, 35)
alm.B <- 9999
alm <- al.monthly %>% arrange(year, month)
stopifnot(all(diff(alm$year * 12 + alm$month) == 1))
alm$z <- alm$SLP / ave(alm$SLP, alm$month, FUN = sd)

# --- Within-season lag-1 autocorrelation, one value per season and year -------
alm_lag1 <- function(d) c(num = sum(d[-length(d)] * d[-1]), den = sum(d^2))
alm.r <- bind_rows(lapply(names(alm.seasons), function(sn) {
  m <- alm.seasons[[sn]]$months
  alm %>%
    filter(month %in% m) %>%
    mutate(syear = if (sn == "springsummer") year else ifelse(month >= 11, year + 1L, year)) %>%
    arrange(year, month) %>%
    group_by(syear) %>%
    filter(n() == length(m)) %>%
    summarise(num = alm_lag1(z - mean(z))[["num"]], den = alm_lag1(z - mean(z))[["den"]], .groups = "drop") %>%
    mutate(season = sn, r1 = num / den)
}))
# White-noise expectation of the estimator for each season's length
set.seed(37)
alm.wn <- sapply(alm.seasons, function(s) {
  n <- length(s$months)
  mean(replicate(1e5, { x <- rnorm(n); x <- x - mean(x); sum(x[-n] * x[-1]) / sum(x^2) }))
})
message("White-noise expectation of within-season lag-1 r: ",
        paste(sprintf("%s %.3f", names(alm.wn), alm.wn), collapse = ", "))

# --- Rolling means, permutations, time-scale test and trend --------------------------
alm_roll <- function(x, L) {                      # right-aligned rolling mean (cumulative sums)
  s <- cumsum(c(0, x)); i <- L:length(x)
  c(rep(NA, L - 1), (s[i + 1] - s[i + 1 - L]) / L)
}
set.seed(3737)
alm.stats <- list(); alm.roll <- list()
for (sn in names(alm.seasons)) {
  d <- filter(alm.r, season == sn) %>% arrange(syear)
  stopifnot(all(diff(d$syear) == 1))
  perm <- replicate(alm.B, sample(d$r1))                     # years shuffled
  for (L in alm.L) {
    obs <- alm_roll(d$r1, L)
    null.sd <- apply(perm, 2, function(x) sd(alm_roll(x, L), na.rm = TRUE))
    alm.stats[[length(alm.stats) + 1]] <- data.frame(
      season = sn, window = L, sd.obs = sd(obs, na.rm = TRUE), sd.null = mean(null.sd),
      ratio = sd(obs, na.rm = TRUE) / mean(null.sd),
      p = (1 + sum(null.sd >= sd(obs, na.rm = TRUE))) / (1 + alm.B))
    if (L == 15) {
      null.roll <- apply(perm, 2, alm_roll, L = 15)
      alm.roll[[sn]] <- data.frame(
        season = sn, year = d$syear, r1 = d$r1, roll15 = obs,
        pooled15 = alm_roll(d$num, 15) / alm_roll(d$den, 15),
        band.lo = unname(quantile(null.roll, 0.025, na.rm = TRUE)),
        band.hi = unname(quantile(null.roll, 0.975, na.rm = TRUE)))
    }
  }
  yc <- d$syear - mean(d$syear)
  b.obs <- sum(yc * d$r1) / sum(yc^2)
  b.null <- colSums(yc * perm) / sum(yc^2)
  alm.stats[[length(alm.stats) + 1]] <- data.frame(
    season = sn, window = NA, sd.obs = NA, sd.null = NA, ratio = NA,
    p = (1 + sum(abs(b.null) >= abs(b.obs))) / (1 + alm.B), trend.per.decade = 10 * b.obs)
}
alm.stats <- bind_rows(alm.stats)
alm.roll  <- bind_rows(alm.roll)
message("Month-scale AL AR(1): SD of the rolling mean vs shuffled years, by window length; trend (window NA):")
print(as.data.frame(mutate(alm.stats, across(where(is.double), ~ round(.x, 3)))))

# --- Does the 15-yr winter value track AL SD and SST AR(1)? ----------------------------
# p from shuffling the winters' values (as above), so each rolling series
# keeps its smoothness
alm.w <- filter(alm.roll, season == "winter")
alm.perm15 <- apply(replicate(alm.B, sample(alm.w$r1)), 2, alm_roll, L = 15)
alm_cor <- function(y, years, label) {
  k <- match(years, alm.w$year); ok <- !is.na(k) & !is.na(y) & !is.na(alm.w$roll15[k])
  r <- cor(alm.w$roll15[k[ok]], y[ok])
  rp <- apply(alm.perm15[k[ok], , drop = FALSE], 2, cor, y = y[ok])
  data.frame(comparison = label, r = r, p = (1 + sum(abs(rp) >= abs(r))) / (1 + alm.B), n.windows = sum(ok))
}
alm.cor <- bind_rows(
  alm_cor(fig4.al$AL.sd, fig4.al$year, "AL SD (SD of winter means)"),
  alm_cor(filter(fig2.roll, region == "GOA")$ar1, filter(fig2.roll, region == "GOA")$year, "GOA SST AR(1)"),
  alm_cor(filter(fig2.roll, region == "EBS")$ar1, filter(fig2.roll, region == "EBS")$year, "EBS SST AR(1)"))
message("15-yr winter month-scale AL AR(1) vs (permutation p):")
print(mutate(alm.cor, across(where(is.double), ~ round(.x, 3))))
write.csv(alm.r, "./Output/AL_month_scale_AR1_by_season_year.csv", row.names = FALSE)
write.csv(alm.roll, "./Output/AL_month_scale_AR1_rolling15.csv", row.names = FALSE)
write.csv(bind_rows(alm.stats, mutate(alm.cor, season = "winter")), "./Output/AL_month_scale_AR1_tests.csv", row.names = FALSE)

# --- Figure 1: unsmoothed and 15-yr series ---------------------------------------------
alm.labels <- sapply(alm.seasons, `[[`, "label")
alm.trend <- filter(alm.stats, is.na(window)) %>%
  mutate(label = sprintf("trend %+.3f per decade, p = %.2f", trend.per.decade, p))
alm.pd <- mutate(alm.roll, season = factor(alm.labels[season], levels = alm.labels))
p.alm <- ggplot(alm.pd, aes(x = year)) +
  geom_ribbon(aes(ymin = band.lo, ymax = band.hi, fill = "No change: 95% of 15-yr means\nwith the years shuffled")) +
  geom_hline(data = data.frame(season = factor(alm.labels, levels = alm.labels), wn = alm.wn),
             aes(yintercept = wn, linetype = "White-noise expectation"), colour = "grey40", linewidth = 0.35) +
  geom_line(aes(y = r1), colour = "grey65", linewidth = 0.25) +
  geom_point(aes(y = r1, colour = "Each season, unsmoothed"), size = 0.6) +
  geom_line(aes(y = pooled15, linetype = "15-yr pooled"), colour = "black", linewidth = 0.45, na.rm = TRUE) +
  geom_line(aes(y = roll15, colour = "15-yr mean"), linewidth = 0.8, na.rm = TRUE) +
  geom_text(data = mutate(alm.trend, season = factor(alm.labels[season], levels = alm.labels)),
            aes(x = 1950, y = Inf, label = label), hjust = 0, vjust = 1.3, size = 6.5 / .pt) +
  facet_grid(season ~ ., scales = "free_y") +
  scale_colour_manual(values = c("Each season, unsmoothed" = "grey45", "15-yr mean" = "black"), name = NULL) +
  scale_linetype_manual(values = c("15-yr pooled" = "22", "White-noise expectation" = "13"), name = NULL) +
  scale_fill_manual(values = "grey88", name = NULL) +
  scale_x_continuous(breaks = seq(1950, 2020, 10)) +
  labs(x = NULL, y = "Lag-1 autocorrelation of monthly AL anomalies\nwithin each season (season mean removed)") +
  theme_grl() +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))
ggsave("./Figures/AL_month_scale_AR1_1950_2026.png", plot = p.alm,
       width = grl.width.full, height = 6.4, dpi = 400, bg = "white")
message("Saved: Figures/AL_month_scale_AR1_1950_2026.png")

# --- Figure 2: which time scale? -------------------------------------------------------
alm.season.pal <- c(winter = "#7570B3", springsummer = "#E6AB02", annual = "grey20")
p.alm.ts.a <- ggplot(filter(alm.stats, !is.na(window)) %>%
                       mutate(season = factor(alm.labels[season], levels = alm.labels)),
                     aes(x = window, y = ratio, colour = season)) +
  geom_hline(yintercept = 1, colour = "grey70", linewidth = 0.25) +
  geom_line(linewidth = 0.5) +
  geom_point(aes(fill = ifelse(p <= 0.05, as.character(season), NA)), shape = 21, size = 2, stroke = 0.6) +
  scale_colour_manual(values = setNames(alm.season.pal, alm.labels), name = NULL) +
  scale_fill_manual(values = setNames(alm.season.pal, alm.labels), na.value = "white", guide = "none") +
  scale_x_continuous(breaks = alm.L) +
  labs(x = "Rolling window (years)", y = "SD of rolling mean / SD with years shuffled",
       tag = "(a)") +
  theme_grl() + theme(plot.tag = element_text(size = 9, face = "bold"), legend.position = "bottom")
alm.multi <- bind_rows(lapply(names(alm.seasons), function(sn) {
  d <- filter(alm.r, season == sn) %>% arrange(syear)
  bind_rows(lapply(c(5, 10, 15, 25), function(L) data.frame(season = sn, year = d$syear, L = L, value = alm_roll(d$r1, L))))
})) %>%
  filter(!is.na(value)) %>%
  mutate(season = factor(alm.labels[season], levels = alm.labels), L = factor(paste(L, "yr"), levels = paste(c(5, 10, 15, 25), "yr")))
p.alm.ts.b <- ggplot(alm.multi, aes(x = year, y = value, colour = L)) +
  geom_line(linewidth = 0.5) +
  facet_grid(season ~ ., scales = "free_y") +
  scale_colour_manual(values = c(`5 yr` = "grey75", `10 yr` = "grey55", `15 yr` = "black", `25 yr` = "#1B9E77"),
                      name = "Rolling mean") +
  scale_x_continuous(breaks = seq(1950, 2020, 10)) +
  labs(x = NULL, y = "Within-season lag-1 r, rolling mean", tag = "(b)") +
  theme_grl() + theme(plot.tag = element_text(size = 9, face = "bold"), legend.position = "bottom")
p.alm.ts <- (p.alm.ts.a | p.alm.ts.b) + plot_layout(widths = c(1, 1.6))
ggsave("./Figures/AL_month_scale_AR1_timescales.png", plot = p.alm.ts,
       width = grl.width.full, height = 4.8, dpi = 400, bg = "white")
message("Saved: Figures/AL_month_scale_AR1_timescales.png")

# ============================================================
# SECTION 38: DFA OF THE SURFACE-FLUX RESPONSE SERIES (TEST 2, LONGER RECORD)
# ============================================================
# What do the non-MLD candidate series of Section 35(d) have in common, and
# does it track AL SD and SST AR(1)? Per region, a dynamic factor analysis
# (MARSS, as Section 22) of the window series plotted in
# Figures/NonMLD_test2_longer_record_*.png, excluding AL SD and SST AR(1),
# the two quantities whose link is being sought:
#   - GOA (4 series): turbulent response Sep-Feb and Mar-Aug, shortwave and
#     longwave response Mar-Aug (no ice in the GOA)
#   - EBS (6 series): the same plus spring ice per K and winter ice fraction
# Series z-scored; 1- and 2-trend models, each with three observation-error
# forms; selection by AICc among converged fits whose R is not degenerate
# (all eigenvalues > 0.01, as Section 22). Two-trend loadings and trends are
# varimax-rotated. A trend's sign is arbitrary; each is drawn so that it
# correlates positively with AL SD (which leaves |r| and p unchanged), so a
# positive loading means the series moves with AL SD.
# Each trend is correlated with AL SD and with the region's SST AR(1). For
# AL SD, p comes from 9999 permutations of the winter AL values (rolling SD
# redone), which keeps the trend's own smoothness; the AL is an independent
# input. The correlation with SST AR(1) has no test: the flux responses are
# regressions on the same winter SST anomalies, and in the budget they sum
# to winter-to-winter persistence (Section 35a), so that correlation is
# partly built in.
# Caveat: the inputs are 15-winter window statistics, so each is smooth and
# its errors are autocorrelated, which DFA's independent observation errors
# do not allow for; AICc then favours richer models, and the loadings' CIs
# are too narrow. The trends are a summary, not a test.
# Requires Sections 34-35 (fr.long, nm_perm_sd) and 22 (dfa.control).

dfa.fr.series <- list(GOA = c("b.turb.SepFeb", "b.turb.MarAug", "b.sw.MarAug", "b.lw.MarAug"),
                      EBS = c("b.turb.SepFeb", "b.turb.MarAug", "b.sw.MarAug", "b.lw.MarAug",
                              "b.ice.MarMay", "ice.NDJFM"))
dfa.fr.labels <- c(b.turb.SepFeb = "Turbulent, Sep-Feb", b.turb.MarAug = "Turbulent, Mar-Aug",
                   b.sw.MarAug = "Shortwave, Mar-Aug", b.lw.MarAug = "Longwave, Mar-Aug",
                   b.ice.MarMay = "Spring ice per K", ice.NDJFM = "Winter ice fraction")
dfa.fr.data <- fr.long                                # the record Section 35(d) used
dfa.fr.ends <- sort(unique(dfa.fr.data$end))
dfa.fr.R <- c("diagonal and equal", "diagonal and unequal", "equalvarcov")

fit_dfa_fr <- function(y) {
  grid <- expand.grid(m = 1:2, R = dfa.fr.R, stringsAsFactors = FALSE)
  fits <- lapply(seq_len(nrow(grid)), function(i)
    MARSS::MARSS(y, model = list(A = "zero", R = grid$R[i], m = grid$m[i]), form = "dfa",
                 z.score = TRUE, control = dfa.control, silent = TRUE))
  grid$AICc <- sapply(fits, function(f) f$AICc)
  grid$converged <- sapply(fits, function(f) f$convergence == 0)
  grid$min.eig.R <- sapply(fits, function(f)
    min(eigen(coef(f, type = "matrix")$R, symmetric = TRUE, only.values = TRUE)$values))
  grid$usable <- grid$converged & grid$min.eig.R > 0.01
  grid$dAICc <- grid$AICc - min(grid$AICc[grid$usable])
  best.i <- which(grid$usable)[which.min(grid$AICc[grid$usable])]
  grid$selected <- seq_len(nrow(grid)) == best.i
  list(selection = grid, fits = fits, best = fits[[best.i]], m = grid$m[best.i])
}
# Loadings and trends of a fit (varimax-rotated when m = 2), oriented so
# each trend's loadings sum positive
dfa_fr_parts <- function(fit, y) {
  Z <- coef(fit, type = "matrix")$Z; x <- fit$states
  if (ncol(Z) > 1) {
    H <- varimax(Z)$rotmat
    Z <- Z %*% H; x <- solve(H) %*% x
  }
  s <- sign(colSums(Z)); s[s == 0] <- 1
  Z <- sweep(Z, 2, s, "*"); x <- sweep(x, 1, s, "*")
  list(loadings = data.frame(series = rep(rownames(y), ncol(Z)), trend = rep(seq_len(ncol(Z)), each = nrow(Z)),
                             loading = as.vector(Z)),
       trends = data.frame(end = rep(as.integer(colnames(y)), each = nrow(x)), trend = rep(seq_len(nrow(x)), ncol(x)),
                           value = as.vector(x)))
}

set.seed(38)
dfa.fr.perm <- nm_perm_sd(dfa.fr.ends)
dfa.fr <- lapply(c("GOA", "EBS"), function(reg) {
  d <- filter(dfa.fr.data, region == reg) %>% arrange(end)
  y <- t(as.matrix(d[, dfa.fr.series[[reg]]])); colnames(y) <- d$end
  message("DFA, ", reg, ": ", nrow(y), " series x ", ncol(y), " windows (", min(d$end), "-", max(d$end), ")")
  f <- fit_dfa_fr(y)
  parts <- lapply(1:2, function(m) {
    i <- which(f$selection$m == m & f$selection$usable)
    if (!length(i)) return(NULL)
    i <- i[which.min(f$selection$AICc[i])]
    p <- dfa_fr_parts(f$fits[[i]], y)
    p$loadings$model <- p$trends$model <- paste0(m, "-trend")
    p
  })
  parts <- parts[!sapply(parts, is.null)]
  loadings <- bind_rows(lapply(parts, `[[`, "loadings")) %>% mutate(region = reg)
  trends   <- bind_rows(lapply(parts, `[[`, "trends")) %>% mutate(region = reg)
  # orient each trend to correlate positively with AL SD
  orient <- trends %>% group_by(model, trend) %>% arrange(end, .by_group = TRUE) %>%
    summarise(s = sign(cor(value, dfa.fr.perm$obs)), .groups = "drop")
  trends   <- left_join(trends, orient, by = c("model", "trend")) %>% mutate(value = s * value) %>% select(-s)
  loadings <- left_join(loadings, orient, by = c("model", "trend")) %>% mutate(loading = s * loading) %>% select(-s)
  ar1 <- d$ar1
  cors <- trends %>% group_by(model, trend) %>% arrange(end, .by_group = TRUE) %>%
    summarise(r.AL.sd = cor(value, dfa.fr.perm$obs),
              p.AL.sd = (1 + sum(abs(cor(value, dfa.fr.perm$perm)) >= abs(r.AL.sd))) / 10000,
              r.SST.ar1 = cor(value, ar1), .groups = "drop") %>%
    mutate(region = reg)
  list(selection = mutate(f$selection, region = reg), loadings = loadings, trends = trends, cors = cors)
})
dfa.fr.sel  <- bind_rows(lapply(dfa.fr, `[[`, "selection"))
dfa.fr.load <- bind_rows(lapply(dfa.fr, `[[`, "loadings"))
dfa.fr.tr   <- bind_rows(lapply(dfa.fr, `[[`, "trends"))
dfa.fr.cor  <- bind_rows(lapply(dfa.fr, `[[`, "cors"))
# For reference: AL SD vs SST AR(1) on the same windows
dfa.fr.ref <- dfa.fr.data %>% group_by(region) %>% arrange(end, .by_group = TRUE) %>%
  summarise(r.AL.sd.SST.ar1 = cor(ar1, dfa.fr.perm$obs),
            p.AL.sd = (1 + sum(abs(cor(ar1, dfa.fr.perm$perm)) >= abs(r.AL.sd.SST.ar1))) / 10000, .groups = "drop")
message("DFA model selection (AICc):")
print(as.data.frame(mutate(dfa.fr.sel, across(where(is.double), ~ round(.x, 2)))))
message("DFA trends vs AL SD (p from AL permutations) and SST AR(1) (descriptive):")
print(as.data.frame(mutate(dfa.fr.cor, across(where(is.double), ~ round(.x, 3)))))
message("Reference, SST AR(1) vs AL SD on the same windows:")
print(as.data.frame(mutate(dfa.fr.ref, across(where(is.double), ~ round(.x, 3)))))
dfa.fr.span <- sprintf("%d_%d", min(dfa.fr.ends) - 15L, max(dfa.fr.ends))
write.csv(dfa.fr.sel,  sprintf("./Output/nonMLD_DFA_selection_%s.csv", dfa.fr.span), row.names = FALSE)
write.csv(dfa.fr.load, sprintf("./Output/nonMLD_DFA_loadings_%s.csv", dfa.fr.span), row.names = FALSE)
write.csv(dfa.fr.tr,   sprintf("./Output/nonMLD_DFA_trends_%s.csv", dfa.fr.span), row.names = FALSE)
write.csv(dfa.fr.cor,  sprintf("./Output/nonMLD_DFA_trend_correlations_%s.csv", dfa.fr.span), row.names = FALSE)

# --- Figure: loadings and trends of each region's selected model ----------------------
# Left: loadings (z-scored series). Right: each trend with AL SD and SST
# AR(1), all z-scored over the windows, for comparison.
dfa.fr.best <- dfa.fr.sel %>% filter(selected) %>% transmute(region, model = paste0(m, "-trend"))
dfa.fr.regions <- c(GOA = "Gulf of Alaska", EBS = "Eastern Bering Sea")
dfa.fr.lp <- dfa.fr.load %>% semi_join(dfa.fr.best, by = c("region", "model")) %>%
  mutate(region = factor(dfa.fr.regions[region], levels = dfa.fr.regions),
         series = factor(dfa.fr.labels[series], levels = rev(dfa.fr.labels)),
         trend = paste("Trend", trend))
p.dfa.load <- ggplot(dfa.fr.lp, aes(x = loading, y = series)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_col(width = 0.6, fill = "grey35") +
  facet_grid(region ~ trend, scales = "free_y", space = "free_y") +
  scale_x_continuous(breaks = c(-0.3, 0, 0.3)) +
  labs(x = "Loading", y = NULL, tag = "(a)") +
  theme_grl() + theme(plot.tag = element_text(size = 9, face = "bold"))
zs <- function(x) as.numeric(scale(x))
dfa.fr.tp <- dfa.fr.tr %>% semi_join(dfa.fr.best, by = c("region", "model")) %>%
  group_by(region, trend) %>% arrange(end, .by_group = TRUE) %>%
  mutate(value = zs(value)) %>% ungroup() %>%
  left_join(transmute(dfa.fr.data, region, end, ar1, AL.sd), by = c("region", "end")) %>%
  group_by(region, trend) %>% mutate(ar1 = zs(ar1), AL.sd = zs(AL.sd)) %>% ungroup() %>%
  pivot_longer(c(value, ar1, AL.sd), names_to = "series") %>%
  left_join(dfa.fr.cor %>% semi_join(dfa.fr.best, by = c("region", "model")) %>% select(region, trend, r.AL.sd, p.AL.sd, r.SST.ar1),
            by = c("region", "trend")) %>%
  mutate(panel = sprintf("%s, trend %d", region, trend),
         series = factor(c(value = "DFA trend", ar1 = "SST AR(1)", AL.sd = "AL SLP SD")[series],
                         levels = c("DFA trend", "SST AR(1)", "AL SLP SD")))
dfa.fr.tp$panel <- factor(dfa.fr.tp$panel, levels = unique(dfa.fr.tp$panel[order(match(dfa.fr.tp$region, names(dfa.fr.regions)), dfa.fr.tp$trend)]))
dfa.fr.txt <- dfa.fr.tp %>% distinct(panel, r.AL.sd, p.AL.sd, r.SST.ar1) %>%
  mutate(label = sprintf("r with AL SD %.2f (p = %.3f); with SST AR(1) %.2f", r.AL.sd, p.AL.sd, r.SST.ar1))
p.dfa.tr <- ggplot(dfa.fr.tp, aes(x = end, y = value, colour = series, linetype = series, linewidth = series)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_line() +
  geom_text(data = dfa.fr.txt, aes(x = min(dfa.fr.ends), y = Inf, label = label), inherit.aes = FALSE,
            hjust = 0, vjust = 1.4, size = 6.5 / .pt) +
  facet_wrap(~ panel, ncol = 1) +
  scale_colour_manual(values = c("DFA trend" = "black", "SST AR(1)" = "grey50", "AL SLP SD" = "grey50"), name = NULL) +
  scale_linetype_manual(values = c("DFA trend" = "solid", "SST AR(1)" = "solid", "AL SLP SD" = "dashed"), name = NULL) +
  scale_linewidth_manual(values = c("DFA trend" = 0.8, "SST AR(1)" = 0.45, "AL SLP SD" = 0.45), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  labs(x = "Last winter of the 15-winter window", y = "z-score", tag = "(b)") +
  theme_grl() +
  theme(plot.tag = element_text(size = 9, face = "bold"), legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))
p.dfa.fr <- (p.dfa.load | p.dfa.tr) + plot_layout(widths = c(1, 1.5))
ggsave(sprintf("./Figures/NonMLD_DFA_%s.png", dfa.fr.span), plot = p.dfa.fr,
       width = grl.width.full, height = 6.2, dpi = 400, bg = "white")
message(sprintf("Saved: Figures/NonMLD_DFA_%s.png", dfa.fr.span))

# ============================================================
# SECTION 39: NONSTATIONARITY IN THE NON-MLD DFA RELATIONSHIPS
# ============================================================
# Do the relationships among the surface-flux response series of Section
# 38 change over time -- e.g. with climate change? For each region, on the
# full record (windows ending 1965-2026) and the selected 2-trend model:
#  (a) Rolling correlations between each series and each DFA trend, in
#      centred spans of 21 windows (15 and 31 as a check).
#  (b) A break: the window-end year that splits the record into two eras
#      (>= 20 windows each) whose series-trend correlations differ most
#      (sum of squared differences over all series and both trends).
#  (c) DFA fitted to each era separately (1 and 2 trends, AICc, as Section
#      38), the era trends matched to the full-record trends by loading
#      congruence, and the loadings compared (Tucker's congruence; 0.95 or
#      more is "equal", below 0.85 "not similar"; Lorenzo-Seva & ten Berge
#      2006), with the share of variance the era trends explain.
# The null for (a) and (b) is a stationary relationship: each z-scored
# series is rebuilt as its full-record regression on the two trends plus its
# residual, phase-randomised (999 surrogates; the same random phases for
# every series, so the residuals keep their smoothness and their cross-
# correlation). The rolling correlations of those surrogates vary only by
# chance; the observed ones are tested against them: (a) by the SD of the
# rolling correlation over time, (b) by the maximum break statistic over
# all candidate years, so choosing the break is part of the null. (c) is
# descriptive.
# Caveats: the inputs are 15-winter window statistics, so 62 windows hold
# only about 4 independent samples; and ERA5 changes in 1979, when
# satellite data (and satellite sea ice) enter, so a change near 1979 --
# above all in the EBS ice-related series -- may be an observing-system
# change rather than a climate-driven one.
# Requires Section 38 run on the full record.

nst.W   <- 21
nst.Ws  <- c(15, 21, 31)
nst.B   <- 999
nst.min <- 20                                     # windows per era, at least
stopifnot(min(dfa.fr.ends) == 1965)               # the full record
nst_roll <- function(x, y, W) {                   # centred rolling correlation
  n <- length(x); h <- (W - 1) %/% 2
  sapply(seq_len(n), function(i) if (i - h < 1 || i + h > n) NA else cor(x[(i - h):(i + h)], y[(i - h):(i + h)]))
}
nst_phase <- function(E) {                        # one phase randomisation for all columns of E
  n <- nrow(E); m <- (n - 1) %/% 2
  ph <- exp(1i * runif(m, 0, 2 * pi))
  rot <- c(1, ph, if (n %% 2 == 0) 1, rev(Conj(ph)))
  Re(mvfft(mvfft(E) * rot, inverse = TRUE)) / n
}
# Break statistic for each candidate year: sum over series and trends of the
# squared difference in correlation between the two eras
nst_breaks <- function(Y, tr, ends, cand) sapply(cand, function(b) {
  e1 <- ends <= b; e2 <- !e1
  sum((cor(Y[e1, ], tr[e1, ]) - cor(Y[e2, ], tr[e2, ]))^2)
})

set.seed(39)
nst <- lapply(c("GOA", "EBS"), function(reg) {
  d  <- filter(dfa.fr.data, region == reg) %>% arrange(end)
  Y  <- scale(as.matrix(d[, dfa.fr.series[[reg]]]))
  best <- filter(dfa.fr.best, region == reg)$model
  tr <- dfa.fr.tr %>% filter(region == reg, model == best) %>% arrange(trend, end) %>%
    select(trend, end, value) %>% pivot_wider(names_from = trend, values_from = value, names_prefix = "trend") %>%
    arrange(end)
  stopifnot(identical(tr$end, d$end))
  Tm <- as.matrix(tr[, -1]); ends <- d$end
  X  <- cbind(1, Tm)
  fit <- X %*% solve(crossprod(X), crossprod(X, Y)); E <- Y - fit
  cand <- ends[ends >= min(ends) + nst.min - 1 & ends <= max(ends) - nst.min]
  pairs <- expand.grid(series = colnames(Y), trend = seq_len(ncol(Tm)), stringsAsFactors = FALSE)
  roll_all <- function(Yx, W) sapply(seq_len(nrow(pairs)), function(k) nst_roll(Yx[, pairs$series[k]], Tm[, pairs$trend[k]], W))
  obs <- lapply(setNames(nst.Ws, nst.Ws), function(W) roll_all(Y, W))
  D.obs <- nst_breaks(Y, Tm, ends, cand)
  sur <- replicate(nst.B, {
    Ys <- fit + nst_phase(E); colnames(Ys) <- colnames(Y)
    list(roll = lapply(setNames(nst.Ws, nst.Ws), function(W) roll_all(Ys, W)),
         Dmax = max(nst_breaks(Ys, Tm, ends, cand)))
  }, simplify = FALSE)
  # (a) SD of each rolling correlation over time vs the surrogates
  sd.test <- bind_rows(lapply(as.character(nst.Ws), function(W) {
    sd.obs <- apply(obs[[W]], 2, sd, na.rm = TRUE)
    sd.sur <- sapply(sur, function(s) apply(s$roll[[W]], 2, sd, na.rm = TRUE))
    data.frame(region = reg, W = as.integer(W), pairs, r.full = diag(cor(Y[, pairs$series], Tm[, pairs$trend])),
               sd.obs = sd.obs, sd.null = rowMeans(sd.sur),
               p = (1 + rowSums(sd.sur >= sd.obs)) / (1 + nst.B))
  }))
  # pointwise null envelope of the main window
  env <- bind_rows(lapply(seq_len(nrow(pairs)), function(k) {
    v <- sapply(sur, function(s) s$roll[[as.character(nst.W)]][, k])
    data.frame(region = reg, pairs[k, ], end = ends, r = obs[[as.character(nst.W)]][, k],
               lo = apply(v, 1, quantile, 0.025, na.rm = TRUE), hi = apply(v, 1, quantile, 0.975, na.rm = TRUE))
  }))
  Dmax.sur <- sapply(sur, `[[`, "Dmax")
  brk <- data.frame(region = reg, year = cand, D = D.obs, D.null95 = quantile(Dmax.sur, 0.95))
  b.star <- cand[which.max(D.obs)]
  list(sd.test = sd.test, env = env, brk = brk,
       break.test = data.frame(region = reg, break.year = b.star, D.max = max(D.obs),
                               p = (1 + sum(Dmax.sur >= max(D.obs))) / (1 + nst.B),
                               era1 = sprintf("%d-%d", min(ends), b.star), era2 = sprintf("%d-%d", b.star + 1, max(ends))),
       Y = Y, Tm = Tm, ends = ends, b.star = b.star)
})
names(nst) <- c("GOA", "EBS")
nst.sd    <- bind_rows(lapply(nst, `[[`, "sd.test")) %>% group_by(W) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup()
nst.env   <- bind_rows(lapply(nst, `[[`, "env"))
nst.brk   <- bind_rows(lapply(nst, `[[`, "brk"))
nst.break <- bind_rows(lapply(nst, `[[`, "break.test"))
message("Rolling series-trend correlations: SD over time vs stationary surrogates (q: BH over the 20 pairs):")
print(as.data.frame(mutate(nst.sd, across(where(is.double), ~ round(.x, 3)))))
message("Break between eras (maximum over candidate years, tested against the surrogates' maximum):")
print(as.data.frame(mutate(nst.break, across(where(is.double), ~ round(.x, 3)))))

# --- (c) DFA by era -----------------------------------------------------------------
tucker <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))
nst.era <- lapply(c("GOA", "EBS"), function(reg) {
  z <- nst[[reg]]
  full.L <- dfa.fr.load %>% filter(region == reg, model == filter(dfa.fr.best, region == reg)$model) %>%
    arrange(trend, match(series, colnames(z$Y)))
  full.L <- matrix(full.L$loading, ncol = 2)
  eras <- list(era1 = z$ends <= z$b.star, era2 = z$ends > z$b.star)
  lapply(names(eras), function(en) {
    k <- eras[[en]]
    y <- t(z$Y[k, ]); colnames(y) <- z$ends[k]
    f <- fit_dfa_fr(y)
    # compare with 2-trend fits in every era, so the loadings line up
    i2 <- which(f$selection$m == 2 & f$selection$usable)
    i2 <- i2[which.min(f$selection$AICc[i2])]
    p2 <- dfa_fr_parts(f$fits[[i2]], y)
    L  <- matrix(p2$loadings$loading, ncol = 2)
    # match era trends to the full-record trends: order and sign that maximise congruence
    perms <- list(c(1, 2), c(2, 1))
    sc <- sapply(perms, function(o) sum(abs(c(tucker(L[, o[1]], full.L[, 1]), tucker(L[, o[2]], full.L[, 2])))))
    o  <- perms[[which.max(sc)]]
    sg <- sign(c(tucker(L[, o[1]], full.L[, 1]), tucker(L[, o[2]], full.L[, 2])))
    L  <- sweep(L[, o], 2, sg, "*")
    x  <- sweep(matrix(p2$trends$value, nrow = 2)[o, , drop = FALSE], 1, sg, "*")
    fitted <- t(coef(f$fits[[i2]], type = "matrix")$Z %*% f$fits[[i2]]$states)
    list(selection = mutate(f$selection, region = reg, era = en),
         loadings = data.frame(region = reg, era = en, series = rep(colnames(z$Y), 2), trend = rep(1:2, each = ncol(z$Y)),
                               loading = as.vector(L)),
         summary = data.frame(region = reg, era = en, years = sprintf("%d-%d", min(z$ends[k]), max(z$ends[k])),
                              n.windows = sum(k), m.selected = f$m,
                              var.explained = 1 - sum((t(y) - fitted)^2) / sum(t(scale(t(y), scale = FALSE))^2),
                              congruence.trend1 = tucker(L[, 1], full.L[, 1]),
                              congruence.trend2 = tucker(L[, 2], full.L[, 2])))
  })
})
nst.era.load <- bind_rows(lapply(unlist(nst.era, recursive = FALSE), `[[`, "loadings"))
nst.era.sum  <- bind_rows(lapply(unlist(nst.era, recursive = FALSE), `[[`, "summary"))
nst.era.cong <- nst.era.load %>% group_by(region, trend) %>%
  summarise(congruence.era1.era2 = tucker(loading[era == "era1"], loading[era == "era2"]), .groups = "drop")
message("DFA by era (2-trend loadings, matched to the full-record trends):")
print(as.data.frame(mutate(nst.era.sum, across(where(is.double), ~ round(.x, 3)))))
print(as.data.frame(mutate(nst.era.cong, across(where(is.double), ~ round(.x, 3)))))
write.csv(nst.sd, "./Output/nonMLD_nonstationarity_rolling_tests_1950_2026.csv", row.names = FALSE)
write.csv(nst.break, "./Output/nonMLD_nonstationarity_break_1950_2026.csv", row.names = FALSE)
write.csv(nst.era.load, "./Output/nonMLD_nonstationarity_era_loadings_1950_2026.csv", row.names = FALSE)
write.csv(left_join(nst.era.sum, nst.era.cong %>% pivot_wider(names_from = trend, values_from = congruence.era1.era2,
                                                            names_prefix = "congruence.eras.trend"), by = "region"),
          "./Output/nonMLD_nonstationarity_era_summary_1950_2026.csv", row.names = FALSE)

# --- Figure 1: rolling correlations against the stationary null ------------------------
nst.regions <- c(GOA = "Gulf of Alaska", EBS = "Eastern Bering Sea")
nst.pd <- nst.env %>%
  left_join(filter(nst.sd, W == nst.W) %>% select(region, series, trend, p, q), by = c("region", "series", "trend")) %>%
  mutate(panel = factor(sprintf("%s, trend %d", region, trend),
                        levels = c("GOA, trend 1", "GOA, trend 2", "EBS, trend 1", "EBS, trend 2")),
         series = factor(dfa.fr.labels[series], levels = dfa.fr.labels))
nst.txt <- nst.pd %>% distinct(panel, series, p, q) %>%
  mutate(label = ifelse(p < 0.01, "p < 0.01", sprintf("p = %.2f", p)))
nst.vl <- nst.break %>% transmute(break.year, panel.region = region)
p.nst <- ggplot(nst.pd, aes(x = end)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey85", na.rm = TRUE) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.25) +
  geom_vline(data = mutate(nst.pd %>% distinct(panel, series), region = sub(",.*", "", panel)) %>%
               left_join(nst.break, by = "region"),
             aes(xintercept = break.year + 0.5), linetype = "dotted", linewidth = 0.35) +
  geom_line(aes(y = r), linewidth = 0.55, na.rm = TRUE) +
  geom_text(data = nst.txt, aes(x = 1966, y = -1, label = label), hjust = 0, vjust = 0, size = 6 / .pt) +
  facet_grid(series ~ panel) +
  scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1)) +
  scale_x_continuous(breaks = seq(1970, 2020, 25)) +
  labs(x = sprintf("Centre of %d-window span (last winter of each 15-winter window)", nst.W),
       y = "Rolling correlation with the DFA trend") +
  theme_grl() + theme(strip.text.y = element_text(size = 6.5))
ggsave("./Figures/NonMLD_nonstationarity_rolling_1950_2026.png", plot = p.nst,
       width = grl.width.full, height = 7.4, dpi = 400, bg = "white")
message("Saved: Figures/NonMLD_nonstationarity_rolling_1950_2026.png")

# --- Figure 2: break statistic and era loadings ---------------------------------------
p.nst.b <- ggplot(mutate(nst.brk, region = factor(nst.regions[region], levels = nst.regions)), aes(x = year, y = D)) +
  geom_hline(aes(yintercept = D.null95), linetype = "dashed", colour = "grey40", linewidth = 0.35) +
  geom_line(linewidth = 0.5) + geom_point(size = 0.8) +
  facet_wrap(~ region, ncol = 1, scales = "free_y") +
  labs(x = "Last window of era 1", y = "Change in series-trend correlations\nbetween eras (sum of squares)", tag = "(a)") +
  theme_grl() + theme(plot.tag = element_text(size = 9, face = "bold"))
nst.el <- nst.era.load %>%
  left_join(nst.break %>% select(region, era1, era2), by = "region") %>%
  mutate(era.label = ifelse(era == "era1", era1, era2),
         era.label = factor(era.label, levels = unique(era.label[order(era)])),
         era = factor(c(era1 = "Era 1", era2 = "Era 2")[era], levels = c("Era 1", "Era 2")),
         series = factor(dfa.fr.labels[series], levels = rev(dfa.fr.labels)),
         panel = factor(sprintf("%s, trend %d", region, trend),
                        levels = c("GOA, trend 1", "GOA, trend 2", "EBS, trend 1", "EBS, trend 2")))
nst.cl <- nst.era.cong %>% mutate(panel = factor(sprintf("%s, trend %d", region, trend), levels = levels(nst.el$panel)),
                                  label = sprintf("congruence %.2f", congruence.era1.era2))
p.nst.l <- ggplot(nst.el, aes(x = loading, y = series, fill = era)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(data = nst.cl, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.05, vjust = 1.3, size = 6 / .pt) +
  facet_wrap(~ panel, ncol = 2, scales = "free_y") +
  scale_fill_manual(values = c("Era 1" = "grey70", "Era 2" = "grey20"), name = NULL) +
  scale_x_continuous(breaks = c(-0.5, 0, 0.5)) +
  labs(x = "Loading (2-trend DFA fitted to each era)", y = NULL, tag = "(b)") +
  theme_grl() + theme(plot.tag = element_text(size = 9, face = "bold"), legend.position = "bottom",
                      legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))
p.nst2 <- (p.nst.b | p.nst.l) + plot_layout(widths = c(1, 2))
ggsave("./Figures/NonMLD_nonstationarity_eras_1950_2026.png", plot = p.nst2,
       width = grl.width.full, height = 5.6, dpi = 400, bg = "white")
message("Saved: Figures/NonMLD_nonstationarity_eras_1950_2026.png")

# ============================================================
# SECTION 40: DFA TRENDS AS A LINK BETWEEN AL SD AND SST AR(1);
#             11- vs 15-WINTER WINDOWS
# ============================================================
# Do the latent trends of the surface-flux response series (Sections 38-39)
# account for SST AR(1)? Multiple regression of SST AR(1) on DFA trends 1
# and 2 (z-scored):
#   - GOA: the full record (ERA5 1950-2026)
#   - EBS: windows ending 2000-2026 only, the era after Section 39's break,
#     with the DFA refitted to that period (2 trends)
# Significance by randomisation: 9999 surrogate SST AR(1) series, each the
# rolling AR(1) of a stationary AR(1) winter SST series with the region's
# detrended lag-1 autocorrelation over 1951-2026 (detrended and rolled as
# the data), regressed on the observed trends. This keeps the response's
# smoothness from overlapping windows; p is the share of surrogates with an
# R2 (or |t|) at least as large. As a link from AL SD: each trend's r with
# AL SD (AL permutations) and the AL SD coefficient on SST AR(1) without
# and with the trends. Caveat: the flux responses are regressions on the
# same SST anomalies that make up SST AR(1) and, in the budget, sum to
# persistence, so part of the fit is built in -- the randomisation tests
# against chance, not against that dependence.
# Window length: the whole pipeline (flux responses, SST AR(1), AL SD, DFA,
# regression) is run with 15- and 11-winter windows. 11-winter windows are
# judged by (i) whether they keep the 15-winter patterns: each series
# correlated with its 15-winter version at the same window centre, and the
# DFA loadings' congruence; and (ii) what they gain: independent windows
# (winters / W), the effective sample size of SST AR(1) from its lag-1
# autocorrelation, and its signal-to-noise ratio (SD of the observed series
# over the sampling SD of the surrogates').
# Requires Sections 34-35 (fr.long.src at 1950-2026) and 38.

lk.Ws <- c(15L, 11L)
lk.B  <- 9999
lk.ebs.from <- 2000L
stopifnot(identical(fr.long.period, c(1950L, 2026L)))
lk.winters <- (fr.long.period[1] + 1L):fr.long.period[2]        # complete winters 1951-2026

# Window series for W-winter windows
lk_series <- function(W) {
  ends <- (fr.long.period[1] + W):fr.long.period[2]
  al <- data.frame(end = fig4.al$year, AL.sd = roll_sd(fig4.al$SLP, width = W))
  bind_rows(lapply(c("GOA", "EBS"), function(reg) {
    e5 <- filter(fr.long.src, region == reg) %>% mutate(turb = lh + sh)
    data.frame(W = W, region = reg,
               bind_rows(lapply(ends, fr_window, s = fr_seasonal(e5, period = fr.long.period), d.raw = e5, W = W)),
               ar1 = nm_ar1(e5, ends, W = W))
  })) %>% left_join(al, by = "end")
}
lk.ser <- bind_rows(lapply(lk.Ws, lk_series))

# Region SST lag-1 autocorrelation for the surrogates
lk.phi <- sapply(c(GOA = "GOA", EBS = "EBS"), function(reg) {
  w <- filter(fr.long.src, region == reg) %>% mutate(win = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
    filter(month %in% nm.winmo) %>% group_by(win) %>% filter(n() == 5) %>% summarise(sst = mean(sst), .groups = "drop")
  stopifnot(identical(w$win, lk.winters))
  acf(detrend_lin(w$sst), lag.max = 1, plot = FALSE)$acf[2]
})
set.seed(40)
lk.sur <- lapply(c(GOA = "GOA", EBS = "EBS"), function(reg) {      # stationary AR(1) winter SST
  n <- length(lk.winters); phi <- lk.phi[[reg]]
  S <- matrix(rnorm(lk.B * n), lk.B)
  S[, 1] <- S[, 1] / sqrt(1 - phi^2)
  for (t in 2:n) S[, t] <- phi * S[, t - 1] + S[, t]
  detrend_rows(S)
})

lk.fits <- list(); lk.res <- list(); lk.tr <- list(); lk.load <- list()
for (W in lk.Ws) for (reg in c("GOA", "EBS")) {
  d <- filter(lk.ser, W == !!W, region == reg) %>% arrange(end)
  if (reg == "EBS") d <- filter(d, end >= lk.ebs.from)
  y <- t(as.matrix(d[, dfa.fr.series[[reg]]])); colnames(y) <- d$end
  message(sprintf("Section 40: %s, %d-winter windows, %d windows (%d-%d): DFA...", reg, W, ncol(y), min(d$end), max(d$end)))
  f <- fit_dfa_fr(y)
  i2 <- which(f$selection$m == 2 & f$selection$usable); i2 <- i2[which.min(f$selection$AICc[i2])]
  p2 <- dfa_fr_parts(f$fits[[i2]], y)
  Tm <- matrix(p2$trends$value, ncol = 2, byrow = TRUE)      # windows x trends
  Lm <- matrix(p2$loadings$loading, ncol = 2)
  s  <- sign(cor(Tm, d$AL.sd)); s[s == 0] <- 1                 # orient to correlate positively with AL SD
  Tm <- sweep(Tm, 2, s, "*"); Lm <- sweep(Lm, 2, s, "*")
  key <- sprintf("%s.%d", reg, W)
  lk.fits[[key]] <- mutate(f$selection, region = reg, W = W)
  lk.tr[[key]]   <- data.frame(region = reg, W = W, end = d$end, trend1 = Tm[, 1], trend2 = Tm[, 2], ar1 = d$ar1, AL.sd = d$AL.sd)
  lk.load[[key]] <- data.frame(region = reg, W = W, series = rep(rownames(y), 2), trend = rep(1:2, each = nrow(y)),
                               loading = as.vector(Lm))
  # Regression of SST AR(1) on the trends, and its randomisation
  X  <- cbind(1, scale(Tm)); XtXi <- solve(crossprod(X)); dfr <- nrow(X) - 3
  ols <- function(Y) {                                          # Y: windows x columns
    Bh <- XtXi %*% crossprod(X, Y); res <- Y - X %*% Bh
    s2 <- colSums(res^2) / dfr
    list(b = Bh, t = Bh / sqrt(outer(diag(XtXi), s2)),
         R2 = 1 - colSums(res^2) / colSums(sweep(Y, 2, colMeans(Y))^2))
  }
  o  <- ols(matrix(d$ar1))
  Rs <- roll_ar1_rows(lk.sur[[reg]], width = W)                 # surrogates x windows ending (1950 + W):2026
  ends.all <- (fr.long.period[1] + W):fr.long.period[2]
  Ys <- t(Rs[, match(d$end, ends.all)])
  os <- ols(Ys)
  # Link from AL SD: trends vs AL SD (AL permutations), and AL SD's coefficient on AR(1) without/with trends
  perm <- nm_perm_sd(d$end, B = lk.B, seed = 40, W = W)
  stopifnot(isTRUE(all.equal(cor(perm$obs, d$AL.sd), 1)))
  rp <- function(v) { r <- cor(v, perm$obs); c(r = r, p = (1 + sum(abs(cor(v, perm$perm)) >= abs(r))) / (1 + lk.B)) }
  a0 <- lm(scale(d$ar1) ~ scale(d$AL.sd)); a1 <- lm(scale(d$ar1) ~ scale(d$AL.sd) + scale(Tm))
  lk.res[[key]] <- data.frame(
    region = reg, W = W, windows = sprintf("%d-%d", min(d$end), max(d$end)), n.windows = nrow(d),
    independent.windows = (max(d$end) - min(d$end) + W) / W,
    R2 = o$R2, p.R2 = (1 + sum(os$R2 >= o$R2)) / (1 + lk.B),
    b.trend1 = o$b[2], p.trend1 = (1 + sum(abs(os$t[2, ]) >= abs(o$t[2]))) / (1 + lk.B),
    b.trend2 = o$b[3], p.trend2 = (1 + sum(abs(os$t[3, ]) >= abs(o$t[3]))) / (1 + lk.B),
    r.trend1.AL.sd = rp(Tm[, 1])[["r"]], p.trend1.AL.sd = rp(Tm[, 1])[["p"]],
    r.trend2.AL.sd = rp(Tm[, 2])[["r"]], p.trend2.AL.sd = rp(Tm[, 2])[["p"]],
    r.ar1.AL.sd = rp(d$ar1)[["r"]], p.ar1.AL.sd = rp(d$ar1)[["p"]],
    beta.AL.sd.alone = unname(coef(a0)[2]), beta.AL.sd.with.trends = unname(coef(a1)[2]),
    R2.null.median = median(os$R2), R2.null.95 = quantile(os$R2, 0.95),
    # how informative the window length is
    ar1.lag1 = acf(d$ar1, lag.max = 1, plot = FALSE)$acf[2],
    ar1.snr = sd(d$ar1) / mean(apply(Ys, 2, sd)))
  lk.res[[key]]$ar1.n.eff <- with(lk.res[[key]], n.windows * (1 - ar1.lag1) / (1 + ar1.lag1))
}
lk.res  <- bind_rows(lk.res); lk.tr <- bind_rows(lk.tr); lk.load <- bind_rows(lk.load); lk.fits <- bind_rows(lk.fits)
message("SST AR(1) ~ DFA trends 1 + 2 (p from 9999 surrogate SST AR(1) series):")
print(as.data.frame(mutate(lk.res, across(where(is.double), ~ round(.x, 3)))))

# --- 11- vs 15-winter windows: are the patterns kept? -------------------------------
# Series compared at the same window centre (end - (W - 1) / 2), full record
lk.centre <- lk.ser %>% mutate(centre = end - (W - 1) / 2)
lk.keep.series <- bind_rows(lapply(c("GOA", "EBS"), function(reg) {
  vars <- c("ar1", "AL.sd", dfa.fr.series[[reg]])
  a <- filter(lk.centre, region == reg, W == 15); b <- filter(lk.centre, region == reg, W == 11)
  k <- intersect(a$centre, b$centre)
  data.frame(region = reg, series = vars, n.centres = length(k),
             r.W11.W15 = sapply(vars, function(v) cor(a[[v]][match(k, a$centre)], b[[v]][match(k, b$centre)])))
}))
# DFA loadings and trends: W = 11 matched to W = 15 by congruence
lk.keep.dfa <- bind_rows(lapply(c("GOA", "EBS"), function(reg) {
  L15 <- matrix(filter(lk.load, region == reg, W == 15)$loading, ncol = 2)
  L11 <- matrix(filter(lk.load, region == reg, W == 11)$loading, ncol = 2)
  perms <- list(c(1, 2), c(2, 1))
  sc <- sapply(perms, function(o) abs(tucker(L11[, o[1]], L15[, 1])) + abs(tucker(L11[, o[2]], L15[, 2])))
  o <- perms[[which.max(sc)]]
  t15 <- filter(lk.tr, region == reg, W == 15) %>% mutate(centre = end - 7)
  t11 <- filter(lk.tr, region == reg, W == 11) %>% mutate(centre = end - 5)
  k <- intersect(t15$centre, t11$centre)
  bind_rows(lapply(1:2, function(j) data.frame(
    region = reg, trend.W15 = j, trend.W11 = o[j],
    congruence = tucker(L11[, o[j]], L15[, j]),
    r.trend = cor(t15[[paste0("trend", j)]][match(k, t15$centre)], t11[[paste0("trend", o[j])]][match(k, t11$centre)]))))
}))
message("11- vs 15-winter windows: series at the same window centre, and DFA loadings and trends:")
print(as.data.frame(mutate(lk.keep.series, across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
print(as.data.frame(mutate(lk.keep.dfa, across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
write.csv(lk.res, "./Output/nonMLD_trend_regression_W11_W15.csv", row.names = FALSE)
write.csv(lk.keep.series, "./Output/nonMLD_window_length_series_W11_vs_W15.csv", row.names = FALSE)
write.csv(lk.keep.dfa, "./Output/nonMLD_window_length_DFA_W11_vs_W15.csv", row.names = FALSE)
write.csv(lk.fits, "./Output/nonMLD_trend_regression_DFA_selection.csv", row.names = FALSE)

# --- Figure 1: SST AR(1) and its fit from the DFA trends ---------------------------------
lk_fp <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("= %.3f", p))
lk.fit <- lk.tr %>% group_by(region, W) %>%
  mutate(fitted = fitted(lm(ar1 ~ trend1 + trend2))) %>% ungroup() %>%
  pivot_longer(c(ar1, fitted), names_to = "series") %>%
  mutate(series = factor(c(ar1 = "SST AR(1)", fitted = "Fitted from DFA trends 1 + 2")[series],
                         levels = c("SST AR(1)", "Fitted from DFA trends 1 + 2")),
         panel = factor(sprintf("%s, %d-winter windows", region, W),
                        levels = sprintf("%s, %d-winter windows", rep(c("GOA", "EBS"), 2), rep(lk.Ws, each = 2))))
lk.lab <- lk.res %>% mutate(panel = factor(sprintf("%s, %d-winter windows", region, W), levels = levels(lk.fit$panel)),
  label = sprintf("R2 = %.2f (p %s); trend 1 p %s, trend 2 p %s", R2, lk_fp(p.R2), lk_fp(p.trend1), lk_fp(p.trend2)))
p.lk <- ggplot(lk.fit, aes(x = end, y = value, colour = series, linetype = series)) +
  geom_line(linewidth = 0.55) +
  geom_text(data = lk.lab, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.03, vjust = 1.4, size = 6.3 / .pt) +
  facet_wrap(~ panel, ncol = 2, scales = "free") +
  scale_colour_manual(values = c("SST AR(1)" = "black", "Fitted from DFA trends 1 + 2" = "grey45"), name = NULL) +
  scale_linetype_manual(values = c("SST AR(1)" = "solid", "Fitted from DFA trends 1 + 2" = "22"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
  labs(x = "Last winter of the window", y = "SST AR(1)") +
  theme_grl() + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))
ggsave("./Figures/NonMLD_trend_regression_W15_W11.png", plot = p.lk,
       width = grl.width.full, height = 5.2, dpi = 400, bg = "white")
message("Saved: Figures/NonMLD_trend_regression_W15_W11.png")

# --- Figure 2: 11- vs 15-winter windows at the same window centre -----------------------
lk.cmp <- bind_rows(
  lk.centre %>% select(region, W, centre, ar1, AL.sd) %>% pivot_longer(c(ar1, AL.sd), names_to = "series"),
  lk.tr %>% mutate(centre = end - (W - 1) / 2) %>% select(region, W, centre, trend1, trend2) %>%
    pivot_longer(c(trend1, trend2), names_to = "series")) %>%
  group_by(region, W, series) %>% mutate(value = as.numeric(scale(value))) %>% ungroup() %>%
  mutate(series = factor(c(ar1 = "SST AR(1)", AL.sd = "AL SLP SD", trend1 = "DFA trend 1", trend2 = "DFA trend 2")[series],
                         levels = c("SST AR(1)", "AL SLP SD", "DFA trend 1", "DFA trend 2")),
         region = factor(c(GOA = "Gulf of Alaska", EBS = "Eastern Bering Sea")[region],
                         levels = c("Gulf of Alaska", "Eastern Bering Sea")),
         W = factor(paste(W, "winters"), levels = paste(lk.Ws, "winters")))
lk.cmp.lab <- bind_rows(
  lk.keep.series %>% filter(series %in% c("ar1", "AL.sd")) %>%
    transmute(region, series = c(ar1 = "SST AR(1)", AL.sd = "AL SLP SD")[series], label = sprintf("r = %.2f", r.W11.W15)),
  lk.keep.dfa %>% transmute(region, series = paste("DFA trend", trend.W15),
                            label = sprintf("r = %.2f; loadings congruence %.2f", r.trend, congruence))) %>%
  mutate(region = factor(c(GOA = "Gulf of Alaska", EBS = "Eastern Bering Sea")[region], levels = levels(lk.cmp$region)),
         series = factor(series, levels = levels(lk.cmp$series)))
p.lk.w <- ggplot(lk.cmp, aes(x = centre, y = value, colour = W)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_line(linewidth = 0.5) +
  geom_text(data = lk.cmp.lab, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.1, vjust = 1.4, size = 6.3 / .pt) +
  facet_grid(series ~ region, scales = "free_x") +
  scale_colour_manual(values = setNames(c("black", "#7570B3"), paste(lk.Ws, "winters")), name = "Window") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  labs(x = "Window centre (winter)", y = "z-score (within window length)") +
  theme_grl() + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))
ggsave("./Figures/NonMLD_window_length_W11_vs_W15.png", plot = p.lk.w,
       width = grl.width.full, height = 6.6, dpi = 400, bg = "white")
message("Saved: Figures/NonMLD_window_length_W11_vs_W15.png")

# ============================================================
# SECTION 41: SIDE QUESTION — EL NINO AND SUMMER BOTTOM-WATER pH (MOM6 NEP)
# ============================================================
# Prompt "Side question - El Nino and model pH" (2026-11-23): query summer
# bottom-water pH from the MOM6 NEP hindcast, find the past El Nino events
# the hindcast covers, and use their bottom pH anomalies to infer what the
# El Nino now developing might do. ONI was +2.46 in Aug-Oct 2026, and NOAA
# CPC's 12 Nov 2026 discussion expects a strong to very strong event through
# Jan-Mar 2027, weakening in early 2027.
#
# Data (downloads.R Section 15):
#   - COBALT bottom H+ (btm_htotal, mol/kg) -> in situ pH = -log10(H+), and
#     bottom temperature (btm_temp). Jun-Aug means of the monthly fields,
#     1993-2025 (33 summers), on the regular regrid.
#   - Shelf = model sea-floor depth <= 200 m. The regrid has no static file,
#     so deptho is binned from the native grid onto it; regrid cells without
#     a native cell take the mean of their filled neighbours.
#   - Regions: shelf cells inside the GOA and EBS polygons, area-weighted.
#   - ONI (NOAA CPC, ERSSTv5). An El Nino episode is a run of >= 5
#     overlapping 3-month seasons at >= +0.5. Its year 0 is the calendar year
#     of the December nearest its peak; strength is from the peak (weak < 1.0,
#     moderate < 1.5, strong < 2.0, very strong >= 2.0). Summer of year 0 =
#     the developing summer (2026 now; past the hindcast's end). Summer of
#     year +1 = the summer after the peak winter (2027 is the target).
# Anomalies: each cell's and region's linear trend over 1993-2025 is removed
# first, so acidification does not load onto the later events.
# Significance: the composite of the standardized anomaly (mean over event
# summers / SD of the detrended series) against 9999 detrended AR(1)
# surrogates with the series' own lag-1 autocorrelation at the same event
# years. This keeps serial dependence, e.g. the 2014-2019 warm run. Maps use
# the same test per cell (surrogate nulls per lag-1 bin) and BH FDR.
# Thermal part: in situ pH falls ~0.015 per degC of warming at fixed DIC
# and alkalinity. The composite bottom-temperature anomaly times -0.015 is
# the thermodynamic share; the rest is chemistry (DIC/alkalinity from
# respiration, upwelling and cross-shelf exchange, ice melt, runoff).
# Requires Section 1 (polygons).

bp.files <- setNames(
  sprintf("./Data/MOM6_NEP/%s.nep.full.hcast.monthly.regrid.r20260701.199301-202512.nc",
          c("btm_htotal", "btm_temp")), c("pH", "temp"))
bp.static   <- "./Data/MOM6_NEP/ocean_static.nep.r20250912.nc"
bp.oni.file <- "./Data/cpc_oni_202611.txt"
bp.cache    <- "./Data/MOM6_NEP/summer_bottom_pH_temp_shelf_cells.rds"
bp.lon.rng  <- c(180, 236); bp.lat.rng <- c(50, 66)     # map box
bp.shelf    <- 200          # m
bp.months   <- 6:8          # Jun-Aug
bp.dpH.dT   <- -0.015       # in situ pH per degC at fixed DIC and alkalinity
bp.B        <- 9999
bp.regions  <- c(GOA = "Gulf of Alaska shelf", EBS = "Eastern Bering Sea shelf")

if (file.exists(bp.cache)) {
  message("Loading cached summer bottom pH and temperature: ", bp.cache)
  bp <- readRDS(bp.cache)
} else {
  nc  <- nc_open(bp.files[["temp"]])
  lon <- as.vector(ncvar_get(nc, "lon")); lat <- as.vector(ncvar_get(nc, "lat"))
  dt  <- as.Date("1993-01-01") + as.vector(ncvar_get(nc, "time"))
  nc_close(nc)
  nx <- length(lon); ny <- length(lat)
  # Native deptho binned onto the regrid
  s <- nc_open(bp.static)
  nat <- data.frame(lon = to360(as.vector(ncvar_get(s, "geolon"))),
                    lat = as.vector(ncvar_get(s, "geolat")),
                    depth = as.vector(ncvar_get(s, "deptho")))
  nc_close(s)
  nat <- nat[complete.cases(nat), ]
  ii <- round((nat$lon - lon[1]) / diff(lon[1:2])) + 1
  jj <- round((nat$lat - lat[1]) / diff(lat[1:2])) + 1
  ok <- ii >= 1 & ii <= nx & jj >= 1 & jj <= ny
  agg <- tapply(nat$depth[ok], ii[ok] + (jj[ok] - 1) * nx, mean)
  depth <- matrix(NA_real_, nx, ny); depth[as.integer(names(agg))] <- agg
  shift <- function(m, di, dj) {
    out <- matrix(NA_real_, nrow(m), ncol(m))
    r <- max(1, 1 - di):min(nrow(m), nrow(m) - di)
    k <- max(1, 1 - dj):min(ncol(m), ncol(m) - dj)
    out[r, k] <- m[r + di, k + dj]; out
  }
  # Summer means, one year at a time (months are consecutive in the files)
  yrs <- 1993:2025
  summer_mean <- function(f, v, fun = identity) {
    nc <- nc_open(f); on.exit(nc_close(nc))
    sapply(yrs, function(y) {
      t1 <- which(format(dt, "%Y-%m") == sprintf("%d-%02d", y, bp.months[1]))
      stopifnot(identical(as.integer(format(dt[t1 + seq_along(bp.months) - 1], "%m")), bp.months))
      a <- ncvar_get(nc, v, start = c(1, 1, t1), count = c(-1, -1, length(bp.months)))
      as.vector(rowMeans(fun(a), dims = 2))
    })
  }
  ph.all <- summer_mean(bp.files[["pH"]], "btm_htotal", function(h) -log10(h))
  tb.all <- summer_mean(bp.files[["temp"]], "btm_temp")
  # Regrid ocean cells with no native cell: neighbour means, up to 3 passes
  wet <- matrix(rowSums(is.na(ph.all)) == 0, nx, ny)
  for (pass in 1:3) {
    gap <- wet & is.na(depth)
    if (!any(gap)) break
    nb <- sapply(as.data.frame(t(expand.grid(-1:1, -1:1))), function(d) as.vector(shift(depth, d[1], d[2])))
    depth[gap] <- rowMeans(nb, na.rm = TRUE)[which(gap)]
  }
  g <- expand.grid(lon = lon, lat = lat)
  keep <- which(as.vector(wet) & !is.na(as.vector(depth)) & as.vector(depth) <= bp.shelf &
                g$lon >= bp.lon.rng[1] & g$lon <= bp.lon.rng[2] &
                g$lat >= bp.lat.rng[1] & g$lat <= bp.lat.rng[2])
  cells <- data.frame(g[keep, ], depth = as.vector(depth)[keep])
  cells$region <- ifelse(inpoly_vec(cells$lon, cells$lat, goa.poly$lon, goa.poly$lat), "GOA",
                  ifelse(inpoly_vec(cells$lon, cells$lat, ebs.poly$lon, ebs.poly$lat), "EBS", NA))
  message(sprintf("Shelf cells (<= %d m) in the map box: %d; GOA %d, EBS %d; unfilled wet cells %d",
                  bp.shelf, nrow(cells), sum(cells$region %in% "GOA"), sum(cells$region %in% "EBS"),
                  sum(wet & is.na(depth))))
  bp <- list(cells = cells, years = yrs, idx = keep, dates = dt,
             dlon = diff(lon[1:2]), dlat = diff(lat[1:2]),
             pH = ph.all[keep, , drop = FALSE], temp = tb.all[keep, , drop = FALSE])
  rm(ph.all, tb.all)
  saveRDS(bp, bp.cache)
  message("Saved: ", bp.cache)
}
bp.years <- bp$years; bp.n <- length(bp.years)

# Monthly shelf-region means (all months), for the Jul-Sep sensitivity check
bp.mcache <- "./Output/MOM6_NEP_bottom_pH_temp_GOA_EBS_shelf_monthly.csv"
bp.w <- cos(bp$cells$lat * pi / 180)
if (file.exists(bp.mcache)) {
  bp.monthly <- read.csv(bp.mcache)
} else {
  bp.k <- lapply(setNames(names(bp.regions), names(bp.regions)),
                 function(reg) which(bp$cells$region %in% reg))
  bp_month_means <- function(f, v, fun = identity) {
    nc <- nc_open(f); on.exit(nc_close(nc))
    t(sapply(seq_along(bp$dates), function(t) {
      a <- fun(as.vector(ncvar_get(nc, v, start = c(1, 1, t), count = c(-1, -1, 1))))[bp$idx]
      sapply(bp.k, function(k) sum(a[k] * bp.w[k]) / sum(bp.w[k]))
    }))
  }
  ph.m <- bp_month_means(bp.files[["pH"]], "btm_htotal", function(h) -log10(h))
  tb.m <- bp_month_means(bp.files[["temp"]], "btm_temp")
  bp.monthly <- data.frame(year = as.integer(format(bp$dates, "%Y")),
                           month = as.integer(format(bp$dates, "%m")),
                           GOA.pH = ph.m[, "GOA"], EBS.pH = ph.m[, "EBS"],
                           GOA.temp = tb.m[, "GOA"], EBS.temp = tb.m[, "EBS"])
  write.csv(bp.monthly, bp.mcache, row.names = FALSE)
  message("Saved: ", bp.mcache)
}

# --- Region series ------------------------------------------------------------
bp_season <- function(months) {
  bp.monthly %>% filter(month %in% months) %>% group_by(year) %>%
    filter(n() == length(months)) %>% summarise(across(-month, mean), .groups = "drop") %>%
    pivot_longer(-year, names_to = c("region", ".value"), names_sep = "\\.") %>%
    group_by(region) %>%
    mutate(pH.anom = detrend_lin(pH), temp.anom = detrend_lin(temp),
           pH.thermal = bp.dpH.dT * temp.anom) %>%
    ungroup() %>% arrange(region, year)
}
bp.reg <- bp_season(bp.months)
# The cell cache gives the same Jun-Aug region means
stopifnot(isTRUE(all.equal(
  filter(bp.reg, region == "EBS")$pH,
  colSums(bp$pH[bp$cells$region %in% "EBS", ] * bp.w[bp$cells$region %in% "EBS"]) /
    sum(bp.w[bp$cells$region %in% "EBS"]))))
write.csv(bp.reg, "./Output/MOM6_NEP_summer_bottom_pH_GOA_EBS.csv", row.names = FALSE)

# --- El Nino episodes from the ONI -------------------------------------------
bp.oni <- read.table(bp.oni.file, header = TRUE)
bp.oni$mid <- match(bp.oni$SEAS, c("DJF", "JFM", "FMA", "MAM", "AMJ", "MJJ",
                                   "JJA", "JAS", "ASO", "SON", "OND", "NDJ"))
stopifnot(!anyNA(bp.oni$mid), all(diff(bp.oni$YR * 12 + bp.oni$mid) == 1))
bp.run <- rle(bp.oni$ANOM >= 0.5)
bp.end <- cumsum(bp.run$lengths); bp.start <- bp.end - bp.run$lengths + 1
bp.ep <- bind_rows(lapply(which(bp.run$values & bp.run$lengths >= 5), function(i) {
  r  <- bp.start[i]:bp.end[i]; pk <- r[which.max(bp.oni$ANOM[r])]
  data.frame(start = paste(bp.oni$SEAS[bp.start[i]], bp.oni$YR[bp.start[i]]),
             end   = paste(bp.oni$SEAS[bp.end[i]], bp.oni$YR[bp.end[i]]),
             peak.season = paste(bp.oni$SEAS[pk], bp.oni$YR[pk]),
             peak = bp.oni$ANOM[pk],
             year0 = ifelse(bp.oni$mid[pk] >= 7, bp.oni$YR[pk], bp.oni$YR[pk] - 1L),
             ongoing = bp.end[i] == nrow(bp.oni))
})) %>%
  mutate(strength = cut(round(peak, 1), c(0, 0.95, 1.45, 1.95, Inf),
                        labels = c("weak", "moderate", "strong", "very strong")))
bp.ev <- filter(bp.ep, year0 + 1 >= min(bp.years), year0 <= max(bp.years))
message("El Nino episodes overlapping the hindcast summers:")
print(bp.ev)
bp.sets <- list(
  "year 0"              = bp.ev$year0[bp.ev$year0 %in% bp.years],
  "year +1"             = bp.ev$year0[bp.ev$year0 + 1 <= max(bp.years)] + 1L,
  "year 0, very strong" = bp.ev$year0[bp.ev$strength == "very strong" & bp.ev$year0 %in% bp.years],
  "year +1, very strong" = bp.ev$year0[bp.ev$strength == "very strong" & bp.ev$year0 + 1 <= max(bp.years)] + 1L)

# --- Surrogate nulls ------------------------------------------------------------
# Detrended Gaussian AR(1) series, standardized composite at the fixed years.
bp_sur <- function(phi, B = bp.B, n = bp.n) {
  e <- matrix(rnorm(B * n), B, n)
  x <- matrix(0, B, n); x[, 1] <- e[, 1] / sqrt(1 - phi^2)
  for (t in 2:n) x[, t] <- phi * x[, t - 1] + e[, t]
  x <- detrend_rows(x)
  x / apply(x, 1, sd)
}
bp_lag1 <- function(x) acf(x, lag.max = 1, plot = FALSE)$acf[2]
bp_zcomp <- function(x, yrs) mean(x[match(yrs, bp.years)]) / sd(x)
bp_composites <- function(reg.tab, season) bind_rows(lapply(names(bp.regions), function(reg) {
  d <- filter(reg.tab, region == reg)
  stopifnot(identical(d$year, bp.years))
  phi <- bp_lag1(d$pH.anom); S <- bp_sur(phi)
  phi.t <- bp_lag1(d$temp.anom); St <- bp_sur(phi.t)
  bind_rows(lapply(names(bp.sets), function(nm) {
    yrs <- bp.sets[[nm]]; i <- match(yrs, bp.years)
    null  <- rowMeans(S[, i, drop = FALSE]);  z  <- bp_zcomp(d$pH.anom, yrs)
    nullt <- rowMeans(St[, i, drop = FALSE]); zt <- bp_zcomp(d$temp.anom, yrs)
    data.frame(season = season, region = reg, set = nm, n.events = length(yrs),
               years = paste(yrs, collapse = " "),
               pH.anom = mean(d$pH.anom[i]), pH.sd = sd(d$pH.anom), z = z,
               p = (1 + sum(abs(null) >= abs(z))) / (1 + bp.B),
               null.lo = unname(quantile(null, 0.025)) * sd(d$pH.anom),
               null.hi = unname(quantile(null, 0.975)) * sd(d$pH.anom),
               n.negative = sum(d$pH.anom[i] < 0),
               temp.anom = mean(d$temp.anom[i]),
               p.temp = (1 + sum(abs(nullt) >= abs(zt))) / (1 + bp.B),
               pH.thermal = bp.dpH.dT * mean(d$temp.anom[i]),
               pH.nonthermal = mean(d$pH.anom[i]) - bp.dpH.dT * mean(d$temp.anom[i]),
               lag1.pH = phi, lag1.temp = phi.t)
  }))
}))
set.seed(41)
bp.comp <- bind_rows(bp_composites(bp.reg, "Jun-Aug"),
                     bp_composites(bp_season(7:9), "Jul-Sep"))
message("Summer bottom pH composites (detrended anomalies):")
print(mutate(bp.comp, across(where(is.double), ~ signif(.x, 3))))
write.csv(bp.comp, "./Output/MOM6_bottom_pH_ElNino_composites.csv", row.names = FALSE)

# --- Linear ONI relation (all summers, El Nino and La Nina) -------------------
# Summer y vs the ONI of the winter before it (DJF labelled y: Dec y-1 to
# Feb y) for the year +1 effect, and vs the concurrent JJA ONI for year 0.
bp.oni.yr <- function(seas) bp.oni$ANOM[bp.oni$SEAS == seas][match(bp.years, bp.oni$YR[bp.oni$SEAS == seas])]
bp.lin <- bind_rows(lapply(names(bp.regions), function(reg) {
  d <- filter(bp.reg, region == reg)
  phi <- bp_lag1(d$pH.anom); S <- bp_sur(phi)
  bind_rows(lapply(c("JJA", "DJF"), function(seas) {
    o <- bp.oni.yr(seas); r <- cor(d$pH.anom, o)
    rn <- as.vector(cor(t(S), o))
    f <- lm(d$pH.anom ~ o)
    data.frame(region = reg, oni = paste(seas, "ONI", ifelse(seas == "DJF", "(winter before)", "(same summer)")),
               r = r, p = (1 + sum(abs(rn) >= abs(r))) / (1 + bp.B),
               slope = unname(coef(f)[2]), resid.sd = sigma(f))
  }))
}))
print(mutate(bp.lin, across(where(is.double), ~ signif(.x, 3))))
write.csv(bp.lin, "./Output/MOM6_bottom_pH_ONI_regression.csv", row.names = FALSE)

# --- Trend and the 2027 baseline ------------------------------------------------
# Trend p from detrended-residual AR(1) surrogates (slope of noise alone);
# 2027 range = OLS 95% prediction interval.
set.seed(4142)
bp_trend_p <- function(x) {
  r <- detrend_lin(x); S <- bp_sur(bp_lag1(r)) * sd(r)
  X <- cbind(1, seq_along(x)); b <- (solve(crossprod(X)) %*% t(X))[2, ]
  (1 + sum(abs(S %*% b) >= abs(sum(b * x)))) / (1 + bp.B)
}
bp.trend <- bp.reg %>% group_by(region) %>%
  summarise(pH.mean = mean(pH), trend.per.decade = 10 * coef(lm(pH ~ year))[2],
            p.trend = bp_trend_p(pH),
            pH.2025 = pH[year == 2025], anom.2025 = pH.anom[year == 2025],
            trend.2027 = predict(lm(pH ~ year), data.frame(year = 2027)),
            pi.2027.lo = predict(lm(pH ~ year), data.frame(year = 2027), interval = "prediction")[, "lwr"],
            pi.2027.hi = predict(lm(pH ~ year), data.frame(year = 2027), interval = "prediction")[, "upr"],
            interannual.sd = sd(pH.anom), .groups = "drop")
print(mutate(bp.trend, across(where(is.double), ~ signif(.x, 4))))
write.csv(bp.trend, "./Output/MOM6_bottom_pH_trend_2027_baseline.csv", row.names = FALSE)

# --- Cell composites for the maps ---------------------------------------------
bp.anom  <- detrend_rows(bp$pH)
bp.sd    <- apply(bp.anom, 1, sd)
bp.phi   <- rowSums(bp.anom[, -1] * bp.anom[, -bp.n]) / rowSums(bp.anom^2)
bp.bin   <- pmin(pmax(round(bp.phi / 0.05) * 0.05, -0.5), 0.9)
bp.map.sets <- c("year 0", "year +1")
set.seed(4141)
bp.null <- lapply(setNames(sort(unique(bp.bin)), sort(unique(bp.bin))), function(phi) {
  S <- bp_sur(phi, B = 4999)
  lapply(setNames(bp.map.sets, bp.map.sets), function(nm)
    sort(abs(rowMeans(S[, match(bp.sets[[nm]], bp.years), drop = FALSE]))))
})
bp.cellmap <- bind_rows(lapply(bp.map.sets, function(nm) {
  i <- match(bp.sets[[nm]], bp.years)
  comp <- rowMeans(bp.anom[, i, drop = FALSE]); z <- abs(comp / bp.sd)
  p <- numeric(length(z))
  for (b in unique(bp.bin)) {
    k <- which(bp.bin == b); nl <- bp.null[[as.character(b)]][[nm]]
    p[k] <- (1 + length(nl) - findInterval(z[k], nl, left.open = TRUE)) / (1 + length(nl))
  }
  data.frame(set = nm, lon = bp$cells$lon, lat = bp$cells$lat, beta = comp,
             pval = p, qval = p.adjust(p, "BH"))
}))
bp.cell.sum <- bp.cellmap %>%
  mutate(region = rep(bp$cells$region, length(bp.map.sets))) %>%
  group_by(set) %>%
  summarise(cells = n(), share.negative = mean(beta < 0), raw.p.05 = sum(pval <= 0.05),
            fdr.q.05 = sum(qval <= 0.05),
            fdr.q.05.negative = sum(qval <= 0.05 & beta < 0), .groups = "drop")
print(bp.cell.sum)
write.csv(bp.cell.sum, "./Output/MOM6_bottom_pH_ElNino_map_summary.csv", row.names = FALSE)

# --- Figure ---------------------------------------------------------------------
# (a) Jun-Aug shelf bottom pH with its trend, El Nino summers marked by
# strength, and the trend's 2027 value with its 95% prediction interval; the
# three very strong events' year +1 anomalies are added to it (open purple).
# (b) Per-event anomalies (detrended) for year 0 and year +1, with the
# composite (black bar), the surrogate 95% range of a composite of that many
# summers (grey) and the composite's thermal part (diamond, -0.015 x dT).
# (c) Cell composites on the shelf (<= 200 m), with the count of cells at
# FDR q <= 0.05.
bp.str.col <- c("weak" = "#BCBDDC", "moderate" = "#9E9AC8", "strong" = "#756BB1",
                "very strong" = "#3F007D")
bp.marks <- bind_rows(
  transmute(bp.ev, year = year0, timing = "year 0", strength),
  transmute(bp.ev, year = year0 + 1L, timing = "year +1", strength)) %>%
  filter(year %in% bp.years) %>%
  mutate(timing = factor(timing, levels = c("year 0", "year +1")))
bp.lab <- function(reg) factor(bp.regions[reg], levels = bp.regions)
bp.ts <- bp.reg %>% mutate(region = bp.lab(region))
bp.ts.ev <- inner_join(bp.ts, bp.marks, by = "year", relationship = "many-to-many")
bp.fit <- bp.ts %>% group_by(region) %>%
  reframe(fit = predict(lm(pH ~ year), data.frame(year = c(1993, 2027))), year = c(1993, 2027))
bp.27 <- bp.trend %>% mutate(region = bp.lab(region), year = 2027)
bp.27.an <- bp.ts %>% filter(year %in% bp.sets[["year +1, very strong"]]) %>%
  select(region, year.an = year, pH.anom) %>%
  left_join(select(bp.27, region, trend.2027), by = "region") %>%
  mutate(year = 2027 + c(-0.35, 0, 0.35)[match(year.an, sort(unique(year.an)))],
         pH = trend.2027 + pH.anom)
bp.tlab <- bp.trend %>% mutate(region = bp.lab(region),
  label = sprintf("trend %.3f per decade, p %s", trend.per.decade,
                  ifelse(p.trend < 0.001, "< 0.001", sprintf("= %.3f", p.trend))))
p.bp.ts <- ggplot(bp.ts, aes(x = year, y = pH)) +
  geom_line(data = bp.fit, aes(y = fit), colour = "black", linewidth = 0.4) +
  geom_line(colour = "grey55", linewidth = 0.3) +
  geom_point(colour = "grey55", size = 0.9) +
  geom_point(data = bp.ts.ev, aes(fill = strength, shape = timing), size = 2.1, stroke = 0.3) +
  geom_errorbar(data = bp.27, aes(x = year, ymin = pi.2027.lo, ymax = pi.2027.hi),
                inherit.aes = FALSE, width = 0.6, linewidth = 0.3) +
  geom_point(data = bp.27, aes(x = year, y = trend.2027), inherit.aes = FALSE,
             shape = 23, fill = "white", size = 2) +
  geom_point(data = bp.27.an, aes(x = year, y = pH), inherit.aes = FALSE,
             shape = 21, colour = bp.str.col[["very strong"]], fill = NA, size = 1.5, stroke = 0.5) +
  geom_text(data = bp.tlab, aes(x = -Inf, y = -Inf, label = label), inherit.aes = FALSE,
            hjust = -0.05, vjust = -0.6, size = 6.3 / .pt) +
  facet_wrap(~ region, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = bp.str.col, name = "El Niño strength", drop = FALSE) +
  scale_shape_manual(values = c("year 0" = 24, "year +1" = 21), name = "Summer") +
  scale_x_continuous(breaks = seq(1995, 2025, 10)) +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 2.4)),
         shape = guide_legend(override.aes = list(fill = "grey70", size = 2.4))) +
  geom_text(data = bp.27, aes(x = year, y = pi.2027.hi, label = "2027"), inherit.aes = FALSE,
            vjust = -0.5, size = 6.3 / .pt) +
  labs(x = NULL, y = "Jun-Aug bottom pH",
       subtitle = paste0("Shelf (\u2264 200 m) means with linear trend. 2027: trend value (\u25c7) with 95% prediction ",
                         "interval, and the trend plus each very strong event's year +1 anomaly (\u25cb).")) +
  theme_grl() + theme(legend.position = "right", legend.box = "vertical",
                      legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))

bp.ev.pts <- bind_rows(lapply(c("year 0", "year +1"), function(nm)
  bp.ts %>% filter(year %in% bp.sets[[nm]]) %>%
    mutate(timing = nm,
           event = if (nm == "year 0") year else year - 1L))) %>%
  left_join(transmute(bp.ev, event = year0, strength), by = "event") %>%
  mutate(timing = factor(timing, levels = c("year 0", "year +1")),
         lab = sprintf("'%02d", year %% 100))
bp.cmp.f <- bp.comp %>% filter(season == "Jun-Aug", set %in% c("year 0", "year +1")) %>%
  mutate(region = bp.lab(region), timing = factor(set, levels = c("year 0", "year +1")),
         x = as.numeric(timing),
         plab = sprintf("p %s\n%d of %d < 0", ifelse(p < 0.001, "< 0.001", sprintf("= %.2f", p)),
                        n.negative, n.events))
p.bp.ev <- ggplot(bp.ev.pts, aes(x = as.numeric(timing), y = pH.anom)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_rect(data = bp.cmp.f, aes(xmin = x - 0.3, xmax = x + 0.3, ymin = null.lo, ymax = null.hi),
            inherit.aes = FALSE, fill = "grey88") +
  geom_segment(data = bp.cmp.f, aes(x = x - 0.3, xend = x + 0.3, y = pH.anom, yend = pH.anom),
               inherit.aes = FALSE, linewidth = 0.7) +
  geom_point(data = bp.cmp.f, aes(x = x + 0.38, y = pH.thermal), inherit.aes = FALSE,
             shape = 23, fill = "white", size = 1.8, stroke = 0.4) +
  ggrepel::geom_text_repel(aes(label = lab), size = 5.8 / .pt, colour = "grey30",
                           position = ggrepel::position_nudge_repel(x = -0.13),
                           direction = "y", segment.size = 0.15, min.segment.length = 0.1,
                           seed = 41, max.overlaps = Inf) +
  geom_point(aes(fill = strength), shape = 21, size = 2, stroke = 0.3,
             position = position_nudge(x = 0.13)) +
  geom_text(data = bp.cmp.f, aes(x = x + 0.34, y = -Inf, label = plab), inherit.aes = FALSE,
            vjust = -0.25, size = 6 / .pt, lineheight = 0.9) +
  facet_wrap(~ region, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = bp.str.col, guide = "none") +
  scale_x_continuous(breaks = 1:2, labels = c("Year 0\n(developing summer)", "Year +1\n(summer after peak)"),
                     limits = c(0.5, 2.55), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
  labs(x = NULL, y = "Bottom pH anomaly (detrended)",
       subtitle = paste0("Points: each El Ni\u00f1o's summer (labelled by year). Bar: composite mean. Grey: 95% range of ",
                         "composites at the same years in AR(1) surrogates.\n\u25c7: thermal part of the composite ",
                         "(\u22120.015 pH per \u00b0C \u00d7 composite bottom-temperature anomaly).")) +
  theme_grl()

bp.lim <- quantile(abs(bp.cellmap$beta), 0.98)
bp.map.df <- bp.cellmap %>%
  mutate(set = factor(c("year 0" = "Year 0 (developing summer)",
                        "year +1" = "Year +1 (summer after peak)")[set],
                      levels = c("Year 0 (developing summer)", "Year +1 (summer after peak)")))
bp.map.lab <- bp.map.df %>% group_by(set) %>%
  summarise(label = sprintf("%d of %d shelf cells at FDR q \u2264 0.05", sum(qval <= 0.05), n()),
            .groups = "drop")
bp.world <- map_data("world2")
p.bp.map <- ggplot() +
  geom_tile(data = bp.map.df, aes(x = lon, y = lat, fill = beta),
            width = bp$dlon * 1.05, height = bp$dlat * 1.05) +
  geom_polygon(data = bp.world, aes(x = long, y = lat, group = group),
               fill = "grey85", colour = "grey40", linewidth = 0.15) +
  geom_polygon(data = all.areas, aes(x = lon, y = lat, group = area),
               fill = NA, colour = "black", linewidth = 0.35) +
  geom_text(data = bp.map.lab, aes(x = Inf, y = Inf, label = label),
            hjust = 1.04, vjust = 1.7, size = 6.3 / .pt) +
  facet_wrap(~ set, nrow = 1) +
  scale_fill_gradient2(low = "steelblue4", mid = "white", high = "darkorange4",
                       midpoint = 0, limits = c(-bp.lim, bp.lim), oob = scales::squish,
                       name = "Bottom pH\nanomaly") +
  scale_x_continuous(breaks = seq(180, 230, 10), labels = lon_label, expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(50, 65, 5), labels = function(x) paste0(x, "\u00b0N"),
                     expand = c(0, 0)) +
  coord_rect(xlim = bp.lon.rng, ylim = bp.lat.rng, lat0 = 58) +
  guides(fill = guide_colourbar(barheight = unit(22, "mm"), barwidth = unit(3, "mm"),
                                frame.colour = "black", frame.linewidth = 0.3,
                                ticks.colour = "black")) +
  labs(x = NULL, y = NULL) +
  theme_grl() + theme(legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
                      panel.grid.major = element_blank())
p.bp <- (p.bp.ts / p.bp.ev / p.bp.map) +
  plot_layout(heights = c(1, 1.1, 0.95)) +
  plot_annotation(tag_levels = "a")
ggsave("./Figures/MOM6_bottom_pH_ElNino.png", plot = p.bp,
       width = grl.width.full, height = 7.6, dpi = 400, bg = "white")
message("Saved: Figures/MOM6_bottom_pH_ElNino.png")

# ============================================================
# SECTION 42A: FOLLOW-UP TESTS 1 — WITHIN-WINDOW DETRENDING AND FORCED-SST
#              REMOVAL: GOA AND EBS AR(1) SERIES
# ============================================================
# Prompt "Follow-up tests" (2026-12-03), from the H1 literature search in
# Docs/Reset_AL_SD_AR1_hypotheses.pdf: forced decadal changes can look like
# higher persistence (Klavans et al. 2025; Xing et al. 2025; Xu et al.
# 2022). The AR(1) used so far removes one straight line over the whole
# record and only the window mean inside each 15-winter window, so a forced
# swing inside a window would raise AR(1). Sections 42A-B redo the AR(1)
# four ways:
#   base      full-record linear detrend, window mean removed (Figs. 2 and 4)
#   win.dt    each 15-winter window detrended on its own straight line
#   forced    minus a forced-SST estimate, with no other detrending: the
#             unweighted mean of the 20 CMIP6 historical + SSP2-4.5 runs
#             (Section 23, one member per model)
#   forced.b  minus beta x that estimate, beta the OLS slope of the observed
#             winter series on it over 1951-2026, in case models get the
#             size of the forced signal wrong (Klavans et al. 2025)
# Both alternatives lower AR(1) on average: a short window loses a degree of
# freedom to its own trend line, and the forced estimate carries some
# residual model noise. s42.bias gives the expected values for stationary
# AR(1) series, so a uniform shift is not read as a change in pattern.
# Region series: Fig. 2's ERA5 polygon means, Nov-Mar, winters 1951-2026.
# For each variant: r with base; r with AL SD (Fig. 4; p from 9999
# permutations of the winter AL series, as Section 34); and the trend over
# windows ending 2008-2025, Section 33's span, with a Monte Carlo p from
# 9999 stationary AR(1) surrogates processed the same way (as Section 33).
# Requires Sections 21, 23 and 25 (the standard workspace).

s42.w    <- 15
s42.cols <- c(base = "black", win.dt = "#009E73", forced = "#CC79A7", forced.b = "#E69F00")
s42.labs <- c(base     = "As in Figs. 2 and 4 (full-record detrend)",
              win.dt   = "Each window detrended",
              forced   = "CMIP6 forced estimate removed",
              forced.b = "Forced estimate x beta removed")

# Lag-1 autocorrelation of a window after removing its own straight line
ar1_dt <- function(v) {
  r <- residuals(lm(v ~ seq_along(v)))
  sum(r[-1] * r[-length(r)]) / sum(r^2)
}
# The same for every row of a cells x winters matrix (vectorized)
roll_ar1_rows_dt <- function(m, width = 15) {
  nw <- ncol(m) - width + 1
  out <- matrix(NA_real_, nrow(m), nw)
  tt <- seq_len(width) - (width + 1) / 2
  for (j in seq_len(nw)) {
    w <- m[, j:(j + width - 1), drop = FALSE]
    w <- w - rowMeans(w)
    w <- w - outer(as.vector(w %*% tt) / sum(tt^2), tt)
    out[, j] <- rowSums(w[, -width, drop = FALSE] * w[, -1, drop = FALSE]) / rowSums(w^2)
  }
  out
}

# --- Forced estimate for the two regions ---------------------------------------
s42.forced <- cmip6.monthly %>%
  filter(experiment == "hist_ssp245", month %in% c(11, 12, 1, 2, 3)) %>%
  mutate(year = ifelse(month %in% c(11, 12), year + 1L, year)) %>%
  pivot_longer(c(GOA, EBS), names_to = "region", values_to = "sst") %>%
  group_by(model, region, year) %>% filter(n() == 5) %>%
  summarise(sst = mean(sst), .groups = "drop") %>%
  group_by(region, year) %>%
  summarise(forced = mean(sst), n.models = n(), .groups = "drop")
stopifnot(all(s42.forced$n.models[s42.forced$year %in% fig2.winter$year] == 20))

# --- AR(1) four ways ---------------------------------------------------------
s42.reg <- bind_rows(lapply(c("GOA", "EBS"), function(r) {
  y <- fig2.winter[[r]]
  f <- with(filter(s42.forced, region == r), forced[match(fig2.winter$year, year)])
  stopifnot(!anyNA(y), !anyNA(f))
  b <- unname(coef(lm(y ~ f))[2])
  data.frame(region = r, year = fig2.winter$year, beta = b,
             base     = roll_ar1_right(detrend_lin(y), s42.w),
             win.dt   = roll_right(y, s42.w, ar1_dt),
             forced   = roll_ar1_right(y - f, s42.w),
             forced.b = roll_ar1_right(y - b * f, s42.w))
}))
# base must reproduce Figs. 2/4
s42.chk <- s42.reg %>% inner_join(
  pivot_longer(select(fig4.dat, year, GOA = GOA.ar1, EBS = EBS.ar1), c(GOA, EBS),
               names_to = "region", values_to = "fig4"), by = c("region", "year"))
stopifnot(max(abs(s42.chk$base - s42.chk$fig4)) < 1e-12)

# --- Expected AR(1) for stationary series under each estimator -----------------
set.seed(421)
s42.bias <- bind_rows(lapply(c(0, 0.3, 0.6), function(phi) {
  S <- matrix(rnorm(20000 * s42.w), 20000)
  S[, 1] <- S[, 1] / sqrt(1 - phi^2)
  for (t in 2:s42.w) S[, t] <- phi * S[, t - 1] + S[, t]
  data.frame(phi = phi, mean.ar1.window.mean = mean(roll_ar1_rows(S, s42.w)),
             mean.ar1.window.detrended = mean(roll_ar1_rows_dt(S, s42.w)))
}))
message("Mean 15-winter AR(1) estimate for stationary AR(1) series:")
print(round(s42.bias, 3))

# --- Statistics ---------------------------------------------------------------
s42.vars <- names(s42.cols)
s42.ends <- 2008:2025                                     # Section 33's window ends
s42_perm <- function(ends, B = 9999, seed = 34) {        # as Section 34's nm_perm_sd
  al.w <- fig4.al$SLP[match((min(ends) - (s42.w - 1)):max(ends), fig4.al$year)]
  stopifnot(!anyNA(al.w))
  set.seed(seed)
  list(obs  = roll_sd(al.w, width = s42.w)[-(1:(s42.w - 1))],
       perm = replicate(B, roll_sd(sample(al.w), width = s42.w)[-(1:(s42.w - 1))]))
}
# Trend per decade over the window ends, and its Monte Carlo p: stationary
# AR(1) surrogates (lag-1 of the 1994-2025 winters) processed like the variant
s42_trend <- function(y, v, x, r, B = 9999, seed = 42) {
  yrs <- (min(s42.ends) - s42.w + 1):max(s42.ends)
  z   <- with(fig2.winter, get(r)[match(yrs, year)])
  if (v == "forced" || v == "forced.b") {
    f <- with(filter(s42.forced, region == r), forced[match(yrs, year)])
    z <- z - (if (v == "forced.b") s42.reg$beta[s42.reg$region == r][1] else 1) * f
  } else z <- detrend_lin(z)
  zc  <- z - mean(z)
  phi <- min(max(sum(zc[-1] * zc[-length(zc)]) / sum(zc^2), -0.95), 0.95)
  b <- coef(lm(y ~ x))[2]
  set.seed(seed)
  S <- matrix(rnorm(B * length(yrs)), B)
  S[, 1] <- S[, 1] / sqrt(1 - phi^2)
  for (t in 2:length(yrs)) S[, t] <- phi * S[, t - 1] + S[, t]
  R <- if (v == "win.dt") roll_ar1_rows_dt(S, s42.w) else
       roll_ar1_rows(if (v == "base") detrend_rows(S) else S, s42.w)
  xc <- x - mean(x)
  bs <- as.vector((R - rowMeans(R)) %*% xc) / sum(xc^2)
  c(trend = unname(b), p = (1 + sum(abs(bs) >= abs(b))) / (1 + B))
}
s42.long <- s42.reg %>%
  pivot_longer(all_of(s42.vars), names_to = "variant", values_to = "ar1") %>%
  filter(!is.na(ar1)) %>%
  left_join(select(fig4.al, year, AL.sd), by = "year")
s42.perm <- s42_perm(sort(unique(s42.long$year)))
s42.stats <- s42.long %>%
  group_by(region, variant) %>% arrange(year, .by_group = TRUE) %>%
  group_modify(function(d, k) {
    base <- filter(s42.long, region == k$region, variant == "base")$ar1
    r.al <- cor(d$ar1, s42.perm$obs)
    tr   <- s42_trend(d$ar1[d$year %in% s42.ends], k$variant,
                      (s42.ends - min(s42.ends)) / 10, k$region)
    data.frame(beta = d$beta[1], r.with.base = cor(d$ar1, base),
               mean.ar1 = mean(d$ar1), min.ar1 = min(d$ar1),
               min.year = d$year[which.min(d$ar1)],
               min.2000s = min(d$ar1[d$year %in% 2000:2015]),
               last = d$ar1[d$year == max(d$year)],
               rise.from.2000s.min = d$ar1[d$year == max(d$year)] - min(d$ar1[d$year %in% 2000:2015]),
               r.AL.sd = r.al,
               p.AL.sd = (1 + sum(abs(cor(d$ar1, s42.perm$perm)) >= abs(r.al))) /
                 (1 + ncol(s42.perm$perm)),
               trend.2008.2025 = tr[["trend"]], p.trend = tr[["p"]])
  }) %>% ungroup() %>%
  mutate(variant = factor(variant, levels = s42.vars)) %>% arrange(region, variant)
message(sprintf("Region AR(1) four ways (windows ending %d-%d; trend per decade over 2008-2025):",
                min(s42.long$year), max(s42.long$year)))
print(as.data.frame(mutate(s42.stats, across(where(is.double), ~ round(.x, 3)))))
write.csv(s42.stats, "./Output/AR1_detrending_variants_GOA_EBS_stats.csv", row.names = FALSE)
write.csv(s42.reg, "./Output/AR1_detrending_variants_GOA_EBS_series.csv", row.names = FALSE)

# --- Figure: the four series per region --------------------------------------------
p.s42a <- s42.long %>%
  mutate(region = factor(region, levels = c("GOA", "EBS"),
                         labels = c("Gulf of Alaska", "Eastern Bering Sea")),
         variant = factor(variant, levels = s42.vars)) %>%
  ggplot(aes(year, ar1, colour = variant, linetype = variant)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_line(linewidth = 0.5) +
  facet_wrap(~ region, ncol = 1) +
  scale_colour_manual(values = s42.cols, labels = s42.labs, name = NULL) +
  scale_linetype_manual(values = c(base = "solid", win.dt = "longdash",
                                   forced = "dashed", forced.b = "dotdash"),
                        labels = s42.labs, name = NULL) +
  scale_x_continuous(expand = expansion(mult = 0.01)) +
  labs(x = "Last winter of 15-winter window", y = "Winter SST AR(1)") +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) +
  theme_grl() +
  theme(legend.position = "bottom", legend.key.width = unit(8, "mm"),
        legend.key.height = unit(3.5, "mm"), legend.margin = margin(0, 0, 0, 0))
ggsave("./Figures/AR1_detrending_variants_GOA_EBS.png", plot = p.s42a,
       width = grl.width.single * 1.35, height = 4.4, dpi = 400, bg = "white")
message("Saved: Figures/AR1_detrending_variants_GOA_EBS.png")

# ============================================================
# SECTION 42B: FOLLOW-UP TESTS 2 — WITHIN-WINDOW DETRENDING AND FORCED-SST
#              REMOVAL: CELLWISE AR(1) TRENDS, OBSERVATIONS AND MOM6
# ============================================================
# Section 33's maps (per-cell OLS trend of the 15-yr rolling AR(1) over
# windows ending 2008-2025, Monte Carlo p from 4999 stationary AR(1)
# surrogates, BH FDR per map) redone with Section 42A's three alternatives:
#   win.dt    Section 33's winter series, each window detrended
#   forced    the winter anomalies (Section 32's months, climatology and
#             complete winters) minus the CMIP6 forced estimate, with no
#             linear detrend
#   forced.b  minus beta x the forced estimate
# Forced estimate: the unweighted mean of the 20 CMIP6 historical + SSP2-4.5
# runs on their common 1-deg grid (at least 10 models per box; boxes that
# are land in the models take the mean of their nearest filled neighbours).
# Each obs or MOM6 cell takes its 1-deg box's forced series. beta is fitted
# per 1-deg box: ERA5 winter SST averaged over the box, regressed on the
# box's forced winter series, 1951-2026; MOM6 uses the same beta map, since
# the hindcast is forced by ERA5. Windows with no AR(1) in Section 33
# (constant SST under sea ice) stay excluded, so the forced series cannot
# create an AR(1) where the ocean had none. Surrogates are processed like
# each variant: within-window detrended for win.dt, not detrended for the
# forced variants. Base is Section 33's cached result.
# Requires Sections 32 and 33 (and their prerequisites) and 42A.

s42b.cache  <- "./Data/MOM6_NEP/obs_vs_mom6_AR1_trend_variants_mc.rds"   # gitignored
s42b.fcache <- "./Data/CMIP6/cmip6_mmm_tos_1deg_1950_2026.rds"           # gitignored

# --- CMIP6 multi-model mean SST, 1-deg, Jan 1950 - Dec 2026 ------------------------
if (file.exists(s42b.fcache)) {
  s42b.mmm <- readRDS(s42b.fcache)
} else {
  s42b.mmm <- local({
    files <- list.files(file.path(cmip6.dir, "ssp245"), pattern = "_245\\.nc$", full.names = TRUE)
    t1 <- (1950 - 1850) * 12 + 1; nt <- (2026 - 1950 + 1) * 12
    tot <- cnt <- NULL
    for (f in files) {
      nc <- nc_open(f)
      j  <- match("hist_ssp245", ncvar_get(nc, "experiment")); stopifnot(!is.na(j))
      lon <- as.vector(ncvar_get(nc, "lon")); lat <- as.vector(ncvar_get(nc, "lat"))
      dts <- as.Date(ncvar_get(nc, "time"), origin = "1970-01-01")
      stopifnot(format(dts[t1], "%Y-%m") == "1950-01", format(dts[t1 + nt - 1], "%Y-%m") == "2026-12")
      x <- ncvar_get(nc, "tos", start = c(j, 1, 1, t1), count = c(1, -1, -1, nt))
      nc_close(nc)
      if (max(x, na.rm = TRUE) > 200) x <- x - 273.15
      x <- matrix(x, nrow = length(lon) * length(lat))     # lon fastest
      if (is.null(tot)) { tot <- cnt <- matrix(0, nrow(x), ncol(x)) }
      ok <- !is.na(x); x[!ok] <- 0
      tot <- tot + x; cnt <- cnt + ok
    }
    m <- tot / cnt; m[cnt < 10] <- NA
    list(lon = lon, lat = lat, n.models = length(files),
         dates = seq(as.Date("1950-01-01"), by = "month", length.out = nt), m = m)
  })
  saveRDS(s42b.mmm, s42b.fcache, compress = "xz")
  message("Saved: ", s42b.fcache)
}
stopifnot(s42b.mmm$n.models == 20)

# Fill NA rows of a (lon-fastest) 1-deg field from their filled neighbours
s42b_fill <- function(X, nlon, nlat, max.iter = 20) {
  X <- as.matrix(X)
  for (it in seq_len(max.iter)) {
    na <- which(is.na(X[, 1])); if (!length(na)) break
    i <- (na - 1) %% nlon + 1; j <- (na - 1) %/% nlon + 1
    new <- t(sapply(seq_along(na), function(q) {
      nb <- expand.grid(di = -1:1, dj = -1:1)
      ii <- i[q] + nb$di; jj <- j[q] + nb$dj
      k  <- ii[ii >= 1 & ii <= nlon & jj >= 1 & jj <= nlat] +
            (jj[ii >= 1 & ii <= nlon & jj >= 1 & jj <= nlat] - 1) * nlon
      k  <- k[!is.na(X[k, 1])]
      if (length(k)) colMeans(X[k, , drop = FALSE]) else rep(NA_real_, ncol(X))
    }))
    X[na, ] <- if (ncol(X) == 1) t(new) else new
  }
  X
}
s42b.nlon <- length(s42b.mmm$lon); s42b.nlat <- length(s42b.mmm$lat)
s42b_box <- function(lon, lat)   # each cell's 1-deg box (row of the forced fields)
  match(floor(lon) + 0.5, s42b.mmm$lon) + (match(floor(lat) + 0.5, s42b.mmm$lat) - 1) * s42b.nlon

# Forced winter anomalies 1994-2025, as Section 32: monthly anomalies from the
# Jan 1993 - Dec 2025 climatology, Nov-Mar means (no detrend)
s42b.Fw <- local({
  d  <- s42b.mmm$dates; in.p <- d >= cmp.period[1] & d <= cmp.period[2]
  m  <- s42b.mmm$m[, in.p]; d <- d[in.p]; mo <- as.integer(format(d, "%m"))
  for (k in 1:12) { j <- mo == k; m[, j] <- m[, j] - rowMeans(m[, j, drop = FALSE]) }
  A <- winter_matrix(d, c(11, 12, 1, 2, 3), function(y, mm) ifelse(mm %in% c(11, 12), y + 1L, y))
  stopifnot(identical(as.integer(colnames(A)), cmp.win))
  s42b_fill(m %*% A, s42b.nlon, s42b.nlat)
})
# Forced winter means 1951-2026, for beta
s42b.Flong <- local({
  A <- winter_matrix(s42b.mmm$dates, c(11, 12, 1, 2, 3),
                     function(y, mm) ifelse(mm %in% c(11, 12), y + 1L, y))
  A <- A[, as.integer(colnames(A)) %in% 1951:2026]
  stopifnot(ncol(A) == 76)
  s42b_fill(s42b.mmm$m %*% A, s42b.nlon, s42b.nlat)
})

# Winter means of the monthly anomalies, as cmp_winter() but without the
# linear detrend
s42b_winter_nd <- function(m, dates) {
  in.p <- dates >= cmp.period[1] & dates <= cmp.period[2]
  m <- m[, in.p, drop = FALSE]; dates <- dates[in.p]
  ok <- rowSums(is.na(m)) == 0
  m  <- m[ok, , drop = FALSE]
  mo <- as.integer(format(dates, "%m"))
  for (k in 1:12) { j <- mo == k; m[, j] <- m[, j] - rowMeans(m[, j, drop = FALSE]) }
  A <- winter_matrix(dates, c(11, 12, 1, 2, 3), function(y, mm) ifelse(mm %in% c(11, 12), y + 1L, y))
  list(W = m %*% A, ok = ok)
}

# Trend in rolling AR(1) and its Monte Carlo p for an AR(1) estimator
# `ar1fun`, surrogates passed through `pre` first (Section 33's trd_mc
# generalized); M = windows allowed (Section 33's)
s42b_mc <- function(W, x, ar1fun, M, pre = identity, B = 4999,
                    cores = max(1, parallel::detectCores() - 2)) {
  R <- ar1fun(W); M <- M & is.finite(R)
  b <- trd_slope(R, x, M)
  phi <- pmin(pmax(roll_ar1_rows(W, ncol(W))[, 1], -0.95), 0.95)
  phi[!is.finite(phi)] <- 0
  reps <- split(seq_len(B), cut(seq_len(B), cores, labels = FALSE))
  ex <- Reduce(`+`, parallel::mclapply(reps, function(r) {
    n <- numeric(nrow(W))
    for (k in r) {
      S <- matrix(rnorm(length(W)), nrow(W))
      S[, 1] <- S[, 1] / sqrt(1 - phi^2)
      for (t in 2:ncol(W)) S[, t] <- phi * S[, t - 1] + S[, t]
      n <- n + (abs(trd_slope(ar1fun(pre(S)), x, M)) >= abs(b))
    }
    n
  }, mc.cores = cores, mc.set.seed = TRUE))
  data.frame(beta = b, pval = (ex + 1) / (B + 1))
}

if (file.exists(s42b.cache)) {
  message("Loading cached AR(1) trend variants: ", s42b.cache)
  s42b <- readRDS(s42b.cache)
} else {
  t0 <- Sys.time()
  old.rng <- RNGkind("L'Ecuyer-CMRG")[1]; set.seed(4242)
  # beta per 1-deg box from ERA5 1951-2026
  s42b.beta <- local({
    inp <- cmp_input("obs", "sst.ar1.trend")
    d   <- inp$lon >= 160 & inp$lon <= 250 & inp$lat >= 20 & inp$lat <= 66
    m   <- inp$m[d, , drop = FALSE]; ok <- rowSums(is.na(m)) == 0
    A   <- winter_matrix(inp$dates, c(11, 12, 1, 2, 3),
                         function(y, mm) ifelse(mm %in% c(11, 12), y + 1L, y))
    A   <- A[, as.integer(colnames(A)) %in% 1951:2026]; stopifnot(ncol(A) == 76)
    Y   <- rowsum(m[ok, ] %*% A, s42b_box(inp$lon[d][ok], inp$lat[d][ok])) /
           as.vector(table(s42b_box(inp$lon[d][ok], inp$lat[d][ok])))
    k   <- as.integer(rownames(Y))
    Fk  <- s42b.Flong[k, , drop = FALSE]
    Yc  <- Y - rowMeans(Y); Fc <- Fk - rowMeans(Fk)
    b   <- rep(NA_real_, nrow(s42b.Flong)); b[k] <- rowSums(Yc * Fc) / rowSums(Fc^2)
    b   <- s42b_fill(b, s42b.nlon, s42b.nlat)[, 1]
    b[is.na(b)] <- 1
    rm(inp, m); gc()
    b
  })
  s42b <- list(beta.map = data.frame(lon = rep(s42b.mmm$lon, s42b.nlat),
                                     lat = rep(s42b.mmm$lat, each = s42b.nlon),
                                     beta = s42b.beta),
               trend = NULL)
  for (src in c("obs", "mom6")) {
    inp <- cmp_input(src, "sst.ar1.trend")
    d   <- inp$lon >= 160 & inp$lon <= 250 & inp$lat >= 20 & inp$lat <= 66
    m   <- inp$m[d, , drop = FALSE]; lon <- inp$lon[d]; lat <- inp$lat[d]; dts <- inp$dates
    rm(inp); gc()
    w0 <- cmp_winter(m, dts); wn <- s42b_winter_nd(m, dts)
    stopifnot(identical(w0$ok, wn$ok))
    rm(m); gc()
    lon <- lon[w0$ok]; lat <- lat[w0$ok]
    M0  <- is.finite(roll_ar1_rows(w0$W))
    k   <- s42b_box(lon, lat); stopifnot(!anyNA(k))
    Fw  <- s42b.Fw[k, , drop = FALSE]; bt <- s42b.beta[k]
    runs <- list(win.dt   = list(W = w0$W,           f = roll_ar1_rows_dt),
                 forced   = list(W = wn$W - Fw,      f = roll_ar1_rows),
                 forced.b = list(W = wn$W - bt * Fw, f = roll_ar1_rows))
    for (v in names(runs)) {
      res <- s42b_mc(runs[[v]]$W, trd.x, runs[[v]]$f, M0)
      s42b$trend <- bind_rows(s42b$trend,
                              data.frame(source = src, variant = v, lon = lon, lat = lat, res))
      message(sprintf("  %s %s: %d cells (%.1f min)", src, v, sum(!is.na(res$beta)),
                      as.numeric(Sys.time() - t0, units = "mins")))
    }
    rm(w0, wn, Fw, runs); gc()
  }
  RNGkind(old.rng)
  s42b$trend <- filter(s42b$trend, !is.na(beta))
  saveRDS(s42b, s42b.cache, compress = "xz")
  message(sprintf("Saved: %s (%.1f min)", s42b.cache, as.numeric(Sys.time() - t0, units = "mins")))
}

# --- Combine with Section 33's base and summarise -------------------------------------
s42b.all <- bind_rows(
  trd.reg %>% filter(var == "sst.ar1.trend") %>%
    transmute(source, variant = "base", lon, lat, beta, pval),
  s42b$trend) %>%
  group_by(source, variant) %>%
  mutate(qval = p.adjust(pval, method = "BH")) %>% ungroup() %>%
  mutate(variant = factor(variant, levels = s42.vars))

s42b_grid <- function(src, v)
  s42b.all %>% filter(source == src, variant == v) %>%
    mutate(lon = round(lon / 0.5) * 0.5, lat = round(lat / 0.5) * 0.5) %>%
    group_by(lon, lat) %>%
    summarise(beta = mean(beta), qval = mean(qval), .groups = "drop") %>%
    complete(lon = seq(160, 250, by = 0.5), lat = seq(20, 66, by = 0.5))
s42b_r <- function(g1, g2) {
  j <- inner_join(g1, g2, by = c("lon", "lat")) %>% filter(!is.na(beta.x), !is.na(beta.y))
  cor(j$beta.x, j$beta.y)
}
s42b.grids <- expand.grid(source = c("obs", "mom6"), variant = s42.vars, stringsAsFactors = FALSE)
s42b.grids$grid <- lapply(seq_len(nrow(s42b.grids)), function(i)
  s42b_grid(s42b.grids$source[i], s42b.grids$variant[i]))
s42b_g <- function(src, v) s42b.grids$grid[[which(s42b.grids$source == src & s42b.grids$variant == v)]]

s42b.summary <- s42b.all %>% group_by(source, variant) %>%
  summarise(cells = n(), raw.p.05 = sum(pval <= 0.05), fdr.q.05 = sum(qval <= 0.05),
            share.positive = mean(beta > 0), domain.mean.trend = mean(beta),
            GOA.mean.trend = mean(beta[inpoly_vec(lon, lat, goa.poly$lon, goa.poly$lat)]),
            EBS.mean.trend = mean(beta[inpoly_vec(lon, lat, ebs.poly$lon, ebs.poly$lat)]),
            .groups = "drop") %>%
  rowwise() %>%
  mutate(pattern.r.vs.base     = s42b_r(s42b_g(source, as.character(variant)), s42b_g(source, "base")),
         pattern.r.obs.vs.mom6 = s42b_r(s42b_g("obs", as.character(variant)), s42b_g("mom6", as.character(variant)))) %>%
  ungroup() %>% arrange(source, variant)
message("Trends in SST AR(1) per decade (windows ending 2008-2025), four ways:")
print(as.data.frame(mutate(s42b.summary, across(where(is.double), ~ round(.x, 3)))))
message(sprintf("beta (1-deg boxes, ERA5 1951-2026) in the obs domain: median %.2f, IQR %.2f-%.2f",
                median(s42b$beta.map$beta[s42b$beta.map$lon >= 160 & s42b$beta.map$lat >= 20]),
                quantile(s42b$beta.map$beta[s42b$beta.map$lon >= 160 & s42b$beta.map$lat >= 20], 0.25),
                quantile(s42b$beta.map$beta[s42b$beta.map$lon >= 160 & s42b$beta.map$lat >= 20], 0.75)))
write.csv(s42b.summary, "./Output/obs_vs_mom6_AR1_trend_variants_summary.csv", row.names = FALSE)

# --- Figure: rows = variants, columns = obs and MOM6 -----------------------------------
s42b.lim  <- max(abs(s42b.all$beta))
s42b.rows <- c(base = "As in\nSection 33", win.dt = "Each window\ndetrended",
               forced = "Forced estimate\nremoved", forced.b = "Forced x beta\nremoved")
s42b_map <- function(src, v, tag)
  ps_regression_map(s42b_g(src, v), fill.name = expression("Trend in SST AR(1) per decade"),
                    col.lim = s42b.lim, label.size = 6 / .pt) +
    labs(tag = tag) + theme(plot.tag = element_text(size = 9, face = "bold"))
# All four rows are drawn without a legend so the maps are the same size; the
# colour bar (shared limits) is taken from one map and given its own strip.
s42b_row <- function(v, tags)
  (cmp_text(s42b.rows[[v]], rot = 90, size = 8) | s42b_map("obs", v, tags[1]) | s42b_map("mom6", v, tags[2])) +
  plot_layout(widths = c(0.12, 1, 1)) & theme(legend.position = "none")
s42b.leg.g <- ggplotGrob(s42b_map("obs", "base", NULL) +
                           theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0)))
s42b.leg <- s42b.leg.g$grobs[[which(s42b.leg.g$layout$name == "guide-box-bottom")]]
p.s42b <- wrap_elements(full = cmp.header) /
  wrap_elements(full = s42b_row("base",     c("(a)", "(b)"))) /
  wrap_elements(full = s42b_row("win.dt",   c("(c)", "(d)"))) /
  wrap_elements(full = s42b_row("forced",   c("(e)", "(f)"))) /
  wrap_elements(full = s42b_row("forced.b", c("(g)", "(h)"))) /
  wrap_elements(full = s42b.leg) +
  plot_layout(heights = c(0.25, rep(cmp.map.h, 4), 0.45))
ggsave("./Figures/Obs_vs_MOM6_AR1_trends_detrending_variants.png", plot = p.s42b,
       width = grl.width.full, height = 0.25 + 4 * cmp.map.h + 0.45, dpi = 400, bg = "white")
message("Saved: Figures/Obs_vs_MOM6_AR1_trends_detrending_variants.png")

# ============================================================
# SECTION 42C: FOLLOW-UP TESTS 3 — PACIFIC LIM WITHOUT TROPICAL COUPLING
# ============================================================
# Does tropical coupling explain the GOA/EBS AR(1) pattern? A linear inverse
# model (LIM; Penland & Sardeshmukh 1995), dx/dt = Lx + noise, is fitted to
# ERA5 SST in two blocks -- tropical Pacific (T) and North Pacific (N) --
# and the part of the North Pacific that the tropics drive through L is
# removed (after Zhao et al. 2021). SST only; sea surface height is left out
# for now, as asked.
#   Data: ERA5 monthly SST Jan 1950 - Mar 2026 averaged to 2-deg boxes
#     (>= 25% ocean). Tropics 20S-20N, 120E-70W, Caribbean and Gulf of
#     Mexico boxes dropped; North Pacific 20-66N, 110-250E (Section 2's
#     file). Monthly anomalies (1950-2026 climatology), linear detrend per
#     box, 3-month running mean (partial at the ends).
#   State: leading nT tropical and nN North Pacific PCs (EOFs of each block,
#     sqrt(cos lat) weights); main truncation nT = 10, nN = 20, with
#     (8, 15) and (15, 25) as checks.
#   L = log(C(tau0) C(0)^-1) / tau0 with tau0 = 3 months; s42c.tau tests how
#     stable L's least-damped modes are for tau0 = 1-12 months.
#   Tropically driven North Pacific: y solves dy/dt = L_NN y + L_NT x_T(t),
#     driven by the observed tropical PCs from y = 0 in Feb 1950 (monthly
#     steps, forcing held constant over each month). It includes North
#     Pacific influence that returned through the tropics.
#   GOA/EBS: each region's monthly anomaly (Fig. 2's polygon means,
#     detrended, same smoothing) is regressed on the nN PCs (no intercept);
#     its tropically driven part is that fit applied to y. The no-tropics
#     series is the region's monthly anomaly minus this part; both are then
#     Nov-Mar means, winters 1951-2026, through Section 42A's base AR(1).
#     Because the LIM's tropical part can carry more variance than the
#     region actually shows (in the EBS it is nearly as large as the
#     observed series but correlates with it at only ~0.5), a calibrated
#     version removes only beta x the tropical part, beta the OLS slope of the
#     observed winter series on it.
#   Statistics as Section 42A, plus the tropical share of each window's
#     winter SST variance and its r with AL SD.
#   Null: 1000 runs of the fitted LIM (stationary), coupled and with the T-N
#     blocks of L and of the noise covariance zeroed. For the region's
#     EOF-resolved series, the SD of the 62 rolling AR(1) values and their
#     trend over windows ending 2008-2025: does coupling make swings like
#     the observed ones more likely?

s42c.cache <- "./Data/era5_sst_2deg_tropics_np_1950_2026.rds"   # gitignored
s42c.tau0  <- 3
s42c.trunc <- list(main = c(10, 20), small = c(8, 15), large = c(15, 25))

# --- 2-deg box means ---------------------------------------------------------------
s42c_ind <- function(x, edges) {    # boxes x points indicator, [edge_k, edge_k+1)
  k <- findInterval(x, edges); ok <- k >= 1 & k < length(edges)
  M <- matrix(0, length(edges) - 1, length(x)); M[cbind(k[ok], which(ok))] <- 1
  M
}
s42c_coarsen <- function(file, lon.edges, lat.edges, chunk = 60) {
  nc <- nc_open(file); on.exit(nc_close(nc))
  lon <- to360(as.vector(ncvar_get(nc, "longitude"))); lat <- as.vector(ncvar_get(nc, "latitude"))
  li  <- which(lat >= min(lat.edges) & lat < max(lat.edges))
  stopifnot(all(diff(li) == 1))
  Bx  <- s42c_ind(lon, lon.edges); By <- s42c_ind(lat[li], lat.edges)
  tot <- outer(rowSums(Bx), rowSums(By))
  tm  <- as.Date(as.POSIXct(ncvar_get(nc, "valid_time"), origin = "1970-01-01", tz = "UTC"))
  out <- matrix(NA_real_, nrow(Bx) * nrow(By), length(tm))
  for (s in seq(1, length(tm), by = chunk)) {
    n <- min(chunk, length(tm) - s + 1)
    a <- ncvar_get(nc, "sst", start = c(1, min(li), s), count = c(-1, length(li), n),
                   collapse_degen = FALSE)
    for (t in seq_len(n)) {
      z <- a[, , t]; ok <- !is.na(z); z[!ok] <- 0
      den <- Bx %*% (ok * 1) %*% t(By)
      v <- (Bx %*% z %*% t(By)) / den; v[den < 0.25 * tot] <- NA
      out[, s + t - 1] <- as.vector(v)             # lon fastest
    }
  }
  g <- expand.grid(lon = head(lon.edges, -1) + 1, lat = head(lat.edges, -1) + 1)
  list(lon = g$lon, lat = g$lat, dates = tm, sst = out - 273.15)
}
if (file.exists(s42c.cache)) {
  s42c.raw <- readRDS(s42c.cache)
} else {
  t0 <- Sys.time()
  s42c.raw <- list(T = s42c_coarsen("./Data/era5_sst_global60_1950_2026.nc",
                                    seq(120, 290, 2), seq(-20, 20, 2)),
                   N = s42c_coarsen("./Data/era5_sst_NP_1950_2026.nc",
                                    seq(110, 250, 2), seq(20, 66, 2)))
  saveRDS(s42c.raw, s42c.cache, compress = "xz")
  message(sprintf("Saved: %s (%.1f min)", s42c.cache, as.numeric(Sys.time() - t0, units = "mins")))
}
stopifnot(identical(s42c.raw$T$dates, s42c.raw$N$dates))
s42c.dates <- s42c.raw$N$dates
s42c.mo    <- as.integer(format(s42c.dates, "%m"))

# Anomalies, linear detrend, 3-month running mean (rows = boxes or series)
s42c_prep <- function(m) {
  for (k in 1:12) { j <- s42c.mo == k; m[, j] <- m[, j] - rowMeans(m[, j, drop = FALSE]) }
  m <- detrend_rows(m)
  n <- ncol(m)
  (m + cbind(m[, 1], m[, -n]) + cbind(m[, -1], m[, n])) / 3 -
    # partial means at the ends: (x1 + x2) / 2 and (x[n-1] + x[n]) / 2
    cbind((m[, 1] - m[, 2]) / 6, matrix(0, nrow(m), n - 2), (m[, n] - m[, n - 1]) / 6)
}
s42c.keepT <- with(s42c.raw$T, !((lon > 276 & lat > 8) | (lon > 268 & lat > 14) | (lon > 262 & lat > 17)))
s42c.blocks <- lapply(c(T = "T", N = "N"), function(b) {
  r  <- s42c.raw[[b]]
  ok <- rowSums(is.na(r$sst)) == 0 & (if (b == "T") s42c.keepT else TRUE)
  X  <- s42c_prep(r$sst[ok, , drop = FALSE])
  w  <- sqrt(cos(r$lat[ok] * pi / 180))
  sv <- svd(t(X * w))
  list(lon = r$lon[ok], lat = r$lat[ok], w = w, pcs = sv$u %*% diag(sv$d), eof = sv$v,
       var.frac = sv$d^2 / sum(sv$d^2))
})
message(sprintf("LIM boxes: tropics %d, North Pacific %d", length(s42c.blocks$T$lon), length(s42c.blocks$N$lon)))
message("Cumulative variance, tropics (EOFs 5/8/10/15): ",
        paste(round(cumsum(s42c.blocks$T$var.frac)[c(5, 8, 10, 15)], 3), collapse = " / "),
        "; North Pacific (EOFs 10/15/20/25): ",
        paste(round(cumsum(s42c.blocks$N$var.frac)[c(10, 15, 20, 25)], 3), collapse = " / "))

# Region monthly anomalies (Fig. 2's polygon means), unsmoothed and smoothed
s42c.reg.raw <- local({
  r <- t(as.matrix(fig2.monthly[, c("GOA", "EBS")]))
  stopifnot(identical(fig2.monthly$year * 12L + fig2.monthly$month,
                      as.integer(format(s42c.dates, "%Y")) * 12L + s42c.mo))
  for (k in 1:12) { j <- s42c.mo == k; r[, j] <- r[, j] - rowMeans(r[, j, drop = FALSE]) }
  detrend_rows(r)
})
s42c.reg.sm <- s42c_prep(t(as.matrix(fig2.monthly[, c("GOA", "EBS")])))

# --- LIM -----------------------------------------------------------------------------
s42c_fit <- function(x, tau) {                     # x: dims x time
  n  <- ncol(x)
  C0 <- x %*% t(x) / n
  Ct <- x[, (1 + tau):n] %*% t(x[, 1:(n - tau)]) / (n - tau)
  e  <- eigen(Ct %*% solve(C0))
  L  <- Re(e$vectors %*% diag(log(e$values)) %*% solve(e$vectors)) / tau
  list(L = L, C0 = C0, G.eig = e$values)
}
s42c_expm <- function(A) {                         # matrix exponential via eigenvectors
  e <- eigen(A); Re(e$vectors %*% diag(exp(e$values)) %*% solve(e$vectors))
}
s42c_state <- function(nT, nN) rbind(t(s42c.blocks$T$pcs[, 1:nT]), t(s42c.blocks$N$pcs[, 1:nN]))

# Tau test: e-folding times (months) of the three least-damped modes
s42c.tau <- bind_rows(lapply(1:12, function(tau) {
  f <- s42c_fit(s42c_state(10, 20), tau)
  ev <- eigen(f$L, only.values = TRUE)$values
  data.frame(tau0 = tau, efold1 = -1 / sort(Re(ev), decreasing = TRUE)[1],
             efold2 = -1 / sort(Re(ev), decreasing = TRUE)[2],
             efold3 = -1 / sort(Re(ev), decreasing = TRUE)[3],
             max.re = max(Re(ev)))
}))
message("Tau test (e-folding months of the least-damped LIM modes, nT = 10, nN = 20):")
print(round(s42c.tau, 2))

# Tropically driven North Pacific state and the region series
s42c_run <- function(nT, nN, tau = s42c.tau0) {
  x  <- s42c_state(nT, nN); f <- s42c_fit(x, tau)
  iT <- 1:nT; iN <- nT + 1:nN
  stopifnot(max(Re(eigen(f$L, only.values = TRUE)$values)) < 0)
  LNN <- f$L[iN, iN]; LNT <- f$L[iN, iT]
  Phi <- s42c_expm(LNN); Gam <- solve(LNN, (Phi - diag(nN)) %*% LNT)
  y <- matrix(0, nN, ncol(x))
  for (t in 2:ncol(x)) y[, t] <- Phi %*% y[, t - 1] + Gam %*% x[iT, t - 1]
  XN <- t(x[iN, , drop = FALSE])
  coefs <- lapply(c(GOA = "GOA", EBS = "EBS"), function(r) qr.solve(XN, s42c.reg.sm[r, ]))
  r2 <- sapply(names(coefs), function(r)
    1 - sum((s42c.reg.sm[r, ] - XN %*% coefs[[r]])^2) / sum(s42c.reg.sm[r, ]^2))
  list(fit = f, x = x, y = y, coefs = coefs, r2 = r2, iT = iT, iN = iN,
       trop = sapply(coefs, function(cf) as.vector(t(y) %*% cf)),        # months x regions
       resolved = sapply(coefs, function(cf) as.vector(XN %*% cf)))
}
s42c.runs <- lapply(s42c.trunc, function(k) s42c_run(k[1], k[2]))

# Winter (Nov-Mar) means, winters 1951-2026
s42c.A <- local({
  A <- winter_matrix(s42c.dates, c(11, 12, 1, 2, 3), function(y, mm) ifelse(mm %in% c(11, 12), y + 1L, y))
  A[, as.integer(colnames(A)) %in% fig2.winter$year]
})
stopifnot(identical(as.integer(colnames(s42c.A)), fig2.winter$year))
s42c_win <- function(v) as.vector(v %*% s42c.A)

s42c.series <- bind_rows(lapply(names(s42c.runs), function(tr) {
  rn <- s42c.runs[[tr]]
  bind_rows(lapply(c("GOA", "EBS"), function(r) {
    orig <- s42c_win(s42c.reg.raw[r, ]); trop <- s42c_win(rn$trop[, r])
    # Calibrated: only the part of the LIM's tropical series that projects on
    # the observed winter series (OLS slope, 1951-2026) is removed
    b.cal <- unname(coef(lm(orig ~ trop))[2])
    data.frame(truncation = tr, region = r, year = fig2.winter$year,
               original = orig, tropical = trop, no.tropics = orig - trop,
               beta.cal = b.cal, no.tropics.cal = orig - b.cal * trop,
               resolved = s42c_win(rn$resolved[, r]),
               ar1.original   = roll_ar1_right(detrend_lin(orig), s42.w),
               ar1.no.tropics = roll_ar1_right(detrend_lin(orig - trop), s42.w),
               ar1.no.tropics.cal = roll_ar1_right(detrend_lin(orig - b.cal * trop), s42.w),
               ar1.resolved   = roll_ar1_right(detrend_lin(s42c_win(rn$resolved[, r])), s42.w),
               trop.share     = roll_right(seq_along(orig), s42.w, function(i)
                                  var(trop[i]) / var(orig[i])))
  }))
}))
# The original winter series must match Fig. 2's (anomaly vs raw, detrended)
s42c.chk <- s42c.series %>% filter(truncation == "main") %>%
  inner_join(transmute(s42.reg, region, year, base), by = c("region", "year"))
message(sprintf("LIM-pipeline original AR(1) vs Fig. 2/4: max |diff| %.3f",
                max(abs(s42c.chk$ar1.original - s42c.chk$base), na.rm = TRUE)))

# --- Statistics ------------------------------------------------------------------------
s42c_stats <- function(d, col) {
  d <- filter(d, !is.na(.data[[col]])); y <- d[[col]]
  r.al <- cor(y, s42.perm$obs[match(d$year, sort(unique(s42.long$year)))])
  pm   <- s42.perm$perm[match(d$year, sort(unique(s42.long$year))), , drop = FALSE]
  xs   <- (s42.ends - min(s42.ends)) / 10
  data.frame(mean = mean(y), min.2000s = min(y[d$year %in% 2000:2015]),
             last = y[d$year == max(d$year)],
             r.AL.sd = r.al, p.AL.sd = (1 + sum(abs(cor(y, pm)) >= abs(r.al))) / (1 + ncol(pm)),
             trend.2008.2025 = unname(coef(lm(y[d$year %in% s42.ends] ~ xs))[2]))
}
s42c.stats <- s42c.series %>% group_by(truncation, region) %>%
  group_modify(function(d, k) bind_rows(
    cbind(series = "original",   s42c_stats(d, "ar1.original")),
    cbind(series = "no.tropics", s42c_stats(d, "ar1.no.tropics"),
          r.with.original = cor(d$ar1.no.tropics, d$ar1.original, use = "complete.obs")),
    cbind(series = "no.tropics.cal", s42c_stats(d, "ar1.no.tropics.cal"),
          r.with.original = cor(d$ar1.no.tropics.cal, d$ar1.original, use = "complete.obs")),
    cbind(series = "resolved",   s42c_stats(d, "ar1.resolved")),
    data.frame(series = "winter.variance.explained.by.calibrated.tropical.part",
               mean = 1 - var(d$no.tropics.cal) / var(d$original), beta.cal = d$beta.cal[1]),
    data.frame(series = "tropical.share.of.window.variance",
               mean = mean(d$trop.share, na.rm = TRUE),
               r.AL.sd = cor(d$trop.share[!is.na(d$trop.share)],
                             s42.perm$obs[match(d$year[!is.na(d$trop.share)], sort(unique(s42.long$year)))]),
               p.AL.sd = { ok <- !is.na(d$trop.share)
                 pm <- s42.perm$perm[match(d$year[ok], sort(unique(s42.long$year))), , drop = FALSE]
                 r0 <- cor(d$trop.share[ok], s42.perm$obs[match(d$year[ok], sort(unique(s42.long$year)))])
                 (1 + sum(abs(cor(d$trop.share[ok], pm)) >= abs(r0))) / (1 + ncol(pm)) }),
    data.frame(series = "winter.variance.explained.by.tropical.part",
               mean = 1 - var(d$no.tropics) / var(d$original),
               r.with.original = cor(d$tropical, d$original)),
    data.frame(series = "region.R2.on.N.PCs.monthly",
               mean = s42c.runs[[k$truncation]]$r2[[k$region]]))) %>%
  ungroup()
# Monte Carlo p for the 2008-2025 trends (Section 42A's base surrogates)
s42c.stats$p.trend <- NA_real_
for (i in which(s42c.stats$series %in% c("original", "no.tropics", "no.tropics.cal", "resolved"))) {
  col <- paste0("ar1.", s42c.stats$series[i])
  d <- filter(s42c.series, truncation == s42c.stats$truncation[i], region == s42c.stats$region[i])
  z <- detrend_lin(d[[sub("ar1.", "", col)]][d$year %in% ((min(s42.ends) - s42.w + 1):max(s42.ends))])
  zc <- z - mean(z); phi <- min(max(sum(zc[-1] * zc[-length(zc)]) / sum(zc^2), -0.95), 0.95)
  set.seed(4243)
  S <- matrix(rnorm(9999 * length(z)), 9999); S[, 1] <- S[, 1] / sqrt(1 - phi^2)
  for (t in 2:length(z)) S[, t] <- phi * S[, t - 1] + S[, t]
  R <- roll_ar1_rows(detrend_rows(S), s42.w); xs <- (s42.ends - min(s42.ends)) / 10; xc <- xs - mean(xs)
  bs <- as.vector((R - rowMeans(R)) %*% xc) / sum(xc^2)
  s42c.stats$p.trend[i] <- (1 + sum(abs(bs) >= abs(s42c.stats$trend.2008.2025[i]))) / 10000
}
message("LIM: GOA/EBS winter SST AR(1) with and without the tropically driven part:")
print(as.data.frame(mutate(s42c.stats, across(where(is.double), ~ round(.x, 3)))))
write.csv(s42c.stats, "./Output/LIM_tropical_coupling_AR1_stats.csv", row.names = FALSE)
write.csv(s42c.series, "./Output/LIM_tropical_coupling_AR1_series.csv", row.names = FALSE)
write.csv(s42c.tau, "./Output/LIM_tau_test.csv", row.names = FALSE)

# --- Null: stationary LIM runs, coupled vs decoupled ------------------------------------
s42c_sim <- function(rn, decouple, nrun = 1000, dt = 0.1, spin = 60, seed = 4244) {
  L <- rn$fit$L; C0 <- rn$fit$C0
  Q <- -(L %*% C0 + C0 %*% t(L)); Q <- (Q + t(Q)) / 2
  if (decouple) { L[rn$iN, rn$iT] <- 0; L[rn$iT, rn$iN] <- 0; Q[rn$iN, rn$iT] <- 0; Q[rn$iT, rn$iN] <- 0 }
  e  <- eigen(Q, symmetric = TRUE)
  ev <- pmax(e$values, 0) * sum(e$values) / sum(pmax(e$values, 0))   # Penland & Matrosova
  S  <- e$vectors %*% diag(sqrt(ev))
  nm <- length(s42c.dates); k <- nrow(L)
  set.seed(seed)
  X <- matrix(0, k, nrun); out <- array(NA_real_, c(nm, nrun, 2))
  cf <- cbind(rn$coefs$GOA, rn$coefs$EBS)
  for (m in seq_len(spin + nm)) {
    for (s in seq_len(round(1 / dt)))
      X <- X + (L %*% X) * dt + S %*% matrix(rnorm(k * nrun), k) * sqrt(dt)
    if (m > spin) out[m - spin, , ] <- t(X[rn$iN, ]) %*% cf
  }
  lapply(1:2, function(r) t(out[, , r]) %*% s42c.A)          # runs x winters, per region
}
s42c.null <- local({
  rn <- s42c.runs$main
  sims <- list(coupled = s42c_sim(rn, FALSE), decoupled = s42c_sim(rn, TRUE))
  xs <- (s42.ends - min(s42.ends)) / 10; xc <- xs - mean(xs)
  ends.i <- match(s42.ends, fig2.winter$year) - (s42.w - 1)
  bind_rows(lapply(names(sims), function(sv) bind_rows(lapply(1:2, function(r) {
    R <- roll_ar1_rows(detrend_rows(sims[[sv]][[r]]), s42.w)
    data.frame(null = sv, region = c("GOA", "EBS")[r], run = seq_len(nrow(R)),
               sd.ar1 = apply(R, 1, sd), mean.ar1 = rowMeans(R),
               trend.2008.2025 = as.vector((R[, ends.i] - rowMeans(R[, ends.i])) %*% xc) / sum(xc^2))
  }))))
})
s42c.null.obs <- s42c.series %>% filter(truncation == "main", !is.na(ar1.resolved)) %>%
  group_by(region) %>%
  summarise(sd.ar1 = sd(ar1.resolved), mean.ar1 = mean(ar1.resolved),
            trend.2008.2025 = unname(coef(lm(ar1.resolved[year %in% s42.ends] ~
                                               I((s42.ends - min(s42.ends)) / 10)))[2]), .groups = "drop")
s42c.null.sum <- s42c.null %>% inner_join(s42c.null.obs, by = "region", suffix = c("", ".obs")) %>%
  group_by(null, region) %>%
  summarise(median.sd.ar1 = median(sd.ar1), p.sd.ar1 = mean(sd.ar1 >= first(sd.ar1.obs)),
            obs.sd.ar1 = first(sd.ar1.obs),
            median.mean.ar1 = median(mean.ar1), obs.mean.ar1 = first(mean.ar1.obs),
            p.trend = mean(abs(trend.2008.2025) >= abs(first(trend.2008.2025.obs))),
            obs.trend = first(trend.2008.2025.obs), .groups = "drop")
message("LIM null (1000 stationary runs; EOF-resolved region series):")
print(as.data.frame(mutate(s42c.null.sum, across(where(is.double), ~ round(.x, 3)))))
write.csv(s42c.null.sum, "./Output/LIM_null_coupled_vs_decoupled.csv", row.names = FALSE)

# --- Figure: AR(1) with and without the tropically driven part; LIM null ----------------
s42c.fig <- s42c.series %>%
  filter(!is.na(ar1.original)) %>%
  mutate(region = factor(region, levels = c("GOA", "EBS"),
                         labels = c("Gulf of Alaska", "Eastern Bering Sea")))
s42c.lcol <- c(original = "black", no.tropics = "#CC79A7", no.tropics.cal = "#0072B2")
s42c.lty  <- c(original = "solid", no.tropics = "solid", no.tropics.cal = "longdash")
s42c.llab <- c(original = "Observed (as Figs. 2 and 4)",
               no.tropics = "Tropically driven part removed (LIM 10 + 20 PCs)",
               no.tropics.cal = "Calibrated tropical part removed (OLS-scaled)")
p.s42c.ar1 <- ggplot(s42c.fig, aes(x = year)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_line(data = filter(s42c.fig, truncation != "main"),
            aes(y = ar1.no.tropics, group = truncation), colour = s42c.lcol[["no.tropics"]],
            linewidth = 0.3, linetype = "dotted") +
  geom_line(data = s42c.fig %>% filter(truncation == "main") %>%
              pivot_longer(c(ar1.original, ar1.no.tropics, ar1.no.tropics.cal),
                           names_to = "series", values_to = "ar1") %>%
              mutate(series = factor(sub("^ar1\\.", "", series), levels = names(s42c.lcol))),
            aes(y = ar1, colour = series, linetype = series), linewidth = 0.5) +
  facet_wrap(~ region, ncol = 1) +
  scale_colour_manual(values = s42c.lcol, labels = s42c.llab, name = NULL) +
  scale_linetype_manual(values = s42c.lty, labels = s42c.llab, name = NULL) +
  scale_x_continuous(expand = expansion(mult = 0.01)) +
  labs(x = "Last winter of 15-winter window", y = "Winter SST AR(1)",
       caption = "Dotted: tropics removed with 8 + 15 and 15 + 25 PCs") +
  guides(colour = guide_legend(ncol = 1), linetype = guide_legend(ncol = 1)) +
  theme_grl() +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(3.5, "mm"),
        plot.caption = element_text(size = 6, colour = "grey30"))
s42c.ncol <- c(coupled = "#009E73", decoupled = "#E69F00")
s42c.nlab <- c(coupled = "LIM with tropical coupling", decoupled = "LIM without tropical coupling")
p.s42c.null <- s42c.null %>%
  mutate(region = factor(region, levels = c("GOA", "EBS"),
                         labels = c("Gulf of Alaska", "Eastern Bering Sea"))) %>%
  ggplot(aes(sd.ar1, colour = null)) +
  geom_density(linewidth = 0.5, adjust = 1.2, key_glyph = "path") +
  geom_vline(data = mutate(s42c.null.obs, region = factor(region, levels = c("GOA", "EBS"),
                           labels = c("Gulf of Alaska", "Eastern Bering Sea"))),
             aes(xintercept = sd.ar1), linewidth = 0.4) +
  geom_text(data = s42c.null.sum %>%
              mutate(region = factor(region, levels = c("GOA", "EBS"),
                                     labels = c("Gulf of Alaska", "Eastern Bering Sea"))) %>%
              group_by(region) %>%
              summarise(lab = sprintf("observed: p = %.3f coupled,\n%.3f without coupling",
                                      p.sd.ar1[null == "coupled"], p.sd.ar1[null == "decoupled"]),
                        .groups = "drop"),
            aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = -0.04, vjust = 1.3, size = 6 / .pt) +
  facet_wrap(~ region, ncol = 1) +
  scale_colour_manual(values = s42c.ncol, labels = s42c.nlab, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.35))) +
  labs(x = "SD of 62 rolling AR(1) values\n(EOF-resolved series; line = observed)",
       y = "Density of 1000 runs") +
  guides(colour = guide_legend(ncol = 1)) +
  theme_grl() +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(3.5, "mm"))
p.s42c <- (p.s42c.ar1 | p.s42c.null) + plot_layout(widths = c(1.5, 1)) +
  plot_annotation(tag_levels = "a")
ggsave("./Figures/LIM_tropical_coupling_AR1.png", plot = p.s42c,
       width = grl.width.full, height = 4.4, dpi = 400, bg = "white")
message("Saved: Figures/LIM_tropical_coupling_AR1.png")

# ============================================================
# SECTION 42D: FOLLOW-UP TESTS 4 — PACIFIC LIM WITH SST AND SEA SURFACE HEIGHT
# ============================================================
# Prompt "Next step: Add SSH to the LIM" (2026-12-03). Section 42C's LIM has
# SST only, so it holds no subsurface memory, and its tau test drifts (the
# least-damped e-folding time rises from ~31 months at tau0 = 3 to ~91 at
# tau0 = 12): it underestimates decadal memory, which makes its null too
# narrow and may misplace what the tropics drive. Sea surface height carries
# that memory: equatorial heat content that leads ENSO (recharge), and the
# Rossby-wave and gyre adjustments behind North Pacific decadal persistence
# (Newman et al. 2016; Zhao et al. 2021 used SST and SSH).
#   Data: ORAS5 monthly SSH (downloads.R Section 16), 1-deg boxes combined
#     into Section 42C's 2-deg boxes (weighted by ORAS5 grid points; boxes
#     with < 16 points dropped; same Caribbean mask), Jan 1958 - Mar 2026,
#     ORAS5's span. SST as Section 42C, cut to the same months. Each field:
#     anomalies, linear detrend and 3-month running mean over 1958-2026;
#     EOFs per field and block with sqrt(cos lat) weights.
#   State: T = tropical SST PCs + tropical SSH PCs; N = North Pacific SST PCs
#     + North Pacific SSH PCs. Main truncation (10 + 6, 20 + 10); checks
#     (8 + 4, 15 + 6) and (12 + 8, 25 + 15). The tropically driven part is
#     only defined if L_NN (the North Pacific block on its own) is damped;
#     the first larger check tried, (15 + 10, 25 + 15), has a growing L_NN
#     mode, so s42d_run() stops on that. A sweep of 16 truncations
#     (Output/LIM_SST_SSH_truncation_sweep.csv) shows how the raw and
#     calibrated removals depend on the truncation.
#   An SST-only LIM is refitted on the same months with Section 42C's
#     truncations, so differences come from SSH, not from the shorter record.
#   Otherwise as Section 42C: tau0 = 3; y solves dy/dt = L_NN y + L_NT x_T(t)
#     from y = 0 in Jan 1958; each region's smoothed monthly anomaly is
#     regressed on the North Pacific SST PCs and the fit applied to y's SST
#     part; raw and calibrated removal; Nov-Mar winters 1959-2026 (windows
#     ending 1973-2026); stationary-LIM null of 1000 runs, coupled and
#     decoupled (20-year spin-up).
#   Added: the tau test for both LIMs; each LIM's lag autocorrelation of the
#     region series (cT G(tau) C0 c / cT C0 c, lags 0-36 months) against the
#     observed one, a direct check of the year-to-year memory the LIM can
#     carry; era means (windows ending 2002-2010 and 2016-2026) and the share
#     of the observed rise each removal keeps; ORAS5's switch from the
#     "consolidated" to the "operational" product in Jan 2015 is checked for
#     a step in the domain-mean SSH, also after removing the part of SSH
#     that tracks domain-mean SST (a real warm shift raises both).
# Requires Sections 42A and 42C (and their prerequisites).

s42d.ssh.file <- "./Data/ORAS5/oras5_ssh_pacific_1deg_1958_2026.rds"
stopifnot(file.exists(s42d.ssh.file))
s42d.ssh1 <- readRDS(s42d.ssh.file)
s42d.t <- which(format(s42c.dates, "%Y%m") >= "195801" & format(s42c.dates, "%Y%m") <= "202603")
stopifnot(identical(as.character(s42d.ssh1$ym), format(s42c.dates[s42d.t], "%Y%m")))
s42d.dates <- s42c.dates[s42d.t]
s42d.mo    <- s42c.mo[s42d.t]

# 1-deg SSH boxes -> Section 42C's 2-deg boxes (same centres), weighted by grid points
s42d_coarsen <- function(x, lon.edges, lat.edges, min.n = 16) {
  bx <- findInterval(x$lon, lon.edges); by <- findInterval(x$lat, lat.edges)
  ok <- bx >= 1 & bx < length(lon.edges) & by >= 1 & by < length(lat.edges) &
    x$n > 0 & rowSums(is.na(x$ssh)) == 0
  id <- bx[ok] + (by[ok] - 1L) * (length(lon.edges) - 1L)
  sm <- rowsum(x$ssh[ok, , drop = FALSE] * x$n[ok], id); nw <- rowsum(x$n[ok], id)[, 1]
  g  <- expand.grid(lon = head(lon.edges, -1) + 1, lat = head(lat.edges, -1) + 1)
  out <- matrix(NA_real_, nrow(g), ncol(x$ssh)); k <- nw >= min.n
  out[as.integer(rownames(sm))[k], ] <- sm[k, , drop = FALSE] / nw[k]
  list(lon = g$lon, lat = g$lat, v = out)
}
s42d.raw <- local({
  sT <- s42d_coarsen(s42d.ssh1, seq(120, 290, 2), seq(-20, 20, 2))
  sN <- s42d_coarsen(s42d.ssh1, seq(110, 250, 2), seq(20, 66, 2))
  stopifnot(identical(sT$lon, s42c.raw$T$lon), identical(sT$lat, s42c.raw$T$lat),
            identical(sN$lon, s42c.raw$N$lon), identical(sN$lat, s42c.raw$N$lat))
  list(T = list(lon = sT$lon, lat = sT$lat, sst = s42c.raw$T$sst[, s42d.t], ssh = sT$v),
       N = list(lon = sN$lon, lat = sN$lat, sst = s42c.raw$N$sst[, s42d.t], ssh = sN$v))
})

# Anomalies, linear detrend, 3-month running mean over 1958-2026 (as s42c_prep)
s42d_prep <- function(m) {
  for (k in 1:12) { j <- s42d.mo == k; m[, j] <- m[, j] - rowMeans(m[, j, drop = FALSE]) }
  m <- detrend_rows(m); n <- ncol(m)
  (m + cbind(m[, 1], m[, -n]) + cbind(m[, -1], m[, n])) / 3 -
    cbind((m[, 1] - m[, 2]) / 6, matrix(0, nrow(m), n - 2), (m[, n] - m[, n - 1]) / 6)
}
s42d.blocks <- list()
for (b in c("T", "N")) for (v in c("sst", "ssh")) {
  r  <- s42d.raw[[b]]; m <- r[[v]]
  ok <- rowSums(is.na(m)) == 0 & (if (b == "T") s42c.keepT else TRUE)
  X  <- s42d_prep(m[ok, , drop = FALSE]); w <- sqrt(cos(r$lat[ok] * pi / 180))
  sv <- svd(t(X * w), nu = 30, nv = 30)
  s42d.blocks[[paste(b, v, sep = ".")]] <-
    list(lon = r$lon[ok], lat = r$lat[ok], w = w, pcs = sv$u %*% diag(sv$d[1:30]), eof = sv$v,
         var.frac = sv$d^2 / sum(sv$d^2))
}
for (nm in names(s42d.blocks))
  message(sprintf("LIM %s: %d boxes; cumulative variance of EOFs 4/6/10/15/20/25: %s", nm,
                  length(s42d.blocks[[nm]]$lon),
                  paste(round(cumsum(s42d.blocks[[nm]]$var.frac)[c(4, 6, 10, 15, 20, 25)], 3), collapse = " / ")))

# ORAS5 product switch (consolidated -> operational, Jan 2015): step in the
# area-weighted mean anomaly? 3-year mean after minus 3-year mean before
# each January 1961-2023 (annual means detrended); share of steps at least
# as large as 2015's. For SSH, SST and SSH with its SST-related part removed
# (OLS on domain-mean SST): a step only in the last would point to the product.
s42d.join <- local({
  yr <- as.integer(format(s42d.dates, "%Y"))
  ann_mean <- function(m, lat) {
    ok <- rowSums(is.na(m)) == 0; m <- m[ok, ]; w <- cos(lat[ok] * pi / 180)
    for (k in 1:12) { j <- s42d.mo == k; m[, j] <- m[, j] - rowMeans(m[, j, drop = FALSE]) }
    ann <- tapply(as.vector(colSums(m * w) / sum(w)), yr, mean)[as.character(1958:2025)]
    setNames(residuals(lm(ann ~ I(1958:2025))), 1958:2025)
  }
  step <- function(ann) {
    d3 <- setNames(sapply(1961:2023, function(y) mean(ann[as.character(y:(y + 2))]) -
                            mean(ann[as.character((y - 3):(y - 1))])), 1961:2023)
    c(step.2015 = d3[["2015"]], sd.steps = sd(d3), share.as.large = mean(abs(d3) >= abs(d3[["2015"]])))
  }
  bind_rows(lapply(c("T", "N"), function(b) {
    r <- s42d.raw[[b]]; a.ssh <- ann_mean(r$ssh, r$lat); a.sst <- ann_mean(r$sst, r$lat)
    s <- rbind(ssh.cm = step(a.ssh) * c(100, 100, 1), sst.C = step(a.sst),
               ssh.resid.cm = step(setNames(residuals(lm(a.ssh ~ a.sst)), names(a.ssh))) * c(100, 100, 1))
    data.frame(block = b, field = rownames(s), s, r.ssh.sst = cor(a.ssh, a.sst), row.names = NULL)
  }))
})
message("ORAS5 SSH: step across the Jan 2015 product switch vs all January steps:")
print(s42d.join, digits = 3)

# Region monthly anomalies on 1958-2026
s42d.reg.raw <- local({
  r <- t(as.matrix(fig2.monthly[s42d.t, c("GOA", "EBS")]))
  for (k in 1:12) { j <- s42d.mo == k; r[, j] <- r[, j] - rowMeans(r[, j, drop = FALSE]) }
  detrend_rows(r)
})
s42d.reg.sm <- s42d_prep(t(as.matrix(fig2.monthly[s42d.t, c("GOA", "EBS")])))

# --- LIMs ------------------------------------------------------------------------------
# k = number of PCs for (tropical SST, tropical SSH, North Pacific SST, North Pacific SSH)
s42d_state <- function(k) {
  nm <- c("T.sst", "T.ssh", "N.sst", "N.ssh")
  do.call(rbind, lapply(1:4, function(i) t(s42d.blocks[[nm[i]]]$pcs[, seq_len(k[i]), drop = FALSE])))
}
s42d_run <- function(k, tau = s42c.tau0) {
  x  <- s42d_state(k); f <- s42c_fit(x, tau)
  nT <- k[1] + k[2]; nN <- k[3] + k[4]
  iT <- seq_len(nT); iN <- nT + seq_len(nN); iNs <- nT + seq_len(k[3])
  ev <- sort(Re(eigen(f$L, only.values = TRUE)$values), decreasing = TRUE)
  if (ev[1] >= 0) stop("LIM ", paste(k, collapse = "/"), " has a growing mode")
  LNN <- f$L[iN, iN]; LNT <- f$L[iN, iT]
  ev.nn <- max(Re(eigen(LNN, only.values = TRUE)$values))
  if (ev.nn >= 0) stop("LIM ", paste(k, collapse = "/"), ": L_NN has a growing mode (max Re ",
                       signif(ev.nn, 2), "), so the tropically driven part diverges")
  Phi <- s42c_expm(LNN); Gam <- solve(LNN, (Phi - diag(nN)) %*% LNT)
  y <- matrix(0, nN, ncol(x))
  for (t in 2:ncol(x)) y[, t] <- Phi %*% y[, t - 1] + Gam %*% x[iT, t - 1]
  XN <- t(x[iNs, , drop = FALSE])
  coefs <- lapply(c(GOA = "GOA", EBS = "EBS"), function(r) qr.solve(XN, s42d.reg.sm[r, ]))
  r2 <- sapply(names(coefs), function(r)
    1 - sum((s42d.reg.sm[r, ] - XN %*% coefs[[r]])^2) / sum(s42d.reg.sm[r, ]^2))
  list(k = k, fit = f, x = x, y = y, coefs = coefs, r2 = r2, iT = iT, iN = iN, iNs = iNs,
       efold = -1 / ev[1:3], efold.nn = -1 / ev.nn, nyquist = sum(abs(Arg(f$G.eig)) > 0.9 * pi),
       trop = sapply(coefs, function(cf) as.vector(t(y[seq_len(k[3]), , drop = FALSE]) %*% cf)),
       resolved = sapply(coefs, function(cf) as.vector(XN %*% cf)))
}
s42d.cfg <- list(sst     = list(main = c(10, 0, 20, 0),  small = c(8, 0, 15, 0), large = c(15, 0, 25, 0)),
                 sst.ssh = list(main = c(10, 6, 20, 10), small = c(8, 4, 15, 6), large = c(12, 8, 25, 15)))
s42d.runs <- lapply(s42d.cfg, function(cf) lapply(cf, s42d_run))
for (lim in names(s42d.runs)) for (tr in names(s42d.runs[[lim]])) {
  rn <- s42d.runs[[lim]][[tr]]
  message(sprintf("LIM %-7s %-5s (%s): e-folding of 3 least-damped modes %s months (L_NN alone %.0f); region R2 GOA %.2f, EBS %.2f; Nyquist-flagged eigenvalues %d",
                  lim, tr, paste(rn$k, collapse = "/"), paste(round(rn$efold, 1), collapse = " / "),
                  rn$efold.nn, rn$r2[["GOA"]], rn$r2[["EBS"]], rn$nyquist))
}

# Tau test, both LIMs (main truncation)
s42d.tau <- bind_rows(lapply(names(s42d.cfg), function(lim) bind_rows(lapply(1:12, function(tau) {
  f  <- s42c_fit(s42d_state(s42d.cfg[[lim]]$main), tau)
  ev <- sort(Re(eigen(f$L, only.values = TRUE)$values), decreasing = TRUE)
  data.frame(lim = lim, tau0 = tau, efold1 = -1 / ev[1], efold2 = -1 / ev[2], efold3 = -1 / ev[3],
             max.re = ev[1], nyquist = sum(abs(Arg(f$G.eig)) > 0.9 * pi))
}))))
message("Tau test (e-folding months of the least-damped modes, main truncations):")
print(as.data.frame(mutate(s42d.tau, across(where(is.double), ~ round(.x, 3)))))

# Lag autocorrelation of each region's EOF-resolved (smoothed) series: LIM vs observed
s42d.acf <- bind_rows(lapply(names(s42d.runs), function(lim) {
  rn <- s42d.runs[[lim]]$main; L <- rn$fit$L; C0 <- rn$fit$C0
  G  <- lapply(0:36, function(tau) s42c_expm(L * tau))
  bind_rows(lapply(c("GOA", "EBS"), function(r) {
    cv <- numeric(nrow(L)); cv[rn$iNs] <- rn$coefs[[r]]
    z  <- as.vector(t(rn$x[rn$iNs, , drop = FALSE]) %*% rn$coefs[[r]]); n <- length(z)
    v0 <- sum(cv * (C0 %*% cv))
    data.frame(lim = lim, region = r, lag = 0:36,
               lim.acf = sapply(G, function(g) sum(cv * (g %*% C0 %*% cv))) / v0,
               obs.acf = sapply(0:36, function(tau)
                 (sum(z[(1 + tau):n] * z[1:(n - tau)]) / (n - tau)) / (sum(z^2) / n)))
  }))
}))
message("Region lag autocorrelation at 12/24/36 months (LIM vs observed):")
print(as.data.frame(s42d.acf %>% filter(lag %in% c(12, 24, 36)) %>%
                      mutate(across(where(is.double), ~ round(.x, 3)))))

# --- Winter series and rolling AR(1) --------------------------------------------------
s42d.A <- winter_matrix(s42d.dates, c(11, 12, 1, 2, 3), function(y, mm) ifelse(mm %in% c(11, 12), y + 1L, y))
s42d.years <- as.integer(colnames(s42d.A))
stopifnot(min(s42d.years) == 1959, max(s42d.years) == 2026)
s42d_win <- function(v) as.vector(v %*% s42d.A)
s42d.series <- bind_rows(lapply(names(s42d.runs), function(lim)
  bind_rows(lapply(names(s42d.runs[[lim]]), function(tr) {
    rn <- s42d.runs[[lim]][[tr]]
    bind_rows(lapply(c("GOA", "EBS"), function(r) {
      orig <- s42d_win(s42d.reg.raw[r, ]); trop <- s42d_win(rn$trop[, r])
      res  <- s42d_win(rn$resolved[, r]); b.cal <- unname(coef(lm(orig ~ trop))[2])
      data.frame(lim = lim, truncation = tr, region = r, year = s42d.years,
                 original = orig, tropical = trop, no.tropics = orig - trop,
                 beta.cal = b.cal, no.tropics.cal = orig - b.cal * trop, resolved = res,
                 ar1.original       = roll_ar1_right(detrend_lin(orig), s42.w),
                 ar1.no.tropics     = roll_ar1_right(detrend_lin(orig - trop), s42.w),
                 ar1.no.tropics.cal = roll_ar1_right(detrend_lin(orig - b.cal * trop), s42.w),
                 ar1.resolved       = roll_ar1_right(detrend_lin(res), s42.w),
                 trop.share         = roll_right(seq_along(orig), s42.w, function(i)
                                        var(trop[i]) / var(orig[i])))
    }))
  }))))
s42d.chk <- s42d.series %>% filter(lim == "sst", truncation == "main", !is.na(ar1.original)) %>%
  inner_join(transmute(s42.reg, region, year, base), by = c("region", "year")) %>%
  group_by(region) %>% summarise(r = cor(ar1.original, base), max.diff = max(abs(ar1.original - base)))
message("Original AR(1) on 1959-2026 winters vs Fig. 2/4 (windows ending 1973-2026):")
print(as.data.frame(s42d.chk), digits = 3)

# --- Statistics ------------------------------------------------------------------------
s42d_era <- function(y, yr) c(mean(y[yr %in% 2002:2010]), mean(y[yr %in% 2016:2026]))
s42d_ptrend <- function(x, yr, b.obs, B = 9999, seed = 4243) {   # as Section 42C
  z  <- detrend_lin(x[yr %in% ((min(s42.ends) - s42.w + 1):max(s42.ends))])
  zc <- z - mean(z); phi <- min(max(sum(zc[-1] * zc[-length(zc)]) / sum(zc^2), -0.95), 0.95)
  set.seed(seed)
  S <- matrix(rnorm(B * length(z)), B); S[, 1] <- S[, 1] / sqrt(1 - phi^2)
  for (t in 2:length(z)) S[, t] <- phi * S[, t - 1] + S[, t]
  R  <- roll_ar1_rows(detrend_rows(S), s42.w); xs <- (s42.ends - min(s42.ends)) / 10; xc <- xs - mean(xs)
  bs <- as.vector((R - rowMeans(R)) %*% xc) / sum(xc^2)
  (1 + sum(abs(bs) >= abs(b.obs))) / (B + 1)
}
s42d_alsd <- function(y, yr) {
  ok <- !is.na(y); i <- match(yr[ok], sort(unique(s42.long$year)))
  r0 <- cor(y[ok], s42.perm$obs[i]); pm <- s42.perm$perm[i, , drop = FALSE]
  c(r0, (1 + sum(abs(cor(y[ok], pm)) >= abs(r0))) / (1 + ncol(pm)))
}
s42d.stats <- s42d.series %>% group_by(lim, truncation, region) %>%
  group_modify(function(d, k) {
    eo  <- s42d_era(d$ar1.original, d$year)
    one <- function(nm) {
      col <- paste0("ar1.", nm); s <- s42c_stats(d, col); e <- s42d_era(d[[col]], d$year)
      cbind(series = nm, s, era.min = e[1], era.peak = e[2],
            rise.kept = (e[2] - e[1]) / (eo[2] - eo[1]),
            r.with.original = if (nm == "original") NA_real_ else
              cor(d[[col]], d$ar1.original, use = "complete.obs"),
            p.trend = s42d_ptrend(d[[nm]], d$year, s$trend.2008.2025))
    }
    ts <- s42d_alsd(d$trop.share, d$year)
    bind_rows(one("original"), one("no.tropics"), one("no.tropics.cal"), one("resolved"),
              data.frame(series = "tropical.part",
                         var.explained = 1 - var(d$no.tropics) / var(d$original),
                         var.explained.cal = 1 - var(d$no.tropics.cal) / var(d$original),
                         beta.cal = d$beta.cal[1], r.trop.original = cor(d$tropical, d$original),
                         lag1.trop = cor(head(d$tropical, -1), tail(d$tropical, -1)),
                         region.R2 = s42d.runs[[k$lim]][[k$truncation]]$r2[[k$region]],
                         trop.share.mean = mean(d$trop.share, na.rm = TRUE),
                         trop.share.r.AL.sd = ts[1], trop.share.p.AL.sd = ts[2]))
  }) %>% ungroup()
message("SST and SST+SSH LIMs (1959-2026 winters): AR(1) with and without the tropically driven part:")
print(as.data.frame(s42d.stats %>% filter(series != "tropical.part") %>%
                      select(lim, truncation, region, series, mean, last, era.min, era.peak, rise.kept,
                             r.AL.sd, p.AL.sd, trend.2008.2025, p.trend, r.with.original) %>%
                      mutate(across(where(is.double), ~ round(.x, 3)))))
print(as.data.frame(s42d.stats %>% filter(series == "tropical.part") %>%
                      select(lim, truncation, region, var.explained, var.explained.cal, beta.cal,
                             r.trop.original, lag1.trop, region.R2, trop.share.r.AL.sd, trop.share.p.AL.sd) %>%
                      mutate(across(where(is.double), ~ round(.x, 3)))))
write.csv(s42d.stats, "./Output/LIM_SST_SSH_AR1_stats.csv", row.names = FALSE)
write.csv(s42d.series, "./Output/LIM_SST_SSH_AR1_series.csv", row.names = FALSE)
write.csv(s42d.tau, "./Output/LIM_SST_SSH_tau_test.csv", row.names = FALSE)
write.csv(s42d.acf, "./Output/LIM_SST_SSH_region_acf.csv", row.names = FALSE)
write.csv(s42d.join, "./Output/LIM_SST_SSH_oras5_join_check.csv", row.names = FALSE)

# Truncation sweep: how the removals depend on the number of PCs. For each
# truncation: the least-damped L and L_NN eigenvalues, Nyquist flags, and
# (where L_NN is damped) the share of the observed rise kept and the winter
# variance removed, raw and calibrated.
s42d.sweep.k <- list(c(10, 0, 20, 0), c(8, 0, 15, 0), c(15, 0, 25, 0), c(12, 0, 22, 0),
                     c(10, 6, 20, 10), c(8, 4, 15, 6), c(15, 10, 25, 15), c(12, 8, 20, 12),
                     c(15, 8, 25, 10), c(15, 10, 25, 10), c(15, 6, 25, 15), c(12, 8, 25, 15),
                     c(15, 10, 20, 15), c(10, 10, 20, 15), c(10, 6, 25, 15), c(12, 6, 22, 12),
                     c(15, 8, 22, 12))
s42d.sweep <- bind_rows(lapply(s42d.sweep.k, function(k) {
  f  <- s42c_fit(s42d_state(k), s42c.tau0); nT <- k[1] + k[2]; iN <- nT + seq_len(k[3] + k[4])
  out <- data.frame(lim = if (k[2] + k[4] == 0) "sst" else "sst.ssh", k = paste(k, collapse = "/"),
                    max.re.L = max(Re(eigen(f$L, only.values = TRUE)$values)),
                    max.re.LNN = max(Re(eigen(f$L[iN, iN], only.values = TRUE)$values)),
                    nyquist = sum(abs(Arg(f$G.eig)) > 0.9 * pi))
  if (out$max.re.L >= 0 || out$max.re.LNN >= 0) return(out)
  rn <- s42d_run(k)
  per.region <- lapply(c("GOA", "EBS"), function(r) {
    orig <- s42d_win(s42d.reg.raw[r, ]); trop <- s42d_win(rn$trop[, r])
    b  <- unname(coef(lm(orig ~ trop))[2])
    eo <- s42d_era(roll_ar1_right(detrend_lin(orig), s42.w), s42d.years)
    er <- s42d_era(roll_ar1_right(detrend_lin(orig - trop), s42.w), s42d.years)
    ec <- s42d_era(roll_ar1_right(detrend_lin(orig - b * trop), s42.w), s42d.years)
    setNames(data.frame((er[2] - er[1]) / (eo[2] - eo[1]), (ec[2] - ec[1]) / (eo[2] - eo[1]),
                        1 - var(orig - trop) / var(orig), b),
             paste0(r, c(".rise.kept.raw", ".rise.kept.cal", ".var.explained", ".beta.cal")))
  })
  bind_cols(out, per.region[[1]], per.region[[2]], efold1 = rn$efold[1], efold.LNN = rn$efold.nn)
}))
message("Truncation sweep (rise kept = share of the 2000s -> 2016-26 rise left after removal):")
print(as.data.frame(mutate(s42d.sweep, across(where(is.double), ~ round(.x, 3)))))
write.csv(s42d.sweep, "./Output/LIM_SST_SSH_truncation_sweep.csv", row.names = FALSE)

# --- Null: stationary LIM runs, coupled vs decoupled, both LIMs ---------------------------
s42d_sim <- function(rn, decouple, nrun = 1000, dt = 0.1, spin = 240, seed = 4244) {
  L <- rn$fit$L; C0 <- rn$fit$C0
  Q <- -(L %*% C0 + C0 %*% t(L)); Q <- (Q + t(Q)) / 2
  if (decouple) { L[rn$iN, rn$iT] <- 0; L[rn$iT, rn$iN] <- 0; Q[rn$iN, rn$iT] <- 0; Q[rn$iT, rn$iN] <- 0 }
  if (max(Re(eigen(L, only.values = TRUE)$values)) >= 0) {     # coupling can be what damps a mode
    message("  ", paste(rn$k, collapse = "/"), if (decouple) " decoupled" else " coupled",
            " LIM has a growing mode: this null is skipped")
    return(NULL)
  }
  e  <- eigen(Q, symmetric = TRUE)
  ev <- pmax(e$values, 0) * sum(e$values) / sum(pmax(e$values, 0))   # Penland & Matrosova
  S  <- e$vectors %*% diag(sqrt(ev))
  nm <- length(s42d.dates); k <- nrow(L)
  set.seed(seed)
  X <- matrix(0, k, nrun); out <- array(NA_real_, c(nm, nrun, 2))
  cf <- cbind(rn$coefs$GOA, rn$coefs$EBS)
  for (m in seq_len(spin + nm)) {
    for (s in seq_len(round(1 / dt)))
      X <- X + (L %*% X) * dt + S %*% matrix(rnorm(k * nrun), k) * sqrt(dt)
    if (m > spin) out[m - spin, , ] <- t(X[rn$iNs, , drop = FALSE]) %*% cf
  }
  lapply(1:2, function(r) t(out[, , r]) %*% s42d.A)          # runs x winters, per region
}
s42d.null <- bind_rows(lapply(names(s42d.runs), function(lim) {
  rn <- s42d.runs[[lim]]$main
  sims <- Filter(Negate(is.null), list(coupled = s42d_sim(rn, FALSE), decoupled = s42d_sim(rn, TRUE)))
  xs <- (s42.ends - min(s42.ends)) / 10; xc <- xs - mean(xs)
  ends.i <- match(s42.ends, s42d.years) - (s42.w - 1)
  bind_rows(lapply(names(sims), function(sv) bind_rows(lapply(1:2, function(r) {
    R <- roll_ar1_rows(detrend_rows(sims[[sv]][[r]]), s42.w)
    data.frame(lim = lim, null = sv, region = c("GOA", "EBS")[r], run = seq_len(nrow(R)),
               sd.ar1 = apply(R, 1, sd), mean.ar1 = rowMeans(R),
               trend.2008.2025 = as.vector((R[, ends.i] - rowMeans(R[, ends.i])) %*% xc) / sum(xc^2))
  }))))
}))
s42d.null.obs <- s42d.series %>% filter(truncation == "main", !is.na(ar1.resolved)) %>%
  group_by(lim, region) %>%
  summarise(sd.ar1 = sd(ar1.resolved), mean.ar1 = mean(ar1.resolved),
            trend.2008.2025 = unname(coef(lm(ar1.resolved[year %in% s42.ends] ~
                                               I((s42.ends - min(s42.ends)) / 10)))[2]), .groups = "drop")
s42d.null.sum <- s42d.null %>% inner_join(s42d.null.obs, by = c("lim", "region"), suffix = c("", ".obs")) %>%
  group_by(lim, null, region) %>%
  summarise(median.sd.ar1 = median(sd.ar1), q95.sd.ar1 = quantile(sd.ar1, 0.95),
            p.sd.ar1 = mean(sd.ar1 >= first(sd.ar1.obs)), obs.sd.ar1 = first(sd.ar1.obs),
            median.mean.ar1 = median(mean.ar1), obs.mean.ar1 = first(mean.ar1.obs),
            p.trend = mean(abs(trend.2008.2025) >= abs(first(trend.2008.2025.obs))),
            obs.trend = first(trend.2008.2025.obs), .groups = "drop")
message("LIM null (1000 stationary runs each; EOF-resolved region series, windows ending 1973-2026):")
print(as.data.frame(mutate(s42d.null.sum, across(where(is.double), ~ round(.x, 3)))))
write.csv(s42d.null.sum, "./Output/LIM_SST_SSH_null.csv", row.names = FALSE)

# --- Figure: AR(1) with and without the tropics; null; region autocorrelation ------------
s42d_reg <- function(x) factor(x, levels = c("GOA", "EBS"), labels = c("Gulf of Alaska", "Eastern Bering Sea"))
s42d.lcol <- c(original = "black", sst = "#CC79A7", sst.ssh = "#0072B2", sst.ssh.cal = "#0072B2")
s42d.lty  <- c(original = "solid", sst = "solid", sst.ssh = "solid", sst.ssh.cal = "longdash")
s42d.llab <- c(original = "Observed (1959-2026 winters)",
               sst = "Tropics removed, SST-only LIM (10 + 20)",
               sst.ssh = "Tropics removed, SST + SSH LIM (16 + 30)",
               sst.ssh.cal = "Same, calibrated (OLS-scaled)")
s42d.fig <- s42d.series %>% filter(!is.na(ar1.original)) %>% mutate(region = s42d_reg(region))
s42d.main <- bind_rows(
  s42d.fig %>% filter(lim == "sst", truncation == "main") %>%
    transmute(region, year, series = "original", ar1 = ar1.original),
  s42d.fig %>% filter(lim == "sst", truncation == "main") %>%
    transmute(region, year, series = "sst", ar1 = ar1.no.tropics),
  s42d.fig %>% filter(lim == "sst.ssh", truncation == "main") %>%
    transmute(region, year, series = "sst.ssh", ar1 = ar1.no.tropics),
  s42d.fig %>% filter(lim == "sst.ssh", truncation == "main") %>%
    transmute(region, year, series = "sst.ssh.cal", ar1 = ar1.no.tropics.cal)) %>%
  mutate(series = factor(series, levels = names(s42d.lcol)))
p.s42d.ar1 <- ggplot(s42d.main, aes(year, ar1)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_line(data = filter(s42d.fig, lim == "sst.ssh", truncation != "main"),
            aes(y = ar1.no.tropics, group = truncation), colour = s42d.lcol[["sst.ssh"]],
            linewidth = 0.3, linetype = "dotted") +
  geom_line(aes(colour = series, linetype = series), linewidth = 0.5) +
  facet_wrap(~ region, ncol = 1) +
  scale_colour_manual(values = s42d.lcol, labels = s42d.llab, name = NULL) +
  scale_linetype_manual(values = s42d.lty, labels = s42d.llab, name = NULL) +
  scale_x_continuous(expand = expansion(mult = 0.01)) +
  labs(x = "Last winter of 15-winter window", y = "Winter SST AR(1)",
       caption = paste("Dotted: SST + SSH LIM,", paste(sapply(s42d.cfg$sst.ssh[c("small", "large")], function(k)
         sprintf("%d + %d", k[1] + k[2], k[3] + k[4])), collapse = " and "), "PCs")) +
  guides(colour = guide_legend(ncol = 1), linetype = guide_legend(ncol = 1)) +
  theme_grl() +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(3.5, "mm"), legend.key.width = unit(8, "mm"),
        plot.caption = element_text(size = 6, colour = "grey30"))
s42d.ncol <- c(coupled = "#009E73", decoupled = "#E69F00", sst.coupled = "grey55")
s42d.nlab <- c(coupled = "SST + SSH LIM, coupled", decoupled = "SST + SSH LIM, no tropical coupling",
               sst.coupled = "SST-only LIM, coupled")
s42d.nd <- s42d.null %>%
  filter(lim == "sst.ssh" | null == "coupled") %>%
  mutate(key = factor(ifelse(lim == "sst", "sst.coupled", null), levels = names(s42d.ncol)),
         region = s42d_reg(region))
# observed line stops just above the tallest density, below the p text
s42d.nobs <- s42d.null.obs %>% filter(lim == "sst.ssh") %>% mutate(region = s42d_reg(region)) %>%
  inner_join(s42d.nd %>% group_by(region, key) %>%
               summarise(dmax = max(density(sd.ar1, adjust = 1.2)$y), .groups = "drop") %>%
               group_by(region) %>% summarise(ytop = 1.04 * max(dmax)), by = "region")
p.s42d.null <- ggplot(s42d.nd, aes(sd.ar1, colour = key)) +
  geom_density(linewidth = 0.5, adjust = 1.2, key_glyph = "path") +
  geom_segment(data = s42d.nobs, aes(x = sd.ar1, xend = sd.ar1, y = 0, yend = ytop),
               inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = s42d.null.sum %>% filter(lim == "sst.ssh") %>% mutate(region = s42d_reg(region)) %>%
              group_by(region) %>%
              summarise(lab = paste0("observed: p = ", paste(sprintf("%.3f %s", p.sd.ar1,
                                       ifelse(null == "coupled", "coupled", "without coupling")),
                                       collapse = ",\n")), .groups = "drop"),
            aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = -0.04, vjust = 1.3, size = 6 / .pt) +
  facet_wrap(~ region, ncol = 1) +
  scale_colour_manual(values = s42d.ncol, labels = s42d.nlab, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.35))) +
  labs(x = sprintf("SD of %d rolling AR(1) values\n(EOF-resolved series; line = observed)",
                   sum(!is.na(filter(s42d.series, lim == "sst.ssh", truncation == "main", region == "GOA")$ar1.resolved))),
       y = "Density of 1000 runs") +
  guides(colour = guide_legend(ncol = 1)) +
  theme_grl() +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.key.height = unit(3.5, "mm"))
s42d.acol <- c(obs = "black", sst = "#CC79A7", sst.ssh = "#0072B2")
s42d.alab <- c(obs = "Observed", sst = "SST-only LIM", sst.ssh = "SST + SSH LIM")
s42d.ad <- bind_rows(
  s42d.acf %>% filter(lim == "sst") %>% transmute(region, lag, key = "obs", acf = obs.acf),
  s42d.acf %>% transmute(region, lag, key = lim, acf = lim.acf)) %>%
  mutate(key = factor(key, levels = names(s42d.acol)), region = s42d_reg(region))
p.s42d.acf <- ggplot(s42d.ad, aes(lag, acf, colour = key)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_line(linewidth = 0.5) +
  facet_wrap(~ region, ncol = 1) +
  scale_colour_manual(values = s42d.acol, labels = s42d.alab, name = NULL) +
  scale_x_continuous(breaks = seq(0, 36, 12), expand = expansion(mult = 0.01)) +
  labs(x = "Lag (months)", y = "Autocorrelation of monthly region SST\n(EOF-resolved, 3-month smoothed)") +
  guides(colour = guide_legend(ncol = 1)) +
  theme_grl() +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.key.height = unit(3.5, "mm"))
p.s42d <- (p.s42d.ar1 | p.s42d.null | p.s42d.acf) + plot_layout(widths = c(1.45, 1, 1)) +
  plot_annotation(tag_levels = "a")
ggsave("./Figures/LIM_SST_SSH_tropical_coupling_AR1.png", plot = p.s42d,
       width = grl.width.full, height = 4.8, dpi = 400, bg = "white")
message("Saved: Figures/LIM_SST_SSH_tropical_coupling_AR1.png")

# ============================================================
# SECTION 43: H2 STEP 0 — DOES THE AEROSOL-CLOUD SIGNAL REACH THE GOA AND EBS?
# ============================================================
# Prompt "Clouds and aerosols" follow-up (2026-12-04). von Salzen et al. (2025,
# Nat. Commun. 16:9433) attribute 69% of the 2003-2022 rise in CERES shortwave
# cloud radiative effect (CRE: less reflective cloud) over 15-55N, 180E-5W to
# falling aerosol. Their box covers the GOA polygon south of 55N and none of
# the EBS. Before an aerosol term goes into the H2 cloud test, two checks:
#  (a) Did cloud droplet number (Nd), aerosol optical depth (AOD), cloud
#      fraction, droplet size and CRE change over 2003-2022 in the GOA and EBS,
#      compared with the paper's northeast Pacific (NEP) box?
#  (b) Does ERA5, which has no aerosol-cloud interaction (fixed droplet number,
#      fixed aerosol climatology), reproduce the observed shortwave trend and
#      its year-to-year variability? (H2's evidence so far is ERA5 shortwave.)
# Data: the paper's observational archive (downloads.R Section 17), monthly
# Jan 2003 - Dec 2022 on a T63 grid (~2.8 deg): MODIS Nd (Gryspeerdt et al.
# 2022; the mean of 4 sampling strategies, Terra 2.1 um; each strategy is
# also run), MISR AOD, MODIS MOD08 cloud fraction and liquid effective radius,
# CERES EBAF Ed4.2 top-of-atmosphere SW CRE, HadCRUT5 surface temperature.
# The archive's fields have no gaps: months without retrievals (high-latitude
# winter) are filled. Retrieval-based fields therefore use Apr-Aug, when the
# sun is high enough at 50-65N; CERES CRE uses Mar-Aug (H2's season) and
# Jun-Aug (ice-free EBS).
# Region means: each T63 cell is weighted by the cos(lat)-weighted count of
# ERA5 0.25-deg ocean points that fall in it and inside the polygon, so the
# polygons and land mask match the rest of the analysis. The GOA is also split
# at 55N (inside / outside the paper's box). The NEP box series come from the
# archive's own regional files (their ocean mask).
# Trends: OLS per decade with a 95% CI, as in the paper (this reproduces their
# annual NEP Nd trend, -2.9 cm-3/decade, and CRE trend, +1.18 W m-2/decade),
# plus p with an AR(1) effective sample size.
# (b) uses ERA5 net surface SW (ssr; Section 35's cache, W m-2 down). CERES
# EBAF surface fluxes (downloads.R Section 18, NASA Earthdata login) are used
# when present. Until then CERES TOA SW CRE stands in: over open ocean, a cloud
# change alters TOA and surface net SW by close to the same amount, but ERA5's
# ssr also carries clear-sky and surface-albedo changes (sea ice in the EBS in
# Mar-May), so Jun-Aug is reported too.
#
# Output: ./Output/H2_step0_aerosol_cloud_trends_2003_2022.csv
#         ./Output/H2_step0_ERA5_vs_CERES_2003_2022.csv
#         ./Output/H2_step0_seasonal_series_2003_2022.csv
#         ./Figures/H2_step0_aerosol_cloud_GOA_EBS.png
s43.dir   <- "./Data/vonSalzen2025"
s43.years <- 2003:2022
s43_nc <- function(src, var, region = "global") {
  f <- file.path(s43.dir, sprintf("OBS_%s_2003-01-01_2022-12-31_%s_%s.nc", src, var, region))
  nc <- nc_open(f); on.exit(nc_close(nc))
  hrs <- ncvar_get(nc, "time")                     # units differ by file: hours or days since ...
  u   <- strsplit(nc$dim$time$units, " since ")[[1]]
  ym  <- format(as.POSIXct(substr(u[2], 1, 19), tz = "UTC") + hrs * c(hours = 3600, days = 86400)[[u[1]]], "%Y%m")
  stopifnot(identical(ym, format(seq(as.Date("2003-01-01"), as.Date("2022-12-01"), by = "month"), "%Y%m")))
  v <- names(nc$var)[3]                              # the monthly field (after _clim, _std)
  if (region == "global") {
    list(lon = as.vector(ncvar_get(nc, "lon")), lat = as.vector(ncvar_get(nc, "lat")),
         x = matrix(ncvar_get(nc, v), ncol = length(hrs)))   # cells (lon fastest) x months
  } else {
    as.vector(ncvar_get(nc, paste0(v, "_avg")))      # the archive's regional monthly mean
  }
}
s43.vars <- list(Nd = c("MODIS-Gry", "Nd-mean"), Nd.BR17 = c("MODIS-Gry", "Nd-BR17"),
                 Nd.G18 = c("MODIS-Gry", "Nd-G18"), Nd.Q06 = c("MODIS-Gry", "Nd-Q06"),
                 Nd.Z18 = c("MODIS-Gry", "Nd-Z18"), AOD = c("MISR-JOINT", "aod"),
                 cldfrc = c("MODIS-MOD08", "cldfrc"), reff = c("MODIS-MOD08", "reffliq"),
                 CRE = c("CERES-EBAF", "swcre"), Ts = c("HadCRUT5", "ts"))
s43.fld <- lapply(s43.vars, function(v) s43_nc(v[1], v[2]))
s43.lon <- s43.fld$Nd$lon; s43.lat <- s43.fld$Nd$lat
stopifnot(all(sapply(s43.fld, function(z) max(abs(z$lon - s43.lon)) < 1e-4 && max(abs(z$lat - s43.lat)) < 1e-4)))

# ERA5 ocean points -> T63 cells
local({
  nc <- nc_open("./Data/era5_sst_NP_1950_2026.nc"); on.exit(nc_close(nc))
  g  <- expand.grid(lon = to360(as.vector(ncvar_get(nc, "longitude"))), lat = as.vector(ncvar_get(nc, "latitude")))
  oc <- !is.na(as.vector(ncvar_get(nc, "sst", start = c(1, 1, 1), count = c(-1, -1, 1))))
  s43.pts <<- g[oc, ]
})
s43.pts$cell <- (findInterval(s43.pts$lat, (s43.lat[-1] + s43.lat[-length(s43.lat)]) / 2)) * length(s43.lon) +
  (round(s43.pts$lon / diff(s43.lon[1:2])) %% length(s43.lon)) + 1
in.g <- inpoly_vec(s43.pts$lon, s43.pts$lat, goa.poly$lon, goa.poly$lat)
in.e <- inpoly_vec(s43.pts$lon, s43.pts$lat, ebs.poly$lon, ebs.poly$lat)
s43.masks <- list(GOA = in.g, `GOA <55N` = in.g & s43.pts$lat < 55, `GOA >=55N` = in.g & s43.pts$lat >= 55, EBS = in.e)
s43.w <- lapply(s43.masks, function(k) {
  s <- tapply(cos(s43.pts$lat[k] * pi / 180), s43.pts$cell[k], sum)
  w <- numeric(length(s43.lon) * length(s43.lat)); w[as.integer(names(s))] <- s; w
})
message("T63 cells per region: ", paste(names(s43.w), sapply(s43.w, function(w) sum(w > 0)), collapse = ", "))

# Monthly region means (cells x months), then seasonal means per year
s43.month <- rep(1:12, length(s43.years)); s43.yr <- rep(s43.years, each = 12)
s43.monthly <- bind_rows(lapply(names(s43.vars), function(v) {
  m <- s43.fld[[v]]$x
  bind_rows(c(lapply(names(s43.w), function(r) {
    w <- s43.w[[r]]; ok <- !is.na(m)
    data.frame(var = v, region = r, year = s43.yr, month = s43.month,
               value = colSums(m * w, na.rm = TRUE) / colSums(ok * w))
  }), if (v %in% c("Nd", "AOD", "cldfrc", "reff", "CRE", "Ts"))
    list(data.frame(var = v, region = "NEP box (paper)", year = s43.yr, month = s43.month,
                    value = s43_nc(s43.vars[[v]][1], s43.vars[[v]][2], "nepacifics")))))
}))
s43.seasons <- list(`Apr-Aug` = 4:8, `Mar-Aug` = 3:8, `Jun-Aug` = 6:8, Annual = 1:12)
s43.use <- c(Nd = "Apr-Aug", Nd.BR17 = "Apr-Aug", Nd.G18 = "Apr-Aug", Nd.Q06 = "Apr-Aug", Nd.Z18 = "Apr-Aug",
             AOD = "Apr-Aug", cldfrc = "Apr-Aug", reff = "Apr-Aug", CRE = "Mar-Aug|Jun-Aug|Annual", Ts = "Mar-Aug")
s43.seasonal <- bind_rows(lapply(names(s43.use), function(v) {
  bind_rows(lapply(strsplit(s43.use[[v]], "\\|")[[1]], function(s)
    s43.monthly %>% filter(var == v, month %in% s43.seasons[[s]]) %>%
      group_by(var, region, year) %>% summarise(value = mean(value), .groups = "drop") %>%
      mutate(season = s)))
}))
# The paper's annual numbers, as a check on the trend code (NEP Nd is annual there too)
s43.seasonal <- bind_rows(s43.seasonal,
  s43.monthly %>% filter(var == "Nd", region == "NEP box (paper)") %>% group_by(var, region, year) %>%
    summarise(value = mean(value), .groups = "drop") %>% mutate(season = "Annual"))

s43_trend <- function(y, yr) {
  t <- (yr - mean(yr)) / 10; f <- lm(y ~ t); sm <- summary(f)$coefficients
  r  <- residuals(f); r1 <- sum(r[-1] * r[-length(r)]) / sum(r^2)
  n  <- length(y); ne <- min(n, max(3, n * (1 - r1) / (1 + r1)))
  se <- sm[2, 2] * sqrt((n - 2) / (ne - 2))
  data.frame(n = n, mean = mean(y), slope = sm[2, 1], lo = confint(f)[2, 1], hi = confint(f)[2, 2],
             pct = 100 * sm[2, 1] / abs(mean(y)), p = sm[2, 4], r1 = r1,
             p.eff = 2 * pt(-abs(sm[2, 1] / se), df = ne - 2))
}
s43.tr <- s43.seasonal %>% group_by(var, region, season) %>%
  group_modify(~ s43_trend(.x$value, .x$year)) %>% ungroup()
s43.reg.order <- c("NEP box (paper)", "GOA <55N", "GOA", "GOA >=55N", "EBS")
s43.tr <- s43.tr %>% mutate(region = factor(region, s43.reg.order)) %>% arrange(var, season, region)
message("Section 43 (a): 2003-2022 trends per decade (Nd cm-3, AOD 1, cldfrc fraction, reff um, CRE W m-2, Ts K)")
print(as.data.frame(mutate(s43.tr, across(where(is.double), ~ signif(.x, 3)))), row.names = FALSE)
message("Nd trend range across the 4 sampling strategies (Apr-Aug):")
print(as.data.frame(s43.tr %>% filter(grepl("^Nd\\.", var)) %>% group_by(region) %>%
  summarise(min = min(slope), max = max(slope), max.p.eff = max(p.eff), .groups = "drop")))
write.csv(s43.tr, "./Output/H2_step0_aerosol_cloud_trends_2003_2022.csv", row.names = FALSE)
write.csv(s43.seasonal, "./Output/H2_step0_seasonal_series_2003_2022.csv", row.names = FALSE)

# Year-to-year link between droplet number and CRE (Apr-Aug, both detrended):
# a negative r means more droplets with more reflective cloud
s43.ndcre <- s43.monthly %>% filter(var %in% c("Nd", "CRE"), month %in% 4:8) %>%
  group_by(var, region, year) %>% summarise(value = mean(value), .groups = "drop") %>%
  pivot_wider(names_from = var, values_from = value) %>% group_by(region) %>%
  summarise(r.Nd.CRE = cor(detrend_lin(Nd), detrend_lin(CRE)),
            p = cor.test(detrend_lin(Nd), detrend_lin(CRE))$p.value, .groups = "drop")
message("Apr-Aug droplet number vs CRE, detrended year-to-year correlation:")
print(as.data.frame(mutate(s43.ndcre, across(where(is.double), ~ round(.x, 3)))))

# --- (b) ERA5 vs CERES shortwave --------------------------------------------
# ERA5 net surface SW against CERES: the EBAF surface flux when downloaded
# (downloads.R Section 18), otherwise TOA SW CRE as a stand-in.
s43.ceres.file <- "./Data/CERES/ceres_ebaf421_sw_45_70N_180_240E.rds"
if (file.exists(s43.ceres.file)) {
  ce <- readRDS(s43.ceres.file)
  pts <- s43.pts[in.g | in.e, ]; kg <- in.g[in.g | in.e]
  ci  <- floor(pts$lon - min(ce$lon) + 0.5) + 1; cj <- floor(pts$lat - min(ce$lat) + 0.5) + 1
  okp <- ci >= 1 & ci <= length(ce$lon) & cj >= 1 & cj <= length(ce$lat)
  cell <- (cj - 1) * length(ce$lon) + ci
  m <- matrix(ce$sfc_net_sw_all_mon, ncol = length(ce$ym))
  s43.obs.sw <- bind_rows(lapply(c("GOA", "EBS"), function(r) {
    k <- okp & (if (r == "GOA") kg else !kg)
    s <- tapply(cos(pts$lat[k] * pi / 180), cell[k], sum)
    w <- numeric(nrow(m)); w[as.integer(names(s))] <- s
    data.frame(region = r, year = as.integer(substr(ce$ym, 1, 4)), month = as.integer(substr(ce$ym, 5, 6)),
               obs = colSums(m * w, na.rm = TRUE) / colSums((!is.na(m)) * w))
  }))
  s43.obs.label <- paste("CERES EBAF net surface SW, all sky (", ce$granule, ")")
  s43.periods <- list(`2003-2022` = 2003:2022, `2001-2025` = 2001:2025)
  rm(ce, m)
} else {
  s43.obs.sw <- s43.monthly %>% filter(var == "CRE", region %in% c("GOA", "EBS")) %>%
    transmute(region, year, month, obs = value)
  s43.obs.label <- "CERES TOA SW CRE (stand-in until the EBAF surface fluxes are downloaded)"
  s43.periods <- list(`2003-2022` = 2003:2022)
}
s43.e5 <- read.csv("./Output/ERA5_GOA_EBS_surface_monthly_1950_2026.csv") %>% select(region, year, month, era5 = sw)
s43.cmp <- bind_rows(lapply(names(s43.periods), function(per) {
  bind_rows(lapply(c("Mar-Aug", "Jun-Aug"), function(s) {
    d <- inner_join(s43.e5, s43.obs.sw, by = c("region", "year", "month")) %>%
      filter(year %in% s43.periods[[per]], month %in% s43.seasons[[s]]) %>%
      group_by(region, year) %>% summarise(n = n(), era5 = mean(era5), obs = mean(obs), .groups = "drop") %>%
      filter(n == length(s43.seasons[[s]]))
    d %>% group_by(region) %>% group_modify(function(x, key) {
      te <- s43_trend(x$era5, x$year); to <- s43_trend(x$obs, x$year); td <- s43_trend(x$obs - x$era5, x$year)
      ae <- detrend_lin(x$era5); ao <- detrend_lin(x$obs)
      data.frame(period = per, season = s, years = nrow(x),
                 trend.era5 = te$slope, trend.obs = to$slope, trend.obs.lo = to$lo, trend.obs.hi = to$hi,
                 trend.diff = td$slope, diff.lo = td$lo, diff.hi = td$hi, diff.p = td$p.eff,
                 r.anom = cor(ae, ao), sd.era5 = sd(ae), sd.obs = sd(ao), slope.era5.on.obs = unname(coef(lm(ae ~ ao))[2]))
    }) %>% ungroup()
  }))
}))
s43.cmp$obs.source <- s43.obs.label
message("Section 43 (b): ERA5 net surface SW vs ", s43.obs.label, "; trends per decade, W m-2")
print(as.data.frame(mutate(select(s43.cmp, -obs.source), across(where(is.double), ~ round(.x, 2)))), row.names = FALSE)
write.csv(s43.cmp, "./Output/H2_step0_ERA5_vs_CERES_2003_2022.csv", row.names = FALSE)

# --- Figure: Nd (Apr-Aug) and CRE (Mar-Aug), NEP box vs GOA halves and EBS ---
s43.fig.regions <- c("NEP box (paper)" = "NE Pacific box, 15-55N\n(von Salzen et al.)",
                     "GOA <55N" = "GOA south of 55N", "GOA >=55N" = "GOA north of 55N", "EBS" = "EBS")
s43.fig.vars <- c(Nd = "Droplet number, Apr-Aug (cm-3)", CRE = "SW cloud radiative effect, Mar-Aug (W m-2)")
s43_pick <- function(d) d %>% filter((var == "Nd" & season == "Apr-Aug") | (var == "CRE" & season == "Mar-Aug"),
                                     region %in% names(s43.fig.regions)) %>%
  mutate(var = factor(as.character(var), names(s43.fig.vars)), region = factor(as.character(region), names(s43.fig.regions)))
s43.fd <- s43_pick(s43.seasonal)
s43.ft <- s43_pick(s43.tr) %>%
  mutate(lab = sprintf("%+.2f per decade, p = %.2f\n95%% CI %+.2f to %+.2f", slope, p.eff, lo, hi))
s43.fl <- s43.fd %>% inner_join(filter(s43.ft, p.eff < 0.05) %>% select(var, region, slope, mean), by = c("var", "region")) %>%
  group_by(var, region) %>% mutate(fit = mean + slope * (year - mean(year)) / 10) %>% ungroup()
s43.cols <- c("NEP box (paper)" = "grey30", "GOA <55N" = "darkorange3", "GOA >=55N" = "darkorange4", "EBS" = "steelblue4")
s43_row <- function(v, ylab, strips) {
  ggplot(filter(s43.fd, var == v), aes(year, value, colour = region)) +
    geom_line(linewidth = 0.35) + geom_point(size = 0.7) +
    geom_line(data = filter(s43.fl, var == v), aes(y = fit), linetype = 2, linewidth = 0.45) +
    geom_text(data = filter(s43.ft, var == v), aes(x = -Inf, y = Inf, label = lab), hjust = -0.04, vjust = 1.15,
              size = 2.1, lineheight = 0.9, colour = "black", inherit.aes = FALSE) +
    facet_wrap(~ region, nrow = 1, scales = "free_y", labeller = labeller(region = s43.fig.regions)) +
    scale_colour_manual(values = s43.cols, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.35))) +
    scale_x_continuous(breaks = seq(2005, 2020, 5), expand = expansion(mult = 0.02)) +
    labs(x = NULL, y = ylab) +
    theme_grl() +
    (if (strips) theme(strip.text = element_text(size = 7)) else
       theme(strip.text = element_blank(), strip.background = element_blank()))
}
p.s43 <- s43_row("Nd", expression(atop("Droplet number", "Apr-Aug (cm"^-3*")")), TRUE) /
  s43_row("CRE", expression(atop("SW cloud radiative", "effect, Mar-Aug (W m"^-2*")")), FALSE)
ggsave("./Figures/H2_step0_aerosol_cloud_GOA_EBS.png", plot = p.s43,
       width = grl.width.full, height = 3.6, dpi = 300)

# ============================================================
# SECTION 44: H2 TEST 1 — SEASONAL LAG-AUTOCORRELATION CURVES BY ERA
# ============================================================
# Prompt "H2 test" (2026-12-05): test 1 of H2 in
# Docs/Reset_AL_SD_AR1_hypotheses.pdf. As in Deser et al. (2003, Figs. 6 and
# 15), the March SST anomaly is correlated with the anomalies of the next 24
# months at the same place. Normally the curve falls to a summer minimum (the
# shallow summer mixed layer loses the winter anomaly) and rises again the
# next winter, when the anomaly stored beneath the summer layer is mixed back
# up. Between low- and high-AR(1) eras the hypotheses predict:
#   H2 (summer SST-cloud feedback)            the summer minimum fills in
#   H1 (forcing memory) and H3 (weaker        the summer dip stays; only the
#      winter damping, larger Heff)            winter rebound rises
# Eras: 15-winter windows of Fig. 2's rolling AR(1) (Section 21; windows are
# labelled by their last winter). The 1980s peak and the 2000s minimum are
# the windows with the highest (ending in the 1980s) and lowest (ending in
# the 2000s) GOA-EBS mean AR(1): winters 1972-1986 and 1988-2002. The third
# is the test plan's 2011-2025. The base Marches are each window's first 14
# winters, so the March-to-March (lag 12) pairs are the window's 14
# winter-to-winter pairs; longer lags reach up to 24 months past the last
# base March (Mar 2026 for 2011-2025, the last month on file).
# Data: monthly ERA5 SST, Apr 1950 - Mar 2026 (76 April-March years). Each
# calendar month's series has its own straight line removed: the per-month
# form of the full-record detrend behind the AR(1). Correlations are Pearson
# over an era's 14 base years. Variant era.dt also removes one straight line
# from each era's own span (first base March to 24 months past the last), so
# a drift inside an era cannot pass for persistence (cf. Section 42A).
# Statistics, fixed from Deser's curves before these were computed:
#   S  summer level   mean correlation over Jul-Sep of year 0 (lags 4-6)
#   W  winter level   mean over Dec-Mar of the next winter (lags 9-12)
#   D  rebound        W - S
# compared as 2011-2025 minus each earlier era, and 1980s minus 2000s.
# Surrogates: multivariate phase randomisation (Prichard & Theiler 1994). A
# place's 12 calendar-month series (76 years each) all get the same random
# Fourier phases. That keeps every auto- and cross-spectrum among the calendar
# months, so the full record's seasonal lag-correlation structure, its
# re-emergence and its decadal variance are all kept; what goes is any change
# in that structure over time. Under this null the eras differ only by
# sampling. One set of phases serves every place, so the surrogates also keep
# the spatial coherence the field test needs. Surrogates are detrended
# exactly as the data. p is two-sided: (1 + #{|surrogate| >= |observed|}) /
# (B + 1).
# Region series: Fig. 2's ERA5 polygon means (Section 21). Robustness: the
# range of each difference when one base year is left out, and base months
# February and April (S and W keep their calendar months).
# Maps (Deser Fig. 15): ERA5 0.25-deg SST averaged into 1-deg boxes over
# Section 33's domain (160-250E, 20-66N), boxes with at least 4 ocean cells.
# Boxes whose March or Dec-Mar SST barely varies within an era (SD < 0.05 C:
# held at the freezing point under sea ice) are left out. Per-box p from the
# same surrogates; Benjamini-Hochberg FDR per map and the q <= 0.05 contour.
# Field significance (Livezey & Chen 1983): the cos(lat)-weighted share of
# boxes with p <= 0.05, against the same share in each surrogate (scored
# against the other surrogates). Each difference map is also correlated
# (cos(lat)-weighted, over boxes) with Section 33's observed trend in SST
# AR(1) (windows ending 2008-2025, averaged to the same boxes), with p from
# the same surrogates: does the summer change sit where AR(1) rose?
# Requires Section 21 and, for the maps, Sections 1 and 5 (the standard
# workspace); the pattern test also reads Section 33's cache. The surrogate
# run takes about a minute on 16 cores; its results are cached.
#
# Output: ./Output/H2_test1_lag_acf_region_curves.csv
#         ./Output/H2_test1_lag_acf_region_tests.csv
#         ./Output/H2_test1_lag_acf_map_summary.csv
#         ./Output/H2_test1_lag_acf_boxes.csv
#         ./Figures/H2_test1_lag_acf_regions.png
#         ./Figures/H2_test1_lag_acf_maps.png
#         ./Figures/H2_test1_lag_acf_era_maps.png

s44.box.cache <- "./Data/era5_sst_NP_1deg_boxes_1950_2026.rds"   # gitignored
s44.mc.cache  <- "./Data/H2_test1_lag_acf_surrogates.rds"        # gitignored
s44.B   <- 1999
s44.K   <- 24L                               # lags, months after the base month
s44.lag <- list(S = 4:6, W = 9:12)           # from March; shifted for Feb/Apr bases
s44.ny  <- 76L                               # April-March years, Apr 1950 - Mar 2026
s44.cal <- rep(c(4:12, 1:3), s44.ny)         # calendar month of each column
s44_col <- function(Y) 12L * (Y - 1950L)     # column of March of year Y
s44.var <- c("base", "era.dt")
s44.off <- c(Feb = -1L, Mar = 0L, Apr = 1L)  # base month, relative to March

# --- Eras ----------------------------------------------------------------------
s44.roll <- fig2.roll %>% filter(!is.na(ar1)) %>% group_by(year) %>%
  filter(n() == 2) %>% summarise(ar1 = mean(ar1), .groups = "drop")
s44.end <- c(e1980s   = with(filter(s44.roll, year %in% 1980:1989), year[which.max(ar1)]),
             min2000s = with(filter(s44.roll, year %in% 2000:2009), year[which.min(ar1)]),
             late     = 2025L)
s44.end  <- setNames(as.integer(s44.end), names(s44.end))
s44.eras <- lapply(s44.end, function(e) (e - 14L):(e - 1L))    # base Marches
s44.era.lab <- setNames(sprintf("%d-%d", s44.end - 14L, s44.end), names(s44.end))
s44.ctr <- list(late.min   = c("late", "min2000s"),
                late.1980s = c("late", "e1980s"),
                e1980s.min = c("e1980s", "min2000s"))
s44.ctr.lab <- sapply(s44.ctr, function(k) paste(s44.era.lab[[k[1]]], "minus", s44.era.lab[[k[2]]]))
message("Section 44 eras (winters; GOA/EBS mean 15-yr AR(1)): ",
        paste(sprintf("%s %.2f", s44.era.lab, s44.roll$ar1[match(s44.end, s44.roll$year)]),
              collapse = ", "))

# --- Data: rows = GOA, EBS, then 1-deg boxes; columns Apr 1950 - Mar 2026 -------
s44_apr_mar <- function(d) {
  d <- d[order(d$year, d$month), ]
  d <- d[(d$year > 1950 | d$month >= 4) & (d$year < 2026 | d$month <= 3), ]
  stopifnot(nrow(d) == 12 * s44.ny, identical(as.integer(d$month), s44.cal))
  d
}
# Each calendar month's own straight line removed, row by row
s44_dt_cal <- function(X) {
  for (k in 1:12) { j <- which(s44.cal == k); X[, j] <- detrend_rows(X[, j, drop = FALSE]) }
  X
}
if (file.exists(s44.box.cache)) {
  s44.box <- readRDS(s44.box.cache)
} else {
  s44.box <- local({
    nc <- nc_open("./Data/era5_sst_NP_1950_2026.nc"); on.exit(nc_close(nc))
    lon <- to360(as.vector(ncvar_get(nc, "longitude"))); lat <- as.vector(ncvar_get(nc, "latitude"))
    dts <- as.Date(as.POSIXct(ncvar_get(nc, "valid_time"), origin = "1970-01-01", tz = "UTC"))
    ti <- which(dts >= as.Date("1950-04-01") & dts <= as.Date("2026-03-31"))
    ei <- which(lon >= 160 & lon < 250); ej <- which(lat >= 20 & lat < 66)
    stopifnot(length(ti) == 12 * s44.ny, all(diff(ti) == 1), all(diff(ei) == 1), all(diff(ej) == 1))
    g <- expand.grid(lon = lon[ei], lat = lat[ej])
    m <- matrix(ncvar_get(nc, "sst", start = c(min(ei), min(ej), min(ti)),
                          count = c(length(ei), length(ej), length(ti))), nrow = nrow(g))
    ok  <- rowSums(is.na(m)) == 0                   # ocean cells with every month
    key <- sprintf("%.1f_%.1f", floor(g$lon[ok]) + 0.5, floor(g$lat[ok]) + 0.5)
    s <- rowsum(m[ok, ], key); n <- rowsum(rep(1, sum(ok)), key)[, 1]
    keep <- n >= 4
    ll <- matrix(as.numeric(unlist(strsplit(rownames(s)[keep], "_"))), ncol = 2, byrow = TRUE)
    list(lon = ll[, 1], lat = ll[, 2], n.cells = unname(n[keep]), dates = dts[ti],
         sst = unname(s[keep, , drop = FALSE] / n[keep]) - 273.15)
  })
  saveRDS(s44.box, s44.box.cache, compress = "xz")
  message("Saved: ", s44.box.cache)
}
stopifnot(identical(as.integer(format(s44.box$dates, "%m")), s44.cal))
s44.reg <- s44_apr_mar(fig2.monthly)
s44.X   <- s44_dt_cal(rbind(GOA = s44.reg$GOA, EBS = s44.reg$EBS, s44.box$sst))
s44.nr  <- nrow(s44.X); s44.ib <- 3:s44.nr

# --- Lag correlations from the base month ---------------------------------------
s44_rowcor <- function(A, B) {
  A <- A - rowMeans(A); B <- B - rowMeans(B)
  rowSums(A * B) / sqrt(rowSums(A^2) * rowSums(B^2))
}
# Rows x lags 0..K for base years `base`; `off` moves the base month from
# March; era.dt removes one line from the span of the era `span.of`
s44_curves <- function(X, base, era.dt = FALSE, off = 0L, K = s44.K, span.of = base) {
  b0   <- s44_col(base) + off
  span <- (s44_col(min(span.of)) + off):(s44_col(max(span.of)) + off + K)
  stopifnot(min(span) >= 1, max(span) <= ncol(X))
  Z <- X[, span, drop = FALSE]
  if (era.dt) Z <- detrend_rows(Z)
  bi <- b0 - min(span) + 1L
  do.call(cbind, lapply(0:K, function(k) s44_rowcor(Z[, bi, drop = FALSE], Z[, bi + k, drop = FALSE])))
}
s44_SW <- function(C, off = 0L) cbind(S = rowMeans(C[, s44.lag$S - off + 1L, drop = FALSE]),
                                      W = rowMeans(C[, s44.lag$W - off + 1L, drop = FALSE]))
# Everything the tests need from one data set (observed or surrogate):
#   cur  region curves, March base   [region, lag, variant.era]
#   sw   S and W for every row       [row, stat, variant.era]
#   rob  region S and W, Feb/Apr     [region, stat, variant.era.offset]
s44_summ <- function(X) {
  cur <- sw <- rob <- list()
  for (v in s44.var) for (e in names(s44.eras)) {
    k <- paste(v, e, sep = ".")
    C <- s44_curves(X, s44.eras[[e]], era.dt = v == "era.dt")
    cur[[k]] <- C[1:2, , drop = FALSE]
    sw[[k]]  <- s44_SW(C)
    for (o in s44.off[s44.off != 0])
      rob[[paste(k, o, sep = ".")]] <-
        s44_SW(s44_curves(X[1:2, , drop = FALSE], s44.eras[[e]], v == "era.dt", o, K = 13L), o)
  }
  list(cur = simplify2array(cur), sw = simplify2array(sw), rob = simplify2array(rob))
}
s44.obs  <- s44_summ(s44.X)
s44.full <- s44_curves(s44.X[1:2, , drop = FALSE], 1951:2024)   # all base years

# Boxes kept for the maps: March and Dec-Mar SST vary within every era
s44_rowsd <- function(A) sqrt(rowSums((A - rowMeans(A))^2) / (ncol(A) - 1))
s44.sdmin <- do.call(pmin, lapply(s44.eras, function(b)
  do.call(pmin, lapply(c(0L, s44.lag$W), function(k) s44_rowsd(s44.X[, s44_col(b) + k, drop = FALSE])))))
s44.keep <- s44.sdmin[s44.ib] >= 0.05
s44.w    <- cos(s44.box$lat * pi / 180)
message(sprintf("Section 44 maps: %d of %d 1-deg boxes kept (%d held near freezing in an era)",
                sum(s44.keep), length(s44.keep), sum(!s44.keep)))

# Observed differences, rows x (variant, contrast, stat)
s44_stat <- function(sw, st, k) if (st == "D") sw[, "W", k] - sw[, "S", k] else sw[, st, k]
s44_delta <- function(sw, v, cn, st) {
  k <- paste(v, s44.ctr[[cn]], sep = ".")
  s44_stat(sw, st, k[1]) - s44_stat(sw, st, k[2])
}

# Section 33's observed AR(1) trend map on the 1-deg boxes (NA without its cache)
s44.trd <- local({
  f <- "./Data/MOM6_NEP/obs_vs_mom6_AR1_trend_mc.rds"
  if (!file.exists(f)) return(rep(NA_real_, length(s44.box$lon)))
  b <- readRDS(f) %>% filter(source == "obs", var == "sst.ar1.trend") %>%
    mutate(lon = floor(lon) + 0.5, lat = floor(lat) + 0.5) %>%
    group_by(lon, lat) %>% summarise(t = mean(beta), .groups = "drop")
  b$t[match(paste(s44.box$lon, s44.box$lat), paste(b$lon, b$lat))]
})
# Weighted correlation of each column of X with y
s44_wcor <- function(X, y, w) {
  w <- w / sum(w); y <- y - sum(w * y); X <- sweep(X, 2, colSums(w * X))
  colSums(w * X * y) / sqrt(colSums(w * X^2) * sum(w * y^2))
}

# --- Surrogates (cached: the per-box surrogate fields are not kept) --------------
if (file.exists(s44.mc.cache)) {
  message("Loading cached surrogate results: ", s44.mc.cache)
  s44.mc <- readRDS(s44.mc.cache)
} else {
  t0 <- Sys.time()
  s44.FY <- local({
    Y <- aperm(array(s44.X, c(s44.nr, 12, s44.ny)), c(3, 1, 2))   # years x rows x months
    dim(Y) <- c(s44.ny, s44.nr * 12)
    mvfft(Y)
  })
  s44_surrogate <- function(phase = NULL) {
    h  <- (s44.ny - 1L) %/% 2L
    th <- if (is.null(phase)) runif(h, 0, 2 * pi) else phase
    ph <- c(1, exp(1i * th), if (s44.ny %% 2 == 0) 1, rev(exp(-1i * th)))
    S  <- Re(mvfft(s44.FY * ph, inverse = TRUE)) / s44.ny
    S  <- aperm(array(S, c(s44.ny, s44.nr, 12)), c(2, 3, 1))
    dim(S) <- c(s44.nr, 12 * s44.ny)
    s44_dt_cal(S)
  }
  stopifnot(max(abs(s44_surrogate(rep(0, (s44.ny - 1L) %/% 2L)) - s44.X)) < 1e-9)
  old.rng <- RNGkind("L'Ecuyer-CMRG")[1]; set.seed(44)
  cores <- max(1, parallel::detectCores() - 2)
  reps  <- split(seq_len(s44.B), cut(seq_len(s44.B), cores, labels = FALSE))
  res   <- unlist(parallel::mclapply(reps, function(r) lapply(r, function(i) s44_summ(s44_surrogate())),
                                     mc.cores = cores, mc.set.seed = TRUE), recursive = FALSE)
  RNGkind(old.rng)
  stopifnot(length(res) == s44.B)
  sw <- simplify2array(lapply(res, `[[`, "sw"))                  # [row, stat, variant.era, B]

  # Per-box tests: p, field significance (Livezey & Chen 1983), domain mean
  ib <- s44.ib[s44.keep]; w <- s44.w[s44.keep]
  tk <- is.finite(s44.trd[ib - 2]); tr <- s44.trd[ib - 2][tk]
  box <- list(); field <- NULL
  for (v in s44.var) for (cn in names(s44.ctr)) for (st in c("S", "W", "D")) {
    k  <- paste(v, s44.ctr[[cn]], sep = ".")
    ds <- if (st == "D") (sw[ib, "W", k[1], ] - sw[ib, "S", k[1], ]) - (sw[ib, "W", k[2], ] - sw[ib, "S", k[2], ])
          else sw[ib, st, k[1], ] - sw[ib, st, k[2], ]
    ds[!is.finite(ds)] <- 0
    d  <- s44_delta(s44.obs$sw, v, cn, st)[ib]
    p  <- (1 + rowSums(abs(ds) >= abs(d))) / (s44.B + 1)
    # each surrogate's own p, from its rank among the other surrogates
    rk <- t(apply(abs(ds), 1, rank, ties.method = "min"))
    ps <- (1 + s44.B - rk) / s44.B
    share.s <- colSums(w * (ps <= 0.05)) / sum(w)
    share.o <- sum(w * (p <= 0.05)) / sum(w)
    dm.s <- colSums(w * ds) / sum(w); dm.o <- sum(w * d) / sum(w)
    pr.o <- if (any(tk)) s44_wcor(matrix(d[tk]), tr, w[tk]) else NA_real_
    pr.s <- if (any(tk)) s44_wcor(ds[tk, , drop = FALSE], tr, w[tk]) else NA_real_
    box[[paste(v, cn, st, sep = "|")]] <- data.frame(row = ib, variant = v, contrast = cn, stat = st,
                                                     delta = d, pval = p, null.sd = apply(ds, 1, sd))
    field <- bind_rows(field, data.frame(
      variant = v, contrast = cn, stat = st, boxes = length(ib),
      share.positive = sum(w * (d > 0)) / sum(w), domain.mean = dm.o,
      p.domain.mean = (1 + sum(abs(dm.s) >= abs(dm.o))) / (s44.B + 1),
      share.p05 = share.o, share.p05.null.median = median(share.s),
      share.p05.null.q95 = unname(quantile(share.s, 0.95)),
      field.p = (1 + sum(share.s >= share.o)) / (s44.B + 1),
      pattern.r.AR1.trend = pr.o,
      p.pattern = (1 + sum(abs(pr.s) >= abs(pr.o))) / (s44.B + 1)))
  }
  s44.mc <- list(B = s44.B, seed = 44,
                 cur = simplify2array(lapply(res, `[[`, "cur")),   # [region, lag, variant.era, B]
                 rob = simplify2array(lapply(res, `[[`, "rob")),   # [region, stat, variant.era.off, B]
                 swr = sw[1:2, , , , drop = FALSE],               # [region, stat, variant.era, B]
                 box = box, field = field)
  rm(res, sw); gc()
  saveRDS(s44.mc, s44.mc.cache, compress = "xz")
  message(sprintf("Saved: %s (%.1f min)", s44.mc.cache, as.numeric(Sys.time() - t0, units = "mins")))
}
stopifnot(s44.mc$B == s44.B)

# --- Region tests ----------------------------------------------------------------
s44.regs <- c("GOA", "EBS")
s44_k3 <- function(a, k) {               # a[, , k, ...], other dimensions kept
  i <- rep(list(TRUE), length(dim(a))); i[[3]] <- k
  do.call(`[`, c(list(a), i, list(drop = FALSE)))
}
s44.obs.reg <- list(swr = s44.obs$sw[1:2, , , drop = FALSE], rob = s44.obs$rob)
s44_reg_sw <- function(obj, o, k)        # region S and W, [region, stat, 1(, B)]
  if (o == 0L) s44_k3(obj$swr, k) else s44_k3(obj$rob, paste(k, o, sep = "."))
s44_reg_val <- function(a, r, st) {      # a: [region, stat, 1(, B)]
  if (st == "D") a[r, "W", 1, ] - a[r, "S", 1, ] else a[r, st, 1, ]
}
s44_reg_val1 <- function(a, r, st) if (st == "D") a[r, "W", 1] - a[r, "S", 1] else a[r, st, 1]
s44.reg.tests <- NULL
for (bm in names(s44.off)) for (v in s44.var) for (r in 1:2) for (st in c("S", "W", "D")) {
  o <- s44.off[[bm]]
  for (e in names(s44.eras)) {           # each era against the stationary null
    k <- paste(v, e, sep = ".")
    x <- s44_reg_val1(s44_reg_sw(s44.obs.reg, o, k), r, st)
    xs <- s44_reg_val(s44_reg_sw(s44.mc, o, k), r, st)
    s44.reg.tests <- bind_rows(s44.reg.tests, data.frame(
      test = "era vs stationary null", region = s44.regs[r], base.month = bm, variant = v,
      stat = st, comparison = s44.era.lab[[e]], value = x, null.q05 = unname(quantile(xs, 0.05)),
      null.q50 = median(xs), null.q95 = unname(quantile(xs, 0.95)),
      pval = min(1, 2 * min(1 + sum(xs >= x), 1 + sum(xs <= x)) / (s44.B + 1))))
  }
  for (cn in names(s44.ctr)) {
    k  <- paste(v, s44.ctr[[cn]], sep = ".")
    a  <- s44_reg_val1(s44_reg_sw(s44.obs.reg, o, k[1]), r, st)
    b  <- s44_reg_val1(s44_reg_sw(s44.obs.reg, o, k[2]), r, st)
    ds <- s44_reg_val(s44_reg_sw(s44.mc, o, k[1]), r, st) - s44_reg_val(s44_reg_sw(s44.mc, o, k[2]), r, st)
    # leave one base year out of either era
    loo <- unlist(lapply(s44.ctr[[cn]], function(e) sapply(s44.eras[[e]], function(y) {
      val <- function(ee) {
        bs <- if (ee == e) setdiff(s44.eras[[ee]], y) else s44.eras[[ee]]
        sw1 <- s44_SW(s44_curves(s44.X[r, , drop = FALSE], bs, v == "era.dt", o,
                                 K = if (o == 0L) s44.K else 13L, span.of = s44.eras[[ee]]), o)
        if (st == "D") sw1[, "W"] - sw1[, "S"] else sw1[, st]
      }
      setNames(val(s44.ctr[[cn]][1]) - val(s44.ctr[[cn]][2]), paste(e, y))
    })))
    s44.reg.tests <- bind_rows(s44.reg.tests, data.frame(
      test = "era difference", region = s44.regs[r], base.month = bm, variant = v, stat = st,
      comparison = s44.ctr.lab[[cn]], value.a = a, value.b = b, value = a - b,
      null.sd = sd(ds), pval = (1 + sum(abs(ds) >= abs(a - b))) / (s44.B + 1),
      loo.min = min(loo), loo.max = max(loo),
      loo.most.influential = sub("^[^ ]+ ", "", names(loo)[which.max(abs(loo - (a - b)))])))
  }
}
s44.reg.tests <- s44.reg.tests %>% select(test, region, base.month, variant, stat, comparison,
                                          value.a, value.b, value, everything())
message("Section 44 region tests, March base (S = Jul-Sep, W = Dec-Mar, D = W - S):")
print(as.data.frame(s44.reg.tests %>% filter(test == "era difference", base.month == "Mar") %>%
  select(region, variant, stat, comparison, value.a, value.b, value, pval, loo.min, loo.max) %>%
  mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
write.csv(s44.reg.tests, "./Output/H2_test1_lag_acf_region_tests.csv", row.names = FALSE)

# --- Region curves with pointwise null ranges ---------------------------------------
s44.mon <- c("Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec", "Jan", "Feb")
s44.reg.curves <- NULL
for (v in s44.var) for (r in 1:2) {
  for (e in names(s44.eras)) {
    k <- paste(v, e, sep = ".")
    s44.reg.curves <- bind_rows(s44.reg.curves, data.frame(
      type = "era", region = s44.regs[r], variant = v, curve = s44.era.lab[[e]], lag = 0:s44.K,
      value = s44.obs$cur[r, , k],
      null.lo = apply(s44.mc$cur[r, , k, ], 1, quantile, 0.025),
      null.hi = apply(s44.mc$cur[r, , k, ], 1, quantile, 0.975)))
  }
  if (v == "base")
    s44.reg.curves <- bind_rows(s44.reg.curves, data.frame(
      type = "all years", region = s44.regs[r], variant = v, curve = "1951-2026", lag = 0:s44.K,
      value = s44.full[r, ]))
  for (cn in names(s44.ctr)) {
    k  <- paste(v, s44.ctr[[cn]], sep = ".")
    ds <- s44.mc$cur[r, , k[1], ] - s44.mc$cur[r, , k[2], ]
    s44.reg.curves <- bind_rows(s44.reg.curves, data.frame(
      type = "difference", region = s44.regs[r], variant = v, curve = s44.ctr.lab[[cn]], lag = 0:s44.K,
      value = s44.obs$cur[r, , k[1]] - s44.obs$cur[r, , k[2]],
      null.lo = apply(ds, 1, quantile, 0.025), null.hi = apply(ds, 1, quantile, 0.975)))
  }
}
s44.reg.curves <- s44.reg.curves %>%
  mutate(month = s44.mon[lag %% 12 + 1], year = paste("year", lag %/% 12)) %>%
  relocate(month, year, .after = lag)
write.csv(s44.reg.curves, "./Output/H2_test1_lag_acf_region_curves.csv", row.names = FALSE)

# --- Box results and map summary -----------------------------------------------------
s44.box.res <- bind_rows(lapply(s44.mc$box, function(b)
  data.frame(lon = s44.box$lon[b$row - 2], lat = s44.box$lat[b$row - 2],
             variant = b$variant, contrast = b$contrast, stat = b$stat,
             value = b$delta, pval = b$pval, null.sd = b$null.sd) %>%
    mutate(qval = p.adjust(pval, method = "BH"))))
s44.box.lev <- bind_rows(lapply(s44.var, function(v) bind_rows(lapply(names(s44.eras), function(e)
  bind_rows(lapply(c("S", "W", "D"), function(st)
    data.frame(lon = s44.box$lon[s44.keep], lat = s44.box$lat[s44.keep], variant = v,
               contrast = s44.era.lab[[e]], stat = st,
               value = s44_stat(s44.obs$sw, st, paste(v, e, sep = "."))[s44.ib][s44.keep])))))))
write.csv(bind_rows(mutate(s44.box.lev, type = "era level"),
                    mutate(s44.box.res, type = "era difference",
                           contrast = unname(s44.ctr.lab[contrast]))) %>%
            relocate(type, .after = lat) %>% rename(era.or.contrast = contrast),
          "./Output/H2_test1_lag_acf_boxes.csv", row.names = FALSE)
s44.map.summary <- s44.mc$field %>%
  left_join(s44.box.res %>% group_by(variant, contrast, stat) %>%
              summarise(boxes.p05 = sum(pval <= 0.05), boxes.fdr05 = sum(qval <= 0.05), .groups = "drop"),
            by = c("variant", "contrast", "stat")) %>%
  mutate(contrast = unname(s44.ctr.lab[contrast]))
message("Section 44 maps (area-weighted shares; field p from the surrogates):")
print(as.data.frame(mutate(s44.map.summary, across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
write.csv(s44.map.summary, "./Output/H2_test1_lag_acf_map_summary.csv", row.names = FALSE)

# --- Figure 1: region curves (Deser et al. 2003, Fig. 6) -------------------------------
# Top: each era's curve, the all-years curve and the 95% range of a 14-year
# era's curve under the stationary null (pooled over eras). Bottom: 2011-2025
# minus each earlier era, with the null's pointwise 95% range, and the
# window tests' p (S = Jul-Sep, W = Dec-Mar shaded). Base variant.
s44.era.cols <- c("#CC79A7", "#009E73", "#D55E00")      # Okabe-Ito; not the region colours
names(s44.era.cols) <- s44.era.lab
s44.ctr.cols <- setNames(s44.era.cols[s44.era.lab[c("min2000s", "e1980s")]],
                         s44.ctr.lab[c("late.min", "late.1980s")])
s44.mlab <- c("Mar\nyr 0", "Jun", "Sep", "Dec", "Mar\nyr 1", "Jun", "Sep", "Dec", "Mar\nyr 2")
s44.reg.names <- c(GOA = "Gulf of Alaska", EBS = "Eastern Bering Sea")
s44.win <- data.frame(xmin = c(3.5, 8.5), xmax = c(6.5, 12.5))
s44_fig_base <- function() list(
  geom_rect(data = s44.win, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            fill = "grey92", inherit.aes = FALSE),
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.25),
  facet_wrap(~ region, nrow = 1, labeller = labeller(region = s44.reg.names)),
  scale_x_continuous(breaks = seq(0, 24, 3), labels = s44.mlab, expand = expansion(mult = 0.01)),
  theme_grl(),
  theme(legend.key.width = unit(5, "mm"), legend.key.height = unit(3, "mm"),
        legend.text = element_text(size = 7), panel.spacing.x = unit(6, "mm")))
s44.fd <- s44.reg.curves %>% filter(variant == "base") %>%
  mutate(region = factor(region, s44.regs))
s44.band <- s44.fd %>% filter(type == "era") %>% group_by(region, lag) %>% summarise(
  lo = quantile(as.vector(s44.mc$cur[as.character(region[1]) == s44.regs, lag[1] + 1,
                                     paste("base", names(s44.eras), sep = "."), ]), 0.025),
  hi = quantile(as.vector(s44.mc$cur[as.character(region[1]) == s44.regs, lag[1] + 1,
                                     paste("base", names(s44.eras), sep = "."), ]), 0.975),
  .groups = "drop")
s44.lines <- filter(s44.fd, type != "difference") %>%
  mutate(curve = factor(ifelse(type == "all years", "All years, 1951-2026", curve),
                        c(s44.era.lab, "All years, 1951-2026")))
p.s44.top <- ggplot() + s44_fig_base() +
  geom_ribbon(data = s44.band, aes(x = lag, ymin = lo, ymax = hi, fill = "Stationary null, 95% range"),
              alpha = 0.7) +
  geom_line(data = s44.lines, aes(lag, value, colour = curve, linetype = curve), linewidth = 0.5) +
  scale_colour_manual(values = c(s44.era.cols, "All years, 1951-2026" = "black"), name = NULL) +
  scale_linetype_manual(values = c(setNames(rep("solid", 3), s44.era.lab), "All years, 1951-2026" = "22"),
                        name = NULL) +
  scale_fill_manual(values = "grey75", name = NULL) +
  labs(x = NULL, y = "Correlation with March SST", tag = "(a)")
s44.dd <- filter(s44.fd, type == "difference", curve %in% s44.ctr.lab[c("late.min", "late.1980s")]) %>%
  mutate(curve = factor(curve, s44.ctr.lab[c("late.min", "late.1980s")]))
s44.dband <- s44.dd %>% group_by(region, lag) %>%
  summarise(lo = min(null.lo), hi = max(null.hi), .groups = "drop")
s44.ytop <- max(s44.dd$value, s44.dband$hi)
s44.plab <- s44.reg.tests %>%
  filter(test == "era difference", base.month == "Mar", variant == "base", stat %in% c("S", "W"),
         comparison %in% levels(s44.dd$curve)) %>%
  mutate(region = factor(region, s44.regs), curve = factor(comparison, levels(s44.dd$curve)),
         x0 = ifelse(stat == "S", 3.7, 8.7), y = s44.ytop + 0.22 * (2 - as.integer(curve)) + 0.12,
         lab = sprintf("p = %.2f", pval))
p.s44.bot <- ggplot() + s44_fig_base() +
  geom_ribbon(data = s44.dband, aes(x = lag, ymin = lo, ymax = hi), fill = "grey75", alpha = 0.7) +
  geom_line(data = s44.dd, aes(lag, value, colour = curve), linewidth = 0.5) +
  geom_segment(data = s44.plab, aes(x = x0, xend = x0 + 0.7, y = y, yend = y, colour = curve),
               linewidth = 0.6, show.legend = FALSE) +
  geom_text(data = s44.plab, aes(x = x0 + 0.9, y = y, label = lab), hjust = 0, size = 5.5 / .pt) +
  scale_colour_manual(values = s44.ctr.cols, name = NULL) +
  theme(strip.text = element_blank(), strip.background = element_blank()) +
  labs(x = NULL, y = "Difference in correlation", tag = "(b)")
p.s44 <- (p.s44.top / p.s44.bot) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm"),
        legend.margin = margin(0, 0, 0, 0), plot.tag = element_text(size = 9, face = "bold"))
ggsave("./Figures/H2_test1_lag_acf_regions.png", plot = p.s44,
       width = grl.width.full, height = 5.2, dpi = 300, bg = "white")
message("Saved: Figures/H2_test1_lag_acf_regions.png")

# --- Figures 2-3: maps (Deser et al. 2003, Fig. 15), base variant -----------------------
s44_grid <- function(d) d %>% select(lon, lat, beta = value, any_of("qval")) %>%
  complete(lon = seq(160.5, 249.5, 1), lat = seq(20.5, 65.5, 1))
s44_text <- function(txt, rot = 0, size = 8)
  wrap_elements(full = grid::textGrob(txt, rot = rot, gp = grid::gpar(fontsize = size)))
s44_map <- function(d, lim, name, tag, pad = c(0.13, 0.03, 0.10, 0.02))
  ps_regression_map(s44_grid(d), fill.name = name, col.lim = lim, cell.half = 0.5,
                    label.size = 5 / .pt, grat.size = 5.5 / .pt, pad = pad) +
  labs(tag = tag) + theme(plot.tag = element_text(size = 8, face = "bold"),
                          legend.title = element_text(size = 7), legend.text = element_text(size = 6))
s44.asp <- local({
  p <- s44_map(filter(s44.box.res, variant == "base", contrast == "late.min", stat == "S"), 1, "", NULL)
  diff(p$coordinates$limits$x) / diff(p$coordinates$limits$y)
})
s44.stat.lab <- c(S = "Summer level (Jul-Sep)", W = "Winter level (Dec-Mar, next winter)")

# Differences: rows = contrasts with 2011-2025, columns = S and W; q <= 0.05 contour
s44.dm <- filter(s44.box.res, variant == "base", stat %in% c("S", "W"), contrast != "e1980s.min")
s44.dlim <- unname(quantile(abs(s44.dm$value), 0.98))
s44_drow <- function(cn, tags)
  (s44_text(sub(" minus ", "\nminus\n", s44.ctr.lab[[cn]]), rot = 90) |
     s44_map(filter(s44.dm, contrast == cn, stat == "S"), s44.dlim, "Difference in correlation", tags[1]) |
     s44_map(filter(s44.dm, contrast == cn, stat == "W"), s44.dlim, "Difference in correlation", tags[2])) +
  plot_layout(widths = c(0.12, 1, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))
s44.map.h <- (grl.width.full - 0.4) / (2 + 0.12) / s44.asp
s44.hdr2 <- (plot_spacer() | s44_text(s44.stat.lab[["S"]]) | s44_text(s44.stat.lab[["W"]])) +
  plot_layout(widths = c(0.12, 1, 1))
p.s44.map <- wrap_elements(full = s44.hdr2) /
  wrap_elements(full = s44_drow("late.min", c("(a)", "(b)"))) /
  wrap_elements(full = s44_drow("late.1980s", c("(c)", "(d)"))) +
  plot_layout(heights = c(0.2, rep(s44.map.h + 0.6, 2)))
ggsave("./Figures/H2_test1_lag_acf_maps.png", plot = p.s44.map,
       width = grl.width.full, height = 0.2 + 2 * (s44.map.h + 0.6), dpi = 400, bg = "white")
message("Saved: Figures/H2_test1_lag_acf_maps.png")

# Era levels: rows = S and W, columns = eras
s44.lm <- filter(s44.box.lev, variant == "base", stat %in% c("S", "W"))
s44.llim <- min(1, unname(quantile(abs(s44.lm$value), 0.98)))
s44_lrow <- function(st, tags)
  (s44_text(sub(" \\(", "\n(", s44.stat.lab[[st]]), rot = 90, size = 7) |
     s44_map(filter(s44.lm, stat == st, contrast == s44.era.lab[["e1980s"]]), s44.llim,
             "Correlation with March SST", tags[1], pad = c(0.17, 0.03, 0.10, 0.02)) |
     s44_map(filter(s44.lm, stat == st, contrast == s44.era.lab[["min2000s"]]), s44.llim,
             "Correlation with March SST", tags[2], pad = c(0.17, 0.03, 0.10, 0.02)) |
     s44_map(filter(s44.lm, stat == st, contrast == s44.era.lab[["late"]]), s44.llim,
             "Correlation with March SST", tags[3], pad = c(0.17, 0.03, 0.10, 0.02))) +
  plot_layout(widths = c(0.14, 1, 1, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))
s44.map3.h <- (grl.width.full - 0.4) / (3 + 0.14) / s44.asp
s44.hdr3 <- (plot_spacer() | s44_text(s44.era.lab[["e1980s"]]) | s44_text(s44.era.lab[["min2000s"]]) |
               s44_text(s44.era.lab[["late"]])) + plot_layout(widths = c(0.14, 1, 1, 1))
p.s44.lev <- wrap_elements(full = s44.hdr3) /
  wrap_elements(full = s44_lrow("S", c("(a)", "(b)", "(c)"))) /
  wrap_elements(full = s44_lrow("W", c("(d)", "(e)", "(f)"))) +
  plot_layout(heights = c(0.2, rep(s44.map3.h + 0.55, 2)))
ggsave("./Figures/H2_test1_lag_acf_era_maps.png", plot = p.s44.lev,
       width = grl.width.full, height = 0.2 + 2 * (s44.map3.h + 0.55), dpi = 400, bg = "white")
message("Saved: Figures/H2_test1_lag_acf_era_maps.png")

# ============================================================
# SECTION 45: H2 TEST 2 — CLOUD COUPLING WITH AEROSOL AND CIRCULATION CONTROLS
# ============================================================
# Prompt "# H2 test #2" (2026-12-05): test 2 of H2 in
# Docs/Reset_AL_SD_AR1_hypotheses.pdf. H2: a warm winter SST anomaly thins
# the following spring-summer low cloud, the extra sunlight keeps the anomaly
# alive across summer, and this coupling strengthened as SST AR(1) rose.
# Spring-summer cloud is regressed on the previous winter's SST, with
# circulation and aerosol controls, and the question is whether the SST
# coefficient rose across 15-winter windows.
#  Responses, season means in year w:
#    CERES EBAF Ed4.2.1 (downloads.R Section 18; Mar 2000 on, 1 deg): TOA SW
#      cloud radiative effect (CRE; higher = less reflective cloud), surface
#      SW CRE, all-sky net surface SW, and total cloud area (%);
#    ERA5 net surface SW (ssr; model clouds, no aerosol-cloud effects), 1979
#      on, for comparison;
#    CLARA-A3 AVHRR cloud fraction, 1979 on, once downloads.R Section 20 has
#      run (it needs the CDS licence accepted).
#    Under H2 a warmer winter gives higher CRE and SW, and less cloud.
#  Predictor: T, the Nov(w-1)-Mar(w) mean SST (ERA5), as Section 35.
#  Controls, in the response's season:
#    EIS, estimated inversion strength (Wood & Bretherton 2006), per 0.5-deg
#      ocean point from ERA5 700 hPa temperature (downloads.R Section 19), 2 m
#      air and dew-point temperature (NCAR GDEX copy, Section 14) and SLP;
#    omega700, subsidence (ERA5, Section 19; positive = sinking);
#    SLP, local sea-level pressure (ERA5), for the Aleutian Low route
#      (Klavans et al. 2025);
#    log Nd, MODIS droplet number, Apr-Aug, 2003-2022 only (von Salzen et
#      al. 2025's archive, read in Section 43).
#  EIS also carries part of H2 itself (a warm sea weakens the inversion,
#  which thins the cloud), so a coefficient that shrinks when EIS enters is
#  not only circulation. omega700 and SLP without EIS are run too.
#  Seasons: Mar-Aug (main), Apr-Aug (no month shared with the winter),
#  Jun-Aug (ice-free EBS). Regions: GOA, GOA south / north of 55N, EBS, with
#  every gridded field averaged over the ERA5 0.25-deg ocean points in the
#  polygon (cos-latitude weights; coarser grids weighted by the points they
#  hold, as Section 43).
# (a) Windows of 15 winters ending e (winters e-14..e, the windows of the
#     Fig. 2 SST AR(1)): y ~ T (+ controls) with every series detrended
#     within the window (the persistence factor rho, season SST ~ T, is
#     stored with them as response "sst"). CERES windows end 2014-2025, windows with droplet
#     number 2017-2022, ERA5 and CLARA windows 1993-2025.
# (b) The whole period, after a linear detrend (and, as a check, a 10-year
#     high-pass): y ~ T + T x (year / 10) (+ controls), for CERES 2000-2025
#     and, with droplet number, 2003-2022; and the clean-air test
#     y ~ T + log Nd + T x log Nd (+ controls), 2003-2022.
# (c) Feedback strength: (a) and (b) are responses to last winter's SST, so
#     they include how much of the winter anomaly survives into spring-summer
#     (rho, also reported per window), which rises with AR(1) whatever the
#     cause. The monthly lagged-covariance feedback lambda (Frankignoul et
#     al. 1998; Park et al. 2005) divides that out; see (c) below.
# p-values: Freedman-Lane permutation (9999): the model without the tested
# term is fitted, its residuals are permuted among years and added back to
# its fitted values, and the full model is refitted. For the rolling
# coefficients the null is one coefficient for the whole period (fitted with a
# linear trend): it gives p for their correlation with the window SST AR(1)
# and for the change from the first to the last window. Permuting assumes
# annual residuals close to white; their lag-1 r is reported.
# Requires Sections 1 and 43.
#
# Output: ./Output/H2_test2_region_monthly_1950_2026.csv
#         ./Output/H2_test2_region_seasonal.csv
#         ./Output/H2_test2_window_coefficients.csv
#         ./Output/H2_test2_window_vs_AR1.csv
#         ./Output/H2_test2_period_tests.csv
#         ./Output/H2_test2_feedback_lambda_windows.csv
#         ./Output/H2_test2_feedback_lambda_vs_AR1.csv
#         ./Figures/H2_test2_cloud_coupling.png
s45.mon.cache <- "./Output/H2_test2_region_monthly_1950_2026.csv"
s45.pl.file   <- "./Data/ERA5_NP_fields/era5_t_w_700hPa_45_66N_180_240E_1979_2025.nc"
s45.ceres     <- "./Data/CERES/ceres_ebaf421_sw_45_70N_180_240E.rds"
s45.clara     <- "./Data/CLARA_A3/clara_a3_cfc_45_66N_180_240E_1979_2025.rds"
s45.regions   <- c("GOA", "GOA <55N", "GOA >=55N", "EBS")
s45.B <- 9999L

# ERA5 0.25-deg ocean points in the box holding both polygons (as Section 21)
s45_ym <- function(nc) format(as.POSIXct(as.vector(ncvar_get(nc, "valid_time")), origin = "1970-01-01", tz = "UTC"), "%Y%m")
s45_read <- function(f, v, lon.rng = c(182, 236), lat.rng = c(49, 66)) {   # points x months
  nc  <- nc_open(f); on.exit(nc_close(nc))
  lon <- to360(as.vector(ncvar_get(nc, "longitude"))); lat <- as.vector(ncvar_get(nc, "latitude"))
  li  <- which(lon >= lon.rng[1] & lon <= lon.rng[2]); ai <- which(lat >= lat.rng[1] & lat <= lat.rng[2])
  nd  <- length(nc$var[[v]]$dim)
  x   <- ncvar_get(nc, v, start = c(min(li), min(ai), rep(1, nd - 2)),
                   count = c(length(li), length(ai), rep(-1, nd - 2)), collapse_degen = FALSE)
  g   <- expand.grid(lon = lon[li], lat = lat[ai])
  list(lon = g$lon, lat = g$lat, ym = s45_ym(nc), x = matrix(x, nrow = nrow(g)))
}

if (file.exists(s45.mon.cache) && (!file.exists(s45.clara) || "cfc" %in% names(read.csv(s45.mon.cache, nrows = 1)))) {
  message("Loading cached region series: ", s45.mon.cache)
  s45.monthly <- read.csv(s45.mon.cache, check.names = FALSE)
} else {
  sst <- s45_read("./Data/era5_sst_NP_1950_2026.nc", "sst")
  oc  <- !is.na(sst$x[, 1])
  pts <- data.frame(lon = sst$lon[oc], lat = sst$lat[oc])
  gm  <- inpoly_vec(pts$lon, pts$lat, goa.poly$lon, goa.poly$lat)
  mk  <- list(GOA = gm, `GOA <55N` = gm & pts$lat < 55, `GOA >=55N` = gm & pts$lat >= 55,
              EBS = inpoly_vec(pts$lon, pts$lat, ebs.poly$lon, ebs.poly$lat))
  message("Section 45: ERA5 0.25-deg ocean points per region: ", paste(names(mk), sapply(mk, sum), collapse = ", "))
  # Region means of a field on a regular grid (cells x months, cells lon
  # fastest): each cell weighted by the cos-lat-weighted count of the ocean
  # points nearest to it; cells with NA drop out month by month
  s45_gridmean <- function(m, lon, lat) {
    ci <- round((pts$lon - lon[1]) / (lon[2] - lon[1])) + 1
    cj <- round((pts$lat - lat[1]) / (lat[2] - lat[1])) + 1
    ok <- ci >= 1 & ci <= length(lon) & cj >= 1 & cj <= length(lat)
    cell <- (cj - 1) * length(lon) + ci
    sapply(mk, function(k) {
      k <- k & ok
      s <- tapply(cos(pts$lat[k] * pi / 180), cell[k], sum)
      w <- numeric(nrow(m)); w[as.integer(names(s))] <- s
      colSums(m * w, na.rm = TRUE) / colSums((!is.na(m)) * w)
    })
  }
  s45_grid <- function(z) list(lon = sort(unique(z$lon)), lat = unique(z$lat))
  s45_frame <- function(vals, ym, name) {
    data.frame(region = rep(names(mk), each = length(ym)), ym = rep(ym, length(mk)),
               var = name, value = as.vector(vals))
  }
  g25 <- function(z) { gr <- s45_grid(z); s45_gridmean(z$x, gr$lon, gr$lat) }
  out <- list(s45_frame(g25(sst) - 273.15, sst$ym, "sst"))
  rm(sst); gc()
  # ERA5 net surface SW (J m-2 per day -> W m-2) and SLP (Pa -> hPa)
  ssr <- lapply(c("1950_2025", "2026_update"), function(p) s45_read(sprintf("./Data/ERA5_NP_fields/era5_ssr_NP_%s.nc", p), "ssr"))
  stopifnot(identical(ssr[[1]]$lon, ssr[[2]]$lon), identical(ssr[[1]]$lat, ssr[[2]]$lat))
  ssr <- list(lon = ssr[[1]]$lon, lat = ssr[[1]]$lat, ym = c(ssr[[1]]$ym, ssr[[2]]$ym), x = cbind(ssr[[1]]$x, ssr[[2]]$x) / 86400)
  out <- c(out, list(s45_frame(g25(ssr), ssr$ym, "sw.era5"))); rm(ssr)
  slp <- s45_read("./Data/era5_slp_NP_1950_2026.nc", "msl"); slp$x <- slp$x / 100
  out <- c(out, list(s45_frame(g25(slp), slp$ym, "slp")))
  # 700 hPa temperature and omega
  t7 <- s45_read(s45.pl.file, "t"); w7 <- s45_read(s45.pl.file, "w")
  out <- c(out, list(s45_frame(g25(w7), w7$ym, "omega700")))
  # EIS per 0.5-deg GDEX ocean point (Wood & Bretherton 2006, their eqs. 4-5;
  # LCL from Lawrence 2005, 125 m per K of dew-point depression)
  gd <- readRDS("./Data/ERA5_NP_fields/era5_gdex_GOA_EBS_monthly_1979_2025.rds")
  stopifnot(identical(gd$ym, t7$ym))
  key <- function(lon, lat) paste(round(lon, 2), round(lat, 2))
  it  <- match(key(gd$lon, gd$lat), key(t7$lon, t7$lat)); is <- match(key(gd$lon, gd$lat), key(slp$lon, slp$lat))
  stopifnot(!anyNA(it), !anyNA(is))
  T0 <- gd$x$t2m; Td <- gd$x$d2m; T7 <- t7$x[it, ]; p0 <- slp$x[is, match(gd$ym, slp$ym)]
  kap <- 287.04 / 1004.6; Tm <- (T0 + T7) / 2
  es  <- 6.112 * exp(17.67 * (Tm - 273.15) / (Tm - 29.65)); qs <- 0.622 * es / (850 - es)
  Gm  <- 9.81 / 1004.6 * (1 - (1 + 2.5e6 * qs / (287.04 * Tm)) / (1 + 2.5e6^2 * qs / (1004.6 * 461.5 * Tm^2)))
  lts <- T7 * (1000 / 700)^kap - T0 * (1000 / p0)^kap
  eis <- lts - Gm * (287.04 * Tm / 9.81 * log(p0 / 700) - 125 * (T0 - Td))
  sea <- !is.na(gd$x$ci[, 1])                              # GDEX ice cover is defined over the ocean only
  eis[!sea, ] <- NA; lts[!sea, ] <- NA
  gg <- s45_grid(gd)
  out <- c(out, list(s45_frame(s45_gridmean(eis, gg$lon, gg$lat), gd$ym, "eis"),
                     s45_frame(s45_gridmean(lts, gg$lon, gg$lat), gd$ym, "lts")))
  rm(t7, w7, slp, gd, T0, Td, T7, p0, Tm, es, qs, Gm, lts, eis); gc()
  # CERES (1 deg, lon x lat x month)
  ce <- readRDS(s45.ceres)
  ce.vars <- c(cre.toa = "toa_cre_sw_mon", cre.sfc = "sfc_cre_net_sw_mon", sw.ceres = "sfc_net_sw_all_mon",
               cld.ceres = "cldarea_total_daynight_mon")
  for (nm in names(ce.vars))
    out <- c(out, list(s45_frame(s45_gridmean(matrix(ce[[ce.vars[[nm]]]], ncol = length(ce$ym)), ce$lon, ce$lat),
                                 ce$ym, nm)))
  rm(ce)
  # CLARA-A3 (when downloaded): every cfc variable
  if (file.exists(s45.clara)) {
    cl <- readRDS(s45.clara)
    for (v in grep("^cfc", names(cl), value = TRUE))
      out <- c(out, list(s45_frame(s45_gridmean(matrix(cl[[v]], ncol = length(cl$ym)), to360(cl$lon), cl$lat), cl$ym, v)))
    rm(cl)
  }
  s45.monthly <- bind_rows(out) %>%
    mutate(year = as.integer(substr(ym, 1, 4)), month = as.integer(substr(ym, 5, 6))) %>%
    select(-ym) %>% pivot_wider(names_from = var, values_from = value) %>%
    arrange(region, year, month) %>% as.data.frame()
  write.csv(s45.monthly, s45.mon.cache, row.names = FALSE)
  message("Saved: ", s45.mon.cache)
  rm(out); gc()
}

# --- Season means per year --------------------------------------------------
s45.seasons <- list(`Mar-Aug` = 3:8, `Apr-Aug` = 4:8, `Jun-Aug` = 6:8)
s45.resp <- c(cre.toa = "CERES TOA SW CRE", cre.sfc = "CERES surface SW CRE",
              sw.ceres = "CERES net surface SW", cld.ceres = "CERES cloud area",
              sw.era5 = "ERA5 net surface SW")
s45.cfc  <- grep("^cfc", names(s45.monthly), value = TRUE)
if (length(s45.cfc)) s45.resp <- c(s45.resp, setNames(paste("CLARA-A3", s45.cfc), s45.cfc))
s45.h2   <- ifelse(grepl("^(cld|cfc)", names(s45.resp)), -1, 1)      # sign H2 predicts
names(s45.h2) <- names(s45.resp)
s45.ctrl.vars <- c("eis", "lts", "omega700", "slp")
s45.win <- s45.monthly %>%
  filter(month %in% c(11, 12, 1:3)) %>%
  mutate(year = ifelse(month >= 11, year + 1L, year)) %>%
  group_by(region, year) %>% summarise(n = n(), T = mean(sst), .groups = "drop") %>%
  filter(n == 5) %>% select(-n)
s45.nd <- s43.monthly %>% filter(var == "Nd", region %in% s45.regions, month %in% 4:8) %>%
  group_by(region, year) %>% summarise(lnd = log(mean(value)), .groups = "drop")
s45.seas <- bind_rows(lapply(names(s45.seasons), function(s) {
  mo <- s45.seasons[[s]]
  s45.monthly %>% filter(month %in% mo) %>% group_by(region, year) %>%
    summarise(across(all_of(c(names(s45.resp), s45.ctrl.vars, "sst")),
                     ~ if (sum(!is.na(.x)) == length(mo)) mean(.x, na.rm = TRUE) else NA_real_),
              .groups = "drop") %>%
    mutate(season = s)
})) %>%
  inner_join(s45.win, by = c("region", "year")) %>%
  left_join(s45.nd, by = c("region", "year")) %>%
  arrange(season, region, year) %>% as.data.frame()
write.csv(s45.seas, "./Output/H2_test2_region_seasonal.csv", row.names = FALSE)

# Window SST AR(1), as Fig. 2 (complete Nov-Mar winters, detrended over the
# record, 15-winter right-aligned windows); GOA and EBS should match Fig. 2
s45.ar1 <- s45.win %>% group_by(region) %>% arrange(year, .by_group = TRUE) %>%
  mutate(ar1 = roll_ar1_right(detrend_lin(T))) %>% ungroup() %>% select(region, end = year, ar1)
if (exists("fig2.roll")) {
  chk <- inner_join(s45.ar1, fig2.roll, by = c("region", end = "year")) %>% filter(!is.na(ar1.y))
  message("Section 45 window AR(1) vs Fig. 2: max |diff| = ", signif(max(abs(chk$ar1.x - chk$ar1.y)), 3))
}

# --- Models ------------------------------------------------------------------
s45.models <- list(sst = character(0), dyn = c("omega700", "slp"), circ = c("eis", "omega700", "slp"),
                   nd = "lnd", full = c("eis", "omega700", "slp", "lnd"))
s45.model.lab <- c(sst = "SST only", dyn = "+ omega700, SLP", circ = "+ EIS, omega700, SLP",
                   nd = "+ droplet number", full = "+ EIS, omega700, SLP, droplet number")
# Permutation index matrices (n x B), one per sample size, shared by all tests
set.seed(45)
s45.perm <- list()
s45_perm <- function(n) {
  k <- as.character(n)
  if (is.null(s45.perm[[k]])) s45.perm[[k]] <<- replicate(s45.B, sample.int(n))
  s45.perm[[k]]
}
# Freedman-Lane test of the last column of Xf (Xf = reduced design + tested column)
s45_fl <- function(y, Xf) {
  n <- length(y); p <- ncol(Xf)
  XtXi <- solve(crossprod(Xf))
  tval <- function(Y) {
    C <- XtXi %*% crossprod(Xf, Y); R <- Y - Xf %*% C
    C[p, ] / sqrt(colSums(R^2) / (n - p) * XtXi[p, p])
  }
  fr <- lm.fit(Xf[, -p, drop = FALSE], y)
  t.obs <- tval(matrix(y))
  t.null <- tval((y - fr$residuals) + matrix(fr$residuals[s45_perm(n)], n))
  full <- lm.fit(Xf, y)
  data.frame(estimate = full$coefficients[p], se = full$coefficients[p] / t.obs, t = t.obs,
             p.ols = 2 * pt(-abs(t.obs), n - p), p.perm = (1 + sum(abs(t.null) >= abs(t.obs))) / (s45.B + 1),
             n = n, resid.r1 = { r <- full$residuals; sum(r[-1] * r[-n]) / sum(r^2) })
}
s45_hp <- function(x, yr) x - fitted(loess(x ~ yr, span = min(1, 10 / length(yr)), degree = 1))

# One region, response and season: the years from 1979 (ERA5 controls) with
# every column the model needs
s45_frame_of <- function(reg, v, s, ctrl) {
  x <- s45.seas[s45.seas$region == reg & s45.seas$season == s & s45.seas$year >= 1979, ]
  d <- data.frame(year = x$year, y = x[[v]], T = x$T, x[, s45.ctrl.vars], lnd = x$lnd)
  d[complete.cases(d[, c("y", "T", ctrl)]), ]
}

# --- (a) Rolling windows -----------------------------------------------------
# For window rows k of the full-period frame d, b_T = A[k, ] %*% y, with
# A's row the T row of (X'X)^-1 X' for X = (1, year, T, controls) in the
# window (equivalent to detrending every series within the window).
s45_windows <- function(d, ctrl) {
  ends <- d$year[d$year - 14 >= min(d$year)]
  ends <- ends[sapply(ends, function(e) all((e - 14):e %in% d$year))]
  if (!length(ends)) return(NULL)
  A <- matrix(0, length(ends), nrow(d)); se <- numeric(length(ends))
  for (i in seq_along(ends)) {
    k <- which(d$year >= ends[i] - 14 & d$year <= ends[i])
    X <- cbind(1, d$year[k] - mean(d$year[k]), d$T[k], as.matrix(d[k, ctrl, drop = FALSE]))
    XtXi <- solve(crossprod(X)); A[i, k] <- (XtXi %*% t(X))[3, ]
    r <- d$y[k] - X %*% (XtXi %*% crossprod(X, d$y[k]))
    se[i] <- sqrt(sum(r^2) / (length(k) - ncol(X)) * XtXi[3, 3])
  }
  list(end = ends, A = A, b = as.vector(A %*% d$y), se = se)
}
s45.wcoef <- list(); s45.wtest <- list()
for (reg in s45.regions) for (v in names(s45.resp)) for (s in names(s45.seasons)) for (m in names(s45.models)) {
  ctrl <- s45.models[[m]]
  d <- s45_frame_of(reg, v, s, ctrl)
  w <- s45_windows(d, ctrl)
  if (is.null(w)) next
  key <- paste(reg, v, s, m, sep = "|")
  ar <- s45.ar1$ar1[match(paste(reg, w$end), paste(s45.ar1$region, s45.ar1$end))]
  s45.wcoef[[key]] <- data.frame(region = reg, response = v, season = s, model = m, end = w$end,
                                 b = w$b, se = w$se, ar1 = ar)
  if (length(w$end) < 3) next
  # Null: one coefficient for the whole period, with a linear trend
  X0 <- cbind(1, d$year, d$T, as.matrix(d[, ctrl, drop = FALSE]))
  f0 <- lm.fit(X0, d$y)
  Bn <- w$A %*% ((d$y - f0$residuals) + matrix(f0$residuals[s45_perm(nrow(d))], nrow(d)))
  r.obs <- cor(w$b, ar); r.null <- cor(Bn, ar)[, 1]
  dl.obs <- w$b[length(w$b)] - w$b[1]; dl.null <- Bn[nrow(Bn), ] - Bn[1, ]
  s45.wtest[[key]] <- data.frame(region = reg, response = v, season = s, model = m,
                                 windows = length(w$end), first.end = min(w$end), last.end = max(w$end),
                                 b.first = w$b[1], b.last = w$b[length(w$b)], change = dl.obs,
                                 p.change = (1 + sum(abs(dl.null) >= abs(dl.obs))) / (s45.B + 1),
                                 r.ar1 = r.obs, p.r.ar1 = (1 + sum(abs(r.null) >= abs(r.obs))) / (s45.B + 1),
                                 b.period = f0$coefficients[3],
                                 resid.r1 = { r <- f0$residuals; sum(r[-1] * r[-length(r)]) / sum(r^2) })
}
s45.wcoef <- bind_rows(s45.wcoef); s45.wtest <- bind_rows(s45.wtest)
# The persistence factor: the season's mean SST regressed on last winter's SST,
# per window (so the coefficients above are about lambda x rho)
s45.rho <- bind_rows(lapply(s45.regions, function(reg) bind_rows(lapply(names(s45.seasons), function(s) {
  x <- s45.seas[s45.seas$region == reg & s45.seas$season == s & s45.seas$year >= 1979, ]
  d <- data.frame(year = x$year, y = x$sst, T = x$T)
  w <- s45_windows(d[complete.cases(d), ], character(0))
  data.frame(region = reg, response = "sst", season = s, model = "sst", end = w$end, b = w$b, se = w$se,
             ar1 = s45.ar1$ar1[match(paste(reg, w$end), paste(s45.ar1$region, s45.ar1$end))])
}))))
s45.wcoef <- bind_rows(s45.wcoef, s45.rho)
write.csv(s45.wcoef, "./Output/H2_test2_window_coefficients.csv", row.names = FALSE)
write.csv(s45.wtest, "./Output/H2_test2_window_vs_AR1.csv", row.names = FALSE)

# --- (b) Whole-period tests ----------------------------------------------------
s45.periods <- list(`2000-2025` = 2000:2025, `2003-2022` = 2003:2022, `1979-2025` = 1979:2025)
s45.ptest <- list()
# EIS itself as a response (models without EIS, term T only): does a warm
# winter weaken the following spring-summer inversion, as H2's mechanism needs?
for (reg in s45.regions) for (v in c(names(s45.resp), "eis")) for (s in names(s45.seasons)) for (pn in names(s45.periods))
  for (flt in c("detrended", "high-pass 10 yr")) for (m in names(s45.models)) {
  ctrl <- s45.models[[m]]
  if (pn != "2003-2022" && "lnd" %in% ctrl) next
  if (v == "eis" && "eis" %in% ctrl) next
  d <- s45_frame_of(reg, v, s, ctrl); d <- d[d$year %in% s45.periods[[pn]], ]
  if (nrow(d) != length(s45.periods[[pn]])) next               # whole periods only
  for (cl in c("y", "T", ctrl))
    d[[cl]] <- if (flt == "detrended") detrend_lin(d[[cl]]) else s45_hp(d[[cl]], d$year)
  Z  <- as.matrix(d[, ctrl, drop = FALSE]); tdec <- (d$year - mean(d$year)) / 10
  base <- cbind(1, Z)
  tests <- list(T = cbind(base, d$T), `T x decade` = cbind(base, d$T, d$T * tdec))
  if ("lnd" %in% ctrl) tests$`T x log Nd` <- cbind(base, d$T, d$T * (d$lnd - mean(d$lnd)))
  if (v == "eis") tests <- tests["T"]
  for (tn in names(tests))
    s45.ptest[[paste(reg, v, s, pn, flt, m, tn, sep = "|")]] <-
      cbind(data.frame(region = reg, response = v, season = s, period = pn, filter = flt, model = m, term = tn),
            s45_fl(d$y, tests[[tn]]))
}
s45.ptest <- bind_rows(s45.ptest); rownames(s45.ptest) <- NULL
write.csv(s45.ptest, "./Output/H2_test2_period_tests.csv", row.names = FALSE)

# --- (c) Feedback strength without the persistence factor --------------------
# The coefficients in (a) and (b) are responses to last winter's SST. They
# equal the cloud response per K of the spring-summer SST times the share of
# the winter anomaly that survives into spring and summer, and that share is
# the persistence H2 is meant to explain (test 1: it rose). So they can rise
# with AR(1) whatever raised the persistence. The feedback itself is
# estimated from monthly anomalies by the lagged-covariance method
# (Frankignoul et al. 1998; Park et al. 2005, J. Climate):
#   lambda = cov(y(t), T(t - tau)) / cov(T(t), T(t - tau)),
# months t in Apr-Aug (and Jun-Aug), SST tau = 1 or 2 months earlier (same
# year), W m-2 per K of SST; positive = more sunlight over warmer water (H2).
# Per 15-winter window, every calendar month's series is detrended within the
# window. Null for the link with window SST AR(1): one lambda for the whole
# period, y* = lambda * T(t) + residuals of whole years permuted among years.
s45.fb.months <- list(`Apr-Aug` = 4:8, `Jun-Aug` = 6:8)
s45_fb_prep <- function(reg, v) {
  d <- s45.monthly[s45.monthly$region == reg & s45.monthly$year >= 1979, c("year", "month", "sst", v)]
  yrs <- sort(unique(d$year))
  Y <- T <- matrix(NA_real_, length(yrs), 12, dimnames = list(yrs, NULL))
  Y[cbind(match(d$year, yrs), d$month)] <- d[[v]]; T[cbind(match(d$year, yrs), d$month)] <- d$sst
  list(years = yrs, Y = Y, T = T)
}
s45_cal_detrend <- function(M, yrs) {                  # per calendar month, linear in year
  X <- cbind(1, yrs - mean(yrs)); M - X %*% solve(crossprod(X), crossprod(X, M))
}
s45.fb <- list(); s45.fbtest <- list()
for (reg in s45.regions) for (v in intersect(c("sw.ceres", "cre.toa", "cld.ceres", "sw.era5", s45.cfc), names(s45.resp)))
  for (sn in names(s45.fb.months)) for (tau in 1:2) {
  mo <- s45.fb.months[[sn]]; z <- s45_fb_prep(reg, v)
  ok <- rowSums(is.na(z$Y[, mo, drop = FALSE])) == 0 & rowSums(is.na(z$T[, c(mo - tau, mo)])) == 0
  yrs <- z$years[ok]; Y <- z$Y[ok, , drop = FALSE]; T <- z$T[ok, , drop = FALSE]
  if (length(yrs) < 15 || any(diff(yrs) != 1)) next
  ends <- yrs[yrs - 14 >= min(yrs)]
  A <- matrix(0, length(ends), length(yrs) * length(mo))   # lambda_w = A[w, ] %*% vec(Y[, mo])
  for (i in seq_along(ends)) {
    k <- which(yrs >= ends[i] - 14 & yrs <= ends[i])
    Tw <- s45_cal_detrend(T[k, , drop = FALSE], yrs[k])
    D  <- sum(Tw[, mo] * Tw[, mo - tau])
    a  <- matrix(0, length(yrs), length(mo)); a[k, ] <- Tw[, mo - tau] / D
    A[i, ] <- as.vector(a)
  }
  Ya <- s45_cal_detrend(Y, yrs)[, mo, drop = FALSE]; Ta <- s45_cal_detrend(T, yrs)
  lam.w <- as.vector(A %*% as.vector(Y[, mo]))
  lam.all <- sum(Ya * Ta[, mo - tau]) / sum(Ta[, mo] * Ta[, mo - tau])
  ar <- s45.ar1$ar1[match(paste(reg, ends), paste(s45.ar1$region, s45.ar1$end))]
  key <- paste(reg, v, sn, tau, sep = "|")
  s45.fb[[key]] <- data.frame(region = reg, response = v, months = sn, tau = tau, end = ends, lambda = lam.w, ar1 = ar)
  if (length(ends) < 3) next
  E <- Ya - lam.all * Ta[, mo, drop = FALSE]
  P <- s45_perm(length(yrs))
  Ys <- sapply(seq_len(s45.B), function(b) as.vector(lam.all * Ta[, mo, drop = FALSE] + E[P[, b], , drop = FALSE]))
  Ln <- A %*% Ys
  r.obs <- cor(lam.w, ar); r.null <- cor(Ln, ar)[, 1]
  dl <- lam.w[length(lam.w)] - lam.w[1]; dl.null <- Ln[nrow(Ln), ] - Ln[1, ]
  s45.fbtest[[key]] <- data.frame(region = reg, response = v, months = sn, tau = tau, windows = length(ends),
                                  first.end = min(ends), lambda.period = lam.all,
                                  lambda.first = lam.w[1], lambda.last = lam.w[length(lam.w)],
                                  change = dl, p.change = (1 + sum(abs(dl.null) >= abs(dl))) / (s45.B + 1),
                                  r.ar1 = r.obs, p.r.ar1 = (1 + sum(abs(r.null) >= abs(r.obs))) / (s45.B + 1))
}
s45.fb <- bind_rows(s45.fb); s45.fbtest <- bind_rows(s45.fbtest)
write.csv(s45.fb, "./Output/H2_test2_feedback_lambda_windows.csv", row.names = FALSE)
write.csv(s45.fbtest, "./Output/H2_test2_feedback_lambda_vs_AR1.csv", row.names = FALSE)

# --- Console summary ---------------------------------------------------------
s45_show <- function(x) print(as.data.frame(mutate(x, across(where(is.double), ~ signif(.x, 3)))), row.names = FALSE)
message("Section 45 (b): Mar-Aug coupling to last winter's SST, whole period, detrended (per K; T x decade per K per decade)")
s45_show(s45.ptest %>% filter(season == "Mar-Aug", filter == "detrended", response %in% c("cre.toa", "sw.ceres", "cld.ceres", "sw.era5"),
                              period != "1979-2025" | response %in% c("sw.era5", s45.cfc)) %>%
           select(region, response, period, model, term, estimate, se, p.ols, p.perm, resid.r1) %>%
           arrange(response, region, period, term, model))
message("Section 45 (a): rolling coefficients vs window SST AR(1), Mar-Aug")
s45_show(s45.wtest %>% filter(season == "Mar-Aug") %>%
           select(region, response, model, windows, first.end, b.first, b.last, change, p.change, r.ar1, p.r.ar1, resid.r1) %>%
           arrange(response, region, model))
message("Section 45 (c): monthly lagged-covariance feedback lambda (W m-2 K-1) vs window SST AR(1)")
s45_show(s45.fbtest %>% filter(region %in% c("GOA", "EBS")) %>% arrange(response, region, months, tau))
message("Section 45: persistence factor rho (Mar-Aug SST per K of last winter's SST), ERA5 windows")
s45_show(s45.rho %>% filter(season == "Mar-Aug") %>% group_by(region) %>%
           summarise(r.ar1 = cor(b, ar1), min.window.rho = b[end == 2005], late.rho = mean(b[end >= 2016]),
                     rho.1993 = b[end == 1993], .groups = "drop"))
message("Section 45: spring-summer EIS on last winter's SST (K per K), detrended")
s45_show(s45.ptest %>% filter(response == "eis", filter == "detrended", model == "sst", period != "2003-2022") %>%
           select(region, season, period, estimate, se, p.perm))

# --- Figure: lagged response, feedback strength, and the controls --------------
# (a) Mar-Aug net surface SW (ERA5, CERES) and CERES TOA SW CRE regressed on
# last winter's SST, SST-only model, per 15-winter window, +/- 1 SE.
# (b) The feedback itself: monthly lagged-covariance lambda, Apr-Aug, tau = 1.
# Panel text: correlation with the window SST AR(1), permutation p.
# (c) The CERES TOA SW CRE coefficient of (a) with each set of controls.
s45.fig.reg <- c(GOA = "GOA", EBS = "EBS")
s45.fig.src <- c(sw.era5 = "ERA5 net surface SW", sw.ceres = "CERES net surface SW", cre.toa = "CERES TOA SW CRE")
s45.src.cols <- c("ERA5 net surface SW" = "grey60", "CERES net surface SW" = "black", "CERES TOA SW CRE" = "#CC79A7")
s45_src <- function(d) d %>% filter(region %in% names(s45.fig.reg), response %in% names(s45.fig.src)) %>%
  mutate(src = factor(s45.fig.src[response], s45.fig.src), region = factor(region, names(s45.fig.reg)))
s45_rtxt <- function(d) d %>% filter(region %in% names(s45.fig.reg), response %in% c("sw.era5", "sw.ceres")) %>%
  mutate(region = factor(region, names(s45.fig.reg)), response = factor(response, c("sw.era5", "sw.ceres"))) %>%
  arrange(region, response) %>% group_by(region) %>%
  summarise(lab = paste0("r with window SST AR(1), net surface SW:\n",
                         paste(sprintf("%s %.2f (p = %.2f)", c(sw.era5 = "ERA5", sw.ceres = "CERES")[as.character(response)],
                                       r.ar1, p.r.ar1), collapse = "; ")), .groups = "drop")
s45.f1 <- s45_src(filter(s45.wcoef, season == "Mar-Aug", model == "sst"))
s45.f1.txt <- s45_rtxt(filter(s45.wtest, season == "Mar-Aug", model == "sst"))
s45.f2 <- s45_src(filter(s45.fb, months == "Apr-Aug", tau == 1)) %>% rename(b = lambda)
s45.f2.txt <- s45_rtxt(filter(s45.fbtest, months == "Apr-Aug", tau == 1))
s45.mod.show <- c(sst = "SST only", dyn = "+ omega700, SLP", circ = "+ EIS, omega700, SLP", nd = "+ droplet number")
s45.mod.cols <- c("SST only" = "#CC79A7", "+ omega700, SLP" = "grey50", "+ EIS, omega700, SLP" = "#009E73",
                  "+ droplet number" = "#D55E00")
s45.f3 <- s45.wcoef %>% filter(season == "Mar-Aug", response == "cre.toa", model %in% names(s45.mod.show),
                               region %in% names(s45.fig.reg)) %>%
  mutate(mod = factor(s45.mod.show[model], s45.mod.show), region = factor(region, names(s45.fig.reg)))
s45_zero <- function() geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.25)
s45_theme <- function(strips = TRUE) theme_grl() +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.5, "mm"),
        legend.key.height = unit(3, "mm"), plot.tag = element_text(size = 8, face = "bold"),
        plot.margin = margin(2, 4, 2, 2)) +
  (if (strips) theme() else theme(strip.text = element_blank(), strip.background = element_blank()))
s45_row <- function(d, txt, ylab, tag, strips, legend, ribbon = TRUE) {
  ggplot(d, aes(end, b, colour = src, fill = src)) + s45_zero() +
    (if (ribbon) geom_ribbon(aes(ymin = b - se, ymax = b + se), alpha = 0.12, colour = NA)) +
    geom_line(linewidth = 0.45) + geom_point(size = 0.55) +
    geom_text(data = txt, aes(x = -Inf, y = Inf, label = lab), hjust = -0.03, vjust = 1.2, size = 2.0,
              lineheight = 0.95, colour = "black", inherit.aes = FALSE) +
    facet_wrap(~ region, nrow = 1, scales = "free_y") +
    scale_colour_manual(values = s45.src.cols, name = NULL, drop = FALSE) +
    scale_fill_manual(values = s45.src.cols, name = NULL, drop = FALSE) +
    scale_x_continuous(breaks = seq(1995, 2025, 5), limits = c(1993, 2025), expand = expansion(mult = 0.01)) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.3))) +
    labs(x = NULL, y = ylab, tag = tag) + s45_theme(strips) +
    (if (legend) theme() else theme(legend.position = "none"))
}
p.s45a <- s45_row(s45.f1, s45.f1.txt, expression(atop("Response to last winter's", "SST (W m"^-2*" K"^-1*")")), "(a)", TRUE, FALSE)
p.s45b <- s45_row(s45.f2, s45.f2.txt, expression(atop("Feedback "*lambda*", Apr-Aug", "(W m"^-2*" K"^-1*")")), "(b)", FALSE, TRUE,
                  ribbon = FALSE) + labs(x = "Last winter of 15-winter window")
p.s45c <- ggplot(s45.f3, aes(end, b, colour = mod)) + s45_zero() +
  geom_line(linewidth = 0.45) + geom_point(size = 0.55) +
  facet_wrap(~ region, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = s45.mod.cols, name = NULL) +
  scale_x_continuous(breaks = seq(2014, 2025, 2), expand = expansion(mult = 0.02)) +
  labs(x = "Last winter of 15-winter window",
       y = expression(atop("CERES TOA SW CRE response", "to last winter's SST (W m"^-2*" K"^-1*")")), tag = "(c)") +
  s45_theme(FALSE)
p.s45 <- p.s45a / p.s45b / p.s45c + plot_layout(heights = c(1, 1, 1))
ggsave("./Figures/H2_test2_cloud_coupling.png", plot = p.s45, width = grl.width.full, height = 6.6, dpi = 300, bg = "white")
message("Saved: Figures/H2_test2_cloud_coupling.png")
