# Two PNGs for one address: a summary card and a step-by-step explainer of
# how the modeled noise number for that address is made.
#
#   Rscript address_card.R "5700 S Cicero Ave, Chicago, IL 60638"
#   Rscript address_card.R "5700 S Cicero Ave" --latlon 41.7868,-87.7416
#
# Options:
#   --latlon LAT,LON  place the address from coordinates. Without this the
#                     address text is sent to the US Census geocoder.
#   --year YYYY       year shown on the card (default: latest year in the data)
#   --label TEXT      name printed on the card (default: text before the first comma)
#   --out DIR         output folder (default: output/address_cards)
#
# Reads docs/data.js (written by build_tutorial_data.R) for monitors, readings,
# assumed points, study boxes and the hold-one-out results, and
# input/anms_report_readings.csv for monthly values. Run from the repo root.
#
# Model: ordinary kriging, one fit per year, on that year's monitors plus the
# assumed points. Variogram settings are the "refit" in build_tutorial_data.R
# (exponential, 3,000 ft bins to 60,000 ft, starting values from the data).
# Everything at the address is a model estimate and is labeled that way.
# The script stops if the address is outside both study areas.

suppressPackageStartupMessages({
  library(sf); library(dplyr); library(gstat); library(jsonlite)
  library(ggplot2); library(ggrepel); library(patchwork); library(ragg)
})
T0 <- Sys.time()
tick <- function(what) cat(sprintf("%5.1fs  %s\n", as.numeric(difftime(Sys.time(), T0, units = "secs")), what))

# ---- Arguments ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
opt <- list(latlon = NULL, year = NULL, label = NULL, out = "output/address_cards")
pos <- character(0); i <- 1
while (i <= length(args)) {
  a <- args[i]
  if (a %in% c("--latlon", "--year", "--label", "--out")) {
    opt[[sub("^--", "", a)]] <- args[i + 1]; i <- i + 2
  } else { pos <- c(pos, a); i <- i + 1 }
}
if (length(pos) != 1) stop('usage: Rscript address_card.R "ADDRESS" [--latlon LAT,LON] [--year YYYY] [--label TEXT] [--out DIR]')
address <- pos
label <- if (is.null(opt$label)) trimws(strsplit(address, ",")[[1]][1]) else opt$label
slug <- gsub("^_|_$", "", gsub("[^a-z0-9]+", "_", tolower(label)))

if (!is.null(opt$latlon)) {
  ll <- as.numeric(strsplit(opt$latlon, ",")[[1]])
  stopifnot(length(ll) == 2, !any(is.na(ll)))
  lat <- ll[1]; lon <- ll[2]
  placed_note <- "Address placed from supplied coordinates."
} else {
  u <- paste0("https://geocoding.geo.census.gov/geocoder/locations/onelineaddress?address=",
              utils::URLencode(address, reserved = TRUE), "&benchmark=Public_AR_Current&format=json")
  g <- fromJSON(u, simplifyVector = FALSE)$result$addressMatches
  if (!length(g)) stop("The Census geocoder found no match for: ", address, ". Pass --latlon LAT,LON instead.")
  lon <- g[[1]]$coordinates$x; lat <- g[[1]]$coordinates$y
  cat("geocoded to:", g[[1]]$matchedAddress, "\n")
  placed_note <- "Address placed with the US Census geocoder."
}
addr <- st_transform(st_sfc(st_point(c(lon, lat)), crs = 4326), 3435)
A <- st_coordinates(addr)[1, ]; names(A) <- c("x", "y")

# ---- Data -----------------------------------------------------------------
N <- fromJSON(sub(";\\s*$", "", sub("^window.NOISE = ", "", paste(readLines("docs/data.js", warn = FALSE), collapse = ""))))
mon <- N$monitors; rd <- N$readings; loc <- N$locations
loc$from[is.na(loc$from)] <- -Inf; loc$to[is.na(loc$to)] <- Inf
an <- N$anchors %>% transmute(site, airport = kind, noise, x, y)
poly <- function(m) st_sfc(st_polygon(list(rbind(m, m[1, ]))), crs = 3435)
ohare_box <- poly(N$boxes$ohare); midway_box <- poly(N$boxes$midway)
area <- st_union(ohare_box, midway_box)

YEAR <- if (is.null(opt$year)) max(rd$year) else as.integer(opt$year)
YEARS <- 2010:max(rd$year)
stopifnot(YEAR %in% YEARS)

in_oh <- st_intersects(addr, ohare_box, sparse = FALSE)[1, 1]
in_md <- st_intersects(addr, midway_box, sparse = FALSE)[1, 1]
mi <- function(ft) ft / 5280
out_oh <- mi(as.numeric(st_distance(addr, ohare_box))); out_md <- mi(as.numeric(st_distance(addr, midway_box)))
if (!in_oh && !in_md) stop(sprintf(
  "This address is outside both study areas (%.1f mi from the O'Hare area, %.1f mi from the Midway area). The project has no estimate there.",
  out_oh, out_md))

points_for <- function(yr) {   # that year's monitors at that year's locations, plus assumed points
  r <- rd %>% filter(year == yr) %>% inner_join(loc, by = "site", relationship = "many-to-many") %>%
    filter(yr >= from, yr <= to) %>%
    inner_join(mon %>% select(site, airport), by = "site") %>% select(site, airport, noise, x, y)
  d <- rbind(r, an)
  d[!duplicated(d[, c("x", "y")]), ]
}
fit_vgm <- function(s) {
  v <- variogram(noise ~ 1, s, cutoff = 60000, width = 3000)
  s2 <- var(s$noise)
  suppressWarnings(fit.variogram(v, vgm(s2, "Exp", 20000, 0.1 * s2)))
}
is_real <- function(d) d$airport %in% c("ohare", "midway")

# One year at the address: prediction, standard error and each point's weight.
at_address <- function(yr, grid = NULL) {
  d <- points_for(yr)
  s <- st_as_sf(d, coords = c("x", "y"), crs = 3435, remove = FALSE)
  tryCatch({
    vm <- fit_vgm(s)
    new <- st_sf(geometry = c(addr, grid))
    k <- krige(noise ~ 1, s, new, vm, debug.level = 0)
    D <- as.matrix(dist(d[, c("x", "y")]))
    G <- matrix(variogramLine(vm, dist_vector = as.vector(D))$gamma, nrow(D)); diag(G) <- 0
    d0 <- sqrt((d$x - A["x"])^2 + (d$y - A["y"])^2)
    g0 <- variogramLine(vm, dist_vector = d0)$gamma; g0[d0 == 0] <- 0
    n <- nrow(d)
    d$w <- solve(rbind(cbind(G, 1), c(rep(1, n), 0)), c(g0, 1))[1:n]
    d$mi <- mi(d0)
    stopifnot(abs(sum(d$w * d$noise) - k$var1.pred[1]) < 0.01)   # weights reproduce gstat
    list(yr = yr, est = k$var1.pred[1], se = sqrt(k$var1.var[1]), d = d,
         surf = if (!is.null(grid)) data.frame(st_coordinates(grid), pred = k$var1.pred[-1]))
  }, error = function(e) { cat("no fit for", yr, ":", conditionMessage(e), "\n"); list(yr = yr, est = NA, se = NA, d = d) })
}

grid <- st_make_grid(area, cellsize = 1000, what = "centers")
grid <- grid[st_intersects(grid, area, sparse = FALSE)[, 1]]
fits <- lapply(YEARS, function(y) at_address(y, if (y == YEAR) grid))
names(fits) <- YEARS
F <- fits[[as.character(YEAR)]]
if (is.na(F$est)) stop("The model could not be fitted for ", YEAR, ", so there is no estimate to show.")
d <- F$d; surf <- F$surf; est <- F$est
res <- data.frame(yr = YEARS, est = sapply(fits, `[[`, "est"))
tick("model fitted for every year")

# ---- Facts shown on the cards (numbers only; the wording around them is fixed)
real <- d[is_real(d), ] %>% left_join(mon %>% select(site, community), by = "site")
real$name <- ifelse(is.na(real$community), paste0("Monitor #", real$site), paste0(real$community, " (#", real$site, ")"))
compass <- function(dx, dy) c("N","NNE","NE","ENE","E","ESE","SE","SSE","S","SSW","SW","WSW","W","WNW","NW","NNW")[
  (round((atan2(dx, dy) * 180 / pi) / 22.5) %% 16) + 1]
real$dir <- compass(real$x - A["x"], real$y - A["y"])
near <- function(ap) real %>% filter(airport == ap) %>% slice_min(mi, n = 1, with_ties = FALSE)
n_oh <- near("ohare"); n_md <- near("midway")
focus <- real %>% slice_min(mi, n = 1, with_ties = FALSE)          # nearest monitor of either airport
aps <- d %>% filter(airport == "airport"); brd <- d %>% filter(airport == "border")
ap_fact <- function(key) { a <- aps[aps$site == key, ]; sprintf("%.1f mi %s", a$mi, compass(a$x - A["x"], a$y - A["y"])) }
f1 <- function(x) formatC(x, format = "f", digits = 1)
pct <- function(x) paste0(round(100 * x), "%")
folds <- N$folds %>% filter(year == YEAR, !is.na(krige_refit)) %>%
  transmute(site, actual, pred = krige_refit) %>% inner_join(mon %>% select(site, airport), by = "site")
rmse <- sqrt(mean((folds$pred - folds$actual)^2))
focus_years <- rd$year[rd$site == focus$site & rd$year %in% YEARS]

# Monthly values for step 1: the nearest monitor that has all twelve months printed for YEAR.
rep <- read.csv("input/anms_report_readings.csv") %>% mutate(site = as.character(site)) %>% filter(year == YEAR)
mcols <- sprintf("m%02d", 1:12)
rep <- rep[complete.cases(rep[, mcols]), ] %>% inner_join(real %>% select(site, name, noise, mi), by = "site") %>% slice_min(mi, n = 1, with_ties = FALSE)
months <- if (nrow(rep)) data.frame(m = factor(month.abb, levels = month.abb), v = as.numeric(rep[1, mcols]))

# ---- Drawing helpers ------------------------------------------------------
FONT <- "Avenir Next"; INK <- "#191919"; INK2 <- "#666666"; GRID <- "#e7e7e7"; PIN <- "#f47230"
OH <- "#257de0"; MD <- "#00b894"; ASM <- "#9a9a9a"
county <- st_union(st_make_valid(st_transform(st_read("input/township_shp.geojson", quiet = TRUE), 3435)))
bb <- st_bbox(area)
XL <- c(bb["xmin"] - 5000, bb["xmax"] + 5000); YL <- c(bb["ymin"] - 5000, bb["ymax"] + 5000)
frame <- st_as_sfc(st_bbox(c(xmin = 1000000, ymin = 1800000, xmax = 1260000, ymax = 2010000), crs = 3435))
pieces <- st_cast(st_difference(frame, county), "POLYGON")
lake <- pieces[sapply(pieces, function(g) st_bbox(g)["xmax"] >= 1259999)]   # the piece east of the county is the lake
stopifnot(length(lake) == 1)
lake <- st_intersection(lake, st_as_sfc(st_bbox(c(xmin = 1140000, ymin = 1800000, xmax = 1260000, ymax = 2010000), crs = 3435)))

fillsc <- function() scale_fill_gradientn(
  colours = c("#f4f8fe", "#cce3fd", "#84b9f3", "#338ced", "#1757ac", "#0e3d7e"),
  values = scales::rescale(c(45, 52, 58, 64, 72, 80)), limits = c(45, 80), oob = scales::squish, name = "DNL", breaks = c(50, 60, 70, 80))
base <- function(surface = FALSE, boxes = TRUE, xl = XL) {
  p <- ggplot() + geom_sf(data = lake, fill = "#e3ebf2", colour = NA)
  if (surface) p <- p + geom_raster(data = surf, aes(X, Y, fill = pred))
  p <- p + geom_sf(data = county, fill = NA, colour = "#cfcfcf", linewidth = .25)
  if (boxes) p <- p + geom_sf(data = ohare_box, fill = NA, colour = "#8a8a8a", linewidth = .3, linetype = "22") +
      geom_sf(data = midway_box, fill = NA, colour = "#8a8a8a", linewidth = .3, linetype = "22")
  p + fillsc() + coord_sf(xlim = xl, ylim = YL, expand = FALSE, datum = NA) +
    theme_void(base_family = FONT) + theme(panel.background = element_rect(fill = "#f6f5f2", colour = NA), legend.position = "none",
      plot.title = element_text(face = "bold", size = 13, colour = INK, margin = margin(b = 4)),
      plot.subtitle = element_text(size = 9.6, colour = INK2, lineheight = 1.12, margin = margin(b = 7)), plot.title.position = "plot")
}
mons <- function(sz = 2) geom_point(data = real, aes(x, y, fill = noise), shape = 21, colour = "#3a3a3a", stroke = .3, size = sz)
anc <- function(sz = 2.4) list(
  geom_point(data = brd, aes(x, y), shape = 23, fill = "white", colour = "#555555", stroke = .6, size = sz),
  geom_point(data = aps, aes(x, y), shape = 23, fill = "#0e3d7e", colour = "white", stroke = .6, size = sz + 1))
pin <- function(sz = 4) annotate("point", x = A["x"], y = A["y"], shape = 21, fill = PIN, colour = "white", stroke = 1.1, size = sz)
# Map labels that move themselves clear of each other and of the address pin.
tags <- function(df, size = 3) geom_label_repel(
  data = df, aes(x, y, label = label, fontface = if ("face" %in% names(df)) face else "plain"), size = size, family = FONT, colour = INK, lineheight = .95,
  fill = scales::alpha("white", .85), label.size = 0, label.padding = unit(2.4, "pt"), box.padding = unit(9, "pt"),
  point.padding = unit(5, "pt"), min.segment.length = 0, segment.colour = "#555555", segment.size = .3, seed = 1, max.overlaps = Inf)
note <- function(x, y, t, size = 3, col = INK, face = "plain", h = .5, v = .5) annotate(
  "text", x = x, y = y, label = t, size = size, colour = col, family = FONT, fontface = face, hjust = h, vjust = v, lineheight = .95)
wrap <- function(s, w) paste(strwrap(s, w), collapse = "\n")
textpanel <- function(rows) ggplot(rows) +   # rows: x, y, label, size, col, face
  geom_text(aes(x, y, label = label, size = I(size), colour = I(col), fontface = face), hjust = 0, vjust = 1, family = FONT, lineheight = 1.05) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  coord_cartesian(clip = "off") + theme_void()
facts <- function(title, keys, vals, y0 = .72, step = .24) textpanel(rbind(
  data.frame(x = 0, y = 1, label = title, size = 3.7, col = INK, face = "bold"),
  data.frame(x = 0, y = y0 - step * (seq_along(keys) - 1), label = keys, size = 3.45, col = INK2, face = "plain"),
  data.frame(x = .34, y = y0 - step * (seq_along(vals) - 1), label = vals, size = 3.45, col = INK, face = "plain")))
series <- function(base_size = 10) {
  r <- res[!is.na(res$est), ]
  ggplot(r, aes(yr, est)) +
    geom_hline(yintercept = 65, colour = "#8a8a8a", linewidth = .35, linetype = "42") +
    geom_line(colour = PIN, linewidth = .7, linetype = "22") + geom_point(shape = 21, fill = "white", colour = PIN, stroke = 1.1, size = 2.2) +
    annotate("point", x = YEAR, y = est, shape = 21, fill = PIN, colour = PIN, size = 2.4) +
    annotate("text", x = YEAR, y = est - 1.7, label = f1(est), hjust = .8, size = base_size * .34, fontface = "bold", family = FONT, colour = INK) +
    scale_x_continuous(breaks = seq(2010, max(YEARS), 5), limits = range(YEARS) + c(-.5, .5), expand = expansion(mult = c(.01, .03))) +
    scale_y_continuous(limits = range(c(48, 68, r$est - 3, r$est + 2)), breaks = seq(40, 90, 5)) +
    labs(x = NULL, y = NULL) + theme_minimal(base_family = FONT, base_size = base_size) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = GRID, linewidth = .3),
          axis.text = element_text(colour = INK2), plot.title = element_text(face = "bold", size = base_size + .5, colour = INK),
          plot.subtitle = element_text(size = base_size - .4, colour = INK2, lineheight = 1.12), plot.title.position = "plot")
}
groups3 <- d %>% mutate(g = case_when(airport == "ohare" ~ "O'Hare monitors", airport == "midway" ~ "Midway monitors", TRUE ~ "Assumed points")) %>%
  group_by(g) %>% summarise(w = sum(w), .groups = "drop") %>%
  mutate(g = factor(g, levels = rev(c("O'Hare monitors", "Midway monitors", "Assumed points"))))
stopifnot(abs(sum(groups3$w) - 1) < 1e-6)
barth <- theme_minimal(base_family = FONT, base_size = 9.5) + theme(
  panel.grid = element_blank(), axis.text.x = element_blank(), axis.text.y = element_text(colour = INK, size = 9.3),
  plot.title = element_text(face = "bold", size = 10.5, colour = INK, margin = margin(b = 5)), plot.title.position = "plot")
xpad <- function(w) c(min(0, w) - .02, max(w) + .45 * max(abs(w)))

# ================= PNG 1: the card =================
both <- rbind(n_oh, n_md)
map_tags <- rbind(
  data.frame(x = A["x"], y = A["y"], label = label, face = "bold"),
  data.frame(x = both$x, y = both$y, label = sprintf("%s\n%s DNL · %.1f mi", both$name, f1(both$noise), both$mi), face = "plain"))
map1 <- base(surface = TRUE, xl = c(XL[1], XL[2] + 23000)) + mons(1.9) +
  annotate("segment", x = A["x"], y = A["y"], xend = both$x, yend = both$y, colour = INK, linewidth = .45,
           linetype = ifelse(both$site == focus$site, "solid", "31")) +
  geom_point(data = both, aes(x, y, fill = noise), shape = 21, colour = INK, stroke = .9, size = 3) + pin(5) +
  geom_point(data = aps, aes(x, y), shape = 4, colour = "white", size = 2.2, stroke = 1) +
  tags(rbind(map_tags, data.frame(x = aps$x, y = aps$y, label = ifelse(aps$site == "ohare", "O'HARE", "MIDWAY"), face = "bold")), 3) +
  note(XL[2] + 12000, mean(YL) + 40000, "Lake\nMichigan", 3, "#7d8b97", "italic") +
  note(bb["xmin"] + 2000, bb["ymax"] + 2500, "O'Hare study area", 2.6, INK2, h = 0, v = 0) +
  note(st_bbox(midway_box)["xmin"] + 2000, bb["ymin"] - 2500, "Midway study area", 2.6, INK2, h = 0, v = 1) +
  theme(legend.position = "bottom", legend.justification = c(0, 0), legend.direction = "horizontal",
        legend.title = element_text(size = 8.5, colour = INK2, vjust = .8), legend.text = element_text(size = 8, colour = INK2),
        legend.key.height = unit(7, "pt"), legend.key.width = unit(22, "pt"), legend.margin = margin(6, 0, 0, 0)) +
  guides(fill = guide_colourbar(title = paste0("Annual DNL, ", YEAR, "  ")))

hero <- textpanel(rbind(
  data.frame(x = 0, y = c(1, .56, .43), size = c(30, 5.2, 3.5), col = c(INK, INK, INK2), face = c("bold", "bold", "plain"),
             label = c(as.character(round(est)), paste0("DNL, modeled for ", YEAR),
                       wrap("A model estimate, not a measurement. The FAA treats 65 DNL as significant aircraft noise.", 80))),
  data.frame(x = 0, y = c(.24, .12), size = 3.45, col = INK2, face = "plain",
             label = c("Model's standard error here", paste0("Typical miss when a ", YEAR, " monitor is hidden"))),
  data.frame(x = .52, y = c(.24, .12), size = 3.45, col = INK, face = "plain",
             label = c(paste0(f1(F$se), " DNL"), paste0(f1(rmse), " DNL")))))
side <- function(title, key, inside, out, n) facts(
  paste0(title, "  ·  ", ap_fact(key)),
  c("Study area", "Nearest monitor", paste0("Its ", YEAR, " reading")),
  c(if (inside) "inside" else sprintf("%.1f mi outside", out), sprintf("%s, %.1f mi %s", n$name, n$mi, n$dir), paste0(f1(n$noise), " DNL")))
oh <- side("O'HARE", "ohare", in_oh, out_oh, n_oh)
md <- side("MIDWAY", "midway", in_md, out_md, n_md)
wbar <- ggplot(groups3, aes(w, g)) + geom_col(aes(fill = g), width = .62) +
  geom_text(aes(x = pmax(w, 0), label = pct(w)), hjust = 0, nudge_x = .012, size = 3.2, family = FONT, colour = INK) +
  scale_fill_manual(values = c("O'Hare monitors" = OH, "Midway monitors" = MD, "Assumed points" = ASM), guide = "none") +
  scale_x_continuous(limits = xpad(groups3$w), expand = c(0, 0)) +
  labs(x = NULL, y = NULL, title = "Share of the weight behind the estimate") + barth
ser1 <- series() + labs(title = paste0("Modeled DNL at the address, 2010 to ", max(YEARS)),
                        subtitle = "Hollow points are model estimates, rebuilt each year from that year's monitors.\nDashed line: 65 DNL, the FAA's line for significant noise.")
W <- function(p) wrap_elements(full = p)
right <- W(hero) / W(oh) / W(md) / W(wbar) / W(ser1) + plot_layout(heights = c(3.0, 1.25, 1.25, 1.3, 2.9))
card <- (map1 | right) + plot_layout(widths = c(1, 1.05)) + plot_annotation(
  title = paste0("Airport noise at ", label),
  subtitle = "O'Hare and Midway, modeled from the city's permanent noise monitors.",
  caption = paste0(
    "DNL is a day-night average sound level in decibels; flights between 10 pm and 7 am count 10 dB extra. Monitor readings: Chicago Department of Aviation annual averages.\n",
    "Estimate: ordinary kriging on ", nrow(real), " monitors plus ", nrow(aps) + nrow(brd), " assumed points (90 DNL at each airport, 50 DNL at the study-area edges), after the CCAO noise surface project, with a refit variogram.\n",
    "Typical miss: root mean square error when each monitor is hidden in turn and guessed from the rest. Some monitors are placed from the city's monitor map, typically within about 250 ft.\n", placed_note),
  theme = theme(text = element_text(family = FONT), plot.title = element_text(face = "bold", size = 24, colour = INK),
    plot.subtitle = element_text(size = 12.5, colour = INK2, margin = margin(t = 2, b = 12)),
    plot.caption = element_text(size = 7.6, colour = INK2, hjust = 0, lineheight = 1.2, margin = margin(t = 12)), plot.caption.position = "plot",
    plot.margin = margin(22, 24, 16, 24), plot.background = element_rect(fill = "white", colour = NA)))
dir.create(opt$out, recursive = TRUE, showWarnings = FALSE)
f_card <- file.path(opt$out, paste0("noise_", slug, ".png"))
agg_png(f_card, width = 13, height = 9.6, units = "in", res = 220); print(card); invisible(dev.off())
tick(paste("wrote", f_card))

# ================= PNG 2: the explainer =================
st <- function(n, t, s) labs(title = paste0(n, "   ", t), subtitle = wrap(s, 60))
cth <- theme_minimal(base_family = FONT, base_size = 9.5) + theme(
  panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = GRID, linewidth = .3),
  axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK2, size = 9),
  plot.title = element_text(face = "bold", size = 13, colour = INK, margin = margin(b = 4)),
  plot.subtitle = element_text(size = 9.6, colour = INK2, lineheight = 1.12, margin = margin(b = 7)), plot.title.position = "plot")
s1 <- st("1", "One monitor, one year", "A microphone on a pole near the address logs passing planes. The city reports one day-night average (DNL) per month, with night flights counted 10 dB extra, and one for the year.")
p1 <- if (is.null(months)) ggplot() + note(0, 0, paste0("No monitor has all twelve\nmonths printed for ", YEAR, "."), 3.4, INK2) + theme_void(base_family = FONT) + cth + theme(axis.text = element_blank(), panel.grid = element_blank()) + labs(x = NULL, y = NULL) + s1 else
  ggplot(months, aes(m, v, group = 1)) + geom_hline(yintercept = rep$noise, colour = INK, linewidth = .4, linetype = "42") +
  geom_line(colour = "#338ced", linewidth = .8) + geom_point(shape = 21, fill = "#338ced", colour = "white", stroke = .8, size = 3) +
  scale_y_continuous(limits = range(c(months$v, rep$noise)) + c(-1.5, 3)) + scale_x_discrete(labels = substr(month.abb, 1, 1)) +
  annotate("text", x = .7, y = Inf, vjust = 1.3, hjust = 0, size = 3.2, fontface = "bold", family = FONT, colour = INK, lineheight = 1,
           label = sprintf("%s, %.1f mi away\nDashed line: its %d figure, %s DNL", rep$name, rep$mi, YEAR, f1(rep$noise))) +
  labs(x = paste("Month of", YEAR), y = "Monthly DNL") + cth + s1

cnt <- table(real$airport)
p2 <- base(boxes = FALSE) + mons(2.1) + pin(3.2) +
  labs(caption = sprintf("%d monitors: %d O'Hare, %d Midway. %s to %s DNL. Nearest to the address: %.1f mi.",
                         nrow(real), cnt["ohare"], cnt["midway"], f1(min(real$noise)), f1(max(real$noise)), focus$mi)) +
  theme(plot.caption = element_text(size = 8.6, colour = INK, hjust = 0), plot.caption.position = "plot") +
  st("2", "Every monitor, one year", "Step up: every monitor that reported this year, around both airports. Darker is louder. The orange dot is the address.")

edge <- brd[which.min(brd$mi), ]
p3 <- base() + mons(1.7) + anc() + pin(3.2) +
  tags(data.frame(x = c(aps$x, edge$x), y = c(aps$y, edge$y), label = c("90", "90", "50"), face = "bold"), 3) +
  st("3", "Add what nobody measured", "The analysis adds assumed points (diamonds): 90 DNL at the center of each airport, and 50 DNL at spots on the edges of the two study boxes. These are assumptions, not readings.")

p4 <- base() + geom_segment(data = d, aes(x = A["x"], y = A["y"], xend = x, yend = y, linewidth = abs(w), alpha = abs(w)), colour = INK) +
  scale_linewidth(range = c(.12, 2.2)) + scale_alpha(range = c(.25, .95)) + mons(1.7) + anc(2) + pin(3.6) +
  tags(data.frame(x = focus$x, y = focus$y, label = paste0("#", focus$site, ": ", pct(focus$w)), face = "bold"), 3) +
  st("4", "One address with no monitor", "Kriging hands every point a weight; thicker lines mean more. A monitor close by takes most of it. With nothing close, the weight spreads thin. The label is the nearest monitor's share.")

lv <- c(paste0("Nearest monitor (#", focus$site, ")"), "Other O'Hare monitors", "Other Midway monitors", "Assumed 50s at the edges", "Assumed 90s at the airports")
wb <- d %>% mutate(g = case_when(site == focus$site & airport == focus$airport ~ lv[1], airport == "ohare" ~ lv[2], airport == "midway" ~ lv[3],
                                 airport == "border" ~ lv[4], TRUE ~ lv[5])) %>%
  group_by(g) %>% summarise(n = n(), c = sum(w * noise), w = sum(w), .groups = "drop") %>%
  mutate(g = factor(g, levels = rev(lv)), col = c(OH, OH, MD, ASM, ASM)[match(g, lv)])
if (focus$airport == "midway") wb$col[wb$g == lv[1]] <- MD
stopifnot(abs(sum(wb$c) - est) < 0.01)
p5 <- ggplot(wb, aes(w, g)) + geom_col(aes(fill = I(col)), width = .6) +
  geom_text(aes(x = pmax(w, 0), label = paste0(pct(w), " of the weight, adds ", f1(c))), hjust = 0, nudge_x = .012, size = 3.05, family = FONT, colour = INK) +
  scale_x_continuous(limits = c(min(0, wb$w) - .02, max(wb$w) + 1.0 * max(abs(wb$w))), expand = c(0, 0), labels = NULL) +
  labs(x = NULL, y = NULL, caption = sprintf("Sum: %s DNL. Plain average of all %d points: %s.", f1(est), nrow(d), f1(mean(d$noise)))) +
  cth + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 9.3),
              plot.caption = element_text(size = 8.6, colour = INK, hjust = 0), plot.caption.position = "plot") +
  st("5", "The weighted average", "Multiply each reading by its weight and add them up. That sum is the estimate. When no monitor is nearby, the model falls back toward the plain average of all its points.")

p6 <- base(surface = TRUE) + mons(1.2) + pin(3.6) +
  theme(legend.position = c(.03, .02), legend.justification = c(0, 0), legend.direction = "horizontal", legend.title = element_text(size = 7.5, colour = INK2, vjust = .8),
        legend.text = element_text(size = 7, colour = INK2), legend.key.height = unit(5, "pt"), legend.key.width = unit(15, "pt"),
        legend.background = element_rect(fill = scales::alpha("white", .85), colour = NA), legend.margin = margin(4, 6, 4, 6)) +
  st("6", "Every address", "Step up again: repeat the same sum for every square of a grid and you get a surface. It is dark at the runways because of the assumed 90s, and pale and nearly flat far from the monitors.")

p7 <- series(9.5) + annotate("rect", xmin = min(focus_years) - .5, xmax = max(focus_years) + .5, ymin = -Inf, ymax = Inf, fill = PIN, alpha = .13) + cth +
  st("7", "Every year", "Rebuild the surface each year and read it at the address. The dashed line is 65 DNL, the FAA's line for significant noise. The shaded years are the ones in which the nearest monitor from step 4 was reporting.")

lf <- folds[folds$site == focus$site, ]
lim <- range(c(42, 78, folds$actual, folds$pred))
p8 <- ggplot(folds, aes(actual, pred)) + geom_abline(colour = "#8a8a8a", linewidth = .35) +
  geom_point(aes(fill = airport), shape = 21, colour = "white", stroke = .5, size = 2.6) +
  scale_fill_manual(values = c(ohare = OH, midway = MD), labels = c(ohare = "O'Hare monitor", midway = "Midway monitor"), name = NULL) +
  geom_point(data = lf, shape = 21, fill = NA, colour = INK, stroke = 1, size = 4.2) +
  geom_label_repel(data = lf, aes(label = sprintf("#%s: measured %s,\nguessed %s", site, f1(actual), f1(pred))), size = 2.9, family = FONT, colour = INK,
                   lineheight = .95, label.size = 0, fill = scales::alpha("white", .85), box.padding = unit(14, "pt"), min.segment.length = 0, segment.size = .3, seed = 1) +
  annotate("text", x = lim[1] + 1, y = lim[2] - 1, label = "guessed too high", hjust = 0, size = 2.8, colour = INK2, family = FONT) +
  annotate("text", x = lim[2] - 1, y = lim[1] + 1, label = "guessed too low", hjust = 1, size = 2.8, colour = INK2, family = FONT) +
  coord_cartesian(xlim = lim, ylim = lim) +
  labs(x = paste0("Measured DNL, ", YEAR), y = "Guessed with that monitor hidden",
       caption = sprintf("Typical miss (root mean square error): %s DNL across %d monitors.", f1(rmse), nrow(folds))) + cth +
  theme(panel.grid.major.x = element_line(colour = GRID, linewidth = .3), legend.position = c(.99, .14), legend.justification = c(1, 0),
        legend.text = element_text(size = 8, colour = INK), legend.key.size = unit(10, "pt"), legend.background = element_blank(),
        plot.caption = element_text(size = 8.6, colour = INK, hjust = 0), plot.caption.position = "plot") +
  st("8", "Back down, to check it", "No one can grade the estimate at the address. So hide one monitor, guess it from the others, and compare. Points on the line are perfect guesses. The circled point is the nearest monitor.")

ladder <- wrap_plots(p1, p2, p3, p4, p5, p6, p7, p8, ncol = 4, widths = rep(1, 4)) + plot_annotation(
  title = paste0("How the noise number for ", label, " gets made"),
  subtitle = "Climb the ladder: from one microphone in one year, up to a number for a block that has no microphone, up to a whole map, then back down to see how far off it can be.",
  caption = paste0("Readings: Chicago Department of Aviation annual and monthly DNL by permanent monitor. Method: ordinary kriging on monitors plus assumed points, after the CCAO noise surface project, with a refit variogram. All figures at the address are model estimates.\n",
                   "The project fits one surface for both airports, so monitors at both enter every sum. Some monitors are placed from the city's monitor map. ", placed_note, " Format after Bret Victor's Up and Down the Ladder of Abstraction."),
  theme = theme(text = element_text(family = FONT), plot.title = element_text(face = "bold", size = 25, colour = INK),
    plot.subtitle = element_text(size = 12.5, colour = INK2, margin = margin(t = 3, b = 14)),
    plot.caption = element_text(size = 8, colour = INK2, hjust = 0, lineheight = 1.2, margin = margin(t = 12)),
    plot.caption.position = "plot", plot.margin = margin(22, 24, 16, 24), plot.background = element_rect(fill = "white", colour = NA))) &
  theme(plot.margin = margin(6, 10, 10, 6))
f_how <- file.path(opt$out, paste0("noise_", slug, "_how_it_works.png"))
agg_png(f_how, width = 20, height = 16.2, units = "in", res = 170); print(ladder); invisible(dev.off())
tick(paste("wrote", f_how))
cat(sprintf("%s: %s DNL modeled for %d (standard error %s)\n", label, f1(est), YEAR, f1(F$se)))
