# Build the model behind docs/address.html (the address lookup page) and score it.
#
# Model, per period (a month, or a trailing 12-month window):
#   reading = a + b * runway term + spatially correlated part + reading error
#   - runway term: 10*log10 of the summed inverse-square "distance" to every
#     runway, each weighted by how busy it was in that period, where distance
#     along a runway's extended centerline counts for a quarter of distance to
#     the side (K = 4), so noise is allowed to stretch along the flight paths.
#     Busy = the average daily operations the city's reports print for each
#     runway end and month (input/runway_use.csv). Beyond an end, what counts
#     is departures heading out over it plus arrivals coming in over it;
#     alongside the runway, a blend of its two ends. The counts are used as
#     printed: no weight is fitted. (Fitting an adjustment on top of them was
#     tried and did not predict hidden monitors any better.)
#   - spatial part: exponential variogram, one curve fitted across all periods.
#   - reading error: each monitor's own month-to-month scatter after removing
#     its yearly level and the airport-wide monthly swing. This is an upper
#     bound on error (some of that scatter is real), by airport.
#   No assumed points: the 90 DNL and 50 DNL points of the original analysis
#   make this model worse once it has the runway term (scored below).
#
# Scoring: hide one monitor, predict it from the rest, every period. Reported
# against the original approach (own variogram per year, assumed points, no
# runway term) on the same monitor-years.
#
# Note on tuning: K = 4 and the form of the runway term were picked from 16
# variants on this same hold-out test, so the reported gain is a little
# optimistic.
#
# Readings with no runway use on file are left out, not given a made-up
# weight: O'Hare in January and February 2008 (no reports), and so O'Hare's
# 2008 annual figure and its 12-month windows that reach back into those months.
#
# Reads input/anms_report_readings.csv, input/monitor_locations.csv,
# input/runways.csv, input/runway_use.csv, input/township_shp.geojson.
# Writes docs/model.js.
# Run from the repo root:  Rscript build_address_model.R

suppressPackageStartupMessages({library(sf); library(dplyr); library(tidyr); library(gstat); library(jsonlite)})
K <- 4; PAD <- 1000   # along-axis shrink; feet added to every distance so the term stays finite on a runway
em <- function(v) 10 * log10(mean(10^(v / 10)))   # energy mean, how DNL averages

# ---- Monthly readings (flagged months left out, gaps left as gaps) --------
rep <- read.csv("input/anms_report_readings.csv") %>% mutate(site = as.character(site))
mc <- sprintf("m%02d", 1:12)
long <- rep %>% select(airport, site, community, year, months_suspect, all_of(mc)) %>%
  pivot_longer(all_of(mc), names_to = "month", values_to = "dnl") %>%
  mutate(month = as.integer(sub("m", "", month))) %>% rowwise() %>%
  mutate(suspect = !is.na(months_suspect) && month %in% as.integer(strsplit(as.character(months_suspect), ",")[[1]])) %>%
  ungroup() %>% filter(!is.na(dnl), !suspect)
loc <- read.csv("input/monitor_locations.csv") %>% mutate(site = as.character(site)) %>%
  select(site, airport, x = x_3435, y = y_3435, estimated)
no_loc <- setdiff(unique(paste(long$airport, long$site)), paste(loc$airport, loc$site))
if (length(no_loc)) cat("dropped, no location on file:", paste(no_loc, collapse = ", "), "\n")
long <- long %>% inner_join(loc, by = c("site", "airport")) %>% mutate(ym = sprintf("%d-%02d", year, month))
cat("monthly readings:", nrow(long), "| months:", n_distinct(long$ym), "| monitors:", n_distinct(paste(long$airport, long$site)), "\n")

# ---- Runways, how busy each end was, and the runway term --------------------
rw <- read.csv("input/runways.csv")
to3435 <- function(lon, lat) st_coordinates(st_transform(st_sfc(lapply(seq_along(lon), function(i) st_point(c(lon[i], lat[i]))), crs = 4326), 3435))
le <- to3435(rw$le_lon, rw$le_lat); he <- to3435(rw$he_lon, rw$he_lat)
rw$ax <- le[, 1]; rw$ay <- le[, 2]; rw$bx <- he[, 1]; rw$by <- he[, 2]
rw$from_ym[is.na(rw$from_ym) | rw$from_ym == ""] <- "0000-00"
rw$to_ym[is.na(rw$to_ym) | rw$to_ym == ""] <- "9999-99"
# Average daily operations by runway end and month, as printed. O'Hare prints all hours (to 2013) or
# daytime plus night (after); Midway prints all hours. A cell printed "n/a" adds nothing to the term.
ru <- read.csv("input/runway_use.csv") %>% mutate(ym = sprintf("%d-%02d", year, month)) %>%
  pivot_wider(id_cols = c(airport, ym, runway, side), names_from = hours, values_from = c(dep, arr)) %>%
  mutate(dep = ifelse(!is.na(dep_all), dep_all, dep_day + dep_night), arr = ifelse(!is.na(arr_all), arr_all, arr_day + arr_night))
has_use <- unique(paste(ru$airport, ru$ym))
z <- function(v) ifelse(is.na(v), 0, v)
ends <- ru %>% mutate(dep = z(dep), arr = z(arr)) %>% select(airport, ym, runway, side, dep, arr) %>%
  pivot_wider(names_from = side, values_from = c(dep, arr), values_fill = 0) %>%
  # over the low end: departures named for the high end, arrivals named for the low end; and the mirror image
  transmute(airport, ym, runway, lo = dep_hi + arr_lo, hi = dep_lo + arr_hi)
use_month <- lapply(split(ends, ends$ym), function(u) { i <- match(paste(rw$airport, rw$runway), paste(u$airport, u$runway))
  cbind(lo = z(u$lo[i]), hi = z(u$hi[i])) })
ym_back <- function(ym, k) { m <- as.integer(substr(ym, 1, 4)) * 12 + as.integer(substr(ym, 6, 7)) - 1 - k; sprintf("%d-%02d", m %/% 12, m %% 12 + 1) }
window_ok <- function(airport, ym) sapply(seq_along(ym), function(i) all(paste(airport[i], ym_back(ym[i], 0:11)) %in% has_use))
use_cache <- new.env()
use_of <- function(kind, ym) {   # runway-end weights for one month, or the mean over the 12 months ending at ym
  key <- paste(kind, ym); if (!is.null(use_cache[[key]])) return(use_cache[[key]])
  U <- if (kind == "monthly") use_month[[ym]] else Reduce(`+`, lapply(ym_back(ym, 0:11), function(m) if (is.null(use_month[[m]])) 0 * use_month[[1]] else use_month[[m]])) / 12
  assign(key, U, envir = use_cache); U
}
runway_term <- function(x, y, U) {
  s <- numeric(length(x))
  for (i in which(rowSums(U) > 0)) {
    a <- rw[i, ]; L <- sqrt((a$bx - a$ax)^2 + (a$by - a$ay)^2); ux <- (a$bx - a$ax) / L; uy <- (a$by - a$ay) / L
    t <- (x - a$ax) * ux + (y - a$ay) * uy           # position along the runway axis
    v <- abs(-(x - a$ax) * uy + (y - a$ay) * ux)     # distance to the side of the axis
    u <- pmax(0, -t, t - L)                          # distance beyond either end
    f <- pmin(1, pmax(0, t / L))                     # 0 at the low end, 1 at the high end
    s <- s + (U[i, "lo"] * (1 - f) + U[i, "hi"] * f) / (sqrt(v^2 + (u / K)^2) + PAD)^2
  }
  10 * log10(s)
}

# ---- Reading error: a monitor's own monthly scatter -----------------------
w <- long %>% mutate(sy = paste(airport, site, year), am = paste(airport, ym))
w$r <- residuals(lm(dnl ~ factor(sy) + factor(am), w))
dfree <- nrow(w) - n_distinct(w$sy) - n_distinct(w$am) + 1
err <- sapply(c(ohare = "ohare", midway = "midway"), function(a) sqrt(sum(w$r[w$airport == a]^2) / (dfree * mean(w$airport == a))))
cat(sprintf("reading error (upper bound), monthly: O'Hare %.2f, Midway %.2f DNL\n", err["ohare"], err["midway"]))

# ---- Periods ---------------------------------------------------------------
monthly <- long %>% filter(paste(airport, ym) %in% has_use) %>% transmute(site, airport, x, y, dnl, per = ym, ym)
cat("monthly readings with runway use on file:", nrow(monthly), "of", nrow(long), "\n")
annual <- long %>% group_by(site, airport, x, y, year) %>% filter(n() == 12) %>%
  summarise(dnl = em(dnl), .groups = "drop") %>% mutate(per = as.character(year), ym = sprintf("%d-12", year))
n_annual_all <- nrow(annual); annual <- annual[window_ok(annual$airport, annual$ym), ]
cat("monitor-years with twelve months of runway use on file:", nrow(annual), "of", n_annual_all, "\n")
months_all <- sort(unique(long$ym))
idx <- function(ym) as.integer(substr(ym, 1, 4)) * 12 + as.integer(substr(ym, 6, 7))
long$mi <- idx(long$ym)
# trailing 12 months ending at each month; a monitor needs all 12 clean months in the window
trailing <- bind_rows(lapply(months_all[idx(months_all) >= min(idx(months_all)) + 11], function(e) {
  long %>% filter(mi > idx(e) - 12, mi <= idx(e)) %>% group_by(site, airport, x, y) %>% filter(n() == 12) %>%
    summarise(dnl = em(dnl), .groups = "drop") %>% mutate(per = e, ym = e) }))
trailing <- trailing[window_ok(trailing$airport, trailing$ym), ]

# ---- Fitting and exact leave-one-out ---------------------------------------
pooled_variogram <- function(per, f) {   # one nugget + exponential curve for all periods, nugget >= 0
  vg <- bind_rows(lapply(per, function(d) { if (nrow(d) < 8) return(NULL)
    e <- residuals(lm(f, d)); D <- as.matrix(dist(d[, c("x", "y")])); ix <- which(upper.tri(D))
    data.frame(h = D[ix], g = .5 * (outer(e, e, "-")[ix])^2) }))
  vg <- vg[vg$h < 60000, ]; vg$bin <- cut(vg$h, seq(0, 60000, 3000))
  ev <- vg %>% group_by(bin) %>% summarise(np = n(), dist = mean(h), gamma = mean(g))
  obj <- function(p) sum(ev$np / ev$dist^2 * (ev$gamma - (p[1] + p[2] * (1 - exp(-ev$dist / p[3]))))^2)
  o <- optim(c(.1 * max(ev$gamma), .9 * max(ev$gamma), 15000), obj, method = "L-BFGS-B",
             lower = c(0, 1e-3, 1000), upper = c(Inf, Inf, 3e5), control = list(parscale = c(1, 10, 1e4)))
  c(nug = o$par[1], psill = o$par[2], range = o$par[3])
}
loo <- function(data, e, kind) {   # runway model; closed-form leave-one-out (Dubrule 1983). kind: "monthly", or "trailing" for 12-month periods
  f <- dnl ~ rt
  per <- lapply(split(data, data$per), function(d) { d$rt <- runway_term(d$x, d$y, use_of(kind, d$ym[1])); d })
  v <- pooled_variogram(per, f)
  res <- bind_rows(lapply(per, function(d) {
    C <- v["psill"] * exp(-as.matrix(dist(d[, c("x", "y")])) / v["range"]); diag(C) <- v["nug"] + v["psill"] + e[d$airport]^2
    X <- model.matrix(f, d); n <- nrow(d); q <- ncol(X)
    B <- tryCatch(solve(rbind(cbind(C, X), cbind(t(X), matrix(0, q, q)))), error = function(z) NULL); if (is.null(B)) return(NULL)
    bii <- diag(B)[1:n]; r <- (B[1:n, 1:n] %*% d$dnl)[, 1] / bii
    data.frame(per = d$per, ym = d$ym, site = d$site, airport = d$airport, actual = d$dnl, pred = d$dnl - r, var = 1 / bii) }))
  list(res = res, v = v)
}
M <- loo(monthly, err, "monthly"); A <- loo(annual, err / sqrt(12), "trailing")
rmse <- function(r) sqrt(mean((r$pred - r$actual)^2)); cover <- function(r) mean(abs(r$pred - r$actual) / sqrt(r$var) < 1.96)

# The original approach on the same monitor-years: assumed points, no runway term, own variogram each year.
box <- function(pts, miles) st_buffer(st_as_sfc(st_bbox(pts)), 5280 * miles)
used <- st_as_sf(loc %>% filter(paste(airport, site) %in% paste(long$airport, long$site)), coords = c("x", "y"), crs = 3435)
ohare_box <- box(used[used$airport == "ohare", ], 2); midway_box <- box(used[used$airport == "midway", ], 3.5)
bp <- function(b) { q <- st_cast(st_simplify(b, dTolerance = 5000), "POINT"); st_coordinates(q[!duplicated(st_as_text(q))]) }
ap <- to3435(c(-87.90817373313197, -87.75182050036706), c(41.97857577880779, 41.78512649107475))
bxy <- rbind(bp(ohare_box), bp(midway_box))
assumed <- data.frame(site = paste0("A", seq_len(2 + nrow(bxy))), airport = "assumed", x = c(ap[, 1], bxy[, 1]), y = c(ap[, 2], bxy[, 2]), dnl = c(90, 90, rep(50, nrow(bxy))))
orig <- bind_rows(lapply(split(annual, annual$per), function(d) {
  d <- bind_rows(d[, c("site", "airport", "x", "y", "dnl", "per")], cbind(assumed, per = d$per[1]))
  s <- st_as_sf(d, coords = c("x", "y"), crs = 3435, remove = FALSE)
  vm <- suppressWarnings(fit.variogram(variogram(dnl ~ 1, s, cutoff = 60000, width = 3000), vgm(var(s$dnl), "Exp", 20000, .1 * var(s$dnl))))
  nug <- vm$psill[1]; C <- vm$psill[2] * exp(-as.matrix(dist(d[, c("x", "y")])) / vm$range[2]); diag(C) <- nug + vm$psill[2]
  n <- nrow(d); B <- solve(rbind(cbind(C, 1), c(rep(1, n), 0))); bii <- diag(B)[1:n]
  out <- data.frame(per = d$per, site = d$site, airport = d$airport, actual = d$dnl, pred = d$dnl - (B[1:n, 1:n] %*% d$dnl)[, 1] / bii, var = 1 / bii)
  out[out$airport != "assumed", ] }))
by_year <- merge(orig %>% group_by(year = per) %>% summarise(n = n(), original = sqrt(mean((pred - actual)^2))),
                 A$res %>% group_by(year = per) %>% summarise(runway = sqrt(mean((pred - actual)^2))), by = "year")
cat(sprintf("hold-one-out, %d monitor-years: original %.2f, runway model %.2f (annual); one month %.2f; 95%% ranges cover %.0f%% (annual), %.0f%% (monthly)\n",
            nrow(A$res), rmse(orig), rmse(A$res), rmse(M$res), 100 * cover(A$res), 100 * cover(M$res)))
print(by_year, row.names = FALSE, digits = 3)

# ---- Longitude/latitude -> state plane feet, for the browser ---------------
bb <- st_bbox(st_union(ohare_box, midway_box))
g <- expand.grid(x = seq(bb["xmin"] - 20000, bb["xmax"] + 20000, length.out = 40), y = seq(bb["ymin"] - 20000, bb["ymax"] + 20000, length.out = 40))
ll <- st_coordinates(st_transform(st_as_sf(g, coords = c("x", "y"), crs = 3435), 4326))
LON0 <- -87.83; LAT0 <- 41.90
pj <- data.frame(x = g$x, y = g$y, u = ll[, 1] - LON0, v = ll[, 2] - LAT0)
fx <- lm(x ~ u + v + I(u^2) + I(u * v) + I(v^2), pj); fy <- lm(y ~ u + v + I(u^2) + I(u * v) + I(v^2), pj)
ux <- lm(u ~ x + y + I(x^2) + I(x * y) + I(y^2), transform(pj, x = x - 1.1e6, y = y - 1.9e6)); vy <- lm(v ~ x + y + I(x^2) + I(x * y) + I(y^2), transform(pj, x = x - 1.1e6, y = y - 1.9e6))
cat(sprintf("projection fit: worst error %.1f ft\n", max(sqrt(residuals(fx)^2 + residuals(fy)^2))))

# ---- Write -----------------------------------------------------------------
mons <- long %>% distinct(airport, site, x, y, estimated) %>% arrange(airport, as.integer(site)) %>%
  left_join(rep %>% filter(!is.na(community), community != "") %>% group_by(airport, site) %>% summarise(community = last(community), .groups = "drop"), by = c("airport", "site"))
mll <- st_coordinates(st_transform(st_as_sf(mons, coords = c("x", "y"), crs = 3435), 4326))
key <- paste(mons$airport, mons$site)
pack <- function(d) lapply(split(d, d$per), function(p) list(i = match(paste(p$airport, p$site), key) - 1, v = round(p$dnl, 2)))
ring <- function(gm, tol) { gm <- st_simplify(st_geometry(gm), dTolerance = tol)
  lapply(st_cast(st_cast(gm, "MULTIPOLYGON"), "POLYGON"), function(p) round(p[[1]])) }
payload <- list(
  built = as.character(Sys.Date()), K = K, pad = PAD,
  monitors = data.frame(airport = mons$airport, site = mons$site, community = mons$community, x = mons$x, y = mons$y,
                        lon = round(mll[, 1], 5), lat = round(mll[, 2], 5), estimated = mons$estimated),
  runways = rw %>% transmute(airport, runway, ax = round(ax), ay = round(ay), bx = round(bx), by = round(by), from = from_ym, to = to_ym),
  # average daily operations over each runway's low and high end, one row per runway in the order above
  use = list(monthly = lapply(setNames(nm = sort(unique(monthly$per))), function(p) unname(round(use_of("monthly", p), 1))),
             trailing = lapply(setNames(nm = sort(unique(trailing$per))), function(p) unname(round(use_of("trailing", p), 2)))),
  monthly = pack(monthly), trailing = pack(trailing),
  vg = list(monthly = as.list(round(M$v, 4)), trailing = as.list(round(A$v, 4))),
  err = list(monthly = as.list(round(err, 3)), trailing = as.list(round(err / sqrt(12), 3))),
  proj = list(lon0 = LON0, lat0 = LAT0, fx = unname(coef(fx)), fy = unname(coef(fy)), x0 = 1.1e6, y0 = 1.9e6, ux = unname(coef(ux)), vy = unname(coef(vy))),
  boxes = list(ohare = ring(ohare_box, 50)[[1]], midway = ring(midway_box, 50)[[1]]),
  county = ring(st_read("input/township_shp.geojson", quiet = TRUE), 300),
  score = list(n = nrow(A$res), original = round(rmse(orig), 2), runway = round(rmse(A$res), 2), month = round(rmse(M$res), 2),
               cover_annual = round(cover(A$res), 3), cover_month = round(cover(M$res), 3),
               by_year = by_year %>% mutate(across(c(original, runway), ~ round(.x, 2)))))
dir.create("docs", showWarnings = FALSE)
writeLines(paste0("window.MODEL = ", toJSON(payload, dataframe = "rows", na = "null", auto_unbox = TRUE, digits = NA), ";"), "docs/model.js")
cat("wrote docs/model.js,", round(file.size("docs/model.js") / 1024), "KB\n")

# Reference predictions for checking the page's arithmetic against this script (see docs/address.html).
predict_at <- function(d, v, e, x0, y0, kind) {
  U <- use_of(kind, d$ym[1]); d$rt <- runway_term(d$x, d$y, U)
  C <- v["psill"] * exp(-as.matrix(dist(d[, c("x", "y")])) / v["range"]); diag(C) <- v["nug"] + v["psill"] + e[d$airport]^2
  X <- cbind(1, d$rt); n <- nrow(d)
  B <- solve(rbind(cbind(C, X), cbind(t(X), matrix(0, 2, 2))))
  k0 <- c(v["psill"] * exp(-sqrt((d$x - x0)^2 + (d$y - y0)^2) / v["range"]), 1, runway_term(x0, y0, U))
  c(pred = sum(k0 * (B %*% c(d$dnl, 0, 0))), se = sqrt(v["nug"] + v["psill"] - sum(k0 * (B %*% k0))))
}
if (nzchar(Sys.getenv("NOISE_CHECK"))) {
  pts <- rbind(c(1156366, 1918082), c(1131500, 1863300), c(1090000, 1940000))
  last <- max(months_all)
  for (i in 1:3) {
    a <- predict_at(trailing[trailing$per == last, ], A$v, err / sqrt(12), pts[i, 1], pts[i, 2], "trailing")
    b <- predict_at(monthly[monthly$per == "2015-07", ], M$v, err, pts[i, 1], pts[i, 2], "monthly")
    cat(sprintf("CHECK %d %d trailing %s %.4f %.4f | month 2015-07 %.4f %.4f\n", pts[i, 1], pts[i, 2], last, a[1], a[2], b[1], b[2]))
  }
}
