# Build the data behind docs/index.html (the tutorial page).
#
# Reads only the files in input/, so it runs without CCAO database access.
# Writes docs/data.js, which holds:
#   - the monitors and their annual DNL readings (observed, gaps left as gaps),
#     including the later years in input/anms_report_readings.csv
#   - the anchor points the original analysis adds (assumed values, not readings)
#   - map context (county outline, the old O'Hare contour, the two study boxes)
#   - leave-one-out validation, per year, for IDW and for the kriging spec
#     that ohare_sound.Rmd uses for its yearly surfaces
#
# Run from the repo root:  Rscript build_tutorial_data.R

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(tidyr)
  library(gstat)
  library(jsonlite)
})

# ---- Monitors and readings ------------------------------------------------

ohare_raw <- st_read("input/ohare_noise.geojson", quiet = TRUE)
midway_raw <- st_read("input/midway_sound.geojson", quiet = TRUE)
stopifnot(st_crs(ohare_raw)$epsg == 3435, st_crs(midway_raw)$epsg == 3435)

ohare_long <- ohare_raw %>%
  transmute(site = as.character(site), year = as.integer(year),
            noise = as.numeric(noise),
            omp = as.numeric(modeled_omp_build_out_values),
            airport = "ohare", address = NA_character_)

midway_long <- midway_raw %>%
  pivot_longer(starts_with("av_"), names_to = "year", values_to = "noise") %>%
  transmute(site = as.character(locations),
            year = 2000L + as.integer(sub("av_", "", year)),
            noise = as.numeric(noise), omp = NA_real_,
            airport = "midway", address = address)

repo_long <- rbind(ohare_long, midway_long)

# ---- Locations, by period (input/monitor_locations.csv) -------------------
# One row per monitor per period. Blank from_year / to_year means the location
# holds for every year. Readings are placed with the row that covers their year.
loc <- read.csv("input/monitor_locations.csv") %>%
  mutate(site = as.character(site),
         from_year = ifelse(is.na(from_year), -Inf, from_year),
         to_year = ifelse(is.na(to_year), Inf, to_year))
loc_sf <- st_as_sf(loc, coords = c("x_3435", "y_3435"), crs = 3435, remove = FALSE)
place <- function(df) {   # df with site + year -> sf, one row per reading
  out <- df %>%
    inner_join(loc_sf %>% select(site, from_year, to_year), by = "site",
               relationship = "many-to-many") %>%
    filter(year >= from_year, year <= to_year) %>% st_as_sf()
  stopifnot(nrow(out) == nrow(df))
  out
}

info <- repo_long %>% st_drop_geometry() %>% group_by(site, airport, address) %>%
  summarize(omp = suppressWarnings(max(omp, na.rm = TRUE)), .groups = "drop")
info$omp[!is.finite(info$omp)] <- NA

# ---- Readings pulled from the city's reports (fetch_report_readings.R) ----
# source = "repo"     value from the original input files
#          "report"   12-month average as printed in a later report
#          "computed" Midway 2013 only: the report's printed annual column is a
#                     copy of 2012, so this is the energy mean of the twelve
#                     printed monthly values. Flagged wherever it is shown.

rep <- read.csv("input/anms_report_readings.csv") %>% mutate(site = as.character(site))

readings <- repo_long %>% st_drop_geometry() %>%
  filter(!is.na(noise)) %>% transmute(site, year, noise, source = "repo")

later <- rep %>%
  filter((airport == "ohare" & year >= 2021) | (airport == "midway" & year >= 2022),
         !is.na(annual_printed)) %>%
  transmute(site, year, noise = annual_printed, source = "report")

mdw13 <- rep %>% filter(airport == "midway", year == 2013, !is.na(annual_from_months)) %>%
  transmute(site, year, noise = round(annual_from_months, 1), source = "computed")
stopifnot(nrow(mdw13) == 12)
readings <- readings %>% filter(!(site %in% mdw13$site & year == 2013))

readings <- rbind(readings, later, mdw13)
stopifnot(!any(duplicated(readings[, c("site", "year")])))

community <- rep %>% filter(airport == "ohare", !is.na(community), community != "") %>%
  group_by(site) %>% summarize(community = last(community))
no_loc <- setdiff(unique(readings$site), loc$site)
if (length(no_loc)) cat("dropped, no location:", no_loc, "\n")
readings <- readings %>% filter(site %in% loc$site)

# one row per monitor for labels; x/y here is its most recent location
latest <- loc_sf %>% group_by(site) %>% slice_max(to_year, n = 1) %>% ungroup()
monitors <- latest %>% filter(site %in% readings$site) %>%
  left_join(info %>% select(site, address, omp), by = "site") %>%
  left_join(community, by = "site")
cat("monitors:", nrow(monitors), "| readings:", nrow(readings),
    "| by source:", paste(names(table(readings$source)), table(readings$source)), "\n")

ll <- st_coordinates(st_transform(monitors, 4326))
monitors_out <- monitors %>% st_drop_geometry() %>%
  transmute(site, airport, address, community, loc_estimated = estimated, loc_note = note,
            omp_modeled = omp, x = x_3435, y = y_3435,
            lon = round(ll[, 1], 5), lat = round(ll[, 2], 5),
            n_locations = as.integer(table(loc$site)[site]))
lll <- st_coordinates(st_transform(loc_sf, 4326))
locations_out <- loc %>% filter(site %in% readings$site) %>%
  transmute(site, from = ifelse(is.finite(from_year), from_year, NA),
            to = ifelse(is.finite(to_year), to_year, NA), x = x_3435, y = y_3435,
            estimated)

readings_out <- readings %>% arrange(site, year)
readings <- place(readings) %>% select(site, year, noise, source)   # sf, for the model

# ---- Anchor points (assumed values, exactly as ohare_sound.Rmd builds them)

box <- function(points, miles) {
  st_buffer(st_as_sfc(st_bbox(points)), 5280 * miles)
}
# same rule as ohare_sound.Rmd, applied to every monitor now in the data
used <- loc_sf[loc_sf$site %in% readings$site, ]
ohare_box <- box(used[used$airport == "ohare", ], 2)
midway_box <- box(used[used$airport == "midway", ], 3.5)

border_points <- function(b, label) {
  p <- st_cast(st_simplify(b, dTolerance = 5000), "POINT")
  p <- p[!duplicated(st_as_text(p))]   # the ring repeats its first point
  st_sf(site = label, noise = 50, kind = "border", geometry = p)
}
airports <- st_sf(
  site = c("ohare", "midway"), noise = 90, kind = "airport",
  geometry = st_sfc(st_point(c(-87.90817373313197, 41.97857577880779)),
                    st_point(c(-87.75182050036706, 41.78512649107475)),
                    crs = 4326)) %>% st_transform(3435)
anchors <- rbind(airports,
                 border_points(ohare_box, "ohare_border"),
                 border_points(midway_box, "midway_border"))
axy <- st_coordinates(anchors)
anchors_out <- anchors %>% st_drop_geometry() %>%
  mutate(x = round(axy[, 1]), y = round(axy[, 2]))
cat("anchor points:", nrow(anchors), "(", sum(anchors$kind == "border"),
    "border )\n")

# ---- Map context ----------------------------------------------------------

ring_list <- function(g, tol) {
  g <- st_simplify(st_geometry(g), dTolerance = tol)
  polys <- st_cast(st_cast(g, "MULTIPOLYGON"), "POLYGON")
  lapply(polys, function(p) round(p[[1]]))   # outer ring only
}
county <- st_read("input/township_shp.geojson", quiet = TRUE)
contour <- st_read("input/ohare_contour.geojson", quiet = TRUE)

# ---- Leave-one-out validation, year by year -------------------------------
# For each year: hold out one real monitor, fit on the rest plus the anchors,
# predict the held-out monitor. Anchors are never scored.

loo_year <- function(yr) {
  real <- readings %>% filter(year == yr, !is.na(noise)) %>%
    select(site, noise)
  anch <- anchors %>% select(site, noise)
  out <- list()
  for (i in seq_len(nrow(real))) {
    test <- real[i, ]
    train_plain <- real[-i, ]
    train_anch <- rbind(real[-i, ], anch)
    row <- data.frame(year = yr, site = test$site, actual = test$noise)
    for (p in 1:6) {
      row[[paste0("idw", p)]] <- suppressMessages(
        idw(noise ~ 1, train_plain, test, idp = p, debug.level = 0)$var1.pred)
      row[[paste0("idw", p, "_anch")]] <- suppressMessages(
        idw(noise ~ 1, train_anch, test, idp = p, debug.level = 0)$var1.pred)
    }
    # the spec create_year_kriging() uses
    k <- tryCatch({
      v <- variogram(noise ~ 1, train_anch, cutoff = 200000, width = 500)
      vm <- suppressWarnings(fit.variogram(v, vgm(1, "Gau", 5000, 1)))
      kr <- krige(noise ~ 1, train_anch, test, vm, debug.level = 0)
      c(kr$var1.pred, kr$var1.var)
    }, error = function(e) c(NA_real_, NA_real_))
    row$krige <- k[1]
    row$krige_var <- k[2]
    # Refit. The spec above starts its variogram fit at sill 1, range 5000,
    # nugget 1 and the fit does not converge (gstat warns on nearly every
    # fold), so its parameters are wherever the optimizer stalls. Here the
    # starting values come from the data, the bins are wider, and the curve is
    # exponential. Counted warnings are written out per year.
    warned <- FALSE
    k2 <- tryCatch({
      v <- variogram(noise ~ 1, train_anch, cutoff = 60000, width = 3000)
      s2 <- var(train_anch$noise)
      vm <- withCallingHandlers(
        fit.variogram(v, vgm(s2, "Exp", 20000, 0.1 * s2)),
        warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") })
      krige(noise ~ 1, train_anch, test, vm, debug.level = 0)$var1.pred
    }, error = function(e) NA_real_)
    row$krige_refit <- k2
    row$refit_warned <- warned
    orig_warned <- FALSE
    withCallingHandlers(
      fit.variogram(variogram(noise ~ 1, train_anch, cutoff = 200000, width = 500),
                    vgm(1, "Gau", 5000, 1)),
      warning = function(w) { orig_warned <<- TRUE; invokeRestart("muffleWarning") })
    row$orig_warned <- orig_warned
    out[[i]] <- row
  }
  bind_rows(out)
}

years <- 2010:2025
t0 <- Sys.time()
folds <- bind_rows(lapply(years, loo_year))
cat("validation took", round(difftime(Sys.time(), t0, units = "secs")),
    "seconds for", nrow(folds), "folds\n")

pred_cols <- setdiff(names(folds), c("year", "site", "actual", "krige_var", "refit_warned", "orig_warned"))
summary_by_year <- folds %>%
  pivot_longer(all_of(pred_cols), names_to = "method", values_to = "pred") %>%
  group_by(year, method) %>%
  summarize(n = n(), n_failed = sum(is.na(pred)),
            rmse = sqrt(mean((pred - actual)^2, na.rm = TRUE)),
            mae = mean(abs(pred - actual), na.rm = TRUE),
            bias = mean(pred - actual, na.rm = TRUE), .groups = "drop")

fit_warnings <- folds %>% group_by(year) %>%
  summarize(n = n(), orig_warned = sum(orig_warned), refit_warned = sum(refit_warned))
print(as.data.frame(fit_warnings))
print(summary_by_year %>% filter(method %in% c("idw2", "krige_refit", "krige")) %>%
        select(year, method, n, n_failed, rmse) %>%
        pivot_wider(names_from = method, values_from = c(rmse, n_failed)),
      n = 20)

# ---- Write ----------------------------------------------------------------

payload <- list(
  built = as.character(Sys.Date()),
  monitors = monitors_out,
  locations = locations_out,
  readings = readings_out,
  anchors = anchors_out,
  county = ring_list(county, 300),
  contour = ring_list(contour, 100),
  boxes = list(ohare = ring_list(ohare_box, 50)[[1]],
               midway = ring_list(midway_box, 50)[[1]]),
  folds = folds %>% select(-refit_warned, -orig_warned) %>% mutate(across(where(is.numeric), ~ round(.x, 2))),
  fit_warnings = fit_warnings,
  validation = summary_by_year %>% mutate(across(c(rmse, mae, bias), ~ round(.x, 3)))
)
dir.create("docs", showWarnings = FALSE)
writeLines(paste0("window.NOISE = ",
                  toJSON(payload, dataframe = "rows", na = "null",
                         auto_unbox = TRUE, digits = NA), ";"),
           "docs/data.js")
cat("wrote docs/data.js,", round(file.size("docs/data.js") / 1024), "KB\n")
