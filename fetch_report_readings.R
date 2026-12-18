# Pull per-monitor noise readings out of the Chicago Department of Aviation's
# Airport Noise Management System reports and write them to
# input/anms_report_readings.csv.
#
# Why: the files in input/ stop at 2020 (O'Hare) and 2021 (Midway), and the
# Midway 2013 column is a copy of 2012. The reports themselves carry more.
#
# What each report has:
#   Midway, 4th quarter report: 12 monthly DNL values, 4 quarterly values,
#     and a "12 Month Avg." per monitor.
#   O'Hare, December report: 12 monthly DNL values and a "12 Month Average"
#     per monitor.
#
# Columns written:
#   annual_printed       the 12-month average exactly as the report prints it
#   annual_from_months   COMPUTED: energy mean of the 12 printed monthly values,
#                        10 * log10(mean(10^(L/10))). NA if any month is missing.
#   annual_from_quarters COMPUTED the same way from the 4 printed quarters
#                        (Midway only). A rough cross-check, not a source: in
#                        the 2012 report it lands 0.4-0.6 off the printed
#                        annual, while the months reproduce it to 0.07.
#   months_match_printed TRUE when annual_from_months is within 0.15 of
#                        annual_printed. FALSE marks a report whose columns
#                        disagree with each other; see `note`.
#   m01..m12             the monthly values as printed
#   q1..q4               the quarterly values as printed (Midway only)
#   months_suspect       COMPUTED flag, Midway only: months (e.g. "4,5,6") whose
#                        quarter does not add up. Some reports print one
#                        quarter's three monthly columns twice (2010 Apr-Jun,
#                        2021 Oct-Dec, 2022 Jan-Mar are exact copies). A quarter
#                        is flagged when the energy mean of its three months is
#                        more than 0.3 from the printed quarter at over half the
#                        monitors AND the twelve months fail to reproduce the
#                        printed annual at over half the monitors. Flagged
#                        months are kept as printed here and should not be used
#                        as monthly readings.
#
# Nothing here overwrites input/*.geojson. Needs the `pdftotext` command
# (poppler). Run from the repo root:  Rscript fetch_report_readings.R

base <- "https://www.flychicago.com/SiteCollectionDocuments/Community"
mdw_q <- paste0(base, "/ArchivedPDFs/Noise/Midway/ANMS/Quarterly%20Reports/")
ord_m <- paste0(base, "/ArchivedPDFs/Noise/OHare/ANMS/MonthlyReports/")

sources <- rbind(
  data.frame(airport = "midway", year = 2008:2011, url = paste0(mdw_q, 2008:2011, "Q4.pdf")),
  data.frame(airport = "midway", year = 2012:2016, url = paste0(mdw_q, "MDW4Q", 12:16, ".pdf")),
  data.frame(airport = "midway", year = 2017:2019,
             url = paste0(mdw_q, c("MDW%204Q17%20ANMS%20Report.pdf", "MDW4Q18ANMSReport.pdf",
                                   "MDW_4Q19_ANMS_Report.pdf"))),   # the page's 2019 link is dead; this path works
  data.frame(airport = "midway", year = 2020:2024,
             url = paste0(mdw_q, "MDW_4Q", 20:24, "_ANMS_Report.pdf")),
  data.frame(airport = "midway", year = 2025,
             url = paste0(base, "/AccessiblePDFs/Noise/Midway/ANMS/MDW_4Q2025_ANMS_Report.pdf")),
  data.frame(airport = "ohare", year = 2008:2019,
             url = paste0(ord_m, 2008:2019, "/",
                          c("DecemberANMS.pdf", "December2009.pdf", "2010December.pdf", "2011December.pdf",
                            "2012December.pdf", "2013December.pdf", "December2014.pdf", "December2015.pdf",
                            "December2016.pdf", "ORD%20ANMS%20Report%20December%202017.pdf",
                            "ORD_ANMS_Report_December_2018.pdf", "ORD_ANMS_Report_December_2019.pdf"))),
  # the reports page links 2020-2024 under a path that returns "not found";
  # these archive paths are where the files actually are
  data.frame(airport = "ohare", year = 2020:2024,
             url = paste0(ord_m, 2020:2024, "/ORD_ANMS_Report_December_", 2020:2024, ".pdf")),
  data.frame(airport = "ohare", year = 2025,
             url = paste0(base, "/AccessiblePDFs/Noise/O%27Hare/ANMS/Monthly%20Reports/ORD_December_2025_ANMS_Report.pdf"))
)

notes <- c(
  "midway 2013" = "Printed 12-month column repeats the 2012 report. Use annual_from_months or annual_from_quarters.",
  "midway 2021" = "Printed Oct-Dec monthly values repeat Jul-Sep. Printed annual agrees with the quarters.",
  "midway 2022" = "Printed Jan-Mar monthly values repeat Jul-Sep 2021. Printed annual agrees with the quarters."
)

energy_mean <- function(v) {
  if (any(is.na(v))) return(NA_real_)   # a missing month means no annual figure
  10 * log10(mean(10^(v / 10)))
}

is_value <- function(tok) grepl("^(-?[0-9]+\\.[0-9]|--|-|n/a|N/A)$", tok)

parse_report <- function(txt, airport) {
  n_tail <- if (airport == "midway") 18 else 17   # numeric columns per row
  site_re <- if (airport == "midway") "^3[0-9][0-9]$" else "^[0-9]{1,2}$"
  rows <- list()
  for (line in txt) {
    m <- regmatches(line, regexec("^\\s*([0-9]{1,3})\\s+(.*)$", line))[[1]]
    if (length(m) < 3 || !grepl(site_re, m[2])) next
    toks <- strsplit(trimws(m[3]), "\\s+")[[1]]
    toks <- toks[!grepl("^[0-9]$", toks)]          # footnote markers
    k <- length(toks)
    while (k > 0 && is_value(toks[k])) k <- k - 1
    tail <- toks[seq_len(length(toks) - k) + k]
    if (length(tail) != n_tail || m[2] %in% names(rows)) next
    v <- suppressWarnings(as.numeric(tail))
    rows[[m[2]]] <- data.frame(
      site = m[2],
      community = if (k > 0) paste(toks[seq_len(k)], collapse = " ") else NA,
      annual_printed = if (airport == "midway") v[18] else v[14],
      annual_from_months = round(energy_mean(v[1:12]), 2),
      annual_from_quarters = if (airport == "midway") round(energy_mean(v[13:16]), 2) else NA,
      setNames(as.list(if (airport == "midway") v[13:16] else rep(NA_real_, 4)), paste0("q", 1:4)),
      setNames(as.list(v[1:12]), sprintf("m%02d", 1:12)))
  }
  do.call(rbind, rows)
}

tmp <- tempfile("anms"); dir.create(tmp)
out <- list()
for (i in seq_len(nrow(sources))) {
  s <- sources[i, ]
  pdf <- file.path(tmp, sprintf("%s_%d.pdf", s$airport, s$year))
  download.file(s$url, pdf, mode = "wb", quiet = TRUE,
                headers = c("User-Agent" = "Mozilla/5.0"))
  stopifnot(identical(readBin(pdf, "raw", 4), charToRaw("%PDF")))
  system2("pdftotext", c("-layout", shQuote(pdf)), stderr = FALSE)
  r <- parse_report(readLines(sub("\\.pdf$", ".txt", pdf), warn = FALSE), s$airport)
  r <- cbind(airport = s$airport, year = s$year, r)
  r$months_match_printed <- abs(r$annual_from_months - r$annual_printed) <= 0.15
  bad_q <- if (s$airport == "midway") which(sapply(1:4, function(q) {
    off <- abs(apply(r[, sprintf("m%02d", 3 * q - 2:0)], 1, energy_mean) - r[[paste0("q", q)]]) > 0.3
    mean(off, na.rm = TRUE) > 0.5 })) else integer(0)
  # 2011 and 2012 print a second-quarter figure their months do not match, but
  # those months reproduce the printed annual, so the months are not the problem.
  if (mean(!r$months_match_printed, na.rm = TRUE) <= 0.5) bad_q <- integer(0)
  r$months_suspect <- if (length(bad_q)) paste(sort(c(outer(3 * bad_q, 2:0, "-"))), collapse = ",") else NA
  key <- paste(s$airport, s$year)
  r$note <- if (key %in% names(notes)) notes[[key]] else NA
  r$source_url <- s$url
  cat(sprintf("%-7s %d: %2d monitors, %2d with a printed annual, %2d where months disagree, suspect months: %s\n",
              s$airport, s$year, nrow(r), sum(!is.na(r$annual_printed)),
              sum(!r$months_match_printed, na.rm = TRUE), r$months_suspect[1]))
  out[[i]] <- r
}
res <- do.call(rbind, out)
first <- c("airport", "site", "community", "year", "annual_printed",
           "annual_from_months", "annual_from_quarters", "months_match_printed")
res <- res[order(res$airport, as.integer(res$site), res$year),
           c(first, sprintf("m%02d", 1:12), paste0("q", 1:4), "months_suspect", "note", "source_url")]
write.csv(res, "input/anms_report_readings.csv", row.names = FALSE, na = "")
cat("wrote input/anms_report_readings.csv,", nrow(res), "rows\n")

# ---- Locations for O'Hare monitors added after 2020 -----------------------
# The city publishes no coordinates for them, only a to-scale map with a
# numbered dot per monitor (input/source/ORD_Permanent_Noise_Monitors.pdf, from
# oharenoise.org, dated 5/27/2025; that site refuses scripted downloads, so the
# file is kept here). The number label sits in the middle of each dot. Fit page
# position -> state plane feet on the monitors input/ohare_noise.geojson
# already locates, then read the new monitors off the same fit.
# These locations are ESTIMATES and are labeled that way wherever they are used.

suppressPackageStartupMessages(library(sf))
map_pdf <- "input/source/ORD_Permanent_Noise_Monitors.pdf"
bbox_html <- tempfile(fileext = ".html")
system2("pdftotext", c("-bbox", shQuote(map_pdf), shQuote(bbox_html)), stderr = FALSE)
html <- paste(readLines(bbox_html, warn = FALSE), collapse = "\n")
w <- regmatches(html, gregexpr('<word xMin="[0-9.]+" yMin="[0-9.]+" xMax="[0-9.]+" yMax="[0-9.]+">[0-9]{1,2}</word>', html))[[1]]
num <- function(a) as.numeric(sub(paste0('.*', a, '="([0-9.]+)".*'), "\\1", w))
lab <- data.frame(site = sub(".*>([0-9]+)</word>", "\\1", w),
                  px = (num("xMin") + num("xMax")) / 2,
                  py = (num("yMin") + num("yMax")) / 2,
                  h = num("yMax") - num("yMin"))
lab <- lab[lab$h > 9.5 & lab$h < 9.9, ]   # monitor labels; ward and runway numbers are other sizes
lab <- lab[!lab$site %in% lab$site[duplicated(lab$site)], ]

known <- st_read("input/ohare_noise.geojson", quiet = TRUE)
known <- known[!duplicated(known$site), ]
kxy <- data.frame(site = as.character(known$site), st_coordinates(known))
d <- merge(lab, kxy, by = "site", all.x = TRUE)

# Monitors 32 and 35 sit about two miles from where the map draws them, so they
# are left out of the fit. That disagreement is reported, not resolved here.
fit_rows <- !is.na(d$X) & !d$site %in% c("32", "35")
fx <- lm(X ~ px + py, d[fit_rows, ]); fy <- lm(Y ~ px + py, d[fit_rows, ])
loo <- sapply(which(fit_rows), function(i) {
  keep <- fit_rows; keep[i] <- FALSE
  ex <- predict(lm(X ~ px + py, d[keep, ]), d[i, ]) - d$X[i]
  ey <- predict(lm(Y ~ px + py, d[keep, ]), d[i, ]) - d$Y[i]
  sqrt(ex^2 + ey^2)
})
cat(sprintf("map fit on %d known monitors: leave-one-out error median %.0f ft, max %.0f ft\n",
            sum(fit_rows), median(loo), max(loo)))
d$map_x <- round(predict(fx, d)); d$map_y <- round(predict(fy, d))
d$apart_ft <- round(sqrt((d$map_x - d$X)^2 + (d$map_y - d$Y)^2))
print(d[!is.na(d$apart_ft) & d$apart_ft > 5000, c("site", "X", "Y", "map_x", "map_y", "apart_ft")], row.names = FALSE)

# ---- One table of monitor locations, by period ----------------------------
# from_year / to_year are blank when a location holds for every year on record.
# A monitor that is moved gets a second row with the years filled in.
#
# Evidence checked for moves: the December reports carry a monitor map with
# text labels in 2013, 2014, 2020, 2021, 2022 and 2025 (earlier reports have no
# map). Fitting each the same way puts every monitor in the same place in all
# six, 32 and 35 included, so there is no sign of a move since 2013 and the
# city's history brochure lists none. The original file's positions for 32 and
# 35 match the map east-west to within 160 ft but sit 2.1 and 2.7 miles south.
# For 32 the original latitude (41.94771) is one digit away from the map's
# (41.9778), and its readings fit its neighbors far better at the map position
# from 2010 on. So both use the map position for all years, marked as such.
# Their location before 2013 is not independently confirmed.

mdw <- st_read("input/midway_sound.geojson", quiet = TRUE)
mxy <- st_coordinates(mdw)
src_map <- sprintf(
  "Estimated from the city's monitor map (fit on %d known monitors; leave-one-out error median %.0f ft, max %.0f ft)",
  sum(fit_rows), median(loo), max(loo))
use_map <- is.na(d$X) | d$site %in% c("32", "35")

loc <- rbind(
  data.frame(site = d$site, airport = "ohare",
             x_3435 = ifelse(use_map, d$map_x, round(d$X)),
             y_3435 = ifelse(use_map, d$map_y, round(d$Y)),
             estimated = use_map,
             source = ifelse(use_map, src_map, "input/ohare_noise.geojson"),
             note = ifelse(d$site %in% c("32", "35"),
                           sprintf("Original file puts it %.1f miles away at (%.0f, %.0f); see fetch_report_readings.R",
                                   d$apart_ft / 5280, d$X, d$Y), NA)),
  data.frame(site = as.character(mdw$locations), airport = "midway",
             x_3435 = round(mxy[, 1]), y_3435 = round(mxy[, 2]), estimated = FALSE,
             source = "input/midway_sound.geojson", note = NA))
# monitors in the original file that the 2025 map no longer shows
gone <- kxy[!kxy$site %in% d$site, ]
if (nrow(gone)) loc <- rbind(loc, data.frame(site = gone$site, airport = "ohare",
  x_3435 = round(gone$X), y_3435 = round(gone$Y), estimated = FALSE,
  source = "input/ohare_noise.geojson", note = NA))
loc$from_year <- NA; loc$to_year <- NA
loc <- loc[order(loc$airport, as.integer(loc$site)),
           c("site", "airport", "from_year", "to_year", "x_3435", "y_3435", "estimated", "source", "note")]
write.csv(loc, "input/monitor_locations.csv", row.names = FALSE, na = "")
cat("wrote input/monitor_locations.csv:", nrow(loc), "rows,", sum(loc$estimated), "estimated from the map\n")

# ---- Runways ---------------------------------------------------------------
# Runway end coordinates for both airports, with the first and last month each
# was in use between 2008 and 2025 (blank = the whole period). Coordinates are
# from OurAirports (public domain). O'Hare dates: 9L/27R opened 2008-11-20
# (FAA notice), 10C/28C 2013-10-17 and 10R/28L 2015-10-15 (city and FAA),
# 9C/27C 2020-11-05; 14L/32R stopped operating in August 2015 (news reports;
# the city's facility table lists a 2016 decommission date), and 14R/32L,
# renamed 15/33, closed 2018-03-29 (city facility table). Runway extensions
# are not tracked: every runway uses its current ends.

rw_csv <- tempfile(fileext = ".csv")
download.file("https://davidmegginson.github.io/ourairports-data/runways.csv", rw_csv, quiet = TRUE)
rw <- read.csv(rw_csv)
rw <- rw[rw$airport_ident %in% c("KORD", "KMDW"), ]
rw$runway <- paste0(rw$le_ident, "/", rw$he_ident)
life <- read.csv(text = "airport_ident,runway,from_ym,to_ym,note
KORD,09L/27R,2008-11,,Opened 2008-11-20
KORD,10C/28C,2013-10,,Opened 2013-10-17
KORD,10R/28L,2015-10,,Opened 2015-10-15
KORD,09C/27C,2020-11,,Opened 2020-11-05
KORD,14L/32R,,2015-08,Stopped operating August 2015
KORD,15/33,,2018-03,Formerly 14R/32L. Closed 2018-03-29
KORD,18/36,DROP,,Closed before 2008
KMDW,13LC/31RC,DROP,,Closed; years not confirmed so left out")
rw <- merge(rw, life, by = c("airport_ident", "runway"), all.x = TRUE)
rw <- rw[is.na(rw$from_ym) | rw$from_ym != "DROP", ]
rw_out <- data.frame(
  airport = ifelse(rw$airport_ident == "KORD", "ohare", "midway"), runway = rw$runway, length_ft = rw$length_ft,
  le_lat = rw$le_latitude_deg, le_lon = rw$le_longitude_deg, he_lat = rw$he_latitude_deg, he_lon = rw$he_longitude_deg,
  from_ym = rw$from_ym, to_ym = rw$to_ym, note = rw$note,
  coord_source = "OurAirports runways.csv (public domain), current runway ends")
write.csv(rw_out[order(rw_out$airport, rw_out$runway), ], "input/runways.csv", row.names = FALSE, na = "")
cat("wrote input/runways.csv:", nrow(rw_out), "runways\n")
