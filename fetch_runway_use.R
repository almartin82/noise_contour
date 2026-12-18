# Pull monthly runway use out of the Chicago Department of Aviation's Airport
# Noise Management System reports and write it to input/runway_use.csv.
#
# Why: build_address_model.R needs to know how busy each runway end was in each
# month. Treating every open runway as equally busy was the model's biggest
# known flaw.
#
# What each report has: a "Runway Use Report" table of average daily departures
# and arrivals by runway end, for the report's month and (O'Hare) the month
# before. O'Hare prints one table for all hours (through 2013) or for
# 7 a.m. to 10 p.m. (from December 2013), plus one for 10 p.m. to 7 a.m.
# Midway's quarterly reports print one all-hours table per month, with the
# parallel runways grouped ("04L & 04R").
#
# Columns written:
#   airport, year, month
#   hours     "all", "day" (7 a.m. to 10 p.m.) or "night" (10 p.m. to 7 a.m.), as printed
#   end       the runway end exactly as the report names it
#   runway    COMPUTED: the row of input/runways.csv that end belongs to. Old names
#             follow the renamings (10/28 is today's 10L/28R, 14R/32L is 15/33).
#             Midway's grouped pairs are put on the longer runway of the pair,
#             because the reports do not split them.
#   side      COMPUTED: "lo" if the end is the first-named end of `runway`, else "hi"
#   dep, arr  average daily departures and arrivals, as printed. Blank where the
#             report prints "n/a" (a runway in its opening year, or an end not
#             used that way). Blank is left blank, not turned into zero.
#   from_own_month_report  TRUE if the value comes from that month's own report;
#             FALSE if that report could not be had and the value is the
#             "previous month" row of the following month's report.
#   source_url
#
# Not available: O'Hare January and February 2008 (no reports on the city's
# pages). Nothing is filled in for them.
#
# About 290 PDFs, 1.8 GB. They are kept in ANMS_CACHE if that is set, so a
# second run does not download them again; otherwise in a temporary folder.
# Needs the `pdftotext` command (poppler). Run from the repo root:
#   Rscript fetch_runway_use.R

site <- "https://www.flychicago.com"
ua <- c("User-Agent" = "Mozilla/5.0")
cache <- Sys.getenv("ANMS_CACHE", file.path(tempdir(), "anms_reports"))
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
is_pdf <- function(f) file.exists(f) && file.size(f) > 4 && identical(readBin(f, "raw", 4), charToRaw("%PDF"))
fetch <- function(url, dest) {
  if (!is_pdf(dest)) suppressWarnings(try(download.file(url, dest, mode = "wb", quiet = TRUE, headers = ua), silent = TRUE))
  is_pdf(dest)
}

# ---- Report links, from the city's two report pages ------------------------
links <- do.call(rbind, lapply(c(ohare = "ORD", midway = "MDW"), function(code) {
  page <- tempfile(fileext = ".html")
  download.file(sprintf("%s/community/%snoise/ANMS/Pages/ANMSreports.aspx", site, code), page, quiet = TRUE, headers = ua)
  h <- paste(readLines(page, warn = FALSE), collapse = " ")
  u <- unique(gsub('^href="|"$', "", regmatches(h, gregexpr('href="[^"]*\\.pdf"', h, ignore.case = TRUE))[[1]]))
  data.frame(airport = if (code == "ORD") "ohare" else "midway", path = u[grepl("anms", u, ignore.case = TRUE)])
}))
# Some links on those pages are dead; the same files sit at these other addresses.
alternates <- function(p) c(p,
  sub("/AccessiblePDFs/Noise/O%27Hare/ANMS/Monthly%20Reports/ORD_December_(\\d{4})_ANMS_Report.pdf",
      "/ArchivedPDFs/Noise/OHare/ANMS/MonthlyReports/\\1/ORD_ANMS_Report_December_\\1.pdf", p),
  sub("/Community/Noise/Midway/ANMS/Quarterlyreports/\\d{4}/", "/Community/ArchivedPDFs/Noise/Midway/ANMS/Quarterly%20Reports/", p))
links$file <- file.path(cache, paste0(links$airport, "_", gsub("[^A-Za-z0-9]+", "_", sub("\\.pdf$", "", sub("^.*/ANMS/", "", links$path), ignore.case = TRUE)), ".pdf"))
links$url <- NA
for (i in seq_len(nrow(links))) for (p in unique(alternates(links$path[i]))) if (is.na(links$url[i]) && fetch(paste0(site, p), links$file[i])) links$url[i] <- paste0(site, p)
if (any(is.na(links$url))) cat("could not be downloaded:", paste(basename(links$path[is.na(links$url)]), collapse = ", "), "\n")
links <- links[!is.na(links$url), ]
cat("reports in hand:", sum(links$airport == "ohare"), "O'Hare,", sum(links$airport == "midway"), "Midway\n")

# ---- Read the runway use tables ---------------------------------------------
MON <- month.name
num <- function(x) suppressWarnings(ifelse(grepl("^[0-9.,]+$", x), as.numeric(gsub(",", "", x)), NA))
mon_rx <- paste0("^(", paste(MON, collapse = "|"), ")[ ,]+([0-9]{4})\\s+(.*)$")
parse_report <- function(L, airport, url) {
  out <- list()
  add <- function(sec, y, mo, hdr, v, kind, cur) out[[length(out) + 1]] <<- data.frame(
    airport = airport, year = y, month = mo, hours = kind, end = hdr, sec = sec, val = v, report_ym = cur, source_url = url)
  for (s in grep("Time of Day:", L, fixed = TRUE)) {
    tod <- tolower(trimws(sub("^.*Time of Day:", "", L[s])))
    back <- L[s:max(s - 3, 1)]; period <- back[grep("Period:", back, fixed = TRUE)][1]
    pm <- regmatches(period, regexpr(paste0("(", paste(MON, collapse = "|"), ")\\s+[0-9]{4}"), period, ignore.case = TRUE))
    if (is.na(period) || !length(pm)) next
    cur_mo <- match(tolower(sub("\\s+[0-9]{4}$", "", pm)), tolower(MON)); cur_y <- as.integer(sub("^.*\\s", "", pm)); cur <- cur_y * 12 + cur_mo
    kind <- if (grepl("10:00 p.m. to 7|nighttime|10pm", tod)) "night" else if (startsWith(tod, "7:00")) "day" else "all"
    hdr <- NULL; sec <- NULL
    for (l in L[s:min(s + 44, length(L))]) {
      t <- trimws(l)
      if (is.null(hdr) && grepl("\\b(4L|04L)\\b", t) && grepl("\\b(22L|31C|31L)\\b", t)) {
        t2 <- sub("^Runway\\s+", "", t); hdr <- gsub(" ", "", strsplit(t2, "\\s{2,}")[[1]])
        if (length(hdr) < 4) hdr <- strsplit(gsub(" & ", "&", t2), "\\s+")[[1]]
        next
      }
      # Midway's 2008 layout puts the month's values on the label line
      if (!is.null(hdr) && !grepl(" to ", period) && grepl("^(Departures|Arrivals)\\s+[0-9.,\\s]+$", t, perl = TRUE)) {
        v <- num(strsplit(sub("^\\S+\\s+", "", t), "\\s+")[[1]])
        if (length(v) == length(hdr)) add(if (startsWith(t, "Dep")) "dep" else "arr", cur_y, cur_mo, hdr, v, kind, cur)
        next
      }
      if (grepl("Average Daily Departures", t, fixed = TRUE) || t == "Departures") sec <- "dep"
      else if (grepl("Average Daily Arrivals", t, fixed = TRUE) || t == "Arrivals") sec <- "arr"
      else if (grepl("Percentage", t, fixed = TRUE)) break
      else if (!is.null(sec) && !is.null(hdr) && grepl(mon_rx, t, ignore.case = TRUE, perl = TRUE)) {
        g <- regmatches(t, regexec(mon_rx, t, ignore.case = TRUE, perl = TRUE))[[1]]
        v <- num(strsplit(trimws(g[4]), "\\s+")[[1]])
        if (length(v) == length(hdr)) add(sec, as.integer(g[3]), match(tolower(g[2]), tolower(MON)), hdr, v, kind, cur)
      }
    }
  }
  do.call(rbind, out)
}
raw <- do.call(rbind, lapply(seq_len(nrow(links)), function(i) {
  txt <- sub("\\.pdf$", ".txt", links$file[i])
  if (!file.exists(txt)) system2("pdftotext", c("-layout", shQuote(links$file[i]), shQuote(txt)), stderr = FALSE)
  parse_report(readLines(txt, warn = FALSE), links$airport[i], links$url[i])
}))
raw$lag <- raw$report_ym - (raw$year * 12 + raw$month)
raw <- raw[raw$lag %in% 0:1, ]   # a month's own report, or the previous-month row of the next one
raw$key <- paste(raw$airport, raw$year, raw$month, raw$hours, raw$end, raw$sec)
# Two copies of one month's own report must agree.
own <- raw[raw$lag == 0, ]
clash <- tapply(own$val, own$key, function(v) length(unique(ifelse(is.na(v), -1, v))) > 1)
if (any(clash)) warning("reports disagree with each other, first value kept: ", paste(head(names(clash)[clash], 10), collapse = "; "))
raw <- raw[order(raw$lag), ]; raw <- raw[!duplicated(raw$key), ]

use <- merge(raw[raw$sec == "dep", c("airport", "year", "month", "hours", "end", "val", "lag", "source_url")],
             raw[raw$sec == "arr", c("airport", "year", "month", "hours", "end", "val", "lag", "source_url")],
             by = c("airport", "year", "month", "hours", "end"), all = TRUE, suffixes = c("_dep", "_arr"))
names(use)[names(use) == "val_dep"] <- "dep"; names(use)[names(use) == "val_arr"] <- "arr"
use$from_own_month_report <- pmax(use$lag_dep, use$lag_arr, na.rm = TRUE) == 0
use$source_url <- ifelse(is.na(use$source_url_dep), use$source_url_arr, use$source_url_dep)

# ---- Which runway each printed end belongs to --------------------------------
ends <- rbind(
  data.frame(airport = "ohare",
             end = c("4L", "22R", "4R", "22L", "9C", "27C", "9L", "27R", "9R", "27L", "10C", "28C", "10L", "28R", "10", "28",
                     "10R", "28L", "14L", "32R", "14R", "32L", "15", "33"),
             runway = rep(c("04L/22R", "04R/22L", "09C/27C", "09L/27R", "09R/27L", "10C/28C", "10L/28R", "10L/28R",
                            "10R/28L", "14L/32R", "15/33", "15/33"), each = 2),
             side = rep(c("lo", "hi"), 12)),
  data.frame(airport = "midway",
             end = c("04L&04R", "22L&22R", "13C", "31C", "13C&13L", "31C&31R", "13L&13R", "31L&31R"),
             runway = rep(c("04R/22L", "13L/31R", "13L/31R", "13L/31R"), each = 2),
             side = rep(c("lo", "hi"), 4)))
use <- merge(use, ends, by = c("airport", "end"), all.x = TRUE)
if (any(is.na(use$runway))) stop("runway end names with no runway assigned: ", paste(unique(use$end[is.na(use$runway)]), collapse = ", "))
stopifnot(all(paste(use$airport, use$runway) %in% with(read.csv("input/runways.csv"), paste(airport, runway))))
# A renamed runway can turn up under its old and new name for the same month (two copies of a report).
# They must carry the same numbers; one is kept.
slot <- paste(use$airport, use$year, use$month, use$hours, use$runway, use$side)
same <- tapply(paste(use$dep, use$arr), slot, function(v) length(unique(v)) == 1)
if (!all(same)) stop("two names for one runway end disagree: ", paste(head(names(same)[!same], 10), collapse = "; "))
use <- use[order(!use$from_own_month_report), ]; use <- use[!duplicated(paste(use$airport, use$year, use$month, use$hours, use$runway, use$side)), ]
use <- use[order(use$airport, use$year, use$month, use$hours, use$runway, use$side),
           c("airport", "year", "month", "hours", "end", "runway", "side", "dep", "arr", "from_own_month_report", "source_url")]
write.csv(use, "input/runway_use.csv", row.names = FALSE, na = "")

have <- unique(use[, c("airport", "year", "month", "hours")])
for (a in c("ohare", "midway")) {
  h <- have[have$airport == a, ]; m <- unique(h$year * 12 + h$month)
  gap <- setdiff(seq(2008 * 12 + 1, max(m)), m)
  cat(sprintf("%s: %d months, %d-%02d to %d-%02d; missing: %s\n", a, length(m), (min(m) - 1) %/% 12, (min(m) - 1) %% 12 + 1,
              (max(m) - 1) %/% 12, (max(m) - 1) %% 12 + 1,
              if (length(gap)) paste(sprintf("%d-%02d", (gap - 1) %/% 12, (gap - 1) %% 12 + 1), collapse = ", ") else "none"))
}
cat("wrote input/runway_use.csv:", nrow(use), "rows;", sum(!use$from_own_month_report), "from the following month's report;",
    sum(is.na(use$dep) | is.na(use$arr)), "with a value printed n/a\n")
