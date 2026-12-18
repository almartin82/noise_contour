# Midway and O'Hare Noise Contour

## Start here

`docs/index.html` is an interactive walkthrough of the project. It starts with one reading at one monitor and builds up to the full noise surface and a year by year check of how accurate it is. Open the file in a browser, or serve the `docs/` folder with GitHub Pages.

`fetch_report_readings.R` pulls annual and monthly readings (2008 through 2025) and monitor locations out of the city's noise reports into `input/anms_report_readings.csv` and `input/monitor_locations.csv`. It needs the `pdftotext` command.

`build_tutorial_data.R` builds the data behind that page from the files in `input/`, so it runs without CCAO database access (`Rscript build_tutorial_data.R`, needs `sf`, `gstat`, `dplyr`, `tidyr` and `jsonlite`).

`docs/address.html` is an address lookup page: type an address near either airport and it shows the modeled noise there, month by month back to 2008, with a range. It runs a newer model than the walkthrough does. `build_address_model.R` fits and scores that model (monthly readings, a runway term weighted by how busy each runway end was that month, an allowance for reading error, no assumed points) and writes `docs/model.js`; `docs/noise_math.js` is the same arithmetic for the browser. Hiding one monitor at a time, it misses an annual figure by about 3.2 DNL, against about 4.2 for the original method on the same 718 monitor-years. `fetch_report_readings.R` also writes the runway table it needs, `input/runways.csv`, and `fetch_runway_use.R` pulls monthly departures and arrivals by runway out of the same city reports into `input/runway_use.csv` (about 290 PDFs, so set `ANMS_CACHE` to a folder to keep them between runs).

`address_card.R` (still on the earlier model, so its numbers differ from the lookup page) makes two images for any address inside the study areas: a summary card with the modeled noise level, and a step by step picture of how that number is made. Run `Rscript address_card.R "5700 S Cicero Ave, Chicago, IL 60638"`, or add `--latlon 41.7868,-87.7416` to place the address yourself instead of sending it to the US Census geocoder. Images land in `output/address_cards/`, which git ignores. It also needs `ggplot2`, `ggrepel`, `patchwork` and `ragg`.

## Overview

This repo captures the work I conducted as a Cook County Assessor's Office (CCAO) data intern in the Winter of 2022 to build a surface to reflect noise values surrounding O'Hare and Midway airports. The work can be seen in the CCAO [gitlab repository](https://gitlab.com/ccao-data-science---modeling). However, the exact location of the work will move, so I am putting my code here as a stable location to show it. I summarize the overall goal of the project and the results as well as describe repo contents below. 

## Report Abstract

**Problem:** The CCAO previously used a polygon surrounding O'Hare airport to demarcate properties that had high sound exposure. They used a binary variable to capture airport sound. This is unsatisfactory because it does not take into account sound from Midway airport at all or the continuous nature of sound surrounding O'Hare. 

**Data:** We collected data from noise monitoring stations surrounding O'Hare and Midway which is publicly available from the Chicago Department of Aviation's website. The completed dataframe had columns representing year, location of noise monitor, and a measure of sound level for that given location and year (in DNL). 

**Analysis:** We interpolated these points to continuous surfaces reflecting noise surrounding both Chicago airports using two methods: inverse distance weighting and ordinary kriging. To test the best parameters associated with both models, we performed Leave One Out Cross-Validaton. 

**Conclusion:** Our best performing surface was an odinary kriging surface and had an RMSE of about 3.86 DNL. To contextualize, a quiet urban setting could have DNL of around 55 while standing approximately 3 feet from a honking car could have DNL of about 110 (see [here](https://www.faa.gov/regulations_policies/policy_guidance/noise/basics/) for a great graphic from the FAA). 



## Repo Contents

`ohare_sound.Rmd` is the heart of this repo. It contains code to clean and compile the airport sound monitoring location dataset, preliminary data visualization, code to build and evaluate model surfaces, code to create more fine-grained model surfaces, and finally code to write those surfaces. 

`input` is a folder containing datasets used to process the data. Some of them were pulled from CCAO's AWS S3 buckets where they store data in the cloud. 

`output/krig_demo` shows pdfs of kriging surfaces created.

`airport_sound_report.Rmd` is a R Markdown file used to create a report summarizing this work. That report can also be found in the repo or via [this link](https://github.com/Deckart2/noise_contour/blob/main/airport_sound_report.pdf). 

`create_midway_data.R` is a short script that creates dataframe for noise monitoring stations surrounding Midway airport. 
