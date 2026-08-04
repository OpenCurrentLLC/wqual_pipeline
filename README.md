# wqual_pipeline

Acquisition and harmonization of global surface-water fecal indicator bacteria
(FIB) records from public monitoring archives.

This repository is the **data half** of the manuscript *"Eleven Million
Measurements, Two Blind Spots: The State of Global Surface-Water Fecal Indicator
Monitoring."* It retrieves raw records from nine public sources, converts each to
a common schema and unit, deduplicates across sources, and emits a single
harmonized table. Cleaning, analysis, and figures happen downstream in the
[`global_ecoli`](https://github.com/matthewross07/global_ecoli) repository, which
begins where this one ends.

| Stage | Repository |
|---|---|
| Retrieval and harmonization of 11.1 M records from 9 sources | **this repository** |
| Cleaning, analysis, figures, reported statistics | `global_ecoli` (packaged as a Code Ocean capsule) |

## Output

`data/harmonized/harmonized.feather` — **11,151,268 observations × 17 columns**,
one row per measurement, all values in CFU/100 mL.

| Column | Meaning |
|---|---|
| `date`, `time_local` | Sample date; local time where reported |
| `var` | Indicator name as labeled by the source |
| `val`, `unit`, `orig_unit` | Value in CFU/100 mL, plus the unit as originally reported |
| `censor_side` | `left` / `right` / `NA` for values at a detection limit |
| `site_id`, `lat`, `lon`, `state`, `loc_type` | Site identity, position, country or US state, waterbody type |
| `BWCat` | Eionet bathing-water category (`C` coastal, `T` transitional, `L` lake, `R` river) |
| `org`, `method`, `source`, `USGSpcode` | Reporting organization, analytical method, source archive, USGS parameter code |

`data/harmonized/harmonized_annual.feather` (14,853 rows) holds Brazil's ANA
records separately, because that source publishes annual min/max/median
summaries rather than individual observations. It is not part of the 11.1 M.

## Sources

| `source` | Archive | Coverage | Retrieval |
|---|---|---|---|
| `WQP` | Water Quality Portal (USGS / EPA / NWQMC) | USA + territories | API via `dataRetrieval`, looped over states; 13 high-volume states chunked by county |
| `Eionet` | EEA Eionet CDR, Bathing Water Directive reporting | 31 EU/EEA countries | HTML scrape of the deliveries interface, then per-envelope XML/GML/XLS downloads |
| `UK Open WIMS` | Environment Agency Water Quality Archive | England | REST API, paginated CSV by determinand group × year |
| `GEMStat` | UN GEMS/Water | MX, IN, US, CA, UY | **Manual** bulk download ([Zenodo](https://zenodo.org/records/14230628)) |
| `DataStream` | DataStream (Gordon Foundation) | Canada | `datastreamr` OData API, chunked by region × year |
| `Hub'Eau` | Hub'Eau / Naïades | France | `hubeau` package, chunked by year with month fallback at the 20,000-row API cap |
| `NMMP` | National Microbial Monitoring Programme (DWS) | South Africa | **Manual** — scraper kept in `scratch/nmmp_south_africa_scrape.R` |
| `LAWA` | Land, Air, Water Aotearoa | New Zealand | **Manual** XLSX from [lawa.org.nz](https://www.lawa.org.nz/download-data) |
| `WPdx` | Water Point Data Exchange (WPdx-Basic) | 23 countries, mostly sub-Saharan Africa | **Manual** CSV download |

Five of the nine have no retrieval script: their data must be downloaded by hand
into the matching `data/raw/` subdirectory before the corresponding `munge_`
script will run. The URL is in a comment at the top of each munge script.

`resources/sources.txt` records sources considered and deliberately excluded,
with reasons — chiefly pre-2006 EEA bathing water (raw values not systematically
digitized), India's CPCB NWMP and China's ESSD dataset (monthly averages only),
and Australian state portals (Queensland is behind an access wall).

## Running it

There is **no driver script.** Scripts are run by hand, in three stages:

```
src/retrieve_<source>.R   ->  data/raw/<source>/
src/munge_<source>.R      ->  data/munged/<source>_munged.feather
src/final_harmonize.R     ->  data/harmonized/harmonized.feather
```

Each stage depends only on the files the previous one wrote, so sources are
independent of each other and can be re-run individually. `final_harmonize.R`
reads *every* feather in `data/munged/`, so a source is included in the output
purely by virtue of having been munged.

`src/final_harmonize.R` normalizes `loc_type` to a controlled vocabulary, drops
rows missing coordinates, date, or indicator, averages exact duplicates, and then
deduplicates across sources on a fuzzy key of date, indicator, value rounded to
0.1, and coordinates rounded to two decimals (~1 km) — keeping whichever row
carries the most metadata. This last step matters because several archives
re-publish each other's records; GEMStat in particular overlaps WQP and
DataStream.

`src/helpers.R` (~1,800 lines) is the shared library: unit standardization and
detection-limit handling, the QC-rejection token list, the Eionet crawler and
XML/GML parsers, and coordinate repair (CRS detection, axis-order and
longitude-sign fixes, DMS parsing).

### Configuration and credentials

`cfg/paths.csv` maps `rawdir`, `mungedir`, and `harmonizedir` to their locations;
every script reads it. `cfg/wqp_vars.txt` lists the WQP characteristic names to
pull.

Two credentials are needed, both gitignored and neither included here:

- **`API_USGS_PAT`** in `.Renviron` — USGS/WQP personal access token, used
  implicitly by `dataRetrieval`.
- **`cfg/datastream_api_key.txt`** — free DataStream API key from
  [datastream.org](https://datastream.org). `retrieve_datastream.R` stops without it.

Eionet, Hub'Eau, and the UK Environment Agency are all unauthenticated.

### Requirements

R 4.6 (developed on 4.6.1). There is no `renv` lockfile; dependencies are the
`library()` calls in `src/`. The substantial ones are `arrow`/`feather`,
`data.table`, `sf`, `dplyr`/`tidyr`/`stringr`/`readr`, `httr2`, `xml2`, plus the
source-specific clients `dataRetrieval`, `datastreamr`, and `hubeau`.

Disk and memory are the real constraints. `data/` is gitignored and reaches
**~149 GB** on a full build; `final_harmonize.R` holds all munged sources in
memory at once, roughly 2.3 GB before aggregation.

## Repository layout

```
src/            retrieve_*, munge_*, final_harmonize.R, helpers.R
src/inactive/   superseded retrievers kept for reference (see below)
cfg/            paths and per-source variable lists
resources/      source survey notes; WQP QC code reference
scratch/        one-off scrapes and diagnostics, incl. the NMMP scraper
data/           gitignored: raw/, munged/, harmonized/, recon/
```

## Known rough edges

These are recorded rather than fixed, since the harmonized output is already
built and archived:

- **`src/munge_waterbase.R` does not run and should not be run.** EEA Waterbase
  turned out not to carry FIB data, and the script was left mid-exploration: it
  reads from `~/Downloads`, references undefined objects, and its final line
  would overwrite `gemstat_munged.feather`. No `waterbase` source appears in the
  output. `cfg/waterbase_vars.csv` exists only for this script.
- **Indicator labels are not collapsed across sources.** `Fecal Coliform` and
  `Fecal coliforms`, `Total Coliform` and `Total coliforms`, `Enterococcus` and
  `Intestinal enterococci` all survive as distinct `var` values. Merging them
  into indicator classes is `clean_data.R`'s job downstream.
- **`state` mixes granularity and spelling.** 122 distinct values, combining US
  state names with country names, including `Mexico`/`México` and
  `USA`/`United States of America (the)`. Standardization happens downstream.
- **Implausible dates are left in deliberately.** The nominal span runs from year
  0207 to 2911, all source typos; the effective range is about 1965–2026 (median
  2013). Date filtering is downstream, so that the record cascade in
  `global_ecoli` can count exactly what cleaning removes.
- `src/munge_eionet.R` hardcodes `plan(multisession, workers = 20)`. Lower it on
  a smaller machine.
- `src/inactive/` holds retrievers replaced by manual downloads: Brazil ANA's
  observation-level service (requires government access), Queensland's WMIP API
  (access wall), and NZ LAWA's per-council Hilltop endpoints.

## License and AI use

Code is MIT-licensed; see [`LICENSE`](LICENSE).

The harmonized dataset is released under CC BY 4.0; see
[`LICENSE-DATA`](LICENSE-DATA). That covers OpenCurrent's harmonized
*compilation* only — the underlying observations remain the property of the
originating monitoring programs and carry their own attribution requirements,
which must be passed on to anyone you share the data with. They are listed in the
manuscript's Data Availability statement.

Use of AI-assisted coding tools is disclosed in [`AI_USE.md`](AI_USE.md).
