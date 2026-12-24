# Data and R code for analyzing the stream water isotopes of the Pituffik Peninsula, Greenland

This repository contains the data and code needed to reproduce the analyses, figures, and mixing model results of:

> Akers, P. D., Kopec, B. G., Bailey, H., Colgan, W., Solgaard, A., Klein, E. S., & Welker, J. M. Ice sheet meltwater dominance arrives weeks earlier in a near-record Greenland melt year. Submitted to *Geophysical Research Letters*.

The study examines the isotopic composition (d18O, d2H, dxs) and water sources of the Pituffik and Sioraq Rivers, northwest Greenland. Stream water was sampled from June through August 2018 and from 17 July to 1 August 2019.

To cite these data or code, please use the Zenodo DOI of the version you used.

## Changes in this version

- New analysis script (version 3), which replaces the earlier script and produces all figures of the paper and its supporting information except Figure S2 (photographs).
- The main mixing model now uses flat priors (0.25 for each source, standard deviation 0.33). The mixing model output files have been replaced.
- The lentic end member now has 22 samples from 11 lakes and pools. It previously had 25 samples from 13.
- New data files: sensitivity scenario output, full-season lentic samples, aged snow samples, modeled discharge, and long-term weather records.
- New image files used to build Figures 1 and 2.
- USAF daily precipitation now has likely entry errors corrected individually, in place of a 10.2 mm daily cap. This changes `prcp_H2O` in `pituffik_iso_wx_day.csv` on 11 days.
- Corrections to this README: the dxs formula, the lentic source descriptions, and the units of USAF snow depth and wind speed.

## Running the code

1. Put the script, data files, and image files in one folder, and set it as the R working directory.
2. Run `pituffik_stream_iso_analyses_script_v3.R` from the top in a fresh R session.

Figures are saved as PDF and PNG files in a `Figures` folder, which the script creates if needed.

Required R packages: tidyverse, cowplot, patchwork, broom, simmr, Rmisc, scales, and png. The simmr package also needs JAGS (https://mcmc-jags.sourceforge.io) to be installed.

Two slow steps are commented out in the script, and their output is read from the files provided here:

- **Mixing model runs (simmr).** These take many hours.
- **Extraction of modeled discharge.** This needs the ncdf4 and sf packages and the original files of Mankoff et al. (2020).

## Files

| File | Contents |
|---|---|
| `pituffik_stream_iso_analyses_script_v3.R` | All analyses and figures |
| `pituffik_stream_iso_2018_2019.csv` | Stream water isotopes |
| `pituffik_stream_sources_iso_2018_2019.csv` | Source water (end member) isotopes |
| `fullseason_lentic.csv` | All samples from the lakes and pools of the lentic end member |
| `pituffik_aged_snow_2018_2019.csv` | Aged snowpack isotopes |
| `pituffik_sample_sources_iterations.csv` | Main mixing model output |
| `pituffik_catchment_sources_iterations.csv` | Catchment-level mixing model output |
| `pituffik_sensitivity_sample_iterations.csv` | Output of the main model and 14 sensitivity scenarios |
| `pituffik_iso_wx_day.csv` | Daily weather and water vapor isotopes, 2017–2020 |
| `pituffik_pet_1981_2023.csv` | Daily potential evapotranspiration |
| `THU_L_melt_data.csv` | Snow height and ice surface elevation at THU-L |
| `pituffik_mankoff_discharge_2018_2019.csv` | Daily modeled river discharge |
| `pituffik_wmo_daywx_1951-2023_QC.csv` | Daily weather, NOAA GHCN-Daily, 1951–2023 |
| `thule_climo_USAF_day_QC.csv` | Daily weather, USAF, 2000–2021 |
| `fig_1a_map.png` | Study region map (Figure 1a) |
| `fig_2a_albedo.png` | July albedo maps (Figure 2a) |
| `fig_2c_rampmelt.png` | Ice ramp photographs (Figure 2c) |

Dates are given as DD/MM/YYYY, except in the mixing model output and modeled discharge files, which use YYYY-MM-DD.

## Isotope data

### Columns shared by the isotope files

- **sample_id**: Unique sample identification.
- **date**: Date of sampling.
- **latitude**, **longitude**: Location of the sample site, in decimal degrees.
- **elevation**: Elevation of the sample site, in meters above sea level, extracted from ArcticDEM.
- **d18O**, **d2H**: Oxygen and hydrogen stable isotopic ratios in delta notation, measured on a Picarro L2130-i. Multiply by 1000 to express in permil (‰).
- **dxs**: Deuterium excess, calculated as dxs = d2H - 8*d18O. Multiply by 1000 to express in permil (‰).
- **site_name_original**: Common name of the sampling site.
- **catchment_name**, **alt_catchment_name**: Name and alternate name of the catchment that holds the site (not in the aged snow file).
- **qc_flag**: Samples flagged (1) during quality checking for total loss, vial cracking, and/or evaporative water loss. The script excludes flagged samples.

### pituffik_stream_iso_2018_2019.csv

119 stream water samples from the Pituffik and Sioraq River systems, of which 115 passed quality checking. Additional columns:

- **type**, **type_number**: Type of water sampled, as text and as a number. All samples in this file are streams (3).
- **stream_group**: River system that the sample belongs to (Pituffik or Sioraq).
- **minor_stream_group**: Stream subgroup that the sample belongs to.

### pituffik_stream_sources_iso_2018_2019.csv

95 samples that define the four mixing model end members. Additional columns:

- **sourcetype**: End member: `glacial`, `snowpack`, `prcp_act` (summer rain + active layer water), or `lentic`.
- **sourcetype_detailed**: Subtype: `direct_ice`, `firn`, or `runoff` (glacial); `premelt` or `freshet` (snowpack); `prcp` or `active` (rain + active layer); `lake` or `pool` (lentic).

**Note on sample names:** Four glacial samples have "SurfaceSnow" in their sample_id (2019_165, 2019_166, 2019_167, and 2019_184). These are multi-year ice or firn chipped from the ice sheet margin, not seasonal snow, and are correctly assigned to the glacial end member.

### fullseason_lentic.csv

All 36 samples from the 11 lakes and pools of the lentic end member. The script uses them for the local evaporation line, lentic seasonality, and the lentic sensitivity scenarios. The main lentic end member uses 22 of these samples: the latest sample per lake or pool in each year.

### pituffik_aged_snow_2018_2019.csv

33 samples of aged remnant snowpack from July and August 2018 and July 2019. These are not part of the main snowpack end member and are used only in the `snow_aged` sensitivity scenario.

## Mixing model output

### Columns shared by the mixing model files

Each `_frac` column is the mean of the model's output distribution for that source's contribution (0 to 1), and each `_frac_sd` column is its standard deviation.

- **glacial_frac**, **glacial_frac_sd**: Glacial source.
- **snowpack_frac**, **snowpack_frac_sd**: Seasonal snowpack source.
- **prcp_act_frac**, **prcp_act_frac_sd**: Summer rain + active layer source.
- **lentic_frac**, **lentic_frac_sd**: Lentic source.

### pituffik_sample_sources_iterations.csv

Source contributions to each of the 115 stream samples from 100 iterations of the main model. Also includes **sample_id**, **stream_group**, **minor_stream_group**, and **date**, as defined above.

### pituffik_catchment_sources_iterations.csv

Source contributions to all samples of each river system modeled as a group, from 10 iterations. **stream_group** gives the river system. These runs set the priors of the `prior_catchment` scenario.

### pituffik_sensitivity_sample_iterations.csv

Source contributions to each stream sample under the main model (100 iterations) and 14 alternative scenarios (10 iterations each). Has the same columns as the main model file, plus:

- **iteration**: Iteration number within the scenario.
- **scenario**: Name of the scenario:

| Scenario | Difference from the main model |
|---|---|
| `base` | None (main model) |
| `prior_none` | simmr default priors |
| `prior_flat_sd020`, `prior_flat_sd010` | Flat priors with standard deviations of 0.20 and 0.10 |
| `prior_catchment`, `prior_sd020`, `prior_sd010` | Catchment-derived priors with standard deviations of 0.33, 0.20, and 0.10 |
| `prior_crossyr` | Catchment-derived priors from the other year's samples only |
| `tracers_2` | Only d18O and d2H as tracers |
| `snow_evolved_1`, `snow_evolved_2`, `snow_evolved_3` | Snowpack d18O enriched by 1, 2, and 3‰ for samples from 1 July onward |
| `snow_aged` | Measured aged snow as the snowpack end member for samples from 1 July onward |
| `lentic_full` | Lentic end member from all 36 lentic samples |
| `lentic_period` | Lentic end member matched to the sampling period |

The `snow_aged` scenario was run separately from the others, using simmr 0.5.3 and a faster function that gives the same priors as `simmr_elicit`.

## Weather, melt, and discharge data

### pituffik_iso_wx_day.csv

Daily weather and water vapor isotope data from Pituffik Space Base, August 2017 through May 2020. Most of these data were published in Akers et al. (2020), which has more information on their collection. Temperature, dew point, pressure, and humidity at the SMT site are from Muscari et al. (2018).

- **daybreak**: Date of the row.
- **wind_az**, **wind_sp**: Mean wind azimuth (degrees) and speed (m/s).
- **H2O**: Specific humidity of ambient air, measured on a Picarro L2130-i, in ppmv.
- **d18O**, **d2H**: Mean stable isotopic ratios of ambient water vapor in delta notation. Multiply by 1000 to express in permil (‰).
- **dxs**: Mean deuterium excess of ambient water vapor, calculated as dxs = d2H - 8*d18O. Multiply by 1000 to express in permil (‰).
- **tavg**, **tdew**: Mean air and dew point temperature at the SMT site, in °C.
- **pres**: Mean station air pressure at the SMT site, in mb.
- **rh_ice**: Mean relative humidity with respect to ice at the SMT site, in percent.
- **nao**, **ao**, **aao**, **pna**: Daily climate indices.
- **seaice**: Baffin Bay sea ice extent, in km².
- **mo**, **sn**: Month and season.
- **tmax_af**, **tmin_af**, **tavg_af**, **tdew_af**: Maximum, minimum, and mean air temperature and mean dew point measured by USAF at THU airport, in °C.
- **wind_pk_az_af**, **wind_pk_sp_af**: Azimuth (degrees) and speed (knots) of the maximum wind measured by USAF.
- **prcp_snow**: Snowfall measured by USAF, in mm.
- **prcp_H2O**: Precipitation (water equivalent) measured by USAF, in mm, with likely entry errors corrected as described for `thule_climo_USAF_day_QC.csv`.
- **snow_depth**: Depth of snow on the ground measured by USAF, in inches (T = trace).
- **prcp_occur**: Whether USAF recorded precipitation that day (1 = yes), including trace amounts.

### thule_climo_USAF_day_QC.csv

Daily weather measured by USAF at THU airport, 2000–2021. The script uses it for annual and September–May precipitation.

- **tmax**, **tmin**, **tavg**, **tdew**: Maximum, minimum, and mean air temperature and mean dew point, in °C.
- **wind.pk.dir**, **wind.pk.sp**: Direction (degrees) and speed (knots) of the maximum wind.
- **prcp.snow**: Snowfall, in mm.
- **prcp.H2O**: Precipitation (water equivalent), in mm, after quality control (see below). Trace amounts are set to 0.
- **prcp.H2O.qc**: Quality control rule applied to prcp.H2O (0 = none; 1 or 2 = rule below).
- **snow.depth**: Depth of snow on the ground, in inches.
- **day**, **mo**, **yr**, **date**: Day, month, year, and date.
- **prcp.H2O.orig**, **prcp.snow.orig**: Precipitation and snowfall as originally recorded, in inches (T = trace).

**Quality control of prcp.H2O:** Some precipitation entries appear to be snowfall entered in the wrong column. Two rules correct 21 days:

1. **Freezing days with measurable snowfall** (tmax ≤ 0 °C, snowfall ≥ 0.1 in): if precipitation is at least 0.3 times the snowfall, it is replaced by one-tenth of the snowfall, the station's typical ratio (15 days).
2. **Below-freezing days with no or only trace snowfall** (tmax < 0 °C): if precipitation is at least 0.05 in (1.3 mm), the entry is taken to be snowfall and divided by 10 (6 days).

All other high values are kept as recorded. Earlier versions of these data, including the values in Akers et al. (2024), capped daily precipitation at 10.2 mm (0.4 in) instead. The cap has been removed.

### pituffik_wmo_daywx_1951-2023_QC.csv

Daily weather for Pituffik, October 1951 through June 2023, from NOAA's GHCN-Daily (station GLW00017605; Menne et al., 2012a, 2012b). The script uses it for June–August air temperature.

- **station**, **name**, **lat**, **long**, **elevation**: Station ID, name, location (decimal degrees), and elevation (m).
- **date**: Date of the row.
- **prcp**, **snow**, **snow_depth**, **snow_depth_we**: Precipitation, snowfall, snow depth, and water equivalent of snow on the ground, in mm.
- **tmax**, **tmin**: Maximum and minimum air temperature, in °C.
- **tavg**: Mean air temperature used in the analyses, in °C.
- **tavg_orig**, **tavg_calc**: Mean air temperature as reported, and as calculated from tmax and tmin, in °C.
- **windgust_dir**, **windgust_speed**: Direction (degrees) and speed (m/s) of the peak wind gust.

### pituffik_pet_1981_2023.csv

Daily potential evapotranspiration (PET) for the Pituffik region, extracted from the global database of Singer et al. (2021).

- **pet**: PET, in mm/day.
- **date**, **yr**, **mo**, **doy**, **sn**: Date, year, month, day of year, and season.

### THU_L_melt_data.csv

Melt data from the THU-L weather station (How et al., 2022). Data from the Programme for Monitoring of the Greenland Ice Sheet (PROMICE) are provided by the Geological Survey of Denmark and Greenland (GEUS) at http://www.promice.dk.

- **date**, **yr**, **doy**: Date, year, and day of year.
- **snow_height**: Height of the snowpack above the ice surface, in m.
- **z_ice_surf**: Elevation of the ice surface, in m, relative to its elevation when the station was installed.
- **z_ice_surf_yr_anom**: Elevation of the ice surface, in m, reset to 0 on 1 January to show annual surface loss from ablation.

### pituffik_mankoff_discharge_2018_2019.csv

Daily modeled discharge at the mouths of the Pituffik and Sioraq Rivers, extracted from Mankoff et al. (2020).

- **date**, **yr**, **doy**: Date, year, and day of year.
- **stream_group**: River (Pituffik or Sioraq).
- **rcm**: Regional climate model (MAR or RACMO).
- **q_ice**, **q_land**, **q_total**: Discharge from ice runoff, from land runoff, and in total, in m³/s.
- **ice_share**: Ice runoff as a share of total discharge (0 to 1).

## Data sources

- Akers et al. (2020). *Atmospheric Chemistry and Physics*, 20, 13929–13955. https://doi.org/10.5194/acp-20-13929-2020
- Akers et al. (2024). *Water Resources Research*, 60(10), e2023WR036121. https://doi.org/10.1029/2023WR036121
- How et al. (2022). PROMICE and GC-Net automated weather station data in Greenland. GEUS Dataverse. https://doi.org/10.22008/FK2/IW73UU
- Mankoff et al. (2020). Greenland liquid water discharge from 1958 through 2019. *Earth System Science Data*, 12, 2811–2841. https://doi.org/10.5194/essd-12-2811-2020
- Menne et al. (2012a). Global Historical Climatology Network - Daily (GHCN-Daily), Version 3. NOAA National Climatic Data Center. https://doi.org/10.7289/V5D21VHZ
- Menne et al. (2012b). An overview of the Global Historical Climatology Network-Daily database. *Journal of Atmospheric and Oceanic Technology*, 29, 897–910. https://doi.org/10.1175/JTECH-D-11-00103.1
- Muscari et al. (2018). Meteorological data at the Thule High Arctic Atmospheric Observatory (THAAO_Met). ENEA. https://doi.org/10.13127/THAAO/MET
- Singer et al. (2021). Hourly potential evapotranspiration at 0.1° resolution for the global land surface from 1981-present. *Scientific Data*, 8, 224. https://doi.org/10.1038/s41597-021-01003-9
- USAF (2021). THU weather observations, Thule Air Base, Greenland. 821 SPTS/OSW, USAF.
