#===============================================================================
#===============Pituffik Stream Isotope Script==================================
#===============================================================================
# Stream water isotopes of the Pituffik and Sioraq Rivers, Pituffik Peninsula,
# northwest Greenland, sampled in 2018 and 2019. This script reproduces the
# analyses and figures of the paper and its supporting information.
# Written by Pete D. Akers, July 2024 to December 2026 (version 3).
#
# To run: set the working directory to the folder that holds the data files
#  listed below and a "Figures" folder, then run the script from the top in a
#  fresh R session. Figures are saved to Figures/ as PDF and PNG files.
#
# Data files read:
#  pituffik_stream_iso_2018_2019.csv         Stream water isotopes
#  pituffik_stream_sources_iso_2018_2019.csv Source water (end member) isotopes
#  fullseason_lentic.csv                     All lentic samples, 2018 and 2019
#  pituffik_aged_snow_2018_2019.csv          Aged (remnant) snowpack samples
#  pituffik_iso_wx_day.csv                   Daily weather at Pituffik
#  pituffik_pet_1981_2023.csv                Daily potential evapotranspiration
#  THU_L_melt_data.csv                       THU-L snow height and ice surface
#  pituffik_mankoff_discharge_2018_2019.csv  Daily modeled discharge (Mankoff et al., 2020)
#  pituffik_wmo_daywx_1951-2023_QC.csv       GHCN-Daily weather (Menne et al., 2012), 1951-2023
#  thule_climo_USAF_day_QC.csv               USAF daily weather, 2000-2021
#  pituffik_sample_sources_iterations.csv    Main mixing model output (100 iterations)
#  pituffik_catchment_sources_iterations.csv Catchment-level mixing model output
#  pituffik_sensitivity_sample_iterations.csv All sensitivity scenario output
#
# Image files read (exported from Illustrator; without them, or without the png
#  package, the complete Figures 1 and 2 are skipped and the rest still runs):
#  fig_1a_map.png                            Figure 1a, study region map
#  fig_2a_albedo.png                         Figure 2a, July albedo maps
#  fig_2c_rampmelt.png                       Figure 2c, ice ramp photographs
#
# The mixing model runs (simmr) take many hours and are commented out; their
#  output is read from the iteration files above. The extraction of the Mankoff
#  et al. (2020) discharge from its NetCDF files is also commented out; its
#  output is pituffik_mankoff_discharge_2018_2019.csv.

# Loading required packages (Rmisc is used for its CI() function only)
library(cowplot)
library(tidyverse)
library(simmr)
library(broom)
library(patchwork)

# Defining common plot elements (supporting figures)
common_x <- scale_x_date(
  name = NULL,
  position = "bottom",
  limits = as.Date(c("2018-06-10", "2018-08-25")),
  date_breaks = "2 weeks",
  date_labels = "%d %b"
)

common_theme <- theme(
  legend.position = "none",
  axis.title.x = element_text(size = 20, color = "gray40"),
  axis.text.x  = element_text(size = 14, color = "gray40", angle = 45, hjust = 1),
  axis.ticks.x = element_line(color = "gray40"),
  axis.line.x  = element_line(color = "gray40")
)

y_axis_theme <- function(y_axis_col) {
  theme(
    axis.title.y = element_text(size = 20, color = y_axis_col),
    axis.text.y  = element_text(size = 14, color = y_axis_col),
    axis.ticks.y = element_line(color = y_axis_col),
    axis.line.y  = element_line(color = y_axis_col)
  )
}

# Axis titles for the supporting figures (italic delta notation, italic dxs)
si_iso_ylabs <- list(d18O = expression(italic('δ')^{18}*O~"(‰)"),
                     d2H = expression(italic('δ')^{2}*H~"(‰)"),
                     dxs = expression(italic(dxs)~"(‰)"))

# Panel titles for the supporting figures, in the style of Figures 2 and 3:
#  "a) Title" in regular type, left-aligned above the panel. Set
#  si_panel_title_face to "italic" and si_panel_title_color to "gray40" for the
#  lighter italic version.
si_panel_title_size <- 20 # pt
si_panel_title_face <- "plain"
si_panel_title_color <- "gray15"
si_panel_title <- function(label) {
  ggdraw() + draw_label(label, x = 0.005, y = 0.5, hjust = 0, vjust = 0.5, size = si_panel_title_size,
                        fontface = si_panel_title_face, color = si_panel_title_color)
}

# Function saving a figure to the Figures folder as PDF and PNG
dir.create("Figures", showWarnings = FALSE)
save_figure <- function(plot_in, file_stem, width, height) {
  ggsave(file.path("Figures", paste0(file_stem, ".pdf")), plot_in, width = width, height = height, device = cairo_pdf)
  ggsave(file.path("Figures", paste0(file_stem, ".png")), plot_in, width = width, height = height, dpi = 600, bg = "white")
}


####======Reading in data========####
stream_group_index <- c("Pituffik", "Sioraq")

minor_stream_group_index <- c("Pituffik Mouth", "Pituffik Snoutwash", "Pituffik Ice Wall", "Pituffik Ice Wall Head",
                              "Sioraq Mouth", "Sioraq Pingorsuit", "Other Sioraq", "Sioraq Blackmoss", "Sioraq Tuto", "Sioraq Tuto Head")

freq_stream_group_index <- c("Pituffik Mouth", "Pituffik Snoutwash", "Pituffik Ice Wall", # The sites frequently sampled
                             "Sioraq Mouth", "Sioraq Tuto", "Sioraq Pingorsuit")

stream_iso_full <- as_tibble(read.csv("pituffik_stream_iso_2018_2019.csv", header=TRUE, sep=","))
stream_iso_full$date <- as.Date(stream_iso_full$date, format= "%d/%m/%Y")
stream_iso_full$yr <- year(stream_iso_full$date) # Extracting year
stream_iso_full$doy <- yday(stream_iso_full$date)
stream_iso_full$stream_group <- factor(stream_iso_full$stream_group, levels=stream_group_index)  # Making so the order is always correct
stream_iso_full$minor_stream_group <- factor(stream_iso_full$minor_stream_group, levels=minor_stream_group_index)  # Making so the order is always correct
stream_iso <- stream_iso_full[stream_iso_full$qc_flag != 1, ] # Removing data flagged for quality

# Subsetting samples only from frequently sampled sites and streams
freq_stream_iso <- stream_iso %>%
  filter(minor_stream_group %in% freq_stream_group_index)

# Setting plotting and analysis variables
iso_clm <- c("d18O", "d2H", "dxs") # columns with plotting data
iso_clm_index <- NA
for (i in 1:length(iso_clm)) {
  iso_clm_index[i] <- which(colnames(stream_iso) == iso_clm[i])
}

# Creating sourcetype variable sets
sourcetype_index <- c("glacial", "snowpack", "prcp_act", "lentic")
sourcetype_detailed_index <- c("direct_ice", "firn", "runoff", "premelt", "freshet",
                               "prcp", "active", "lake", "pool")

# Stream water source isotopic data
sources_iso_full <- as_tibble(read.csv("pituffik_stream_sources_iso_2018_2019.csv", header=TRUE, sep=","))
sources_iso_full$date <- as.Date(sources_iso_full$date, format= "%d/%m/%Y")
sources_iso_full$yr <- year(sources_iso_full$date)
sources_iso_full$doy <- yday(sources_iso_full$date)
sources_iso_full$mo <- month(sources_iso_full$date)

# Further source data structuring and QC
sources_iso_full$sourcetype <- factor(sources_iso_full$sourcetype, levels=sourcetype_index)  # Making so the order is always correct
sources_iso_full$sourcetype_detailed <- factor(sources_iso_full$sourcetype_detailed, levels=sourcetype_detailed_index)  # Making so the order is always correct
sources_iso <- sources_iso_full %>%
  filter(qc_flag != 1) # Removing data flagged for quality

# Setting sources summary data
sources_iso_mean <- sources_iso %>% # Stream source waters mean isotopic values
  group_by(sourcetype) %>%
  summarize(across(all_of(iso_clm),  \(x) mean(x, na.rm = TRUE)))
sources_iso_sd <- sources_iso %>% # Stream source waters standard deviation of isotopic values
  group_by(sourcetype) %>%
  summarize(across(all_of(iso_clm),  \(x) sd(x, na.rm = TRUE)))

# Creating color-iso variable table
iso_color_names <- c("turquoise3", "firebrick", "mediumorchid4")
iso_color_index <- data.frame(colnames(stream_iso[iso_clm_index]), iso_color_names[seq(1,length(iso_clm_index))])
colnames(iso_color_index) <- c("iso", "color")

# Other plotting color schemes
colorset_catchment <- setNames(c("deepskyblue3", "gold2"), nm = stream_group_index)
colorset_sourcetype <- setNames(c("olivedrab", "#8CCFB9", "slateblue4", "#DE9CCB"), nm = sourcetype_index)

# Full-season lentic dataset (all samples, June-August 2018 and July 2019, from
#  the 11 lakes and pools of the lentic end member), used for the local
#  evaporation line, lentic seasonality, and the lentic sensitivity scenarios.
#  Only lakes and pools sampled in both years are included. One reservoir (two
#  samples) is excluded because its outlet is diverted and does not drain to the
#  Pituffik or Sioraq Rivers.
full_lentic <- as_tibble(read.csv("fullseason_lentic.csv", header=TRUE)) %>%
  mutate(date = as.Date(date, format = "%d/%m/%Y"), yr = year(date), doy = yday(date), mo = month(date)) %>%
  filter(qc_flag != 1)

# Aged (remnant) snowpack samples, July-August 2018 and July 2019. These are not
#  part of the main snowpack end member; they are used only in the snow_aged
#  sensitivity scenario.
aged_snow <- as_tibble(read.csv("pituffik_aged_snow_2018_2019.csv", header=TRUE)) %>%
  mutate(date = as.Date(date, format = "%d/%m/%Y")) %>%
  filter(qc_flag != 1)

#==Climate and weather data
# Pituffik weather data from Giovanni Muscari and USAF and water vapor isotopes from Akers et al. (2020)
pfk_isowx_day <- as_tibble(read.csv("pituffik_iso_wx_day.csv", header=TRUE))
pfk_isowx_day$daybreak <- as.Date(pfk_isowx_day$daybreak, format= "%d/%m/%Y")
pfk_isowx_day <- pfk_isowx_day %>% rename(date = daybreak)
pfk_isowx_day$doy <- yday(pfk_isowx_day$date)
pfk_isowx_day$yr <- year(pfk_isowx_day$date)

# PET data extracted for Pituffik from Singer et al. (2021)
#  Data extraction point coordinates (76.5 N 68.5 W), bilinear interpolation
pfk_pet_1981_2023 <- as_tibble(read.csv("pituffik_pet_1981_2023.csv", header=TRUE)) # PET in mm/day
pfk_pet_1981_2023$date <- as.Date(parse_date_time(pfk_pet_1981_2023$date, orders = c("dmy", "ymd")))
pfk_isowx_day <- pfk_isowx_day %>%
  left_join(pfk_pet_1981_2023 %>% select(pet, date), by = "date")

# Snow height and ice surface data from the GEUS THU-L station (How et al., 2022).
#  Daily ice melt (mm w.e.) is the daily lowering of the ice surface multiplied by
#  an ice density of 917 kg m-3, counting lowering only.
ice_density <- 917
thu_L_melt <- as_tibble(read.csv("THU_L_melt_data.csv", header=TRUE)) %>% # Snow height in m
  mutate(date = as.Date(date, format= "%d/%m/%Y")) %>%
  arrange(date) %>%
  mutate(yr = year(date), doy = yday(date),
         ice_melt = pmax(-(z_ice_surf - lag(z_ice_surf)), 0) * ice_density,
         snow_free = snow_height < 0.01)
pfk_isowx_day <- pfk_isowx_day %>%
  left_join(thu_L_melt %>% select(snow_height, z_ice_surf_yr_anom, ice_melt, snow_free, date), by = "date") %>%
  mutate(pdd = pmax(tavg, 0)) # Positive degree days at the base station

# Daily modeled discharge (MAR and RACMO, m3 s-1) for both rivers from Mankoff
#  et al. (2020), extracted from their NetCDF files (see the discharge section)
mankoff_q <- as_tibble(read.csv("pituffik_mankoff_discharge_2018_2019.csv", header=TRUE)) %>%
  mutate(date = as.Date(parse_date_time(date, orders = c("ymd", "dmy"))),
         stream_group = factor(stream_group, levels = stream_group_index))
####========END DATA READ======####


####============================####
####========BASIC STATS=========####
####============================####

# Total stream isotope means and CI
stream_iso %>%
  reframe(across(all_of(iso_clm), Rmisc::CI))

# Total isotope 1*SD
stream_iso %>%
  summarize(across(all_of(iso_clm), sd))

# Total isotope 2*SD
stream_iso %>%
  summarize(across(all_of(iso_clm), sd))*2

# Mean isotopic values by stream group
mean_iso_streams <- stream_iso %>%
  group_by(stream_group) %>%
  summarize(count=n(),mean_d18O=mean(d18O, na.rm=TRUE)*1000, conf_int_d18O=sd(d18O, na.rm=TRUE)/sqrt(sum(!is.na(d18O)))*qnorm(0.975)*1000,
            mean_d2H=mean(d2H, na.rm=TRUE)*1000, conf_int_d2H=sd(d2H, na.rm=TRUE)/sqrt(sum(!is.na(d2H)))*qnorm(0.975)*1000,
            mean_dxs=mean(dxs, na.rm=TRUE)*1000, conf_int_dxs=sd(dxs, na.rm=TRUE)/sqrt(sum(!is.na(dxs)))*qnorm(0.975)*1000)
print(mean_iso_streams)

# Mean isotopic values by site for the frequently sampled sites
mean_freq_iso_streams <- freq_stream_iso %>%
  group_by(minor_stream_group) %>%
  summarize(count=n(),mean_d18O=mean(d18O, na.rm=TRUE)*1000, conf_int_d18O=sd(d18O, na.rm=TRUE)/sqrt(sum(!is.na(d18O)))*qnorm(0.975)*1000,
            mean_d2H=mean(d2H, na.rm=TRUE)*1000, conf_int_d2H=sd(d2H, na.rm=TRUE)/sqrt(sum(!is.na(d2H)))*qnorm(0.975)*1000,
            mean_dxs=mean(dxs, na.rm=TRUE)*1000, conf_int_dxs=sd(dxs, na.rm=TRUE)/sqrt(sum(!is.na(dxs)))*qnorm(0.975)*1000)
print(mean_freq_iso_streams)

####========END BASIC STATS======####


####==============================####
####========WATER LINES===========####
####==============================####

# Function to run a d2H~d18O regression on grouped data and tidy the output.
#  Values are converted to permil first so intercepts are in permil.
water_line_fit <- function(data_in, ...) {
  data_in %>%
    mutate(d18O = d18O*1000, d2H = d2H*1000) %>%
    group_by(...) %>%
    nest() %>%
    mutate(lwl = map(data, ~lm(d2H~d18O, data=.)),
           tidyit = map(lwl, broom::tidy),
           glanceit = map(lwl, broom::glance),
           d18O_range = map_dbl(data, ~diff(range(.$d18O)))) %>%
    unnest(tidyit) %>%
    select(-c(statistic, p.value)) %>%
    pivot_wider(names_from = term, values_from = c(estimate, std.error)) %>%
    rename(slope = estimate_d18O, se_slope = std.error_d18O,
           intercept = `estimate_(Intercept)`, se_intercept = `std.error_(Intercept)`) %>%
    unnest(glanceit) %>%
    mutate(conf_int_slope = se_slope*qnorm(0.975)) %>%
    select(..., slope, se_slope, conf_int_slope, intercept, se_intercept, r.squared, nobs, d18O_range) %>%
    ungroup()
}

# Stream water lines by stream group, and by stream group and year (Table S3)
lwl_stream_bygroup <- water_line_fit(stream_iso, stream_group)
print(lwl_stream_bygroup)
lwl_stream_bygroupyr <- water_line_fit(stream_iso, stream_group, yr)
print(lwl_stream_bygroupyr)

# Water lines for the frequently sampled sites
lwl_freq_stream_bysite <- water_line_fit(freq_stream_iso, minor_stream_group)
print(lwl_freq_stream_bysite)

# Seasonal meteoric water lines from summer rain and November 2018 snowfall.
#  These lie on near-parallel lines offset by ~15 permil in dxs, so pooling them
#  into one local meteoric water line gives a spuriously low slope (Text S3).
pfk_prcp_iso <- sources_iso %>% filter(sourcetype_detailed == "prcp")
meteoric_lines <- water_line_fit(sources_iso %>% filter(sourcetype_detailed %in% c("prcp", "premelt")), sourcetype_detailed)
print(meteoric_lines)
water_line_fit(sources_iso %>% filter(sourcetype_detailed %in% c("prcp", "premelt")) %>% mutate(grp = "pooled"), grp) # Pooled, for comparison

# Local evaporation line (LEL) from the full-season lentic dataset
lel <- water_line_fit(full_lentic %>% mutate(grp = "LEL"), grp)
print(lel)

# Mixing line slopes between the end member means. Stream samples falling along
#  these lines can produce low water line slopes through mixing alone, without
#  in-stream evaporation.
sourcetype_pairs <- combn(sourcetype_index, 2)
mixing_line_slopes <- tibble(source_a = sourcetype_pairs[1,], source_b = sourcetype_pairs[2,]) %>%
  rowwise() %>%
  mutate(slope = (diff(sources_iso_mean$d2H[sources_iso_mean$sourcetype %in% c(source_a, source_b)]) /
                    diff(sources_iso_mean$d18O[sources_iso_mean$sourcetype %in% c(source_a, source_b)]))) %>%
  ungroup()
print(mixing_line_slopes)

# Comparing stream dxs between years over the 2019 sampling window (17 July-1 August)
#  and for the full sampling season
dxs_window <- stream_iso %>%
  filter(doy >= yday(as.Date("2019-07-17")) & doy <= yday(as.Date("2019-08-01")))
dxs_window %>%
  group_by(stream_group, yr) %>%
  summarize(n = n(), mean_dxs = mean(dxs*1000), sd_dxs = sd(dxs*1000), .groups = "drop")
wilcox.test(dxs ~ yr, data = dxs_window) # Window comparison, both streams
wilcox.test(dxs ~ yr, data = stream_iso) # Full season comparison, both streams

# Correlation of d18O and dxs by year (strong negative values indicate samples
#  shifting toward low dxs sources or evaporative enrichment)
stream_iso %>%
  group_by(yr) %>%
  summarize(r_d18O_dxs = cor(d18O, dxs), p_d18O_dxs = cor.test(d18O, dxs)$p.value)

####========END WATER LINES======####


####==========================================####
####=====End Member Characterization (S1)=====####
####==========================================####

# End member summary table (Table S1; values in permil)
endmember_table <- sources_iso %>%
  group_by(sourcetype, sourcetype_detailed) %>%
  summarize(n = n(),
            across(all_of(iso_clm), list(mean = ~mean(.x*1000), sd = ~sd(.x*1000)), .names = "{.col}_{.fn}"),
            .groups = "drop") %>%
  bind_rows(sources_iso %>%
              group_by(sourcetype) %>%
              summarize(n = n(),
                        across(all_of(iso_clm), list(mean = ~mean(.x*1000), sd = ~sd(.x*1000)), .names = "{.col}_{.fn}"),
                        .groups = "drop") %>%
              mutate(sourcetype_detailed = "ALL")) %>%
  arrange(sourcetype, sourcetype_detailed) %>%
  mutate(across(where(is.numeric) & !n, ~round(.x, 1)))
print(endmember_table, n = Inf)

# NOTE: dxs is a linear combination of d18O and d2H (dxs = d2H - 8*d18O), so the
#  multivariate tests below use only d18O and d2H. The same redundancy applies
#  in simmr, which treats the three tracers as independent, so a two-tracer
#  model run is included in the sensitivity tests.

# Multivariate test of whether end members differ overall (MANOVA, Pillai)
summary(manova(cbind(d18O, d2H) ~ sourcetype, data = sources_iso))

# Pairwise MANOVA between end members with Holm correction
endmember_pairwise <- tibble(source_a = sourcetype_pairs[1,], source_b = sourcetype_pairs[2,]) %>%
  rowwise() %>%
  mutate(p.value = summary(manova(cbind(d18O, d2H) ~ sourcetype,
                                  data = sources_iso %>% filter(sourcetype %in% c(source_a, source_b))))$stats[1, "Pr(>F)"]) %>%
  ungroup() %>%
  mutate(p.adj = p.adjust(p.value, method = "holm"))
print(endmember_pairwise)

# Pairwise univariate tests per tracer (Wilcoxon, Holm corrected), showing which
#  tracer separates which end members
map(iso_clm, function(iso_name) {
  pairwise.wilcox.test(sources_iso[[iso_name]], sources_iso$sourcetype, p.adjust.method = "holm", exact = FALSE)
}) %>% setNames(iso_clm)

# Subgroup comparisons within lumped end members. Each test compares the
#  detailed subtypes within one end member.
endmember_subgroup_tests <- sources_iso %>%
  group_by(sourcetype) %>%
  filter(n_distinct(sourcetype_detailed) > 1) %>%
  summarize(subtypes = paste(unique(sourcetype_detailed), collapse = " vs "),
            p_manova = summary(manova(cbind(d18O, d2H) ~ sourcetype_detailed))$stats[1, "Pr(>F)"],
            p_d18O = kruskal.test(d18O ~ sourcetype_detailed)$p.value,
            p_d2H = kruskal.test(d2H ~ sourcetype_detailed)$p.value,
            p_dxs = kruskal.test(dxs ~ sourcetype_detailed)$p.value,
            .groups = "drop")
print(endmember_subgroup_tests)

#==Precipitation seasonality
# Linear trends of 2018 precipitation isotopes over the summer
prcp_trend_2018 <- pfk_prcp_iso %>%
  filter(yr == 2018) %>%
  pivot_longer(cols = all_of(iso_clm), names_to = "iso", values_to = "value") %>%
  group_by(iso) %>%
  nest() %>%
  mutate(fit = map(data, ~lm(value*1000 ~ doy, data = .)),
         tidyit = map(fit, broom::tidy)) %>%
  unnest(tidyit) %>%
  filter(term == "doy") %>%
  select(iso, slope_per_day = estimate, std.error, p.value)
print(prcp_trend_2018)

# Where the 2019 precipitation samples fall within the 2018 distribution (percentile)
pfk_prcp_iso %>%
  filter(yr == 2019) %>%
  select(sample_id, all_of(iso_clm)) %>%
  mutate(across(all_of(iso_clm), ~ecdf(pfk_prcp_iso[[cur_column()]][pfk_prcp_iso$yr == 2018])(.x),
                .names = "{.col}_pctl_2018"))

#==Lentic seasonality
# Monthly and yearly lentic isotopic means from the full-season lentic dataset
lentic_monthly <- full_lentic %>%
  group_by(yr, mo) %>%
  summarize(n = n(), n_sites = n_distinct(site_name_original),
            across(all_of(iso_clm), list(mean = ~mean(.x*1000), sd = ~sd(.x*1000)), .names = "{.col}_{.fn}"),
            .groups = "drop")
print(lentic_monthly)

# Within-season trend of the weekly sampled Power Lake in 2018
power_lake_trend <- full_lentic %>%
  filter(site_name_original == "Power Lake", yr == 2018) %>%
  pivot_longer(cols = all_of(iso_clm), names_to = "iso", values_to = "value") %>%
  group_by(iso) %>%
  nest() %>%
  mutate(fit = map(data, ~lm(value*1000 ~ doy, data = .)),
         tidyit = map(fit, broom::tidy)) %>%
  unnest(tidyit) %>%
  filter(term == "doy") %>%
  select(iso, slope_per_day = estimate, std.error, p.value)
print(power_lake_trend)

# Paired comparison of lakes sampled in both years (2019 minus 2018 site means)
lentic_paired <- full_lentic %>%
  group_by(site_name_original, yr) %>%
  summarize(across(all_of(iso_clm), ~mean(.x*1000)), .groups = "drop") %>%
  pivot_wider(names_from = yr, values_from = all_of(iso_clm)) %>%
  filter(!is.na(d18O_2018) & !is.na(d18O_2019))
map_dfr(iso_clm, function(iso_name) {
  tt <- t.test(lentic_paired[[paste0(iso_name, "_2019")]], lentic_paired[[paste0(iso_name, "_2018")]], paired = TRUE)
  tibble(iso = iso_name, n_lakes = nrow(lentic_paired), mean_diff_2019_minus_2018 = tt$estimate, p.value = tt$p.value)
})

#==Alternative end members for the mixing model sensitivity tests
# "period" assigns each lentic sample (and later each stream sample) to a
#  matching time window: early 2018 (June-July), late 2018 (August), and 2019.
assign_period <- function(date_in) {
  case_when(year(date_in) == 2019 ~ "2019",
            month(date_in) <= 7 ~ "2018_early",
            TRUE ~ "2018_late")
}
lentic_endmember_byperiod <- full_lentic %>%
  mutate(period = assign_period(date)) %>%
  group_by(period) %>%
  summarize(n = n(), across(all_of(iso_clm), list(mean = mean, sd = sd), .names = "{.col}_{.fn}"), .groups = "drop")
lentic_endmember_full <- full_lentic %>%
  summarize(n = n(), across(all_of(iso_clm), list(mean = mean, sd = sd), .names = "{.col}_{.fn}"))
print(lentic_endmember_byperiod)
print(lentic_endmember_full)

# Aged snow end member by year: 2018 samples serve July-August 2018 stream
#  samples, and 2019 samples serve 2019 stream samples
snow_endmember_aged <- aged_snow %>%
  mutate(period = as.character(year(date))) %>%
  group_by(period) %>%
  summarize(n = n(), across(all_of(iso_clm), list(mean = mean, sd = sd), .names = "{.col}_{.fn}"), .groups = "drop")
print(snow_endmember_aged)

####========END END MEMBERS======####


####=============================####
####=====Source Mixing Model=====####
####=============================####

#### NOTE: The mixing model (simmr) gives slightly different output each run
####  because the MCMC is not seeded. The main model ("base") and 14 alternative
####  prior, end member, tracer, and late-snowmelt choices were each run many
####  times (100 iterations for the main model and 10 for each alternative), and
####  each iteration was saved to its own csv in a Sensitivity folder. The runs
####  take many hours, so the loop, rebuild, and combining steps below are
####  commented out, and the combined output files are read in afterwards.
####  Uncomment them (from dir.create onward) and run them in order to
####  regenerate all files. A rerun reproduces these results to within
####  run-to-run variation, not exactly. Iterations whose file already exists
####  are skipped, so the loop can simply be rerun after a crash.
#### The main model uses flat priors (0.25 for each source, sd 0.33) and models
####  each stream sample individually. Scenarios with informed priors
####  ("prior_catchment" and its variants) first run simmr on each catchment's
####  samples to set the priors. The "prior_catchment" catchment runs also give
####  the catchment-level fractions.

# dir.create("Sensitivity", showWarnings = FALSE)

# Scenario definitions
#  prior_type: "flat" = 0.25 means for all sources (main model), "informed" =
#   catchment-derived means, "none" = simmr default priors with no prior_control
#  prior_sd: sd given to simmr_elicit for informed and flat priors
#  prior_group: "stream" = catchment priors from each stream's full sample set,
#   "cross_year" = priors for each year from the other year's samples only
#  lentic_set: "base" = main lentic end member, "full" = all full-season lentic
#   samples pooled, "period" = lentic end member matched to sample period (June-July
#   2018, August 2018, and 2019)
#  tracers: isotopic tracers given to simmr, comma separated
#  snow_shift: enrichment (permil d18O) of the snowpack end member for samples
#   from 1 July in both years, representing isotopically evolved late-season
#   snowmelt. d2H shifts by snow_slope times as much, so dxs falls by
#   (8 - snow_slope) permil per permil. 0 = no shift.
#  snow_set: "base" = main snowpack end member, "aged" = observed aged snow
#   (2018 or 2019 mean and sd) replaces it for samples from 1 July in both years
#  reference: the scenario each test is compared with (all are compared with
#   the main model, "base")
snow_slope <- 6.5 # d2H vs d18O slope of snowmelt evolution for the idealized snow_evolved
                  #  scenarios (illustrative; measured aged snow vs fresh snow gives about 6)
sens_scenarios <- tribble(
  ~scenario,         ~prior_type, ~prior_sd, ~prior_group,  ~lentic_set, ~tracers,        ~snow_shift, ~n_iter, ~reference,
  "base",            "flat",      0.33,      "stream",     "base",      "d18O,d2H,dxs",  0,           100,     "base",
  "prior_none",      "none",      NA,        "stream",     "base",      "d18O,d2H,dxs",  0,           10,      "base",
  "prior_flat_sd020","flat",      0.20,      "stream",     "base",      "d18O,d2H,dxs",  0,           10,      "base",
  "prior_flat_sd010","flat",      0.10,      "stream",     "base",      "d18O,d2H,dxs",  0,           10,      "base",
  "prior_catchment", "informed",  0.33,      "stream",     "base",      "d18O,d2H,dxs",  0,           10,      "base",
  "prior_sd020",     "informed",  0.20,      "stream",     "base",      "d18O,d2H,dxs",  0,           10,      "base",
  "prior_sd010",     "informed",  0.10,      "stream",     "base",      "d18O,d2H,dxs",  0,           10,      "base",
  "prior_crossyr",   "informed",  0.33,      "cross_year", "base",      "d18O,d2H,dxs",  0,           10,      "base",
  "tracers_2",       "flat",      0.33,      "stream",     "base",      "d18O,d2H",      0,           10,      "base",
  "snow_evolved_1",  "flat",      0.33,      "stream",     "base",      "d18O,d2H,dxs",  1,           10,      "base",
  "snow_evolved_2",  "flat",      0.33,      "stream",     "base",      "d18O,d2H,dxs",  2,           10,      "base",
  "snow_evolved_3",  "flat",      0.33,      "stream",     "base",      "d18O,d2H,dxs",  3,           10,      "base",
  "snow_aged",       "flat",      0.33,      "stream",     "base",      "d18O,d2H,dxs",  0,           10,      "base",
  "lentic_full",     "flat",      0.33,      "stream",     "full",      "d18O,d2H,dxs",  0,           10,      "base",
  "lentic_period",   "flat",      0.33,      "stream",     "period",    "d18O,d2H,dxs",  0,           10,      "base"
) %>%
  mutate(snow_set = ifelse(scenario == "snow_aged", "aged", "base"))

# Stream samples with period and prior grouping labels
stream_iso_sens <- stream_iso %>%
  mutate(period = assign_period(date),
         prior_key_stream = as.character(stream_group),
         prior_key_cross_year = paste(stream_group, ifelse(yr == 2018, 2019, 2018), sep = "_"), # Key to the OTHER year
         group_yr = paste(stream_group, yr, sep = "_"),
         snow_late = month(date) >= 7) # Snow scenarios: from 1 July in both years (aged snow sampled from July)

# Function making source mean and sd tables (rows in sourcetype_index order),
#  with the lentic row optionally replaced by an alternative lentic end member,
#  the snowpack row optionally replaced by aged snow, and the snowpack row
#  optionally shifted (permil d18O) for evolved late snowmelt
make_source_tbls <- function(tracers, lentic_stats = NULL, snow_shift = 0, snow_stats = NULL) {
  src_mean <- sources_iso_mean %>% mutate(sourcetype = factor(sourcetype, levels = sourcetype_index)) %>% arrange(sourcetype)
  src_sd <- sources_iso_sd %>% mutate(sourcetype = factor(sourcetype, levels = sourcetype_index)) %>% arrange(sourcetype)
  if (!is.null(lentic_stats)) {
    for (iso_name in iso_clm) {
      src_mean[[iso_name]][src_mean$sourcetype == "lentic"] <- lentic_stats[[paste0(iso_name, "_mean")]]
      src_sd[[iso_name]][src_sd$sourcetype == "lentic"] <- lentic_stats[[paste0(iso_name, "_sd")]]
    }
  }
  if (!is.null(snow_stats)) { # Observed aged snow replaces the snowpack end member
    for (iso_name in iso_clm) {
      src_mean[[iso_name]][src_mean$sourcetype == "snowpack"] <- snow_stats[[paste0(iso_name, "_mean")]]
      src_sd[[iso_name]][src_sd$sourcetype == "snowpack"] <- snow_stats[[paste0(iso_name, "_sd")]]
    }
  }
  if (snow_shift != 0) { # Values are in fraction units, as read in (permil/1000)
    snow_row <- src_mean$sourcetype == "snowpack"
    src_mean$d18O[snow_row] <- src_mean$d18O[snow_row] + snow_shift/1000
    src_mean$d2H[snow_row] <- src_mean$d2H[snow_row] + snow_slope*snow_shift/1000
    src_mean$dxs[snow_row] <- src_mean$dxs[snow_row] + (snow_slope - 8)*snow_shift/1000
  }
  list(means = src_mean %>% select(all_of(tracers)), sds = src_sd %>% select(all_of(tracers)))
}

# Function pulling mean and sd source fractions from a simmr output object
extract_simmr_fracs <- function(simmr_out) {
  map_dfr(names(simmr_out$output), function(grp) {
    smry <- simmr_out$output[[grp]]$BUGSoutput$summary
    out_row <- tibble(group = grp)
    for (j in seq_along(sourcetype_index)) {
      # Summary rows are named by source in some simmr versions and p[j] in
      #  others; otherwise fall back to row position
      smry_row <- case_when(sourcetype_index[j] %in% rownames(smry) ~ sourcetype_index[j],
                            paste0("p[", j, "]") %in% rownames(smry) ~ paste0("p[", j, "]"),
                            TRUE ~ NA_character_)
      if (is.na(smry_row)) smry_row <- j + 1
      out_row[[paste0(sourcetype_index[j], "_frac")]] <- smry[smry_row, 1] # Mean
      out_row[[paste0(sourcetype_index[j], "_frac_sd")]] <- smry[smry_row, 2] # SD
    }
    out_row
  })
}

# Function running simmr for one set of samples, one source table, and one prior
run_simmr_set <- function(mix_data, group_col, src_tbls, tracers, prior_means = NULL, prior_sd = NULL) {
  simmr_in <- simmr_load(
    mixtures = mix_data %>% select(all_of(tracers)) %>% as.matrix(),
    source_names = sourcetype_index,
    source_means = as.matrix(src_tbls$means),
    source_sds = as.matrix(src_tbls$sds),
    group = mix_data[[group_col]]
  )
  if (is.null(prior_means)) {
    simmr_out <- simmr_mcmc(simmr_in)
  } else {
    prior_iter <- simmr_elicit(n_sources = length(sourcetype_index), proportion_means = prior_means, proportion_sd = prior_sd)
    simmr_out <- simmr_mcmc(simmr_in, prior_control = list(means = prior_iter$mean, sd = prior_iter$sd,
                                                           sigma_shape = rep(3, simmr_in$n_tracers),
                                                           sigma_rate = rep(3/50, simmr_in$n_tracers)))
  }
  extract_simmr_fracs(simmr_out)
}

# Function running one iteration of one scenario (catchment priors step, then
#  individual sample step)
run_sens_iteration <- function(scen) {
  tracers <- str_split_1(scen$tracers, ",")
  lentic_catchment <- if (scen$lentic_set == "base") NULL else lentic_endmember_full

  # Step 1: catchment-level run to set priors (informed priors only)
  catchment_out <- NULL
  if (scen$prior_type == "informed") {
    catchment_group_col <- ifelse(scen$prior_group == "cross_year", "group_yr", "prior_key_stream")
    catchment_out <- run_simmr_set(stream_iso_sens, catchment_group_col,
                                   make_source_tbls(tracers, lentic_catchment), tracers)
  }
  prior_key_col <- ifelse(scen$prior_group == "cross_year", "prior_key_cross_year", "prior_key_stream")

  # Step 2: individual sample runs, looped over prior key, period, and snow window
  #  so each set has one prior and one source table
  run_units <- stream_iso_sens %>% distinct(.data[[prior_key_col]], period, yr, snow_late)
  sample_out <- map_dfr(seq_len(nrow(run_units)), function(u) {
    unit_data <- stream_iso_sens %>%
      filter(.data[[prior_key_col]] == run_units[[prior_key_col]][u], period == run_units$period[u],
             snow_late == run_units$snow_late[u])
    lentic_unit <- switch(scen$lentic_set,
                          base = NULL,
                          full = lentic_endmember_full,
                          period = lentic_endmember_byperiod %>% filter(period == run_units$period[u]))
    if (scen$prior_type == "none") {
      prior_means <- NULL
    } else if (scen$prior_type == "flat") {
      prior_means <- rep(1/length(sourcetype_index), length(sourcetype_index))
    } else {
      prior_means <- catchment_out %>%
        filter(group == run_units[[prior_key_col]][u]) %>%
        select(all_of(paste0(sourcetype_index, "_frac"))) %>% unlist() %>% as.vector()
    }
    snow_shift_unit <- ifelse(run_units$snow_late[u], scen$snow_shift, 0) # Samples from 1 July only
    snow_unit <- if (scen$snow_set == "aged" && run_units$snow_late[u]) {
      snow_endmember_aged %>% filter(period == as.character(run_units$yr[u]))
    } else NULL # Samples from 1 July only
    run_simmr_set(unit_data, "sample_id", make_source_tbls(tracers, lentic_unit, snow_shift_unit, snow_unit), tracers,
                  prior_means = prior_means, prior_sd = rep(scen$prior_sd, length(sourcetype_index)))
  })

  list(catchment = catchment_out,
       sample = sample_out %>%
         rename(sample_id = group) %>%
         left_join(stream_iso %>% select(sample_id, stream_group, minor_stream_group, date), by = "sample_id") %>%
         relocate(sample_id, stream_group, minor_stream_group, date) %>%
         mutate(across(ends_with("_frac") | ends_with("_frac_sd"), ~round(.x, 3))))
}

# Iterations finished per scenario (from the sample files in the Sensitivity folder)
# count_done <- function() {
#   files <- list.files("Sensitivity", pattern = "_sample_iter\\d+\\.csv$")
#   sens_scenarios %>%
#     select(scenario, n_iter) %>%
#     mutate(n_done = map_int(scenario, ~sum(str_remove(files, "_sample_iter\\d+\\.csv$") == .x)))
# }

# Main mixing model loop (resumable; existing iteration files are skipped). A
#  failed iteration is reported and left for the next run of the loop. The
#  catchment file is written before the sample file, so a sample file only ever
#  exists with its catchment file.
# for (s in seq_len(nrow(sens_scenarios))) {
#   scen <- sens_scenarios[s, ]
#   for (i in seq_len(scen$n_iter)) {
#     sample_file <- sprintf("Sensitivity/%s_sample_iter%03d.csv", scen$scenario, i)
#     if (file.exists(sample_file)) next
#     iter_out <- tryCatch(run_sens_iteration(scen), error = function(e) {
#       message("  ", scen$scenario, " ", i, " failed: ", conditionMessage(e), " (left for the next run)")
#       NULL
#     })
#     if (is.null(iter_out)) next
#     if (!is.null(iter_out$catchment)) {
#       write.csv(iter_out$catchment, sprintf("Sensitivity/%s_catchment_iter%03d.csv", scen$scenario, i), row.names = FALSE)
#     }
#     write.csv(iter_out$sample, sample_file, row.names = FALSE)
#     message(scen$scenario, " ", i, "/", scen$n_iter)
#   }
# }
# print(count_done(), n = Inf) # Rerun the loop until n_done equals n_iter for every scenario

# Building the main iteration files read in below: per-sample fractions from the
#  100 "base" iterations, and catchment-level fractions from the 10
#  "prior_catchment" iterations
# stopifnot(all(count_done()$n_done >= count_done()$n_iter))
# write.csv(list.files("Sensitivity", pattern = "^base_sample_iter", full.names = TRUE) %>% map_dfr(read.csv),
#           "pituffik_sample_sources_iterations.csv", row.names = FALSE)
# write.csv(list.files("Sensitivity", pattern = "^prior_catchment_catchment_iter", full.names = TRUE) %>% map_dfr(read.csv) %>%
#             rename(stream_group = group),
#           "pituffik_catchment_sources_iterations.csv", row.names = FALSE)

# Combining the iteration files of all scenarios into the two csv files read in
#  below (scenario and iteration number added as columns). Only scenarios in the
#  table, and iterations up to each scenario's n_iter, are included.
# combine_sens_files <- function(file_type) {
#   tibble(file = list.files("Sensitivity", pattern = paste0("_", file_type, "_iter\\d+\\.csv$"), full.names = TRUE)) %>%
#     mutate(scenario = str_remove(basename(file), paste0("_", file_type, "_iter.*$")),
#            iteration = as.integer(str_extract(basename(file), "(?<=_iter)\\d+"))) %>%
#     inner_join(sens_scenarios %>% select(scenario, n_iter), by = "scenario") %>%
#     filter(iteration <= n_iter) %>%
#     select(-n_iter) %>%
#     mutate(data = map(file, read.csv)) %>%
#     unnest(data) %>%
#     select(-file)
# }
# write.csv(combine_sens_files("sample"), "pituffik_sensitivity_sample_iterations.csv", row.names = FALSE)
# write.csv(combine_sens_files("catchment"), "pituffik_sensitivity_catchment_iterations.csv", row.names = FALSE)

#==Main model results
# Reading in the main model (100 iterations) and catchment-level (10 iterations) output
catchment_iterations <- as_tibble(read.csv("pituffik_catchment_sources_iterations.csv", header=TRUE))
sample_iterations <- as_tibble(read.csv("pituffik_sample_sources_iterations.csv", header=TRUE))

# Calculating source fraction means and sds across the iterations. Each
#  iteration gives a source fraction mean and the sd of its posterior
#  distribution, so summarizing gives four columns per source: mean (the mean of
#  the iteration means), sd (the sd of the iteration means), sd_mean (the mean of
#  the posterior sds), and sd_sd (the sd of the posterior sds).
catchment_iterations_summary <- catchment_iterations %>%
  group_by(stream_group) %>%
  summarize(across(where(is.numeric), list(
    mean = ~mean(.x, na.rm = TRUE),
    sd = ~sd(.x, na.rm = TRUE)),
    .names = "{.col}_{.fn}"), .groups = "drop")
print(catchment_iterations_summary)

sample_iterations_summary <- sample_iterations %>%
  group_by(sample_id) %>%
  summarize(across(where(is.numeric), list(
    mean = ~mean(.x, na.rm = TRUE),
    sd = ~sd(.x, na.rm = TRUE)),
    .names = "{.col}_{.fn}"), .groups = "drop") %>%
  left_join(stream_iso %>% select(sample_id, stream_group, minor_stream_group, date), by = "sample_id")

# Spread between iterations: mean (over samples) of the sd of the iteration means
sample_iterations %>%
  group_by(sample_id) %>%
  summarize(across(ends_with("_frac"), sd)) %>%
  summarize(across(-sample_id, mean))

# Keeping only the mean columns, renamed for later analyses
pfk_sample_sources_mixmodel <- sample_iterations_summary %>%
  select(-ends_with("_sd")) %>%
  rename_with(~ sub("_mean$", "", .x), ends_with("_mean"))
pfk_sample_sources_mixmodel$date <- as.Date(pfk_sample_sources_mixmodel$date, format="%d/%m/%Y")

mixmodel_clm <- c("glacial_frac", "snowpack_frac", "prcp_act_frac", "lentic_frac")
mixmodel_color_index <- tibble(source_frac = mixmodel_clm, color = colorset_sourcetype[seq_along(mixmodel_clm)])

# Mean source fractions and posterior sds by stream group
pfk_sample_sources_mixmodel %>%
  group_by(stream_group) %>%
  summarize(n = n(), across(where(is.numeric), \(x) mean(x, na.rm = TRUE))) %>%
  select(stream_group, n, all_of(mixmodel_clm), all_of(paste0(mixmodel_clm, "_sd")))

# Correlations between the source fractions across all samples
cor(pfk_sample_sources_mixmodel %>% select(all_of(mixmodel_clm)))

#==Sensitivity comparisons
# Reading in all scenario iterations and checking iteration counts
sens_sample_iter <- as_tibble(read.csv("pituffik_sensitivity_sample_iterations.csv", header=TRUE)) %>%
  mutate(date = as.Date(parse_date_time(date, orders = c("ymd", "dmy"))))

sens_sample_iter %>%
  group_by(scenario) %>%
  summarize(n_iter_done = n() / n_distinct(sample_id)) %>%
  left_join(sens_scenarios %>% select(scenario, n_iter), by = "scenario")

# Mean fractions per sample per scenario across iterations
sens_sample_mean <- sens_sample_iter %>%
  group_by(scenario, sample_id, stream_group, minor_stream_group, date) %>%
  summarize(across(all_of(mixmodel_clm), mean), .groups = "drop") %>%
  mutate(yr = year(date), doy = yday(date),
         scenario = factor(scenario, levels = sens_scenarios$scenario))

# Per-sample differences from each scenario's reference scenario (fraction_base
#  is the reference's value), summarized by scenario
sens_vs_base <- sens_sample_mean %>%
  pivot_longer(cols = all_of(mixmodel_clm), names_to = "source", values_to = "fraction") %>%
  left_join(sens_scenarios %>% select(scenario, reference), by = "scenario") %>%
  left_join(sens_sample_mean %>%
              pivot_longer(cols = all_of(mixmodel_clm), names_to = "source", values_to = "fraction_base") %>%
              select(reference = scenario, sample_id, source, fraction_base) %>%
              mutate(reference = as.character(reference)),
            by = c("reference", "sample_id", "source")) %>%
  filter(scenario != "base", minor_stream_group %in% freq_stream_group_index) %>%
  group_by(scenario, reference, source) %>%
  summarize(mean_diff = mean(fraction - fraction_base), mean_abs_diff = mean(abs(fraction - fraction_base)),
            max_abs_diff = max(abs(fraction - fraction_base)), r = cor(fraction, fraction_base), .groups = "drop")
print(sens_vs_base, n = Inf)

# Seasonal trends: 2018 linear change in glacial and snowpack fractions per day
#  at each frequently sampled site, per scenario
sens_trend_2018 <- sens_sample_mean %>%
  filter(yr == 2018, minor_stream_group %in% freq_stream_group_index) %>%
  pivot_longer(cols = c(glacial_frac, snowpack_frac), names_to = "source", values_to = "fraction") %>%
  group_by(scenario, minor_stream_group, source) %>%
  nest() %>%
  mutate(fit = map(data, ~lm(fraction ~ doy, data = .)),
         tidyit = map(fit, broom::tidy)) %>%
  unnest(tidyit) %>%
  filter(term == "doy") %>%
  mutate(change_per_30d = estimate*30) %>%
  select(scenario, minor_stream_group, source, change_per_30d, p.value) %>%
  ungroup()
sens_trend_2018 %>% # Compact table of 30-day changes
  select(-p.value) %>%
  pivot_wider(names_from = scenario, values_from = change_per_30d) %>%
  print(n = Inf)

# Key result per scenario (Table S2): glacial fraction in 2019 vs the same
#  calendar window in 2018 (17 July-1 August) and vs late August 2018 (after 10 August)
sens_key_result <- sens_sample_mean %>%
  filter(minor_stream_group %in% freq_stream_group_index) %>%
  mutate(window = case_when(yr == 2019 ~ "2019",
                            yr == 2018 & doy >= yday(as.Date("2018-07-17")) & doy <= yday(as.Date("2018-08-01")) ~ "2018_same_window",
                            yr == 2018 & doy >= yday(as.Date("2018-08-10")) ~ "2018_late_aug",
                            TRUE ~ NA_character_)) %>%
  filter(!is.na(window)) %>%
  group_by(scenario, stream_group, window) %>%
  summarize(n = n(), glacial_frac = mean(glacial_frac), snowpack_frac = mean(snowpack_frac), .groups = "drop") %>%
  pivot_wider(names_from = window, values_from = c(n, glacial_frac, snowpack_frac))
print(sens_key_result, n = Inf)

####========END MIXING MODEL======####


####===================================================####
####=====Melt, Weather, and Climate Context (S4, S5)====####
####===================================================####

# Snow-free onset at THU-L (first day of 5 consecutive snow-free days from May
#  on) and total ice melt by year
thu_L_summary <- thu_L_melt %>%
  filter(yr %in% c(2018, 2019), month(date) >= 5) %>%
  group_by(yr) %>%
  summarize(snow_free_onset = date[which(sapply(seq_len(n() - 4), function(i) all(snow_free[i:(i + 4)])))[1]],
            peak_spring_snow_height = max(snow_height[month(date) <= 6], na.rm = TRUE),
            ice_melt_total_mmwe = sum(ice_melt, na.rm = TRUE),
            ice_surface_change_m = min(z_ice_surf_yr_anom, na.rm = TRUE),
            .groups = "drop")
print(thu_L_summary)

#==Weather comparison between years (sampling window and full summer)
wx_compare <- pfk_isowx_day %>%
  filter(yr %in% c(2018, 2019)) %>%
  mutate(window = case_when(doy >= yday(as.Date("2019-07-17")) & doy <= yday(as.Date("2019-08-01")) ~ "sampling_window_17Jul_01Aug",
                            TRUE ~ NA_character_)) %>%
  { bind_rows(filter(., !is.na(window)), filter(., month(date) %in% 6:8) %>% mutate(window = "JJA")) } %>%
  group_by(window, yr) %>%
  summarize(tavg = mean(tavg, na.rm = TRUE), pdd = sum(pdd, na.rm = TRUE), prcp = sum(prcp_H2O, na.rm = TRUE),
            prcp_days = sum(prcp_H2O > 0, na.rm = TRUE), rh_ice = mean(rh_ice, na.rm = TRUE),
            pet = mean(pet, na.rm = TRUE), ice_melt = sum(ice_melt, na.rm = TRUE), .groups = "drop")
print(wx_compare)

#==Long-term climate context
# GHCN-Daily data from Pituffik (station GLW00017605, 1951-2023) for summer temperature
pfk_wmo_day <- as_tibble(read.csv("pituffik_wmo_daywx_1951-2023_QC.csv", header=TRUE)) %>%
  mutate(date = as.Date(date, format= "%d/%m/%Y"), yr = year(date), mo = month(date))
# USAF daily data (2000-2021) for annual and winter precipitation. prcp.H2O holds
#  quality-controlled values in mm; prcp.H2O.qc marks the corrected days (see the README).
pfk_usaf_day <- as_tibble(read.csv("thule_climo_USAF_day_QC.csv", header=TRUE)) %>%
  mutate(date = as.Date(date, format= "%d/%m/%Y"),
         hydro_yr = ifelse(mo >= 9, yr + 1, yr)) # September-May winter labeled by the following melt season

# Summer (June-August) temperature and PDD by year, keeping years with >= 85 days of data
pfk_jja_climo <- pfk_wmo_day %>%
  filter(mo %in% 6:8) %>%
  group_by(yr) %>%
  summarize(n_days = sum(!is.na(tavg)), pdd = sum(pmax(tavg, 0), na.rm = TRUE), tavg = mean(tavg, na.rm = TRUE), .groups = "drop") %>%
  filter(n_days >= 85) %>%
  mutate(rank_tavg = rank(-tavg), pctl_tavg = percent_rank(tavg))
pfk_jja_climo %>% filter(yr %in% c(2018, 2019))
summary(lm(tavg ~ yr, data = pfk_jja_climo)) # Long-term summer warming trend

# Mean annual precipitation (mm) with 95% CI, and the June-August share
pfk_annual_prcp <- pfk_usaf_day %>%
  group_by(yr) %>%
  summarize(prcp = sum(prcp.H2O, na.rm = TRUE), .groups = "drop")
Rmisc::CI(pfk_annual_prcp$prcp)
sum(pfk_usaf_day$prcp.H2O[pfk_usaf_day$mo %in% 6:8], na.rm = TRUE)/sum(pfk_usaf_day$prcp.H2O, na.rm = TRUE)

# Winter (September-May) precipitation by melt season year, keeping complete winters
pfk_winter_climo <- pfk_usaf_day %>%
  filter(mo %in% c(9:12, 1:5)) %>%
  group_by(hydro_yr) %>%
  summarize(n_days = sum(!is.na(prcp.H2O)), prcp_winter = sum(prcp.H2O, na.rm = TRUE), .groups = "drop") %>%
  filter(n_days >= 265) %>%
  mutate(rank_prcp = rank(prcp_winter), pctl_prcp = percent_rank(prcp_winter))
pfk_winter_climo %>% filter(hydro_yr %in% c(2018, 2019))

# Summer PET by year (1981-2023)
pfk_jja_pet <- pfk_pet_1981_2023 %>%
  filter(month(date) %in% 6:8) %>%
  group_by(yr) %>%
  summarize(pet = mean(pet, na.rm = TRUE), .groups = "drop") %>%
  mutate(rank_pet = rank(-pet), pctl_pet = percent_rank(pet))
pfk_jja_pet %>% filter(yr %in% c(2018, 2019))

####========END MELT AND CLIMATE======####


####==========================================================####
####=====Modeled Discharge from Mankoff et al. 2020 (S5)========####
####==========================================================####
# Daily modeled discharge (MAR and RACMO) for the Pituffik and Sioraq Rivers.
#  Land coast outlets give runoff from the ice-free land basin. Ice margin
#  outlets give GrIS runoff, which is routed to a downstream land outlet. Total
#  river discharge = land outlet + all ice outlets draining to it.

#### NOTE: The extraction below needs the Mankoff et al. (2020) NetCDF and
####  GeoPackage files, so it is commented out. Its result (mankoff_q) is saved
####  as pituffik_mankoff_discharge_2018_2019.csv, which the data read section
####  loads. Uncomment it only to re-extract the discharge.

# library(ncdf4) # Reading the NetCDF discharge files
# library(sf) # Reading the outlet GeoPackage
# mankoff_dir <- "Mankoff" # Folder holding the Mankoff NetCDF and GeoPackage files
# outlet_cat <- c("Pituffik" = 40648, "Sioraq" = 40825) # Land coast outlet IDs at the river mouths
# nc_station_var <- "station" # Name of the station ID variable in the NetCDF files
# nc_runoff_var <- "discharge" # Name of the runoff variable (m3 s-1)
# ice_outlet_file <- file.path(mankoff_dir, "outlets_ice.gpkg") # File with the ice outlet attributes
# ice_outlet_layer <- "outlets" # Layer holding the ice outlets
# ice_coast_id_col <- "coast_id" # Ice outlet column giving the downstream land outlet ID
#
# mankoff_files <- tibble(file = list.files(mankoff_dir, pattern = "\\.nc$", full.names = TRUE)) %>%
#   mutate(rcm = case_when(grepl("MAR", basename(file), ignore.case = TRUE) ~ "MAR",
#                          grepl("RACMO", basename(file), ignore.case = TRUE) ~ "RACMO"),
#          domain = case_when(grepl("ice", basename(file), ignore.case = TRUE) ~ "ice",
#                             grepl("land", basename(file), ignore.case = TRUE) ~ "land"))
#
# # Ice outlets that drain to each river mouth
# ice_outlets <- st_read(ice_outlet_file, layer = ice_outlet_layer, quiet = TRUE) %>% st_drop_geometry()
# ice_outlet_cat <- map(outlet_cat, ~ice_outlets$cat[ice_outlets[[ice_coast_id_col]] %in% .x])
#
# # Function reading daily runoff for selected stations from one NetCDF file
# read_mankoff_nc <- function(file_in, station_ids) {
#   nc <- nc_open(file_in)
#   stations <- ncvar_get(nc, nc_station_var)
#   time_units <- ncatt_get(nc, "time", "units")$value # e.g. "days since 1900-01-01"
#   time_origin <- as.Date(str_extract(time_units, "\\d{4}-\\d{2}-\\d{2}"))
#   dates <- time_origin + as.vector(ncvar_get(nc, "time")) # as.vector drops the 1D array attribute
#   dim_names <- map_chr(nc$var[[nc_runoff_var]]$dim, "name")
#   station_dim <- which(grepl("station", dim_names)) # Position of the station dimension in the runoff variable
#   out <- map_dfr(station_ids[station_ids %in% stations], function(id) {
#     start_in <- rep(1, length(dim_names)); count_in <- rep(-1, length(dim_names))
#     start_in[station_dim] <- which(stations == id); count_in[station_dim] <- 1
#     tibble(station = id, date = dates,
#            discharge = as.vector(ncvar_get(nc, nc_runoff_var, start = start_in, count = count_in)))
#   })
#   nc_close(nc)
#   out
# }
#
# # Reading all files and summing ice and land discharge per river per day
# mankoff_q <- pmap_dfr(mankoff_files, function(file, rcm, domain) {
#   map_dfr(names(outlet_cat), function(stream_name) {
#     ids <- if (domain == "land") outlet_cat[[stream_name]] else ice_outlet_cat[[stream_name]]
#     if (length(ids) == 0) return(NULL)
#     read_mankoff_nc(file, ids) %>%
#       group_by(date) %>%
#       summarize(discharge = sum(discharge, na.rm = TRUE), .groups = "drop") %>%
#       mutate(stream_group = stream_name, rcm = rcm, domain = domain)
#   })
# }) %>%
#   pivot_wider(names_from = domain, values_from = discharge, names_prefix = "q_", values_fill = 0) %>%
#   mutate(q_total = q_land + q_ice,
#          ice_share = ifelse(q_total > 0, q_ice/q_total, NA),
#          yr = year(date), doy = yday(date),
#          stream_group = factor(stream_group, levels = stream_group_index))
# write.csv(mankoff_q, "pituffik_mankoff_discharge_2018_2019.csv", row.names = FALSE)

# Seasonal and sampling window discharge volumes (10^6 m3) and modeled ice share (Table S4)
mankoff_q %>%
  filter(yr %in% c(2018, 2019)) %>%
  mutate(window = ifelse(doy >= yday(as.Date("2019-07-17")) & doy <= yday(as.Date("2019-08-01")), "window", "other")) %>%
  group_by(stream_group, rcm, yr) %>%
  summarize(vol_year = sum(q_total)*86400/1e6,
            vol_ice_year = sum(q_ice)*86400/1e6,
            vol_window = sum(q_total[window == "window"])*86400/1e6,
            ice_share_year = sum(q_ice)/sum(q_total),
            peak_q = max(q_total), peak_date = date[which.max(q_total)],
            .groups = "drop") %>%
  print(n = Inf)

#==Partitioning discharge into isotope-derived source contributions
# Source fractions from the river mouth samples are linearly interpolated
#  between sampling dates (no extrapolation beyond the first and last samples
#  of each year) and multiplied by the daily discharge (mean of MAR and RACMO).
mouth_fracs <- pfk_sample_sources_mixmodel %>%
  filter(minor_stream_group %in% c("Pituffik Mouth", "Sioraq Mouth")) %>%
  mutate(yr = year(date)) %>%
  group_by(stream_group, date, yr) %>%
  summarize(across(all_of(mixmodel_clm), mean), .groups = "drop")

mankoff_q_mean <- mankoff_q %>%
  group_by(stream_group, date, yr, doy) %>%
  summarize(across(c(q_land, q_ice, q_total), mean), .groups = "drop") # Mean of MAR and RACMO

source_flux <- mankoff_q_mean %>%
  filter(yr %in% c(2018, 2019)) %>%
  group_by(stream_group, yr) %>%
  group_modify(function(q_data, keys) {
    frac_data <- mouth_fracs %>% filter(stream_group == keys$stream_group, yr == keys$yr)
    for (frac_clm in mixmodel_clm) {
      q_data[[frac_clm]] <- approx(frac_data$date, frac_data[[frac_clm]], xout = q_data$date, rule = 1)$y
    }
    q_data
  }) %>%
  ungroup() %>%
  filter(!is.na(glacial_frac)) %>%
  mutate(across(all_of(mixmodel_clm), ~.x/(glacial_frac + snowpack_frac + prcp_act_frac + lentic_frac)), # Corrects 3-decimal rounding only
         across(all_of(mixmodel_clm), ~.x*q_total, .names = "{str_replace(.col, '_frac', '_q')}"))

# Source volumes (10^6 m3) over the 2019 sampling window in both years (Table S5)
source_flux %>%
  filter(doy >= yday(as.Date("2019-07-17")) & doy <= yday(as.Date("2019-08-01"))) %>%
  group_by(stream_group, yr) %>%
  summarize(n_days = n(), across(c(q_total, ends_with("_q")), ~sum(.x)*86400/1e6), .groups = "drop") %>%
  print()

# Comparing the isotope glacial fraction with the Mankoff modeled ice share on sample dates
iso_vs_mankoff <- mouth_fracs %>%
  left_join(mankoff_q %>% select(stream_group, date, rcm, ice_share), by = c("stream_group", "date"))
iso_vs_mankoff %>%
  group_by(rcm) %>%
  summarize(n = n(), r = cor(glacial_frac, ice_share, use = "complete.obs"),
            mean_diff = mean(glacial_frac - ice_share, na.rm = TRUE), .groups = "drop")

####========END MANKOFF DISCHARGE======####


#=====================================================================#
####========================Figures================================####
#=====================================================================#

# Shared settings for the paper figures
pub_font <- "sans" # Change to "Arial" (or the font used in the paper) if installed
pub_axis_text <- 8 # pt
pub_axis_title <- 10.5 # pt
pub_axis_title_short <- 8 # pt, for the short weather and runoff rows of Figure 3, where larger titles overlap
pub_gray <- "gray40" # Axis and label gray
pub_other_yr_gray <- "gray80" # Gray for comparison-year data
colorset_yr_pub <- c("2018" = "#1B9E9E", "2019" = "#C8307A") # 2018 teal, 2019 magenta
yr_index <- c(2018, 2019)

# Complete Figures 1 and 2: images made in GIS and Illustrator (1a, 2a, 2c) are
#  read from the working directory and stacked with the panels drawn here. To update
#  one, export it from Illustrator under the same name and rerun the figure.
#  Needs the png package: install.packages("png")
pub_image_files <- c("1a" = "fig_1a_map.png",
                     "2a" = "fig_2a_albedo.png",
                     "2c" = "fig_2c_rampmelt.png")
pub_heading_size <- 14 # pt, "a) Title" headings
pub_heading_height <- 0.33 # inches
pub_heading <- function(label) {
  ggdraw() + draw_label(label, x = 0.008, y = 0.45, hjust = 0, vjust = 0.5, size = pub_heading_size,
                        color = "gray15", fontfamily = pub_font)
}
# Reads an exported image, trims its transparent edges, and sets it on white
pub_image <- function(file) {
  img <- png::readPNG(file)
  if (dim(img)[3] == 4) {
    keep_rows <- range(which(rowSums(img[, , 4] > 0.5) > 0.5*ncol(img)))
    keep_cols <- range(which(colSums(img[, , 4] > 0.5) > 0.5*nrow(img)))
    img <- img[keep_rows[1]:keep_rows[2], keep_cols[1]:keep_cols[2], ]
    img <- img[, , 1:3]*c(img[, , 4]) + (1 - c(img[, , 4]))
  }
  list(plot = ggdraw() + draw_grob(grid::rasterGrob(img, width = 1, height = 1, interpolate = TRUE)),
       ratio = nrow(img)/ncol(img)) # Height/width
}
# TRUE if the images a figure needs, and the png package, are available
pub_images_ready <- function(panels) {
  missing <- pub_image_files[panels][!file.exists(pub_image_files[panels])]
  if (length(missing) > 0) message("Complete figure skipped, image not found: ", paste(missing, collapse = ", "))
  if (!requireNamespace("png", quietly = TRUE)) message('Complete figure skipped: run install.packages("png")')
  length(missing) == 0 && requireNamespace("png", quietly = TRUE)
}

####==================================####
####=============Figure 1=============####
####==================================####
# Stream samples and source means in d2H vs d18O and dxs vs d18O space, with the
#  local evaporation line (LEL) and short summer rain and November 2018 snow
#  water line segments in the d2H panel. Years are separated by symbol (2018
#  open circles, 2019 open triangles), and source means are labeled directly.
#  The map (Figure 1a) was made in GIS and Illustrator, and is added as an image
#  to make the complete Figure 1.

# Figure size (both panels together, full width)
fig1b_width <- 7.2 # inches
fig1b_height <- 3.4 # inches
fig1b_xlims <- c(-26.5, -14.5)
# Year symbols: open shapes so overlapping points stay visible. Shapes 21-25 take
#  a fill; set a fill alpha above 0 to tint a year's points lightly instead.
fig1b_year_shapes <- c("2018" = 21, "2019" = 24) # Open circle (2018), open triangle (2019)
fig1b_year_fill_alpha <- c("2018" = 0, "2019" = 0)
fig1b_ylims <- list(d2H = c(-197, -122), dxs = c(-13, 21))

# Source means, sds, labels, and label offsets (permil) for each panel
fig1b_sources <- sources_iso_mean %>%
  left_join(sources_iso_sd, by = "sourcetype", suffix = c("", "_sd")) %>%
  mutate(across(c(all_of(iso_clm), ends_with("_sd")), ~.x*1000),
         color = colorset_sourcetype[as.character(sourcetype)],
         label = c(glacial = "Glacial", snowpack = "Seasonal\nsnowpack",
                   prcp_act = "Rain +\nactive layer", lentic = "Lentic")[as.character(sourcetype)])
fig1b_label_offsets <- tribble(
  ~sourcetype, ~panel, ~dx,   ~dy,  ~hjust,
  "glacial",   "d2H",   0.25, 6.5,  0,
  "snowpack",  "d2H",   0.2, -10,   0,
  "prcp_act",  "d2H",   0.25, -7,   0,
  "lentic",    "d2H",   0.15, -5,   0,
  "glacial",   "dxs",   0.35,  1.8, 0,
  "snowpack",  "dxs",  -0.3,   3,   1,
  "prcp_act",  "dxs",  -0.35, -2.4, 1,
  "lentic",    "dxs",  -0.25,  3,   1)

# Water lines for the d2H panel. The summer rain and November 2018 snow lines
#  (meteoric_lines) are short segments (mean d18O +/- 1.5 permil) through each
#  sample set's mean, dashed, in the source color. The LEL is dotted. Labels run
#  parallel to their line, centered at label_x and nudged by dy (permil d2H).
#  fig1b_panel_ratio is the plotted height/width of a panel, used to turn each
#  line's slope into a text angle; adjust it if the figure size changes.
fig1b_panel_ratio <- 0.945
fig1b_line_labels <- tribble(
  ~line,         ~label,      ~label_x, ~dy,
  "Summer rain", "Rain LMWL", -21.1,    -3.2,
  "Nov. snow",   "Snow LMWL", -25.05,    3.9,
  "LEL",         "LEL",       -15.7,     3.6)
met_ranges <- sources_iso %>%
  filter(sourcetype_detailed %in% c("prcp", "premelt")) %>%
  group_by(sourcetype_detailed) %>%
  summarize(m = mean(d18O)*1000, .groups = "drop") %>%
  mutate(x = m - 1.5, xend = m + 1.5) %>%
  select(-m)
fig1b_waterlines <- meteoric_lines %>%
  select(sourcetype_detailed, slope, intercept) %>%
  left_join(met_ranges, by = "sourcetype_detailed") %>%
  mutate(line = ifelse(sourcetype_detailed == "prcp", "Summer rain", "Nov. snow"),
         color = unname(colorset_sourcetype[ifelse(sourcetype_detailed == "prcp", "prcp_act", "snowpack")]),
         linetype = "dashed") %>%
  select(line, slope, intercept, x, xend, color, linetype) %>%
  bind_rows(tibble(line = "LEL", slope = lel$slope, intercept = lel$intercept,
                   x = -21, xend = fig1b_xlims[2], color = "gray60", linetype = "dotted")) %>%
  mutate(y = intercept + slope*x, yend = intercept + slope*xend) %>%
  left_join(fig1b_line_labels, by = "line") %>%
  mutate(label_y = intercept + slope*label_x + dy,
         label_angle = atan(slope*diff(fig1b_xlims)/diff(fig1b_ylims$d2H)*fig1b_panel_ratio)*180/pi)

# Stream data in permil
fig1b_stream <- stream_iso %>%
  mutate(across(all_of(iso_clm), ~.x*1000), yr = factor(yr),
         fill_col = alpha(colorset_catchment[as.character(stream_group)], fig1b_year_fill_alpha[as.character(yr)]))

fig1b_ylabs <- list(d2H = expression(italic('δ')^{2}*H~"(‰)"), dxs = expression(italic(dxs)~"(‰)"))

# Function for one panel
fig1b_panel <- function(var, panel_title) {
  labels_in <- fig1b_sources %>%
    left_join(fig1b_label_offsets %>% filter(panel == var), by = c("sourcetype")) %>%
    mutate(label_x = d18O + dx, label_y = .data[[var]] + dy)
  p <- ggplot() + theme_classic(base_family = pub_font)
  if (var == "d2H") {
    p <- p + geom_segment(data = fig1b_waterlines, aes(x = x, xend = xend, y = y, yend = yend),
                          color = fig1b_waterlines$color, linetype = fig1b_waterlines$linetype, linewidth = 0.45) +
      geom_text(data = fig1b_waterlines, aes(x = label_x, y = label_y, label = label, angle = label_angle),
                hjust = 0.5, vjust = 0.5, color = fig1b_waterlines$color, size = 8/.pt, fontface = "italic", family = pub_font)
  }
  p <- p +
    geom_point(data = fig1b_stream, aes(x = d18O, y = .data[[var]], color = stream_group, shape = yr, fill = fill_col),
               size = 1.5, stroke = 0.5) +
    scale_fill_identity() +
    geom_errorbar(data = fig1b_sources, aes(x = d18O, ymin = .data[[var]] - .data[[paste0(var, "_sd")]],
                                            ymax = .data[[var]] + .data[[paste0(var, "_sd")]]),
                  width = 0, color = fig1b_sources$color, linewidth = 0.5) +
    geom_errorbar(data = fig1b_sources, aes(y = .data[[var]], xmin = d18O - d18O_sd, xmax = d18O + d18O_sd),
                  width = 0, color = fig1b_sources$color, linewidth = 0.5) +
    geom_point(data = fig1b_sources, aes(x = d18O, y = .data[[var]]), color = fig1b_sources$color, size = 2) +
    geom_text(data = labels_in, aes(x = label_x, y = label_y, label = label, hjust = hjust),
              color = labels_in$color, size = 9/.pt, lineheight = 0.85, vjust = 0.5, family = pub_font) +
    annotate("text", x = fig1b_xlims[1] + 0.2, y = fig1b_ylims[[var]][2], label = panel_title, parse = TRUE,
             hjust = 0, vjust = 1, size = 10/.pt, color = pub_gray, family = pub_font) +
    scale_color_manual(values = colorset_catchment) +
    scale_shape_manual(values = fig1b_year_shapes) +
    scale_x_continuous(name = expression(italic('δ')^{18}*O~"(‰)"), breaks = seq(-24, -15, 3)) +
    scale_y_continuous(name = fig1b_ylabs[[var]]) +
    coord_cartesian(xlim = fig1b_xlims, ylim = fig1b_ylims[[var]], expand = FALSE) + # coord, so water lines crossing the edges are kept
    theme(legend.position = "none",
          plot.margin = margin(4, 8, 2, 2),
          axis.line = element_line(color = pub_gray, linewidth = 0.4),
          axis.ticks = element_line(color = pub_gray, linewidth = 0.4),
          axis.text = element_text(size = pub_axis_text, color = pub_gray),
          axis.title = element_text(size = pub_axis_title, color = pub_gray))
  p
}

# Key in the lower right of the d2H panel: rivers and years
fig1b_key_x <- -18.6
fig1b_key_y <- -183.4 - 4.8*(0:2)
fig1b_key <- list(
  annotate("point", x = fig1b_key_x, y = fig1b_key_y[1:2], shape = 16, size = 1.8, color = colorset_catchment),
  annotate("text", x = fig1b_key_x + 0.35, y = fig1b_key_y[1:2], label = paste(stream_group_index, "River"),
           hjust = 0, size = 9/.pt, color = colorset_catchment, family = pub_font),
  annotate("point", x = fig1b_key_x + c(0, 1.9), y = fig1b_key_y[3], shape = fig1b_year_shapes, size = 1.8, stroke = 0.5,
           color = pub_gray, fill = alpha(pub_gray, fig1b_year_fill_alpha)),
  annotate("text", x = fig1b_key_x + c(0.35, 2.25), y = fig1b_key_y[3], label = c("2018", "2019"),
           hjust = 0, size = 8.5/.pt, color = pub_gray, family = pub_font))

# Source mean key in the upper left of the d2H panel
fig1b_sd_key <- list(
  annotate("text", x = -24.6, y = -139, label = "Source\nmeans ± 1σ", fontface = "italic",
           size = 8.5/.pt, color = pub_gray, lineheight = 0.85, family = pub_font),
  annotate("errorbar", x = -24.6, ymin = -153, ymax = -143, width = 0, color = pub_gray, linewidth = 0.5),
  annotate("errorbar", y = -148, xmin = -25.2, xmax = -24.0, width = 0, color = pub_gray, linewidth = 0.5),
  annotate("point", x = -24.6, y = -148, color = pub_gray, size = 1.5))

sample_source_iso_d2H_plot <- fig1b_panel("d2H", "italic('δ')^{2}*H~vs.~italic('δ')^{18}*O") + fig1b_key + fig1b_sd_key
sample_source_iso_dxs_plot <- fig1b_panel("dxs", "italic(dxs)~vs.~italic('δ')^{18}*O")
fig1b_plot <- sample_source_iso_d2H_plot + sample_source_iso_dxs_plot + plot_layout(ncol = 2)

# Complete Figure 1: map (a) above the isotope panels (b)
if (pub_images_ready("1a")) {
  fig1a_image <- pub_image(pub_image_files[["1a"]])
  fig1_heights <- c(pub_heading_height, fig1b_width*fig1a_image$ratio, pub_heading_height, fig1b_height)
  fig1_plot <- plot_grid(pub_heading("a) Map of study region and stream sampling sites"),
                         fig1a_image$plot,
                         pub_heading("b) Water isotopic compositions of stream samples and source waters"),
                         fig1b_plot,
                         ncol = 1, rel_heights = fig1_heights)
  save_figure(fig1_plot, "Fig1_map_isotopes", fig1b_width, sum(fig1_heights))
}


####==================================####
####=============Figure 2=============####
####==================================####
# THU-L snow height through 2018 and 2019 with the stream sampling periods, and
#  the annual ice surface elevation change (2b). The albedo maps (2a) and
#  photographs (2c) were made in GIS and Illustrator, and are added as images to
#  make the complete Figure 2.

# Figure size
fig2b_width <- 7.2 # inches
fig2b_height <- 2.7 # inches

# Stream sampling periods
sample_period <- tibble(yr = c(2018,2019),
                        start = as.Date(c("2018-06-14", "2019-07-17")),
                        end = as.Date(c("2018-08-22", "2019-08-01"))) %>%
  mutate(doy_start = yday(start), doy_end = yday(end))

# Annual ice surface change at THU-L
ice_surf <- pfk_isowx_day %>%
  filter(yr == 2018 | yr == 2019) %>%
  group_by(yr) %>%
  summarize(ice_surf_anom = min(z_ice_surf_yr_anom, na.rm = TRUE), .groups = "drop")

# Snow height on a common day-of-year axis, months marked at their first day
fig2b_month_starts <- yday(as.Date(paste0("2018-", 1:12, "-01")))
fig2b_snow <- pfk_isowx_day %>% filter(yr %in% c(2018, 2019)) %>% mutate(yr = factor(yr))
fig2b_sampling <- sample_period %>%
  mutate(yr = factor(yr), y = c(-0.035, -0.06)) # Sampling bars below the zero line

fig2b_snow_plot <- ggplot(fig2b_snow, aes(x = doy)) +
  theme_classic(base_family = pub_font) +
  geom_ribbon(aes(ymin = 0, ymax = snow_height, fill = yr), alpha = 0.15) +
  geom_line(aes(y = snow_height, color = yr), linewidth = 0.5) +
  geom_hline(yintercept = 0, color = pub_gray, linewidth = 0.4) +
  geom_segment(data = fig2b_sampling, aes(x = doy_start, xend = doy_end, y = y, yend = y, color = yr),
               linewidth = 1.8, inherit.aes = FALSE) +
  annotate("text", x = min(fig2b_sampling$doy_start) - 4, y = mean(fig2b_sampling$y), label = "Stream water sampling:",
           hjust = 1, fontface = "italic", size = 8.5/.pt, color = pub_gray, family = pub_font) +
  annotate("text", x = 22, y = c(0.30, 0.10), label = c("2019", "2018"), hjust = 0,
           size = 10/.pt, color = colorset_yr_pub[c("2019", "2018")], family = pub_font) +
  scale_color_manual(values = colorset_yr_pub) +
  scale_fill_manual(values = colorset_yr_pub) +
  scale_x_continuous(name = NULL, breaks = fig2b_month_starts, labels = month.abb, expand = c(0, 0)) +
  scale_y_continuous(name = "Snow height (m)", breaks = seq(0, 0.4, 0.2)) +
  coord_cartesian(xlim = c(1, 366), ylim = c(-0.08, 0.55), expand = FALSE) +
  theme(legend.position = "none",
        plot.margin = margin(4, 10, 2, 2),
        axis.line = element_line(color = pub_gray, linewidth = 0.4),
        axis.ticks = element_line(color = pub_gray, linewidth = 0.4),
        axis.text = element_text(size = pub_axis_text, color = pub_gray),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = element_text(size = pub_axis_title, color = pub_gray))

# Annual ice surface elevation change
fig2b_ice <- ice_surf %>% mutate(yr = factor(yr), label = sprintf("%.2f m", ice_surf_anom))
fig2b_ice_plot <- ggplot(fig2b_ice, aes(x = yr, y = ice_surf_anom, fill = yr)) +
  theme_classic(base_family = pub_font) +
  geom_col(width = 0.55) +
  geom_hline(yintercept = 0, color = pub_gray, linewidth = 0.5) +
  geom_text(aes(label = label, color = yr, y = ice_surf_anom - 0.04), hjust = 0.5, vjust = 1, # Centered below each bar
            fontface = "italic", size = 8.5/.pt, family = pub_font) +
  scale_fill_manual(values = colorset_yr_pub) +
  scale_color_manual(values = colorset_yr_pub) +
  scale_y_continuous(name = "Ice surface elevation\nannual change (m)", breaks = seq(-2, 0, 1)) +
  scale_x_discrete(name = NULL) +
  coord_cartesian(ylim = c(min(fig2b_ice$ice_surf_anom) - 0.22, 0.05), clip = "off") +
  theme(legend.position = "none",
        plot.margin = margin(4, 4, 2, 10),
        axis.line = element_line(color = pub_gray, linewidth = 0.4),
        axis.ticks = element_line(color = pub_gray, linewidth = 0.4),
        axis.text.y = element_text(size = pub_axis_text, color = pub_gray),
        axis.text.x = element_text(size = 10, color = colorset_yr_pub, angle = 45, hjust = 1),
        axis.title = element_text(size = pub_axis_title, color = pub_gray, lineheight = 0.9))

fig2b_plot <- fig2b_snow_plot + fig2b_ice_plot + plot_layout(widths = c(0.82, 0.18))

# Complete Figure 2: albedo maps (a), THU-L snow and ice (b), and photographs (c)
fig2_divider_x <- c(0.746, 0.746) # Position of the divider in 2b, as a fraction of the figure width
fig2c_width <- 0.972 # Photograph row width, as a fraction of the figure width
if (pub_images_ready(c("2a", "2c"))) {
  fig2a_image <- pub_image(pub_image_files[["2a"]])
  fig2c_image <- pub_image(pub_image_files[["2c"]])
  fig2_heights <- c(pub_heading_height, fig2b_width*fig2a_image$ratio, pub_heading_height, fig2b_height,
                    pub_heading_height, fig2b_width*fig2c_width*fig2c_image$ratio, 0.05)
  fig2_plot <- plot_grid(pub_heading("a) 2018 vs. 2019 July albedo of the Greenland Ice Sheet, Pituffik Peninsula"),
                         fig2a_image$plot,
                         pub_heading("b) Snow height and ice surface changes at THU-L station, 2018 vs. 2019"),
                         ggdraw(fig2b_plot) + # Gray divider between the snow and ice panels
                           draw_line(x = fig2_divider_x, y = c(0.13, 0.97), color = pub_gray, linewidth = 0.4),
                         pub_heading("c) 2019 TUTO ice ramp collapse"),
                         ggdraw() + draw_plot(fig2c_image$plot, x = (1 - fig2c_width)/2, width = fig2c_width),
                         NULL,
                         ncol = 1, rel_heights = fig2_heights)
  save_figure(fig2_plot, "Fig2_ice_sheet_conditions", fig2b_width, sum(fig2_heights))
}


####==================================####
####=============Figure 3=============####
####==================================####
# Stream isotopes (a) and modeled source contributions with weather and modeled
#  ice sheet runoff (b). Layout: 4 data columns (Pituffik 2018, Pituffik 2019,
#  Sioraq 2018, Sioraq 2019), with the other year's data shown in gray behind
#  each panel.

# Figure size (full-width journal figure)
fig3_width <- 7.2 # inches
fig3_height <- 9.8 # inches

# Site order, symbols, and line types per river (Mouth, then the two forks)
fig3_sites <- list(Pituffik = c("Pituffik Mouth", "Pituffik Ice Wall", "Pituffik Snoutwash"),
                   Sioraq = c("Sioraq Mouth", "Sioraq Pingorsuit", "Sioraq Tuto"))
fig3_site_labels <- list(Pituffik = c("Mouth", "Ice Wall F.", "Snoutwash F."),
                         Sioraq = c("Mouth", "Pingorsuit F.", "Tuto F."))
fig3_shapes <- c(21, 22, 24) # Circle, square, triangle (filled shapes)
fig3_linetypes <- c("solid", "dashed", "dotted")

# Panel colors
fig3_iso_colors <- c(d18O = "turquoise3", d2H = "firebrick", dxs = "mediumorchid4")
fig3_source_colors <- c(snowpack_frac = colorset_sourcetype[["snowpack"]], glacial_frac = colorset_sourcetype[["glacial"]],
                        prcp_act_frac = colorset_sourcetype[["prcp_act"]], lentic_frac = colorset_sourcetype[["lentic"]])
fig3_wx_colors <- c(tavg = "#5C3317", prcp_H2O = "#4A86C8", pet = "#F7941D", ice_melt = "steelblue4", runoff = "steelblue4")

# Y axis titles (plotmath expressions for isotope notation)
fig3_ylabs <- list(
  d18O = expression(italic('δ')^{18}*O~"(‰)"),
  d2H = expression(italic('δ')^{2}*H~"(‰)"),
  dxs = expression(italic(dxs)~"(‰)"),
  snowpack_frac = "Seasonal\nsnowpack",
  glacial_frac = "Glacial",
  prcp_act_frac = "Rain +\nact. lyr.",
  lentic_frac = "Lentic",
  tavg = expression(atop(T[Air], "(°C)")),
  prcp_H2O = "Prcp\n(mm)",
  pet = expression(atop(PET, "(mm d"^{-1}*")")),  # Two-line title
  ice_melt = "Ice melt\n(mm w.e.)",
  runoff = expression(atop("Ice runoff", "(m"^3*" s"^-1*")")))

# Y axis limits and breaks per variable
fig3_ylims <- list(d18O = c(-25, -18), d2H = c(-185, -140), dxs = c(2, 14),
                   snowpack_frac = c(0, 0.85), glacial_frac = c(0, 0.85),
                   prcp_act_frac = c(0, 0.42), lentic_frac = c(0, 0.42),
                   tavg = c(-1, 15), prcp_H2O = c(0, 19.5), pet = c(0, 4), ice_melt = c(0, 90))
fig3_ybreaks <- list(d18O = seq(-24, -18, 2), d2H = seq(-180, -140, 20), dxs = seq(2.5, 12.5, 5),
                     snowpack_frac = seq(0, 0.8, 0.4), glacial_frac = seq(0, 0.8, 0.4),
                     prcp_act_frac = c(0, 0.4), lentic_frac = c(0, 0.4),
                     tavg = c(0, 10), prcp_H2O = c(0, 10), pet = c(0, 4), ice_melt = c(0, 80))

# Common x axis (2019 data plotted on 2018 calendar positions via doy)
fig3_x <- scale_x_date(name = NULL, limits = as.Date(c("2018-06-10", "2018-08-30")),
                       breaks = seq(as.Date("2018-06-18"), by = "14 days", length.out = 6),
                       date_labels = "%d %b", expand = c(0, 0))

# Base theme for every data panel. Y labels are shown only in the first column.
fig3_theme <- function(y_col, first_col, show_x_labels, title_size = pub_axis_title) {
  theme_classic(base_family = pub_font) +
    theme(legend.position = "none",
          plot.margin = margin(1, 3, 1, 3),
          axis.line.x = element_line(color = pub_gray, linewidth = 0.4),
          axis.ticks.x = element_line(color = pub_gray, linewidth = 0.4),
          axis.text.x = if (show_x_labels) element_text(size = pub_axis_text, color = pub_gray, angle = 45, hjust = 1) else element_blank(),
          axis.line.y = element_line(color = y_col, linewidth = 0.5),
          axis.ticks.y = element_line(color = y_col, linewidth = 0.5),
          axis.text.y = if (first_col) element_text(size = pub_axis_text, color = y_col) else element_blank(),
          axis.title.y = if (first_col) element_text(size = title_size, color = y_col, lineheight = 0.85) else element_blank())
}

# Data prepared for plotting: frequently sampled sites with river-specific site
#  positions (1 = Mouth, 2 = first fork, 3 = second fork), on 2018 calendar dates
fig3_site_pos <- tibble(minor_stream_group = unlist(fig3_sites),
                        site_pos = factor(rep(1:3, 2)))
fig3_iso_data <- stream_iso %>%
  filter(minor_stream_group %in% unlist(fig3_sites)) %>%
  mutate(minor_stream_group = as.character(minor_stream_group),
         plot_date = as.Date(doy, origin = "2017-12-31"),
         across(all_of(iso_clm), ~.x*1000)) %>%
  left_join(fig3_site_pos, by = "minor_stream_group")
fig3_source_data <- pfk_sample_sources_mixmodel %>%
  filter(minor_stream_group %in% unlist(fig3_sites)) %>%
  mutate(minor_stream_group = as.character(minor_stream_group),
         yr = year(date), doy = yday(date),
         plot_date = as.Date(doy, origin = "2017-12-31")) %>%
  left_join(fig3_site_pos, by = "minor_stream_group")
fig3_wx_data <- pfk_isowx_day %>%
  filter(yr %in% yr_index) %>%
  mutate(plot_date = as.Date(doy, origin = "2017-12-31"))

# Function for a stream sample panel (isotopes or source fractions)
fig3_sample_panel <- function(data_in, var, river, year, first_col, show_x_labels,
                              y_col, year_label = NULL) {
  river_data <- data_in %>% filter(stream_group == river)
  p <- ggplot(mapping = aes(x = plot_date, y = .data[[var]])) +
    geom_point(data = river_data %>% filter(yr != year), aes(shape = site_pos),
               fill = pub_other_yr_gray, color = pub_other_yr_gray, size = 1.1, na.rm = TRUE) +
    geom_line(data = river_data %>% filter(yr == year), aes(linetype = site_pos, group = site_pos),
              color = y_col, alpha = 0.6, linewidth = 0.45) +
    geom_point(data = river_data %>% filter(yr == year), aes(shape = site_pos),
               fill = alpha(y_col, 0.45), color = y_col, size = 1.6, stroke = 0.4) +
    scale_shape_manual(values = fig3_shapes) +
    scale_linetype_manual(values = fig3_linetypes) +
    scale_y_continuous(name = fig3_ylabs[[var]], limits = fig3_ylims[[var]], breaks = fig3_ybreaks[[var]]) +
    fig3_x + fig3_theme(y_col, first_col, show_x_labels)
  if (!is.null(year_label)) {
    p <- p + annotate("text", x = year_label$x, y = fig3_ylims[[var]][2], label = year, hjust = 0, vjust = 1,
                      fontface = "italic", size = 9/.pt, color = pub_gray, family = pub_font)
  }
  p
}

# Function for a weather panel (other year in gray behind the sampling year)
fig3_wx_panel <- function(var, year, first_col, show_x_labels, ylab = fig3_ylabs[[var]]) {
  y_col <- fig3_wx_colors[[var]]
  other_data <- fig3_wx_data %>% filter(yr != year)
  this_data <- fig3_wx_data %>% filter(yr == year)
  p <- ggplot(mapping = aes(x = plot_date, y = .data[[var]]))
  if (var %in% c("prcp_H2O", "ice_melt")) {
    p <- p + geom_col(data = other_data, fill = pub_other_yr_gray, width = 0.8) +
      geom_col(data = this_data, fill = y_col, width = 0.8)
  } else {
    p <- p + geom_area(data = other_data, aes(y = pmax(.data[[var]], fig3_ylims[[var]][1])), fill = pub_other_yr_gray) +
      geom_area(data = this_data, aes(y = pmax(.data[[var]], fig3_ylims[[var]][1])), fill = y_col)
  }
  p + scale_y_continuous(name = ylab, breaks = fig3_ybreaks[[var]], expand = c(0, 0)) +
    coord_cartesian(ylim = fig3_ylims[[var]]) +
    fig3_x + fig3_theme(y_col, first_col, show_x_labels, title_size = pub_axis_title_short)
}

# Function for the modeled ice sheet runoff panel (Mankoff et al., 2020). Each
#  river has its own y scale, so tick labels are shown in both 2018 columns.
#  Lines are ice sheet runoff under MAR (solid) and RACMO (dashed). As in the
#  other panels, gray shows the other year: its ice sheet runoff, averaged over
#  the two models.
fig3_runoff_panel <- function(river, year, first_col, show_y_text, show_x_labels) {
  y_col <- fig3_wx_colors[["runoff"]]
  river_q <- mankoff_q %>%
    filter(stream_group == river, yr %in% yr_index) %>%
    mutate(plot_date = as.Date(doy, origin = "2017-12-31"))
  y_max <- max(river_q$q_ice, na.rm = TRUE)*1.05
  other_mean <- river_q %>% # Other year's ice sheet runoff, mean of the two models
    filter(yr != year) %>%
    group_by(plot_date) %>%
    summarize(q_ice = mean(q_ice), .groups = "drop")
  p <- ggplot() +
    geom_area(data = other_mean, aes(x = plot_date, y = q_ice), fill = pub_other_yr_gray) +
    geom_line(data = river_q %>% filter(yr == year), aes(x = plot_date, y = q_ice, linetype = rcm),
              color = y_col, linewidth = 0.45) +
    scale_linetype_manual(values = c("MAR" = "solid", "RACMO" = "dashed")) +
    scale_y_continuous(name = fig3_ylabs[["runoff"]], breaks = scales::breaks_pretty(n = 2)) +
    coord_cartesian(ylim = c(0, y_max), expand = FALSE) +
    fig3_x + fig3_theme(y_col, first_col, show_x_labels, title_size = pub_axis_title_short)
  if (show_y_text && !first_col) {
    p <- p + theme(axis.text.y = element_text(size = pub_axis_text, color = y_col))
  }
  if (first_col) { # Line key, once
    p <- p +
      annotate("segment", x = as.Date("2018-06-12"), xend = as.Date("2018-06-20"), y = y_max*c(0.88, 0.66),
               yend = y_max*c(0.88, 0.66), linetype = c("solid", "dashed"), color = y_col, linewidth = 0.45) +
      annotate("text", x = as.Date("2018-06-22"), y = y_max*c(0.88, 0.66), label = c("MAR", "RACMO"),
               hjust = 0, size = 7/.pt, color = y_col, family = pub_font)
  }
  p
}

# Columns in plotting order
fig3_columns <- tibble(river = rep(stream_group_index, each = 2), year = rep(yr_index, 2)) %>%
  mutate(first_col = row_number() == 1)

# Panel a: stream water isotopes
fig3_a_panels <- list()
for (i in seq_along(iso_clm)) {
  for (cc in seq_len(nrow(fig3_columns))) {
    fig3_a_panels[[length(fig3_a_panels) + 1]] <- fig3_sample_panel(
      fig3_iso_data, iso_clm[i], fig3_columns$river[cc], fig3_columns$year[cc],
      first_col = fig3_columns$first_col[cc], show_x_labels = i == length(iso_clm),
      y_col = fig3_iso_colors[[iso_clm[i]]],
      year_label = if (i == 1) list(x = as.Date("2018-06-14")) else NULL)
  }
}

# Panel b: modeled source fractions, then weather and ice sheet runoff
fig3_b_sources <- c("snowpack_frac", "glacial_frac", "prcp_act_frac", "lentic_frac")
fig3_b_panels <- list()
for (i in seq_along(fig3_b_sources)) {
  for (cc in seq_len(nrow(fig3_columns))) {
    fig3_b_panels[[length(fig3_b_panels) + 1]] <- fig3_sample_panel(
      fig3_source_data, fig3_b_sources[i], fig3_columns$river[cc], fig3_columns$year[cc],
      first_col = fig3_columns$first_col[cc], show_x_labels = FALSE,
      y_col = fig3_source_colors[[fig3_b_sources[i]]],
      year_label = if (i == 1) list(x = as.Date("2018-07-22")) else NULL)
  }
}
fig3_wx_vars <- c("tavg", "prcp_H2O", "pet", "runoff")
for (i in seq_along(fig3_wx_vars)) {
  for (cc in seq_len(nrow(fig3_columns))) {
    if (fig3_wx_vars[i] == "runoff") {
      fig3_b_panels[[length(fig3_b_panels) + 1]] <- fig3_runoff_panel(
        fig3_columns$river[cc], fig3_columns$year[cc], first_col = fig3_columns$first_col[cc],
        show_y_text = fig3_columns$year[cc] == 2018, show_x_labels = i == length(fig3_wx_vars))
    } else {
      fig3_b_panels[[length(fig3_b_panels) + 1]] <- fig3_wx_panel(
        fig3_wx_vars[i], fig3_columns$year[cc], first_col = fig3_columns$first_col[cc],
        show_x_labels = i == length(fig3_wx_vars))
    }
  }
}

# Header with river names and site symbol keys
fig3_header <- function(river) {
  river_col <- colorset_catchment[[river]]
  key <- tibble(x = c(0.0, 0.29, 0.62), label = fig3_site_labels[[river]], site_pos = factor(1:3))
  ggplot(key) +
    annotate("text", x = 0.5, y = 1, label = paste(river, "River"), color = river_col,
             size = 13/.pt, family = pub_font) +
    geom_segment(aes(x = x, xend = x + 0.08, y = 0.35, yend = 0.35, linetype = site_pos), color = "gray55", linewidth = 0.4) +
    geom_point(aes(x = x + 0.04, y = 0.35, shape = site_pos), fill = "gray75", color = "gray45", size = 1.8) +
    geom_text(aes(x = x + 0.1, y = 0.35, label = label), hjust = 0, fontface = "italic",
              size = 8/.pt, color = pub_gray, family = pub_font) +
    scale_shape_manual(values = fig3_shapes) +
    scale_linetype_manual(values = fig3_linetypes) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.1, 1.25), expand = c(0, 0)) +
    theme_void() + theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0))
}
fig3_section_title <- function(label) {
  ggplot() +
    annotate("text", x = 0, y = 0.4, label = label, hjust = 0, size = 11/.pt, color = "gray15", family = pub_font) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void()
}
fig3_divider <- ggplot() + geom_vline(xintercept = 0.5, color = pub_gray, linewidth = 0.5) +
  scale_x_continuous(limits = c(0, 1)) + theme_void() + theme(plot.margin = margin(0, 0, 0, 0))

# Assembling with patchwork. Grid columns: 1-2 Pituffik, 3 divider gap, 4-5 Sioraq.
fig3_grid_col <- c(1, 2, 4, 5)
fig3_rows_a <- length(iso_clm)
fig3_rows_b <- length(fig3_b_sources) + length(fig3_wx_vars)
fig3_design <- c(area(1, 1, 1, 2), area(1, 4, 1, 5), # Headers
                 area(1, 3, 3 + fig3_rows_a + fig3_rows_b, 3), # Divider, full height
                 area(2, 1, 2, 2), # Panel a title
                 do.call(c, lapply(seq_len(fig3_rows_a), function(r) do.call(c, lapply(fig3_grid_col, function(cl) area(2 + r, cl))))),
                 area(3 + fig3_rows_a, 1, 3 + fig3_rows_a, 2), # Panel b title
                 do.call(c, lapply(seq_len(fig3_rows_b), function(r) do.call(c, lapply(fig3_grid_col, function(cl) area(3 + fig3_rows_a + r, cl))))))
fig3_heights <- c(0.55, 0.3, 1, 1, 1, 0.3, 1, 1, 0.5, 0.5, 0.55, 0.55, 0.55, 0.55)
fig3_plot <- wrap_plots(c(list(fig3_header("Pituffik"), fig3_header("Sioraq"), fig3_divider,
                               fig3_section_title("a) Stream water isotopic compositions")),
                          fig3_a_panels,
                          list(fig3_section_title("b) Modeled stream source contributions")),
                          fig3_b_panels),
                        design = fig3_design) +
  plot_layout(widths = c(1, 1, 0.06, 1, 1), heights = fig3_heights)
save_figure(fig3_plot, "Fig3_stream_iso_sources", fig3_width, fig3_height)


####==================================####
####=============Figure S1============####
####==================================####
# Stacked source water contributions per site (2018 and 2019 columns), with the
#  weather and ice sheet runoff panels below. Uses the Figure 3 settings and
#  helper functions above. The dashed boxes mark the 2019 sampling window
#  (17 July-1 August) on the 2018 panels, joined to the 2019 Pituffik Mouth panel.

# Figure size
figS1_width <- 5.6 # inches
figS1_height <- 10 # inches

# Daily mean fractions at the frequently sampled sites, in long format
stacked_plot_data <- pfk_sample_sources_mixmodel %>%
  filter(minor_stream_group %in% unlist(fig3_sites)) %>%
  select(-ends_with("_sd")) %>% group_by(minor_stream_group, date) %>%
  summarize( # If any days had multiple samples, this finds the average daily value for proper plotting
    glacial_frac = mean(glacial_frac, na.rm = TRUE),
    snowpack_frac = mean(snowpack_frac, na.rm = TRUE),
    prcp_act_frac = mean(prcp_act_frac, na.rm = TRUE),
    lentic_frac = mean(lentic_frac, na.rm = TRUE),
    .groups = "drop") %>%
  pivot_longer(
    cols = ends_with("_frac"),
    names_to = "source",
    values_to = "fraction") %>%
  group_by(minor_stream_group, date) %>%
  mutate(
    fraction_norm = fraction / sum(fraction), # Corrects rounding so each day sums to 100%
    yr = year(date),
    doy = yday(date)) %>%
  ungroup()

max_sampling_dates <- stacked_plot_data %>% # Finding the sampling window dates to plot as backdrop
  distinct(date, yr) %>%
  group_by(yr) %>%
  summarize(
    xmin = min(date),
    xmax = max(date),
    .groups = "drop")

# Stacked data on 2018 calendar dates, with source order from top to bottom
figS1_source_order <- c("snowpack_frac", "glacial_frac", "prcp_act_frac", "lentic_frac")
figS1_source_labels <- c(snowpack_frac = "Seasonal\nsnowpack", glacial_frac = "Glacial",
                         prcp_act_frac = "Rain +\nactive layer", lentic_frac = "Lentic")
figS1_data <- stacked_plot_data %>%
  mutate(minor_stream_group = as.character(minor_stream_group),
         plot_date = as.Date(doy, origin = "2017-12-31"),
         source = factor(source, levels = figS1_source_order))
figS1_windows <- max_sampling_dates %>% # Full sampling period per year, drawn in gray behind
  mutate(xmin = as.Date(yday(xmin), origin = "2017-12-31"), xmax = as.Date(yday(xmax), origin = "2017-12-31"))
figS1_box <- tibble(xmin = as.Date("2018-07-17"), xmax = as.Date("2018-08-01"), ymin = 0, ymax = 1)

# Function for one stacked panel. Only the 2018 column has a y axis, and the
#  stacked panels have no x axis of their own: the top row carries ticks along
#  its upper edge and the weather rows carry the dates.
figS1_panel <- function(site, year, first_col, top_row = FALSE) {
  river <- names(fig3_sites)[map_lgl(fig3_sites, ~site %in% .x)]
  river_col <- colorset_catchment[[river]]
  p <- ggplot() +
    geom_rect(data = figS1_windows %>% filter(yr == year), aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1),
              fill = "gray88") +
    geom_area(data = figS1_data %>% filter(minor_stream_group == site, yr == year),
              aes(x = plot_date, y = fraction_norm, fill = source)) +
    scale_fill_manual(values = fig3_source_colors) +
    scale_y_continuous(name = NULL, breaks = seq(0, 1, 0.25), labels = c("0%", "", "", "", "100%")) +
    scale_x_date(name = NULL, limits = as.Date(c("2018-06-10", "2018-08-30")),
                 breaks = seq(as.Date("2018-06-18"), by = "14 days", length.out = 6),
                 expand = c(0, 0), position = "top", oob = scales::oob_keep) + # oob_keep lets the comparison box cross the gap between columns
    coord_cartesian(ylim = c(0, 1), expand = FALSE, clip = "off") + # coord, not limits, so bands summing to 1 are kept
    fig3_theme(river_col, first_col, show_x_labels = FALSE) +
    theme(axis.text.y = if (first_col) element_text(size = 10, color = river_col) else element_blank(),
          axis.ticks.length.y = unit(3, "pt"),
          axis.line.x = if (top_row) element_line(color = pub_gray, linewidth = 0.4) else element_blank(),
          axis.ticks.x = if (top_row) element_line(color = pub_gray, linewidth = 0.4) else element_blank(),
          axis.text.x = element_blank(),
          plot.margin = margin(6, 3, 6, 3),
          plot.background = element_blank(), panel.background = element_blank()) # Transparent, so the source labels can overhang
  if (!first_col) p <- p + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())
  if (year == 2018) { # Dashed box for the 17 July-1 August window sampled in both years
    p <- p + geom_rect(data = figS1_box, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                       fill = NA, color = "gray20", linetype = "dashed", linewidth = 0.4)
  }
  if (site == "Pituffik Mouth") { # Connects the 2018 and 2019 Mouth boxes into one comparison box
    if (year == 2018) {
      p <- p + annotate("segment", x = figS1_box$xmax, xend = as.Date(c("2018-09-03", "2018-08-30")), y = c(0, 1), yend = c(0, 1), # Lower line runs past the panel edge, to meet the 2019 panel
                        color = "gray20", linetype = "dashed", linewidth = 0.4)
    } else {
      p <- p +
        annotate("segment", x = as.Date("2018-06-10"), xend = figS1_box$xmax, y = c(0, 1), yend = c(0, 1),
                 color = "gray20", linetype = "dashed", linewidth = 0.4) +
        annotate("segment", x = figS1_box$xmax, xend = figS1_box$xmax, y = 0, yend = 1,
                 color = "gray20", linetype = "dashed", linewidth = 0.4)
    }
  }
  if (year == 2019) { # Site name in the empty early part of the 2019 panels
    site_name <- fig3_site_labels[[river]][match(site, fig3_sites[[river]])]
    p <- p +
      annotate("text", x = as.Date("2018-06-23"), y = 0.63, label = paste0(river, ":"),
               color = river_col, size = 9.5/.pt, family = pub_font) +
      annotate("text", x = as.Date("2018-06-23"), y = 0.37, label = site_name, fontface = "italic",
               color = river_col, size = 9.5/.pt, family = pub_font)
  }
  if (site == "Pituffik Mouth" && year == 2019) { # Source labels beside the stack, with leader lines
    p <- p +
      geom_segment(data = figS1_label_pos, aes(x = data_x, xend = label_x - 1, y = mid, yend = label_y, color = source),
                   linewidth = 0.4) +
      geom_text(data = figS1_label_pos, aes(x = label_x, y = label_y, label = label, color = source),
                hjust = 0, vjust = 0.5, size = 9/.pt, fontface = "italic", lineheight = 0.85, family = pub_font) +
      scale_color_manual(values = fig3_source_colors)
  }
  p
}

# Source label positions: leader lines start at the middle of each band on the
#  last 2019 Pituffik Mouth sample and end at labels spread down the right side
figS1_label_pos <- figS1_data %>%
  filter(minor_stream_group == "Pituffik Mouth", yr == 2019) %>%
  filter(date == max(date)) %>%
  arrange(desc(source)) %>% # Lentic at the bottom of the stack
  mutate(top = cumsum(fraction_norm), mid = top - fraction_norm/2) %>%
  arrange(source) %>%
  mutate(label = figS1_source_labels[as.character(source)],
         label_y = c(snowpack_frac = 0.80, glacial_frac = 0.47, prcp_act_frac = 0.08, lentic_frac = -0.28)[as.character(source)],
         data_x = plot_date, label_x = plot_date + 4)

# Weather rows, then ice sheet runoff for each river (Mankoff et al., 2020)
figS1_wx_vars <- c("tavg", "prcp_H2O", "pet")
# Nudges the lowest and highest tick labels into their own panel, so the 0 of one
#  row does not touch the top label of the next
figS1_tick_vjust <- list(prcp_H2O = c(0.15, 0.5), pet = c(0.25, 0.85))
figS1_runoff_panel <- function(river, year) {
  p <- fig3_runoff_panel(river, year, first_col = year == 2018, show_y_text = FALSE, # Same scale in both years
                         show_x_labels = river == last(stream_group_index))
  if (!(river == first(stream_group_index) && year == 2018)) { # MAR/RACMO key only once
    p$layers <- p$layers[1:2]
  }
  if (year == 2018) { # River name, between the axis title and the tick labels
    p <- p + annotation_custom(grid::textGrob(paste(river, "River"), x = unit(0, "npc") - unit(27, "pt"), y = 0.5, rot = 90,
                                              gp = grid::gpar(col = colorset_catchment[[river]], fontsize = 8, fontfamily = pub_font)))
    p$coordinates$clip <- "off"
  }
  p
}

# Site panels (rows) for both years (columns)
figS1_sites <- unlist(fig3_sites)
figS1_panels <- list()
for (r in seq_along(figS1_sites)) {
  for (year in yr_index) {
    figS1_panels[[length(figS1_panels) + 1]] <- figS1_panel(figS1_sites[r], year, first_col = year == 2018,
                                                            top_row = r == 1)
  }
}
for (i in seq_along(figS1_wx_vars)) {
  for (year in yr_index) {
    p <- fig3_wx_panel(figS1_wx_vars[i], year, first_col = year == 2018, show_x_labels = FALSE,
                       ylab = if (figS1_wx_vars[i] == "prcp_H2O") expression(atop("Prcp", "(mm)")) else fig3_ylabs[[figS1_wx_vars[i]]])
    if (year == 2018 && figS1_wx_vars[i] %in% names(figS1_tick_vjust)) {
      p <- p + suppressWarnings(theme(axis.text.y = element_text(vjust = figS1_tick_vjust[[figS1_wx_vars[i]]])))
    }
    figS1_panels[[length(figS1_panels) + 1]] <- p
  }
}
for (river in stream_group_index) {
  for (year in yr_index) {
    figS1_panels[[length(figS1_panels) + 1]] <- figS1_runoff_panel(river, year)
  }
}

# Column headers and the shared y axis title
figS1_year_header <- function(year) {
  ggplot() + annotate("text", x = 0.5, y = 0.3, label = year, size = 15/.pt, color = pub_gray, family = pub_font) +
    scale_x_continuous(limits = c(0, 1)) + scale_y_continuous(limits = c(0, 1)) + theme_void()
}
figS1_y_title <- ggplot() +
  annotate("text", x = 0.5, y = 0.5, label = "Stacked source water contribution", angle = 90,
           size = 14/.pt, color = "gray15", family = pub_font) +
  scale_x_continuous(limits = c(0, 1)) + scale_y_continuous(limits = c(0, 1)) + theme_void()
figS1_river_divider <- ggplot() + geom_hline(yintercept = 0.5, color = pub_gray, linewidth = 0.5) +
  scale_y_continuous(limits = c(0, 1)) + theme_void()

# Assembling. Grid columns: 1 y title, 2 = 2018, 3 = 2019, 4 room for the source labels.
#  Rows: header, 3 Pituffik sites, divider, 3 Sioraq sites, weather rows, runoff rows.
figS1_site_rows <- c(2, 3, 4, 6, 7, 8)
figS1_lower_rows <- 8 + seq_len(length(figS1_wx_vars) + length(stream_group_index))
figS1_design <- c(area(1, 2), area(1, 3), # Year headers
                  area(2, 1, 8, 1), # Shared y axis title
                  area(5, 2, 5, 3), # River divider
                  do.call(c, lapply(c(figS1_site_rows, figS1_lower_rows), function(r) c(area(r, 2), area(r, 3)))))
figS1_plot <- wrap_plots(c(list(figS1_year_header(2018), figS1_year_header(2019), figS1_y_title, figS1_river_divider),
                           figS1_panels),
                         design = figS1_design) +
  plot_layout(widths = c(0.12, 1, 1, 0.5),
              heights = c(0.3, 1, 1, 1, 0.1, 1, 1, 1, rep(0.72, length(figS1_lower_rows))))
save_figure(figS1_plot, "FigS1_stacked_sources", figS1_width, figS1_height)


####==================================####
####=============Figure S3============####
####==================================####
# Seasonal isotopic variability of (a) summer precipitation and (b) lentic
#  waters, 2018 (filled) and 2019 (open). The line in (a) is the 2018 linear
#  trend with its 95% confidence band.
prcp_seasonal_plot <- map(seq_along(iso_clm), function(i) {
  color_select <- iso_color_index %>% filter(iso == iso_clm[i]) %>% pull(color) %>% as.character()
  ggplot(pfk_prcp_iso, aes(x = as.Date(doy, origin = "2017-12-31"), y = .data[[iso_clm[i]]]*1000)) +
    theme_classic() +
    geom_smooth(data = pfk_prcp_iso %>% filter(yr == 2018), method = "lm", formula = y ~ x,
                color = "gray60", fill = "gray85", linewidth = 0.5) +
    geom_point(aes(shape = factor(yr)), color = color_select, size = 2.5) +
    scale_shape_manual(values = c("2018" = 16, "2019" = 1)) +
    scale_y_continuous(name = si_iso_ylabs[[iso_clm[i]]]) +
    common_x + common_theme + y_axis_theme(color_select)
})

lentic_seasonal_plot <- map(seq_along(iso_clm), function(i) {
  color_select <- iso_color_index %>% filter(iso == iso_clm[i]) %>% pull(color) %>% as.character()
  ggplot(full_lentic, aes(x = as.Date(doy, origin = "2017-12-31"), y = .data[[iso_clm[i]]]*1000, group = interaction(site_name_original, yr))) +
    theme_classic() +
    geom_line(color = "gray75") +
    geom_point(aes(shape = factor(yr)), color = color_select, size = 2) +
    scale_shape_manual(values = c("2018" = 16, "2019" = 1)) +
    scale_y_continuous(name = si_iso_ylabs[[iso_clm[i]]]) +
    common_x + common_theme + y_axis_theme(color_select)
})

figS3_plot <- plot_grid(si_panel_title("a) Summer precipitation"), si_panel_title("b) Lentic waters"),
                        plot_grid(plotlist = prcp_seasonal_plot, ncol = 1, align = "v"),
                        plot_grid(plotlist = lentic_seasonal_plot, ncol = 1, align = "v"),
                        ncol = 2, rel_heights = c(0.055, 1))
save_figure(figS3_plot, "FigS3_prcp_lentic_seasonal", 12, 8.4)


####==================================####
####=============Figure S4============####
####==================================####
# Glacial and snowpack fractions over time for each mixing model scenario at the
#  frequently sampled sites. Scenarios are grouped by what they test: each group
#  has one hue, running light to dark, and dashes mark the member of a group that
#  differs in kind rather than in degree. Names follow Table S2.
sens_key <- tribble(
  ~scenario,          ~group,               ~label,                                     ~color,    ~linetype,
  "base",             "Main model",         "Flat~priors*','~sigma==0.33",              "black",   "solid",
  "prior_none",       "Prior strength",     "italic(simmr)~default~priors",             "#9CCBEE", "22",
  "prior_flat_sd020", "Prior strength",     "Flat~priors*','~sigma=='0.20'",            "#3F8FD2", "solid",
  "prior_flat_sd010", "Prior strength",     "Flat~priors*','~sigma=='0.10'",            "#0B3C78", "solid",
  "prior_catchment",  "Catchment priors",   "sigma==0.33",                              "#FBBF5D", "solid",
  "prior_sd020",      "Catchment priors",   "sigma=='0.20'",                            "#E8801A", "solid",
  "prior_sd010",      "Catchment priors",   "sigma=='0.10'",                            "#9A3B00", "solid",
  "prior_crossyr",    "Catchment priors",   "'Cross-year'",                             "#E8801A", "22",
  "tracers_2",        "Tracers",            "italic('δ')^18*O~and~italic('δ')^2*H~only", "gray45",  "22",
  "snow_evolved_1",   "Evolved snowpack",   "'+1‰'",                                    "#EBA9D6", "solid",
  "snow_evolved_2",   "Evolved snowpack",   "'+2‰'",                                    "#CC4FA5", "solid",
  "snow_evolved_3",   "Evolved snowpack",   "'+3‰'",                                    "#7A0F5C", "solid",
  "snow_aged",        "Evolved snowpack",   "Measured~aged~snow",                       "#CC4FA5", "22",
  "lentic_full",      "Lentic waters",      "All~samples",                              "#35B08A", "solid",
  "lentic_period",    "Lentic waters",      "'Period-matched'",                         "#0B6B50", "22")
stopifnot(setequal(sens_key$scenario, sens_scenarios$scenario))
colorset_scenario <- setNames(sens_key$color, nm = sens_key$scenario)
linetype_scenario <- setNames(sens_key$linetype, nm = sens_key$scenario)
sens_draw_order <- c(setdiff(sens_key$scenario, c("prior_none", "base")), "prior_none", "base") # simmr default priors give nearly the same result as flat priors with sigma 0.20, so its dashes are drawn over that line

si_source_labels <- c(glacial_frac = "Glacial", snowpack_frac = "Seasonal snowpack")
sens_site_labels <- tibble(minor_stream_group = factor(freq_stream_group_index, levels = freq_stream_group_index),
                           yr = 2018) # Site names, top left of each 2018 panel
sens_ts_plot <- map(c("glacial_frac", "snowpack_frac"), function(frac_clm) {
  frac_col <- colorset_sourcetype[[sub("_frac$", "", frac_clm)]]
  ggplot(sens_sample_mean %>% filter(minor_stream_group %in% freq_stream_group_index) %>%
           mutate(minor_stream_group = factor(minor_stream_group, levels = freq_stream_group_index),
                  scenario = factor(scenario, levels = sens_draw_order)),
         aes(x = as.Date(doy, origin = "2017-12-31"), y = .data[[frac_clm]], color = scenario, linetype = scenario)) +
    theme_classic() +
    geom_line(data = ~filter(.x, scenario != "base"), linewidth = 0.55) +
    geom_line(data = ~filter(.x, scenario == "base"), linewidth = 1.2) + # Main model on top
    geom_text(data = sens_site_labels, aes(x = as.Date("2018-06-12"), y = 1.08, label = minor_stream_group),
              inherit.aes = FALSE, hjust = 0, vjust = 1, size = 14/.pt, color = "gray40") +
    scale_color_manual(values = colorset_scenario, guide = "none") + # Grouped key added below
    scale_linetype_manual(values = linetype_scenario, guide = "none") +
    facet_grid(minor_stream_group ~ yr, scales = "free_x") +
    scale_y_continuous(name = si_source_labels[[frac_clm]], limits = c(0, 1.08), breaks = seq(0, 1, 0.5)) +
    common_x + common_theme + y_axis_theme(frac_col) +
    theme(strip.background = element_blank(), strip.text.x = element_text(size = 18, color = "gray40"),
          strip.text.y = element_blank())
})

# Grouped scenario key: one column per group, headed by what the group tests
sens_key_cols <- c("Main model" = 0.005, "Prior strength" = 0.18, "Catchment priors" = 0.355,
                   "Tracers" = 0.495, "Evolved snowpack" = 0.67, "Lentic waters" = 0.85)
sens_key_pos <- sens_key %>%
  group_by(group) %>%
  mutate(x = sens_key_cols[group], y = -row_number()) %>%
  ungroup()
sens_key_plot <- ggplot(sens_key_pos) +
  geom_text(data = tibble(x = sens_key_cols, label = names(sens_key_cols)), aes(x = x, y = 0, label = label),
            hjust = 0, size = 14/.pt, color = "gray15") +
  geom_segment(aes(x = x, xend = x + 0.027, y = y, yend = y), color = sens_key_pos$color, linetype = sens_key_pos$linetype,
               linewidth = ifelse(sens_key_pos$scenario == "base", 1.4, 0.9)) +
  geom_text(aes(x = x + 0.033, y = y, label = label), parse = TRUE, hjust = 0, size = 12/.pt, color = "gray25") +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-4.6, 0.6), expand = c(0, 0)) +
  theme_void()

figS4_plot <- plot_grid(sens_key_plot,
                        plot_grid(si_panel_title("a) Glacial contributions"), si_panel_title("b) Seasonal snowpack contributions"), ncol = 2),
                        plot_grid(plotlist = sens_ts_plot, ncol = 2, align = "hv"),
                        ncol = 1, rel_heights = c(0.115, 0.04, 1))
save_figure(figS4_plot, "FigS4_sensitivity", 12, 12.8)


####==================================####
####=============Figure S5============####
####==================================####
# Climate context: June-August temperature, September-May precipitation, and
#  June-August PET, with 2018 and 2019 highlighted
climo_plot_list <- list(
  list(data = pfk_jja_climo %>% rename(x = yr, y = tavg), ylab = "JJA Air\nTemperature (°C)", col = "tomato4"),
  list(data = pfk_winter_climo %>% rename(x = hydro_yr, y = prcp_winter), ylab = "Sep-May\nPrecipitation (mm)", col = "slateblue4"),
  list(data = pfk_jja_pet %>% rename(x = yr, y = pet), ylab = expression(atop("JJA PET", "(mm d"^-1*")")), col = "darkorange")
)
climo_plot <- map(climo_plot_list, function(p) {
  ggplot(p$data, aes(x = x, y = y)) +
    theme_classic() +
    geom_line(color = p$col, alpha = 0.5) +
    geom_point(color = p$col, size = 1.2) +
    geom_point(data = p$data %>% filter(x %in% c(2018, 2019)), aes(fill = factor(x)), shape = 21, size = 3.5, color = "gray20") +
    scale_fill_manual(values = colorset_yr_pub) + # Same year colors as the paper figures
    scale_x_continuous(name = NULL, limits = c(1950, 2024)) +
    scale_y_continuous(name = p$ylab) +
    common_theme + y_axis_theme(p$col) +
    theme(axis.title.y = element_text(size = 17)) # Fits within the panel height, clear of the panel titles
})

# Year key in panel a, colored text as in the other figures
climo_plot[[1]] <- climo_plot[[1]] +
  annotate("point", x = c(1984, 1996), y = 7.3, shape = 21, size = 3.5, color = "gray20", fill = colorset_yr_pub) +
  annotate("text", x = c(1985.3, 1997.3), y = 7.3, label = names(colorset_yr_pub), hjust = 0, size = 16/.pt, color = colorset_yr_pub)
climo_aligned <- align_plots(plotlist = climo_plot, align = "v", axis = "lr")
figS5_plot <- plot_grid(si_panel_title("a) June–August mean air temperature"), climo_aligned[[1]],
                        si_panel_title("b) September–May precipitation"), climo_aligned[[2]],
                        si_panel_title("c) June–August potential evapotranspiration"), climo_aligned[[3]],
                        ncol = 1, rel_heights = rep(c(0.16, 1), 3))
save_figure(figS5_plot, "FigS5_climate_context", 8, 9.2)


####==================================####
####=============Figure S6============####
####==================================####
# Modeled daily discharge (mean of MAR and RACMO) split into isotope-derived
#  sources, with total MAR and RACMO discharge as lines
discharge_river_labels <- tibble(stream_group = factor(stream_group_index, levels = stream_group_index), yr = 2018,
                                 label = paste(stream_group_index, "River")) # Top left of each 2018 panel
discharge_source_labels <- c(snowpack_frac = "Seasonal snowpack", glacial_frac = "Glacial",
                             prcp_act_frac = "Rain + active layer", lentic_frac = "Lentic")
discharge_source_plot <- ggplot() +
  theme_classic() +
  geom_area(data = source_flux %>%
              pivot_longer(cols = ends_with("_q") & !starts_with("q_"), names_to = "source", values_to = "q") %>%
              mutate(source = factor(str_replace(source, "_q", "_frac"), levels = c("snowpack_frac", "glacial_frac", "prcp_act_frac", "lentic_frac"))),
            aes(x = as.Date(doy, origin = "2017-12-31"), y = q, fill = source)) +
  geom_line(data = mankoff_q %>% filter(yr %in% c(2018, 2019)),
            aes(x = as.Date(doy, origin = "2017-12-31"), y = q_total, linetype = rcm), color = "gray30") +
  geom_text(data = discharge_river_labels, aes(x = as.Date("2018-06-12"), y = Inf, label = label, color = stream_group),
            hjust = 0, vjust = 1.3, size = 18/.pt, show.legend = FALSE) +
  scale_color_manual(values = colorset_catchment, guide = "none") +
  scale_fill_manual(values = deframe(mixmodel_color_index), guide = "none") + # Colored text key added below
  scale_linetype_manual(values = c("MAR" = "solid", "RACMO" = "dashed"), name = NULL) +
  facet_grid(stream_group ~ yr, scales = "free") +
  scale_y_continuous(name = expression("Modeled discharge (m"^3*" s"^-1*")")) +
  common_x + common_theme + y_axis_theme("gray40") +
  theme(legend.position = "top", legend.text = element_text(size = 14), strip.background = element_blank(),
        strip.text.x = element_text(size = 18, color = "gray40"), strip.text.y = element_blank())

# Source key: swatch plus source name in its own color, as in the other figures
discharge_key_df <- tibble(source = names(discharge_source_labels), label = unname(discharge_source_labels),
                           x = c(0.02, 0.30, 0.44, 0.74), col = deframe(mixmodel_color_index)[names(discharge_source_labels)])
discharge_source_key <- ggplot(discharge_key_df) +
  geom_point(aes(x = x, y = 0.5), shape = 15, size = 7, color = discharge_key_df$col) +
  geom_text(aes(x = x + 0.025, y = 0.5, label = label), hjust = 0, size = 16/.pt, color = discharge_key_df$col) +
  scale_x_continuous(limits = c(-0.05, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1)) +
  theme_void()
figS6_plot <- plot_grid(discharge_source_key, discharge_source_plot, ncol = 1, rel_heights = c(0.07, 1))
save_figure(figS6_plot, "FigS6_discharge_sources", 10, 7.4)

####========END FIGURES======####
