# Descriptive analysis: Sun Tran bus stops and food access in Pima County
#
# Run from the project folder (the folder with the .Rproj file):
#   Rscript descriptive_analysis.R
# or in R: source("descriptive_analysis.R", echo = TRUE)
#
# Inputs, from revised_Data_Join.R and the USDA Food Access Research Atlas:
#   busStopsWithCensusData_v2.geojson, pimaTractsWithStops.geojson,
#   AZ_2019FoodAccess_Tracts/AZ_2019FoodAccess_Tracts.shp
# Outputs: PNG figures (300 dpi) in descriptive_output/figures and CSV tables
# in descriptive_output/tables. Key results are also printed to the console.
# Random draws (L-function envelope, Moran's I permutations) use seed 574.

library(sf)
library(ggplot2)
library(patchwork)
library(spdep)
library(spatstat.geom)
library(spatstat.explore)
library(ragg)

fig_dir <- file.path("descriptive_output", "figures")
tab_dir <- file.path("descriptive_output", "tables")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)


# 1. Settings and helper functions ----

# Provisional choices that still need group agreement
# Analysis region: "pima" (all tracts), "urban" (Urban = 1), or
# "service_buffer" (tracts within buffer_mi of any stop)
analysis_region <- "service_buffer"
buffer_mi <- 0.5
# Facilities summed with equal weight in the amenity score
score_fields <- c("Bench", "Shelter", "Lighting", "Garbage")
# Stops naming the same two streets form one intersection node, unless they
# lie farther than this many feet from the node center
node_radius_ft <- 400

ft_per_mi <- 5280
# NAD83 / Arizona Central (ft), the CRS of the tract file. Not EPSG:2868
# (NAD83(HARN)), whose datum shift can move stops near a tract boundary
crs_ft <- 2223
font <- "Arial"
two_colors <- c("#34495e", "#008878")

# Number formats for the tables
fmt_n <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
fmt <- function(x, digits = 2) formatC(x, format = "f", digits = digits)

# Median [IQR] as text
med_iqr <- function(x, digits = 1) {
  q <- quantile(x, c(0.5, 0.25, 0.75), na.rm = TRUE)
  q <- formatC(q, format = "f", digits = digits, big.mark = ",")
  sprintf("%s [%s, %s]", q[1], q[2], q[3])
}

# Count and percent of TRUE values
n_pct <- function(x) {
  sprintf("%s (%s%%)", fmt_n(sum(x, na.rm = TRUE)),
          fmt(100 * mean(x, na.rm = TRUE), 1))
}

# Range as "min-max"
range_text <- function(x, digits = 0) {
  paste(formatC(min(x), format = "f", digits = digits, big.mark = ","),
        formatC(max(x), format = "f", digits = digits, big.mark = ","),
        sep = "-")
}

# Shared ggplot themes for plots and maps
plot_theme <- theme_bw(base_size = 12, base_family = font) +
  theme(panel.grid.minor = element_blank(),
        plot.background = element_rect(fill = "white", color = NA),
        strip.background = element_rect(fill = "grey95"),
        plot.title = element_text(size = 12, face = "bold"),
        plot.margin = margin(6, 8, 4, 6))
map_theme <- theme_void(base_size = 12, base_family = font) +
  theme(plot.background = element_rect(fill = "white", color = NA),
        plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
        legend.position = "bottom", legend.title = element_text(size = 11),
        legend.text = element_text(size = 10),
        plot.margin = margin(6, 6, 4, 6))

# Save a figure or a table to the output folders
save_png <- function(plot, name, width, height) {
  ggsave(file.path(fig_dir, name), plot, device = ragg::agg_png,
         width = width, height = height, units = "in", dpi = 300,
         bg = "white")
}
write_tab <- function(x, name) {
  write.csv(x, file.path(tab_dir, name), row.names = FALSE,
            fileEncoding = "UTF-8")
}


# 2. Read and check the data ----

# Atlas "NULL" strings are already numeric NA in the joined files, and the
# tract file has stop counts with zeros for tracts without stops
stops <- st_read("busStopsWithCensusData_v2.geojson", quiet = TRUE)
stops <- st_transform(stops, crs_ft)
pima <- st_read("pimaTractsWithStops.geojson", quiet = TRUE)
stopifnot(st_crs(pima) == st_crs(crs_ft), nrow(pima) == 241,
          all(st_is_valid(pima)), !anyDuplicated(stops$StopId),
          !anyNA(stops$ACS12_ID), all(stops$ACS12_ID %in% pima$ACS12_ID))
# Statewide Atlas, used only for the Arizona row of the data flow table
tracts_az <- st_read(file.path("AZ_2019FoodAccess_Tracts",
                               "AZ_2019FoodAccess_Tracts.shp"), quiet = TRUE)
tracts_az <- st_drop_geometry(tracts_az)

# Portal metadata: Bicycle flags stops served only by Sun Shuttle
names(stops)[names(stops) == "Bicycle"] <- "sun_shuttle_only"
stops$sun_shuttle_only <- stops$sun_shuttle_only == 1
stops$score <- rowSums(st_drop_geometry(stops)[score_fields])

# Tract stop counts must agree with the stop file
count_by_tract <- function(ids) {
  as.integer(table(factor(ids, levels = pima$ACS12_ID)))
}
stopifnot(identical(pima$n_stops, count_by_tract(stops$ACS12_ID)),
          identical(pima$n_stops_fixed,
                    count_by_tract(stops$ACS12_ID[!stops$sun_shuttle_only])))
c(stops = nrow(stops), sun_shuttle_only = sum(stops$sun_shuttle_only),
  tracts_with_stop = length(unique(stops$ACS12_ID)),
  tracts_with_fixed_route_stop = sum(pima$n_stops_fixed > 0))


# 3. Tract-level variables and analysis sets ----

pima$area_sqmi <- as.numeric(st_area(pima)) / ft_per_mi^2
stopifnot(isTRUE(all.equal(pima$area_sqmi, pima$Shape__Are / ft_per_mi^2,
                           tolerance = 1e-3)))
pima$stops_per_sqmi <- pima$n_stops / pima$area_sqmi
# Q1 basis: fixed-route stops only. Q1's response, n_stops_fixed / Shape__Are
# x 1e6, is stops per million sq ft, i.e. this value divided by 27.88
pima$fixed_per_sqmi <- pima$n_stops_fixed / pima$area_sqmi
pima$pop_density <- pima$Pop2010 / pima$area_sqmi
pima$stops_per_1000 <- 1000 * pima$n_stops / pima$Pop2010
pima$pct_lowi <- 100 * pima$TractLOWI / pima$Pop2010
pima$pct_hunv <- ifelse(pima$OHU2010 > 0,
                        100 * pima$TractHUNV / pima$OHU2010, NA)
pima$pct_snap <- ifelse(pima$OHU2010 > 0,
                        100 * pima$TractSNAP / pima$OHU2010, NA)

# Readable names; the shapefile truncates the Atlas names
pima$lila_half10 <- pima$LILATrac_1   # LILATracts_halfAnd10
pima$lila_1and10 <- pima$LILATracts   # LILATracts_1And10
pima$lila_vehicle <- pima$LILATrac_3  # LILATracts_Vehicle
pima$la_1and10 <- pima$LA1and10
pima$lowi_la_half_pct <- pima$lalowiha_1
pima$pop_la_half_pct <- pima$lapophalfs
pima$pop_la_1_pct <- pima$lapop1shar

# Q1 set: tracts with at least one fixed-route stop (Question_One.Rmd).
# Reported alongside the descriptive set, not in place of it
service_area <- st_union(st_buffer(stops, buffer_mi * ft_per_mi))
pima$in_buffer <- lengths(st_intersects(pima, service_area)) > 0
pima$q1_set <- pima$n_stops_fixed > 0
q1 <- pima[pima$q1_set, ]
q1_df <- st_drop_geometry(q1)
in_region <- switch(analysis_region, pima = rep(TRUE, nrow(pima)),
                    urban = pima$Urban == 1, service_buffer = pima$in_buffer)
tracts <- pima[in_region, ]
tract_df <- st_drop_geometry(tracts)


# 4. Data sources and analysis sets ----

sources <- data.frame(
  Dataset = c("Sun Tran bus stops", "USDA Food Access Research Atlas 2019",
              "Stops joined to tracts (revised)",
              "Pima tracts with stop counts"),
  Unit = c("Stop", "Census tract (2010)", "Stop", "Census tract (2010)"),
  Rows = c(nrow(stops), nrow(tracts_az), nrow(stops), nrow(pima)),
  Content = c("Location; binary facility and service flags",
              "Low-income and low-access flags, counts, shares",
              "Stop fields plus attributes of the containing tract",
              "Atlas attributes plus stop counts, zeros filled"))
write_tab(sources, "table_data_sources.csv")

# Tract and stop counts for one subset of Pima tracts
flow_row <- function(label, keep) {
  in_set <- stops$ACS12_ID %in% pima$ACS12_ID[keep]
  data.frame(Set = label, Tracts = sum(keep),
             No_stops = sum(pima$n_stops[keep] == 0),
             No_fixed_route_stops = sum(pima$n_stops_fixed[keep] == 0),
             Rural = sum(pima$Urban[keep] == 0),
             Stops_all = sum(in_set),
             Stops_fixed_route = sum(in_set & !stops$sun_shuttle_only),
             Population_2010 = sum(pima$Pop2010[keep]))
}
flow <- rbind(
  data.frame(Set = "Arizona", Tracts = nrow(tracts_az), No_stops = NA,
             No_fixed_route_stops = NA,
             Rural = sum(tracts_az$Urban == 0, na.rm = TRUE), Stops_all = NA,
             Stops_fixed_route = NA,
             Population_2010 = sum(tracts_az$Pop2010, na.rm = TRUE)),
  flow_row("Pima County", rep(TRUE, nrow(pima))),
  flow_row("Pima, urban tracts", pima$Urban == 1),
  flow_row(sprintf("Pima, within %s mi of a stop (descriptive set)",
                   buffer_mi), pima$in_buffer),
  flow_row("Pima, >= 1 fixed-route stop (Q1 set)", pima$q1_set))
write_tab(flow, "table_data_flow.csv")
flow

# Units and sets as coded by each question
sets <- data.frame(
  Analysis = c("Descriptive tract summaries", "Q1 (stop density)",
               "Q2 (stop counts)", "Q3 (amenity score)"),
  Unit = c("Tract", "Tract", "Tract", "Stop"),
  Set = c(sprintf("%s (provisional)", gsub("_", " ", analysis_region)),
          "Pima tracts with >= 1 fixed-route stop", "Not yet coded",
          "Fixed-route stops, all Pima tracts"),
  n = c(nrow(tracts), sum(pima$q1_set), NA, sum(!stops$sun_shuttle_only)),
  Stop_basis = c("All and fixed-route, both shown", "Fixed-route", "",
                 "Fixed-route"))
write_tab(sets, "table_analysis_sets.csv")


# 5. Stop facilities ----

facility_fields <- c("Bench", "Shelter", "Lighting", "Garbage", "Telephone",
                     "SignPost", "Transfer")
stop_df <- st_drop_geometry(stops)
shuttle <- stop_df$sun_shuttle_only

# Stops with each field coded 1: all, fixed-route and Sun Shuttle only
facility_table <- data.frame(
  Field = facility_fields,
  All = vapply(facility_fields, function(v) n_pct(stop_df[[v]] == 1), ""),
  Fixed_route = vapply(facility_fields,
                       function(v) n_pct(stop_df[[v]][!shuttle] == 1), ""),
  Sun_Shuttle_only = vapply(facility_fields,
                            function(v) n_pct(stop_df[[v]][shuttle] == 1), ""))
names(facility_table)[2:4] <- c(sprintf("All (n = %d)", nrow(stop_df)),
                                sprintf("Fixed-route (n = %d)", sum(!shuttle)),
                                sprintf("Sun Shuttle only (n = %d)",
                                        sum(shuttle)))
write_tab(facility_table, "table_facilities.csv")
facility_table

# Sun Shuttle-only stops have almost no recorded facilities, so the
# stop-level summaries below use fixed-route stops only
fixed_all <- stop_df[!shuttle, ]

# SignPost and Shelter are nearly mutually exclusive
cross_tab <- table(Shelter = fixed_all$Shelter, SignPost = fixed_all$SignPost)
cross_tab
cross_df <- as.data.frame.matrix(cross_tab)
write_tab(data.frame(Shelter = rownames(cross_df),
                     SignPost_0 = cross_df[, "0"],
                     SignPost_1 = cross_df[, "1"]),
          "table_shelter_by_signpost.csv")

# Tetrachoric correlations among facilities
rho <- psych::tetrachoric(fixed_all[facility_fields])$rho
round(rho, 2)
rho_long <- data.frame(
  row = factor(rep(rownames(rho), ncol(rho)), levels = rev(facility_fields)),
  col = factor(rep(colnames(rho), each = nrow(rho)), levels = facility_fields),
  r = as.vector(rho))
p_tet <- ggplot(rho_long, aes(x = col, y = row, fill = r)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = fmt(r, 2)), size = 3.6, family = font) +
  scale_fill_gradient2(low = "#c0392b", mid = "white", high = "#008878",
                       midpoint = 0, limits = c(-1, 1),
                       name = "Tetrachoric r") +
  labs(x = NULL, y = NULL) + plot_theme +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        axis.text = element_text(size = 11), panel.grid = element_blank())
save_png(p_tet, "fig_tetrachoric_heatmap.png", 6.5, 5)


# 6. Amenity score ----

# Provisional score: Bench + Shelter + Lighting + Garbage (post hoc choice,
# made after inspecting the facility correlations above)
# Q3 score (question3Results.Rmd): rowSums(across(Bench:Bicycle)) after
# filtering Bicycle == 0; renaming Bicycle kept the column order
q3_fields <- names(stop_df)[match("Bench", names(stop_df)):
                              match("sun_shuttle_only", names(stop_df))]
q3_fields
fixed_all$score_q3 <- rowSums(sapply(fixed_all[q3_fields], as.numeric))
fixed_all$transfer <- factor(fixed_all$Transfer, labels = c("No", "Yes"))

score_overall <- ggplot(fixed_all, aes(x = factor(score))) +
  geom_bar(fill = two_colors[1], width = 0.7) +
  labs(x = "Amenity score (bench, shelter, lighting, trash can)",
       y = "Stops", title = "(a) All fixed-route stops") + plot_theme
score_transfer <- ggplot(fixed_all, aes(x = factor(score), fill = transfer)) +
  geom_bar(position = position_dodge2(padding = 0.15), width = 0.75) +
  scale_fill_manual(values = two_colors, name = "Transfer stop") +
  labs(x = "Amenity score (bench, shelter, lighting, trash can)",
       y = "Stops", title = "(b) By transfer status") + plot_theme
save_png(score_overall + score_transfer, "fig_amenity_score.png", 10, 4)

# Compare the provisional and Q3 scores
score_long <- rbind(
  data.frame(Definition = "Provisional: 4 fields", score = fixed_all$score),
  data.frame(Definition = "Q3: 4 fields + telephone + sign post",
             score = fixed_all$score_q3))
p_scores <- ggplot(score_long, aes(x = factor(score, levels = 0:6),
                                   fill = Definition)) +
  geom_bar(position = position_dodge(preserve = "single"), width = 0.75) +
  scale_x_discrete(drop = FALSE) +
  scale_fill_manual(values = two_colors, name = NULL) +
  labs(x = "Amenity score", y = "Fixed-route stops") + plot_theme +
  theme(legend.position = "top")
save_png(p_scores, "fig_amenity_score_definitions.png", 7, 4.2)

score_tab <- table(Provisional = factor(fixed_all$score, levels = 0:4),
                   Q3 = factor(fixed_all$score_q3, levels = 0:6))
score_tab
score_df <- data.frame(Provisional_score = 0:4,
                       matrix(as.integer(score_tab), nrow = 5,
                              dimnames = list(NULL, paste0("Q3_score_", 0:6))))
write_tab(score_df, "table_score_definitions_crosstab.csv")

q3_label <- paste(q3_fields[q3_fields != "sun_shuttle_only"], collapse = ", ")
score_summary <- data.frame(
  Definition = c("Provisional (Bench, Shelter, Lighting, Garbage)",
                 paste0("Q3 (", q3_label, ", Bicycle = 0)")),
  n = nrow(fixed_all),
  Mean = c(mean(fixed_all$score), mean(fixed_all$score_q3)),
  Variance = c(var(fixed_all$score), var(fixed_all$score_q3)),
  Median = c(median(fixed_all$score), median(fixed_all$score_q3)),
  Min = c(min(fixed_all$score), min(fixed_all$score_q3)),
  Max = c(max(fixed_all$score), max(fixed_all$score_q3)),
  Spearman_with_other = cor(fixed_all$score, fixed_all$score_q3,
                            method = "spearman"))
write_tab(score_summary, "table_score_definitions_summary.csv")
score_summary
# Stops with a provisional score of 0 that SignPost raises to >= 1 in Q3
c(raised = sum(fixed_all$score == 0 & fixed_all$score_q3 >= 1),
  score_0 = sum(fixed_all$score == 0))


# 7. Stop spacing ----

# Raw nearest-neighbor distance between stops (ft)
xy <- st_coordinates(stops)
dist_stops <- as.matrix(dist(xy))
diag(dist_stops) <- Inf
stops$nn_raw_ft <- apply(dist_stops, 1, min)

# Merge stops at the same intersection into nodes. Blank or generic street
# names never define a node
generic <- c("", "PRIVATE RD", "UNNAMED ST")
on_street <- trimws(stops$OnStreet)
at_street <- trimws(stops$AtStreet)
node <- ifelse(on_street %in% generic | at_street %in% generic,
               paste0("stop_", stops$StopId),
               paste(pmin(on_street, at_street), pmax(on_street, at_street),
                     sep = " & "))

# Center of each intersection node and each stop's distance to it
node_center <- function(node) {
  cx <- ave(xy[, 1], node)
  cy <- ave(xy[, 2], node)
  list(x = cx, y = cy, d = sqrt((xy[, 1] - cx)^2 + (xy[, 2] - cy)^2))
}
center <- node_center(node)
# Split off stops far from their node center
far <- center$d > node_radius_ft
node[far] <- paste0("stop_", stops$StopId[far])
center <- node_center(node)
stops$node <- node
nodes <- unique(data.frame(node = node, x = center$x, y = center$y))
dist_nodes <- as.matrix(dist(nodes[, c("x", "y")]))
diag(dist_nodes) <- Inf
stops$nn_node_ft <- apply(dist_nodes, 1, min)[match(node, nodes$node)]
node_streets <- unique(rbind(data.frame(node = node, street = on_street),
                             data.frame(node = node, street = at_street)))
node_streets <- node_streets[!node_streets$street %in% generic, ]

# Nearest other node on the same street, close to corridor spacing
stops$nn_street_ft <- NA_real_
for (s in setdiff(unique(on_street), generic)) {
  on_s <- nodes[nodes$node %in% node_streets$node[node_streets$street == s], ]
  if (nrow(on_s) < 2) next
  dist_s <- as.matrix(dist(on_s[, c("x", "y")]))
  diag(dist_s) <- Inf
  rows <- which(on_street == s)
  stops$nn_street_ft[rows] <- apply(dist_s, 1, min)[match(node[rows],
                                                          on_s$node)]
}

# Share of stops whose raw nearest neighbor is at the same node
same_node_share <- mean(node == node[apply(dist_stops, 1, which.min)])
same_node_share

# Fixed-route stops in the descriptive tracts
fixed <- stops[!stops$sun_shuttle_only & stops$ACS12_ID %in% tracts$ACS12_ID, ]
fixed_df <- st_drop_geometry(fixed)
spacing_defs <- c(nn_raw_ft = "Nearest stop (raw)",
                  nn_node_ft = "Nearest intersection node",
                  nn_street_ft = "Nearest node on the same street")
spacing_table <- do.call(rbind, lapply(names(spacing_defs), function(v) {
  q <- quantile(fixed_df[[v]], c(0.1, 0.25, 0.5, 0.75, 0.9), na.rm = TRUE)
  data.frame(Definition = spacing_defs[[v]], n_stops = nrow(fixed_df),
             Undefined = sum(is.na(fixed_df[[v]])), P10_ft = round(q[1]),
             Q1_ft = round(q[2]), Median_ft = round(q[3]),
             Q3_ft = round(q[4]), P90_ft = round(q[5]),
             Median_m = round(q[3] * 0.3048), row.names = NULL)
}))
spacing_table$Share_raw_nn_same_node <- c(same_node_share, NA, NA)
spacing_table$Intersection_nodes <- nrow(nodes)
write_tab(spacing_table, "table_stop_spacing.csv")
spacing_table

# Wilson interval for a proportion
wilson <- function(k, n, z = 1.96) {
  p <- k / n
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))
  (p + z^2 / (2 * n) + c(-1, 1) * half) / (1 + z^2 / n)
}

# Exploratory: shelter share by decile of same-street spacing
fixed_street <- fixed_df[!is.na(fixed_df$nn_street_ft), ]
fixed_street$decile <- cut(fixed_street$nn_street_ft,
                           unique(quantile(fixed_street$nn_street_ft,
                                           0:10 / 10)),
                           include.lowest = TRUE)
decile_rows <- lapply(split(fixed_street, fixed_street$decile), function(d) {
  ci <- wilson(sum(d$Shelter), nrow(d))
  data.frame(spacing = median(d$nn_street_ft), shelter = mean(d$Shelter),
             lower = ci[1], upper = ci[2])
})
by_decile <- do.call(rbind, decile_rows)
by_decile

spacing_long <- rbind(
  data.frame(Definition = "Nearest stop (raw)", ft = fixed_df$nn_raw_ft),
  data.frame(Definition = "Nearest node, same street",
             ft = fixed_df$nn_street_ft[!is.na(fixed_df$nn_street_ft)]))
p_spacing_dist <- ggplot(spacing_long, aes(x = ft, fill = Definition)) +
  geom_histogram(bins = 40, color = "white", linewidth = 0.2,
                 position = "identity", alpha = 0.65) +
  scale_x_log10(labels = scales::comma) +
  scale_fill_manual(values = two_colors, name = NULL) +
  labs(x = "Spacing (ft, log scale)", y = "Fixed-route stops",
       title = "(a) Raw vs same-street spacing") + plot_theme +
  theme(legend.position = "top")
p_decile <- ggplot(by_decile, aes(x = spacing, y = shelter)) +
  geom_linerange(aes(ymin = lower, ymax = upper), color = two_colors[1],
                 linewidth = 0.7) +
  geom_point(color = two_colors[2], size = 2.4) +
  scale_x_log10(labels = scales::comma) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = "Decile median same-street spacing (ft, log)",
       y = "Stops with shelter",
       title = "(b) Shelter by spacing decile (exploratory)") + plot_theme
save_png(p_spacing_dist + p_decile, "fig_stop_spacing.png", 10, 4.2)


# 8. L-function for intersection nodes ----

# The union of urban tracts alone is a poor window: one urban tract
# (04019005200) covers about 1,500 sq mi of desert with two stops. Clip the
# urban tracts to the convex hull of the nodes instead
urban_tracts <- st_union(tracts[tracts$Urban == 1, ])
node_sf <- st_as_sf(nodes[nodes$node %in% fixed$node, ],
                    coords = c("x", "y"), crs = crs_ft)
node_sf <- node_sf[lengths(st_intersects(node_sf, urban_tracts)) > 0, ]
urban_window <- st_simplify(
  st_intersection(urban_tracts, st_convex_hull(st_union(node_sf))),
  dTolerance = 200)
# Simplifying can move the boundary past a few edge nodes; drop those
node_sf <- node_sf[lengths(st_intersects(node_sf, urban_window)) > 0, ]
# Use miles for the point pattern
node_xy <- st_coordinates(node_sf) / ft_per_mi
node_ppp <- ppp(node_xy[, 1], node_xy[, 2],
                window = rescale(as.owin(urban_window), ft_per_mi, "mi"))
node_ppp

# Pointwise envelope from 99 CSR simulations. Descriptive only: the street
# grid makes the pattern inhomogeneous. The seed also covers Moran's I below
set.seed(574)
l_env <- envelope(node_ppp, Lest, nsim = 99, correction = "border",
                  r = seq(0, 1, by = 0.02), verbose = FALSE, savefuns = FALSE)
l_df <- data.frame(r = l_env$r, obs = l_env$obs - l_env$r,
                   lower = l_env$lo - l_env$r, upper = l_env$hi - l_env$r)
p_l <- ggplot(l_df, aes(x = r)) +
  geom_ribbon(aes(ymin = lower, ymax = upper,
                  fill = "CSR envelope (99 sims)")) +
  geom_line(aes(y = obs, color = "Intersection nodes"), linewidth = 0.9) +
  geom_hline(yintercept = 0, color = "grey40", linewidth = 0.3) +
  scale_fill_manual(values = "grey80", name = NULL) +
  scale_color_manual(values = two_colors[2], name = NULL) +
  labs(x = "Distance r (miles)", y = "L(r) - r (miles)") + plot_theme +
  theme(legend.position = "top")
save_png(p_l, "fig_l_function.png", 6.5, 4.2)
write_tab(l_df, "table_l_function_values.csv")


# 9. Tract-level stops and food access ----

# Stop measures by tract: label, variable, digits
stop_rows <- list(
  c("Stops per tract", "n_stops", 0),
  c("Stops per tract, fixed-route only", "n_stops_fixed", 0),
  c("Stops per sq mi", "stops_per_sqmi", 1),
  c("Fixed-route stops per sq mi (Q1 basis)", "fixed_per_sqmi", 1),
  c("Stops per 1,000 residents", "stops_per_1000", 2),
  c("Tract area (sq mi)", "area_sqmi", 2),
  c("Population per sq mi", "pop_density", 0))
stop_table <- do.call(rbind, lapply(stop_rows, function(z) {
  digits <- as.integer(z[3])
  data.frame(Measure = z[1],
             Descriptive_set_median_IQR = med_iqr(tract_df[[z[2]]], digits),
             Descriptive_set_range = range_text(tract_df[[z[2]]], digits),
             Q1_set_median_IQR = med_iqr(q1_df[[z[2]]], digits),
             Q1_set_range = range_text(q1_df[[z[2]]], digits))
}))
names(stop_table)[2:5] <- c(sprintf("Descriptive set (n = %d) median [IQR]",
                                    nrow(tract_df)), "Descriptive set range",
                            sprintf("Q1 set (n = %d) median [IQR]",
                                    nrow(q1_df)),
                            "Q1 set range")
write_tab(stop_table, "table_tract_stops.csv")
stop_table

# Tracts without stops, and overdispersion of the stop counts
c(no_stop = sum(tract_df$n_stops == 0),
  no_fixed_route_stop = sum(tract_df$n_stops_fixed == 0),
  var_to_mean = var(tract_df$n_stops) / mean(tract_df$n_stops))
range(tract_df$Pop2010)

# Candidate food access outcomes
flag_vars <- c(lila_half10 = "LILA, 1/2 mi urban or 10 mi rural",
               lila_1and10 = "LILA, 1 mi or 10 mi",
               lila_vehicle = "LILA, vehicle or 20 mi",
               la_1and10 = "Low access only, 1 mi or 10 mi",
               LowIncomeT = "Low-income tract")
share_vars <- c(lowi_la_half_pct = "Low income and beyond 1/2 mi (%)",
                pop_la_half_pct = "Beyond 1/2 mi (%)",
                pop_la_1_pct = "Beyond 1 mi (%)")
outcome_table <- rbind(
  data.frame(Variable = flag_vars,
             Summary = vapply(names(flag_vars),
                              function(v) n_pct(tract_df[[v]] == 1), ""),
             Missing = vapply(names(flag_vars),
                              function(v) sum(is.na(tract_df[[v]])), 1L),
             At_100_pct = NA_integer_),
  data.frame(Variable = share_vars,
             Summary = vapply(names(share_vars),
                              function(v) med_iqr(tract_df[[v]]), ""),
             Missing = vapply(names(share_vars),
                              function(v) sum(is.na(tract_df[[v]])), 1L),
             At_100_pct = vapply(names(share_vars),
                                 function(v) sum(tract_df[[v]] >= 99.995,
                                                 na.rm = TRUE), 1L)))
outcome_table$Set <- sprintf("Descriptive set (n = %d)", nrow(tract_df))
write_tab(outcome_table, "table_candidate_outcomes.csv")
outcome_table

# Tract characteristics by LILA status: label, variable, digits
char_rows <- list(
  c("Population (2010)", "Pop2010", 0),
  c("Population per sq mi", "pop_density", 0),
  c("Area (sq mi)", "area_sqmi", 2),
  c("Stops", "n_stops", 0),
  c("Stops per sq mi", "stops_per_sqmi", 1),
  c("Fixed-route stops per sq mi", "fixed_per_sqmi", 1),
  c("Poverty rate (%)", "PovertyRat", 1),
  c("Median family income (USD)", "MedianFami", 0),
  c("Low-income residents (%)", "pct_lowi", 1),
  c("Housing units without vehicle (%)", "pct_hunv", 1),
  c("Housing units receiving SNAP (%)", "pct_snap", 1))
# LILA is defined partly by income, so income rows differ by construction
lila <- tract_df$lila_half10 == 1
char_table <- rbind(
  data.frame(Characteristic = c("Tracts, n", "Urban, n (%)"),
             All = c(fmt_n(nrow(tract_df)), n_pct(tract_df$Urban == 1)),
             LILA = c(fmt_n(sum(lila)), n_pct(tract_df$Urban[lila] == 1)),
             Not_LILA = c(fmt_n(sum(!lila)),
                          n_pct(tract_df$Urban[!lila] == 1))),
  do.call(rbind, lapply(char_rows, function(z) {
    x <- tract_df[[z[2]]]
    digits <- as.integer(z[3])
    data.frame(Characteristic = paste(z[1], "median [IQR]"),
               All = med_iqr(x, digits), LILA = med_iqr(x[lila], digits),
               Not_LILA = med_iqr(x[!lila], digits))
  })))
names(char_table)[2:4] <- c("All", "LILA (1/2 mi urban, 10 mi rural)",
                            "Not LILA")
write_tab(char_table, "table_tract_characteristics_by_lila.csv")
char_table

# Q1 access predictor: low access at 1 mi or 10 mi, no income criterion
table(LA1and10 = q1_df$LA1and10)


# 10. Maps and scatterplots ----

# Map extent: all stops except the far western 0.5%
stop_x <- st_coordinates(stops)[, 1]
view <- st_bbox(st_buffer(st_union(stops[stop_x > quantile(stop_x, 0.005), ]),
                          5000))
view_coord <- coord_sf(xlim = view[c("xmin", "xmax")],
                       ylim = view[c("ymin", "ymax")], datum = NA)
density_title <- "Fixed-route stops\nper sq mi + 1\n(log scale)"
lila_title <- "Low income and\nlow access\n(1/2 mi urban,\n10 mi rural)"

# Fixed-route stop density map and LILA map side by side
make_maps <- function(bar_in, point_size, legend_pos = "bottom") {
  vertical <- legend_pos %in% c("left", "right")
  density_map <- ggplot(tracts) +
    geom_sf(aes(fill = fixed_per_sqmi + 1), color = NA) +
    geom_sf(data = fixed, size = point_size, color = "grey15", alpha = 0.4) +
    scale_fill_viridis_c(option = "viridis", trans = "log10",
                         name = density_title) +
    guides(fill = guide_colorbar(
      title.position = "top", title.hjust = if (vertical) 0 else 0.5,
      barwidth = grid::unit(if (vertical) 0.18 else bar_in, "in"),
      barheight = grid::unit(if (vertical) bar_in else 0.14, "in"))) +
    view_coord + labs(title = "(a) Bus stop density") + map_theme +
    theme(legend.position = legend_pos)
  lila_map <- ggplot(tracts) +
    geom_sf(aes(fill = factor(lila_half10, labels = c("No", "Yes"))),
            color = "white", linewidth = 0.15) +
    scale_fill_manual(values = c("grey85", two_colors[2]),
                      name = lila_title) +
    guides(fill = guide_legend(title.position = "top",
                               title.hjust = if (vertical) 0 else 0.5)) +
    view_coord + labs(title = "(b) Low income and low access") + map_theme +
    theme(legend.position = legend_pos)
  density_map + lila_map
}
save_png(make_maps(1.8, 0.08, "right"), "fig_map_density_lila.png", 8.5, 4.6)
# 16:9 version for the slides
save_png(make_maps(2.2, 0.12, "right"), "fig_map_density_lila_16x9.png", 10,
         5.6)

# Exploratory: stop density against a candidate outcome and a covariate
# (cross-sectional tract-level associations only)
plot_data <- tract_df[!is.na(tract_df$lowi_la_half_pct), ]
plot_data$Area <- factor(plot_data$Urban, levels = c(1, 0),
                         labels = c("Urban", "Rural"))

# Scatter of one tract variable against stop density, with a loess smooth
density_plot <- function(y, y_label, title) {
  ggplot(plot_data, aes(x = fixed_per_sqmi + 1, y = .data[[y]])) +
    geom_point(aes(color = Area), size = 1.8, alpha = 0.8) +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
                color = "grey30", linewidth = 0.8) +
    scale_x_log10() + scale_color_manual(values = two_colors, name = NULL) +
    labs(x = "Fixed-route stops per sq mi + 1 (log scale)", y = y_label,
         title = title) + plot_theme
}
p_scatter <- density_plot("lowi_la_half_pct",
                          "Low income, beyond 1/2 mi of a store (%)",
                          "(a) Candidate access outcome") +
  density_plot("pct_hunv", "Housing units without a vehicle (%)",
               "(b) Vehicle access") +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_png(p_scatter, "fig_density_scatter.png", 10, 4.6)


# 11. Spatial dependence ----

# Moran's I with queen contiguity, row-standardized weights and a
# 999-permutation null, for one tract variable
moran_row <- function(label, v, sf_data = tracts) {
  x <- st_drop_geometry(sf_data)[[v]]
  keep <- !is.na(x)
  # Island and sub-graph warnings are reported in the table instead
  nb <- suppressWarnings(poly2nb(sf_data[keep, ], queen = TRUE))
  lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
  mc <- moran.mc(x[keep], lw, nsim = 999, zero.policy = TRUE)
  null_i <- mc$res[-length(mc$res)]
  data.frame(Variable = label, Tracts = sum(keep),
             No_neighbors = sum(card(nb) == 0),
             Components = n.comp.nb(nb)$nc,
             Morans_I = unname(mc$statistic),
             Perm_2.5 = unname(quantile(null_i, 0.025)),
             Perm_97.5 = unname(quantile(null_i, 0.975)))
}
# Fixed-route density, the Q1 basis; the last row uses the Q1 set
tracts$log_stop_density <- log10(tracts$fixed_per_sqmi + 1)
q1$log_q1_density <- log10(q1$fixed_per_sqmi)
moran_table <- rbind(
  moran_row("log10(fixed-route stops per sq mi + 1)", "log_stop_density"),
  moran_row("Low income, beyond 1/2 mi (%)", "lowi_la_half_pct"),
  moran_row("LILA, 1/2 mi (0/1)", "lila_half10"),
  moran_row("Housing units without vehicle (%)", "pct_hunv"),
  moran_row("log10(fixed-route stops per sq mi), Q1 set", "log_q1_density",
            q1))
moran_table$Weights <- "Queen contiguity, row-standardized; 999 permutations"
write_tab(moran_table, "table_morans_i.csv")
moran_table[, 1:7]

# A CAR model needs a connected graph or explicit handling of islands
nb_region <- poly2nb(tracts, queen = TRUE)
nb_q1 <- suppressWarnings(poly2nb(q1, queen = TRUE))
rbind(descriptive_set = c(no_neighbors = sum(card(nb_region) == 0),
                          components = n.comp.nb(nb_region)$nc),
      q1_set = c(sum(card(nb_q1) == 0), n.comp.nb(nb_q1)$nc))


# 12. Missing data ----

# Atlas NULL or undefined ratio, by tract set
missing_vars <- c(MedianFami = "Median family income",
                  PovertyRat = "Poverty rate",
                  lowi_la_half_pct = "Low income, beyond 1/2 mi (%)",
                  pop_la_half_pct = "Beyond 1/2 mi (%)",
                  pop_la_1_pct = "Beyond 1 mi (%)",
                  lapop10 = "Beyond 10 mi (count)",
                  pct_hunv = "Without vehicle (%)",
                  NUMGQTRS = "Group quarters residents")
pima_df <- st_drop_geometry(pima)
missing_table <- data.frame(
  Variable = missing_vars,
  Pima_n241 = vapply(names(missing_vars),
                     function(v) sum(is.na(pima_df[[v]])), 1L),
  Descriptive_set = vapply(names(missing_vars),
                           function(v) sum(is.na(tract_df[[v]])), 1L),
  Q1_set = vapply(names(missing_vars),
                  function(v) sum(is.na(q1_df[[v]])), 1L))
names(missing_table)[3:4] <- c(sprintf("Descriptive set (n = %d)",
                                       nrow(tract_df)),
                               sprintf("Q1 set (n = %d)", nrow(q1_df)))

# Stop fields have no NA, but blank strings are common
blank <- vapply(c("OnStreet", "AtStreet", "NodeAbbr", "Comments"),
                function(v) sum(trimws(stops[[v]]) == ""), 1L)
missing_table$Pima_denominator <- "241 tracts"
blank_rows <- data.frame(Variable = paste("Stop field blank:", names(blank)),
                         Pima_n241 = unname(blank), a = NA, b = NA,
                         d = sprintf("%d stops", nrow(stops)))
names(blank_rows) <- names(missing_table)
missing_table <- rbind(missing_table, blank_rows)
names(missing_table)[2] <- "Pima"
write_tab(missing_table, "table_missing.csv")
missing_table

cat("Wrote", length(list.files(fig_dir, "\\.png$")), "figures and",
    length(list.files(tab_dir, "\\.csv$")), "CSV tables.\n")
sessionInfo()
