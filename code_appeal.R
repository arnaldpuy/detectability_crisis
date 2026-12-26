## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo = TRUE, dev = "pdf", cache = TRUE)


## ----preliminary, warning=FALSE, message=FALSE, results = "hide"--------------

sensobol::load_packages(c("data.table", "here", "terra", "ggplot2", "cowplot"))

source(here("functions", "filter_long_dt_by_crop_mask_aggregated.R"))

set.seed(123)

dt <- fread(here("datasets", "irrigated_areas_regridded",
                 "irrigated_areas_regridded_02.csv"))
dt[, resolution := "0.2deg"]
crop <- rast(here("irrigated_area_datasets", "GirrEO", "asap_mask_crop_v02.tif"))
dt <- filter_long_dt_by_crop_mask_aggregated(dt = dt, crop_native = crop,
                                             rule = "any")

wide <- dcast(dt, lon + lat + country + continent ~ dataset, value.var = "mha",
              fill = 0)

maps <- c("gaez_v4", "giam", "gmia", "gripc", "luh2", "meier",
          "mirca2000", "mirca_os", "nagaraj", "spam")
census <- c("gmia", "mirca2000", "mirca_os", "spam", "gaez_v4")
rs <- c("giam", "gripc")

A <- as.matrix(wide[, ..maps])
stopifnot(all(A >= 0))
P0 <- A > 0          # any irrigated area
P1 <- A > 500e-6     # 1% of the 0.2 deg cell (500 ha)

# Share (%) of the cells where >= 1 product reports irrigation in which the
# products split; "major": >= 2 products on each side.
split_pct <- function(P, cols) {
  np <- rowSums(P[, cols, drop = FALSE]); n <- length(cols); any <- np > 0
  c(contested = 100 * sum(any & np < n) / sum(any),
    major = 100 * sum(np >= 2 & (n - np) >= 2) / sum(any))
}


## ----remote_sensing-----------------------------------------------------------

west <- c("Germany", "United Kingdom", "Netherlands", "Belgium", "Czechia",
          "Poland")
sets <- list("All ten" = maps,
             "Without GIAM" = setdiff(maps, "giam"),
             "Without GIAM and GRIPC" = setdiff(maps, rs),
             "Census-based five" = census)
regions <- list(Global = rep(TRUE, nrow(wide)),
                Europe = wide$continent == "Europe",
                "Six W. European countries" = wide$country %in% west)

rs_dt <- rbindlist(lapply(names(regions), function(r) rbindlist(lapply(names(sets), function(s) {
  i <- regions[[r]]; a <- split_pct(P0[i, ], sets[[s]]); b <- split_pct(P1[i, ], sets[[s]])
  data.table(region = r, products = s, existential_tau0 = round(a["contested"], 1),
             contested_1pct = round(b["contested"], 1), major_1pct = round(b["major"], 1))
}))))
knitr::kable(rs_dt, caption = "Disagreement (\\%) after removing remote-sensing products.")


## ----west_europe--------------------------------------------------------------

w <- wide[country %in% west]
Pw0 <- as.matrix(w[, ..census]) > 0
Pw1 <- as.matrix(w[, ..census]) > 500e-6

round(colSums(w[, ..maps]) * 1e3)   # six-country totals, thousand ha

pair_overlap <- function(P) rbindlist(lapply(combn(census, 2, simplify = FALSE), function(p)
  data.table(pair = paste(p, collapse = "-"),
             jaccard = round(sum(P[, p[1]] & P[, p[2]]) / sum(P[, p[1]] | P[, p[2]]), 2))))
pair_overlap(Pw0)[order(jaccard)]
pair_overlap(Pw1)[order(jaccard)]

we_dt <- rbindlist(lapply(list("Any irrigated area" = Pw0, "Above 500 ha" = Pw1), function(P) {
  np <- rowSums(P); np <- np[np > 0]
  data.table(cells = length(np), all_five_pct = round(100 * mean(np == 5), 1),
             only_one_pct = round(100 * mean(np == 1), 1))
}), idcol = "presence")
knitr::kable(we_dt, caption = "Agreement among the five census-based products in the six countries.")


## ----west_europe_map, fig.height=2.6, fig.width=3.6, warning=FALSE, message=FALSE----

library(sf); library(rnaturalearth)
borders <- ne_countries(scale = "medium", returnclass = "sf")
borders <- borders[borders$admin %in% c(west, "Czech Republic"), ]

map_dt <- w[, .(lon, lat, census_k = rowSums(Pw1))][census_k > 0]
map_dt[, class := factor(ifelse(census_k == 5, "5 of 5 (agree)", paste(census_k, "of 5")),
                         levels = c(paste(1:4, "of 5"), "5 of 5 (agree)"))]

ggplot() +
  geom_tile(data = map_dt, aes(lon, lat, fill = class), width = 0.2, height = 0.2) +
  geom_sf(data = borders, fill = NA, colour = "grey30", linewidth = 0.2) +
  coord_sf(xlim = c(-6, 24.5), ylim = c(47.3, 57.1), expand = FALSE) +
  scale_fill_manual(values = c("#7F0000", "#D7301F", "#FC8D59", "#FDCC8A", "grey75"),
                    drop = FALSE, name = "Census-based datasets\nreporting > 500 ha") +
  theme_bw() +
  theme(panel.grid = element_blank(), axis.text = element_blank(),
        axis.ticks = element_blank(), axis.title = element_blank(),
        legend.text = element_text(size = 6), legend.title = element_text(size = 6.5),
        legend.key.size = unit(0.3, "cm"))


## ----subsets------------------------------------------------------------------

subsets <- unlist(lapply(2:10, function(k) combn(maps, k, simplify = FALSE)),
                  recursive = FALSE)

sub_dt <- rbindlist(lapply(subsets, function(cc) {
  a <- split_pct(P0, cc); b <- split_pct(P1, cc)
  data.table(k = length(cc), subset = paste(cc, collapse = "+"),
             existential_tau0 = a["contested"], contested_1pct = b["contested"],
             major_1pct = b["major"])
}))

nrow(sub_dt)

sub_dt[, .(n = .N,
           exist_tau0_min = round(min(existential_tau0), 1),
           exist_tau0_median = round(median(existential_tau0), 1),
           contested_1pct_min = round(min(contested_1pct), 1),
           contested_1pct_median = round(median(contested_1pct), 1),
           major_1pct_min = round(min(major_1pct), 1)), k]

sub_dt[, .SD[which.min(contested_1pct)], k][
  , .(k, subset, contested_1pct = round(contested_1pct, 1))]

sub_dt[contested_1pct < 20, .(subset, contested_1pct = round(contested_1pct, 1))]


## ----weights------------------------------------------------------------------

n_draws <- 2000
Q <- P1[rowSums(P1) > 0, ] * 1
W <- matrix(rgamma(n_draws * length(maps), shape = 1), nrow = length(maps))
W <- sweep(W, 2, colSums(W), "/")   # Dirichlet(1): uniform over all weightings

irrigated <- (Q %*% W) >= 0.5        # weighted support >= one half
p_irr <- rowMeans(irrigated)
n_irr <- colSums(irrigated)

w_dt <- data.table(
  quantity = c("Cells where any product > 500 ha",
               "Irrigated cells, minimum across weightings",
               "Irrigated cells, median across weightings",
               "Irrigated cells, maximum across weightings",
               "Max / min",
               "% cells whose class depends on the weights",
               "% cells irrigated under 5-95% of weightings",
               "% cells irrigated under 25-75% of weightings"),
  value = c(nrow(Q), min(n_irr), median(n_irr), max(n_irr),
            round(max(n_irr) / min(n_irr), 2),
            round(100 * mean(p_irr > 0 & p_irr < 1), 1),
            round(100 * mean(p_irr >= 0.05 & p_irr <= 0.95), 1),
            round(100 * mean(p_irr >= 0.25 & p_irr <= 0.75), 1)))
knitr::kable(w_dt)


## ----equal_footing_plot, fig.height=2.3, fig.width=5.5------------------------

theme_ap <- theme_bw() +
  theme(panel.grid = element_blank(), axis.text = element_text(size = 7),
        axis.title = element_text(size = 7.3))

pa <- ggplot(sub_dt, aes(factor(k), contested_1pct / 100)) +
  geom_jitter(width = 0.2, size = 0.4, alpha = 0.4, colour = "grey40") +
  stat_summary(fun = min, geom = "point", colour = "#B2182B", size = 1.6) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Nº of datasets in the subset", y = "Fraction of disagreeing cells") +
  theme_ap

pb <- ggplot(data.table(n_irr = n_irr), aes(n_irr / 1e3)) +
  geom_histogram(bins = 40, fill = "grey40", colour = NA) +
  geom_vline(xintercept = sum(rowSums(Q) >= 5) / 1e3, colour = "#B2182B",
             linetype = 2) +
  labs(x = "Cells classified as irrigated (thousands)", y = "Weightings") +
  theme_ap

plot_grid(pa, pb, ncol = 2, labels = "auto", label_size = 9)


## ----session_information------------------------------------------------------
sessionInfo()

