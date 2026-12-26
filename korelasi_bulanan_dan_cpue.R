# R replication (base R only) of the calendar-month correlations (Table 2), partial correlations,
# detrended calendar-month anomalies (Equation 4, Table 4) and the nominal CPUE comparison
# (kg per georeferenced purse-seine set; all months and October-December).
# Usage: Rscript korelasi_bulanan_dan_cpue.R DATA_DIR
# DATA_DIR: klim_dmi_psl.csv (written by revision_analyses.py), dmi.had.long.csv,
#           tangkapan_2023_trip.csv, tangkapan_2025_setting.csv
args <- commandArgs(trailingOnly = TRUE)
dir  <- if (length(args)) args[1] else "."
kf   <- file.path(dir, c("klim_dmi_psl.csv", "Claude outputs/klimatologi_bulanan_1993_2025.csv"))
k    <- read.csv(kf[file.exists(kf)][1])
dmi  <- read.csv(file.path(dir, "dmi.had.long.csv")); names(dmi) <- c("d", "v")
dmi$d <- as.Date(dmi$d)
key  <- function(y, m) sprintf("%d-%02d", as.integer(y), as.integer(m))
k$dmi_psl <- dmi$v[match(key(k$year, k$month), format(dmi$d, "%Y-%m"))]   # PSL version of the DMI

vars <- c(SSH = "zos", SST = "thetao", Salinity = "so", MLD = "mlotst", Speed = "spd")
base <- 1993:2022
seas <- aggregate(k[k$month >= 9, c(vars, "nino34_psl", "dmi_psl")],
                  list(year = k$year[k$month >= 9]), mean)
B    <- seas[seas$year %in% base, ]
detr <- function(x, yr) residuals(lm(x ~ yr))

# Table 2: detrended calendar-month values vs Sep-Dec mean of the index
tab2 <- do.call(rbind, lapply(names(vars), function(n) do.call(rbind, lapply(9:12, function(m) {
  s <- k[k$month == m & k$year %in% base, ]; r <- detr(s[[vars[n]]], s$year)
  a <- cor.test(r, B$nino34_psl); d <- cor.test(r, B$dmi_psl)
  data.frame(var = n, month = m, r_nino = a$estimate, p_nino = a$p.value,
             r_dmi = d$estimate, p_dmi = d$p.value, row.names = NULL)
}))))
cat("== Table 2\n"); print(format(tab2, digits = 2))

# Seasonal partial correlations (one index, the other held constant; df = 27)
pcor <- function(x, y, z) {
  r <- cor(residuals(lm(x ~ z)), residuals(lm(y ~ z)))
  c(r = r, p = 2 * pt(-abs(r * sqrt(27 / (1 - r^2))), 27))
}
cat("== Partial correlations\n")
for (n in c("SSH", "SST")) {
  r <- detr(B[[vars[n]]], B$year)
  print(round(rbind(nino_given_dmi = pcor(r, B$nino34_psl, B$dmi_psl),
                    dmi_given_nino = pcor(r, B$dmi_psl, B$nino34_psl)), 3)); cat("  ^", n, "\n")
}

# Table 4: monthly z (trend of each calendar month fitted on 1993-2022)
zmon <- function(v, m, y) {
  s <- k[k$month == m, c("year", v)]; names(s)[2] <- "x"
  f <- lm(x ~ year, s[s$year %in% base, ])
  (s$x[s$year == y] - predict(f, data.frame(year = y))) / sd(residuals(f))
}
cat("== Table 4 (2023 / 2025)\n")
for (n in names(vars)) cat(sprintf("%-9s", n), sapply(9:12, function(m)
  sprintf("%+.2f / %+.2f", zmon(vars[n], m, 2023), zmon(vars[n], m, 2025))), "\n")

# CPUE per set: all months and October-December
rd <- function(f) read.csv(file.path(dir, f), fileEncoding = "UTF-8-BOM")
a <- rd("tangkapan_2023_trip.csv"); b <- rd("tangkapan_2025_setting.csv")
s23 <- data.frame(mo = as.integer(substr(a$date, 6, 7)), small = a$kembung_kg + a$layang_kg, skj = a$cakalang_kg)
b$small <- ifelse(b$group == "pelagis_kecil", b$total_kg_calc, 0)
b$skj   <- ifelse(grepl("Cakalang", b$species), b$total_kg_calc, 0)
b$mo    <- as.integer(substr(b$date, 6, 7))
s25 <- aggregate(cbind(small, skj) ~ trip + setting + mo, b, sum)
cat("== Nominal CPUE (kg per set)\n")
for (mm in list(9:12, 10:12)) for (g in c("small", "skj")) {
  x <- s23[s23$mo %in% mm, g]; y <- s25[s25$mo %in% mm, g]
  p <- suppressWarnings(wilcox.test(x, y)$p.value)
  cat(sprintf("months %d-12 %-5s 2023 %.1f (n=%d) | 2025 %.1f (n=%d) | p=%.3g\n",
              mm[1], g, mean(x), length(x), mean(y), length(y), p))
}
