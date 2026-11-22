# Replikasi analisis (R): baseline 1993-2022, anomali musiman Sep-Des, korelasi dengan Nino3.4 & DMI
# Paket: terra, dplyr, readr, lubridate, ggplot2
library(terra); library(dplyr); library(readr); library(lubridate); library(ggplot2)

nc  <- "F:/2026/JurnalUpwelling/copernicus/cmems_mod_glo_phy_my_0.083deg_P1M-m_1795333680696.nc"
box <- ext(120.0, 120.8, -6.3, -5.1)             # kotak penangkapan
vars <- c(SST="thetao", SSH="zos", Sal="so", MLD="mlotst")

box_series <- function(v){
  r <- rast(nc, subds=v)
  if (nlyr(r) == 0) stop("lapisan kosong")
  r <- r[[1:nlyr(r)]]
  tm <- time(r)
  m  <- global(crop(r, box), "mean", na.rm=TRUE)[,1]
  tibble(date=as.Date(tm), val=m)
}
ser <- bind_rows(lapply(names(vars), \(n) box_series(vars[[n]]) |> mutate(var=n)))
# catatan: bila file memiliki dimensi kedalaman, pilih lapisan permukaan sebelum rata-rata

seas <- ser |> filter(month(date) %in% 9:12) |>
  group_by(var, yr=year(date)) |> summarise(x=mean(val, na.rm=TRUE), .groups="drop")

# Indeks iklim (NOAA PSL): sesuaikan jalur/format berkas
dmi <- read_csv("1f8e0605-dmi.had.long.csv", skip=1, col_names=c("d","v"), show_col_types=FALSE) |>
  mutate(d=as.Date(d), v=ifelse(v < -999, NA, v))
dmi_s <- dmi |> filter(month(d) %in% 9:12) |> group_by(yr=year(d)) |> summarise(dmi=mean(v, na.rm=TRUE))

base <- 1993:2022
z <- seas |> group_by(var) |> group_modify(\(d,k){
  b  <- d |> filter(yr %in% base)
  fit <- lm(x ~ yr, b)                                  # tren dipasang pada baseline saja
  d$res <- d$x - predict(fit, newdata=d)                # diekstrapolasi ke 2023 & 2025
  d$z   <- d$res / sd(d$res[d$yr %in% base])
  d
}) |> ungroup()

# Korelasi baseline (n = 30)
cor_tab <- z |> filter(yr %in% base) |> left_join(dmi_s, by="yr") |>
  group_by(var) |> summarise(r_DMI=cor(res, dmi), p=cor.test(res, dmi)$p.value)
print(cor_tab)
print(z |> filter(yr %in% c(2023, 2025)) |> select(var, yr, z))

# Contoh gambar: z musiman per tahun
ggplot(z, aes(yr, z, colour=var)) + geom_line() + geom_vline(xintercept=c(2023,2025), lty=2) +
  labs(x="Tahun", y="Anomali (z, baseline 1993-2022)") + theme_bw()
ggsave("z_musiman.png", width=7, height=3.5, dpi=300)

# Raster bulanan: lihat baca_raster.R pada raster_bulanan.zip
