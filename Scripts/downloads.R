# PURPOSE: Download all input data for the Reddening project
# Author: Mike Litzow
#
# Sections:
#   1. ERA5 SST        — 1950-2025, monthly, North Pacific (ecmwfr / CDS)
#   2. ERA5 SLP        — 1950-2025, monthly, North Pacific (ecmwfr / CDS)
#   3. ORAS5 MLD       — 1958-2025, monthly, North Pacific (cdsapi / CDS)
#   4. 2026 update     — Jan-Mar 2026 for ERA5 SST and SLP; appended to existing files
#                        ORAS5 MLD 2026 months appended via CDO
#   5. ERA5 SST LMEs   — Jan 1950-Mar 2026, monthly, boreal LMEs (40-84N, 0.5 deg)
#   6. CMIP6 SST       — historical+SSP2-4.5 and piControl, 20 models, from
#                        github.com/mikelitzow/CMIP6-attribution
#   7. ERA5 SST global — Jan 1950-Mar 2026, monthly, 60S-65N (two files), 0.25 deg
#   8. MOM6 NEP hindcast — CEFI MOM6-SIS2-COBALT NEP10k, SST, MLD, heat fluxes, monthly,
#                        Jan 1993-Dec 2025 (NOAA public S3 bucket)
#   9. ADF&G salmon catch — commercial catch by management area and species,
#                        1950-2025, from three ADF&G-derived sources (KNB, ADF&G)
#  10. ORAS5 MLD 1993-2025 — monthly, North Pacific crop, via ecmwfr (no CDO or
#                        Python), for the obs vs MOM6 comparison (analysis.R Section 32)
#  11. ERA5 surface fields — Jan 1950-Mar 2026, monthly, North Pacific: turbulent and
#                        radiative heat fluxes, 2 m air temperature and dew point,
#                        10 m wind speed, sea-ice cover (analysis.R Sections 34-35)
#  12. ERA5 6-hourly 10 m wind — Nov-Mar 1993-2025, GOA/EBS box, 0.5 deg; kept only as
#                        monthly mean and within-month SD of wind speed (Section 34)
#  13. CESM1 control runs — slab-ocean and fully coupled pre-industrial controls
#                        (CESM1 Large Ensemble), monthly SLP, surface temperature, sea
#                        ice and turbulent fluxes, cropped on the server (Section 36)
#  14. ERA5 from NCAR GDEX — the fields of Sections 11-12 for 1979-2025 over the GOA/EBS
#                        box, from NCAR's copy of ERA5 (no CDS queue)
#  15. MOM6 NEP bottom pH — bottom H+ and bottom temperature from the NEP10k hindcast,
#                        the model's static bathymetry, and NOAA CPC's ONI (El Nino side
#                        question, analysis.R Section 41)
#  16. ORAS5 SSH 1958-2026 — monthly sea surface height, 21S-67N, 109-291E, averaged to
#                        1-deg boxes, one CDS request per year via ecmwfr (SST+SSH LIM,
#                        analysis.R Section 42D)
#  17. von Salzen et al. (2025) observations — MODIS droplet number, MISR AOD,
#                        MODIS cloud fraction and droplet size, CERES TOA SW cloud
#                        radiative effect, HadCRUT5; monthly 2003-2022 on a T63
#                        grid, from Zenodo (no login; analysis.R Section 43)
#  18. CERES EBAF Ed4.2.1 — monthly 1-deg surface and TOA shortwave and cloud
#                        area, Mar 2000 on, cropped to 45-70N, 180-240E; needs a
#                        NASA Earthdata login in ~/.netrc (analysis.R Section 43)
#  19. ERA5 700 hPa      — monthly temperature and vertical velocity, 1979-2025,
#                        45-66N, 180-240E, one CDS request (H2 cloud test, analysis.R
#                        Section 45: inversion strength and subsidence)
#  20. CLARA-A3 clouds   — AVHRR monthly cloud fraction, 1979-2025, 45-66N, 180-240E,
#                        from the CDS; the account must accept the dataset licence first
#                        (long record for analysis.R Section 45)
#
# Prerequisites:
#   install.packages("ecmwfr")
#   pip install cdsapi   (in .venv)
#   brew install cdo
#   Create ~/.cdsapirc with your CDS API key.
#   Run wf_set_key() once to store your CDS credentials in the macOS Keychain.
#
# Skip logic:
#   Each section checks whether its output file already exists and skips the
#   download if so. Delete the relevant output file to force a re-download.

library(ecmwfr)

cdo     <- "/usr/local/bin/cdo"
py_path <- "/Users/MikeLitzow/Documents/github/Reddening/.venv/bin/python"

if (!file.exists(path.expand("~/.cdsapirc"))) {
  stop("~/.cdsapirc not found. Create it with your CDS API key.")
}

options(ecmwfr.sleep = 120)   # 120s between CDS status checks

# ============================================================
# SECTION 1: ERA5 SST 1950-2025
# ============================================================
sst.file <- "./Data/era5_sst_NP_1950_2025.nc"

if (file.exists(sst.file)) {
  message("ERA5 SST 1950-2025 already exists — skipping.")
} else {
  message("Downloading ERA5 SST 1950-2025...")
  wf_request(
    request = list(
      dataset_short_name = "reanalysis-era5-single-levels-monthly-means",
      product_type       = "monthly_averaged_reanalysis",
      variable           = "sea_surface_temperature",
      year               = as.character(1950:2025),
      month              = sprintf("%02d", 1:12),
      time               = "00:00",
      area               = c(66, 110, 20, -110),   # N, W, S, E (250E = -110W)
      data_format        = "netcdf",
      download_format    = "unarchived",
      target             = "era5_sst_NP_1950_2025.nc"
    ),
    transfer = TRUE,
    path     = "./Data"
  )
  message("Done: ", sst.file)
}

# ============================================================
# SECTION 2: ERA5 SLP 1950-2025
# ============================================================
slp.file <- "./Data/era5_slp_NP_1950_2025.nc"

if (file.exists(slp.file)) {
  message("ERA5 SLP 1950-2025 already exists — skipping.")
} else {
  message("Downloading ERA5 SLP 1950-2025...")
  wf_request(
    request = list(
      dataset_short_name = "reanalysis-era5-single-levels-monthly-means",
      product_type       = "monthly_averaged_reanalysis",
      variable           = "mean_sea_level_pressure",
      year               = as.character(1950:2025),
      month              = sprintf("%02d", 1:12),
      time               = "00:00",
      area               = c(70, 120, 20, -110),   # N, W, S, E (250E = -110W)
      data_format        = "netcdf",
      download_format    = "unarchived",
      target             = "era5_slp_NP_1950_2025.nc"
    ),
    transfer = TRUE,
    path     = "./Data"
  )
  message("Done: ", slp.file)
}

# ============================================================
# SECTION 3: ORAS5 MLD 1958-2025
# ============================================================
mld.file <- "./Data/oras5_mld_NP_1958_2025.nc"

if (file.exists(mld.file)) {
  message("ORAS5 MLD 1958-2025 already exists — skipping.")
} else {
  message("Downloading ORAS5 MLD 1958-2025 via Python/cdsapi...")

  py_script_mld <- sprintf('
import cdsapi, os, zipfile, subprocess, glob
from pathlib import Path

tmp_dir = Path("./Data/tmp_oras5")
tmp_dir.mkdir(parents=True, exist_ok=True)

cdo = "%s"
c = cdsapi.Client()

LAT_CROP = "sellonlatbox,-180,180,20,66"

nc_files = []

for year in range(1958, 2026):
    nc_file = tmp_dir / f"oras5_mld_NP_{year}.nc"
    if nc_file.exists():
        print(f"{year}: already done, skipping.")
        nc_files.append(str(nc_file))
        continue

    product_type = "consolidated" if year <= 2014 else "operational"
    zip_file = tmp_dir / f"oras5_mld_{year}.zip"

    if not zip_file.exists():
        print(f"{year}: downloading...")
        c.retrieve(
            "reanalysis-oras5",
            {
                "product_type": [product_type],
                "vertical_resolution": "single_level",
                "variable": "mixed_layer_depth_0_03",
                "year":  [str(year)],
                "month": [f"{m:02d}" for m in range(1, 13)],
            },
            str(zip_file)
        )

    print(f"{year}: unzipping...")
    with zipfile.ZipFile(zip_file, "r") as z:
        z.extractall(tmp_dir)
    monthly_files = sorted(glob.glob(str(tmp_dir / f"*_{year}??_*.nc")))
    if not monthly_files:
        raise RuntimeError(f"No NC files found after unzipping {zip_file}")

    merged_glo = str(tmp_dir / f"tmp_global_{year}.nc")
    subprocess.run([cdo, "mergetime"] + monthly_files + [merged_glo], check=True)
    subprocess.run([cdo, LAT_CROP, merged_glo, str(nc_file)], check=True)

    for f in monthly_files + [merged_glo]:
        os.remove(f)
    nc_files.append(str(nc_file))
    print(f"{year}: done.")

print("Merging all years...")
out = "./Data/oras5_mld_NP_1958_2025.nc"
subprocess.run([cdo, "cat"] + nc_files + [out], check=True)
print(f"Done: {out}")
', cdo)

  py_file <- tempfile(fileext = ".py")
  writeLines(py_script_mld, py_file)
  system(paste(py_path, py_file))
  message("Done: ", mld.file)
}

# ============================================================
# SECTION 4: 2026 UPDATE — Jan-Mar 2026
# ============================================================
# Downloads Jan-Mar 2026 for ERA5 SST and SLP as separate files,
# then appends them to the existing 1950-2025 files using CDO mergetime.
# Also downloads Jan-Feb 2026 ORAS5 MLD (Mar 2026 may not yet be available)
# and appends to the existing MLD file.
#
# Output files (overwrite existing):
#   ./Data/era5_sst_NP_1950_2026.nc
#   ./Data/era5_slp_NP_1950_2026.nc
#   ./Data/oras5_mld_NP_1958_2026.nc
#
# Skip logic: if the 2026 output file already exists, skip that variable.

# ---- ERA5 SST 2026 ----
sst.2026.dl   <- "./Data/era5_sst_NP_2026_update.nc"
sst.2026.out  <- "./Data/era5_sst_NP_1950_2026.nc"

if (file.exists(sst.2026.out)) {
  message("ERA5 SST 2026 update already exists — skipping.")
} else {
  message("Downloading ERA5 SST Jan-Mar 2026...")
  wf_request(
    request = list(
      dataset_short_name = "reanalysis-era5-single-levels-monthly-means",
      product_type       = "monthly_averaged_reanalysis",
      variable           = "sea_surface_temperature",
      year               = "2026",
      month              = c("01", "02", "03"),
      time               = "00:00",
      area               = c(66, 110, 20, -110),
      data_format        = "netcdf",
      download_format    = "unarchived",
      target             = "era5_sst_NP_2026_update.nc"
    ),
    transfer = TRUE,
    path     = "./Data"
  )
  message("Appending ERA5 SST 2026 to existing file via CDO...")
  system(paste(cdo, "mergetime", sst.file, sst.2026.dl, sst.2026.out))
  message("Done: ", sst.2026.out)
}

# ---- ERA5 SLP 2026 ----
slp.2026.dl   <- "./Data/era5_slp_NP_2026_update.nc"
slp.2026.out  <- "./Data/era5_slp_NP_1950_2026.nc"

if (file.exists(slp.2026.out)) {
  message("ERA5 SLP 2026 update already exists — skipping.")
} else {
  message("Downloading ERA5 SLP Jan-Mar 2026...")
  wf_request(
    request = list(
      dataset_short_name = "reanalysis-era5-single-levels-monthly-means",
      product_type       = "monthly_averaged_reanalysis",
      variable           = "mean_sea_level_pressure",
      year               = "2026",
      month              = c("01", "02", "03"),
      time               = "00:00",
      area               = c(70, 120, 20, -110),
      data_format        = "netcdf",
      download_format    = "unarchived",
      target             = "era5_slp_NP_2026_update.nc"
    ),
    transfer = TRUE,
    path     = "./Data"
  )
  message("Appending ERA5 SLP 2026 to existing file via CDO...")
  system(paste(cdo, "mergetime", slp.file, slp.2026.dl, slp.2026.out))
  message("Done: ", slp.2026.out)
}

# ---- ORAS5 MLD 2026 ----
# CDS delivers as ZIP of monthly NetCDF files; download Jan-Mar 2026 only.
# Note: 2026 is "operational" product type.
mld.2026.out <- "./Data/oras5_mld_NP_1958_2026.nc"

if (file.exists(mld.2026.out)) {
  message("ORAS5 MLD 2026 update already exists — skipping.")
} else {
  message("Downloading ORAS5 MLD Jan-Mar 2026 via Python/cdsapi...")

  py_script_mld2026 <- sprintf('
import cdsapi, os, zipfile, subprocess, glob
from pathlib import Path

tmp_dir = Path("./Data/tmp_oras5")
tmp_dir.mkdir(parents=True, exist_ok=True)

cdo = "%s"
c = cdsapi.Client()

LAT_CROP = "sellonlatbox,-180,180,20,66"

# Download Jan-Mar 2026 as a single ZIP
year = 2026
months_2026 = ["01", "02", "03"]
zip_file = tmp_dir / "oras5_mld_2026_update.zip"
nc_file  = tmp_dir / "oras5_mld_NP_2026_update.nc"

if not nc_file.exists():
    if not zip_file.exists():
        print("Downloading ORAS5 MLD Jan-Mar 2026...")
        c.retrieve(
            "reanalysis-oras5",
            {
                "product_type": ["operational"],
                "vertical_resolution": "single_level",
                "variable": "mixed_layer_depth_0_03",
                "year":  [str(year)],
                "month": months_2026,
            },
            str(zip_file)
        )

    print("Unzipping...")
    with zipfile.ZipFile(zip_file, "r") as z:
        z.extractall(tmp_dir)
    monthly_files = sorted(glob.glob(str(tmp_dir / f"*_{year}??_*.nc")))
    if not monthly_files:
        raise RuntimeError(f"No NC files found after unzipping {zip_file}")

    merged_glo = str(tmp_dir / "tmp_global_2026_update.nc")
    subprocess.run([cdo, "mergetime"] + monthly_files + [merged_glo], check=True)
    subprocess.run([cdo, LAT_CROP, merged_glo, str(nc_file)], check=True)

    for f in monthly_files + [merged_glo]:
        os.remove(f)
    print(f"Done: {nc_file}")
else:
    print("ORAS5 2026 update file already processed, skipping download.")

# Append to existing 1958-2025 file
existing = "./Data/oras5_mld_NP_1958_2025.nc"
out      = "./Data/oras5_mld_NP_1958_2026.nc"
print("Merging 2026 update with existing MLD file...")
subprocess.run([cdo, "mergetime", existing, str(nc_file), out], check=True)
print(f"Done: {out}")
', cdo)

  py_file2 <- tempfile(fileext = ".py")
  writeLines(py_script_mld2026, py_file2)
  system(paste(py_path, py_file2))
  message("Done: ", mld.2026.out)
}

# ============================================================
# SECTION 5: ERA5 SST 1950-2026 — BOREAL LMEs (0.5 deg)
# ============================================================
# SST for the boreal LME comparison (ERA5_processing_LMEs.R,
# calculate.ar1.sd.LME.R). The LMEs compared with the EBS and GOA span
# 40.8-83N at all longitudes, well outside the North Pacific domain above,
# so this is a separate request:
#   - area 40-84N, 180W-179.5E (the east edge stops at 179.5 so the
#     dateline column is not returned twice)
#   - regridded by CDS to 0.5 deg with the `grid` key (native is 0.25 deg)
#   - Jan 1950 - Mar 2026, the same months as era5_sst_NP_1950_2026.nc
# Downloaded in two pieces, then joined here in R (ncdf4) rather than CDO.
# Needs only library(ecmwfr) and a key stored with wf_set_key() -- no CDO,
# Python or ~/.cdsapirc -- so this section can be run on its own.
#
# Output: ./Data/era5_sst_LME_1950_2026.nc (sst in K, NaN over land;
#         dims longitude, latitude, valid_time as in the NP SST file)
#
# Skip logic: skips entirely if the joined file exists; otherwise skips
# whichever piece has already been downloaded.

lme.sst.dl   <- "./Data/era5_sst_LME_1950_2025.nc"
lme.sst.2026 <- "./Data/era5_sst_LME_2026_update.nc"
lme.sst.out  <- "./Data/era5_sst_LME_1950_2026.nc"

if (file.exists(lme.sst.out)) {
  message("ERA5 SST for boreal LMEs already exists — skipping.")
} else {
  if (!file.exists(lme.sst.dl)) {
    message("Downloading ERA5 SST 1950-2025 for boreal LMEs (0.5 deg)...")
    wf_request(
      request = list(
        dataset_short_name = "reanalysis-era5-single-levels-monthly-means",
        product_type       = "monthly_averaged_reanalysis",
        variable           = "sea_surface_temperature",
        year               = as.character(1950:2025),
        month              = sprintf("%02d", 1:12),
        time               = "00:00",
        area               = c(84, -180, 40, 179.5),   # N, W, S, E
        grid               = c("0.5", "0.5"),
        data_format        = "netcdf",
        download_format    = "unarchived",
        target             = "era5_sst_LME_1950_2025.nc"
      ),
      transfer = TRUE,
      path     = "./Data",
      time_out = 4 * 3600   # default is 1 h; allow for a long CDS queue
    )
  }

  if (!file.exists(lme.sst.2026)) {
    message("Downloading ERA5 SST Jan-Mar 2026 for boreal LMEs (0.5 deg)...")
    wf_request(
      request = list(
        dataset_short_name = "reanalysis-era5-single-levels-monthly-means",
        product_type       = "monthly_averaged_reanalysis",
        variable           = "sea_surface_temperature",
        year               = "2026",
        month              = c("01", "02", "03"),
        time               = "00:00",
        area               = c(84, -180, 40, 179.5),
        grid               = c("0.5", "0.5"),
        data_format        = "netcdf",
        download_format    = "unarchived",
        target             = "era5_sst_LME_2026_update.nc"
      ),
      transfer = TRUE,
      path     = "./Data",
      time_out = 4 * 3600
    )
  }

  if (!all(file.exists(c(lme.sst.dl, lme.sst.2026)))) {
    stop("LME SST download incomplete (the CDS job may still be queued). ",
         "Rerun this section; finished pieces are skipped.")
  }

  # ---- Join the two pieces ----
  message("Joining 1950-2025 and Jan-Mar 2026 LME SST...")
  nc.a <- ncdf4::nc_open(lme.sst.dl)
  nc.b <- ncdf4::nc_open(lme.sst.2026)

  # as.vector() drops the 1-d array dim that ncvar_get() attaches, which
  # would otherwise make the all.equal() spacing check below always fail
  lon <- as.vector(ncdf4::ncvar_get(nc.a, "longitude"))
  lat <- as.vector(ncdf4::ncvar_get(nc.a, "latitude"))
  if (!identical(lon, as.vector(ncdf4::ncvar_get(nc.b, "longitude"))) ||
      !identical(lat, as.vector(ncdf4::ncvar_get(nc.b, "latitude")))) {
    stop("The 1950-2025 and 2026 LME SST files are on different grids.")
  }
  if (!isTRUE(all.equal(abs(diff(lat)), rep(0.5, length(lat) - 1)))) {
    warning("LME SST grid spacing is not 0.5 deg; CDS may have ignored the grid key.")
  }

  # Months must run on without gaps or overlap across the two pieces
  t.a   <- ncdf4::ncvar_get(nc.a, "valid_time")
  t.all <- c(t.a, ncdf4::ncvar_get(nc.b, "valid_time"))
  dates <- as.Date(as.POSIXct(t.all, origin = "1970-01-01", tz = "UTC"))
  if (any(diff(12 * as.integer(format(dates, "%Y")) +
               as.integer(format(dates, "%m"))) != 1)) {
    stop("LME SST months have gaps or overlaps across the two pieces.")
  }

  keep <- !duplicated(lon %% 360)   # drop a repeated dateline column, if any

  # Write under a temporary name so an interrupted join is not mistaken
  # for a finished file by the skip logic
  tmp.out <- paste0(lme.sst.out, ".part")
  dim.lon <- ncdf4::ncdim_def("longitude", "degrees_east", lon[keep])
  dim.lat <- ncdf4::ncdim_def("latitude", "degrees_north", lat)
  dim.t   <- ncdf4::ncdim_def("valid_time", "seconds since 1970-01-01", t.all,
                              calendar = "proleptic_gregorian")
  var.sst <- ncdf4::ncvar_def("sst", "K", list(dim.lon, dim.lat, dim.t),
                              missval = NaN, longname = "Sea surface temperature",
                              prec = "float", compression = 4,
                              chunksizes = c(sum(keep), length(lat), 1))
  nc.out <- ncdf4::nc_create(tmp.out, var.sst, force_v4 = TRUE)
  ncdf4::ncvar_put(nc.out, var.sst,
                   ncdf4::ncvar_get(nc.a, "sst", collapse_degen = FALSE)[keep, , , drop = FALSE],
                   start = c(1, 1, 1),
                   count = c(sum(keep), length(lat), length(t.a)))
  ncdf4::ncvar_put(nc.out, var.sst,
                   ncdf4::ncvar_get(nc.b, "sst", collapse_degen = FALSE)[keep, , , drop = FALSE],
                   start = c(1, 1, length(t.a) + 1),
                   count = c(sum(keep), length(lat), length(t.all) - length(t.a)))
  ncdf4::ncatt_put(nc.out, 0, "source",
                   paste("ERA5 monthly means regridded to 0.5 deg by CDS; joined from",
                         basename(lme.sst.dl), "and", basename(lme.sst.2026)))
  ncdf4::nc_close(nc.out)
  ncdf4::nc_close(nc.a)
  ncdf4::nc_close(nc.b)
  file.rename(tmp.out, lme.sst.out)

  message("Done: ", lme.sst.out, " (", length(t.all), " months, ",
          format(dates[1], "%b %Y"), " - ", format(dates[length(dates)], "%b %Y"), ")")
}

# ============================================================
# SECTION 6: CMIP6 SST — github.com/mikelitzow/CMIP6-attribution
# ============================================================
# Monthly SST (tos), regridded to 1 deg over the North Pacific
# (109.5-250.5E, 10.5-66.5N), 250 years per run:
#   - ssp245/<model>_245.nc : historical + SSP2-4.5, 1850-2099
#   - ssp585/<model>.nc     : piControl and historical + SSP5-8.5. Only the
#                             piControl experiment is used, as the matching
#                             preindustrial run for each SSP2-4.5 model.
# Only the 20 models with SSP2-4.5 runs are downloaded (~1.6 GB), plus the
# region-specific model weights. Plain HTTPS; no CDS key needed, so this
# section can be run on its own.
#
# Output: ./Data/CMIP6/ssp245/*.nc, ./Data/CMIP6/ssp585/*.nc,
#         ./Data/CMIP6/normalized_CMIP6_weights.csv
# Skip logic: each file is skipped if already present.

cmip6.repo   <- "https://raw.githubusercontent.com/mikelitzow/CMIP6-attribution/master/CMIP6"
cmip6.models <- c("ACCESS-CM2", "ACCESS-ESM1-5", "BCC-CSM2-MR", "CAMS-CSM1-0",
                  "CanESM5-CanOE", "CanESM5", "CESM2-WACCM", "CESM2", "CIESM",
                  "CMCC-CM2-SR5", "CMCC-ESM2", "GISS-E2-1-G", "HadGEM3-GC31-LL",
                  "INM-CM4-8", "INM-CM5-0", "MIROC-ES2L", "MIROC6",
                  "NorESM2-LM", "NorESM2-MM", "UKESM1-0-LL")

options(timeout = max(1800, getOption("timeout")))   # files are 25-56 MB
for (sub in c("ssp245", "ssp585"))
  dir.create(file.path("./Data/CMIP6", sub), recursive = TRUE, showWarnings = FALSE)

cmip6.files <- c(
  "summaries/normalized_CMIP6_weights.csv",
  paste0("CMIP6_outputs/1850-2099_runs/ssp245/", cmip6.models, "_245.nc"),
  paste0("CMIP6_outputs/1850-2099_runs/ssp585/", cmip6.models, ".nc"))

for (f in cmip6.files) {
  dest <- file.path("./Data/CMIP6", sub("^CMIP6_outputs/1850-2099_runs/|^summaries/", "", f))
  if (file.exists(dest)) next
  message("Downloading ", basename(dest), " ...")
  # Download under a temporary name so an interrupted file is not skipped later
  download.file(paste(cmip6.repo, f, sep = "/"), paste0(dest, ".part"),
                mode = "wb", quiet = TRUE)
  file.rename(paste0(dest, ".part"), dest)
}
message("CMIP6 files present: ",
        length(list.files("./Data/CMIP6", pattern = "\\.nc$", recursive = TRUE)), " .nc")

# ============================================================
# SECTION 7: ERA5 SST 1950-2026 — GLOBAL 60S-60N, plus 60-65N (0.25 deg)
# ============================================================
# SST for a global comparison of winter SST AR(1) with the GOA and EBS: the
# same dataset, native 0.25-deg grid and months as era5_sst_NP_1950_2026.nc,
# at all longitudes. All 12 months are kept, so winter can be defined per
# hemisphere (Nov-Mar in the north, May-Sep in the south). Two domains:
#   - 60S-60N, the original request (~0.75 GB)
#   - 60.25-65N, added so the Northern Hemisphere maps reach 65N and cover
#     the whole EBS polygon (~30 MB)
# The east edge stops one cell short of 180E so the dateline column is not
# returned twice. Each domain comes in two pieces (1950-2025, Jan-Mar 2026),
# joined here in R (ncdf4) rather than CDO, as in Section 5.
# Needs only library(ecmwfr) and a key stored with wf_set_key() -- no CDO,
# Python or ~/.cdsapirc -- so this section can be run on its own.
#
# Output: ./Data/era5_sst_global60_1950_2026.nc and
#         ./Data/era5_sst_6065N_1950_2026.nc (sst in K, NaN over land;
#         dims longitude, latitude, valid_time as in the NP SST file)
#
# Skip logic: a domain is skipped if its joined file exists; otherwise
# whichever piece has already been downloaded is skipped.

era5_sst_domain <- function(area, stem, label) {
  dl   <- sprintf("./Data/era5_sst_%s_1950_2025.nc", stem)
  upd  <- sprintf("./Data/era5_sst_%s_2026_update.nc", stem)
  out  <- sprintf("./Data/era5_sst_%s_1950_2026.nc", stem)
  if (file.exists(out)) {
    message("ERA5 SST ", label, " already exists — skipping.")
    return(invisible(out))
  }
  request <- function(years, months, target, hours) {
    message("Downloading ERA5 SST ", label, ", ", years[1],
            if (length(years) > 1) paste0("-", tail(years, 1)), " (0.25 deg)...")
    wf_request(
      request = list(
        dataset_short_name = "reanalysis-era5-single-levels-monthly-means",
        product_type       = "monthly_averaged_reanalysis",
        variable           = "sea_surface_temperature",
        year               = as.character(years),
        month              = months,
        time               = "00:00",
        area               = area,               # N, W, S, E
        data_format        = "netcdf",
        download_format    = "unarchived",
        target             = basename(target)
      ),
      transfer = TRUE,
      path     = "./Data",
      time_out = hours * 3600                    # allow for a long CDS queue
    )
  }
  if (!file.exists(dl))  request(1950:2025, sprintf("%02d", 1:12), dl, 8)
  if (!file.exists(upd)) request(2026, c("01", "02", "03"), upd, 4)
  if (!all(file.exists(c(dl, upd)))) {
    stop("ERA5 SST ", label, " download incomplete (the CDS job may still be ",
         "queued). Rerun this section; finished pieces are skipped.")
  }

  # ---- Join the two pieces ----
  message("Joining 1950-2025 and Jan-Mar 2026 SST, ", label, "...")
  nc.a <- ncdf4::nc_open(dl)
  nc.b <- ncdf4::nc_open(upd)

  lon <- as.vector(ncdf4::ncvar_get(nc.a, "longitude"))
  lat <- as.vector(ncdf4::ncvar_get(nc.a, "latitude"))
  if (!identical(lon, as.vector(ncdf4::ncvar_get(nc.b, "longitude"))) ||
      !identical(lat, as.vector(ncdf4::ncvar_get(nc.b, "latitude")))) {
    stop("The 1950-2025 and 2026 SST files (", label, ") are on different grids.")
  }
  if (!isTRUE(all.equal(abs(diff(lat)), rep(0.25, length(lat) - 1)))) {
    warning("SST grid spacing (", label, ") is not 0.25 deg.")
  }

  # Months must run on without gaps or overlap across the two pieces
  t.a   <- ncdf4::ncvar_get(nc.a, "valid_time")
  t.all <- c(t.a, ncdf4::ncvar_get(nc.b, "valid_time"))
  dates <- as.Date(as.POSIXct(t.all, origin = "1970-01-01", tz = "UTC"))
  if (any(diff(12 * as.integer(format(dates, "%Y")) +
               as.integer(format(dates, "%m"))) != 1)) {
    stop("SST months (", label, ") have gaps or overlaps across the two pieces.")
  }

  keep <- !duplicated(lon %% 360)   # drop a repeated dateline column, if any
  nlon <- sum(keep); nlat <- length(lat)

  # Written under a temporary name so an interrupted join is not mistaken
  # for a finished file by the skip logic. Copied ten years at a time: the
  # 60S-60N field is ~5 GB once read into R as doubles.
  tmp.out <- paste0(out, ".part")
  dim.lon <- ncdf4::ncdim_def("longitude", "degrees_east", lon[keep])
  dim.lat <- ncdf4::ncdim_def("latitude", "degrees_north", lat)
  dim.t   <- ncdf4::ncdim_def("valid_time", "seconds since 1970-01-01", t.all,
                              calendar = "proleptic_gregorian")
  var.sst <- ncdf4::ncvar_def("sst", "K", list(dim.lon, dim.lat, dim.t),
                              missval = NaN, longname = "Sea surface temperature",
                              prec = "float", compression = 4,
                              chunksizes = c(nlon, nlat, 1))
  nc.out <- ncdf4::nc_create(tmp.out, var.sst, force_v4 = TRUE)
  copy_months <- function(nc.in, from, n, to) {
    x <- ncdf4::ncvar_get(nc.in, "sst", start = c(1, 1, from), count = c(-1, -1, n),
                          collapse_degen = FALSE)
    ncdf4::ncvar_put(nc.out, var.sst, x[keep, , , drop = FALSE],
                     start = c(1, 1, to), count = c(nlon, nlat, n))
  }
  for (s0 in seq(1, length(t.a), by = 120))
    copy_months(nc.a, s0, min(120, length(t.a) - s0 + 1), s0)
  copy_months(nc.b, 1, length(t.all) - length(t.a), length(t.a) + 1)
  ncdf4::ncatt_put(nc.out, 0, "source",
                   paste("ERA5 monthly means, native 0.25 deg; joined from",
                         basename(dl), "and", basename(upd)))
  ncdf4::nc_close(nc.out)
  ncdf4::nc_close(nc.a)
  ncdf4::nc_close(nc.b)
  file.rename(tmp.out, out)

  message("Done: ", out, " (", length(t.all), " months, ",
          format(dates[1], "%b %Y"), " - ", format(dates[length(dates)], "%b %Y"), ")")
  invisible(out)
}

era5_sst_domain(c(60, -180, -60, 179.75),  "global60", "60S-60N")
era5_sst_domain(c(65, -180, 60.25, 179.75), "6065N",   "60.25-65N")

# ============================================================
# SECTION 8: MOM6 NEP10k HINDCAST — SST AND MLD, 1993-2025
# ============================================================
# NOAA CEFI's Northeast Pacific regional hindcast: MOM6 ocean at 10 km,
# coupled to SIS2 sea ice and COBALT biogeochemistry (Drenkard et al. 2025,
# GMD, doi:10.5194/gmd-18-5245-2025; data doi:10.5281/zenodo.13936240).
# Forced by hourly ERA5 through bulk formulae, with GLORYS12 at the open
# boundaries and no nudging or assimilation in the interior.
#   - tos     : sea surface temperature, degC
#   - MLD_003 : mixed-layer depth, 0.03 kg/m3 density criterion (as ORAS5)
#   - hfds    : net downward heat flux into the ocean, W/m2
#   - hflso, hfsso : its latent and sensible (turbulent) parts, W/m2
#   - rsntds, rlntds : its net shortwave and net longwave parts, W/m2
#   - siconc  : sea-ice concentration (SIS2), %
# Monthly means regridded by CEFI to a regular lon/lat grid (156.9-255E,
# 10.8-80.7N). Release r20260701, Jan 1993 - Dec 2025 (pinned: CEFI
# re-releases and removes older versions). Plain HTTPS from the public
# bucket; no key needed, so this section can be run on its own.
# ~1 GB in all.
#
# Output: ./Data/MOM6_NEP/<var>.nep.full.hcast.monthly.regrid.r20260701.199301-202512.nc
# Skip logic: each file is skipped if already present.

mom6.url <- paste0("https://noaa-oar-cefi-regional-mom6-pds.s3.amazonaws.com/",
                   "northeast_pacific/full_domain/hindcast/monthly/regrid/r20260701/")
mom6.dir <- "./Data/MOM6_NEP"
dir.create(mom6.dir, showWarnings = FALSE)
for (v in c("tos", "MLD_003", "hfds", "hflso", "hfsso", "rsntds", "rlntds", "siconc")) {
  f   <- sprintf("%s.nep.full.hcast.monthly.regrid.r20260701.199301-202512.nc", v)
  out <- file.path(mom6.dir, f)
  if (file.exists(out)) {
    message("MOM6 NEP hindcast ", v, " already exists — skipping.")
    next
  }
  message("Downloading MOM6 NEP hindcast ", v, "...")
  tmp <- paste0(out, ".part")      # so an interrupted download is not kept
  old <- options(timeout = 3600); on.exit(options(old), add = TRUE)
  download.file(paste0(mom6.url, f), tmp, mode = "wb", quiet = TRUE)
  file.rename(tmp, out)
  message("Done: ", out, sprintf(" (%.0f MB)", file.size(out) / 1e6))
}

# ============================================================
# SECTION 9: ADF&G COMMERCIAL SALMON CATCH BY MANAGEMENT AREA
# ============================================================
# Raw inputs for analysis.R Section 31, which splices them into one series
# per management area and species, 1950-2025. No single ADF&G file covers
# 1950-present by area; ADF&G's own area pages load their data in an
# embedded app that cannot be downloaded. Sources:
#   - 1950-1997: Byerly et al. (1999) Alaska Commercial Salmon Catches,
#     1878-1997 (ADF&G Regional Information Report 5J99-05), digitized on
#     KNB (df35b.302.1; area codes df35b.303.1). Thousands of fish.
#   - 1998-2016: KNB / SASAP, from ADF&G: the compilation of ADF&G annual
#     management reports (doi:10.5063/F1FB517C, Commercial_Harvest_Reports.csv;
#     no Southeast or PWS) and ADF&G fish-ticket totals by area
#     (doi:10.5063/F1T151XN, AreaByYear.csv; used for Southeast and PWS).
#   - 2013, 2014, 2017-2025: ADF&G annual "Alaska Commercial Salmon Harvests
#     and Exvessel Values" tables (PDF; 2013 and 2014 only to check the
#     splice; 2017-2025 are ADF&G's preliminary season summaries).
# Plain HTTPS; no key needed. ~7 MB in all.
#
# Output: ./Data/ADFG_salmon/ (gitignored; rerun this section to restore)
# Skip logic: each file is skipped if already present.

adfg.dir <- "./Data/ADFG_salmon"
dir.create(adfg.dir, showWarnings = FALSE)
knb <- "https://knb.ecoinformatics.org/knb/d1/mn/v2/object/"
adfg.pdf <- "https://www.adfg.alaska.gov/static/fishing/"
adfg.files <- c(
  "byerly_1999_catch_by_area.csv"   = paste0(knb, "df35b.302.1"),
  "byerly_1999_area_codes.csv"      = paste0(knb, "df35b.303.1"),
  "sasap_commercial_harvest_reports.csv" = paste0(knb, "urn:uuid:d379f99f-f4ea-4dfa-9cd8-bb523248b8c1"),
  "sasap_fish_tickets_area_by_year.csv"  = paste0(knb, "urn:uuid:49a6d2fa-d47a-482c-8a28-d8a9623dc16e"),
  "adfg_harvest_2013.pdf" = paste0(adfg.pdf, "PDFs/commercial/table_2013_commercial_salmon_harvest_values.pdf"),
  "adfg_harvest_2014.pdf" = paste0(adfg.pdf, "PDFs/commercial/table_2014_commercial_salmon_harvest_values.pdf"),
  setNames(paste0(adfg.pdf, "pdfs/commercial/", 2017:2023, "_preliminary_salmon_summary_table.pdf"),
           paste0("adfg_harvest_", 2017:2023, ".pdf")),
  setNames(paste0(adfg.pdf, "pdfs/commercial/", 2024:2025, "_preliminary_season_summary_tables.pdf"),
           paste0("adfg_harvest_", 2024:2025, ".pdf")))
for (f in names(adfg.files)) {
  out <- file.path(adfg.dir, f)
  if (file.exists(out)) next
  message("Downloading ", f, "...")
  tmp <- paste0(out, ".part")
  download.file(adfg.files[[f]], tmp, mode = "wb", quiet = TRUE)
  # The KNB Byerly tables use old Mac (CR) line endings
  if (startsWith(f, "byerly")) writeLines(strsplit(readChar(tmp, file.size(tmp)), "\r\n?|\n")[[1]], tmp)
  file.rename(tmp, out)
}
message("ADF&G salmon catch inputs in ", adfg.dir, ": ", length(list.files(adfg.dir)), " files")

# ============================================================
# SECTION 10: ORAS5 MLD 1993-2025 — NORTH PACIFIC, VIA ECMWFR
# ============================================================
# ORAS5 monthly mixed-layer depth (0.03 kg/m3 criterion, somxl030) for the
# MOM6 hindcast's span, Jan 1993 - Dec 2025, so observations and model can
# be handled identically (analysis.R Section 32). Section 3 fetched ORAS5
# with Python and CDO, neither of which this machine has, so this section
# uses ecmwfr and ncdf4 only: one CDS request per year (a zip of twelve
# global monthly files on the ORCA025 grid; "consolidated" through 2014,
# "operational" after), cropped in R to 19-67N, 109-251E. Only the crop is
# kept. Needs a key stored with wf_set_key(). ~1-2 GB transferred.
#
# Output: ./Data/ORAS5/oras5_mld_NP_1993_2025.rds -- list(lon, lat, dates,
#         mld = cells x months matrix, m; NA over land)
# Skip logic: years already cropped (./Data/ORAS5/years/) are skipped.

oras5.dir <- "./Data/ORAS5"
oras5.out <- file.path(oras5.dir, "oras5_mld_NP_1993_2025.rds")
dir.create(file.path(oras5.dir, "years"), recursive = TRUE, showWarnings = FALSE)

if (file.exists(oras5.out)) {
  message("ORAS5 MLD 1993-2025 crop already exists — skipping.")
} else {
  for (yr in 1993:2025) {
    yr.rds <- file.path(oras5.dir, "years", sprintf("oras5_mld_NP_%d.rds", yr))
    if (file.exists(yr.rds)) next
    zip.f <- file.path(oras5.dir, sprintf("oras5_mld_%d.zip", yr))
    if (!file.exists(zip.f)) {
      message("Downloading ORAS5 MLD ", yr, "...")
      wf_request(
        request = list(
          dataset_short_name  = "reanalysis-oras5",
          product_type        = if (yr <= 2014) "consolidated" else "operational",
          vertical_resolution = "single_level",
          variable            = "mixed_layer_depth_0_03",
          year                = as.character(yr),
          month               = sprintf("%02d", 1:12),
          target              = basename(zip.f)),
        transfer = TRUE, path = oras5.dir, time_out = 4 * 3600)
    }
    tmp <- file.path(tempdir(), paste0("oras5_", yr))
    dir.create(tmp, showWarnings = FALSE)
    files <- sort(unzip(zip.f, exdir = tmp))
    if (length(files) != 12) stop("ORAS5 ", yr, ": expected 12 monthly files, got ", length(files))
    nc <- ncdf4::nc_open(files[1])
    lon <- as.vector(ncdf4::ncvar_get(nc, "nav_lon")); lat <- as.vector(ncdf4::ncvar_get(nc, "nav_lat"))
    ncdf4::nc_close(nc)
    lon <- ifelse(lon < 0, lon + 360, lon)
    keep <- lat >= 19 & lat <= 67 & lon >= 109 & lon <= 251
    m <- sapply(files, function(f) {
      nc <- ncdf4::nc_open(f); on.exit(ncdf4::nc_close(nc))
      v <- as.vector(ncdf4::ncvar_get(nc, "somxl030"))[keep]
      v[!is.finite(v) | v > 1e10] <- NA
      v
    })
    # month from the file name (..._YYYYMM_...)
    ym <- regmatches(basename(files), regexpr("(19|20)[0-9]{4}", basename(files)))
    if (!identical(ym, sprintf("%d%02d", yr, 1:12))) stop("ORAS5 ", yr, ": unexpected months ", paste(ym, collapse = " "))
    saveRDS(list(lon = lon[keep], lat = lat[keep], ym = ym, mld = unname(m)), yr.rds)
    unlink(c(tmp, zip.f), recursive = TRUE)
    message("ORAS5 MLD ", yr, ": cropped to ", sum(keep), " cells")
  }
  yrs <- lapply(1993:2025, function(yr) readRDS(file.path(oras5.dir, "years", sprintf("oras5_mld_NP_%d.rds", yr))))
  stopifnot(all(vapply(yrs, function(x) identical(x$lon, yrs[[1]]$lon), logical(1))))
  saveRDS(list(lon = yrs[[1]]$lon, lat = yrs[[1]]$lat,
               dates = as.Date(paste0(unlist(lapply(yrs, `[[`, "ym")), "15"), "%Y%m%d"),
               mld = do.call(cbind, lapply(yrs, `[[`, "mld"))), oras5.out, compress = "xz")
  message("Done: ", oras5.out)
}

# ============================================================
# SECTION 11: ERA5 SURFACE FIELDS 1950-2026 — HEAT FLUXES, AIR, WIND, ICE
# ============================================================
# Monthly means for testing surface heat-flux mechanisms for SST persistence
# (analysis.R Sections 34-35), on the observed maps' domain (20-66N,
# 160-250E), 0.25 deg:
#   slhf, sshf : surface latent and sensible heat flux
#   ssr, str   : surface net solar and net thermal radiation
#     (accumulations: the monthly mean of daily accumulations, J/m2 per day;
#      / 86400 gives W/m2, positive downward)
#   t2m, d2m   : 2 m air and dew-point temperature, K
#   si10       : 10 m wind speed (mean of the speed, not of the vector), m/s
#   siconc     : sea-ice cover, fraction
# Requests go to the CDS strictly one at a time: since October 2026 ECMWF
# rejects requests submitted in parallel and disables accounts that do it
# (forum.ecmwf.int/t/15481). Variables of one kind share a request -- the
# accumulated fluxes in one, the instantaneous fields in another -- for
# 1950-2025 and again for Jan-Mar 2026 (the project's last winter); only
# the variables still missing are asked for. Each download is split into
# one netCDF file per variable. Needs a key stored with wf_set_key().
# ~1.5 GB in all.
#
# Output: ./Data/ERA5_NP_fields/era5_<var>_NP_1950_2025.nc and
#         ./Data/ERA5_NP_fields/era5_<var>_NP_2026_update.nc
# Skip logic: each variable's file is skipped if already present.

era5f.dir  <- "./Data/ERA5_NP_fields"
era5f.vars <- c(slhf = "surface_latent_heat_flux", sshf = "surface_sensible_heat_flux",
                ssr = "surface_net_solar_radiation", str = "surface_net_thermal_radiation",
                t2m = "2m_temperature", d2m = "2m_dewpoint_temperature",
                si10 = "10m_wind_speed", siconc = "sea_ice_cover")
era5f.kinds <- list(flux = c("slhf", "sshf", "ssr", "str"), state = c("t2m", "d2m", "si10", "siconc"))
era5f.stems <- list(`1950_2025`   = list(years = 1950:2025, months = sprintf("%02d", 1:12)),
                    `2026_update` = list(years = 2026, months = c("01", "02", "03")))
dir.create(era5f.dir, showWarnings = FALSE)

# Write one variable of a CDS netCDF to its own file (same grid and time)
era5_split <- function(nc, v, out) {
  dims <- list(ncdf4::ncdim_def("longitude", "degrees_east", as.vector(ncdf4::ncvar_get(nc, "longitude"))),
               ncdf4::ncdim_def("latitude", "degrees_north", as.vector(ncdf4::ncvar_get(nc, "latitude"))),
               ncdf4::ncdim_def("valid_time", ncdf4::ncatt_get(nc, "valid_time", "units")$value,
                                as.vector(ncdf4::ncvar_get(nc, "valid_time"))))
  stopifnot(identical(sapply(nc$var[[v]]$dim, `[[`, "name"), c("longitude", "latitude", "valid_time")))
  vd <- ncdf4::ncvar_def(v, ncdf4::ncatt_get(nc, v, "units")$value, dims, missval = NA, prec = "float",
                         compression = 4)
  o <- ncdf4::nc_create(paste0(out, ".part"), vd)
  ncdf4::ncvar_put(o, vd, ncdf4::ncvar_get(nc, v))
  ncdf4::nc_close(o)
  file.rename(paste0(out, ".part"), out)
}
# One CDS request for the variables of `vars` still missing for `stem`,
# returning when they are on disk. Submitted once and polled every 5
# minutes; a request the CDS rejects, fails or deletes stops with that
# status (ecmwfr 2.0.3 itself would keep polling it). The request's URL and
# each status change are logged.
era5_request <- function(vars, stem, max.hours = 72) {
  outs <- setNames(file.path(era5f.dir, sprintf("era5_%s_NP_%s.nc", vars, stem)), vars)
  todo <- vars[!file.exists(outs)]
  if (!length(todo)) {
    message("ERA5 ", paste(vars, collapse = ", "), " ", stem, " already exist — skipping.")
    return(invisible(outs))
  }
  st <- era5f.stems[[stem]]
  req <- wf_request(
    request = list(
      dataset_short_name = "reanalysis-era5-single-levels-monthly-means",
      product_type       = "monthly_averaged_reanalysis",
      variable           = unname(era5f.vars[todo]),
      year               = as.character(st$years),
      month              = st$months,
      time               = "00:00",
      area               = c(66, 160, 20, -110),   # N, W, S, E (250E = -110W)
      data_format        = "netcdf",
      download_format    = "unarchived",
      target             = sprintf("era5_request_%s_%s.nc", paste(todo, collapse = "-"), stem)),
    transfer = FALSE, path = era5f.dir, verbose = FALSE)
  stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M")
  message(stamp(), " submitted ERA5 ", paste(todo, collapse = ", "), " ", stem, ": ", req$get_url())
  give.up <- Sys.time() + max.hours * 3600
  last <- ""
  repeat {
    status <- tryCatch({ req$update_status(fail_is_error = FALSE); req$get_status() },
                       error = function(e) paste("unreachable:", conditionMessage(e)))
    if (!identical(status, last)) message(stamp(), "   status: ", status)
    last <- status
    if (status %in% c("failed", "rejected", "dismissed", "deleted"))
      stop("CDS request ", status, ": ", paste(todo, collapse = ", "), " ", stem, " (", req$get_url(), ")")
    if (identical(status, "successful")) break
    if (Sys.time() > give.up) stop("CDS request not done after ", max.hours, " h: ", req$get_url())
    Sys.sleep(300)
  }
  for (attempt in 1:5) {
    ok <- tryCatch({ req$download(fail_is_error = TRUE); TRUE }, error = function(e) {
      message(stamp(), "   download failed: ", conditionMessage(e)); FALSE })
    if (ok) break
    Sys.sleep(300)
  }
  f <- req$get_file()
  stopifnot(length(f) == 1, file.exists(f))
  files <- if (grepl("\\.zip$", f)) unzip(f, exdir = file.path(tempdir(), basename(f))) else f
  for (g in files) {
    nc <- ncdf4::nc_open(g)
    for (v in intersect(todo, names(nc$var))) era5_split(nc, v, outs[[v]])
    ncdf4::nc_close(nc)
  }
  if (!all(file.exists(outs[todo]))) stop("Variables missing from the download: ", req$get_url())
  try(req$delete(), silent = TRUE)
  unlink(c(f, if (length(files) > 1 || !identical(files, f)) files))
  message(stamp(), " done: ", paste(basename(outs[todo]), collapse = ", "))
  invisible(outs)
}
# In order, one at a time: fluxes first (analysis.R Section 35 needs them)
era5f.run <- expand.grid(stem = names(era5f.stems), kind = names(era5f.kinds), stringsAsFactors = FALSE)
for (i in seq_len(nrow(era5f.run)))
  era5_request(era5f.kinds[[era5f.run$kind[i]]], era5f.run$stem[i])

# ============================================================
# SECTION 12: ERA5 6-HOURLY 10 M WIND, NOV-MAR 1993-2025 — GOA/EBS BOX
# ============================================================
# Within-month (synoptic) variability of wind speed, which monthly means
# cannot give, for winters 1994-2025 (analysis.R Section 34). Hourly ERA5
# u10 and v10 at 00, 06, 12 and 18 UTC, Nov-Mar, on a 0.5 deg grid over the
# box holding both polygons (49-66N, 180-236E). One CDS request per calendar
# year (Jan-Mar and Nov-Dec); each is reduced at once to the monthly mean and
# within-month SD of wind speed per cell, and the download is deleted.
# Needs a key stored with wf_set_key(). ~0.4 GB transferred.
#
# Output: ./Data/ERA5_NP_fields/era5_wind6h_GOA_EBS_1993_2025.rds --
#         list(lon, lat, ym, mean = cells x months, sd = cells x months), m/s
# Skip logic: years already reduced (./Data/ERA5_NP_fields/wind6h/) are skipped.

wind.dir <- "./Data/ERA5_NP_fields/wind6h"
wind.out <- "./Data/ERA5_NP_fields/era5_wind6h_GOA_EBS_1993_2025.rds"
dir.create(wind.dir, recursive = TRUE, showWarnings = FALSE)
if (file.exists(wind.out)) {
  message("ERA5 6-hourly wind summary already exists — skipping.")
} else {
  for (yr in 1993:2025) {
    yr.rds <- file.path(wind.dir, sprintf("wind6h_%d.rds", yr))
    if (file.exists(yr.rds)) next
    nc.f <- file.path(wind.dir, sprintf("era5_wind6h_%d.nc", yr))
    if (!file.exists(nc.f)) {
      message("Downloading ERA5 6-hourly 10 m wind ", yr, "...")
      wf_request(
        request = list(
          dataset_short_name = "reanalysis-era5-single-levels",
          product_type       = "reanalysis",
          variable           = c("10m_u_component_of_wind", "10m_v_component_of_wind"),
          year               = as.character(yr),
          month              = c("01", "02", "03", "11", "12"),
          day                = sprintf("%02d", 1:31),
          time               = c("00:00", "06:00", "12:00", "18:00"),
          area               = c(66, 180, 49, -124),   # N, W, S, E (236E = -124W)
          grid               = c(0.5, 0.5),
          data_format        = "netcdf",
          download_format    = "unarchived",
          target             = basename(nc.f)),
        transfer = TRUE, path = wind.dir, time_out = 4 * 3600)
    }
    nc  <- ncdf4::nc_open(nc.f)
    lon <- as.vector(ncdf4::ncvar_get(nc, "longitude")); lat <- as.vector(ncdf4::ncvar_get(nc, "latitude"))
    tm  <- as.POSIXct(ncdf4::ncvar_get(nc, "valid_time"), origin = "1970-01-01", tz = "UTC")
    spd <- sqrt(ncdf4::ncvar_get(nc, "u10")^2 + ncdf4::ncvar_get(nc, "v10")^2)
    ncdf4::nc_close(nc)
    spd <- matrix(spd, ncol = length(tm))                # cells x times
    ym  <- format(tm, "%Y%m")
    if (!identical(sort(unique(ym)), sprintf("%d%02d", yr, c(1, 2, 3, 11, 12))))
      stop("ERA5 wind ", yr, ": unexpected months ", paste(unique(ym), collapse = " "))
    g <- expand.grid(lon = ifelse(lon < 0, lon + 360, lon), lat = lat)
    saveRDS(list(lon = g$lon, lat = g$lat, ym = sort(unique(ym)),
                 mean = sapply(sort(unique(ym)), function(m) rowMeans(spd[, ym == m])),
                 sd   = sapply(sort(unique(ym)), function(m) apply(spd[, ym == m], 1, sd))), yr.rds)
    unlink(nc.f)
    message("ERA5 6-hourly wind ", yr, ": reduced ", ncol(spd), " times at ", nrow(spd), " cells")
  }
  yrs <- lapply(1993:2025, function(yr) readRDS(file.path(wind.dir, sprintf("wind6h_%d.rds", yr))))
  stopifnot(all(vapply(yrs, function(x) identical(x$lon, yrs[[1]]$lon), logical(1))))
  saveRDS(list(lon = yrs[[1]]$lon, lat = yrs[[1]]$lat, ym = unlist(lapply(yrs, `[[`, "ym")),
               mean = do.call(cbind, lapply(yrs, `[[`, "mean")),
               sd   = do.call(cbind, lapply(yrs, `[[`, "sd"))), wind.out, compress = "xz")
  message("Done: ", wind.out)
}

# ============================================================
# SECTION 13: CESM1 SLAB-OCEAN AND FULLY COUPLED CONTROL RUNS
# ============================================================
# CESM1 Large Ensemble Community Project (Kay et al. 2015, BAMS), pre-
# industrial (1850) controls with the same CAM5 atmosphere:
#   - slab ocean  e.e11.E1850C5CN.f09_g16.001, years 101-1001: the ocean is a
#     slab whose depth is a fixed seasonal climatology, so mixed-layer depth
#     cannot vary from year to year
#   - fully coupled  b.e11.B1850C5CN.f09_g16.005, years 400-2200
# Monthly CAM output: PSL (sea-level pressure, Pa), TS (surface temperature,
# K; the SST over open ocean), ICEFRAC (sea-ice fraction), LHFLX and SHFLX
# (latent and sensible heat flux, W/m2, positive upward), and LANDFRAC (one
# year of the coupled run, for the land mask of the shared grid). NCAR's THREDDS server crops each century file to
# 40-66N, 175-240E (the AL box and both polygons), so only the crop is
# transferred. No login needed. ~1 GB in all.
#
# Output: ./Data/CESM1_controls/<case>.cam.h0.<VAR>.<years>.nc
# Skip logic: each file is skipped if already present.

cesm1.dir  <- "./Data/CESM1_controls"
cesm1.tds  <- "https://tds.gdex.ucar.edu/thredds"
cesm1.path <- "files/g/d651027/cesmLE/CESM-CAM5-BGC-LE/atm/proc/tseries/monthly"
cesm1.runs <- c(som = "e.e11.E1850C5CN.f09_g16.001", coupled = "b.e11.B1850C5CN.f09_g16.005")
dir.create(cesm1.dir, showWarnings = FALSE)
cesm1_files <- function(v, case) {                 # century files listed on the server
  cat.xml <- readLines(sprintf("%s/catalog/%s/%s/catalog.xml", cesm1.tds, cesm1.path, v), warn = FALSE)
  f <- regmatches(cat.xml, regexpr(sprintf('%s\\.cam\\.h0\\.%s\\.[0-9-]+\\.nc', gsub(".", "\\.", case, fixed = TRUE), v), cat.xml))
  sort(unique(f))
}
cesm1_get <- function(f, v, time.range = NULL) {
  out <- file.path(cesm1.dir, f)
  if (file.exists(out)) return(invisible(out))
  url <- sprintf("%s/ncss/grid/%s/%s/%s?var=%s&north=66&south=40&west=175&east=240&accept=netcdf%s",
                 cesm1.tds, cesm1.path, v, f, v,
                 if (is.null(time.range)) "&temporal=all" else
                   sprintf("&time_start=%s&time_end=%s", time.range[1], time.range[2]))
  tmp <- paste0(out, ".part")
  old <- options(timeout = 3600); on.exit(options(old), add = TRUE)
  for (attempt in 1:4) {
    ok <- tryCatch({ download.file(url, tmp, mode = "wb", quiet = TRUE); TRUE },
                   error = function(e) { message("  retry ", f, ": ", conditionMessage(e)); FALSE })
    if (ok) break
    Sys.sleep(60)
  }
  if (!ok) stop("CESM1 download failed: ", f)
  file.rename(tmp, out)
  message("Done: ", out, sprintf(" (%.1f MB)", file.size(out) / 1e6))
}
for (case in cesm1.runs) {
  for (v in c("PSL", "TS", "ICEFRAC", "LHFLX", "SHFLX")) {
    fs <- cesm1_files(v, case)
    if (!length(fs)) stop("No CESM1 files for ", case, " ", v)
    message("CESM1 ", case, " ", v, ": ", length(fs), " files")
    for (f in fs) cesm1_get(f, v)
  }
}
# Land fraction is fixed and both runs share the f09 grid: one year of the
# coupled run's
f  <- cesm1_files("LANDFRAC", cesm1.runs[["coupled"]])[1]
y0 <- sub(".*\\.LANDFRAC\\.([0-9]{4}).*", "\\1", f)
cesm1_get(f, "LANDFRAC", sprintf(c("%s-01-01", "%s-12-31"), y0))

# ============================================================
# SECTION 14: ERA5 FROM NCAR GDEX — GOA/EBS BOX, 1979-2025
# ============================================================
# The fields of Sections 11-12 from NCAR's copy of ERA5 (GDEX datasets
# d633001, monthly means, and d633000, hourly), through its THREDDS server:
# no CDS queue and no key. (On 2026-11-05 the CDS queue held ~9,800 jobs and
# Sections 11-12 were still waiting hours later.) Box 49-66N, 182-236E,
# which holds both polygons, at 0.5 deg (every second 0.25-deg point).
#   - Monthly means, 1979-2022 (d633001, via the NetCDF Subset Service):
#     mean latent and sensible heat flux, mean net shortwave and longwave
#     (W/m2, positive downward), 2 m air and dew-point temperature, 10 m
#     wind speed, sea-ice cover.
#   - Monthly means, 2023-2025 (d633000 hourly; d633001 stops in 2022):
#     air and dew-point temperature, ice and 10 m wind components from
#     00, 06, 12 and 18 UTC (speed from the components); the fluxes from
#     every hour of the half-month forecast files, read by OPeNDAP (the
#     subset service cannot handle their two-dimensional time) and averaged
#     by valid time.
#   - Within-month wind: monthly mean and SD of 10 m wind speed from 00, 06,
#     12 and 18 UTC, Nov-Mar 1993-2025 (as Section 12).
# ~2 GB transferred, most of it the 2023-2025 fluxes.
#
# Output: ./Data/ERA5_NP_fields/era5_gdex_GOA_EBS_monthly_1979_2025.rds --
#         list(lon, lat, ym, x = list(lh, sh, sw, lw, t2m, d2m, si10, ci),
#         each cells x months; W/m2, K, m/s, fraction)
#         ./Data/ERA5_NP_fields/era5_gdex_wind6h_GOA_EBS_1993_2025.rds --
#         list(lon, lat, ym, mean, sd), as Section 12's
# Skip logic: every piece in ./Data/ERA5_NP_fields/gdex/ is kept and skipped.

gdex.tds <- "https://tds.gdex.ucar.edu/thredds"
gdex.dir <- "./Data/ERA5_NP_fields/gdex"
gdex.box <- "north=66&south=49&west=182&east=236&horizStride=2"
gdex.out <- "./Data/ERA5_NP_fields/era5_gdex_GOA_EBS_monthly_1979_2025.rds"
gdex.wnd <- "./Data/ERA5_NP_fields/era5_gdex_wind6h_GOA_EBS_1993_2025.rds"
gdex.vars <- data.frame(
  key  = c("lh", "sh", "sw", "lw", "t2m", "d2m", "si10", "ci"),
  prod = c(rep("fc.sfc.meanflux", 4), rep("an.sfc", 4)),
  code = c("235_034_mslhf", "235_033_msshf", "235_037_msnswrf", "235_038_msnlwrf",
           "128_167_2t", "128_168_2d", "128_207_10si", "128_031_ci"),
  var  = c("MSLHF", "MSSHF", "MSNSWRF", "MSNLWRF", "VAR_2T", "VAR_2D", "VAR_10SI", "CI"))
gdex.hourly <- data.frame(key  = c("t2m", "d2m", "ci", "u10", "v10"),
                          code = c("128_167_2t", "128_168_2d", "128_031_ci", "128_165_10u", "128_166_10v"),
                          var  = c("VAR_2T", "VAR_2D", "CI", "VAR_10U", "VAR_10V"))
for (d in c("moda", "hourly", "flux")) dir.create(file.path(gdex.dir, d), recursive = TRUE, showWarnings = FALSE)

# One NetCDF Subset Service request, kept only if it is netCDF holding the
# requested variable (under load the server has answered with error pages,
# and once with another dataset's file)
gdex_get <- function(path, query, out) {
  if (file.exists(out)) return(invisible(out))
  url <- sprintf("%s/ncss/grid/files/g/%s?%s&accept=netcdf", gdex.tds, path, query)
  tmp <- paste0(out, ".part")
  old <- options(timeout = 3600); on.exit(options(old), add = TRUE)
  ok <- FALSE
  for (attempt in 1:8) {
    ok <- tryCatch({ download.file(url, tmp, mode = "wb", quiet = TRUE)
                     nc <- ncdf4::nc_open(tmp); on.exit(ncdf4::nc_close(nc))
                     sub(".*var=([^&]+).*", "\\1", query) %in% names(nc$var) }, error = function(e) FALSE)
    if (ok) break
    Sys.sleep(60 * attempt)                          # the server times out under load
  }
  if (!ok) stop("GDEX request failed: ", url)
  file.rename(tmp, out)
  invisible(out)
}
# d633000's file names for one month (the catalog pages time out under load):
# analysis fields one file per month; mean fluxes two half-month forecast
# files, initialised from 06 UTC on the 1st and the 16th
gdex_files <- function(prod, ym, code) {
  m1 <- as.Date(paste0(ym, "01"), "%Y%m%d"); m2 <- seq(m1, by = "month", length.out = 2)[2]
  if (prod == "an.sfc")
    sprintf("e5.oper.an.sfc.%s.ll025sc.%s0100_%s23.nc", code, ym, format(m2 - 1, "%Y%m%d"))
  else
    sprintf("e5.oper.fc.sfc.meanflux.%s.ll025sc.%s.nc", code,
            c(sprintf("%s0106_%s1606", ym, ym), sprintf("%s1606_%s0106", ym, format(m2, "%Y%m"))))
}
gdex_months <- function(from, to) format(seq(as.Date(from), as.Date(to), by = "month"), "%Y%m")

# (a) monthly means, 1979-2022
gdex_moda <- function(years = 1979:2022, keys = gdex.vars$key) {
  for (yr in years) for (k in which(gdex.vars$key %in% keys)) {
    v <- gdex.vars[k, ]
    f <- sprintf("e5.moda.%s.%s.ll025sc.%d010100_%d120100.nc", v$prod, v$code, yr, yr)
    gdex_get(sprintf("d633001/e5.moda.%s/%d/%s", v$prod, yr, f),
             sprintf("var=%s&%s&temporal=all", v$var, gdex.box),
             file.path(gdex.dir, "moda", sprintf("%s_%d.nc", v$key, yr)))
  }
}
# (b) hourly analysis fields at 00/06/12/18 UTC, one file per month
gdex_hourly <- function(months, keys = gdex.hourly$key) {
  for (ym in months) for (k in which(gdex.hourly$key %in% keys)) {
    v <- gdex.hourly[k, ]
    f <- gdex_files("an.sfc", ym, v$code)
    gdex_get(sprintf("d633000/e5.oper.an.sfc/%s/%s", ym, f),
             sprintf("var=%s&%s&temporal=all&timeStride=6", v$var, gdex.box),
             file.path(gdex.dir, "hourly", sprintf("%s_%s.nc", v$key, ym)))
  }
}
# (c) hourly mean fluxes by OPeNDAP: per file, the sum and count of hourly
# values by valid month on the 0.5-deg box
gdex_flux <- function(months, keys = c("lh", "sh", "sw", "lw")) {
  for (ym in months) for (k in which(gdex.vars$key %in% keys)) {
    v <- gdex.vars[k, ]
    for (f in gdex_files("fc.sfc.meanflux", ym, v$code)) {
      out <- file.path(gdex.dir, "flux", sub("\\.nc$", ".rds", f))
      if (file.exists(out)) next
      for (attempt in 1:5) {
        res <- tryCatch({
          nc <- ncdf4::nc_open(sprintf("%s/dodsC/files/g/d633000/e5.oper.fc.sfc.meanflux/%s/%s", gdex.tds, ym, f))
          lon <- as.vector(ncdf4::ncvar_get(nc, "longitude")); lat <- as.vector(ncdf4::ncvar_get(nc, "latitude"))
          i <- which(lon >= 182 & lon <= 236); j <- which(lat >= 49 & lat <= 66)
          x <- ncdf4::ncvar_get(nc, v$var, start = c(min(i), min(j), 1, 1), count = c(length(i), length(j), -1, -1))
          ii <- which(lon[i] %% 0.5 == 0); jj <- which(lat[j] %% 0.5 == 0)
          x <- x[ii, jj, , , drop = FALSE]
          init <- as.POSIXct("1900-01-01", tz = "UTC") + 3600 * as.vector(ncdf4::ncvar_get(nc, "forecast_initial_time"))
          fh <- as.vector(ncdf4::ncvar_get(nc, "forecast_hour"))
          ncdf4::nc_close(nc)
          valid <- format(rep(init, each = length(fh)) + 3600 * rep(fh, length(init)), "%Y%m")
          m <- matrix(x, nrow = length(ii) * length(jj))           # cells x (hour, init)
          g <- expand.grid(lon = lon[i][ii], lat = lat[j][jj])
          vm <- sort(unique(valid))
          list(lon = g$lon, lat = g$lat, ym = vm,
               sum = sapply(vm, function(z) rowSums(m[, valid == z, drop = FALSE])),
               n = sapply(vm, function(z) sum(valid == z)))
        }, error = function(e) { message("  retry ", f, ": ", conditionMessage(e)); NULL })
        if (!is.null(res)) break
        Sys.sleep(60 * attempt)
      }
      if (is.null(res)) stop("GDEX OPeNDAP failed: ", f)
      saveRDS(res, out)
      message("Done: ", out)
    }
  }
}

# (d) combine
gdex_combine <- function() {
  rd <- function(f, v) {
    nc <- ncdf4::nc_open(f); on.exit(ncdf4::nc_close(nc))
    lon <- as.vector(ncdf4::ncvar_get(nc, "longitude")); lat <- as.vector(ncdf4::ncvar_get(nc, "latitude"))
    stopifnot(identical(sapply(nc$var[[v]]$dim, `[[`, "name")[1:2], c("longitude", "latitude")))
    g <- expand.grid(lon = lon, lat = lat)
    list(lon = g$lon, lat = g$lat, x = matrix(ncdf4::ncvar_get(nc, v), nrow = nrow(g)))
  }
  months <- gdex_months("1979-01-01", "2025-12-01")
  ref <- rd(file.path(gdex.dir, "moda", "lh_1979.nc"), "MSLHF")
  key.ref <- paste(ref$lon, ref$lat)
  align <- function(z) { r <- match(key.ref, paste(z$lon, z$lat)); stopifnot(!anyNA(r)); z$x[r, , drop = FALSE] }
  x <- list()
  for (k in seq_len(nrow(gdex.vars))) {
    v <- gdex.vars[k, ]
    moda <- do.call(cbind, lapply(1979:2022, function(yr) {
      f <- file.path(gdex.dir, "moda", sprintf("%s_%d.nc", v$key, yr))
      if (file.exists(f)) return(align(rd(f, v$var)))
      message("GDEX: ", v$key, " ", yr, " missing; set to NA")    # rerun gdex_moda() to fill
      matrix(NA_real_, length(key.ref), 12)
    }))
    tail.m <- gdex_months("2023-01-01", "2025-12-01")
    if (v$prod == "fc.sfc.meanflux") {
      fl <- lapply(list.files(file.path(gdex.dir, "flux"), pattern = v$code, full.names = TRUE), readRDS)
      tail <- sapply(tail.m, function(ym) {
        s <- 0; n <- 0
        for (z in fl) if (ym %in% z$ym) {
          r <- match(key.ref, paste(z$lon, z$lat)); s <- s + z$sum[r, ym]; n <- n + z$n[[ym]] }
        if (n < 24 * 28) {                           # a file the server never delivered
          message("GDEX: ", v$key, " ", ym, " incomplete (", n, " hours); set to NA")
          return(rep(NA_real_, length(key.ref)))
        }
        s / n
      })
    } else if (v$key == "si10") {
      tail <- sapply(tail.m, function(ym) {
        u <- align(rd(file.path(gdex.dir, "hourly", sprintf("u10_%s.nc", ym)), "VAR_10U"))
        w <- align(rd(file.path(gdex.dir, "hourly", sprintf("v10_%s.nc", ym)), "VAR_10V"))
        rowMeans(sqrt(u^2 + w^2))
      })
    } else {
      tail <- sapply(tail.m, function(ym)
        rowMeans(align(rd(file.path(gdex.dir, "hourly", sprintf("%s_%s.nc", v$key, ym)), v$var))))
    }
    x[[v$key]] <- unname(cbind(moda, tail))
    stopifnot(ncol(x[[v$key]]) == length(months))
  }
  saveRDS(list(lon = ref$lon, lat = ref$lat, ym = months, x = x), gdex.out, compress = "xz")
  message("Done: ", gdex.out)
  # within-month wind, Nov-Mar 1993-2025
  wm <- gdex_months("1993-11-01", "2025-03-01")
  wm <- wm[as.integer(substr(wm, 5, 6)) %in% c(11, 12, 1, 2, 3)]
  st <- lapply(wm, function(ym) {
    u <- align(rd(file.path(gdex.dir, "hourly", sprintf("u10_%s.nc", ym)), "VAR_10U"))
    w <- align(rd(file.path(gdex.dir, "hourly", sprintf("v10_%s.nc", ym)), "VAR_10V"))
    s <- sqrt(u^2 + w^2)
    cbind(rowMeans(s), apply(s, 1, sd))
  })
  saveRDS(list(lon = ref$lon, lat = ref$lat, ym = wm, mean = sapply(st, `[`, , 1), sd = sapply(st, `[`, , 2)),
          gdex.wnd, compress = "xz")
  message("Done: ", gdex.wnd)
}

if (file.exists(gdex.out) && file.exists(gdex.wnd)) {
  message("ERA5 GDEX box fields already exist — skipping.")
} else {
  gdex_moda()
  wind.months <- gdex_months("1993-11-01", "2022-12-01")      # 2023-2025: all months, below
  wind.months <- wind.months[as.integer(substr(wind.months, 5, 6)) %in% c(11, 12, 1, 2, 3)]
  gdex_hourly(wind.months, c("u10", "v10"))
  gdex_hourly(gdex_months("2023-01-01", "2025-12-01"))
  gdex_flux(gdex_months("2022-12-01", "2025-12-01"))
  gdex_combine()
}

# ============================================================
# SECTION 15: MOM6 NEP BOTTOM pH, BATHYMETRY AND THE ONI
# ============================================================
# For the side question on El Nino and bottom-water pH (analysis.R Section 41).
#   - btm_htotal : bottom H+ concentration (COBALT, mol/kg); pH = -log10(H+)
#   - btm_temp   : bottom temperature, degC (to separate the thermal part of pH)
# Same release, grid and months as Section 8 (r20260701, Jan 1993 - Dec 2025).
#   - ocean_static.nc : the model's sea-floor depth (deptho) on its native
#     curvilinear grid; the regridded release has no static file. Taken from the
#     daily raw r20250912 folder, the newest one that has it (same NEP10k grid).
#   - NOAA CPC Oceanic Nino Index (ERSSTv5 Nino-3.4, 3-month running means),
#     saved with the month it was fetched, since CPC revises recent values.
# ~260 MB in all; plain HTTPS, no key.
#
# Output: ./Data/MOM6_NEP/btm_{htotal,temp}.nep.full.hcast.monthly.regrid.r20260701.199301-202512.nc
#         ./Data/MOM6_NEP/ocean_static.nep.r20250912.nc
#         ./Data/cpc_oni_202611.txt
# Skip logic: each file is skipped if already present.

mom6.url <- paste0("https://noaa-oar-cefi-regional-mom6-pds.s3.amazonaws.com/",
                   "northeast_pacific/full_domain/hindcast/monthly/regrid/r20260701/")
mom6.dir <- "./Data/MOM6_NEP"
dir.create(mom6.dir, showWarnings = FALSE)
mom6_get <- function(url, out) {
  if (file.exists(out)) {
    message(basename(out), " already exists — skipping.")
    return(invisible(out))
  }
  message("Downloading ", basename(out), "...")
  tmp <- paste0(out, ".part")
  old <- options(timeout = 3600); on.exit(options(old), add = TRUE)
  download.file(url, tmp, mode = "wb", quiet = TRUE)
  file.rename(tmp, out)
  message("Done: ", out, sprintf(" (%.0f MB)", file.size(out) / 1e6))
}
for (v in c("btm_htotal", "btm_temp")) {
  f <- sprintf("%s.nep.full.hcast.monthly.regrid.r20260701.199301-202512.nc", v)
  mom6_get(paste0(mom6.url, f), file.path(mom6.dir, f))
}
mom6_get(paste0("https://noaa-oar-cefi-regional-mom6-pds.s3.amazonaws.com/",
                "northeast_pacific/full_domain/hindcast/daily/raw/r20250912/ocean_static.nc"),
         file.path(mom6.dir, "ocean_static.nep.r20250912.nc"))
mom6_get("https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt",
         "./Data/cpc_oni_202611.txt")

# ============================================================
# SECTION 16: ORAS5 SEA SURFACE HEIGHT 1958-2026 — TROPICAL AND NORTH PACIFIC
# ============================================================
# Monthly sea surface height (sossheig, m) for a linear inverse model with
# SST and SSH (analysis.R Section 42D). One CDS request per year, strictly
# in sequence (ECMWF disables accounts that submit in parallel;
# forum.ecmwf.int/t/15481): a zip of the year's global monthly files on the
# ORCA025 grid, "consolidated" through 2014 and "operational" after,
# Jan 1958 - Mar 2026 (the SST LIM's last month). Each job's URL is saved
# (years_ssh/oras5_ssh_YYYY.job) as soon as it is submitted. If the file
# transfer breaks, the finished job's result is fetched again (up to 3
# tries) with wf_transfer(), which sends no new request; if that also fails
# the loop stops, and a rerun fetches the saved job rather than resubmitting.
# The job is deleted from the CDS queue once its year is saved.
# Each year is averaged in R onto 1-deg boxes over 21S-67N, 109-291E
# (integer edges, so they nest in Section 42C's 2-deg boxes) and only the
# box means are kept; the zip is deleted once the year is saved. Grid
# points in a box are averaged with equal weight (ORCA025 cells inside one
# 1-deg box are close to equal in area). Points that are missing or exactly
# 0 in every month of a year are treated as land. Needs a key stored with
# wf_set_key(). ~3 GB transferred, several hours of CDS queueing.
#
# Output: ./Data/ORAS5/oras5_ssh_pacific_1deg_1958_2026.rds -- list(lon, lat
#         (box centres), ym (YYYYMM), ssh = boxes x months (m; NA where a
#         box has no ocean points), n = ocean points per box)
# Skip logic: years already averaged (./Data/ORAS5/years_ssh/) are skipped.

ssh.dir  <- "./Data/ORAS5"
ssh.out  <- file.path(ssh.dir, "oras5_ssh_pacific_1deg_1958_2026.rds")
ssh.lone <- 109:291; ssh.late <- -21:67
ssh.nb   <- (length(ssh.lone) - 1) * (length(ssh.late) - 1)
dir.create(file.path(ssh.dir, "years_ssh"), recursive = TRUE, showWarnings = FALSE)

if (file.exists(ssh.out)) {
  message("ORAS5 SSH 1958-2026 boxes already exist — skipping.")
} else {
  ssh.years <- 1958:2026
  for (yr in ssh.years) {
    yr.rds <- file.path(ssh.dir, "years_ssh", sprintf("oras5_ssh_pacific_%d.rds", yr))
    if (file.exists(yr.rds)) next
    mons  <- if (yr == 2026) 1:3 else 1:12
    zip.f <- file.path(ssh.dir, sprintf("oras5_ssh_%d.zip", yr))
    job.f <- file.path(ssh.dir, "years_ssh", sprintf("oras5_ssh_%d.job", yr))
    if (!file.exists(zip.f) && !file.exists(job.f)) {
      message(format(Sys.time(), "%Y-%m-%d %H:%M"), " requesting ORAS5 SSH ", yr, "...")
      req <- wf_request(
        request = list(
          dataset_short_name  = "reanalysis-oras5",
          product_type        = if (yr <= 2014) "consolidated" else "operational",
          vertical_resolution = "single_level",
          variable            = "sea_surface_height",
          year                = as.character(yr),
          month               = sprintf("%02d", mons),
          target              = basename(zip.f)),
        transfer = FALSE, path = ssh.dir)
      writeLines(req$get_url(), job.f)
      tryCatch(req$transfer(time_out = 4 * 3600),         # polls this job only
               error = function(e) message("  transfer failed: ", conditionMessage(e)))
    }
    if (!file.exists(zip.f) && file.exists(job.f)) {       # finished job, broken transfer
      for (k in 1:3) {
        unlink(list.files(ssh.dir, "^ecmwfr_", full.names = TRUE))   # partial temp files
        ok <- tryCatch({
          wf_transfer(readLines(job.f), path = ssh.dir, filename = basename(zip.f), verbose = FALSE)
          TRUE
        }, error = function(e) { message("  fetch ", k, " failed: ", conditionMessage(e)); FALSE })
        if (ok && file.exists(zip.f)) break
        unlink(zip.f); Sys.sleep(60)
      }
    }
    if (!file.exists(zip.f))
      stop("ORAS5 SSH ", yr, ": no file (job kept in ", job.f, "; rerun to fetch it, not resubmit)")
    tmp <- file.path(tempdir(), paste0("oras5_ssh_", yr))
    dir.create(tmp, showWarnings = FALSE)
    files <- sort(unzip(zip.f, exdir = tmp))
    ym <- regmatches(basename(files), regexpr("(19|20)[0-9]{4}", basename(files)))
    if (!identical(ym, sprintf("%d%02d", yr, mons)))
      stop("ORAS5 SSH ", yr, ": unexpected months ", paste(ym, collapse = " "))
    nc <- ncdf4::nc_open(files[1])
    lon <- as.vector(ncdf4::ncvar_get(nc, "nav_lon")); lat <- as.vector(ncdf4::ncvar_get(nc, "nav_lat"))
    ncdf4::nc_close(nc)
    lon <- ifelse(lon < 0, lon + 360, lon)
    ix <- findInterval(lon, ssh.lone); iy <- findInterval(lat, ssh.late)
    keep <- ix >= 1 & ix < length(ssh.lone) & iy >= 1 & iy < length(ssh.late)
    box  <- ix[keep] + (iy[keep] - 1L) * (length(ssh.lone) - 1L)        # lon fastest
    m <- sapply(files, function(f) {
      nc <- ncdf4::nc_open(f); on.exit(ncdf4::nc_close(nc))
      v <- as.vector(ncdf4::ncvar_get(nc, "sossheig"))[keep]
      v[!is.finite(v) | abs(v) > 1e10] <- NA
      v
    })
    m <- matrix(m, ncol = length(files))
    sea <- rowSums(!is.na(m) & m != 0) > 0
    m <- m[sea, , drop = FALSE]; b <- box[sea]
    cnt <- rowsum((!is.na(m)) * 1, b); sm <- rowsum(replace(m, is.na(m), 0), b)
    ssh <- matrix(NA_real_, ssh.nb, length(files))
    ssh[as.integer(rownames(sm)), ] <- ifelse(cnt > 0, sm / cnt, NA)
    saveRDS(list(ym = ym, ssh = ssh, n = tabulate(b, ssh.nb)), yr.rds)
    unlink(c(tmp, zip.f), recursive = TRUE)
    if (file.exists(job.f)) {                               # clear the job from the CDS queue
      try(wf_delete(readLines(job.f), verbose = FALSE), silent = TRUE)
      unlink(job.f)
    }
    message(format(Sys.time(), "%Y-%m-%d %H:%M"), " ORAS5 SSH ", yr, ": ", sum(sea),
            " ocean points in ", sum(rowSums(!is.na(ssh)) > 0), " boxes")
  }
  yrs <- lapply(ssh.years, function(yr)
    readRDS(file.path(ssh.dir, "years_ssh", sprintf("oras5_ssh_pacific_%d.rds", yr))))
  n.all <- sapply(yrs, `[[`, "n")
  if (any(n.all != n.all[, 1])) message("Note: ocean points per box differ between years")
  g <- expand.grid(lon = head(ssh.lone, -1) + 0.5, lat = head(ssh.late, -1) + 0.5)
  saveRDS(list(lon = g$lon, lat = g$lat, ym = unlist(lapply(yrs, `[[`, "ym")),
               ssh = do.call(cbind, lapply(yrs, `[[`, "ssh")), n = apply(n.all, 1, min)),
          ssh.out, compress = "xz")
  message("Done: ", ssh.out)
}

# ============================================================
# SECTION 17: VON SALZEN ET AL. (2025) OBSERVATIONS — CLOUDS, AEROSOL, CERES
# ============================================================
# The observational files behind von Salzen et al. (2025, Nat. Commun.
# 16:9433, doi:10.1038/s41467-025-65127-x), from Zenodo
# (doi:10.5281/zenodo.14852523, CC-BY 4.0; plain HTTPS, no login). Monthly
# Jan 2003 - Dec 2022, interpolated by the authors to a T63 grid (128 x 64,
# ~2.8 deg) with gaps filled:
#   MODIS-Gry   Nd-{mean,BR17,G18,Q06,Z18}: cloud-top droplet number, cm-3
#               (Gryspeerdt et al. 2022, MODIS Terra C6.1, 2.1 um; four
#               sampling strategies and their mean)
#   MISR-JOINT  aod: aerosol optical depth, 558 nm
#   MODIS-MOD08 cldfrc: cloud fraction; reffliq: liquid effective radius, um
#   CERES-EBAF  swcre: TOA SW cloud radiative effect, W m-2; rsut; rlut
#   HadCRUT5    ts: surface temperature, K
# Each file also holds a climatology, SD, annual means, anomalies and trends.
# OBS_files.tar (512 MB) holds each variable for 4 regions; only the global
# files and the "nepacifics" files (the paper's northeast Pacific box,
# 15-55N, 180-263E, ocean only) are kept, then the tar is deleted.
# For analysis.R Section 43 (H2 Step 0).
#
# Output: ./Data/vonSalzen2025/OBS_<source>_2003-01-01_2022-12-31_<var>_{global,nepacifics}.nc
# Skip logic: skipped if all 24 files are present.

vs.dir  <- "./Data/vonSalzen2025"
vs.tar  <- file.path(vs.dir, "OBS_files.tar")
vs_have <- function() list.files(vs.dir, "^OBS_.*_(global|nepacifics)\\.nc$")
dir.create(vs.dir, showWarnings = FALSE)
if (length(vs_have()) < 24) {
  if (!file.exists(vs.tar)) {
    message("Downloading the von Salzen et al. (2025) observational archive (512 MB)...")
    old <- options(timeout = 3600)
    download.file("https://zenodo.org/api/records/14852523/files/OBS_files.tar/content",
                  paste0(vs.tar, ".part"), mode = "wb", quiet = TRUE)
    options(old)
    file.rename(paste0(vs.tar, ".part"), vs.tar)
  }
  vs.members <- untar(vs.tar, list = TRUE)
  untar(vs.tar, files = grep("_(global|nepacifics)\\.nc$", vs.members, value = TRUE), exdir = vs.dir)
  stopifnot(length(vs_have()) == 24)
  unlink(vs.tar)
  message("Done: ", vs.dir, " (24 files)")
} else {
  message("von Salzen et al. (2025) files already present — skipping.")
}

# ============================================================
# SECTION 18: CERES EBAF Ed4.2.1 SHORTWAVE — GOA/EBS BOX (NASA EARTHDATA)
# ============================================================
# Monthly 1-deg CERES EBAF Edition 4.2.1 (doi:10.5067/TERRA-AQUA-NOAA20/CERES/
# EBAF_L3B004.2.1), Mar 2000 onward, from NASA's ASDC cloud archive. TOA
# fluxes are measured; surface fluxes are computed from MODIS/VIIRS clouds,
# reanalysis meteorology and aerosol, constrained by the TOA fluxes.
# Needs a free NASA Earthdata login in ~/.netrc (chmod 600), one line:
#   machine urs.earthdata.nasa.gov login <username> password <password>
# The archive holds one ~2 GB file per monthly release with every EBAF
# variable. The newest release is found through NASA's CMR search API,
# downloaded with curl (netrc plus a cookie jar for the Earthdata redirect),
# cropped in R to 45-70N, 180-240E and the variables below, and deleted.
#   sfc_net_sw_all_mon     net surface SW, all sky (W m-2, down): vs ERA5 ssr
#   sfc_net_sw_clr_t_mon   net surface SW, clear sky
#   sfc_cre_net_sw_mon     surface SW cloud radiative effect
#   toa_cre_sw_mon         TOA SW cloud radiative effect
#   cldarea_total_daynight_mon  cloud area fraction (%)
# Variables missing from a release are skipped with a warning; the first is
# required. For analysis.R Section 43 (ERA5 vs CERES shortwave).
#
# Output: ./Data/CERES/ceres_ebaf421_sw_45_70N_180_240E.rds -- list(lon, lat,
#         ym (YYYYMM), granule, one lon x lat x month array per variable)
# Skip logic: skipped if the rds exists.

ceres.dir <- "./Data/CERES"
ceres.out <- file.path(ceres.dir, "ceres_ebaf421_sw_45_70N_180_240E.rds")
ceres.vars <- c("sfc_net_sw_all_mon", "sfc_net_sw_clr_t_mon", "sfc_cre_net_sw_mon",
                "toa_cre_sw_mon", "cldarea_total_daynight_mon")
if (!file.exists(ceres.out)) {
  dir.create(ceres.dir, showWarnings = FALSE)
  if (!file.exists(path.expand("~/.netrc")))
    stop("CERES needs a NASA Earthdata login in ~/.netrc (see the Section 18 header).")
  cmr <- jsonlite::fromJSON(paste0("https://cmr.earthdata.nasa.gov/search/granules.json?",
                                   "collection_concept_id=C3880496704-LARC_CLOUD&page_size=100"))$feed$entry
  g   <- cmr[which.max(as.POSIXct(cmr$time_end, format = "%Y-%m-%dT%H:%M:%OS", tz = "UTC")), ]
  url <- grep("^https://data\\.asdc\\.earthdata\\.nasa\\.gov/.*\\.nc$", g$links[[1]]$href, value = TRUE)[1]
  tmp <- file.path(ceres.dir, paste0(g$title, ".part"))
  ck  <- tempfile("edl_cookies")
  message("Downloading ", g$title, " (~2 GB) from NASA ASDC...")
  st <- system2("curl", c("-n", "-L", "--fail", "-sS", "-c", ck, "-b", ck, "-o", shQuote(tmp), shQuote(url)))
  unlink(ck)
  if (st != 0) {
    unlink(tmp)
    stop("CERES download failed (curl exit ", st, "). An HTTP 401 means the Earthdata login in ~/.netrc ",
         "was missing or refused; the account may also need to accept the ASDC data use terms once in a browser.")
  }
  nc  <- nc_open(tmp)
  lon <- as.vector(ncvar_get(nc, "lon")); lat <- as.vector(ncvar_get(nc, "lat"))
  tu  <- strsplit(nc$dim$time$units, " since ")[[1]]
  stopifnot(tu[1] == "days")
  ym  <- format(as.Date(substr(tu[2], 1, 10)) + floor(as.vector(ncvar_get(nc, "time"))), "%Y%m")
  ix  <- which(lon >= 180 & lon <= 240); iy <- which(lat >= 45 & lat <= 70)
  out <- list(lon = lon[ix], lat = lat[iy], ym = ym, granule = g$title)
  for (v in ceres.vars) {
    if (!v %in% names(nc$var)) {
      if (v == ceres.vars[1]) stop("CERES file lacks ", v)
      warning("CERES file lacks ", v, " — skipped"); next
    }
    out[[v]] <- ncvar_get(nc, v, start = c(min(ix), min(iy), 1), count = c(length(ix), length(iy), -1))
  }
  nc_close(nc)
  saveRDS(out, ceres.out)
  unlink(tmp)
  message("Done: ", ceres.out, " (", length(ym), " months, ", ym[1], "-", ym[length(ym)], ")")
} else {
  message("CERES EBAF crop already present — skipping.")
}

# ============================================================
# SECTION 19: ERA5 700 hPa TEMPERATURE AND VERTICAL VELOCITY — GOA/EBS BOX
# ============================================================
# Monthly means of air temperature and vertical velocity (omega, Pa s-1,
# positive = sinking) at 700 hPa, Jan 1979 - Dec 2025, 45-66N, 180-240E,
# 0.25 deg, for the H2 cloud test (analysis.R Section 45): estimated
# inversion strength (EIS; Wood & Bretherton 2006) needs T700, and omega700
# measures subsidence. One CDS request, sent only when no other request is
# running (ECMWF disables accounts that submit in parallel;
# forum.ecmwf.int/t/15481). The job URL is saved as soon as it is submitted;
# a broken or timed-out transfer is fetched again from that job with
# wf_transfer() (no new request), and a rerun does the same. ~100 MB.
#
# Output: ./Data/ERA5_NP_fields/era5_t_w_700hPa_45_66N_180_240E_1979_2025.nc
# Skip logic: skipped if the file exists.

pl.dir <- "./Data/ERA5_NP_fields"
pl.out <- file.path(pl.dir, "era5_t_w_700hPa_45_66N_180_240E_1979_2025.nc")
pl.job <- sub("\\.nc$", ".job", pl.out)
if (file.exists(pl.out)) {
  message("ERA5 700 hPa temperature and omega already present — skipping.")
} else {
  if (!file.exists(pl.job)) {
    message(format(Sys.time(), "%Y-%m-%d %H:%M"), " requesting ERA5 700 hPa T and omega, 1979-2025...")
    req <- wf_request(
      request = list(
        dataset_short_name = "reanalysis-era5-pressure-levels-monthly-means",
        product_type       = "monthly_averaged_reanalysis",
        variable           = c("temperature", "vertical_velocity"),
        pressure_level     = "700",
        year               = as.character(1979:2025),
        month              = sprintf("%02d", 1:12),
        time               = "00:00",
        area               = c(66, -180, 45, -120),        # N, W, S, E
        data_format        = "netcdf",
        download_format    = "unarchived",
        target             = basename(pl.out)),
      transfer = FALSE, path = pl.dir)
    writeLines(req$get_url(), pl.job)
    message("  job: ", req$get_url())
    tryCatch(req$transfer(time_out = 6 * 3600),          # polls this job only
             error = function(e) message("  transfer failed: ", conditionMessage(e)))
  }
  if (!file.exists(pl.out)) {                            # fetch the saved job; never resubmit
    for (k in 1:3) {
      ok <- tryCatch({
        wf_transfer(readLines(pl.job), path = pl.dir, filename = basename(pl.out), verbose = FALSE)
        TRUE
      }, error = function(e) { message("  fetch ", k, " failed: ", conditionMessage(e)); FALSE })
      if (ok && file.exists(pl.out)) break
      unlink(pl.out); Sys.sleep(300)
    }
  }
  if (!file.exists(pl.out))
    stop("ERA5 700 hPa: no file yet (job kept in ", pl.job, "; rerun to fetch it, not resubmit)")
  try(wf_delete(readLines(pl.job), verbose = FALSE), silent = TRUE)
  unlink(pl.job)
  message("Done: ", pl.out)
}

# ============================================================
# SECTION 20: CLARA-A3 AVHRR CLOUD FRACTION 1979-2025 — GOA/EBS BOX
# ============================================================
# Monthly mean cloud fraction from EUMETSAT CM SAF's CLARA-A3 AVHRR record
# (Karlsson et al. 2023), via the CDS dataset "satellite-cloud-properties":
# the thematic record (TCDR) for 1979-2020 and its interim extension (ICDR)
# from 2021, cropped on the CDS to 45-66N, 180-240E. Both the cloud fraction
# and the cloud top level products are asked for, and every variable whose
# name starts with "cfc" (total, and low/middle/high where the product gives
# them) is kept. For the long record in the H2 cloud test (analysis.R
# Section 45), which otherwise starts with CERES in 2000.
# The CDS account must first accept the dataset's licence, once, in a
# browser: https://cds.climate.copernicus.eu/datasets/satellite-cloud-properties
# (Download tab, "Licences"). Until then the CDS refuses the request (403,
# "required licences not accepted"; seen 2026-12-05) and this section stops.
# Requests go one at a time (forum.ecmwf.int/t/15481), one per period below;
# each job URL is saved, and a broken transfer is fetched again from the job.
#
# Output: ./Data/CLARA_A3/clara_a3_cfc_45_66N_180_240E_1979_2025.rds --
#         list(lon, lat, ym (YYYYMM), one lon x lat x month array per cfc
#         variable, in percent)
# Skip logic: periods already read (./Data/CLARA_A3/parts/) are skipped.

clara.dir <- "./Data/CLARA_A3"
clara.out <- file.path(clara.dir, "clara_a3_cfc_45_66N_180_240E_1979_2025.rds")
clara.periods <- list(
  tcdr_1979_1989 = list(type = "thematic_climate_data_record", years = 1979:1989),
  tcdr_1990_1999 = list(type = "thematic_climate_data_record", years = 1990:1999),
  tcdr_2000_2009 = list(type = "thematic_climate_data_record", years = 2000:2009),
  tcdr_2010_2020 = list(type = "thematic_climate_data_record", years = 2010:2020),
  icdr_2021_2025 = list(type = "interim_climate_data_record",  years = 2021:2025))
dir.create(file.path(clara.dir, "parts"), recursive = TRUE, showWarnings = FALSE)
if (file.exists(clara.out)) {
  message("CLARA-A3 cloud fraction already present — skipping.")
} else {
  for (pn in names(clara.periods)) {
    part.f <- file.path(clara.dir, "parts", paste0(pn, ".rds"))
    if (file.exists(part.f)) next
    zip.f <- file.path(clara.dir, paste0("clara_a3_", pn, ".zip"))
    job.f <- file.path(clara.dir, "parts", paste0(pn, ".job"))
    if (!file.exists(zip.f) && !file.exists(job.f)) {
      message(format(Sys.time(), "%Y-%m-%d %H:%M"), " requesting CLARA-A3 ", pn, "...")
      req <- wf_request(
        request = list(
          dataset_short_name       = "satellite-cloud-properties",
          product_family           = "clara_a3",
          origin                   = "eumetsat",
          variable                 = c("cloud_fraction", "cloud_top_level"),
          climate_data_record_type = clara.periods[[pn]]$type,
          time_aggregation         = "monthly_mean",
          year                     = as.character(clara.periods[[pn]]$years),
          month                    = sprintf("%02d", 1:12),
          day                      = "01",
          area                     = c(66, -180, 45, -120),
          target                   = basename(zip.f)),
        transfer = FALSE, path = clara.dir)
      writeLines(req$get_url(), job.f)
      tryCatch(req$transfer(time_out = 6 * 3600),
               error = function(e) message("  transfer failed: ", conditionMessage(e)))
    }
    if (!file.exists(zip.f) && file.exists(job.f)) {
      for (k in 1:3) {
        ok <- tryCatch({
          wf_transfer(readLines(job.f), path = clara.dir, filename = basename(zip.f), verbose = FALSE)
          TRUE
        }, error = function(e) { message("  fetch ", k, " failed: ", conditionMessage(e)); FALSE })
        if (ok && file.exists(zip.f)) break
        unlink(zip.f); Sys.sleep(300)
      }
    }
    if (!file.exists(zip.f))
      stop("CLARA-A3 ", pn, ": no file (job kept in ", job.f, "; rerun to fetch it, not resubmit)")
    tmp <- file.path(tempdir(), paste0("clara_", pn)); dir.create(tmp, showWarnings = FALSE)
    files <- sort(unzip(zip.f, exdir = tmp))
    files <- files[grepl("\\.nc$", files)]
    rd <- lapply(files, function(f) {
      nc <- ncdf4::nc_open(f); on.exit(ncdf4::nc_close(nc))
      vv <- grep("^cfc", names(nc$var), value = TRUE)
      if (!length(vv)) return(NULL)
      tu <- strsplit(nc$dim$time$units, " since ")[[1]]
      t0 <- as.POSIXct(substr(tu[2], 1, 19), tz = "UTC")
      tt <- t0 + as.vector(ncdf4::ncvar_get(nc, "time")) * c(days = 86400, hours = 3600, seconds = 1)[[tu[1]]]
      list(lon = as.vector(ncdf4::ncvar_get(nc, "lon")), lat = as.vector(ncdf4::ncvar_get(nc, "lat")),
           ym = format(tt, "%Y%m")[1], x = lapply(setNames(vv, vv), function(v) ncdf4::ncvar_get(nc, v)))
    })
    rd <- Filter(Negate(is.null), rd)
    if (!length(rd)) stop("CLARA-A3 ", pn, ": no cfc variables in ", basename(zip.f))
    ym <- sort(unique(sapply(rd, `[[`, "ym")))
    vn <- sort(unique(unlist(lapply(rd, function(z) names(z$x)))))
    lon <- rd[[1]]$lon; lat <- rd[[1]]$lat
    arr <- lapply(setNames(vn, vn), function(v) array(NA_real_, c(length(lon), length(lat), length(ym))))
    for (z in rd) {
      stopifnot(identical(z$lon, lon), identical(z$lat, lat))
      for (v in names(z$x)) arr[[v]][, , match(z$ym, ym)] <- z$x[[v]]
    }
    saveRDS(c(list(lon = lon, lat = lat, ym = ym), arr), part.f)
    unlink(c(tmp, zip.f), recursive = TRUE)
    try(wf_delete(readLines(job.f), verbose = FALSE), silent = TRUE); unlink(job.f)
    message(format(Sys.time(), "%Y-%m-%d %H:%M"), " CLARA-A3 ", pn, ": ", length(ym), " months; ",
            paste(vn, collapse = ", "))
  }
  parts <- lapply(names(clara.periods), function(pn) readRDS(file.path(clara.dir, "parts", paste0(pn, ".rds"))))
  vn <- Reduce(intersect, lapply(parts, function(p) setdiff(names(p), c("lon", "lat", "ym"))))
  stopifnot(all(sapply(parts, function(p) identical(p$lon, parts[[1]]$lon) && identical(p$lat, parts[[1]]$lat))))
  out <- list(lon = parts[[1]]$lon, lat = parts[[1]]$lat, ym = unlist(lapply(parts, `[[`, "ym")))
  for (v in vn) {                                       # join the periods along the month dimension
    a <- lapply(parts, `[[`, v)
    out[[v]] <- array(unlist(a), c(dim(a[[1]])[1:2], sum(sapply(a, function(z) dim(z)[3]))))
  }
  stopifnot(!anyDuplicated(out$ym))
  saveRDS(out, clara.out)
  message("Done: ", clara.out, " (", length(out$ym), " months; ", paste(vn, collapse = ", "), ")")
}

message("All downloads complete.")
message("2026 output files:")
message("  SST: ./Data/era5_sst_NP_1950_2026.nc")
message("  SLP: ./Data/era5_slp_NP_1950_2026.nc")
message("  MLD: ./Data/oras5_mld_NP_1958_2026.nc")
message("  SST (boreal LMEs): ./Data/era5_sst_LME_1950_2026.nc")
message("  SST (60S-60N): ./Data/era5_sst_global60_1950_2026.nc")
message("  SST (60.25-65N): ./Data/era5_sst_6065N_1950_2026.nc")
message("  MOM6 NEP hindcast SST, MLD: ./Data/MOM6_NEP/")
message("  ADF&G salmon catch inputs: ./Data/ADFG_salmon/")
message("  ORAS5 MLD 1993-2025 (NP crop): ./Data/ORAS5/oras5_mld_NP_1993_2025.rds")
message("  ERA5 surface fields and 6-hourly wind summary: ./Data/ERA5_NP_fields/")
message("  CESM1 slab-ocean and coupled controls (crops): ./Data/CESM1_controls/")
message("  ERA5 from NCAR GDEX, GOA/EBS box 1979-2025: ./Data/ERA5_NP_fields/era5_gdex_*.rds")
message("  MOM6 NEP bottom pH, bottom temperature, bathymetry: ./Data/MOM6_NEP/; ONI: ./Data/cpc_oni_202611.txt")
message("  ORAS5 SSH 1958-2026 (1-deg Pacific boxes): ./Data/ORAS5/oras5_ssh_pacific_1deg_1958_2026.rds")
message("  von Salzen et al. (2025) observations, 2003-2022 (T63): ./Data/vonSalzen2025/")
message("  CERES EBAF Ed4.2.1 shortwave, 45-70N 180-240E: ./Data/CERES/ceres_ebaf421_sw_45_70N_180_240E.rds")
message("  ERA5 700 hPa T and omega, 1979-2025: ./Data/ERA5_NP_fields/era5_t_w_700hPa_45_66N_180_240E_1979_2025.nc")
message("  CLARA-A3 cloud fraction, 1979-2025: ./Data/CLARA_A3/clara_a3_cfc_45_66N_180_240E_1979_2025.rds")
message("Update file paths in analysis scripts to use 2026 versions.")
