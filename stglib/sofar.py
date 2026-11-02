import numpy as np
import pandas as pd
import xarray as xr

from .core import qaqc, utils


def read_csv(filnam, timecolumns):
    df = pd.read_csv(filnam, na_values=" nan ")
    df.columns = df.columns.str.strip()
    df = df.rename(columns=timecolumns)
    df["time"] = pd.to_datetime(
        df[["year", "month", "day", "hour", "minute", "second", "ms"]]
    )
    df["time"] = pd.DatetimeIndex(df["time"]).round("1s")
    df = df.set_index("time").sort_index()
    df = df.drop(columns=["year", "month", "day", "hour", "minute", "second", "ms"])

    # Drop fully identical rows since the csv can contain them
    df = df.reset_index().drop_duplicates().set_index("time")

    return df


def read_bulkparameters_csv(filnam):
    bulkparameters = read_csv(
        filnam, {"# year": "year", "min": "minute", "sec": "second", "milisec": "ms"}
    )
    bulkparameters = bulkparameters.rename(
        columns={
            "Significant Wave Height": "wh_4061",
            "Mean Period": "wp_4060",
            "Peak Period": "wp_peak",
        }
    )
    ds = bulkparameters.to_xarray()
    return ds


def read_location_csv(filnam):
    location = read_csv(
        filnam, {"# year": "year", "min": "minute", "sec": "second", "msec": "ms"}
    )
    location = location.rename(
        columns={
            "latitude (decimal degrees)": "latitude",
            "longitude (decimal degrees)": "longitude",
        }
    )
    return location.to_xarray()


def read_sst_csv(filnam):
    try:
        sst = read_csv(
            filnam, {"# year": "year", "min": "minute", "sec": "second", "msec": "ms"}
        )
    except FileNotFoundError:
        print(f"Could not load SST file {filnam}")
        return None
    # older Sofar export scripts misspelled Celsius
    sst = sst.rename(columns={"T (deg. Celcius)": "temperature"})
    sst = sst.rename(columns={"T (deg. Celsius)": "temperature"})
    return sst.to_xarray()


def read_spectral_csv(filnam, datatype):
    sxx = read_csv(
        filnam, {"# year": "year", "min": "minute", "sec": "second", "milisec": "ms"}
    )
    cols = [x for x in sxx.columns if x != "dof"]
    for c in cols:
        if sxx[c].dtype != np.float64:
            sxx[c] = pd.to_numeric(sxx[c].str.strip(), errors="coerce")

    ds = sxx.to_xarray()
    ds["frequency"] = xr.DataArray([float(c) for c in cols], dims="frequency")
    ds[datatype] = xr.DataArray(
        np.stack([ds[c].values for c in cols]),
        dims=("frequency", "time"),
    )
    ds = ds.rename({"dof": f"dof_{datatype}"})
    ds = ds.drop_vars(cols)
    return ds


def csv_to_cdf(metadata):
    basedir = metadata["basedir"]

    tomerge = []
    location = read_location_csv(basedir + "/location.csv").rename(
        {"time": "time_location"}
    )
    tomerge.append(location)

    bulkparameters = read_bulkparameters_csv(basedir + "/bulkparameters.csv").rename(
        {"time": "time_bulkparameters"}
    )
    tomerge.append(bulkparameters)

    sst = read_sst_csv(basedir + "/sst.csv")
    if sst:
        sst.rename({"time": "time_sst"})
        tomerge.append(sst)

    # the individual displacement variables have the same time base as bulk parameters
    sxx = read_spectral_csv(basedir + "/Sxx.csv", "Sxx").rename(
        {"time": "time_bulkparameters"}
    )
    tomerge.append(sxx)
    syy = read_spectral_csv(basedir + "/Syy.csv", "Syy").rename(
        {"time": "time_bulkparameters"}
    )
    tomerge.append(syy)
    szz = read_spectral_csv(basedir + "/Szz.csv", "Szz").rename(
        {"time": "time_bulkparameters"}
    )
    tomerge.append(szz)
    cxy = read_spectral_csv(basedir + "/Cxy.csv", "Cxy").rename(
        {"time": "time_bulkparameters"}
    )
    tomerge.append(cxy)

    ds = xr.merge(tomerge)

    # write out metadata first, then deal exclusively with xarray attrs
    ds = utils.write_metadata(ds, metadata)

    del metadata

    ds = utils.ensure_cf(ds)

    # ds.attrs["instrument_type"] = "Sofar Spotter Wave Buoy"

    # configure file
    cdf_filename = ds.attrs["filename"] + "-raw.cdf"

    ds.to_netcdf(cdf_filename)

    print(f"Finished writing data to {cdf_filename}")

    return ds


def cdf_to_nc(cdf_filename):
    """Load a raw Sofar Spotter .cdf file and generate a processed .nc file.

    Parameters
    ----------
    cdf_filename : str
        Path to the raw .cdf file.
    """
    # Load raw .cdf data
    ds = xr.open_dataset(cdf_filename)

    time_coords = [c for c in ds.coords if c.startswith("time_")]

    # Clip data to in/out water times or via good_ens
    for t in time_coords:
        ds = utils.clip_ds(ds, time=t)

    # Rename variables to CF names
    ds = ds_rename_vars(ds)

    ds = ds_add_attrs(ds)

    ds = qaqc.call_qaqc(ds)

    ds = utils.trim_max_wp(ds)

    ds = utils.trim_min_wh(ds)

    ds = utils.trim_max_wh(ds)

    ds = utils.trim_wp_ratio(ds)

    subdatasets = {}

    for tcoord in time_coords:
        print(tcoord)
        # find all variables that use this time coordinate
        vars_with_t = [var for var in ds.data_vars if tcoord in ds[var].dims]

        # also include the coordinate itself
        coords_with_t = [coord for coord in ds.coords if coord == tcoord]

        # create a new dataset
        subdatasets[tcoord] = ds[vars_with_t + coords_with_t].rename({tcoord: "time"})

        if tcoord == "time_bulkparameters":
            stub = "waveparameters"
        else:
            stub = tcoord.replace("time_", "")
        nc_filename = f"{ds.attrs['filename']}{stub}.nc"
        print(f"Writing cleaned/trimmed data to {nc_filename} file")

        utils.write_netcdf(
            subdatasets[tcoord], nc_filename, encoding={"time": {"dtype": "i4"}}
        )

        utils.check_compliance(nc_filename, conventions=ds.attrs["Conventions"])
        print("Done writing netCDF file", nc_filename)

    # create a file with all the variables on the wave parameter time series
    dsall = subdatasets["time_bulkparameters"]
    if "time_sst" in subdatasets:
        dsall["temperature"] = subdatasets["time_sst"]["temperature"].reindex_like(
            dsall, method="nearest", tolerance="1min"
        )
        dsall["temperature"].attrs[
            "comment"
        ] = "Value reindexed from nearest location fix (within 1 minute)"
    for v in ["latitude", "longitude"]:
        dsall[v] = subdatasets["time_location"][v].reindex_like(
            dsall, method="nearest", tolerance="1min"
        )
        dsall[v].attrs[
            "comment"
        ] = "Value reindexed from nearest location fix (within 1 minute)"
    nc_filename = f"{ds.attrs['filename']}.nc"
    utils.write_netcdf(dsall, nc_filename, encoding={"time": {"dtype": "i4"}})

    utils.check_compliance(nc_filename, conventions=ds.attrs["Conventions"])
    print("Done writing netCDF file", nc_filename)


def ds_rename_vars(ds):
    """Rename Sofar Spotter variables"""
    varnames = {
        "temperature": "temperature",
        "Mean Direction": "mean_direction",
        "Peak Direction": "peak_direction",
        "Mean Spreading": "mean_spreading",
        "Peak Spreading": "peak_spreading",
    }

    newvars = {}
    for k, value in varnames.items():
        if k in ds:
            newvars[k] = value

    return ds.rename(newvars)


def ds_add_attrs(ds):
    """Add CF-compliant attributes to Sofar Spotter dataset variables."""

    if "temperature" in ds:
        ds["temperature"].attrs.update(
            {
                "units": "degree_C",
                "units_metadata": "temperature: on_scale",
                "long_name": "Sea Surface Temperature",
                "standard_name": "sea_surface_temperature",
            }
        )

    if "wh_4061" in ds:
        ds["wh_4061"].attrs.update(
            {
                "units": "m",
                "long_name": "Significant Wave Height",
                "standard_name": "sea_surface_wave_significant_height",
            }
        )

    if "wp_4060" in ds:
        ds["wp_4060"].attrs.update(
            {
                "units": "s",
                "long_name": "Mean Wave Period",
                "standard_name": "sea_surface_wave_mean_period_from_variance_spectral_density_second_frequency_moment",
            }
        )

    if "wp_peak" in ds:
        ds["wp_peak"].attrs.update(
            {
                "units": "s",
                "long_name": "Peak Wave Period",
                "standard_name": "sea_surface_wave_period_at_variance_spectral_density_maximum",
            }
        )

    if "latitude" in ds:
        ds["latitude"].attrs.update(
            {
                "units": "degrees_north",
                "long_name": "Latitude",
                "standard_name": "latitude",
            }
        )

    if "longitude" in ds:
        ds["longitude"].attrs.update(
            {
                "units": "degrees_east",
                "long_name": "Longitude",
                "standard_name": "longitude",
            }
        )

    if "frequency" in ds:
        ds["frequency"].attrs.update(
            {
                "units": "Hz",
                "long_name": "Frequency",
                "standard_name": "wave_frequency",
            }
        )

    if "Sxx" in ds:
        ds["Sxx"].attrs.update(
            {
                "units": "m^2/Hz",
                "long_name": "Eastward displacement spectral density",
            }
        )

    if "dof_Sxx" in ds:
        ds["dof_Sxx"].attrs.update(
            {
                # "units": "m^2/Hz",
                "long_name": "Eastward displacement spectral density degrees of freedom",
            }
        )

    if "Syy" in ds:
        ds["Syy"].attrs.update(
            {
                "units": "m^2/Hz",
                "long_name": "Northward displacement spectral density",
            }
        )

    if "dof_Syy" in ds:
        ds["dof_Syy"].attrs.update(
            {
                # "units": "m^2/Hz",
                "long_name": "Northward displacement spectral density degrees of freedom",
            }
        )

    if "Szz" in ds:
        ds["Szz"].attrs.update(
            {
                "units": "m^2/Hz",
                "long_name": "Vertical displacement spectral density",
                "standard_name": "sea_surface_wave_variance_spectral_density",
            }
        )

    if "dof_Szz" in ds:
        ds["dof_Szz"].attrs.update(
            {
                # "units": "m^2/Hz",
                "long_name": "Vertical displacement spectral density degrees of freedom",
            }
        )

    if "Cxy" in ds:
        ds["Cxy"].attrs.update(
            {
                "units": "m^2/Hz",
                "long_name": "East-North displacement cross-spectral density",
            }
        )

    if "dof_Cxy" in ds:
        ds["dof_Cxy"].attrs.update(
            {
                # "units": "m^2/Hz",
                "long_name": "East-North displacement cross-spectral density degrees of freedom",
            }
        )

    if "peak_direction" in ds:
        ds["peak_direction"].attrs.update(
            {
                "units": "degree",
                "standard_name": "sea_surface_wave_from_direction",
            }
        )

    if "peak_spreading" in ds:
        ds["peak_spreading"].attrs.update(
            {
                "units": "degree",
                "standard_name": "sea_surface_wave_directional_spread",
            }
        )

    if "mean_direction" in ds:
        ds["mean_direction"].attrs.update(
            {
                "units": "degree",
                "standard_name": "sea_surface_wave_from_direction",
            }
        )

    if "mean_spreading" in ds:
        ds["mean_spreading"].attrs.update(
            {
                "units": "degree",
                "standard_name": "sea_surface_wave_directional_spread",
            }
        )

    for v in ds.coords:
        if "time" in v:
            ds[v].attrs["standard_name"] = "time"
            ds[v].attrs["units_metadata"] = "leap_seconds: unknown"

    return ds
