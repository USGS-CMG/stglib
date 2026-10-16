import csv
import string

import numpy as np
import pandas as pd
import xarray as xr

from .core import qaqc, utils

    
def read_troll(filnam,skiprows,names):
    """Read data from an In-Situ Rugged TROLL 100 .csv file into an xarray Dataset.

    Parameters
    ----------
    filnam : string
        The filename

    Returns
    -------
    xarray.Dataset
        An xarray Dataset of the Rugged TROLL 100 data
    """
    troll = pd.read_csv(
        filnam,
        sep=",",
        names=names,
        engine="python",
        skiprows=skiprows,
    )

    # Clean up trailing comma columns or parsing anomalies
    troll = troll.loc[:, ~troll.columns.str.contains('^Unnamed|^Extra_Empty_Col', na=False)]

    # Read time column
    troll["DateTime"] = troll["DateTime"].astype(str).str.strip()
    date_time_format = "%m/%d/%Y %I:%M:%S %p"
    troll["time"] = pd.to_datetime(troll["DateTime"], format=date_time_format)
    troll.set_index("time", inplace=True)

    # Remove duplicate timestamps (keep first occurrence)
    duplicates = troll.index.duplicated(keep="first")
    n_duplicates = duplicates.sum()

    if n_duplicates > 0:
        print(f"Removing {n_duplicates} duplicate timestamps")
        print("Duplicate timestamps:")
        print(troll.index[duplicates])

        troll = troll.loc[~duplicates]

    # Sort timestamps chronologically
    if not troll.index.is_monotonic_increasing:
        print("Sorting timestamps chronologically")
        troll = troll.sort_index()

    print(f"Total valid records: {len(troll)}")

    return xr.Dataset(troll)


def csv_to_cdf(metadata):
    """
    Process Rugged TROLL 100 .csv file to a raw .cdf file
    """
    basefile = metadata["basefile"]
    csv_path = basefile + ".csv"

    kwargs = {
        "skiprows": get_data_start(csv_path),
        "names": get_col_names(csv_path),
    }

    ds = read_troll(csv_path, **kwargs)

    # write out metadata first, then deal exclusively with xarray attrs
    ds = utils.write_metadata(ds, metadata)

    del metadata

    ds = utils.ensure_cf(ds)
    ds = utils.shift_time(ds, 0)
    ds = drop_vars(ds)

    # --- Fetch and map header attributes here ---
    header_meta = get_header_metadata(csv_path)
    ds.attrs["serial_number"] = header_meta["serial_number"]
    ds.attrs["instrument_type"] = header_meta["instrument_type"]
    ds.attrs["fwversion"] = header_meta["fwversion"]

    cdf_filename = ds.attrs["filename"] + "-raw.cdf"
    ds.to_netcdf(cdf_filename, unlimited_dims=["time"])

    print("Finished writing data to %s" % cdf_filename)
    return ds


def get_data_start(filnam):
    """Find the first data row in a Rugged TROLL 100 export."""
    with open(filnam, encoding="utf-8-sig") as f:
        for i, line in enumerate(f):
            # Check for structural features instead of rigid spacing
            if "Date and Time" in line and "Seconds" in line:
                return i + 1

    raise ValueError("Could not find TROLL data header")


def drop_vars(ds):
    todrop = ["DateTime", "ElapsedTime_s", "Extra_Empty_Col"]
    return ds.drop_vars([x for x in todrop if x in ds])


def ds_rename_vars(ds):
    # convert from millibars to decibars
    if "Pressure_mBar" in ds:
        ds["Pressure_mBar"].values = ds["Pressure_mBar"].values / 100
        ds = ds.rename({"Pressure_mBar": "Pressure_dBar"})

    # set up dict of instrument -> EPIC variable names
    varnames = {
        "Pressure_dBar": "P_1",
        "Temp_C": "T_28",
        "Depth_m": "D_3",
    }

    # check to make sure they exist before trying to rename
    newvars = {}
    for k in varnames:
        if k in ds:
            newvars[k] = varnames[k]

    return ds.rename(newvars)


def ds_add_attrs(ds):
    # Update attributes for EPIC and STG compliance
    ds = utils.ds_coord_no_fillvalue(ds)

    ds["time"].attrs.update(
        {"standard_name": "time", "axis": "T", "long_name": "time (UTC)"}
    )

    if "T_28" in ds:
        ds["T_28"].attrs.update(
            {
                "units": "degree_C",
                "units_metadata": "temperature: on_scale",
                "long_name": "Temperature",
                "epic_code": 28,
                "standard_name": "sea_water_temperature",
            }
        )

    if "P_1" in ds:
        ds["P_1"].attrs.update(
            {
                "units": "dbar",
                "long_name": "Uncorrected pressure",
                "epic_code": 1,
                "standard_name": "sea_water_pressure",
            }
        )

    if "D_3" in ds:
        ds["D_3"].attrs.update(
            {
                "units": "m",
                "long_name": "depth below sea surface",
                "standard_name": "depth",
                "positive": "down",
            }
        )

    return ds


def get_header_metadata(filnam):
    """Extract serial number, instrument type, and firmware version from the file header."""
    metadata = {
        "serial_number": None,
        "instrument_type": None,
        "fwversion": None
    }
    
    with open(filnam, encoding="utf-8-sig") as f:
        for line in f:
            if line.startswith("Serial Number"):
                metadata["serial_number"] = line.split(",")[1].strip()
            elif line.startswith("Device,"):
                metadata["instrument_type"] = line.split(",")[1].strip()
            elif line.startswith("Firmware Version"):
                metadata["fwversion"] = line.split(",")[1].strip()
                
            # Break early if we found all three to save time
            if all(metadata.values()):
                return metadata

    # Fallback error messaging if anything critical is completely missing
    if not metadata["serial_number"]:
        raise ValueError("Could not find serial number, instrument type, or firmware version in file header.")
        
    return metadata


def strip_non_printable(strin):
    """Returns the string without non printable characters"""
    printable = set(string.printable)
    return "".join(filter(lambda x: x in printable, strin))


def get_col_names(filnam):
    """Get column names from instrument input data file."""
    with open(filnam, encoding="utf-8-sig", newline="") as f:
        rdr = csv.reader(f, delimiter=",")

        for hdrline in rdr:
            # Require both fields so we don't accidentally
            # stop at another "Date and Time" line.
            if (
                hdrline
                and any("Date and Time" in col for col in hdrline)
                and any("Seconds" in col for col in hdrline)
            ):
                break
        else:
            raise ValueError("Could not find TROLL data header")

    name_mapping = {
        "Date and Time": "DateTime",
        "Seconds": "ElapsedTime_s",
        "Pressure": "Pressure_mBar",
        "Temperature": "Temp_C",
        "Depth": "Depth_m",
    }

    colnames = []

    for raw_col in hdrline:
        # Clean units, e.g. "Temperature (C)" -> "Temperature"
        clean_name = raw_col.split(" (", 1)[0].strip()

        if clean_name in name_mapping:
            colnames.append(name_mapping[clean_name])
        elif clean_name == "":
            colnames.append("Extra_Empty_Col")
        else:
            colnames.append(
                strip_non_printable(clean_name).replace(" ", "_")
            )

    return colnames


def cdf_to_nc(cdf_filename, atmpres=False, salwtemp=None):
    """
    Load a raw .cdf file and generate a processed .nc file
    """
    ds = xr.open_dataset(cdf_filename)

    # remove units in case we change and we can use larger time steps
    ds.time.encoding.pop("units")

    # Clip data to in/out water times or via good_ens
    ds = utils.clip_ds(ds)

    # rename variables
    ds = ds_rename_vars(ds)

    if atmpres:
        ds = utils.atmos_correct(ds, atmpres)

    ds = utils.create_z(ds)
    ds = utils.create_water_level_var(ds, salwtemp=salwtemp)
    ds = utils.create_filtered_water_level_var(ds)
    ds = qaqc.call_qaqc(ds)
    ds = ds_add_attrs(ds)
    ds = utils.add_min_max(ds)
    ds = utils.add_start_stop_time(ds)
    ds = utils.add_delta_t(ds)
    ds = utils.ds_add_lat_lon(ds)

    if "vert_dim" in ds.attrs:
        vdim = ds.attrs["vert_dim"]
        if ds.attrs["vert_dim"] != "z":
            ds[vdim].attrs["axis"] = "Z"
            del ds["z"].attrs["axis"]

    # Write to .nc file
    print("Writing cleaned/trimmed data to .nc file")
    nc_filename = ds.attrs["filename"] + ".nc"

    ds.to_netcdf(
        nc_filename,
        unlimited_dims=["time"],
        encoding={"time": {"dtype": "i4"}},
    )
    utils.check_compliance(nc_filename, conventions=ds.attrs["Conventions"])
    print("Done writing netCDF file", nc_filename)

    return ds
