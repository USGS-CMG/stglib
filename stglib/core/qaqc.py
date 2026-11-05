import operator
import re
import warnings

import numpy as np
import scipy.signal
import xarray as xr

from . import filter, utils


def call_qaqc(ds, fill_funcs=None):
    """Run all QAQC functions. Only those called in the yaml file will be implemented.  If you add a new QAQC function, be sure to add it here too.

    Parameters
    ----------
    ds : xarray.Dataset
        The dataset to QAQC.
    fill_funcs : callable or list of callables, optional
        Instrument-specific fill/screening functions, used by velocity profilers
    """

    if fill_funcs is None:
        fill_funcs = []
    elif callable(fill_funcs):
        fill_funcs = [fill_funcs]

    raw_vars = snapshot_raw_vars(ds)

    for var in ds.data_vars:

        ds = utils.var_comment(ds, var)

        ds = filter.apply_butter_filt(ds, var)
        ds = filter.apply_med_filt(ds, var)

        ds = trim_med_diff(ds, var)
        ds = trim_med_diff_pct(ds, var)

        ds = trim_min_diff(ds, var)
        ds = trim_min_diff_pct(ds, var)

        ds = trim_max_diff(ds, var)
        ds = trim_max_diff_pct(ds, var)

        ds = trim_maxabs_diff(ds, var)
        ds = trim_maxabs_diff_2d(ds, var)

        ds = trim_max_blip(ds, var)
        ds = trim_max_blip_pct(ds, var)

        ds = trim_std_ratio(ds, var)
        ds = trim_max_std(ds, var)

        ds = trim_warmup(ds, var)

        ds = trim_min(ds, var)
        ds = trim_max(ds, var)

        ds = trim_bad_ens(ds, var)
        ds = trim_bad_ens_indiv(ds, var)

        ds = trim_single_bins(ds, var)

    # instrument-specific fills
    for fill_func in fill_funcs:
        ds = fill_func(ds)

    for var in ds.data_vars:
        ds = trim_mask_expr(ds, var)  # re-run and check for masking

    for var in ds.data_vars:
        ds = trim_mask(ds, var)  # re-run and check for masking

    for var in ds.data_vars:
        ds = trim_by_any(ds, var)  # re-run and trim by other variables as necessary
        ds = trim_fliers(ds, var)

    ds = add_raw_vars(ds, raw_vars)

    ds = drop_vars(ds)

    return ds


def snapshot_raw_vars(ds):
    """Snapshot variables we want to keep as raw (via keep_raw_vars)"""
    raw_vars = {}

    if "keep_raw_vars" not in ds.attrs:
        return raw_vars

    keepvars = ds.attrs["keep_raw_vars"]
    if not isinstance(keepvars, list):
        keepvars = [keepvars]

    for var in keepvars:
        if var not in ds:
            warnings.warn(
                f"keep_raw_vars requested raw copy of {var} but {var} is not in the Dataset; skipping"
            )
            continue

        rawvar = f"{var}_raw"
        if rawvar in ds:
            warnings.warn(
                f"keep_raw_vars requested raw copy of {var} but {rawvar} already exists in the Dataset; skipping"
            )
            continue

        da = ds[var].copy(deep=True)

        da.attrs = dict(ds[var].attrs)
        for attr in ["note", "minimum", "maximum"]:
            da.attrs.pop(attr, None)

        if "long_name" in da.attrs:
            da.attrs["long_name"] = f"{da.attrs['long_name']} (raw, no QAQC)"

        cautiontxt = f"Raw data with no QAQC screening applied. Use with caution. See {var} for a version with QAQC applied."
        if da.attrs.get("comment"):
            da.attrs["comment"] = f"{cautiontxt} {da.attrs['comment']}"
        else:
            da.attrs["comment"] = cautiontxt

        raw_vars[rawvar] = da

    return raw_vars


def add_raw_vars(ds, raw_vars):
    """Add the preserved raw (un-QAQC'd) variables back into the Dataset."""
    for rawvar, da in raw_vars.items():
        ds[rawvar] = da
        source = rawvar[: -len("_raw")]
        ds = utils.insert_history(
            ds,
            f"Created raw copy of {source} as {rawvar} at user request via keep_raw_vars.",
        )

    return ds


def trim_single_bins(ds, var):
    """Remove isolated single velocity bins (profiler-specific, gated by attr)."""
    if var + "_trim_single_bins" in ds.attrs:
        print(f"{var}: Trimming single velocity bins")

        singlebins = (~ds[var].isnull()).sum(dim="z") != 1
        ds[var] = ds[var].where(singlebins)

        notetxt = f"Single {var} velocity bins removed. "

        ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_min(ds, var):
    if var + "_min" in ds.attrs:
        cond = ds[var] >= ds.attrs[var + "_min"]
        affected = cond.size - cond.sum() - ds[var].isnull().sum()
        ds[var] = ds[var].where(cond)

        notetxt = f"Values filled where less than {ds.attrs[var + '_min']} units; {affected.values} values affected. "

        ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_max(ds, var):
    if var + "_max" in ds.attrs:
        cond = ds[var] <= ds.attrs[var + "_max"]
        affected = cond.size - cond.sum() - ds[var].isnull().sum()
        ds[var] = ds[var].where(cond)

        notetxt = f"Values filled where greater than {ds.attrs[var + '_max']} units; {affected.values} values affected. "

        ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_min_diff(ds, var):
    if var + "_min_diff" in ds.attrs:
        cond = np.ediff1d(ds[var].squeeze(), to_begin=0) < ds.attrs[var + "_min_diff"]
        affected = cond.sum().values
        ds[var] = ds[var].where(~cond)

        notetxt = f"Values filled where data decreases by more than {ds.attrs[var + '_min_diff']} units in a single time step; {affected} values affected. "

        ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_min_diff_pct(ds, var):
    if var + "_min_diff_pct" in ds.attrs:
        cond = (
            100
            * np.ediff1d(ds[var].squeeze(), to_begin=0)
            / np.roll(ds[var].squeeze(), 1)
            < ds.attrs[var + "_min_diff_pct"]
        )
        affected = cond.sum().values
        ds[var] = ds[var].where(~cond)

        notetxt = f"Values filled where data decreases by more than {ds.attrs[var + '_min_diff_pct']} percent in a single time step; {affected} values affected. "

        ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_max_diff(ds, var):
    if var + "_max_diff" in ds.attrs:
        cond = np.ediff1d(ds[var].squeeze(), to_begin=0) > ds.attrs[var + "_max_diff"]
        affected = cond.sum().values
        ds[var] = ds[var].where(~cond)

        notetxt = f"Values filled where data increases by more than {ds.attrs[var + '_max_diff']} units in a single time step; {affected} values affected. "

        ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_max_diff_pct(ds, var):
    if var + "_max_diff_pct" in ds.attrs:
        cond = (
            100
            * np.ediff1d(ds[var].squeeze(), to_begin=0)
            / np.roll(ds[var].squeeze(), 1)
            > ds.attrs[var + "_max_diff_pct"]
        )
        affected = cond.sum().values
        ds[var] = ds[var].where(~cond)

        notetxt = f"Values filled where data increases by more than {ds.attrs[var + '_max_diff_pct']} percent in a single time step; {affected} values affected. "

        ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_med_diff(ds, var):

    if var + "_med_diff" in ds.attrs:
        # list all dims for the variable to determine which dim is best to apply the medfilt
        dim_list = list(ds[var].dims)

        if "kernel_size" in ds.attrs:
            # check that the kernel_size is correct length, has correct inputs, and is a list
            # start by checking if it is only one int. Ex: ds.attrs["kernel_size"] = 7
            if isinstance(ds.attrs["kernel_size"], int):
                # make into list if it is only one value so we can add a dimension to the list next
                ds.attrs["kernel_size"] = [ds.attrs["kernel_size"]]

            if len(ds.attrs["kernel_size"]) == 1:
                # now add dimension to kernel_size
                if "sample" in dim_list:
                    # make dimension "sample" if that is in dim list (burst data)
                    kernel_size = ["sample"] + ds.attrs["kernel_size"]
                else:
                    # make dimension "time" if sample is not in dim list (continuous data)
                    kernel_size = ["time"] + ds.attrs["kernel_size"]

            # next check if user specified a dim and a size for kernel_size. Ex: ds.attrs["kernel_size"] = ['time', 7]
            elif len(ds.attrs["kernel_size"]) == 2:
                # check that inputted dim is actually a dim
                # check if kernel_size is an integer
                if ds.attrs["kernel_size"][0] in dim_list and isinstance(
                    ds.attrs["kernel_size"][1], int
                ):
                    kernel_size = ds.attrs["kernel_size"]

                # check if kernel_size is a string
                elif ds.attrs["kernel_size"][0] in dim_list and isinstance(
                    ds.attrs["kernel_size"][1], str
                ):
                    # convert kernel size to integer if it is a string
                    kernel_size = ds.attrs["kernel_size"]
                    kernel_size[1] = int(kernel_size[1])
                else:
                    # if not correct size and inputs, warn user and skip trim_med_diff
                    warnings.warn(
                        "kernel_size not inputted correctly in yaml, cannot apply med_diff. Make sure kernel_size = ['dim', kernel size]. Example kernel_size: ['time', 5]."
                    )
                    return ds

            else:
                # if not correct size and inputs, warn user and skip trim_med_diff
                warnings.warn(
                    "kernel_size not inputted correctly in yaml, cannot apply med_diff. Make sure kernel_size = ['dim', kernel size]. Example kernel_size: ['time', 5]."
                )
                return ds

        else:
            # if no kernel_size specified, default to using 5 point window over "sample" or "time" dim, depending if burst or continuous data
            if "sample" in dim_list:
                # make dimension "sample" if that is in dim list (burst data)
                kernel_size = ["sample", 5]
            else:
                # make dimension "time" if sample is not in dim list (continuous data)
                kernel_size = ["time", 5]

        # apply the specified kernel_size over the chosen dim in ds.attrs["kernel_size"]
        # all other dims will have a kernel size of 1 so the med_filt is not applied across those dims
        kernel_size = [1 if i != kernel_size[0] else kernel_size[1] for i in dim_list]

        # apply medfilt to variable
        filtered = scipy.signal.medfilt(ds[var], kernel_size)

        # Check for NaNs in variable; raise NaN warning if present
        if ds[var].isnull().any():
            nnans = ds[var].isnull().sum().item()
            nan_note = f"{var} contains {nnans} NaNs and may affect quality of despiking using med_diff tool. Check frequency and locations of NaNs."
            print(nan_note)
            # Verify NaNs in ds[var] are transferred to filtered. Signal.medfilt can convert trailing NaNs at end of burst to zeros or other values. This wouldn't affect the difference calculation, but we should still fill any converted nans to zero, back to nans.
            filtered = np.where(~np.isnan(ds[var].values), filtered, np.nan)

        # compare var to filtered and see if it satisfies the threshold
        bads = np.abs(ds[var] - filtered) > ds.attrs[var + "_med_diff"]
        affected = bads.sum()
        # use .where() instead of boolean indexing so it works with burst shaped data; tilde used so .where() keeps data when not indexed by "bads" and replaces "bads" with nan
        ds[var] = ds[var].where(~(bads), np.nan)

        notetxt = f"Values filled where difference between {max(kernel_size)}-point median filter (over '{dim_list[np.argmax(kernel_size)]}' dimension) and original values is greater than {ds.attrs[var + '_med_diff']}; signal.medfilt 'kernel_size' parameter input = {kernel_size}; {affected.values} values affected. "

        ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_med_diff_pct(ds, var):
    if var + "_med_diff_pct" in ds.attrs:
        if "kernel_size" in ds.attrs:
            kernel_size = ds.attrs["kernel_size"]
        else:
            kernel_size = 5
        filtered = scipy.signal.medfilt(ds[var], kernel_size=kernel_size)
        bads = (
            100 * np.abs(ds[var] - filtered) / ds[var] > ds.attrs[var + "_med_diff_pct"]
        )
        affected = bads.sum()
        ds[var][bads] = np.nan

        notetxt = f"Values filled where percent difference between {kernel_size}-point median filter and original values is greater than {ds.attrs[var + '_med_diff_pct']}; {affected.values} values affected. "

        ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_bad_ens(ds, var):
    if var + "_bad_ens" in ds.attrs:
        inc = np.arange(0, len(ds.attrs[var + "_bad_ens"]), 2)
        for n in inc:
            print(
                f"{var}: Trimming using bad_ens {ds.attrs[var + '_bad_ens'][n : n + 2]!s}"
            )
            if isinstance(ds.attrs[var + "_bad_ens"][n], str):
                bads = (ds["time"] >= np.datetime64(ds.attrs[var + "_bad_ens"][n])) & (
                    ds["time"] <= np.datetime64(ds.attrs[var + "_bad_ens"][n + 1])
                )
                ds[var] = ds[var].where(~bads)
            else:
                bads = np.full(ds[var].shape, False)
                bads[
                    np.arange(
                        ds.attrs[var + "_bad_ens"][n], ds.attrs[var + "_bad_ens"][n + 1]
                    )
                ] = True
                ds[var][bads] = np.nan

            affected = int(np.sum(bads))

            notetxt = f"Data clipped using bad_ens values of {ds.attrs[var + '_bad_ens']}; {affected} values affected. "

            ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_bad_ens_indiv(ds, var):
    # a list of individual bad points, not a list of ranges
    if var + "_bad_ens_indiv" in ds.attrs:
        trmvars = ds.attrs[var + "_bad_ens_indiv"]

        if not isinstance(trmvars, list):  # make sure it is a list before looping
            trmvars = [trmvars]

        for x in trmvars:
            if isinstance(x, str):
                bads = ds["time"] == np.datetime64(x)
                ds[var] = ds[var].where(~bads)
            else:
                bads = np.full(ds[var].shape, False)
                bads[x] = True
                ds[var] = ds[var].where(~bads)

        notetxt = f"Data clipped using bad_ens_indiv values of {ds.attrs[var + '_bad_ens_indiv']!s}. "

        ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_by_any(ds, var):
    attrlist = []
    for a in ds.attrs:
        if "trim_by" in a:
            attrlist.append(a)

    for a in attrlist:
        if a in ds.attrs and ds.attrs[a].lower() == "true" and var in ds:
            # xarray doesn't support writing attributes as booleans
            if f"{a}_exclude" in ds.attrs and var in ds.attrs[f"{a}_exclude"]:
                pass
            else:
                trimvar = a.split("trim_by_")[-1]
                print(f"{var}: Trimming using valid {trimvar} threshold")
                ds[var] = ds[var].where(~ds[trimvar].isnull())

                if var != trimvar:
                    notetxt = f"Values filled using valid {trimvar} threshold. "

                    ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_max_std(ds, var):
    if var + "_max_std" in ds.attrs:
        if var + "_std" in ds.data_vars:  # check to see that std var exists
            varstd = var + "_std"
            cond = ds[varstd] > ds.attrs[var + "_max_std"]
            affected = cond.sum()
            ds[var] = ds[var].where(~cond)

            notetxt = f"Values filled where standard deviation greater than {ds.attrs[var + '_max_std']} units; {affected.values} values affected. "

            ds = utils.insert_note(ds, var, notetxt)

        else:
            print(
                f"{var}_std does not exist was NOT able to trim using maximum standard deviation method"
            )

    return ds


def trim_max_blip(ds, var):
    """trim short-lived maximum "blips", values that increase and then immediately decrease at the next time step"""
    if var + "_max_blip" in ds.attrs:
        cond = (
            np.ediff1d(ds[var].squeeze(), to_begin=0) > ds.attrs[var + "_max_blip"]
        ) & (np.ediff1d(ds[var].squeeze(), to_end=0) < -ds.attrs[var + "_max_blip"])
        affected = cond.sum().values
        ds[var] = ds[var].where(~cond)

        notetxt = f"Values filled where data blips by more than {ds.attrs[var + '_max_blip']} units in a single time step; {affected} values affected. "

        ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_max_blip_pct(ds, var):
    """trim short-lived maximum "blips", values that increase and then immediately decrease at the next time step"""
    if var + "_max_blip_pct" in ds.attrs:
        cond = (
            100
            * np.ediff1d(ds[var].squeeze(), to_begin=0)
            / np.roll(ds[var].squeeze(), 1)
            > ds.attrs[var + "_max_blip_pct"]
        ) & (
            100
            * np.ediff1d(ds[var].squeeze(), to_end=0)
            / np.roll(ds[var].squeeze(), -1)
            < -ds.attrs[var + "_max_blip_pct"]
        )
        affected = cond.sum().values
        ds[var] = ds[var].where(~cond)

        notetxt = f"Values filled where data blips by more than {ds.attrs[var + '_max_blip_pct']} percent in a single time step; {affected} values affected. "

        ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_fliers(ds, var):
    """trim "fliers", single (or more) presumably bad data points unconnected to other, good data points"""

    def find_fliers(ds_ma):
        ds_ma[np.isnan(ds_ma)] = np.ma.masked
        for b in np.ma.clump_unmasked(ds_ma):
            if b.stop - b.start <= num:
                ds_ma[b] = np.nan
        ds_ma = ds_ma.filled()

        cond = np.isfinite(ds_ma)

        return cond

    if var + "_fliers" in ds.attrs:

        num = ds.attrs[var + "_fliers"]

        if ds[var].ndim == 1 and "time" in ds[var].dims:

            ds_ma = np.ma.masked_array(ds[var].values.copy(), fill_value=np.nan)

            cond = find_fliers(ds_ma)

        elif ds[var].ndim == 2 and "time" in ds[var].dims and "sample" in ds[var].dims:
            # need to create empty bool array of the same dims as ds[var]
            cond = xr.full_like(ds[var], False, dtype="bool")
            cond.attrs.clear()

            # need to apply for individual bursts because ma.clump_unmasked only supports 1-d arrays
            for k in ds["time"]:

                ds_ma = np.ma.masked_array(
                    ds[var].sel(time=k).values.copy(), fill_value=np.nan
                )

                cond_burst = find_fliers(ds_ma)

                # insert bool array of each burst into full multidimensional bool array (cond)
                cond.loc[{"time": k}] = cond_burst

        else:
            warnings.warn(
                f"Not able to apply trim_fliers  because only ('time') and ('sample','time') dimensions are handled. {var} dims are {ds[var].dims}"
            )

            return ds

        affected = cond.size - cond.sum() - ds[var].isnull().sum()

        ds[var] = ds[var].where(cond)

        notetxt = f"Fliers of {ds.attrs[var + '_fliers']} or fewer points removed; {affected.values} values affected. "

        ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_maxabs_diff_2d(ds, var):
    """trim values in a 2D DataArray when the absolute value of the increase is greater than a specified amount"""

    if var + "_maxabs_diff_2d" in ds.attrs:
        try:
            dim1 = ds.attrs[var + "_maxabs_diff_2d"][0]
            val1 = float(ds.attrs[var + "_maxabs_diff_2d"][1])
            dim2 = ds.attrs[var + "_maxabs_diff_2d"][2]
            val2 = float(ds.attrs[var + "_maxabs_diff_2d"][3])

            print(
                f"{var}: Trimming using maximum absolute diff of 2d variable with [dim, val] pairs [{dim1}, {val1}, {dim2}, {val2}]"
            )

            bads1 = np.abs(ds[var].diff(dim=dim1, label="upper")) >= val1
            bads2 = np.abs(ds[var].diff(dim=dim2, label="upper")) >= val2

            # pad bads mask for first element along dim so not set to all NaNs
            padding1 = xr.zeros_like(ds[var].isel({dim1: 0})).astype(bool)
            bads1 = xr.concat([padding1, bads1], dim=dim1)

            padding2 = xr.zeros_like(ds[var].isel({dim2: 0})).astype(bool)
            bads2 = xr.concat([padding2, bads2], dim=dim2)

            ds[var] = ds[var].where(~bads1)
            ds[var] = ds[var].where(~bads2)

            notetxt = f"Values filled where data increases by more than {val1} units (absolute) along {dim1} dim, and {val2} units along {dim2} dim. "
            ds = utils.insert_note(ds, var, notetxt)
        except ValueError as e:
            e.add_note(
                f"Values for {var}_maxabs_diff_2d not in required format [dim1(str), val1(float), dim2(str), val2(float)]. No maxabs_diff_2d trimming was done!!"
            )
            raise

    return ds


def trim_mask(ds, var):
    """trim values using other variable(s) as mask"""
    if var + "_mask" in ds.attrs:
        trmvars = ds.attrs[var + "_mask"]

        if not isinstance(trmvars, list):  # make sure it is a list before looping
            trmvars = [trmvars]

        for trimvar in trmvars:
            if "beam" in ds[trimvar].dims:
                for bm in ds["beam"].values:
                    cond = ~ds[trimvar].sel(beam=bm).isnull()
                    affected = cond.size - cond.sum() - ds[var].isnull().sum()
                    ds[var] = ds[var].where(cond)

                    notetxt = f"Values filled using {trimvar} beam {bm} mask; {affected.values} values affected. "
                    ds = utils.insert_note(ds, var, notetxt)

            else:
                cond = ~ds[trimvar].isnull()
                affected = ((~cond) & ds[var].notnull()).sum()
                ds[var] = ds[var].where(cond)

                notetxt = f"Values filled using {trimvar} mask; {affected.values} values affected. "
                ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_mask_expr(ds, var):
    """
    Trim values based on an expression containing another variable.
    For example, in the config yaml:

    Turb_mask_expr: "P_1ac < 0.1"

    will mask/nan all Turb data where P_1ac is less than 0.1
    """
    operator_map = {
        ">": operator.gt,
        "<": operator.lt,
        ">=": operator.ge,
        "<=": operator.le,
        "==": operator.eq,
        "!=": operator.ne,
    }

    def evaluate_mask_expr(ds, expression):
        # remove parentheses
        expression = expression.replace("(", "").replace(")", "")
        parts = expression.split()

        if len(parts) != 3:
            raise ValueError("Invalid mask expression string format")

        left = ds[parts[0]]
        operator_str = parts[1]

        # check for "nan"
        if parts[2].lower() == "nan":
            right = False
        elif parts[2].lower() != "nan":
            right = float(parts[2])

        if operator_str in operator_map and right is not False:
            return operator_map[operator_str](left, right)
        elif right is False:
            return ds[parts[0]].isnull()
        else:
            raise ValueError(
                f"Unsupported operator {operator_str}; supported operators are {[x for x in operator_map]}"
            )

    if f"{var}_mask_expr" in ds.attrs:
        mask = ds.attrs[f"{var}_mask_expr"]
        if isinstance(mask, str):
            mask = [mask]

        # add comma before conditional operators
        mask[0] = mask[0].replace("|", ",|").replace("&", ",&")
        # split at commas before '&' and before '|'
        mask = re.split(",", mask[0])

        cond = evaluate_mask_expr(ds, mask[0])
        mask_note = mask[0]

        # add to condition if "&" and "|" are present in var_mask_expr
        if len(mask) > 0:
            for n in np.arange(1, len(mask)):
                if "&" in mask[n]:
                    mask_note = mask_note + mask[n]
                    mask[n] = mask[n].replace("&", "")
                    new_cond = evaluate_mask_expr(ds, mask[n])
                    cond = np.logical_and(cond, new_cond)
                elif "|" in mask[n]:
                    mask_note = mask_note + mask[n]
                    mask[n] = mask[n].replace("|", "")
                    new_cond = evaluate_mask_expr(ds, mask[n])
                    cond = np.logical_or(cond, new_cond)

        affected = cond.sum()
        ds[var] = ds[var].where(~cond)

        notetxt = f"Values filled using mask of '{mask_note}'; {affected.values} values affected. "
        ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_maxabs_diff(ds, var):
    if var + "_maxabs_diff" in ds.attrs:
        if "sample" in ds[var].dims:
            cond = (
                np.abs(ds[var].diff(dim="sample", label="upper"))
                >= ds.attrs[var + "_maxabs_diff"]
            )
            affected = cond.sum()
            val = ds.attrs[var + "_maxabs_diff"]

            # pad bads mask for first element along dim so not set to all NaNs
            padding = xr.zeros_like(ds[var].isel({"sample": 0})).astype(bool)
            cond = xr.concat([padding, cond], dim="sample")
            ds[var] = ds[var].where(~cond)

        else:
            val = ds.attrs[var + "_maxabs_diff"]
            cond = (
                np.abs(np.ediff1d(ds[var].squeeze(), to_begin=0))
                > ds.attrs[var + "_maxabs_diff"]
            )
            affected = cond.sum().values
            ds[var] = ds[var].where(~cond)

        notetxt = f"Values filled where data increases or decreases by more than {val} units in a single time step; {affected} values affected. "

        ds = utils.insert_note(ds, var, notetxt)

    return ds


def trim_std_ratio(ds, var):
    """trim values using ratio of standard deviation value to variable value (requires var_std to exists)"""
    if var + "_std_ratio" in ds.attrs:
        if var + "_std" in ds.data_vars:  # check to see that std var exists
            print(
                f"{var}: Trimming using standard deviation ratio of {ds.attrs[var + '_std_ratio']}"
            )

            varstd = var + "_std"
            cond = ds[varstd] / ds[var] > ds.attrs[var + "_std_ratio"]
            affected = cond.sum()
            ds[var] = ds[var].where(~cond)

            notetxt = f"Values filled where standard deviation ratio threshold of {ds.attrs[var + '_std_ratio']} was exceeded; {affected.values} values affected. "

            ds = utils.insert_note(ds, var, notetxt)

        else:
            raise ValueError(
                f"User specified {ds.attrs[var + '_std_ratio']=} but {var}_std does not exist. Was not able to trim using standard deviation ratio method"
            )

    return ds


def trim_warmup(ds, var):
    if var + "_warmup_samples" in ds.attrs:
        if "sample" in ds[var].coords:
            ds[var] = ds[var].where(ds["sample"] > ds.attrs[var + "_warmup_samples"])
            notetxt = f"Removed {ds.attrs[var + '_warmup_samples']} samples at the beginning of each burst. "

            ds = utils.insert_note(ds, var, notetxt)
        else:
            raise ValueError(
                f"User specified {ds.attrs[var + '_warmup_samples']=} but {var=} does not have coordinates that include samples."
            )

    return ds


def drop_vars(ds):
    """Remove variables in the final Dataset as specified by the user"""
    dropped = []
    if "drop_vars" in ds.attrs:
        drpvars = ds.attrs["drop_vars"]
        if not isinstance(drpvars, list):  # make sure it is a list before looping
            drpvars = [drpvars]
        for k in drpvars:
            if k in ds:
                ds = ds.drop_vars(k)
                dropped.append(k)
            else:
                warnings.warn(f"{k} not in dataset, cannot drop")
        if dropped:
            print(f"Dropped {dropped} from dataset at user request")

    return ds
