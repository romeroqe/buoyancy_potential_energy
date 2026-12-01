import gsw
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

def _twin(ax, x, z, label, **line):
    tw = ax.twiny()
    tw.plot(x, z, **line)
    tw.set_xlabel(label)
    return tw

def _bli_from_profile(z, bpe, mld):
    ok = np.isfinite(z) & np.isfinite(bpe)
    if not np.isfinite(mld) or not ok.any():
        return np.nan
    return np.interp(mld, z[ok], bpe[ok], left=np.nan, right=np.nan)

def _fmt(v):
    return f"{v:.0f}" if abs(v) >= 100 else f"{v:.3g}"

def _from_results(results):
    if not isinstance(results, (list, tuple)):
        raise TypeError("Expected the output of barrier_layer_insulation or a list of outputs")
    if len(results) == 6 and isinstance(results[5], pd.DataFrame):
        mld, ild, blt, _, _, df = results
        return [df], [blt], [mld], [ild]
    if len(results) == 6 and isinstance(results[5], list) and all(isinstance(d, pd.DataFrame) for d in results[5]):
        mld, ild, blt, _, _, df = results
        return list(df), list(blt), list(mld), list(ild)
    out = ([], [], [], [])
    for r in results:
        for acc, values in zip(out, _from_results(r)):
            acc.extend(values)
    return out

def plot_bli(df, blt=None, mld=None, ild=None, nrows=None, ncols=None, title=None, ylim=None, figsize=None, full=False, **kwargs):
    """
    Figure of the Barrier Layer Insulation (BLI) from the results of barrier_layer_insulation

    Parameters
    ----------
    df: Profile (DataFrame) returned by barrier_layer_insulation, or a list of profiles.
        It can also be the output of barrier_layer_insulation as is, or a list of outputs,
        in which case blt, mld and ild are not needed
    blt: Barrier layer thickness (m), or a list with one value per profile
    mld: Mixed layer depth (m), or a list with one value per profile
    ild: Isothermal layer depth (m), or a list with one value per profile
    nrows: Number of rows of axes (default None, computed from ncols)
    ncols: Number of columns of axes (default None, computed from nrows)
    title: Title of each axis, as a string or a list with one title per profile (default None)
    ylim: Limits of the depth axis (m), e.g. (1500, 0) (default None, from the deepest level to 0)
    figsize: Figure size in inches (default None, 4 x 5 per axis, or 4 x 6.5 if full=True)
    full: If True, N2, Conservative Temperature and Absolute Salinity are also drawn,
          as in the figure of the manuscript (default False)
    **kwargs: Additional arguments for matplotlib.pyplot.subplots (layout="constrained" by default)

    Returns
    -------
    fig: Matplotlib figure
    axs: Axes of the BPE profiles, as returned by matplotlib.pyplot.subplots: a single Axes
         for one profile, or an array of Axes with the nrows x ncols distribution

    Notes
    -----
    If neither nrows nor ncols is given, all axes are placed in a single row. Unused axes are removed.
    The twin axes (sigma-0, N2, Conservative Temperature and Absolute Salinity) are available in fig.axes.
    The units of the BPE axis (J m-3 or J kg-1) are taken from the units stored by
    barrier_layer_insulation in df.attrs["bpe_units"].
    The value of the BLI (BPE at the MLD) is shown in the legend. It is taken from the profile, which has the MLD level inserted, so it matches the bli
    returned by barrier_layer_insulation. It is not drawn when the BLT is NaN.
    """
    if blt is None and mld is None and ild is None:
        dfs, blts, mlds, ilds = _from_results(df)
    elif blt is None or mld is None or ild is None:
        raise ValueError("blt, mld and ild must be given together, or pass the output of barrier_layer_insulation as df")
    elif isinstance(df, pd.DataFrame):
        dfs, blts, mlds, ilds = [df], [blt], [mld], [ild]
    else:
        dfs, blts, mlds, ilds = list(df), list(blt), list(mld), list(ild)

    n = len(dfs)
    if n == 0:
        raise ValueError("At least one profile is required")
    if not len(blts) == len(mlds) == len(ilds) == n:
        raise ValueError("df, blt, mld and ild must have the same length")

    titles = [title] * n if title is None or isinstance(title, str) else list(title)
    if len(titles) != n:
        raise ValueError("title must be a string or have the same length as df")

    if nrows is None and ncols is None:
        nrows, ncols = 1, n
    elif nrows is None:
        nrows = int(np.ceil(n / ncols))
    elif ncols is None:
        ncols = int(np.ceil(n / nrows))
    if nrows * ncols < n:
        raise ValueError(f"nrows * ncols ({nrows * ncols}) must be at least the number of profiles ({n})")

    kwargs.setdefault("layout", "constrained")
    fig, axs = plt.subplots(nrows, ncols, figsize=figsize or (4 * ncols, (6.5 if full else 5) * nrows), **kwargs)
    flat = np.atleast_1d(axs).ravel()

    for ax, d, b, m, i, t in zip(flat, dfs, blts, mlds, ilds, titles):
        z = d["z"]
        ax.fill_betweenx(
            z, d["bpe"], where=(z >= m) & (z <= i), color="orange", alpha=0.1,
            label=f"BLT = {b:.0f} m" if np.isfinite(b) else "_nolegend_"
        )
        ax.plot(d["bpe"], z, c="sienna", ls="--")
        per_mass = d.attrs.get("bpe_units") == "J kg-1"
        units = r"J kg$^{-1}$" if per_mass else r"J m$^{-3}$"
        ax.set_xlabel(f"BPE ({units})", color="sienna")

        bli = _bli_from_profile(z.values, d["bpe"].values, m) if np.isfinite(b) else np.nan
        if np.isfinite(bli):
            ax.plot([], [], " ", label=f"BLI = {_fmt(bli)} {units}")

        extra = full and not d.empty
        if extra:
            lat = d["latitude"].values
            N2, p_mid = gsw.Nsquared(d["asal"].values, d["ctemp"].values, d["pres"].values, lat)
            ax_n2 = _twin(ax, N2 / 1e-4, -gsw.z_from_p(p_mid, lat[0]), r"N$^2$ (10$^{-4}$ rad$^2$ s$^{-2}$)", c="tab:green", lw=0.5)
            ax_n2.xaxis.set_major_formatter(mticker.ScalarFormatter(useMathText=True))
            ax_n2.ticklabel_format(style="sci", axis="x", scilimits=(0, 0))
            ax_n2.spines.bottom.set_position(("outward", 35))
            ax_n2.xaxis.set_ticks_position("bottom")
            ax_n2.xaxis.set_label_position("bottom")

        top = _twin(ax, d["rho"], z, r"$\sigma_0$ (kg m$^{-3}$)", c="black")

        if extra:
            ax_ct = _twin(ax, d["ctemp"], z, r"$\Theta$ (°C)", c="red", ls="-.")
            ax_ct.spines.top.set_position(("outward", 35))
            top = _twin(ax, d["asal"], z, r"S$_{A}$ (g kg$^{-1}$)", c="blue", ls=":")
            top.spines.top.set_position(("outward", 70))
            for a, c in [(ax, "sienna"), (ax_n2, "tab:green"), (ax_ct, "red"), (top, "blue")]:
                a.xaxis.label.set_color(c)
                a.tick_params(axis="x", colors=c)

        if np.isfinite(m):
            top.axhline(m, c="black", lw=1, label="MLD = {:.0f} m".format(m))
        if np.isfinite(i):
            top.axhline(i, c="red", lw=1, label="ILD = {:.0f} m".format(i))

        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = top.get_legend_handles_labels()
        if h1 or h2:
            top.legend(h2 + h1, l2 + l1, loc="center right")

        if ylim is not None:
            ax.set_ylim(ylim)
        elif np.isfinite(z).any():
            ax.set_ylim(np.nanmax(z), 0)
        else:
            ax.invert_yaxis()

        if t is not None:
            ax.set_title(t, fontweight="bold")

    for ax in flat[n:]:
        ax.remove()

    return fig, axs
