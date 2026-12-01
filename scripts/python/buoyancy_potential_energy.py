import os
import gsw
import numpy as np
import pandas as pd
from scipy import interpolate

if __package__:
    from ._helpers import compute_ild_mld, load_profile
else:  # Direct import with scripts/python on sys.path
    from _helpers import compute_ild_mld, load_profile

def buoyancy_potential_energy(p, SA, CT, Peq, interp=True):
    """
    Buoyancy Potential Energy from accurate energetic formulations

    Parameters
    ----------
    p: Sea pressure (dbar)
    SA: Absolute Salinity (g kg-1)
    CT: Conservative Temperature (°C)
    Peq: Pressure of the equilibrium position of the parcel (dbar)
    interp: If True, Peq is inserted into the pressure vector and SA, CT are
            linearly interpolated to ensure exact thermodynamic consistency (default True)

    Returns
    -------
    BPE_mass: BPE per unit mass (J kg-1)
    BPE_volume: BPE per unit volume (J m-3)
    p: Pressure
    
    Notes
    -----
    TEOS-10 implementation for BPE follows https://doi.org/10.5194/egusphere-2025-3359-RC1
    """
    p = np.asarray(p)
    SA = np.asarray(SA)
    CT = np.asarray(CT)

	# If there is no data at Peq, it is interpolated
    if interp and not np.any(np.isclose(p, Peq)):
        p_ext = np.sort(np.append(p, Peq))
        SA = np.interp(p_ext, p, SA)
        CT = np.interp(p_ext, p, CT)
        p = p_ext

    idx = np.where(np.isclose(p, Peq))[0]
    if idx.size == 0:
        izref = np.argmin(np.abs(p - Peq))
    else:
        izref = idx[0]

    SA_eq = SA[izref]
    CT_eq = CT[izref]
    Peq = p[izref]

    # Computation of BPE
    e1 = gsw.enthalpy(SA_eq, CT_eq, p)
    e2 = gsw.enthalpy(SA_eq, CT_eq, Peq)
    e3 = gsw.enthalpy(35.16504, 0, p)
    e4 = gsw.enthalpy(35.16504, 0, Peq)

    gsdh = gsw.geo_strf_dyn_height(SA, CT, p, Peq)
    gsdh -= gsdh[izref]
    specvol = gsw.specvol(SA_eq, CT_eq, p)

    BPE_mass = e1 - e2 + gsdh - e3 + e4
    BPE_volume = BPE_mass / specvol

    return BPE_mass, BPE_volume, p

def buoyancy_potential_energy_approx(rho, z, zint):
	"""
    Buoyancy Potential Energy from approximate energetic formulations
    
    Parameters
    ----------
    Depth (z) and density (rho) data should go from the deepest to the shallowest and be column vectors
	rho: Sigma-0 Potential Density Anomaly profile (kg m-3)
	z: Heights (m) with negative units. The z-vector can be non-equidistant.
	zint: Reference height (m)

    Returns
    -------
	BPE: Buoyancy potential energy profile (J m-3)
	z: Heights (m)
	"""

	# If there is no data at zint, it is interpolated
	if np.nansum(z[z == zint]) == 0:
		f = interpolate.interp1d(z, rho)
		it = np.argwhere(z >= zint)[0]
		z = np.insert(z, it, zint)
		rho = np.insert(rho, it, f(zint))

	g = 9.81 # Acceleration of gravity
	nz  = len(z) # Amount of data in the vertical
	
	it = np.nonzero(z==zint)[0][0]
	dz = np.diff(z) 
	rho_int = rho[it] # Density at the reference height zint

    # Computation of BPE
	S = np.nan*np.zeros_like(z)
	S[it] = 0
	
	for i in range(0,it):
		sr=rho[i:it]+rho[i+1:it+1]
		sdz=dz[i:it]
		S[i] = -0.5*np.nansum(sr*sdz)
	for i in range(it+1,nz):
		sr=rho[it:i]+rho[it+1:i+1]
		sdz=dz[it:i]
		S[i] = 0.5*np.nansum(sr*sdz)

	BPE = (g*(z-zint)*rho_int)-(g*S)

	return BPE, z

def barrier_layer_insulation(data, approx=False, per_mass=False, reference_depth=10.0, min_blt=5.0):
    """
    Barrier Layer Insulation (BLI) from the Buoyancy Potential Energy (BPE) profile

    Parameters
    ----------
    data: Profile as a DataFrame (with the columns pres, asal, ctemp and latitude), a path to an Argo .nc file,
          or a list of DataFrames and/or paths
    approx: If True, BPE is computed with the approximate formulation (buoyancy_potential_energy_approx),
            otherwise with the accurate formulation (buoyancy_potential_energy) (default False)
    per_mass: If True, BPE and BLI are given per unit mass (J kg-1) instead of per unit volume (J m-3).
              Only available for the accurate formulation (default False)
    reference_depth: Reference depth for the ILD and MLD thresholds (m, positive down, default 10).
                     For a list of profiles, the same depth is used for each profile.
    min_blt: Minimum barrier layer thickness (m, inclusive, default 5).
             Set to 0 to include any positive thickness.

    Returns
    -------
    mld: Mixed layer depth (m)
    ild: Isothermal layer depth (m)
    blt: Barrier layer thickness, ILD - MLD (m)
    bli: Barrier layer insulation, BPE at the MLD (J m-3, or J kg-1 if per_mass=True)
    bli_dens_rate: BLI per meter of barrier layer, BLI / BLT (J m-4, or J kg-1 m-1 if per_mass=True)
    profile: Profile (DataFrame) with the MLD and ILD levels inserted and the columns
             rho (sigma-0, kg m-3), z (depth, m) and bpe (BPE profile)
    If data is a list, each output is a list with one element per profile

    Notes
    -----
    The ILD is used as the equilibrium position of the parcel. ILD and MLD are computed with compute_ild_mld.
    blt, bli and bli_dens_rate are NaN when the ILD or MLD can't be determined, when they correspond to
    the deepest level, or when ILD - MLD is nonpositive or below min_blt. All outputs are NaN for an empty profile
    (e.g., an .nc file that can't be read).
    Only the first profile of each .nc file is used (mldmtd.getProfileDataFromArgoNc).
    The units of bpe are stored in profile.attrs["bpe_units"], and plot_bli uses them to label the BPE axis.
    """
    if approx and per_mass:
        raise ValueError("per_mass is only available for the accurate formulation (approx=False)")
    if not np.isfinite(min_blt) or min_blt < 0:
        raise ValueError("min_blt must be finite and nonnegative")
    if isinstance(data, (list, tuple)):
        results = [
            barrier_layer_insulation(
                d, approx=approx, per_mass=per_mass, reference_depth=reference_depth, min_blt=min_blt
            )
            for d in data
        ]
        return tuple([r[i] for r in results] for i in range(6))

    *values, profile = _barrier_layer_insulation(load_profile(data), approx, per_mass, reference_depth, min_blt)
    profile.attrs["bpe_units"] = "J kg-1" if per_mass else "J m-3"
    return (*values, profile)

def _barrier_layer_insulation(df, approx, per_mass, reference_depth, min_blt):
    if df.empty:
        profile = pd.DataFrame(columns=["pres", "rho", "z", "bpe"], dtype=float)
        return np.nan, np.nan, np.nan, np.nan, np.nan, profile

    profile = df.sort_values("pres").reset_index(drop=True)
    profile["rho"] = gsw.sigma0(profile.asal, profile.ctemp)
    profile["z"] = -gsw.z_from_p(profile.pres, profile.latitude.values[0])

    ild, mld, ild_p, mld_p, ild_at_bottom, mld_at_bottom = compute_ild_mld(
        profile.pres, profile.asal, profile.ctemp, profile.latitude.values[0], reference_depth=reference_depth
    )

    blt = ild - mld
    if np.isnan(blt) or ild_at_bottom or mld_at_bottom or blt <= 0 or blt < min_blt:
        profile["bpe"] = np.nan
        return mld, ild, np.nan, np.nan, np.nan, profile

    for pz, zz in [(ild_p, ild), (mld_p, mld)]:
        if not np.isclose(profile.pres.values, pz).any():
            row = {
                c: np.interp(pz, profile.pres, profile[c]) if pd.api.types.is_numeric_dtype(profile[c]) else profile[c].iloc[0]
                for c in profile.columns
            }
            row["pres"] = pz
            row["z"] = zz
            profile = pd.concat([profile, pd.DataFrame([row])], ignore_index=True)
    profile = profile.sort_values("pres").drop_duplicates(subset="pres", keep="first").reset_index(drop=True)

    i_ild = np.argmin(np.abs(profile.pres.values - ild_p))
    i_mld = np.argmin(np.abs(profile.pres.values - mld_p))

    if approx:
        bpe, _ = buoyancy_potential_energy_approx(
            profile.rho.values[::-1],
            -profile.z.values[::-1],
            -profile.z.values[i_ild]
        )
        profile["bpe"] = bpe[::-1]
    else:
        bpe_mass, bpe_volume, _ = buoyancy_potential_energy(
            profile.pres.values,
            profile.asal.values,
            profile.ctemp.values,
            profile.pres.values[i_ild],
            interp=False
        )
        profile["bpe"] = bpe_mass if per_mass else bpe_volume

    bli = profile.bpe.values[i_mld]
    bli_dens_rate = bli / blt

    return mld, ild, blt, bli, bli_dens_rate, profile
