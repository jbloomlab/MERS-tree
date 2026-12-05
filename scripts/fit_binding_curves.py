"""Fit curves to the binding of hDPP4 to spikes on the cell surface with neutcurve.

Reads the CSV of the binding of soluble hDPP4 to the spike of each strain on the surface of cells
(a row for each spike and concentration of hDPP4, and a control with no hDPP4, which is dropped
because neutcurve needs concentrations above zero), checks that the spikes and strain names are
consistent with the reference strain and the strains for experimental validation, fits a Hill curve
to each spike with ``neutcurve`` (the binding rises with the concentration, so the curves are fit as
``neutralized``), and writes the parameters of the fits and the points that were fit. Panel f of the
tree figures plots these points and curves.

The strain names are checked, instead of trusted, because spreadsheet autofill once turned the
names into counting years (``EMC/2012``, ``EMC/2013``, ...): the spikes are identified by their
mutations, the strain with no mutations must be the reference strain, and every other strain must be
a strain for experimental validation with the same mutations (ignoring mutations to an ambiguous
residue, which are in the GenBank sequence but not in the spike that was made; see
``construct_mutations``). The rows of each spike must run from the highest concentration down to the
control with no hDPP4, which is how the data are recorded.

Note that the binding column of the data is the *log* of the MFI scaled between 0 with no hDPP4 and
1 at the highest concentration, so the fits and panel f are on that log-normalized scale.

Called by Snakemake rule ``fit_binding_curves``.
"""

import sys
from pathlib import Path

import neutcurve
import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Snakemake interface
# ---------------------------------------------------------------------------
data_path = snakemake.input.data
validation_path = snakemake.input.validation_spikes
fits_path = Path(snakemake.output.fits)
points_path = Path(snakemake.output.points)
log_path = snakemake.log[0]
cfg = snakemake.params.binding
reference_label = snakemake.params.neutcurve["reference_label"]

sys.stdout = sys.stderr = open(log_path, "w")

FLOAT_FORMAT = "%.4g"  # number format of the written fit parameters
ICS = [50]  # percent inhibitory (here effective) concentrations reported

# ---------------------------------------------------------------------------
# Read and check the data
# ---------------------------------------------------------------------------
print(f"Reading {data_path}...")
# the file has a byte order mark and no values to be read as missing (no mutations is empty)
data = pd.read_csv(data_path, encoding="utf-8-sig", keep_default_na=False)
conc_col, frac_col = cfg["concentration_column"], cfg["fraction_column"]
if missing := [
    c for c in ["mutations", "strain", conc_col, frac_col] if c not in data.columns
]:
    raise ValueError(f"{data_path} lacks columns {missing}")
for col in [conc_col, frac_col]:
    if not pd.api.types.is_numeric_dtype(data[col]) or not np.isfinite(data[col]).all():
        raise ValueError(f"column {col!r} of {data_path} is not all finite numbers")
print(f"  {len(data)} rows")

print(f"Reading {validation_path}...")
validation = pd.read_csv(validation_path, sep="\t", dtype=str, keep_default_na=False)
if missing := [c for c in ["strain", "spike_mutations"] if c not in validation.columns]:
    raise ValueError(f"{validation_path} lacks columns {missing}")
if not validation["strain"].is_unique:
    raise ValueError(f"strains in {validation_path} are not unique")
validation_mutations = validation.set_index("strain")["spike_mutations"]


def construct_mutations(spike_mutations):
    """Mutations of a spike construct: the pipeline's mutations without ambiguities.

    `experimental_validation_spikes.py` reports a mutation to `X` where the GenBank
    sequence has an ambiguous codon (eg, `H348X` for KM027273.1). Those are unknown
    residues in the deposited sequence rather than mutations of the spike that was
    made, so the experimental data do not list them.
    """
    return {m for m in spike_mutations.split() if not m.endswith("X")}


# ---------------------------------------------------------------------------
# Check each spike (identified by its mutations) and drop the control with no hDPP4
# ---------------------------------------------------------------------------
points = []  # the rows that are fit
n_references = 0
for mutations, rows in data.groupby("mutations", sort=False):
    strains = rows["strain"].unique()
    name = f"the spike with mutations {mutations!r}"
    if len(strains) != 1:
        raise ValueError(
            f"{name} has {len(strains)} strain names {list(strains)}; spreadsheet autofill "
            f"may have changed them, there must be one"
        )
    strain = strains[0]
    if mutations == "":
        n_references += 1
        if strain != reference_label:
            raise ValueError(
                f"the spike with no mutations is named {strain!r} but "
                f"neutcurve.reference_label is {reference_label!r}"
            )
    elif strain not in validation_mutations.index:
        raise ValueError(
            f"{strain!r} (mutations {mutations!r}) is not a strain in {validation_path}"
        )
    elif construct_mutations(validation_mutations[strain]) != set(mutations.split()):
        raise ValueError(
            f"{strain!r} has mutations {mutations!r} in {data_path} but "
            f"{validation_mutations[strain]!r} in {validation_path}"
        )
    conc = rows[conc_col].to_numpy()
    if not (np.diff(conc) < 0).all():
        raise ValueError(
            f"the concentrations of {strain!r} are not strictly decreasing"
        )
    controls = rows[rows[conc_col] == 0]
    if len(controls) != 1 or (controls[frac_col] != 0).any():
        raise ValueError(
            f"{strain!r} needs one control with concentration 0 and binding 0, found:\n"
            f"{controls}"
        )
    if (conc < 0).any():
        raise ValueError(f"{strain!r} has negative concentrations")
    positive = rows[rows[conc_col] > 0]
    print(
        f"  {strain!r}: mutations {mutations or 'none'!r}, {len(positive)} concentrations "
        f"from {positive[conc_col].min():g} to {positive[conc_col].max():g} "
        f"{cfg['concentration_units']}, control with no hDPP4 dropped"
    )
    points.append(
        pd.DataFrame(
            {
                "strain": strain,
                "mutations": mutations,
                "concentration": positive[conc_col].to_numpy(),
                "fraction_binding": positive[frac_col].to_numpy(),
            }
        )
    )
if n_references != 1:
    raise ValueError(f"expected one spike with no mutations, found {n_references}")
points = pd.concat(points, ignore_index=True)
if not points.groupby("strain")["mutations"].nunique().eq(1).all():
    raise ValueError("a strain has more than one set of mutations")

# ---------------------------------------------------------------------------
# Fit the curves
# ---------------------------------------------------------------------------
print(
    f"Fitting curves with neutcurve {neutcurve.__version__}: "
    f"infectivity_or_neutralized={cfg['infectivity_or_neutralized']}, fixtop={cfg['fixtop']}, "
    f"fixbottom={cfg['fixbottom']}, fixslope={cfg['fixslope']}..."
)
fit_data = pd.DataFrame(
    {
        "assay": cfg["assay"],
        "virus": points["strain"],
        "replicate": 1,  # there is one replicate (a replicate cannot be named "average")
        "concentration": points["concentration"],
        "fraction_binding": points["fraction_binding"],
    }
)
fits = neutcurve.CurveFits(
    fit_data,
    serum_col="assay",
    virus_col="virus",
    replicate_col="replicate",
    conc_col="concentration",
    fracinf_col="fraction_binding",
    infectivity_or_neutralized=cfg["infectivity_or_neutralized"],
    fixtop=cfg["fixtop"],
    fixbottom=cfg["fixbottom"],
    fixslope=cfg["fixslope"],
)
params = fits.fitParams(ics=ICS)
if (
    len(params) != points["strain"].nunique()
    or (params["replicate"] != "average").any()
):
    raise ValueError(f"expected one fit to the mean for each strain, got:\n{params}")
params = params.rename(columns={"serum": "assay", "virus": "strain"})
params = params.merge(
    points[["strain", "mutations"]].drop_duplicates(),
    on="strain",
    validate="one_to_one",
)
params["concentration_units"] = cfg["concentration_units"]
first = ["assay", "mutations", "strain", "concentration_units"]
params = params[first + [c for c in params.columns if c not in first]]
if (poor := params[params["r2"] < cfg["min_r2"]]).shape[0]:
    raise ValueError(f"fits with R² below {cfg['min_r2']}:\n{poor[['strain', 'r2']]}")
for _, row in params.iterrows():
    print(
        f"  {row['strain']}: midpoint {row['midpoint']:.3g} {row['concentration_units']}, "
        f"slope {row['slope']:.3g}, R² {row['r2']:.4f}"
    )

print(
    f"Writing {len(params)} fits to {fits_path} and {len(points)} points to {points_path}..."
)
fits_path.parent.mkdir(parents=True, exist_ok=True)
params.to_csv(fits_path, index=False, float_format=FLOAT_FORMAT)
points_path.parent.mkdir(parents=True, exist_ok=True)
points.to_csv(points_path, index=False)
