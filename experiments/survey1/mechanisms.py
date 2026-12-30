"""The files of data/mechanisms.toml that we have, by their names in cache/, and the options each needs to be read.

Smallest first. The options are those of `chemcert collision`. An option is given only where the file cannot be read
without it."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CACHE, OUT = ROOT / "cache", ROOT / "out" / "survey1"
FACTORS = 1, 2, 10, 100
RANGES = {"500-2000": (500, 2000), "300-2500": (300, 2500)}
FIRST, REPAIR, SKIP = {"duplicates": "first"}, {"repair_columns": True}, {"skip_unreadable": True}

# key: (name in data/mechanisms.toml, reactions, thermo, transport, options)
MECHANISMS = {
    "llnl-h2": ("LLNL hydrogen (Ó Conaire et al.)", "h2_v1b_mech.txt", "h2_v1a_therm.txt", "h2_v1a_tran.txt", {}),
    "galway-h2": ("Galway hydrogen/syngas 2013 (Kéromnès et al.)", "h2_co_nuig_chem.inp", "h2_co_nuig_therm.dat",
                  "h2_co_nuig_tran.dat", {}),
    "galway-nox": ("Galway syngas/NOx 2017 (Zhang et al.)", "C0-C1_NOx.MECH", "C0-C1_NOx.THERM", "C0-C1_NOx.TRAN", {}),
    "sandiego": ("San Diego mechanism", "sandiego20161214_mechCK.txt", "sandiego20160815_therm.txt",
                 "sandiego20160815_trans.txt", FIRST),
    "ffcm1": ("FFCM-1", "FFCM1_mech.txt", "FFCM1_thermdat.txt", "FFCM1_trandat-d.txt", SKIP),
    "gri30": ("GRI-Mech 3.0", "grimech30.dat", "thermo30.dat", "transport.dat", {}),
    "ethanol": ("LLNL ethanol (Marinov)", "ethanol_mech.txt", "ethanol_v1b_therm.txt", "ethanol_trandat.txt",
                {**FIRST, **SKIP}),
    "dlr": ("DLR C1-C4 with chemiluminescence (Kathrotia et al.)", *["DLR_Kathrotia2012_c1-c4.txt"] * 3, {}),
    "jetsurf": ("JetSurF 2.0", "Mech_JetSurF2.0.txt", "Thermdat.txt", "Trandat.txt", {**FIRST, **SKIP}),
    "heptane": ("LLNL n-heptane 3.1", "nc7_ver3.1_mech.txt", "n_heptane_v3.1_therm.dat.txt",
                "n_heptane_v3.1_transport.txt", {**FIRST, **REPAIR}),
    "aramco": ("AramcoMech 3.0", "AramcoMech3.0.MECH", "ARAMCOMECH30.THERM", "AramcoMech3.0.TRAN", FIRST),
    "isooctane": ("LLNL iso-octane 3", "ic8_ver3_mech.txt", "prf_v3_therm_dat.txt", "prf_tran_dat_v1b.txt",
                  {**FIRST, **REPAIR}),
    "creck": ("CRECK C1-C16 high temperature", "CRECK_2003_TOT_HT.CKI", "CRECK_2003_TOT_HT.CKT",
              "CRECK_2003_TOT_HT.TRC", {}),
}


def paths(key):
    """Reactions, thermo and transport file."""
    return [CACHE / name for name in MECHANISMS[key][1:4]]


def bath(key):
    """Nitrogen as the file writes it. Names are matched exactly."""
    return "n2" if key in ("llnl-h2", "ethanol") else "N2"


def options(key):
    return MECHANISMS[key][4]
