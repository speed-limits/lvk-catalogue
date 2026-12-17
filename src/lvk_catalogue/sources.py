"""The upstream sources: which releases are taken, and where they live.

Ported from speed-limit's tools/catalogue/common.py and plan_strain.py (see README, "Design decisions"). Anything not
listed here was skipped on purpose, because a newer release supersedes it:
GWTC-4.0 PE (zenodo 16053483), GWTC-3 PE v1 (5546663), GWTC-2.1 PE v1, GWTC-5.0 PE v6 (20276106, 20291740), and the
O3/O4 discovery-paper releases (the catalogue re-analyses replace them).
"""

GWOSC = "https://gwosc.org"
ZENODO = "https://zenodo.org"
USER_AGENT = "lvk-catalogue/1.0 (+https://github.com/speed-limits/lvk-catalogue)"

# PE data releases: name -> (zenodo record ids, description). The latest version of each.
PE_RELEASES = {
    "GWTC-2.1": ([6513631], "GWTC-2.1 PE data release v2 (O1, O2 BBH + O3a)"),
    "GWTC-3": ([8177023], "GWTC-3 PE data release v2 (O3b)"),
    "GWTC-4.1": ([20275769], "GWTC-4.1 PE data release (O4a, re-analysed for GWTC-5.0)"),
    "GWTC-5.0": ([20348005, 20348006], "GWTC-5.0 PE data release v9, parts 1 and 2 (O4b)"),
    "GWTC-6.0": ([24406113], "GWTC-6.0 PE data release (O4c)"),
}

# The expected selection: confident BBH events with published PE, per release and observing run.
EXPECTED_COUNTS = {   # (BBH)
    ("GWTC-2.1", "O1"): 3, ("GWTC-2.1", "O2"): 7, ("GWTC-2.1", "O3a"): 41,
    ("GWTC-3", "O3b"): 32, ("GWTC-4.1", "O4a"): 86, ("GWTC-5.0", "O4b"): 104,
    ("GWTC-6.0", "O4c"): 67,
}

# GWTC-1 PSD release (LIGO-P1900011) of GWTC-1 BBHs whose GWTC-2.1 release lacks a detector's PSD (GW170729 and
# GW170809: no V1 PSD in the GWTC-2.1 XPHM analysis). A PSD-source fallback, flagged psd_from_gwtc1 in the configs.
# Columns f, H1, L1, V1.
GWTC1_PSD_FALLBACK = {ev: f"https://dcc.ligo.org/public/0158/P1900011/001/GWTC1_{ev.split('_')[0]}_PSDs.dat"
                      for ev in ("GW170729_185629", "GW170809_082821")}

# Glitch-subtracted ("cleaned") strain releases: zenodo record -> catalogue
CLEANED_RELEASES = {
    6477075: "GWTC-2.1",   # BayesWave glitch models, L1, 7 O3a events
    5546679: "GWTC-3",     # BayesWave / linear subtraction, O3b
    16857059: "GWTC-4.0",  # BayesWave glitch models, O4a (GWTC-4.1 re-analysed the same events with the same channels)
    25204047: "GWTC-6.0",  # BayesWave glitch models, O4c
}

# Detectors a published analysis used but that GWOSC's event listing for the cumulative GWTC omits
SPECIAL_4K = {
    ("GW170608_020116", "H1"):   # H1 outside observing mode; released with GWTC-1 (modified segment list)
        f"{GWOSC}/eventapi/json/GWTC-1-confident/GW170608/v3/H-H1_GWOSC_4KHZ_R1-1180920447-4096.hdf5",
    ("GW170729_185629", "V1"):   # before Virgo joined O2 (not in the O2 bulk release); in the GWTC-1 event release
        f"{GWOSC}/eventapi/json/GWTC-1-confident/GW170729/v1/V-V1_GWOSC_4KHZ_R1-1185387760-4096.hdf5",
}
# GWTC-2.1: Virgo added in the re-analysis; its strain is in the O3a bulk release
BULK = {"O3a": (1238166018, 1253977218)}

# O4b events whose LVK analysis used BayesWave glitch-subtracted data that is not public (speed-limit
# data/catalogue/README.md, Open point 1)
O4B_GLITCH = """GW240514_121713 GW240515_005301 GW240520_213616 GW240525_031210 GW240531_075248 GW240601_061200
GW240601_231004 GW240615_160735 GW240621_200935 GW240629_145256 GW240705_053215 GW240902_143306 GW240908_082628
GW240908_125134 GW240919_061559 GW240920_124024 GW240921_201835 GW240922_142106 GW240930_035959 GW241009_220455
GW241102_144729 GW241109_033317 GW241125_010116""".split()

# O1-O3 GWOSC files do not record their source channel; the GWTC-2.1 / GWTC-3 GWOSC pages state it
V1_REPRO = {"GW190915_235702", "GW190916_200658", "GW190917_114630", "GW190924_021846", "GW190925_232845",
            "GW190926_050336", "GW190929_012149", "GW190930_133541"}

RUN_BY_CAT = {"GWTC-1-confident": "O2", "GWTC-3-confident": "O3b", "GWTC-4.1": "O4a", "GWTC-5.0": "O4b", "GWTC-6.0": "O4c",
              "GWTC-3-marginal": "O3b", "GWTC-2.1-marginal": "O3a"}

DOIS = {6513631: "10.5281/zenodo.6513631", 8177023: "10.5281/zenodo.8177023", 20275769: "10.5281/zenodo.20275769",
        20348005: "10.5281/zenodo.20348005", 20348006: "10.5281/zenodo.20348006", 6477075: "10.5281/zenodo.6477075",
        5546679: "10.5281/zenodo.5546679", 16857059: "10.5281/zenodo.16857059",
        24406113: "10.5281/zenodo.24406113", 25204047: "10.5281/zenodo.25204047"}


def run_of(cat, gps):
    if cat in RUN_BY_CAT:
        return RUN_BY_CAT[cat]
    return "O1" if gps < 1.14e9 else "O2" if gps < 1.2e9 else "O3a"


def doc_channel(event, det, run):
    """the source channel of an O3 GWOSC file, as stated on the GWOSC GWTC-2.1 / GWTC-3 pages"""
    if run not in ("O3a", "O3b"):
        return None
    if det in ("H1", "L1"):
        return f"{det}:DCS-CALIB_STRAIN_CLEAN_SUB60HZ_C01"
    if det == "V1":
        return "V1:Hrec_hoft_V1O3ARepro1A_16384Hz" if event in V1_REPRO else "V1:Hrec_hoft_16384Hz"
    return None


def bulk_urls(det, a, b):
    """GWOSC O3a bulk-archive 4 kHz files covering [a, b]"""
    for run, (s, e) in BULK.items():
        if s <= a and b <= e:
            out = []
            for start in range(int(a // 4096) * 4096, int(b) + 1, 4096):
                d = start // 1048576 * 1048576
                out.append((start, f"{GWOSC}/archive/data/{run}_4KHZ_R1/{d}/{det[0]}-{det}_GWOSC_{run}_4KHZ_R1-{start}-4096.hdf5"))
            return out
    return []


# ------------------------------------------------------------------------------------------------- the neutron-star events
# The catalogue is every event with published LVK PE: 340 BBH, 2 BNS, 9 NSBH (8 confident + the GWTC-3 marginal
# GW200105_162426). Class from GWOSC's median source masses (select.cls). Confident = GWOSC's cumulative GWTC list;
# marginal = the GWTC-1 / 2.1 / 3 marginal lists (only GW200105_162426 there has published PE).
MARGINAL_LISTS = ["GWTC-1-marginal", "GWTC-2.1-marginal", "GWTC-3-marginal"]
EXPECTED_CLASSES = {"BBH": 340, "BNS": 2, "NSBH": 9}

# 16 kHz strain for every NS event (speed-limit data/catalogue/README.md: the BNS pipeline integrates to 2048 Hz, the
# 4 kHz files' Nyquist frequency, where GWOSC's decimation filter is off by a few percent). This package takes 16 kHz for
# every GWOSC detector anyway.

# Which LVK analysis each event folder holds (a curation rule of this dataset; one analysis per event):
#  - default (BBHs, and NS events the LVK analysed only with BBH models): GWOSC's preferred analysis if it carries
#    PSDs; for GWTC-2.1/3's "Mixed" samples (no PSDs of their own), the IMRPhenomXPHM analysis (pe.default_analysis).
#    This gives IMRPhenomXPHM for every BBH: C01:IMRPhenomXPHM (GWTC-2.1/3), C00:IMRPhenomXPHM-SpinTaylor (GWTC-4.1/5.0/6.0).
#  - NS events with a tidal LVK analysis: the low-spin tidal analysis (NRTidal for the BNSs, IMRPhenomNSBH for the NSBHs),
#    from the release that holds it with its PSDs (GWTC-1 for GW170817; the discovery release where the catalogue file
#    has no PSDs or no such analysis). Low spin, because those are the analyses with astrophysically expected NS spins;
#    the same choices as the speed-limit project's NS catalogue pass (results/catalogue_ns/README.md, decisions D1, D5).
GWTC1 = "https://dcc.ligo.org/public/0157/P1800370/005/GW170817_GWTC-1.hdf5"
GWTC1_PSD_GW170817 = "https://dcc.ligo.org/public/0158/P1900011/001/GWTC1_GW170817_PSDs.dat"
GWTC1_CAL_GW170817 = "https://dcc.ligo.org/public/0158/P1900040/001/GWTC1_GW170817_CalEnv.tar.gz"
T1700406_GW170817 = "https://dcc.ligo.org/public/0144/T1700406/003/L-L1_CLEANED_HOFT_C02_T1700406_v3-1187008667-4096.gwf"
NS_ANALYSIS = {
    "GW170817": dict(release="GWTC-1", source="LIGO-P1800370 (GWTC-1)", url=GWTC1, md5=None,
                     analysis="IMRPhenomPv2NRT_lowSpin_posterior",
                     why="GWTC-1's low-spin IMRPhenomPv2_NRTidal analysis (GW170817 is not in the GWTC-2.1 release)"),
    "GW190425_081805": dict(release="discovery", source="LIGO-P2000026 (discovery paper)",
                            url="https://dcc.ligo.org/public/0165/P2000026/002/posterior_samples.h5", md5=None, analysis="PhenomDNRT-LS",
                            why="the discovery release's low-spin IMRPhenomD_NRTidal analysis (the GWTC-2.1 file has no PSDs, config or priors)"),
    "GW190814_211039": dict(why="default rule: the LVK released only BBH-model analyses (IMRPhenomXPHM)"),
    "GW190917_114630": dict(why="default rule: the LVK released only BBH-model analyses (IMRPhenomXPHM)"),
    "GW200210_092254": dict(why="default rule: the LVK released only BBH-model analyses (IMRPhenomXPHM)"),
    "GW191219_163120": dict(analysis="C01:IMRPhenomNSBH:LowSpin", why="GWTC-3's low-spin IMRPhenomNSBH analysis"),
    "GW200105_162426": dict(release="discovery", source="LIGO-P2100143 (discovery paper)",
                            url="https://dcc.ligo.org/public/0175/P2100143/002/GW200105_162426_posterior_samples_v2.h5", md5=None,
                            analysis="C01:PhenomNSBH_low_spin",
                            why="the discovery release's low-spin IMRPhenomNSBH analysis (GWTC-3 released only the high-spin one and no PSDs)"),
    "GW200115_042309": dict(analysis="C01:IMRPhenomNSBH:LowSpin", why="GWTC-3's low-spin IMRPhenomNSBH analysis"),
    "GW230518_125908": dict(analysis="C00:IMRPhenomNSBH:LowSpin", why="GWTC-4.1's low-spin IMRPhenomNSBH analysis"),
    "GW230529_181500": dict(release="discovery", source="zenodo 10845779 (discovery paper)",
                            url="https://zenodo.org/api/records/10845779/files/posterior_samples.h5/content",
                            md5="977a32b646fbdf72c9e525874cd7ddf2", doi="10.5281/zenodo.10845779", analysis="IMRPhenomNSBH",
                            why="the discovery release's IMRPhenomNSBH analysis (low NS spin; the GWTC-4.1 file has no PSDs for it)"),
    "GW250206_212530": dict(analysis="C00:IMRPhenomNSBH:Bilby:multiband", why="GWTC-6.0's IMRPhenomNSBH analysis (low NS spin: a_2 < 0.05)"),
}

# Candidates the LVK analysed although they miss its threshold for parameter estimation (note lvk_below_pe_threshold)
BELOW_PE_THRESHOLD = {
    "GW250206_212530": "FAR 2.7 per year, above the 1 per year the LVK requires for parameter estimation in GWTC-6.0: analysed as "
                       "an NSBH candidate that was significant in the online searches, and left out of the catalogue paper's figures",
}


def analysis_rule(event, cls):
    """why the folder holds the analysis it holds (lvk_metadata.json why_this_analysis)"""
    if event in NS_ANALYSIS:
        return NS_ANALYSIS[event]["why"]
    return ("default rule: GWOSC's preferred analysis if it carries PSDs, else the IMRPhenomXPHM analysis "
            "(GWTC-2.1/3 'Mixed' samples have no PSDs of their own; read from the nocosmo file)")
