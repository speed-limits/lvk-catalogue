"""The upstream sources: which releases are taken, and where they live.

Ported from speed-limit's tools/catalogue/common.py and plan_strain.py (see README, "Design decisions"). Anything not
listed here was skipped on purpose, because a newer release supersedes it:
GWTC-4.0 PE (zenodo 16053483), GWTC-3 PE v1 (5546663), GWTC-2.1 PE v1, GWTC-5.0 PE v6 (20276106, 20291740), and the
O3/O4 discovery-paper releases (the catalogue re-analyses replace them).
"""

GWOSC = "https://gwosc.org"
ZENODO = "https://zenodo.org"
USER_AGENT = "lvk-catalogue/1.0 (+https://github.com/james-alvey-42/lvk-catalogue)"

# PE data releases: name -> (zenodo record ids, description). The latest version of each.
PE_RELEASES = {
    "GWTC-2.1": ([6513631], "GWTC-2.1 PE data release v2 (O1, O2 BBH + O3a)"),
    "GWTC-3": ([8177023], "GWTC-3 PE data release v2 (O3b)"),
    "GWTC-4.1": ([20275769], "GWTC-4.1 PE data release (O4a, re-analysed for GWTC-5.0)"),
    "GWTC-5.0": ([20348005, 20348006], "GWTC-5.0 PE data release v9, parts 1 and 2 (O4b)"),
}

# The expected selection: confident BBH events with published PE, per release and observing run.
EXPECTED_COUNTS = {
    ("GWTC-2.1", "O1"): 3, ("GWTC-2.1", "O2"): 7, ("GWTC-2.1", "O3a"): 41,
    ("GWTC-3", "O3b"): 32, ("GWTC-4.1", "O4a"): 86, ("GWTC-5.0", "O4b"): 104,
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

RUN_BY_CAT = {"GWTC-1-confident": "O2", "GWTC-3-confident": "O3b", "GWTC-4.1": "O4a", "GWTC-5.0": "O4b",
              "GWTC-3-marginal": "O3b", "GWTC-2.1-marginal": "O3a"}

DOIS = {6513631: "10.5281/zenodo.6513631", 8177023: "10.5281/zenodo.8177023", 20275769: "10.5281/zenodo.20275769",
        20348005: "10.5281/zenodo.20348005", 20348006: "10.5281/zenodo.20348006", 6477075: "10.5281/zenodo.6477075",
        5546679: "10.5281/zenodo.5546679", 16857059: "10.5281/zenodo.16857059"}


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
