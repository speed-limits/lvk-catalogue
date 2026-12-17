"""event.json: the facts about one event's data, and the file index of its folder. No analysis choices.

    event          identity (GWOSC name, class, selection, catalogue, release, run, GPS time, network SNR, p_astro, FAR)
    lvk            which LVK analysis the folder holds (release, file, sha256, label) -> lvk_metadata.json, lvk_posterior.parquet
    analysis_segment   the LVK analysis' segment [start, start + duration) (trigger_time + post_trigger_duration -
                   duration), which the strain cuts contain with 8 s on each side
    detectors_lvk  the detectors the LVK analysis used; detectors_with_strain: those with a strain file here
    strain         per detector: file, kind, sample rate, GPS span, source (url, file, sha256, release), channel, the
                   channels the LVK's configs read, NaN samples (in the cut and in the analysis segment) and NaN runs
    psd            per detector: file and where it comes from
    calibration    per detector: the envelope files present
    notes          facts worth knowing before using the data ({code, text}; codes in NOTE_CODES)
"""
from pathlib import Path

import numpy as np

from .lvk import CLEAN_CHAN, chnorm, pe_channels
from .sources import BELOW_PE_THRESHOLD
from .strain import asd_ratio, finite_stretch, load_cut, loudest_second

NOTE_CODES = {
    "glitch_subtracted_strain": "the strain of these detectors is the LVK's glitch-subtracted strain",
    "lvk_glitch_subtraction_not_public": "the LVK analysed glitch-subtracted data for a detector that is not public: the file is GWOSC's",
    "channel_mismatch": "the GWOSC file's source channel is not the one the LVK analysis read",
    "gwosc_4k_only": "GWOSC has no 16 kHz file for the detector: its 4 kHz file",
    "psd_from_gwtc1": "the release has no PSD for the detector: the GWTC-1 PSD release's (LIGO-P1900011)",
    "nan_in_segment": "the strain is NaN (GWOSC data quality) inside the LVK analysis segment",
    "lvk_settings_not_in_release": "a setting of the LVK analysis is not in its release: what is assumed",
    "lvk_config_discrepancy": "the release's config copies disagree; which one the segment follows",
    "lvk_sky_fixed": "the LVK analysis fixed the sky position",
    "psd_inf_outside_band": "the LVK PSD is inf at frequencies outside the analysis band (the release's masking)",
    "lvk_below_pe_threshold": "the LVK analysed the candidate although it misses its significance threshold for parameter estimation",
    "loud_transient_outside_segment": "the strain cut holds a loud transient outside the LVK analysis segment",
}


ASD_FACTOR = 2.0             # validate.ASD_FACTOR: a whole cut louder than this holds a transient


def note(code, text):
    assert code in NOTE_CODES, code
    return dict(code=code, text=text)


def strain_facts(rec, lvk_ch, start, duration):
    """the strain block of one detector, from its fetch record and cut"""
    x, t0, dt, _ = load_cut(rec["npz"])
    i0 = int(np.floor((start - t0) / dt))
    seg = x[max(i0, 0):i0 + int(round(duration / dt)) + 1]
    pe_ch = {chnorm(c) for c in lvk_ch}
    return dict(path=f"strain/{rec['detector']}.npz", sha256=rec["npz_sha256"], kind=rec["kind"], sample_rate=rec["sample_rate"],
                gps_start=rec["gps_start"], seconds=rec["seconds"], source_url=rec["url"], source_file=rec["key"],
                source_sha256=rec["sha256"], source_bytes=rec["bytes"], source_release=rec.get("release"), source_doi=rec.get("doi"),
                channel=rec.get("channel"), channel_source=rec.get("channel_source"), lvk_channels=sorted(lvk_ch),
                channel_matches_lvk=(chnorm(rec["channel"]) in pe_ch) if (rec.get("channel") and pe_ch) else None,
                nan_samples=rec["nan_samples"], nan_samples_in_segment=int(np.sum(~np.isfinite(seg))), nan_runs=rec["nan_runs"])


def event_record(sel, a, S, strain, analyses, files_dir, gwtc1_dir, discrepancies):
    """(event.json content, {dataset path: source file})"""
    ev = sel["event"]
    lch = pe_channels(analyses)
    start, duration, trig = S["start"], S["duration"], S["trigger_time"]
    notes, files = [], {}
    st = {}
    for d in S["detectors"]:
        if d in strain:
            st[d] = strain_facts(strain[d], lch.get(d, []), start, duration)
            files[f"strain/{d}.npz"] = strain[d]["npz"]
    gs = [d for d, s in st.items() if s["kind"] == "lvk_glitch_subtracted"]
    if gs:
        notes.append(note("glitch_subtracted_strain", ", ".join(f"{d}: {st[d]['channel']} ({st[d]['source_release']})" for d in gs)))
    for d, s in st.items():
        if s["kind"] == "gwosc_4k":
            notes.append(note("gwosc_4k_only", f"{d}: GWOSC has no 16 kHz file; {s['source_file']} (4096 Hz)"))
        if s["kind"] != "lvk_glitch_subtracted" and any(CLEAN_CHAN.search(c) for c in s["lvk_channels"]):
            notes.append(note("lvk_glitch_subtraction_not_public",
                              f"{d}: the LVK analysed {', '.join(s['lvk_channels'])}, a glitch-subtracted channel with no public release; "
                              f"strain/{d}.npz is GWOSC's {s['channel']}"))
        elif s["channel_matches_lvk"] is False:
            notes.append(note("channel_mismatch", f"{d}: the LVK analysed {', '.join(s['lvk_channels'])}; strain/{d}.npz is from {s['channel']}"))
        if s["nan_samples_in_segment"]:
            runs = [r for r in s["nan_runs"] if r[0] < start + duration and r[1] > start]
            notes.append(note("nan_in_segment", f"{d}: {s['nan_samples_in_segment']} NaN samples ({s['nan_samples_in_segment'] / s['sample_rate']:.2f} s) "
                              f"in the analysis segment {start:.1f}-{start + duration:.1f}; NaN runs of the GWOSC file: "
                              + ", ".join(f"GPS {r0:.1f}-{r1:.1f}" for r0, r1 in runs) + "; the LVK analysed this detector from its own frames"))
    psd = {}
    for d in S["detectors"]:
        p = Path(files_dir) / f"psd_{d}.txt"
        if p.exists():
            psd[d] = dict(path=f"psd/{d}.txt", source=f"{a['file']} : {a['analysis']}")
            files[f"psd/{d}.txt"] = p
        elif gwtc1_dir is not None and (Path(gwtc1_dir) / f"psd_{d}.txt").exists():
            psd[d] = dict(path=f"psd/{d}.txt", source=f"LIGO-P1900011 GWTC1_{ev.split('_')[0]}_PSDs.dat (GWTC-1 PSD release)")
            files[f"psd/{d}.txt"] = Path(gwtc1_dir) / f"psd_{d}.txt"
            notes.append(note("psd_from_gwtc1", f"{d}: the {a['release']} release has no {d} PSD for this analysis; psd/{d}.txt is the GWTC-1 "
                                                f"analysis' (LIGO-P1900011): a different PSD estimate of the same data"))
    for d in psd:
        f_psd, s_psd = np.loadtxt(files[psd[d]["path"]], unpack=True)
        fmin, fmax = S["f_min"][d], S["f_max"][d]
        out = ~np.isfinite(s_psd) & ((f_psd < fmin) | (f_psd > fmax))
        if out.any():
            notes.append(note("psd_inf_outside_band", f"{d}: psd/{d}.txt is inf at {int(out.sum())} frequencies outside the band "
                                                      f"{fmin:g}-{fmax:g} Hz ({f_psd[out].min():g}-{f_psd[out].max():g} Hz)"))
        if d in st:
            x, t0, dt, _ = load_cut(strain[d]["npz"])
            r = asd_ratio(finite_stretch(x), dt, f_psd, s_psd, fmin, fmax)
            if r > ASD_FACTOR:
                t, r1 = loudest_second(x, t0, dt, f_psd, s_psd, fmin, fmax)
                notes.append(note("loud_transient_outside_segment",
                                  f"{d}: the median ASD ratio to the LVK PSD over the whole cut is {r:.1f}; the loudest second starts "
                                  f"{t - trig:+.0f} s from the trigger (ASD ratio {r1:.0f}), outside the analysis segment "
                                  f"{start - trig:+.1f} to {start + duration - trig:+.1f} s"))
    cal = {}
    for d in S["detectors"]:
        for stem, name, key in (("calibration", f"{d}.txt", "envelope"), ("calibration_raw", f"{d}_raw.txt", "raw"),
                                ("calibration_envelope", f"{d}_pesummary_envelope.txt", "pesummary_envelope")):
            p = Path(files_dir) / f"{stem}_{d}.txt"
            if p.exists():
                cal.setdefault(d, {})[key] = f"calibration/{name}"
                files[f"calibration/{name}"] = p
    for t in S["assumed"]:
        notes.append(note("lvk_settings_not_in_release", t))
    for x in discrepancies:
        notes.append(note("lvk_config_discrepancy", f"{x['field']}: " + "; ".join(f"{k} says {v}" for k, v in x.items() if k != "field")
                          + f". The analysis segment follows {S['source']}"))
    if ev == "GW170817":
        notes.append(note("lvk_sky_fixed", "the GWTC-1 analysis fixed the sky at NGC 4993 (ra 3.44616, dec -0.408084 rad)"))
    if ev in BELOW_PE_THRESHOLD:
        notes.append(note("lvk_below_pe_threshold", BELOW_PE_THRESHOLD[ev]))
    rec = dict(event=ev, gwosc_name=sel["gwosc_name"], **{"class": sel["cls"]}, selection=sel["selection"], catalog=sel["catalog"],
               release=sel["release"], run=sel["run"], gps_gwosc=float(sel["gps"]),
               network_snr_gwosc=None if sel.get("network_snr") is None else float(sel["network_snr"]),
               p_astro=sel.get("p_astro"), far_per_yr=sel.get("far"),
               lvk=dict(release=a["release"], file=a["file"], file_sha256=a["file_sha256"], analysis=a["analysis"],
                        metadata="lvk_metadata.json", posterior="lvk_posterior.parquet"),
               analysis_segment=dict(trigger_time=trig, post_trigger_duration=S["post_trigger_duration"], duration=duration, start=start,
                                     source=S["source"]),
               detectors_lvk=S["detectors"], detectors_with_strain=list(st), strain=st, psd=psd, calibration=cal, notes=notes)
    return rec, files
