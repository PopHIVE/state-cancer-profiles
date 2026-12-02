"""Ingest data from NCI/CDC State Cancer Profiles (https://statecancerprofiles.cancer.gov/).

Writes to ./data:

  incidence_county.parquet
      County-level age-adjusted cancer incidence (rolling 5-year average), every cancer site x
      sex. Breakdowns are pulled one dimension at a time (see the `breakdown` column):
        overall  - all races, all ages, all stages
        race     - each race/ethnicity group (all ages, all stages)
        age      - each age group (all races, all stages)
        stage    - late stage (regional & distant) for sites that have it (all races, all ages)
      Legacy Connecticut counties and Alaska census areas are converted to current county
      equivalents with the PopHIVE/us-rates geography crosswalk.
  screening_risk_factors_state.parquet
      State-level direct estimates for every screening / risk-factor variable the site
      publishes at state level, by race/ethnicity where the site publishes it.

and ./measure_info.json, which documents every column and risk-factor variable using the
footnotes the site publishes with each export.

The lists of cancer sites, risk variables, race groups, age groups and the rules for which
sex / age / stage / race applies to which site or variable are read from the site's own
form and JavaScript, so new sites or variables are picked up automatically.

Downloads are cached in ./raw (re-run with --refresh to re-download).

Usage:
    python ingest.py [--refresh] [--sleep 0.3]
"""

from __future__ import annotations

import argparse
import csv
import gzip
import html
import io
import json
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime
from pathlib import Path

import pandas as pd

BASE = "https://statecancerprofiles.cancer.gov"
CROSSWALK_URL = "https://raw.githubusercontent.com/PopHIVE/us-rates/main/geography-crosswalk.json"
ALL_FIPS_URL = "https://raw.githubusercontent.com/PopHIVE/Ingest/main/resources/all_fips.csv.gz"
ROOT = Path(__file__).resolve().parent
RAW_DIR = ROOT / "raw"
OUT_DIR = ROOT / "data"
MEASURE_INFO = ROOT / "measure_info.json"
SOURCE_ID = "state_cancer_profiles"

# Output labels by the site's codes. Every all-groups value is "Overall". A code the site
# adds that is not listed here stops the run, so a new group is never mislabelled.
SEX_LABELS = {"0": "Overall", "1": "Male", "2": "Female"}
RACE_LABELS = {
    "00": "Overall",
    "07": "White",     # White, non-Hispanic
    "28": "Black",     # Black, non-Hispanic
    "38": "AIAN",      # American Indian / Alaska Native, non-Hispanic
    "48": "API",       # Asian / Pacific Islander, non-Hispanic
    "05": "Hispanic",  # Hispanic (any race)
    "49": "Asian",     # Asian, non-Hispanic (YRBSS variables only)
    "47": "NHPI",      # Native Hawaiian / other Pacific Islander, non-Hispanic (YRBSS only)
}
ALL_CODES = {"age": "001", "stage": "999"}

# Cell markers. Any other non-numeric text stops the run.
SUPPRESSED_MARKERS = {"*", "3 or fewer", "data not available"}
# "[S3 note]"-style markers point to a footnote; they count as suppressed only when that
# footnote says the data are not available (checked per file).
NOTE_MARKER = re.compile(r"^\[[A-Z]\d+ note\]$")
NOT_APPLICABLE = {"N/A"}  # e.g. CI*Rank for counties, CI for the national BRFSS median
TRENDS = {"rising", "stable", "falling"}


# --------------------------------------------------------------------------- download


def looks_like_export(text: str) -> bool:
    return bool(re.search(r'^"?(County|State)"?,', text, re.M)) and \
        "Created by statecancerprofiles.cancer.gov" in text


def fetch(url: str, cache_name: str, refresh: bool, sleep: float,
          validate=None, binary: bool = False):
    """Download `url` (cached under raw/). `validate(content)` must pass before caching."""
    cache = RAW_DIR / cache_name
    if cache.exists() and not refresh:
        return cache.read_bytes() if binary else cache.read_text(encoding="utf-8")
    last_err = None
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "state-cancer-profiles-ingest"})
            with urllib.request.urlopen(req, timeout=120) as resp:
                data = resp.read()
            content = data if binary else data.decode("utf-8", errors="replace")
            if validate and not validate(content):
                raise ValueError("response is not a complete export")
            break
        except Exception as e:  # noqa: BLE001 - retry any network or validation error
            last_err = e
            time.sleep(2 ** attempt)
    else:
        raise RuntimeError(f"Failed to fetch {url}: {last_err}")
    cache.parent.mkdir(parents=True, exist_ok=True)
    tmp = cache.with_suffix(cache.suffix + ".part")
    if binary:
        tmp.write_bytes(content)
    else:
        tmp.write_text(content, encoding="utf-8")
    tmp.replace(cache)
    time.sleep(sleep)
    return content


def fetch_export(path: str, params: dict, cache_name: str, refresh: bool, sleep: float) -> str:
    url = f"{BASE}/{path}?{urllib.parse.urlencode({**params, 'output': 1})}"
    text = fetch(url, cache_name, refresh, sleep, validate=looks_like_export)
    if not looks_like_export(text):
        raise ValueError(f"{cache_name}: cached file is not a complete export; re-run with --refresh")
    return text


# --------------------------------------------------------------------------- site config


def strip_js_comments(js: str) -> str:
    return re.sub(r"(?<!:)//[^\n]*", "", js)


def js_consts(js: str) -> dict:
    """`const NAME = [...]` arrays: list of (code, label) pairs, or list of strings."""
    out = {}
    for name, body in re.findall(r"const\s+(\w+)\s*=\s*\[(.*?)\];", js, re.S):
        pairs = re.findall(r'\[\s*"([^"]*)"\s*,\s*"([^"]*)"\s*\]', body)
        out[name] = pairs if pairs else re.findall(r'"([^"]*)"', body)
    m = re.search(r"const\s+topic_arrays\s*=\s*\{(.*?)\};", js, re.S)
    if m:
        out["topic_arrays"] = dict(re.findall(r"(\w+)\s*:\s*(\w+)", m.group(1)))
    return out


def js_rule(js: str, func: str, var: str, consts: dict):
    """Turn the if/else chain in `func` that sets `<var>_options` into a lookup function.

    Returns rule(code) -> name of the options array the site uses for that code.
    """
    m = re.search(rf"function\s+{func}\s*\((.*?)(?=\nfunction\s|\Z)", js, re.S)
    if not m:
        raise ValueError(f"site JavaScript changed: function {func} not found")
    body = m.group(1)

    def block_at(i: int) -> str:
        """Text of the {...} block whose opening brace is at body[i]."""
        depth = 0
        for j in range(i, len(body)):
            depth += {"{": 1, "}": -1}.get(body[j], 0)
            if depth == 0:
                return body[i + 1:j]
        return body[i + 1:]

    assign = re.compile(rf"{var}_options\s*=\s*(\w+)\s*;")

    def top_level_assign(block: str):
        """The `<var>_options = X;` in `block` that is not inside a nested {...}."""
        for a in assign.finditer(block):
            prefix = block[:a.start()]
            if prefix.count("{") == prefix.count("}"):
                return a.group(1)
        return None

    rules, default = [], None
    for m in re.finditer(r"\bif\s*\((.*?)\)\s*\{", body, re.S):
        opt = top_level_assign(block_at(m.end() - 1))
        if not opt:
            continue
        codes = set(re.findall(r'"([^"]+)"', m.group(1)))
        for arr in re.findall(r"(\w+)\.includes", m.group(1)):
            codes |= set(consts[arr])
        rules.append((codes, opt))
    for m in re.finditer(r"\belse\s*\{", body):
        opt = top_level_assign(block_at(m.end() - 1))
        if opt:
            default = opt
    if default is None:
        init = re.search(rf"var\s+{var}_options\s*=\s*(\w+)\s*;", body)
        default = init.group(1) if init else None
    if not rules or not default:
        raise ValueError(f"site JavaScript changed: no {var}_options rules in {func}")

    def rule(code: str) -> str:
        return next((opt for codes, opt in rules if code in codes), default)
    return rule


def select_options(page: str, name: str) -> list[tuple[str, str]]:
    m = re.search(rf'<select name="{name}".*?</select>', page, re.S)
    if not m:
        raise ValueError(f"site form changed: no <select name={name}>")
    opts = re.findall(r'<option value="([^"]*)"[^>]*>(.*?)</option>', m.group(0), re.S)
    return [(v, html.unescape(t).strip()) for v, t in opts if v != "*"]


def codes_of(consts: dict, name: str) -> list[str]:
    return [c for c, _ in consts[name]]


def load_site_config(refresh: bool, sleep: float) -> dict:
    def get(path: str, cache: str, marker: str) -> str:
        """Fetch a site page or script; it must contain `marker`, or it is not cached."""
        text = fetch(f"{BASE}/{path}", f"site/{cache}", refresh, sleep,
                     validate=lambda t: marker in t)
        if marker not in text:
            raise ValueError(f"raw/site/{cache}: cached file lacks {marker!r}; re-run with --refresh")
        return text

    inc_page = get("incidencerates/index.php", "incidence.html", '<select name="cancer"')
    inc_defs = strip_js_comments(get("j/incidenceratesDefines.js", "incidenceratesDefines.js",
                                     "selected_for_stage_late_data"))
    inc_js = strip_js_comments(get("j/incidencerates.js", "incidencerates.js", "function updateSex"))
    risk_page = get("risk/index.php", "risk.html", '<select name="topic"')
    risk_defs = strip_js_comments(get("j/riskDefines.js", "riskDefines.js", "topic_arrays"))
    risk_js = strip_js_comments(get("j/risk.js", "risk.js", "function updateDataType"))

    ic = js_consts(inc_defs)
    rc = js_consts(risk_defs)
    cfg = {
        "inc_consts": ic,
        "risk_consts": rc,
        "cancer_sites": dict(select_options(inc_page, "cancer")),
        "inc_races": [c for c, _ in select_options(inc_page, "race")],
        "inc_sex_rule": js_rule(inc_js, "updateSex", "sex", ic),
        "inc_age_rule": js_rule(inc_js, "updateAge", "age", ic),
        "inc_stage_rule": js_rule(inc_js, "updateStage", "stage", ic),
        "risk_topics": dict(select_options(risk_page, "topic")),
        "risk_sex_rule": js_rule(risk_js, "updateSex", "sex", rc),
        "risk_race_rule": js_rule(risk_js, "updateRace", "race", rc),
        "risk_datatype_rule": js_rule(risk_js, "updateDataType", "datatype", rc),
    }
    # The site's labels for age and stage (e.g. "<50", "Late Stage (Regional & Distant)").
    cfg["age_labels"] = {c: l for n, v in ic.items() if n.startswith("age_")
                         and isinstance(v, list) and v and isinstance(v[0], tuple) for c, l in v}
    cfg["stage_labels"] = {c: l for n, v in ic.items() if n.startswith("stage_")
                           and isinstance(v, list) and v and isinstance(v[0], tuple) for c, l in v}
    for code in cfg["inc_races"]:
        label(RACE_LABELS, code, "race")
    return cfg


def label(mapping: dict, code: str, what: str) -> str:
    if code not in mapping:
        raise ValueError(f"site has a {what} code {code!r} with no output label; add it to "
                         f"{what.upper()}_LABELS in ingest.py")
    return mapping[code]


def age_label(cfg: dict, code: str) -> str:
    return "Overall" if code == ALL_CODES["age"] else label(cfg["age_labels"], code, "age")


def stage_label(cfg: dict, code: str) -> str:
    if code == ALL_CODES["stage"]:
        return "Overall"
    return "Late" if "late" in label(cfg["stage_labels"], code, "stage").lower() else \
        cfg["stage_labels"][code]


# --------------------------------------------------------------------------- parsing


def fix_text(s: str) -> str:
    """Undo the site's double-encoded UTF-8 (e.g. 'Ruralâ€“urban' -> 'Rural–urban')."""
    if "â€" in s or "Ã" in s:
        try:
            return s.encode("cp1252").decode("utf-8")
        except (UnicodeEncodeError, UnicodeDecodeError):
            return s
    return s


def split_export(text: str):
    """Return (preamble lines, header, data rows, footnote lines) from a CSV export."""
    lines = text.splitlines()
    hdr_idx = next(i for i, ln in enumerate(lines) if re.match(r'^"?(County|State)"?,', ln))
    preamble = [ln.strip().strip('"') for ln in lines[:hdr_idx] if ln.strip()]
    end = hdr_idx + 1
    while end < len(lines) and lines[end].strip():
        end += 1
    header = next(csv.reader([lines[hdr_idx]]))
    rows = list(csv.reader(io.StringIO("\n".join(lines[hdr_idx + 1:end]))))
    notes = [fix_text(ln.strip().strip('"').strip()) for ln in lines[end:]
             if ln.strip().strip('"').strip()
             and not ln.startswith(("Notes:", "Created by statecancerprofiles"))]
    return preamble, header, rows, notes


def note_texts(notes: list[str]) -> dict[str, str]:
    """{'[rate note]': 'Incidence rates ...', '(2)': 'Source: ...'} from footnote lines."""
    out = {}
    for n in notes:
        m = re.match(r"^(\[[^\]]+\]|\(\d+\))\s*(.*)$", n, re.S)
        if m:
            out[m.group(1)] = m.group(2).strip()
    return out


class Cells:
    """Classifies cells of one export file; stops on markers it does not know."""

    def __init__(self, source: str, notes: dict[str, str]):
        self.source = source
        self.notes = notes

    def is_suppressed_marker(self, x: str) -> bool:
        if x in SUPPRESSED_MARKERS:
            return True
        if NOTE_MARKER.match(x):
            text = self.notes.get(x, "")
            if "not available" in text.lower():
                return True
            raise ValueError(f"{self.source}: marker {x!r} whose footnote does not say the data "
                             f"are not available: {text[:120]!r}")
        return False

    def num(self, x: str):
        """Number, or None for a known marker. Raises on unknown text."""
        x = (x or "").strip()
        if x == "":
            return None
        try:
            return float(x.replace(",", ""))
        except ValueError:
            pass
        if x in NOT_APPLICABLE or self.is_suppressed_marker(x):
            return None
        raise ValueError(f"{self.source}: unknown cell value {x!r}")

    def value(self, x: str):
        """(number, suppressed_flag) for a main value cell."""
        x = (x or "").strip()
        v = self.num(x)
        if v is not None:
            return v, 0
        if x and self.is_suppressed_marker(x):
            return None, 1
        raise ValueError(f"{self.source}: main value cell is {x!r}, not a number or a "
                         f"suppression marker")

    def trend(self, x: str):
        x = (x or "").strip()
        if x in TRENDS:
            return x
        if x == "" or x in NOT_APPLICABLE or self.is_suppressed_marker(x):
            return None
        raise ValueError(f"{self.source}: unknown trend value {x!r}")


def split_name(raw: str) -> tuple[str, str | None]:
    """'Union County, Florida(2)' -> ('Union County, Florida', '2')."""
    m = re.match(r"^(.*?)\s*\(([\d,\s]+)\)\s*$", raw.strip())
    return (m.group(1).strip(), m.group(2).replace(" ", "")) if m else (raw.strip(), None)


def geography(raw_fips: str, area: str) -> str:
    """'00' national, 2-digit state, 5-digit county.

    Classified by the report's area type, not the code: state reports publish non-standard
    codes for some states (Alaska 02900, DC 11001, Puerto Rico 72001).
    """
    raw_fips = raw_fips.strip().zfill(5)
    if raw_fips == "00000":
        return "00"
    return raw_fips[:2] if area == "state" else raw_fips


def end_year_date(period: str) -> str:
    """'2019-2023' or '2023' -> '2023-12-31'."""
    years = re.findall(r"\d{4}", period or "")
    if not years:
        raise ValueError(f"no year in period {period!r}")
    return f"{years[-1]}-12-31"


BASE_COLS = [
    "name", "fips", "rural_urban", "rate", "rate_lci", "rate_uci", "ci_rank", "ci_rank_lci",
    "ci_rank_uci", "avg_annual_count",
]
TREND_COLS = BASE_COLS + ["recent_trend", "trend_aapc", "trend_aapc_lci", "trend_aapc_uci"]
LATE_STAGE_COLS = BASE_COLS + ["pct_late_stage"]


def parse_incidence_export(text: str, source: str):
    """Returns (frame, period, footnotes) for one county incidence export."""
    preamble, header, rows, notes = split_export(text)
    if len(header) == len(TREND_COLS) and "Trend" in header[10]:
        cols = TREND_COLS
    elif len(header) == len(LATE_STAGE_COLS) and "Late Stage" in header[10]:
        cols = LATE_STAGE_COLS
    else:
        raise ValueError(f"{source}: unexpected incidence header layout: {header}")
    if "Rate" not in header[3]:
        raise ValueError(f"{source}: unexpected incidence header layout: {header}")
    m = re.search(r"(\d{4}(?:-\d{4})?)\s*$", preamble[1]) if len(preamble) > 1 else None
    if not m:
        raise ValueError(f"{source}: no data period in title {preamble[1:2]}")
    cells = Cells(source, note_texts(notes))

    recs = []
    for r in rows:
        d = dict.fromkeys(TREND_COLS + LATE_STAGE_COLS, "")
        d.update(zip(cols, (r + [""] * len(cols))[: len(cols)]))
        name, src = split_name(d["name"])
        rate, rate_sup = cells.value(d["rate"])
        count, count_sup = cells.value(d["avg_annual_count"])
        recs.append({
            "geography": geography(d["fips"], "county"),
            "geography_name": name,
            "rate": rate,
            "rate_lci": cells.num(d["rate_lci"]),
            "rate_uci": cells.num(d["rate_uci"]),
            "avg_annual_count": count,
            "suppressed_flag": max(rate_sup, count_sup),
            "recent_trend": cells.trend(d["recent_trend"]),
            "trend_aapc": cells.num(d["trend_aapc"]),
            "trend_aapc_lci": cells.num(d["trend_aapc_lci"]),
            "trend_aapc_uci": cells.num(d["trend_aapc_uci"]),
            "pct_late_stage": cells.num(d["pct_late_stage"]),
            # CI*Rank columns are not kept: the site publishes them for states only, and
            # every county cell is '*' or 'N/A'.
            "rural_urban": None if d["rural_urban"].strip() in ("", "N/A") else d["rural_urban"].strip(),
            "registry_source": src,
        })
    return pd.DataFrame(recs), m.group(1), notes


def parse_risk_export(text: str, source: str):
    preamble, header, rows, notes = split_export(text)
    meta = {
        "data_source": preamble[1].strip("()") if len(preamble) > 1 else "",
        "variable_label": re.sub(r"\s*\(\d+\)\s*$", "", preamble[2]) if len(preamble) > 2 else "",
        "population": preamble[3].split(",")[-1].strip() if len(preamble) > 3 else "",
        "notes": notes,
    }
    if "County Level Modeled" in meta["data_source"]:
        raise ValueError(f"{source}: county modeled estimates returned for a state request")
    h = [c.lower() for c in header]
    pct_i = next((i for i, c in enumerate(h) if "percent" in c), None)
    if pct_i is None:
        raise ValueError(f"{source}: no Percent column in header {header}")
    lci_i = next((i for i, c in enumerate(h) if "lower" in c), None)
    uci_i = next((i for i, c in enumerate(h) if "upper" in c), None)
    n_i = next((i for i, c in enumerate(h) if "respondents" in c), None)
    cells = Cells(source, note_texts(notes))

    def cell(r, i):
        return r[i] if i is not None and i < len(r) else ""

    recs = []
    for r in rows:
        name, _ = split_name(r[0])
        pct, sup = cells.value(cell(r, pct_i))
        recs.append({
            "geography": geography(r[1], "state"),
            "geography_name": name,
            "percent": pct,
            "percent_lci": cells.num(cell(r, lci_i)),
            "percent_uci": cells.num(cell(r, uci_i)),
            "n_respondents": cells.num(cell(r, n_i)),
            "suppressed_flag": sup,
        })
    return pd.DataFrame(recs), meta


# --------------------------------------------------------------------------- crosswalk

GROUP_KEYS = ["breakdown", "cancer_code", "sex", "race_ethnicity", "age", "stage"]

# Recodes not in the us-rates crosswalk. SEER's combined "Bedford City and County, VA"
# (51917) is the same area as current Bedford County (51019): Bedford city became part of
# Bedford County in 2013. The site currently publishes 51019 itself and 51917 only as an
# empty row, so 51917 is dropped; if 51917 ever carries values instead, it is recoded.
EXTRA_CROSSWALK = {
    "51019": {"legacy_geographies": [{
        "fips": "51917", "name": "Bedford City and County", "relationship": "same_area",
        "percent_of_legacy": 100, "percentage_basis": "population",
    }]},
}


def load_geo_refs(refresh: bool, sleep: float):
    crosswalk = json.loads(fetch(CROSSWALK_URL, "geography-crosswalk.json", refresh, sleep,
                                 validate=lambda t: "geographies" in json.loads(t)))
    raw = fetch(ALL_FIPS_URL, "all_fips.csv.gz", refresh, sleep, binary=True,
                validate=lambda b: len(gzip.decompress(b)) > 0)
    all_fips = pd.read_csv(io.BytesIO(raw), compression="gzip", sep="\t", dtype=str)
    overlap = set(EXTRA_CROSSWALK) & set(crosswalk["geographies"])
    if overlap:
        raise ValueError(f"us-rates crosswalk now covers {sorted(overlap)}; remove from EXTRA_CROSSWALK")
    return {**crosswalk["geographies"], **EXTRA_CROSSWALK}, all_fips


def apply_crosswalk(inc: pd.DataFrame, crosswalk: dict, all_fips: pd.DataFrame) -> pd.DataFrame:
    """Replace legacy county codes with current county equivalents.

    For each current geography, the rate is recombined from the legacy counties it contains:
    count = sum(count_l * share_l) and population = sum(count_l / rate_l * 1e5 * share_l),
    where share_l is the crosswalk's percent_of_legacy / 100. A result is suppressed when
    any contributing legacy value is suppressed. Confidence intervals, trends,
    late-stage percent and rural/urban cannot be recombined and are left empty, except for
    a current geography that is the same area as a single legacy one, which keeps every value.
    """
    present = set(inc["geography"])
    legacy_used, new_frames = set(), []
    names = all_fips.set_index("geography")["geography_name"].to_dict()
    abbr = all_fips.set_index("geography")["state"].to_dict()
    state_names = {abbr[g]: n for g, n in names.items() if len(g) == 2 and isinstance(n, str)}

    for new_geo, entry in crosswalk.items():
        parts = [(p["fips"], p["percent_of_legacy"] / 100, p["relationship"])
                 for p in entry["legacy_geographies"] if p["fips"] in present]
        if not parts:
            continue
        if new_geo in present:
            # The site already publishes the current code; the legacy one must be an empty
            # placeholder, which is dropped.
            legacy = inc[inc["geography"].isin([p[0] for p in parts])]
            if legacy["suppressed_flag"].eq(1).all() and legacy["rate"].isna().all():
                legacy_used |= {p[0] for p in parts}
                print(f"  crosswalk: dropped empty {sorted(p[0] for p in parts)}; "
                      f"{new_geo} is published directly")
                continue
            raise ValueError(f"crosswalk: both {new_geo} and legacy {[p[0] for p in parts]} "
                             f"have published values")
        if len(parts) != len(entry["legacy_geographies"]):
            raise ValueError(f"crosswalk: {new_geo} needs legacy {entry['legacy_geographies']} "
                             f"but only {[p[0] for p in parts]} are in the data")
        legacy_used |= {p[0] for p in parts}
        geo_name = f"{names.get(new_geo, new_geo)}, {state_names.get(abbr.get(new_geo), '')}".strip(", ")

        if len(parts) == 1 and parts[0][2] == "same_area":
            out = inc[inc["geography"] == parts[0][0]].copy()
        else:
            sub = pd.concat([inc[inc["geography"] == l].assign(_w=w) for l, w, _ in parts])
            sub["_pop"] = sub["avg_annual_count"] / sub["rate"] * 1e5 * sub["_w"]
            sub["_cnt"] = sub["avg_annual_count"] * sub["_w"]
            first = sub.drop_duplicates(GROUP_KEYS).set_index(GROUP_KEYS)
            g = sub.groupby(GROUP_KEYS)
            agg = pd.DataFrame({
                "_cnt": g["_cnt"].sum(min_count=1),
                "_pop": g["_pop"].sum(min_count=1),
                "_sup": g["suppressed_flag"].max(),
                "_n": g["geography"].nunique(),
            })
            agg["_ok"] = (agg["_sup"] == 0) & (agg["_n"] == len(parts))
            out = first[["cancer_site", "time"]].join(agg).reset_index()
            out["rate"] = (out["_cnt"] / out["_pop"] * 1e5).where(out["_ok"]).round(1)
            out["avg_annual_count"] = out["_cnt"].where(out["_ok"]).round(1)
            out["suppressed_flag"] = (~out["_ok"]).astype(int)
            out = out.drop(columns=["_cnt", "_pop", "_sup", "_n", "_ok"])
        out["geography"] = new_geo
        out["geography_name"] = geo_name
        out["geography_crosswalked"] = 1
        new_frames.append(out)

    if not legacy_used:
        return inc
    print(f"  crosswalk: replaced {sorted(legacy_used)} with "
          f"{sorted(f['geography'].iat[0] for f in new_frames)}")
    out = pd.concat([inc[~inc["geography"].isin(legacy_used)]] + new_frames, ignore_index=True)
    return out[inc.columns]


# --------------------------------------------------------------------------- datasets


def incidence_strata(cfg: dict, code: str) -> list[tuple[str, str, str, str]]:
    """(breakdown, race, age, stage) for one site: one dimension varied at a time."""
    ages = codes_of(cfg["inc_consts"], cfg["inc_age_rule"](code))
    stages = codes_of(cfg["inc_consts"], cfg["inc_stage_rule"](code))
    base_age, base_stage = ages[0], ALL_CODES["stage"]
    strata = [("overall", "00", base_age, base_stage)]
    strata += [("race", r, base_age, base_stage) for r in cfg["inc_races"] if r != "00"]
    strata += [("age", "00", a, base_stage) for a in ages if a != base_age]
    strata += [("stage", "00", base_age, s) for s in stages if s != base_stage]
    return strata


def build_incidence(cfg: dict, refresh: bool, sleep: float):
    jobs = [
        (code, sex, s)
        for code in cfg["cancer_sites"]
        for sex in codes_of(cfg["inc_consts"], cfg["inc_sex_rule"](code))
        for s in incidence_strata(cfg, code)
    ]
    frames, footnotes, expected_geos, periods = [], {}, None, set()
    for n, (code, sex, (breakdown, race, age, stage)) in enumerate(jobs, 1):
        params = {
            "stateFIPS": "00", "areatype": "county", "cancer": code, "race": race,
            "sex": sex, "age": age, "stage": stage, "year": "0", "type": "incd",
            "sortVariableName": "rate", "sortOrder": "default",
        }
        cache = f"incidence/{code}_s{sex}_r{race}_a{age}_st{stage}.csv"
        text = fetch_export("incidencerates/index.php", params, cache, refresh, sleep)
        df, period, notes = parse_incidence_export(text, cache)
        geos = set(df["geography"])
        expected_geos = expected_geos or geos
        if geos != expected_geos:
            raise ValueError(f"{cache}: geographies differ from the first export "
                             f"(missing {sorted(expected_geos - geos)[:5]}, "
                             f"extra {sorted(geos - expected_geos)[:5]})")
        periods.add(period)
        for nt in notes:
            footnotes.setdefault(nt, None)
        strata_cols = {
            "breakdown": breakdown,
            "cancer_code": code,
            "cancer_site": cfg["cancer_sites"][code],
            "sex": label(SEX_LABELS, sex, "sex"),
            "race_ethnicity": label(RACE_LABELS, race, "race"),
            "age": age_label(cfg, age),
            "stage": stage_label(cfg, stage),
        }
        for i, (col, val) in enumerate(strata_cols.items()):
            df.insert(i, col, val)
        df.insert(len(strata_cols) + 2, "time", end_year_date(period))
        df["geography_crosswalked"] = 0
        frames.append(df)
        if n % 50 == 0 or n == len(jobs):
            print(f"  incidence: {n}/{len(jobs)} exports ({period})")
    if len(periods) != 1:
        raise ValueError(f"incidence exports cover different periods: {sorted(periods)}")
    return pd.concat(frames, ignore_index=True), list(footnotes), periods.pop()


def build_risk(cfg: dict, refresh: bool, sleep: float):
    rc = cfg["risk_consts"]
    frames, levels, skipped, expected_geos, geo_names = [], {}, [], None, {}
    for topic, topic_label in cfg["risk_topics"].items():
        array = rc["topic_arrays"].get(topic)
        if array is None:
            raise ValueError(f"site JavaScript changed: no variable list for topic {topic!r}")
        for var, var_label in rc[array]:
            if "0" not in codes_of(rc, cfg["risk_datatype_rule"](var)):
                skipped.append(f"{var} ({var_label})")
                continue
            sexes = codes_of(rc, cfg["risk_sex_rule"](var))
            sex = "0" if "0" in sexes else sexes[0]
            races = codes_of(rc, cfg["risk_race_rule"](var))
            for race in races:
                params = {
                    "topic": topic, "risk": var, "race": race, "sex": sex, "datatype": "0",
                    "statefips": "00", "type": "risk", "sortVariableName": "default",
                    "sortOrder": "default",
                }
                cache = f"risk/{var}_r{race}.csv"
                text = fetch_export("risk/index.php", params, cache, refresh, sleep)
                df, meta = parse_risk_export(text, cache)
                geos = set(df["geography"])
                expected_geos = expected_geos or geos
                if geos - expected_geos:
                    raise ValueError(f"{cache}: unexpected geographies "
                                     f"{sorted(geos - expected_geos)}")
                missing = sorted(expected_geos - geos)
                if missing:
                    # Some race-specific exports leave out states with no data instead of
                    # marking them; add them as suppressed so every measure has every state.
                    print(f"  [info] {cache}: states not listed by the site, added as "
                          f"suppressed: {missing}")
                    df = pd.concat([df, pd.DataFrame({
                        "geography": missing,
                        "geography_name": [geo_names[g] for g in missing],
                        "suppressed_flag": 1,
                    })], ignore_index=True)
                geo_names.update(zip(df["geography"], df["geography_name"]))
                t = end_year_date(meta["data_source"])
                if race == "00":
                    levels[var] = {
                        "variable": meta["variable_label"],
                        "site_label": var_label,
                        "topic": topic_label,
                        "population": meta["population"],
                        "data_source": meta["data_source"],
                        "time": t,
                        "notes": meta["notes"],
                    }
                cols = {
                    "variable_code": var,
                    "variable": meta["variable_label"],
                    "topic": topic_label,
                    "population": meta["population"],
                    "sex": label(SEX_LABELS, sex, "sex"),
                    "race_ethnicity": label(RACE_LABELS, race, "race"),
                }
                for i, (col, val) in enumerate(cols.items()):
                    df.insert(i, col, val)
                df.insert(len(cols) + 2, "time", t)
                frames.append(df)
            print(f"  risk {var:5s} {len(races)} race group(s)")
    if skipped:
        print("  [info] county modeled estimates only (no state estimates), not pulled: "
              + "; ".join(skipped))
    return pd.concat(frames, ignore_index=True), levels


# --------------------------------------------------------------------------- measure_info


def measure_info(inc_notes: list[str], period: str, levels: dict, accessed: int) -> dict:
    notes = note_texts(inc_notes)
    # The [stage note] differs between all-stage and late-stage exports; keep the late one.
    late_note = next((n[len("[stage note]"):].strip() for n in inc_notes
                      if n.startswith("[stage note] Late Stage")), "")
    all_stage_note = next((n[len("[stage note]"):].strip() for n in inc_notes
                           if n.startswith("[stage note] All Stages")), "")
    trend_lines = " ".join(n for n in inc_notes if re.match(r"(Rising|Stable|Falling) when", n))
    end = end_year_date(period)
    rolling = (f"Values are a rolling 5-year average for {period}. `time` is the last year of "
               f"the period ({end}).")
    src = [{"id": SOURCE_ID}]

    def entry(id_, short, long_, desc, mtype, unit, file):
        return {
            "id": id_, "short_name": short, "long_name": long_, "category": "chronic",
            "short_description": short, "long_description": desc,
            "measure_type": mtype, "unit": unit, "time_resolution": "Year",
            "file": file, "sources": src,
        }

    inc_file, risk_file = "incidence_county.parquet", "screening_risk_factors_state.parquet"
    rate_note = notes.get("[rate note]", "")
    out = {
        "rate": entry(
            "rate", "Age-adjusted cancer incidence rate", "Age-adjusted cancer incidence rate per 100,000",
            f"{rate_note} {rolling} Rows are cancer site x sex, with race/ethnicity, age and late "
            "stage each varied separately (see `breakdown`). Age groups overlap (<50 and 50+; "
            "<65 and 65+) and must not be summed.",
            "Rate", "Cases per 100,000", inc_file),
        "rate_lci": entry("rate_lci", "Rate, lower 95% confidence limit",
                          "Lower 95% confidence interval of the age-adjusted incidence rate",
                          f"{rolling}", "Rate", "Cases per 100,000", inc_file),
        "rate_uci": entry("rate_uci", "Rate, upper 95% confidence limit",
                          "Upper 95% confidence interval of the age-adjusted incidence rate",
                          f"{rolling}", "Rate", "Cases per 100,000", inc_file),
        "avg_annual_count": entry("avg_annual_count", "Average annual count",
                                  "Average annual number of new cancer cases",
                                  f"Average Annual Count as published by the site. {rolling} For "
                                  "rows with geography_crosswalked == 1 the count is allocated "
                                  "from legacy counties by the crosswalk shares, so it can be "
                                  "fractional.",
                                  "Count", "Count", inc_file),
        "recent_trend": entry("recent_trend", "Recent trend", "Recent trend in incidence rates",
                              trend_lines,
                              "Category", "rising | stable | falling", inc_file),
        "trend_aapc": entry("trend_aapc", "Recent 5-year trend (AAPC)",
                            "Recent 5-year trend in incidence rates, average annual percent change",
                            notes.get("[trend note]", notes.get("[recent trend note]", "")),
                            "Percent", "Percent change per year", inc_file),
        "trend_aapc_lci": entry("trend_aapc_lci", "Recent trend (AAPC), lower 95% confidence limit",
                                "Lower 95% Confidence Interval of the Recent 5-Year Trend in "
                                "Incidence Rates", trend_lines,
                                "Percent", "Percent change per year", inc_file),
        "trend_aapc_uci": entry("trend_aapc_uci", "Recent trend (AAPC), upper 95% confidence limit",
                                "Upper 95% Confidence Interval of the Recent 5-Year Trend in "
                                "Incidence Rates", trend_lines,
                                "Percent", "Percent change per year", inc_file),
        "pct_late_stage": entry("pct_late_stage", "Percent of cases at late stage",
                                "Percent of Cases with Late Stage",
                                f"Filled only for breakdown == 'stage'. {late_note}",
                                "Percent", "Percent", inc_file),
        "stage": entry("stage", "Stage", "Cancer stage at diagnosis",
                       f"Overall: {all_stage_note} Late: {late_note}",
                       "Category", "Overall | Late", inc_file),
        "breakdown": entry(
            "breakdown", "Breakdown", "Which dimension the row varies",
            "overall = all races, all ages, all stages; race = one race/ethnicity group (all "
            "ages, all stages); age = one age group (all races, all stages); stage = late stage "
            "(all races, all ages). Every breakdown is crossed with cancer site and sex. Filter "
            "on breakdown so overall rows are not counted twice.",
            "Category", "overall | race | age | stage", inc_file),
        "cancer_code": entry("cancer_code", "Cancer site code",
                             "Cancer site code used by State Cancer Profiles",
                             "The value of the site's Cancer selection for this row.",
                             "Identifier", "Code", inc_file),
        "cancer_site": entry("cancer_site", "Cancer site",
                             "Cancer site name used by State Cancer Profiles",
                             "The label of the site's Cancer selection for this row. Rates are "
                             "for invasive cancer only (except for bladder cancer which is "
                             "invasive and in situ) or unless otherwise specified.",
                             "Category", "Name", inc_file),
        "geography_name": entry("geography_name", "Geography name", "Name of the geography",
                                "As published by the site (registry footnote numbers removed). "
                                "Rows with geography_crosswalked == 1 use the name from PopHIVE "
                                f"all_fips ({ALL_FIPS_URL}).",
                                "Category", "Name", f"{inc_file}, {risk_file}"),
        "rural_urban": entry("rural_urban", "Rural/urban", "Rural-urban county classification",
                             notes.get("[rural urban note]", ""), "Category", "Rural | Urban", inc_file),
        "registry_source": entry(
            "registry_source", "Registry source footnote",
            "Footnote number identifying the registry data source for the row",
            " ".join(f"{k} {v}" for k, v in notes.items() if re.match(r"\(\d+\)", k)),
            "Category", "Footnote number", inc_file),
        "geography_crosswalked": entry(
            "geography_crosswalked", "Geography converted with crosswalk",
            "1 if the row was converted from legacy county codes",
            "State Cancer Profiles still publishes the 8 legacy Connecticut counties and the "
            "Valdez-Cordova Census Area. These are converted to current county equivalents with "
            f"the PopHIVE/us-rates geography crosswalk ({CROSSWALK_URL}): counts are allocated by "
            "the crosswalk's percent_of_legacy (town-based for Connecticut, population-based for "
            "Alaska) and the rate is recombined as allocated count / allocated population, where "
            "population is implied by count / rate. This is an approximation of the age-adjusted "
            "rate. Confidence intervals, trends, late-stage percent and rural/urban are left "
            "empty for these rows. A result is suppressed if any contributing legacy county is. "
            "The site also lists Bedford City and County, Virginia (51917) as an empty row in "
            "every export while publishing Bedford County, Virginia (51019) directly; 51917 is "
            "dropped.",
            "Flag", "0/1", inc_file),
        "suppressed_flag": entry(
            "suppressed_flag", "Suppressed", "1 if the value was suppressed by the source",
            "1 when State Cancer Profiles did not publish the value (shown on the site as '*', "
            "'3 or fewer', 'data not available', or a footnote saying data are not available for "
            "that geography and group). The value is left missing, not imputed.",
            "Flag", "0/1", f"{inc_file}, {risk_file}"),
        "percent": {
            **entry("percent", "Screening or risk factor prevalence",
                    "Percent of the population with the screening or risk factor",
                    "State-level direct estimates. Each `variable_code` is described under "
                    "`levels`, with the survey, data year and the site's own footnotes. `time` is "
                    "the last year of the survey period. For BRFSS variables the United States "
                    "value is a median of the states, not a percent.",
                    "Percent", "Percent", risk_file),
            "levels": levels,
        },
        "percent_lci": entry("percent_lci", "Percent, lower 95% confidence limit",
                             "Lower 95% Confidence Interval of the percent",
                             "As published. Empty where the site gives no interval, including "
                             "the United States value for BRFSS variables (a median of the "
                             "states) and the smoke-free law variables.",
                             "Percent", "Percent", risk_file),
        "percent_uci": entry("percent_uci", "Percent, upper 95% confidence limit",
                             "Upper 95% Confidence Interval of the percent",
                             "As published. Empty where the site gives no interval, including "
                             "the United States value for BRFSS variables (a median of the "
                             "states) and the smoke-free law variables.",
                             "Percent", "Percent", risk_file),
        "n_respondents": entry("n_respondents", "Respondents with factor",
                               "Number of Respondents with Screening or Risk Factor",
                               "As published, for the survey variables that report it. Empty "
                               "for variables whose export has no respondent column.",
                               "Count", "Count", risk_file),
        "variable_code": entry("variable_code", "Variable code",
                               "Screening or risk factor code used by State Cancer Profiles",
                               "The value of the site's Screening and Risk Factors selection. Each "
                               "code is described under percent.levels.",
                               "Identifier", "Code", risk_file),
        "variable": entry("variable", "Variable", "Screening or risk factor name",
                          "The variable title of the site's export.", "Category", "Name", risk_file),
        "topic": entry("topic", "Topic", "Screening and risk factor topic",
                       "The label of the site's Topic selection.", "Category", "Name", risk_file),
        "population": entry("population", "Population",
                            "Age group or population the estimate covers",
                            "From the subtitle of the site's export, e.g. 'Ages 18+' or 'High "
                            "School Students'.", "Category", "Name", risk_file),
        "_sources": {
            SOURCE_ID: {
                "name": "State Cancer Profiles",
                "url": "https://statecancerprofiles.cancer.gov/",
                "organization": "National Cancer Institute and Centers for Disease Control and Prevention",
                "organization_url": "https://www.cancer.gov/",
                "description": (
                    "State Cancer Profiles is an interactive map engine produced in collaboration "
                    "between the National Cancer Institute and Centers for Disease Control and "
                    "Prevention. It was developed with the goal to provide a geographic profile of "
                    "cancer burden in the United States and reveal geographic patterns of cancer "
                    "incidence, mortality, risk factors for cancer, and cancer screening, across "
                    "different population subgroups. The Profiles Web site brings together data "
                    "that are collected from public health surveillance systems by using either "
                    "their published reports or public use files. The data may appear dated but it "
                    "is the most recent that has completed the national data synthesis and quality "
                    "assurance processes. Many states provide Web sites with just their state's "
                    "data. This data may be more recent or in more detail than can be provided "
                    "nationally."
                ),
                "restrictions": "Public domain. CDC data is generally not subject to copyright restrictions.",
                "date_accessed": accessed,
            }
        },
        "_catalog": {
            "summary": (
                "County-level cancer incidence rates by cancer site, sex, race/ethnicity, age "
                "group and late stage, and state-level cancer screening and risk factor "
                "prevalence, from State Cancer Profiles."
            ),
            "search_terms": ["cancer", "incidence", "screening", "risk factors", "smoking",
                             "obesity", "mammography", "colorectal screening", "HPV vaccination"],
            "bucket": [],
            "files": {
                inc_file: "Cancer site x sex, with race/ethnicity, age group and late stage each "
                          "varied separately (breakdown)",
                risk_file: "Screening or risk factor variable, by race/ethnicity where published",
            },
        },
    }
    return out


def accessed_year() -> int:
    for f in sorted(RAW_DIR.glob("incidence/*.csv"))[:1]:
        m = re.search(r"Created by statecancerprofiles\.cancer\.gov on (\d+/\d+/(\d{4}))",
                      f.read_text(encoding="utf-8"))
        if m:
            return int(m.group(2))
    return datetime.now().year


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--refresh", action="store_true", help="re-download instead of using raw/ cache")
    ap.add_argument("--sleep", type=float, default=0.3, help="seconds between requests")
    args = ap.parse_args()
    OUT_DIR.mkdir(exist_ok=True)

    print("Reading site configuration...")
    cfg = load_site_config(args.refresh, args.sleep)
    crosswalk, all_fips = load_geo_refs(args.refresh, args.sleep)

    print("State-level screening & risk factors...")
    risk, levels = build_risk(cfg, args.refresh, args.sleep)

    print("County-level incidence...")
    inc, inc_notes, period = build_incidence(cfg, args.refresh, args.sleep)
    inc = apply_crosswalk(inc, crosswalk, all_fips)

    unknown = sorted(set(inc["geography"]) - set(all_fips["geography"]))
    if unknown:
        print(f"  [warn] county codes not in all_fips: {unknown}")

    inc.to_parquet(OUT_DIR / "incidence_county.parquet", index=False)
    risk.to_parquet(OUT_DIR / "screening_risk_factors_state.parquet", index=False)
    MEASURE_INFO.write_text(json.dumps(measure_info(inc_notes, period, levels, accessed_year()),
                                       indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nWrote {len(inc):,} incidence and {len(risk):,} screening/risk rows to {OUT_DIR}, "
          f"and {MEASURE_INFO.name}")


if __name__ == "__main__":
    main()
