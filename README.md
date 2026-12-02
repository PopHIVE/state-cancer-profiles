# state-cancer-profiles

Ingests data from NCI/CDC [State Cancer Profiles](https://statecancerprofiles.cancer.gov/) into tidy long-format Parquet files.

```
pip install pandas pyarrow
python ingest.py            # uses cached downloads in raw/ if present
python ingest.py --refresh  # re-download everything (~800 requests, ~15 min)
```

The lists of cancer sites, risk-factor variables, race and age groups, and the rules for which sex, age, stage and race apply to each site or variable, are read from the site's own form and JavaScript. New sites or variables are picked up automatically. A group code with no output label, or a cell value the script does not recognize, stops the run instead of being guessed.

## Outputs

| File | Geography | Contents |
|---|---|---|
| `data/incidence_county.parquet` | County (+ US `00`) | Age-adjusted incidence rate per 100,000 for every cancer site × sex, with 95% CI, average annual count, recent 5-year trend (AAPC) and rural/urban. (The site's CI*Rank is not kept: it is not published for counties.) Breakdowns are pulled **one at a time**; see below. |
| `data/screening_risk_factors_state.parquet` | State, DC, PR (+ US `00`) | State-level direct estimates (%) for every screening and risk-factor variable the site publishes at state level: alcohol, colorectal screening, BMI/diet/physical activity, smoking and smoke-free laws, HPV vaccination, mammography, Pap test. By race/ethnicity for the BRFSS and YRBSS variables; others are all races only. |
| `measure_info.json` | | Definitions of every column and every risk-factor variable (`percent.levels`), using the footnotes the site publishes with each export, plus the source description. |

### Conventions

- `geography`: `"00"` national, 2-digit state, 5-digit county (strings). The site's non-standard state codes (Alaska `02900`, DC `11001`, Puerto Rico `72001`) are normalized.
- `time`: `YYYY-12-31` of the last year of the data period. Incidence is a **rolling 5-year average** (currently 2019–2023, so `time` is `2023-12-31`). Risk-factor years vary by survey (see `measure_info.json`).
- All-groups label is `Overall` for `sex`, `race_ethnicity`, `age` and `stage`.
- `race_ethnicity`: `White`, `Black`, `AIAN`, `API` (Asian/Pacific Islander) are non-Hispanic; `Hispanic` is any race. The YRBSS variables use `Asian` and `NHPI` instead of `API`.
- `suppressed_flag = 1` when the site did not publish the value, for any reason (small numbers, or a registry or state not presenting that group). The value is left missing, not imputed. For two YRBSS race exports the site leaves out states with no data; those states are added as suppressed rows.

### Incidence breakdowns

`breakdown` says which dimension was varied; the others are `Overall`. Every breakdown is crossed with cancer site × sex.

| `breakdown` | race_ethnicity | age | stage |
|---|---|---|---|
| `overall` | Overall | Overall | Overall |
| `race` | White, Black, AIAN, API, Hispanic | Overall | Overall |
| `age` | Overall | <50, 50+, <65, 65+ | Overall |
| `stage` | Overall | Overall | Late (regional & distant), 18 sites |

- **Age groups overlap** (<50 / 50+ and <65 / 65+ are two separate splits). Do not sum them.
- Childhood sites only have one age group (<15 or <20), so they have no `age` breakdown.
- Late-stage rows have `pct_late_stage` but no trend columns.
- Filter on `breakdown` to avoid counting the overall rows twice.

### Legacy counties

The site still publishes the 8 legacy Connecticut counties and the former Valdez-Cordova Census Area, AK. These are converted to current county equivalents (CT planning regions `09110`–`09190`, AK `02063`/`02066`) with the [PopHIVE/us-rates geography crosswalk](https://github.com/PopHIVE/us-rates/blob/main/geography-crosswalk.json) and flagged `geography_crosswalked = 1`. Counts are allocated by the crosswalk shares, and the rate is recombined as allocated count / implied population. This approximates the age-adjusted rate, and the allocated counts can be fractional. CIs, trends, late-stage percent and rural/urban are left empty for these rows. A converted value is suppressed if any contributing legacy county is suppressed.

The site lists Bedford City and County, VA (`51917`) only as an empty row (suppressed in every export) and publishes Bedford County's data under `51019`, so `51917` is dropped. If it ever carries values while `51019` does too, the run stops.

### Not included

Screening/risk variables that the site only publishes as county-level modeled estimates: colonoscopy in past 10 years, FOBT, "guidance sufficient" CRC, PSA screening, former smoking.
