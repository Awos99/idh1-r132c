"""Stage 05, step 9: audit continuous-age and custom paediatric age bands (closes G14).

KNOWN_GAPS.md G14 notes that 21 compounds in ``paediatric_results`` have posted
ClinicalTrials.gov baseline data without the standard ``<=18 years`` category,
reporting age instead as ``Age, Continuous`` (mean/median) or custom bands
(e.g. "Children (1-11 years)", "6 to 11 years").

This script reads the already-fetched ``data/raw/clinicaltrials/`` JSON files
and ``results/tables/safety_trial_studies.csv`` (retrieving nothing), extracts
every continuous-age summary and custom under-18 band for those compounds, and
writes ``results/tables/safety_g14_age_audit.csv``.

Usage::

    uv run python pipeline/05_safety/09_g14_age_audit.py
"""

from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "05_safety"
RAW_CT = paths.RAW / "clinicaltrials"
EXPOSURE_CSV = paths.TABLES / "safety_exposure.csv"
STUDIES_CSV = paths.TABLES / "safety_trial_studies.csv"
OUT_CSV = paths.TABLES / "safety_g14_age_audit.csv"

# Match explicit numeric age ranges like "1-11 years", "6 to 11 years", "< 12 years", "0-17"
RANGE_RE = re.compile(
    r"(?:(?:<|<=|under|below)\s*(\d+(?:\.\d+)?)\s*(year|yr|month|mo|week|wk|day)s?)"
    r"|(?:(\d+(?:\.\d+)?)\s*(?:-|to|–)\s*(\d+(?:\.\d+)?)\s*(year|yr|month|mo|week|wk|day)s?)",
    re.IGNORECASE,
)


def to_years(val: float, unit: str) -> float:
    u = unit.lower()
    if u.startswith("y"):
        return val
    if u.startswith("m"):
        return val / 12.0
    if u.startswith("w"):
        return val / 52.0
    if u.startswith("d"):
        return val / 365.25
    return val


def is_custom_under18_band(title: str) -> bool:
    t = title.strip()
    if not t or t.lower() == "<=18 years":
        return False
    m = RANGE_RE.search(t)
    if m:
        if m.group(1) and m.group(2):
            hi = to_years(float(m.group(1)), m.group(2))
            return hi <= 18.0
        if m.group(3) and m.group(4) and m.group(5):
            hi = to_years(float(m.group(4)), m.group(5))
            return hi <= 18.0
    low = t.lower()
    if any(k in low for k in ("infant", "toddler", "neonate", "newborn", "child", "pediatric", "paediatric", "adolescent")):
        if "adult" not in low and "elderly" not in low and ">=18" not in low and ">18" not in low:
            return True
    return False


def main() -> None:
    with Run(STAGE, "09_g14_age_audit") as run:
        if not EXPOSURE_CSV.exists() or not STUDIES_CSV.exists():
            fail("missing stage 05 exposure/studies tables.")

        g14_compounds: dict[str, dict] = {}
        with EXPOSURE_CSV.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                if r.get("exposure_tier") == "paediatric_results":
                    g14_compounds[r["parent_chembl_id"]] = r

        run.say(f"found {len(g14_compounds)} compounds in paediatric_results (G14)")

        # Map pref_name -> confirmed paediatric NCT IDs with posted results
        paed_ncts: dict[str, set[str]] = {r["pref_name"]: set() for r in g14_compounds.values()}
        with STUDIES_CSV.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                pname = r["pref_name"]
                if pname in paed_ncts and "CHILD" in (r.get("std_ages") or "").upper():
                    if str(r.get("has_results", "")).strip() in ("1", "True", "true", "yes"):
                        paed_ncts[pname].add(r["nct_id"])

        out_rows = []
        rescued_by_band = 0
        rescued_by_cont = 0

        for cid, exp_row in sorted(g14_compounds.items()):
            raw_file = RAW_CT / f"{cid}.json"
            if not raw_file.exists():
                continue
            payload = json.loads(raw_file.read_text(encoding="utf-8"))
            studies = payload.get("studies", []) if isinstance(payload, dict) else payload
            wanted_ncts = paed_ncts[exp_row["pref_name"]]

            custom_band_count = 0
            custom_bands_seen: list[str] = []
            cont_under18_studies = 0
            min_mean_age: float | None = None
            n_studies_inspected = 0

            baseline_map = payload.get("baseline", {}) or {}
            for nct, st in baseline_map.items():
                if wanted_ncts and nct not in wanted_ncts:
                    continue
                bsec = (st.get("resultsSection", {}) or {}).get("baselineCharacteristicsModule", {}) or {}
                measures = bsec.get("measures", [])
                if not measures:
                    continue
                n_studies_inspected += 1

                for m in measures:
                    mtitle = (m.get("title") or "").strip()
                    ml = mtitle.lower()
                    if "age" not in ml:
                        continue
                    param = (m.get("paramType") or "").upper()
                    unit = (m.get("unitOfMeasure") or "years").strip()

                    # Case 1: Continuous age (MEAN / MEDIAN)
                    if param in ("MEAN", "MEDIAN"):
                        for cls in m.get("classes", []):
                            for cat in cls.get("categories", []):
                                for meas in cat.get("measurements", []):
                                    val_s = meas.get("value")
                                    try:
                                        val = to_years(float(val_s), unit)
                                    except (TypeError, ValueError):
                                        continue
                                    if val < 18.0:
                                        if min_mean_age is None or val < min_mean_age:
                                            min_mean_age = val
                        if min_mean_age is not None and min_mean_age < 18.0:
                            cont_under18_studies += 1

                    # Case 2: Custom categorical age bands
                    if param in ("COUNT_OF_PARTICIPANTS", "NUMBER"):
                        for cls in m.get("classes", []):
                            ctitle = (cls.get("title") or "").strip()
                            for cat in cls.get("categories", []):
                                cat_title = (cat.get("title") or "").strip()
                                label = cat_title or ctitle
                                if is_custom_under18_band(label):
                                    # Take the Total group if present, else sum arms
                                    meas_list = cat.get("measurements", [])
                                    nums = []
                                    for meas in meas_list:
                                        try:
                                            nums.append(int(float(meas.get("value"))))
                                        except (TypeError, ValueError):
                                            pass
                                    if nums:
                                        # Last group in CT.gov baseline is usually Total
                                        cnt = max(nums)
                                        if cnt > 0:
                                            custom_band_count += cnt
                                            custom_bands_seen.append(f"{nct}:{label}={cnt}")

            if custom_band_count > 0:
                rescued_by_band += 1
            if min_mean_age is not None and min_mean_age < 18.0:
                rescued_by_cont += 1

            out_rows.append({
                "parent_chembl_id": cid,
                "pref_name": exp_row.get("pref_name", ""),
                "paediatric_results_studies": n_studies_inspected,
                "custom_under18_count_upper": custom_band_count,
                "min_continuous_age_years": round(min_mean_age, 2) if min_mean_age is not None else "",
                "continuous_under18_studies": cont_under18_studies,
                "custom_bands_detail": " | ".join(custom_bands_seen[:6]),
            })

        paths.ensure(OUT_CSV.parent)
        with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
            w.writeheader()
            w.writerows(out_rows)

        run.say(f"wrote {OUT_CSV} ({len(out_rows)} compounds)")
        run.say(f"compounds with counted custom under-18 bands: {rescued_by_band} / {len(out_rows)}")
        run.say(f"compounds with continuous mean/median age < 18y: {rescued_by_cont} / {len(out_rows)}")
        for r in out_rows:
            if r["custom_under18_count_upper"] > 0 or r["min_continuous_age_years"] != "":
                run.say(
                    f"  {r['pref_name']:20s} custom_u18={r['custom_under18_count_upper']:4d} "
                    f"min_cont_age={str(r['min_continuous_age_years']):>5s}y  {r['custom_bands_detail'][:60]}"
                )


if __name__ == "__main__":
    main()
