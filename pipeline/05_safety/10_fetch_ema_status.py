"""Stage 05, step 10: fetch EMA human-medicines report and reconcile non-US regulatory status (G13).

KNOWN_GAPS.md G13 notes that 22 of the top 100 compounds are approved only
outside the United States and therefore have no openFDA label. This script
downloads the official European Medicines Agency (EMA) bulk report
(``medicines-output-medicines-report_en.xlsx``) into ``data/raw/ema/`` with
``PROVENANCE.md`` and SHA-256, parses the XLSX using Python's standard library
(``zipfile`` + ``xml.etree.ElementTree``), and matches all 100 shortlisted
candidates by INN / active substance name.

Note: EMA centrally authorised products (EPARs) cover innovative, oncology,
orphan, and newer medicines; older nationally authorised European generics
(e.g. bromazepam, sulpiride, gliclazide) are authorised at national member-state
level rather than centrally by EMA, and are reported transparently as
``not_in_ema_central_epar``.

Usage::

    uv run python pipeline/05_safety/10_fetch_ema_status.py
"""

from __future__ import annotations

import csv
import re
import sys
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from tfm import paths  # noqa: E402
from tfm.run import Run, fail  # noqa: E402

STAGE = "05_safety"
RAW_EMA = paths.RAW / "ema"
PROVENANCE = RAW_EMA / "PROVENANCE.md"
EMA_URL = "https://www.ema.europa.eu/en/documents/report/medicines-output-medicines-report_en.xlsx"
EMA_XLSX = RAW_EMA / "medicines-output-medicines-report_en.xlsx"
USER_AGENT = "tfm-idh1-pipeline/0.1 (academic research; python-urllib)"

THREE_AXES = paths.TABLES / "report_three_axes.csv"
OUT_CSV = paths.TABLES / "safety_ema_status.csv"


def fetch_ema(run: Run) -> Path:
    paths.ensure(RAW_EMA)
    if EMA_XLSX.exists() and PROVENANCE.exists():
        run.say(f"using cached {EMA_XLSX} (sha256 {paths.sha256(EMA_XLSX)[:16]})")
        return EMA_XLSX
    req = urllib.request.Request(EMA_URL, headers={"User-Agent": USER_AGENT})
    raw = urllib.request.urlopen(req, timeout=120).read()
    EMA_XLSX.write_bytes(raw)
    digest = paths.sha256(EMA_XLSX)
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    PROVENANCE.write_text(
        "\n".join([
            "# Provenance: EMA Human Medicines Report (EPAR)",
            "",
            f"- **Retrieved:** {now}",
            f"- **Source:** `{EMA_URL}`",
            f"- **File:** `{EMA_XLSX.name}` ({len(raw)} bytes, SHA-256 `{digest}`)",
            "- **Script:** `pipeline/05_safety/10_fetch_ema_status.py`",
            "",
        ]),
        encoding="utf-8",
    )
    run.say(f"fetched {EMA_XLSX.name} ({len(raw)} bytes, sha256 {digest[:16]})")
    return EMA_XLSX


def col_letters_to_idx(ref: str) -> int:
    letters = "".join(c for c in ref if c.isalpha())
    idx = 0
    for ch in letters:
        idx = idx * 26 + (ord(ch.upper()) - ord("A") + 1)
    return idx - 1


def read_xlsx_rows(xlsx_path: Path) -> list[list[str]]:
    """Minimal stdlib XLSX reader for the first worksheet."""
    ns = {"x": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(xlsx_path) as zf:
        shared: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall("x:si", ns):
                shared.append("".join(t.text or "" for t in si.findall(".//x:t", ns)))
        sheet_names = [n for n in zf.namelist() if n.startswith("xl/worksheets/sheet") and n.endswith(".xml")]
        sheet_names.sort()
        root = ET.fromstring(zf.read(sheet_names[0]))
        rows: list[list[str]] = []
        for row_el in root.findall(".//x:sheetData/x:row", ns):
            vals: dict[int, str] = {}
            max_c = -1
            for c in row_el.findall("x:c", ns):
                idx = col_letters_to_idx(c.attrib.get("r", "A1"))
                max_c = max(max_c, idx)
                t = c.attrib.get("t", "")
                v_el = c.find("x:v", ns)
                is_el = c.find("x:is", ns)
                if t == "s" and v_el is not None and v_el.text is not None:
                    vals[idx] = shared[int(v_el.text)]
                elif t == "inlineStr" and is_el is not None:
                    vals[idx] = "".join(x.text or "" for x in is_el.findall(".//x:t", ns))
                elif v_el is not None and v_el.text is not None:
                    vals[idx] = v_el.text
                else:
                    vals[idx] = ""
            if max_c >= 0:
                rows.append([vals.get(i, "") for i in range(max_c + 1)])
        return rows


def main() -> None:
    with Run(STAGE, "10_fetch_ema_status") as run:
        xlsx = fetch_ema(run)
        raw_rows = read_xlsx_rows(xlsx)

        # Find header row containing "Category" and "Active substance" (or "INN")
        hdr_idx = None
        for i, r in enumerate(raw_rows[:25]):
            joined = " | ".join(r).lower()
            if "active substance" in joined or "international non-proprietary name" in joined:
                hdr_idx = i
                break
        if hdr_idx is None:
            fail("could not locate header row in EMA XLSX")

        headers = [h.strip() for h in raw_rows[hdr_idx]]
        run.say(f"EMA header at row {hdr_idx}: {len(headers)} columns")

        def find_col(*keywords: str) -> int | None:
            for idx, h in enumerate(headers):
                hl = h.lower()
                if all(k in hl for k in keywords):
                    return idx
            return None

        c_cat = find_col("category")
        c_name = find_col("name of medicine") or find_col("medicine name")
        c_inn = find_col("international non-proprietary") or find_col("inn")
        c_sub = find_col("active substance")
        c_stat = find_col("authorisation status") or find_col("medicine status")
        c_ind = find_col("therapeutic indication") or find_col("indication")
        c_url = find_col("url")

        ema_records = []
        for r in raw_rows[hdr_idx + 1:]:
            if c_cat is not None and c_cat < len(r) and r[c_cat].strip().lower() != "human":
                continue
            inn = (r[c_inn] if c_inn is not None and c_inn < len(r) else "").strip()
            sub = (r[c_sub] if c_sub is not None and c_sub < len(r) else "").strip()
            ema_records.append({
                "name": (r[c_name] if c_name is not None and c_name < len(r) else "").strip(),
                "inn": inn,
                "active_substance": sub,
                "status": (r[c_stat] if c_stat is not None and c_stat < len(r) else "").strip(),
                "indication": (r[c_ind] if c_ind is not None and c_ind < len(r) else "").strip(),
                "url": (r[c_url] if c_url is not None and c_url < len(r) else "").strip(),
                "search_blob": f" {inn.lower()} ; {sub.lower()} ",
            })

        run.say(f"loaded {len(ema_records)} EMA human medicine records")

        out_rows = []
        matched_total = 0
        matched_no_fda = 0
        paed_indication_hits = 0

        with THREE_AXES.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                pref = r["pref_name"].strip()
                pat = re.compile(rf"(?<![a-z0-9]){re.escape(pref.lower())}(?![a-z0-9])")
                hits = [e for e in ema_records if pat.search(e["search_blob"])]
                auth_hits = [e for e in hits if "authorised" in e["status"].lower() and "withdrawn" not in e["status"].lower()]
                paed_hits = [
                    e for e in auth_hits
                    if any(k in e["indication"].lower() for k in ("paediatric", "pediatric", "children", "adolescent", "months", "years of age"))
                ]
                if hits:
                    matched_total += 1
                    if r["regulatory_status"] == "no_label":
                        matched_no_fda += 1
                if paed_hits:
                    paed_indication_hits += 1

                out_rows.append({
                    "rank": r["rank"],
                    "parent_chembl_id": r["parent_chembl_id"],
                    "pref_name": pref,
                    "fda_regulatory_status": r["regulatory_status"],
                    "withdrawn_flag": r["withdrawn_flag"],
                    "ema_epar_matches": len(hits),
                    "ema_authorised_matches": len(auth_hits),
                    "ema_paediatric_text_hits": len(paed_hits),
                    "ema_statuses": "; ".join(sorted({e["status"] for e in hits if e["status"]})),
                    "ema_medicines": "; ".join(sorted({e["name"] for e in hits if e["name"]})[:4]),
                    "ema_paed_snippet": (paed_hits[0]["indication"][:200] if paed_hits else ""),
                })

        paths.ensure(OUT_CSV.parent)
        with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
            w.writeheader()
            w.writerows(out_rows)

        run.say(f"wrote {OUT_CSV} ({len(out_rows)} compounds)")
        run.say(f"EMA central EPAR matches: {matched_total}/100 (including {matched_no_fda} of the no_label compounds)")
        run.say(f"EMA authorised products mentioning paediatric/children in indication: {paed_indication_hits}")
        for x in out_rows:
            if x["ema_epar_matches"] > 0 and x["fda_regulatory_status"] == "no_label":
                run.say(f"  NO-FDA RESCUED BY EMA: #{x['rank']} {x['pref_name']} ({x['ema_statuses']}): {x['ema_medicines']}")


if __name__ == "__main__":
    main()
