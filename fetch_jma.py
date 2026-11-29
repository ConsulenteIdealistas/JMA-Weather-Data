#!/usr/bin/env python3
"""Fetch hourly JMA data (trial: Hiroshima, 2020) from the official
"Past Weather Data Download" service (気象庁 過去の気象データ・ダウンロード).

Source endpoint (same one the official web UI uses):
  POST https://ds.data.jma.go.jp/risk/obsdl/show/table
  Content-Type: application/x-www-form-urlencoded
  -> returns a Shift_JIS CSV as an attachment (filename=data.csv).

Fixed parameters for this trial (decided in ../weather-data.md):
  station : Hiroshima (広島地方気象台), stationNum "s47765"
            (etrn: prec_no=67, block_no=47765; 34deg23.9'N 132deg27.7'E)
  period  : 2020-01-01 01:00 .. 2021-01-01 00:00 JST (one full year)
  aggrgPeriod "9" = hourly values (時別値)
  elements: 201 = air temperature (degC)
            604 = vapour pressure (hPa)
            605 = relative humidity (%)
            (elementNumList second field is "" as sent by the web UI)
  ymdList : [startYear, endYear, startMonth, endMonth, startDay, endDay]
            (interleaved order used by the official UI)
  option  : {"list": ["obs"], "nyear": 0}  (observed values only)
  csvFlag "1" = store all values numerically; quality info and
            homogeneity numbers are included as extra columns.
  rmkFlag/disconnectFlag "1" = include data flagged as needing care /
            affected by station discontinuity, as-is.

First fetched: 2026-11-30. Re-running this script re-fetches the same
request and overwrites the same output file (idempotent by design);
compare SHA-256 before/after to detect upstream data corrections.

Usage: python3 fetch_jma.py
Output: raw/hiroshima_s47765_2020_hourly.csv  (raw, unmodified bytes)
Access etiquette: this is a single request for one station-year.
Do not loop it at high frequency; JMA asks users to avoid excessive
automated access.
"""

import hashlib
import json
import pathlib
import urllib.parse
import urllib.request

ENDPOINT = "https://ds.data.jma.go.jp/risk/obsdl/show/table"
STATION_NUM = "s47765"          # Hiroshima
YEAR = 2020
ELEMENTS = [["201", ""], ["604", ""], ["605", ""]]  # temp, vapour pressure, RH

OUT = pathlib.Path(__file__).parent / "raw" / f"hiroshima_{STATION_NUM}_{YEAR}_hourly.csv"


def main() -> None:
    params = {
        "stationNumList": json.dumps([STATION_NUM]),
        "aggrgPeriod": "9",
        "elementNumList": json.dumps(ELEMENTS),
        "interAnnualType": "1",
        "ymdList": json.dumps([str(YEAR), str(YEAR), "1", "12", "1", "31"]),
        "option": json.dumps({"list": ["obs"], "nyear": 0}),
        "downloadFlag": "true",
        "rmkFlag": "1",
        "disconnectFlag": "1",
        "youbiFlag": "0",
        "fukenFlag": "0",
        "kijiFlag": "0",
        "csvFlag": "1",
        "jikantaiFlag": "0",
        "jikantaiList": json.dumps([]),
        "ymdLiteral": "1",
    }
    req = urllib.request.Request(
        ENDPOINT,
        data=urllib.parse.urlencode(params).encode(),
        headers={
            "User-Agent": "Mozilla/5.0 (music-box weather fetch; single request)",
            "Content-Type": "application/x-www-form-urlencoded",
        },
    )
    with urllib.request.urlopen(req, timeout=120) as resp:
        disp = resp.headers.get("Content-Disposition", "")
        if "attachment" not in disp:
            raise SystemExit(f"Not a CSV download response: {resp.status} {disp}")
        body = resp.read()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_bytes(body)
    print(f"saved: {OUT} ({len(body)} bytes)")
    print(f"sha256: {hashlib.sha256(body).hexdigest()}")


if __name__ == "__main__":
    main()
