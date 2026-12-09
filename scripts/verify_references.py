"""Verify candidate reference DOIs against Crossref and save metadata."""
from __future__ import annotations

import json
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOIS = [
    "10.1093/nar/15.3.1281",
    "10.1093/nar/28.1.292",
    "10.1038/nrg2899",
    "10.1016/j.tibtech.2004.04.006",
    "10.1371/journal.pone.0007002",
    "10.1371/journal.pone.0002189",
    "10.1002/biot.201000332",
    "10.1093/bioinformatics/btaa558",
    "10.1093/bioinformatics/btu192",
    "10.1016/S1046-5928(03)00213-4",
    "10.1093/nar/gki614",
    "10.1093/nar/30.10.e43",
    "10.1093/nar/gkm219",
    "10.1093/nar/14.13.5125",
    "10.1093/oxfordjournals.molbev.a040335",
    "10.1016/S0168-9525(00)02041-2",
    "10.1016/0958-1669(95)80082-1",
    "10.1016/0022-2836(89)90260-X",
    "10.2217/14622416.8.8.1075",
    "10.1126/science.220.4598.671",
    "10.1093/bioinformatics/btp163",
    "10.1109/MCSE.2007.55",
    "10.25080/Majora-92bf1922-00a",
    "10.1038/s41586-020-2649-2",
    "10.1016/j.molmed.2014.09.003",
    "10.1016/j.molcel.2015.05.035",
    "10.21775/cimb.013.075",
    "10.1073/pnas.1606724113",
    "10.1093/nar/gkac1052",
    "10.1093/nar/gkad986",
    "10.1093/nar/gkae1023",
    "10.1093/nar/gkae1071",
]


def main() -> None:
    out = {}
    for doi in DOIS:
        url = f"https://api.crossref.org/works/{doi}"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "CodonOpt-thesis/1.0 (mailto:qiu@example.edu)"})
            with urllib.request.urlopen(req, timeout=20) as resp:
                data = json.load(resp)["message"]
            authors = data.get("author", [])
            out[doi] = {
                "ok": True,
                "title": (data.get("title") or [""])[0],
                "container": (data.get("container-title") or [""])[0],
                "year": (data.get("issued", {}).get("date-parts") or [[None]])[0][0],
                "volume": data.get("volume", ""),
                "issue": data.get("issue", ""),
                "page": data.get("page", ""),
                "authors": [f"{a.get('family','')} {a.get('given','')}".strip() for a in authors],
                "doi": data.get("DOI", doi),
            }
            print(f"OK   {doi}  {out[doi]['year']}  {out[doi]['title'][:70]}")
        except Exception as exc:
            out[doi] = {"ok": False, "error": str(exc)}
            print(f"FAIL {doi}  {exc}")
        time.sleep(0.2)
    (ROOT / "paper" / "references_verified.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(f"verified {sum(v['ok'] for v in out.values())}/{len(out)}")


if __name__ == "__main__":
    main()
