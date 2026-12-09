#!/usr/bin/env python3
"""Fetch codon usage tables (Kazusa) and example protein sequences (UniProt).

The raw HTML snapshots and FASTA records are kept under data/raw_sources/
for provenance.  Network failures are reported and exit non-zero so that the
experiment pipeline never silently falls back to fabricated data.
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw_sources"
TABLES = ROOT / "codonopt" / "data" / "codon_tables"
EXAMPLES = ROOT / "examples"

KAZUSA = "https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?species={sp}&aa=1&style=N"
HOSTS = {
    "e_coli": {"species": "37762", "name": "Escherichia coli", "taxid": "37762"},
    "s_cerevisiae": {"species": "4932", "name": "Saccharomyces cerevisiae", "taxid": "4932"},
    "h_sapiens": {"species": "9606", "name": "Homo sapiens", "taxid": "9606"},
}

PROTEINS = {
    "gfp": {
        "accession": "P42212",
        "name": "Green fluorescent protein (GFP)",
        "organism": "Aequorea victoria",
        "note": "full-length 238 aa",
    },
    "insulin": {
        "accession": "P01308",
        "name": "Insulin precursor",
        "organism": "Homo sapiens",
        "note": "preproinsulin, 110 aa",
    },
    "lysozyme": {
        "accession": "P61626",
        "name": "Lysozyme C",
        "organism": "Homo sapiens",
        "note": "full-length 148 aa",
    },
    "albumin": {
        "accession": "P02768",
        "name": "Serum albumin (mature peptide)",
        "organism": "Homo sapiens",
        "note": "mature peptide, residues 25-609, 585 aa",
    },
}


def fetch(url: str, retries: int = 3) -> bytes:
    last = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "CodonOpt/1.0 (academic coursework)"})
            with urllib.request.urlopen(req, timeout=60) as resp:
                return resp.read()
        except Exception as exc:  # noqa: BLE001 - network errors are reported
            last = exc
            print(f"  attempt {attempt} failed: {exc}", file=sys.stderr)
            time.sleep(3 * attempt)
    raise RuntimeError(f"cannot fetch {url}: {last}")


def parse_kazusa(html: str):
    block = html.split("<PRE>")[1].split("</PRE>")[0]
    rows = re.findall(r"([ACGU]{3})\s+([A-Z*])\s+([\d.]+)\s+([\d.]+)\s+\(\s*(\d+)\)", block)
    if len(rows) != 64:
        raise ValueError(f"expected 64 codons, got {len(rows)}")
    return [
        {"codon": c.replace("U", "T"), "amino_acid": aa, "fraction": float(frac), "per_thousand": float(per), "count": int(cnt)}
        for c, aa, frac, per, cnt in rows
    ]


def main() -> int:
    RAW.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    EXAMPLES.mkdir(parents=True, exist_ok=True)
    fetched_at = time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime())

    metadata = {"source": "Kazusa Codon Usage Database", "url": "https://www.kazusa.or.jp/codon/",
                "citation": "Nakamura Y, Gojobori T, Ikemura T. Nucleic Acids Res. 2000;28(1):292.",
                "genbank_release": "Release 160.0 (15 June 2007)", "fetched_at": fetched_at, "hosts": {}}

    for host, info in HOSTS.items():
        print(f"fetching {host} (taxid {info['taxid']}) ...")
        url = KAZUSA.format(sp=info["species"])
        raw = fetch(url)
        (RAW / f"kazusa_{host}.html").write_bytes(raw)
        html = raw.decode("latin-1")
        m = re.search(r"<i>([^<]+)</i>\s*\[[^\]]*\]:\s*([\d,]+) CDS's \(([\d,]+) codons\)", html)
        if not m:
            raise ValueError(f"cannot parse header for {host}")
        name, n_cds, n_codons = m.group(1).strip(), int(m.group(2).replace(",", "")), int(m.group(3).replace(",", ""))
        rows = parse_kazusa(html)
        out = TABLES / f"{host}.csv"
        with out.open("w", newline="", encoding="utf-8") as fh:
            fh.write(f"# CodonOpt built-in codon usage table\n")
            fh.write(f"# source: Kazusa Codon Usage Database (https://www.kazusa.or.jp/codon/)\n")
            fh.write(f"# citation: Nakamura Y, Gojobori T, Ikemura T. Nucleic Acids Res. 2000;28(1):292.\n")
            fh.write(f"# organism: {name} (NCBI taxid {info['taxid']}, Kazusa species id {info['species']})\n")
            fh.write(f"# genbank_release: Release 160.0 (15 June 2007); {n_cds} CDS, {n_codons} codons\n")
            fh.write(f"# fetched_at: {fetched_at}\n")
            fh.write(f"# url: {url}\n")
            writer = csv.DictWriter(fh, fieldnames=["codon", "amino_acid", "fraction", "per_thousand", "count"])
            writer.writeheader()
            writer.writerows(rows)
        metadata["hosts"][host] = {
            "species_name": name, "taxid": info["taxid"], "kazusa_species_id": info["species"],
            "n_cds": n_cds, "n_codons": n_codons, "csv": str(out.relative_to(ROOT)),
            "csv_sha256": hashlib.sha256(out.read_bytes()).hexdigest(), "url": url,
        }
        print(f"  {name}: {n_cds} CDS, {n_codons} codons -> {out}")

    for key, info in PROTEINS.items():
        acc = info["accession"]
        print(f"fetching UniProt {acc} ({key}) ...")
        fasta = fetch(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta").decode("ascii")
        (RAW / f"uniprot_{acc}.fasta").write_text(fasta, encoding="utf-8")
        header, *seq_lines = fasta.strip().splitlines()
        seq = "".join(seq_lines)
        if key == "albumin":
            seq = seq[24:]  # mature peptide: remove 24 aa signal peptide
        if not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", seq):
            raise ValueError(f"non-standard residues in {acc}: {set(seq)}")
        if len(seq) != (585 if key == "albumin" else {"gfp": 238, "insulin": 110, "lysozyme": 148}[key]):
            raise ValueError(f"unexpected length for {acc}: {len(seq)}")
        out = EXAMPLES / f"{key}.fasta"
        out.write_text(f">{key} {acc} {info['name']} | {info['organism']} | {len(seq)} aa\n" + "\n".join(seq[i:i+60] for i in range(0, len(seq), 60)) + "\n", encoding="utf-8")
        info.update({"length": len(seq), "fasta": str(out.relative_to(ROOT)), "seq_sha256": hashlib.sha256(seq.encode()).hexdigest()})
        metadata.setdefault("proteins", {})[key] = info
        print(f"  {info['name']}: {len(seq)} aa -> {out}")

    (ROOT / "data" / "metadata.json").write_text(json.dumps(metadata, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("metadata written to data/metadata.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
