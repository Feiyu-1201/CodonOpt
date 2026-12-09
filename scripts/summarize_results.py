"""Summarize real benchmark and ablation outputs for the thesis.

All values are computed from results/experiment_results.csv and
results/ablation_results.csv; no numbers are hard coded.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"


def agg(df: pd.DataFrame, by: list[str]) -> pd.DataFrame:
    out = df.groupby(by, sort=False).agg(
        n=("run_id", "size"),
        cai_mean=("cai", "mean"),
        cai_sd=("cai", lambda x: x.std(ddof=0)),
        cai_min=("cai", "min"),
        cai_max=("cai", "max"),
        gc_mean=("gc", "mean"),
        gc_pass=("gc_in_range", "mean"),
        sites_mean=("restriction_sites_total", "mean"),
        sites_max=("restriction_sites_total", "max"),
        hp_pass=("homopolymer_ok", "mean"),
        pass_rate=("constraints_satisfied", "mean"),
        runtime_mean=("runtime_s", "mean"),
        runtime_total=("runtime_s", "sum"),
    )
    return out.round(4).reset_index()


def records(df: pd.DataFrame) -> list[dict]:
    return json.loads(df.to_json(orient="records", force_ascii=False))


def main() -> None:
    df = pd.read_csv(RESULTS / "experiment_results.csv")
    ab = pd.read_csv(RESULTS / "ablation_results.csv")

    stats = {
        "n_runs": int(len(df)),
        "n_residues_total": int(df["protein_length"].sum()),
        "iterations": int(df["iterations"].iloc[0]),
        "seeds": sorted(int(s) for s in df["seed"].unique()),
        "hosts": sorted(df["host"].unique().tolist()),
        "proteins": sorted(df["name"].unique().tolist()),
        "by_method": records(agg(df, ["method"])),
        "by_host_method": records(agg(df, ["host", "method"])),
        "by_protein_method": records(agg(df, ["name", "method"])),
        "by_host_full": records(df[df.method == "full"].pipe(agg, ["host"])),
        "by_protein_full": records(df[df.method == "full"].pipe(agg, ["name"])),
        "ablation_by_profile": records(agg(ab, ["profile_name"])),
        "ablation_by_host_profile": records(agg(ab, ["host", "profile_name"])),
        "runtime": {
            "full_total_s": round(float(df[df.method == "full"].runtime_s.sum()), 4),
            "naive_total_s": round(float(df[df.method == "naive"].runtime_s.sum()), 4),
            "full_mean_s": round(float(df[df.method == "full"].runtime_s.mean()), 4),
            "naive_mean_s": round(float(df[df.method == "naive"].runtime_s.mean()), 4),
            "full_max_s": round(float(df[df.method == "full"].runtime_s.max()), 4),
            "full_min_s": round(float(df[df.method == "full"].runtime_s.min()), 4),
        },
        "translation_ok_all": bool(df["translation_ok"].all()),
        "full_pass_all": bool(df[df.method == "full"]["constraints_satisfied"].all()),
        "naive_pass_count": int(df[df.method == "naive"]["constraints_satisfied"].sum()),
        "naive_gc_pass_count": int(df[df.method == "naive"]["gc_in_range"].sum()),
        "naive_hp_pass_count": int(df[df.method == "naive"]["homopolymer_ok"].sum()),
        "full_cai_ge_0_8": int(((df.method == "full") & (df.cai >= 0.8)).sum()),
        "full_cai_ge_0_85": int(((df.method == "full") & (df.cai >= 0.85)).sum()),
        "full_cai_ge_0_9": int(((df.method == "full") & (df.cai >= 0.9)).sum()),
        "initial_score_mean": round(float(df[df.method == "full"]["initial_score"].mean()), 4),
        "final_score_mean": round(float(df[df.method == "full"]["final_score"].mean()), 4),
    }

    # Representative single runs used in the case study.
    case_ids = [
        "gfp_e_coli_full_s1",
        "gfp_e_coli_naive_s1",
        "albumin_e_coli_full_s1",
        "albumin_e_coli_naive_s1",
        "albumin_h_sapiens_full_s1",
    ]
    case_cols = [
        "run_id", "name", "host", "method", "seed", "protein_length", "cds_length",
        "runtime_s", "cai", "gc", "gc_in_range", "gc_window_violations",
        "restriction_sites_total", "longest_homopolymer", "constraints_satisfied",
    ]
    case_df = df[df.run_id.isin(case_ids)][case_cols]
    stats["cases"] = {
        row["run_id"]: row for row in json.loads(case_df.to_json(orient="records"))
    }

    (RESULTS / "paper_stats.json").write_text(
        json.dumps(stats, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    lines = []
    for key in ["by_method", "by_host_method", "by_protein_method", "ablation_by_profile"]:
        lines.append(f"## {key}")
        lines.append(pd.DataFrame(stats[key]).to_string(index=False))
        lines.append("")
    (RESULTS / "paper_tables.txt").write_text("\n".join(lines), encoding="utf-8")
    print("wrote results/paper_stats.json and results/paper_tables.txt")
    print("\n".join(lines[:40]))


if __name__ == "__main__":
    main()
