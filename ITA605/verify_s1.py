"""Check the ITA 605 data files and reproduce Table 11 using Python 3.10+.

Run python ITA605/verify_s1.py inside the repository. You may also pass the
path of the uncompressed S1 directory or a ZIP containing it. All reads
are local. The script does not call Earth Engine.
"""
import csv
import hashlib
import io
import sys
from pathlib import Path
from statistics import correlation, mean
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
CHECKSUMS = HERE / "SHA256SUMS"
CRITERIA = ("Mean", "T20", "T50", "Median", "T5", "T10")


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def rank(values):
    """Give the largest value rank 1 and assign average ranks to ties."""
    return [sum(v > x for v in values) + (values.count(x) + 1) / 2
            for x in values]


def rho(x, y):
    return correlation(rank(x), rank(y))


def verify(read):
    checks = [line.split("  ", 1) for line in CHECKSUMS.read_text(
        encoding="utf-8-sig").splitlines() if line.strip()]
    entries = {p[3:]: h for h, p in checks if p.startswith("S1/")}
    require(len(entries) == 29, "Incomplete S1 checksum manifest")
    for path, expected in entries.items():
        actual = hashlib.sha256(read(path)).hexdigest()
        require(actual == expected, f"Checksum mismatch in {path}")
    print(f"Verified {len(entries)} S1 files.")

    def table(name):
        body = read(name).decode("utf-8-sig")
        sep = "\t" if name.endswith(".tsv") else ","
        return list(csv.DictReader(io.StringIO(body), delimiter=sep))

    def source(stem):
        return table(f"data/{stem}_SI_2024.csv")

    sample = source("RUSLE_VDK_LINEAR_District_Comparison_Official5Class")
    medians = source("EXP3_RUSLE_District_Median_Ranking_Table")
    coverage = {r["unit_name"]: float(r["Valid_model_coverage_pct"]) for r in sample}
    require(len(coverage) == len(sample) == 22, "Expected 22 unique districts")
    summary = {r["Criterion"]: r for r in table("Table_11_summary.tsv")}
    detail = table("Table_11_district_ranks.tsv")
    require(set(summary) == set(CRITERIA) and len(detail) == 132,
            "Unexpected Table 11 dimensions")
    stable = set(coverage)
    for k in CRITERIA:
        data = medians if k == "Median" else sample
        names = [r["unit_name"] for r in data]
        saved = {r["Source_name"]: r for r in detail if r["Criterion"] == k}
        require(set(names) == set(coverage) == set(saved) and len(names) == 22,
                f"Inconsistent district identifiers for {k}")

        def indicator(scenario):
            column = (f"A_{scenario}_{k.lower()}" if k in ("Mean", "Median")
                      else f"{k}_{scenario}_pct_valid")
            result = [float(r[column]) for r in data]
            require(len(set(result)) == 22, f"Unexpected tie in {column}")
            return result

        x, y = indicator("VDK"), indicator("LINEAR")
        a, b = rank(x), rank(y)
        delta = [int(j - i) for i, j in zip(a, b)]
        changes = list(map(abs, delta))
        # Re-rank within each subset of 21 districts before correlating.
        loo = [rho(x[:i] + x[i+1:], y[:i] + y[i+1:]) for i in range(22)]
        keep = {n for n, i, j in zip(names, a, b) if max(i, j) <= 6}
        stable &= keep
        for i, name in enumerate(names):
            actual = (int(a[i]), int(b[i]), delta[i], int(name in keep),
                      int((a[i] <= 6) != (b[i] <= 6)))
            row = saved[name]
            expected = tuple(int(row[f]) for f in (
                "VDK_rank", "Linear_rank", "Change_Linear_minus_VDK",
                "Stable_top6", "Scenario_sensitive_top6"))
            require(actual == expected, f"District ranks differ for {k}, {name}")
            require(abs(loo[i] - float(row["Spearman_rho_if_omitted"])) < 1e-11,
                    f"Leave-one-out result differs for {k}, {name}")

        coverage_rho = ""
        if k in CRITERIA[:3]:
            coverage_rho = f"{rho([coverage[n] for n in names], changes):.3f}"
        results = {
            "Spearman_rho": f"{rho(x, y):.3f}",
            "LOO_min_rho": f"{min(loo):.3f}",
            "LOO_max_rho": f"{max(loo):.3f}",
            "Mean_absolute_rank_change": f"{mean(changes):.2f}",
            "Max_absolute_rank_change": str(max(changes)),
            "Stable_top6_count": str(len(keep)),
            "Coverage_vs_absolute_rank_change_rho": coverage_rho,
        }
        for field, value in results.items():
            require(summary[k][field] == value, f"{k} mismatch in {field}")
        print(k, *results.values())
    districts = sorted(saved[key]["District"] for key in stable)
    require(districts == ["Minsk", "Nesvizh", "Smolevichi"],
            "Unexpected intersection of all stable top-six sets")
    print("In the top six for both scenarios across all criteria:", ", ".join(districts))
    print("Verified all six criteria, 132 rank pairs and 132 leave-one-out results.")


def main():
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "S1"
    if path.is_dir():
        base = path / "S1" if (path / "S1").is_dir() else path
        verify(lambda name: (base / name).read_bytes())
    else:
        with ZipFile(path) as archive:
            suffix = "Table_11_summary.tsv"
            roots = [n[:-len(suffix)] for n in archive.namelist()
                     if n.endswith("/" + suffix) or n == suffix]
            require(len(roots) == 1, "Expected one S1 table in the ZIP")
            verify(lambda name: archive.read(roots[0] + name))


if __name__ == "__main__":
    main()
