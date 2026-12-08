"""Validate cohort accounting, count matrices, model results, and generated files."""

from collections import Counter
import csv
import gzip
from itertools import zip_longest
from math import isclose, isfinite
from pathlib import Path
import struct
import sys
from operator import itemgetter
from contextlib import ExitStack


ROOT = Path(__file__).resolve().parents[1]
DERIVED = ROOT / "data" / "derived"
RESULTS = ROOT / "results"


def check(condition, description):
    if not condition:
        raise ValueError(description)


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def check_cohort():
    curated = table(DERIVED / "curated_metadata.tsv")
    paired = table(DERIVED / "paired_metadata.tsv")
    excluded = table(DERIVED / "exclusions.tsv")
    sheet = table(ROOT / "data" / "metadata" / "gdc_sample_sheet.tsv")
    chosen = {row["file_id"] for row in curated}
    rejected = {row["file_id"] for row in excluded}
    check(len(chosen) == len(curated) == 576 and len(rejected) == len(excluded) == 25,
          "Curated / excluded files are not unique or have the wrong count")
    check(len(sheet) == 601 and not chosen & rejected
          and chosen | rejected == {row["File ID"] for row in sheet},
          "Exclusion log does not partition the original sample sheet")
    check(Counter(row["exclusion_reason"] for row in excluded)
          == {"recurrent tumor": 2, "FFPE": 12, "lower-ranked RNA aliquot": 11},
          "Unexpected exclusion counts")
    check(Counter(row["tissue_type"] for row in curated) == {"Tumor": 517, "Normal": 59}
          and len({row["sample_id"] for row in curated}) == 576
          and len({row["case_id"] for row in curated}) == 518
          and all(row["tissue_type"] != "Recurrent" and row["preservation_method"] != "FFPE"
                  for row in curated), "Unexpected curated cohort")
    index = {row["sample_id"]: row for row in curated}
    check(len(paired) == 116 and all(row == index[row["sample_id"]] for row in paired),
          "Paired metadata does not match curated metadata")
    case_tissue = Counter((row["case_id"], row["tissue_type"]) for row in paired)
    check(len({row["case_id"] for row in paired}) == 58 and set(case_tissue.values()) == {1}
          and all(case_tissue[case, "Tumor"] == case_tissue[case, "Normal"] == 1
                  for case, _ in case_tissue), "Primary design is not one complete pair per patient")
    duplicate_audit = table(RESULTS / "qc" / "duplicate_aliquots.tsv")
    check(len(duplicate_audit) == 11 and all(row["distinct_checksums"] == "TRUE"
          and float(row["kept_assignment"]) > float(row["alternative_assignment"])
          and "-A278-" in row["alternative_aliquot"] for row in duplicate_audit),
          "Unexpected aliquot evidence")
    print("PASS: 601-file partition, 576 unique curated samples, 58 complete pairs, 11 distinct duplicates")
    return curated, paired


def check_matrices(curated, paired, annotation):
    count_path = DERIVED / "counts_curated.tsv.gz"
    paired_path = DERIVED / "counts_paired.tsv.gz"
    # Check all paired entries against the curated matrix and independently
    # read complete original STAR columns for six libraries across the cohort.
    selected = sorted(curated, key=lambda row: row["sample_id"])[::100]
    with ExitStack() as stack:
        full = csv.reader(stack.enter_context(gzip.open(count_path, "rt", newline="")), delimiter="\t")
        pairs = csv.reader(stack.enter_context(gzip.open(paired_path, "rt", newline="")), delimiter="\t")
        full_header = next(full)
        paired_header = next(pairs)
        check(full_header == ["gene_id", *(row["sample_id"] for row in curated)]
              and paired_header == ["gene_id", *(row["sample_id"] for row in paired)],
              "Count matrix headers do not match metadata order")
        pair_columns = [full_header.index(name) for name in paired_header[1:]]
        raw_columns = [full_header.index(row["sample_id"]) for row in selected]
        raw_readers = []
        for row in selected:
            file_path = ROOT / "data" / "raw" / row["file_id"] / row["file_name"]
            stream = stack.enter_context(file_path.open(encoding="utf-8", newline=""))
            check(next(stream).strip() == "# gene-model: GENCODE v36", "Unexpected raw gene model")
            reader = csv.DictReader(stream, delimiter="\t")
            raw_readers.append((entry for entry in reader if entry["gene_id"].startswith("ENSG")))
        project_pair = itemgetter(*pair_columns)
        expressed = set()
        for row_number, (gene, whole, pair) in enumerate(zip_longest(annotation, full, pairs), 1):
            check(gene and whole and pair and whole[0] == pair[0] == gene["gene_id"]
                  and len(whole) == len(full_header) and len(pair) == len(paired_header),
                  f"Matrix row or gene key mismatch at row {row_number}")
            check(project_pair(whole) == tuple(pair[1:]), f"Paired matrix differs at row {row_number}")
            counts = [int(value) for value in pair[1:]]
            check(min(counts) >= 0, f"Negative paired count at row {row_number}")
            if sum(value >= 10 for value in counts) >= 12:
                expressed.add(gene["gene_id"])
            for reader, col in zip(raw_readers, raw_columns):
                entry = next(reader)
                check(entry["gene_id"] == gene["gene_id"] and entry["unstranded"] == whole[col],
                      f"Original STAR column differs at row {row_number}, column {col}")
        check(all(next(reader, None) is None for reader in raw_readers), "Raw gene rows left over")
    print(f"PASS: all paired counts match the curated matrix; {len(selected)} complete columns match original STAR TSVs")
    return expressed


def check_bh(rows, description):
    values = sorted((float(row["pvalue"]), float(row["padj"])) for row in rows)
    running = 1.0
    for rank, (pvalue, padj) in reversed(list(enumerate(values, 1))):
        check(0 <= pvalue <= 1 and 0 <= padj <= 1, description)
        running = min(running, pvalue * len(values) / rank)
        check(isclose(running, padj, rel_tol=1e-11, abs_tol=1e-300), description)


def check_results(annotation, expressed):
    model = table(RESULTS / "de" / "model_summary.tsv")
    primary = next(row for row in model if row["run"] == "paired_primary")
    check((primary["patients"], primary["libraries"], primary["design_columns"], primary["residual_df"])
          == ("58", "116", "59", "57"), "Unexpected paired design rank")
    gene_ids = {row["gene_id"] for row in annotation}
    comparison_rows = {}
    for fit in model:
        run = fit["run"]
        rows = table(RESULTS / "de" / f"{run}.tsv")
        check(len(rows) == len(gene_ids) and {row["gene_id"] for row in rows} == gene_ids,
              f"Incomplete differential-expression table for {run}")
        if run == "paired_primary":
            check({row["gene_id"] for row in rows if row["status"] != "low counts"} == expressed,
                  "Primary gene filter differs from the independent calculation")
        optimizer = table(RESULTS / "de" / "model_runs" / f"{run}_optimizer.tsv")
        retry_ids = {row["gene_id"] for row in optimizer}
        failures = {row["gene_id"] for row in optimizer if row["beta_converged"] == "FALSE"}
        check(len(optimizer) == len(retry_ids) == int(fit["beta_retried"])
              and retry_ids <= gene_ids
              and all(row["beta_converged"] in {"TRUE", "FALSE"} for row in optimizer)
              and len(failures) == int(fit["beta_unconverged"])
              and failures == {row["gene_id"] for row in rows if row["status"] == "coefficient did not converge"}
              and all(row["pvalue"] == row["padj"] == "NA" for row in rows if row["gene_id"] in failures),
              f"Convergence diagnostics or test exclusion disagree for {run}")
        tested = [row for row in rows if row["status"] == "BH adjusted"]
        check(len(tested) == int(fit["adjusted"]) and all(isfinite(float(row["log2FoldChange"]))
              for row in tested), f"Wrong tested-gene count for {run}")
        check(sum(row["status"] != "low counts" for row in rows) == int(fit["modelled"])
              and sum(row["pvalue"] != "NA" for row in rows) == int(fit["finite_wald_p"]),
              f"Wrong gene filtering counts for {run}")
        check_bh(tested, f"BH values do not reproduce for {run}")
        higher = sum(float(r["padj"]) < .05 and float(r["log2FoldChange"]) > 0 for r in tested)
        lower = sum(float(r["padj"]) < .05 and float(r["log2FoldChange"]) < 0 for r in tested)
        check((higher, lower) == (int(fit["higher_fdr05"]), int(fit["lower_fdr05"])),
              f"Wrong discovery counts for {run}")
        if run == "paired_primary":
            selected = [float(row["log2FoldChange"]) for row in tested
                        if float(row["padj"]) < .05 and abs(float(row["log2FoldChange"])) >= 1]
            check((higher, lower) == (8837, 8826)
                  and (len(selected), sum(value > 0 for value in selected),
                       sum(value < 0 for value in selected)) == (6607, 2791, 3816),
                  "The release FDR-only or descriptive effect-size counts differ")
        comparison_rows[run] = {row["gene_id"]: row for row in rows}
    print("PASS: 17,663 FDR-only genes and 6,607 genes at FDR < 0.05 and absolute log2 fold change >= 1")

    def finite(value):
        return value != "NA" and isfinite(float(value))

    reference = comparison_rows["paired_primary"]
    swaps = table(RESULTS / "de" / "sensitivity_sample_swaps.tsv")
    comparisons = table(RESULTS / "de" / "sensitivity_summary.tsv")
    for comparison in comparisons:
        changed = [row for row in swaps if row["sensitivity"] == comparison["run"]]
        check(int(comparison["samples_swapped"]) == len(changed)
              and len({row["case_id"] for row in changed}) == len(changed)
              and all(row["alternative_sample_id"].startswith(row["case_id"] + "-") for row in changed),
              "Sensitivity replacement loses case identity or duplicates a patient")
        other = comparison_rows[comparison["run"]] if comparison["refit"] == "TRUE" else reference
        shared = reference.keys() & other.keys()
        wald = {gene for gene in shared if all(finite(run[gene][column])
                for run in (reference, other) for column in ("pvalue", "log2FoldChange"))}
        bh = {gene for gene in shared if all(finite(run[gene]["padj"]) for run in (reference, other))}
        check((len(wald), len(bh)) == (int(comparison["shared_wald"]), int(comparison["shared_bh"])),
              f"Wrong shared gene universe for {comparison['run']}")
        first, second = ({gene for gene in bh if float(run[gene]["padj"]) < .05}
                         for run in (reference, other))
        check(len(first & second) == int(comparison["both_fdr05"])
              and len(first - second) == int(comparison["primary_only_fdr05"])
              and len(second - first) == int(comparison["sensitivity_only_fdr05"])
              and isclose(len(first & second) / len(first | second),
                          float(comparison["jaccard_fdr05"]), rel_tol=1e-12),
              f"Wrong shared-universe significance overlap for {comparison['run']}")
    print("PASS: pairwise shared Wald and BH gene universes and sensitivity overlap")
    for name in ("go_bp", "reactome"):
        rows = table(RESULTS / "enrichment" / f"{name}.tsv")
        check_bh(rows, f"BH values do not reproduce for {name}")
        check(all(int(row["overlap"]) <= min(int(row["n_de"]), int(row["set_size"]))
                  and 15 <= int(row["set_size"]) <= 500 for row in rows),
              f"Invalid term sizes or overlaps for {name}")
    print("PASS: model rank, filtering, optimizer exclusions, directional discoveries, and all BH calculations")


def check_figures():
    names = ("pca_curated", "pca_paired", "volcano", "ma_plot", "heatmap")
    for name in (*names, "library_size", "expression_distributions"):
        data = (RESULTS / "figures" / f"{name}.png").read_bytes()
        check(data[:8] == b"\x89PNG\r\n\x1a\n" and min(struct.unpack(">II", data[16:24])) >= 1000,
              f"Invalid or low-resolution PNG for {name}")
    for name in names:
        data = (RESULTS / "figures" / f"{name}.pdf").read_bytes()
        check(data.startswith(b"%PDF-") and data.rstrip().endswith(b"%%EOF"), f"Invalid PDF for {name}")
    print("PASS: five publication figures in PDF and PNG and two additional QC PNGs")


def main():
    print(f"Python {sys.version.split()[0]}")
    curated, paired = check_cohort()
    annotation = table(DERIVED / "gene_annotation.tsv")
    check(len(annotation) == len({row["gene_id"] for row in annotation}) == 60660,
          "Unexpected gene annotation")
    expressed = check_matrices(curated, paired, annotation)
    check_results(annotation, expressed)
    check_figures()


if __name__ == "__main__":
    main()
