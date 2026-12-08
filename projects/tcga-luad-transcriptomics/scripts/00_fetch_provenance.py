"""Fetch public GDC file provenance for the existing TCGA-LUAD sample sheet."""

import csv
import json
import re
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

API = "https://api.gdc.cancer.gov/files"
PROJECT = Path(__file__).resolve().parents[1]
METADATA = PROJECT / "data" / "metadata"


def fetch_files(file_ids):
    fields = (
        "file_id,file_name,md5sum,file_size,state,access,experimental_strategy,analysis.workflow_type,"
        "associated_entities.entity_submitter_id,associated_entities.entity_type"
    )
    for start in range(0, len(file_ids), 40):
        batch = file_ids[start : start + 40]
        filters = {"op": "in", "content": {"field": "files.file_id", "value": batch}}
        params = urlencode({"filters": json.dumps(filters), "size": len(batch), "fields": fields})
        with urlopen(f"{API}?{params}", timeout=60) as response:
            hits = json.load(response)["data"]["hits"]
        if len(hits) != len(batch) or {hit["file_id"] for hit in hits} != set(batch):
            raise ValueError("GDC returned an incomplete or mismatched set of file IDs")
        yield from hits


def main():
    with (METADATA / "gdc_sample_sheet.tsv").open(encoding="utf-8-sig", newline="") as stream:
        sheet = {row["File ID"]: row for row in csv.DictReader(stream, delimiter="\t")}

    records = []
    manifest = []
    for hit in fetch_files(sorted(sheet)):
        file_id = hit["file_id"]
        sample = sheet[file_id]
        aliquots = [item["entity_submitter_id"] for item in hit["associated_entities"]
                    if item["entity_type"] == "aliquot"]
        prefix = re.escape(sample["Sample ID"])
        if len(aliquots) != 1 or not re.fullmatch(prefix + r"-\d{2}R-[A-Z0-9]{4}-\d{2}", aliquots[0]):
            raise ValueError(f"Unexpected RNA aliquot for {file_id}: {aliquots}")
        if hit["file_name"] != sample["File Name"] or hit["analysis"]["workflow_type"] != "STAR - Counts":
            raise ValueError(f"Unexpected filename or workflow for {file_id}")
        if (hit["state"], hit["access"], hit["experimental_strategy"]) != ("released", "open", "RNA-Seq"):
            raise ValueError(f"Unexpected release state, access, or strategy for {file_id}")
        manifest.append({
            "id": file_id, "filename": hit["file_name"], "md5": hit["md5sum"],
            "size": hit["file_size"], "state": hit["state"],
        })
        records.append({
            "file_id": file_id,
            "aliquot_id": aliquots[0],
            "plate": aliquots[0].split("-")[-2],
            "aliquot_center": aliquots[0].split("-")[-1],
            "file_size": hit["file_size"],
            "md5sum": hit["md5sum"],
        })

    write_table(METADATA / "gdc_file_provenance.tsv", records, "file_id")
    write_table(METADATA / "gdc_download_manifest.tsv", manifest, "id")
    print(f"Verified RNA aliquot metadata for {len(records)} GDC files")


def write_table(target, records, key):
    temp = target.with_suffix(".tmp")
    with temp.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(sorted(records, key=lambda row: row[key]))
    temp.replace(target)


if __name__ == "__main__":
    main()
