"""Annotate metadata with per-accession labels from external TSVs.

For each entry in the ``accession_annotations`` config, reads the annotation
TSV, matches accessions (ignoring version suffixes like .1, .2), and adds a
column to the metadata.  Unmatched accessions get an empty value.

Called by Snakemake rule ``annotate_accessions``.
"""

import sys

import pandas as pd

# ---------------------------------------------------------------------------
# Snakemake interface
# ---------------------------------------------------------------------------
metadata_path = snakemake.input.metadata
out_metadata_path = snakemake.output.metadata
summary_path = snakemake.output.summary
log_path = snakemake.log[0]
annotations_config = snakemake.params.annotations_config  # dict or empty dict

sys.stdout = sys.stderr = open(log_path, "w")

# ---------------------------------------------------------------------------
# Read metadata
# ---------------------------------------------------------------------------
print("Reading metadata...")
meta = pd.read_csv(metadata_path, sep="\t", dtype=str)
print(f"  Rows: {len(meta)}")

summary_lines = []

if not annotations_config:
    raise ValueError(
        "annotate_accessions rule should not run when accession_annotations "
        "is empty. Check Snakefile conditional logic."
    )

# ---------------------------------------------------------------------------
# Create version-stripped accession for matching
# ---------------------------------------------------------------------------
meta["_accession_bare"] = meta["accession"].str.replace(r"\.\d+$", "", regex=True)

# ---------------------------------------------------------------------------
# Process each annotation
# ---------------------------------------------------------------------------
for key, ann_cfg in annotations_config.items():
    tsv_path = ann_cfg["tsv"]
    col_name = ann_cfg["annotation_name"]

    print(f"\nProcessing annotation {key!r} (column={col_name!r}, tsv={tsv_path!r})...")

    # Validate column name doesn't already exist
    if col_name in meta.columns:
        raise ValueError(
            f"Annotation column {col_name!r} already exists in metadata. "
            f"Choose a different annotation_name."
        )

    # Read annotation TSV
    ann = pd.read_csv(tsv_path, sep="\t", dtype=str)
    if "accession" not in ann.columns:
        raise ValueError(f"Annotation TSV {tsv_path!r} missing 'accession' column")
    if col_name not in ann.columns:
        raise ValueError(
            f"Annotation TSV {tsv_path!r} missing column {col_name!r} "
            f"(specified by annotation_name)"
        )

    # Build lookup: bare accession -> annotation value
    ann["_accession_bare"] = ann["accession"].str.replace(r"\.\d+$", "", regex=True)
    ann_lookup = ann.set_index("_accession_bare")[col_name]
    if ann_lookup.index.duplicated().any():
        dupes = (
            ann_lookup.index[ann_lookup.index.duplicated(keep=False)].unique().tolist()
        )
        raise ValueError(
            f"Duplicate accessions in annotation TSV {tsv_path!r}: {dupes}"
        )

    # Match
    meta[col_name] = meta["_accession_bare"].map(ann_lookup)

    n_annotated = meta[col_name].notna().sum()
    n_total = len(meta)
    print(f"  Annotated {n_annotated}/{n_total} accessions.")

    # Check for annotation accessions not found in metadata
    # compare version-stripped on both sides, as the matching above does; comparing
    # the raw TSV accessions would report every versioned accession as missing
    meta_bare = set(meta["_accession_bare"])
    missing = sorted(ann.loc[~ann["_accession_bare"].isin(meta_bare), "accession"])

    summary_lines.append(f"Annotation: {col_name}")
    summary_lines.append(f"  Source TSV: {tsv_path}")
    summary_lines.append(f"  Accessions annotated: {n_annotated}/{n_total}")
    if missing:
        print(
            f"  WARNING: {len(missing)} accession(s) in annotation TSV not found in metadata:"
        )
        for acc in missing:
            print(f"    {acc}")
        summary_lines.append(
            f"  Accessions in TSV but not in metadata ({len(missing)}): {', '.join(missing)}"
        )
    else:
        summary_lines.append("  All annotation accessions found in metadata.")

# ---------------------------------------------------------------------------
# Clean up and write output
# ---------------------------------------------------------------------------
meta.drop(columns=["_accession_bare"], inplace=True)
meta.to_csv(out_metadata_path, sep="\t", index=False)
print(f"\nWrote annotated metadata to {out_metadata_path}")

with open(summary_path, "w") as f:
    f.write("\n".join(summary_lines) + "\n")
print(f"Wrote summary to {summary_path}")
print("Done.")
