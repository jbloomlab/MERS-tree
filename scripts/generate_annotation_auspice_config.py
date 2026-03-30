"""Generate auspice config fragment for accession annotation colorings.

Adds a categorical coloring and filter entry for each annotation.
Called by Snakemake rule ``generate_annotation_auspice_config``.
"""

import json
import sys

# ---------------------------------------------------------------------------
# Snakemake interface
# ---------------------------------------------------------------------------
output_path = snakemake.output.auspice_config
log_path = snakemake.log[0]
annotation_names = snakemake.params.annotation_names  # list of str

sys.stdout = sys.stderr = open(log_path, "w")

# ---------------------------------------------------------------------------
# Build config
# ---------------------------------------------------------------------------
colorings = []
filters = []

for name in annotation_names:
    print(f"Adding categorical coloring for annotation: {name!r}")
    colorings.append(
        {
            "key": name,
            "title": name,
            "type": "categorical",
        }
    )
    filters.append(name)

config = {"colorings": colorings, "filters": filters}

with open(output_path, "w") as f:
    json.dump(config, f, indent=2)

print(
    f"Wrote annotation auspice config with {len(colorings)} coloring(s) to {output_path}"
)
print("Done.")
