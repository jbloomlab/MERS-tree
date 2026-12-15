"""Generate auspice config fragment for the categorical colorings of a tree.

Adds a categorical coloring and filter entry for each accession annotation, and pins the
colors of the ``host`` coloring so that Auspice draws human and camel tips and branches in
the same colors the paper figures use. ``host`` is already declared in
``data/auspice_config/auspice_config.json``; augur merges auspice configs by replacing a
matching coloring *in place*, so the entry written here keeps its position in the Auspice
dropdown and only supplies the color scale. The colors come from ``figure.tip_colors`` in
the config, which is the single source of truth for them.

Called by Snakemake rule ``generate_annotation_auspice_config``.
"""

import json
import re
import sys

# ---------------------------------------------------------------------------
# Snakemake interface
# ---------------------------------------------------------------------------
output_path = snakemake.output.auspice_config
log_path = snakemake.log[0]
annotation_names = snakemake.params.annotation_names  # list of str
host_colors = snakemake.params.host_colors  # dict: host value -> hex color

sys.stdout = sys.stderr = open(log_path, "w")

# ---------------------------------------------------------------------------
# Build config
# ---------------------------------------------------------------------------
colorings = []
filters = []

# pin the host colors to the ones the figures use; see the module docstring
if not host_colors:
    raise ValueError("figure.tip_colors is empty, so the host coloring has no colors")
for host, color in host_colors.items():
    if not re.fullmatch(r"#[0-9A-Fa-f]{6}", str(color)):
        raise ValueError(
            f"figure.tip_colors[{host!r}] is {color!r}, which is not a #RRGGBB color"
        )
print(f"Pinning the host coloring to {dict(host_colors)}")
colorings.append(
    {
        "key": "host",
        "title": "Host",
        "type": "categorical",
        "scale": [[host, color] for host, color in host_colors.items()],
    }
)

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
