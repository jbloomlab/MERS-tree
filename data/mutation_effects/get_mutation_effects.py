"""Script to get the mutation effects."""

import pandas as pd


# columns to keep and how to rename them
columns = {
    "anti-RBD sera escape": "escape from anti-RBD sera",
    "camel DPP4 binding escape": "camel DPP4 binding",
}

# read the deep mutational scanning summary from the sibling DMS repo (run this
# script from its own directory); the upstream column "camel DPP4 binding escape" is
# renamed "camel DPP4 binding", the display name the DMS repo also gives it
df = (
    pd.read_csv(
        "../../../../2026/MERS-Spike-EMC2012-DMS/results/summaries/RBD_sera_escape_and_DPP4_binding.csv"
    )
    .rename(columns=columns)
    .melt(
        id_vars=["site", "wildtype", "mutant"],
        value_vars=columns.values(),
        var_name="phenotype",
        value_name="effect",
    )
    .query("effect.notnull()")
    .sort_values(["site", "mutant", "phenotype"])
)
assert (df["site"] == df["site"].astype(int)).all()
df.to_csv("spike_mutation_effects.tsv", sep="\t", index=False)
