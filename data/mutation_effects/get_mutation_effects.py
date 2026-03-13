"""Script to get the mutation effects."""


import pandas as pd


# columns to keep and how to rename them
columns = {
    "RBD-I53-50 sera escape": "escape from anti-RBD sera",
    "camel DPP4 binding escape": "camel DPP4 binding",
}

# get the formatted TSV of mutation effects
# from this repo
df = (
    pd.read_csv("../../../../2025/MERS-Spike-EMC2012-DMS/results/summaries/sera_escape_and_DPP4_binding.csv")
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
