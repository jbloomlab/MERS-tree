"""Script to get the mutation effects."""


import pandas as pd


# columns to keep and how to rename them
columns = {
    "RBD-I53-50 sera escape escape": "escape from anti-RBD sera",
    "entry in camel DPP4 cells": "entry in camel DPP4 cells",
}

# get the formatted TSV of mutation effects
df = (
    pd.read_csv("sera_escape.csv")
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
