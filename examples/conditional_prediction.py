"""Predict the held-out genes from post-stimulation responses on disjoint genes."""
from pathlib import Path

import pandas as pd

from pries import fit_response, display_name

folder = Path(__file__).resolve().parent
q = pd.read_csv(folder / "signatures.tsv", sep="\t", index_col="gene")
query = pd.read_csv(folder / "query.tsv", sep="\t", index_col="gene")["response"]
held = q.index[q.pop("role").eq("evaluation")]
fit = fit_response(q, query, held)
print(fit["task"], display_name(fit["method"]), "rank", fit["design_rank"])
print(fit["coefficients"].sort_values(ascending=False).rename("coefficient").to_csv(sep="\t"))
print(fit["prediction"].rename("predicted_response").to_csv(sep="\t"))
