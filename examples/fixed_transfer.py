"""Illustrative parallel-culture comparison, omitting B from A + B."""
from pathlib import Path

import pandas as pd

from pries import transfer_response

q = pd.read_csv(Path(__file__).with_name("signatures.tsv"), sep="\t", index_col="gene")
held = q.index[q.pop("role").eq("evaluation")]
fixed = pd.Series({"ligand_A": 0., "ligand_B": -1.})
result = transfer_response(q, fixed, held)
print(result["task"], result["method"])
print(result["prediction"].rename("change_A_minus_AB").to_csv(sep="\t"))
