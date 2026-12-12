"""Two signatures, disjoint inference/evaluation genes, no external downloads."""
import pandas as pd
from pries import fit_response, transfer_response

q = pd.DataFrame({"stimulus_A": [1, 0, 1], "stimulus_B": [0, 1, 2]},
                 index=["gene1", "gene2", "gene3"])
fixed = transfer_response(q, pd.Series({"stimulus_A": 1, "stimulus_B": 1}), ["gene3"])
query = pd.Series({"gene1": 3, "gene2": -2})
conditional = fit_response(q, query, ["gene3"])
print("Fixed transfer:", fixed["prediction"].to_dict())
print("Conditional solver:", conditional["method"], conditional["prediction"].to_dict())
