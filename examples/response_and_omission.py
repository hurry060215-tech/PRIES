"""Offline synthetic example. No biological data or benchmark estimates."""

import numpy as np
import pandas as pd
from pries import prepare_contrast_model, transfer_response

# Signed training responses, two signals measured in three training blocks.
genes = pd.Index([f"g{i}" for i in range(1, 13)], name="gene")
columns = pd.Index(["A1", "B1", "A2", "B2", "A3", "B3"])
labels = pd.Series(list("ABABAB"), index=columns)
blocks = pd.Series([1, 1, 2, 2, 3, 3], index=columns)
observed, evaluation = genes[:8], genes[8:]
rng = np.random.default_rng(64)
base = rng.normal(size=(12, 2))
training = pd.DataFrame(
    np.tile(base, (1, 3)) + rng.normal(scale=0.2, size=(12, 6)),
    index=genes,
    columns=columns,
)
# This branch never reads a treated sample.
means = training.T.groupby(labels).mean().T
omit_a = pd.Series({"A": -1.0, "B": 0.0})
fixed = transfer_response(means, omit_a, evaluation)["prediction"]

# The experimental protocol, not the inferred ranks, identifies the omitted signal.
model = prepare_contrast_model(training, labels, observed, evaluation, blocks=blocks)
q = pd.DataFrame(
    {"culture": [1.1, -0.4, 0.7, -0.2, 0.5, 0.8, -0.3, 1.2]}, index=observed
)
fit = model.predict(q)
change = fit.intervene("A", mode="parallel", applied=True)
closure = fit.intervene("A", mode="channel")
bounds = fit.omission_envelope("A")
out = pd.DataFrame(
    {
        "fixed_B_minus_AB": fixed,
        "predicted_AB": fit.prediction["culture"],
        "conditional_B_minus_AB": change["culture"],
        "predicted_B": fit.prediction["culture"] + change["culture"],
        "channel_A_closed_change": closure["culture"],
        "structural_radius": bounds.gene_radius["culture"],
    }
)
assert out.index.equals(evaluation) and not out.isna().any().any()
print("Signed weights, in descending order")
print(fit.coefficients["culture"].sort_values(ascending=False).to_string())
print("Held-out genes")
print(out.round(5).to_string())
