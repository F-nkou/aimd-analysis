from pathlib import Path
import numpy as np
import pandas as pd

def save_rdf_csv(
    output_path,
    bins,
    rdf_values,
    coordination_number=None,
    value_label="RDF",
):
    bins = np.asarray(bins)
    rdf_values = np.asarray(rdf_values)
    if bins.shape != rdf_values.shape:
        raise ValueError("bins and rdf_values must have the same shape.")
    
    data = {
        "Distance (Å)": bins,
        "value_label": rdf_values,
    }
    
    if coordination_number is not None:
        cn = np.asarray(coordination_number)
        if cn.shape != bins.shape:
            raise ValueError("coordination number must have the same shape as bins.")
        data["Coordination Number"] = cn
    
    path = Path(output_path)
    if path.suffix.lower() != ".csv":
        path = path.with_suffix(".csv")
    
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(data).to_csv(path, index=False)
    return path
    