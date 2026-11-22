"""Profile the reference and final representatives with the pretrained ADMET-AI model."""

import argparse
import hashlib
import json
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from admet_ai import ADMETModel
from admet_ai.constants import DEFAULT_MODELS_DIR


ROOT = Path(__file__).resolve().parent
SCREEN = ROOT / "screening"
ENDPOINT = "Caco2_Wang"


def main(screen=SCREEN):
    fields = ["molecule_id", "smiles"]
    reference = pd.read_csv(screen / "reference.csv", usecols=fields)
    representatives = pd.read_csv(screen / "representatives.csv", usecols=fields)
    inputs = pd.concat(
        [reference.assign(role="bitopertin"), representatives.assign(role="representative")],
        ignore_index=True,
    )
    if len(reference) != 1 or inputs.smiles.duplicated().any() or inputs.molecule_id.duplicated().any():
        raise ValueError("Expected one reference and unique standardized IDs and structures")
    torch.set_num_threads(2)
    model = ADMETModel(include_physchem=False, drugbank_path=None, num_workers=0)
    predictions = model.predict(inputs.smiles.tolist())
    if predictions.index.tolist() != inputs.smiles.tolist():
        raise ValueError("ADMET-AI input and output structure order differ")
    values = predictions[ENDPOINT].to_numpy()
    if not np.isfinite(values).all():
        raise ValueError("Missing permeability predictions")
    output = inputs.assign(Caco2_Wang=values)
    model_dir = Path(DEFAULT_MODELS_DIR)
    hashes = {
        path.relative_to(model_dir).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(model_dir.rglob("*.pt"))
    }
    metadata = {
        "package": "admet-ai",
        "version": version("admet-ai"),
        "endpoint": ENDPOINT,
        "source_units_verbatim": "log(10^-6 cm/s)",
        "interpretation": "Native ADMET-AI log-scale output; higher indicates greater predicted Caco-2 permeability. No unit conversion or cutoff applied.",
        "role": "Descriptive follow-up only; does not change the screen or ranking.",
        "endpoint_metadata": "https://github.com/swansonk14/admet_ai/blob/c65bf0418e19c65d7228f9e40da5d0152aade756/admet_ai/resources/data/admet.csv",
        "weights_sha256": hashes,
    }
    output.to_csv(screen / "admet_profile.csv", index=False)
    (screen / "admet_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(output[["role", "molecule_id", ENDPOINT]].to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--screen-dir", type=Path, default=SCREEN)
    main(parser.parse_args().screen_dir)
