"""Extract the inference tensors of the official ChEMBL RAscore DNN HDF5 checkpoint."""
import argparse
import hashlib
import io
import json
import tempfile
import urllib.request
import zipfile
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
COMMIT = "cb77db503ee5cbf0e8bb8963df6e5b76b3a94f06"
ARCHIVE_URL = f"https://raw.githubusercontent.com/reymond-group/RAscore/{COMMIT}/RAscore/models/models.zip"
ARCHIVE_HASH = "3f3cee22bfa973f704482402acdc6154c404e9b1adf59f38eb00e7340d9d416f"
MEMBER = "models/DNN_chembl_fcfp_counts/model.h5"
MEMBER_HASH = "cf0b84bf9bd77fa7eccc73a6a56d011dab7d075cfe21ca31156ec4f4c7a73fed"


def prepare(source):
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        if source is None:
            source = Path(tmp) / "models.zip"
            urllib.request.urlretrieve(ARCHIVE_URL, source)
        with source.open("rb") as fd:
            if hashlib.file_digest(fd, "sha256").hexdigest() != ARCHIVE_HASH:
                raise ValueError("Official RAscore archive SHA-256 mismatch")
        with zipfile.ZipFile(source) as z:
            raw = z.read(MEMBER)
        if hashlib.sha256(raw).hexdigest() != MEMBER_HASH:
            raise ValueError("Official ChEMBL DNN model SHA-256 mismatch")
        weights = {}
        with h5py.File(io.BytesIO(raw)) as h5:
            config = json.loads(h5.attrs["model_config"])["config"]
            if len(config["input_layers"]) != 1 or len(config["output_layers"]) != 1:
                raise ValueError("Unsupported RAscore model topology")
            activations = []
            for layer in config["layers"]:
                name = layer["config"]["name"]
                if layer["class_name"] in ("InputLayer", "Dropout"):
                    continue
                if layer["class_name"] != "Dense":
                    raise ValueError(f"Unexpected model layer {name}")
                index = len(activations)
                activations.append(layer["config"]["activation"])
                for weight in ("kernel", "bias"):
                    dataset = h5[f"model_weights/{name}/{name}/{weight}:0"]
                    weights[f"{weight}{index}"] = dataset[()]
        weights["activations"] = np.array(activations)
        artifact = Path(tmp) / "chembl_fcfp6.npz"
        np.savez_compressed(artifact, **weights)
        artifact.replace(HERE / artifact.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Use a previously downloaded publisher models.zip")
    prepare(parser.parse_args().archive)
