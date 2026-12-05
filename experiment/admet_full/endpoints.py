"""Match installed ADMET-AI output heads to the package's curated TDC endpoint metadata."""
import hashlib
import json
from importlib.metadata import version
from pathlib import Path

import pandas as pd
from admet_ai.constants import DEFAULT_ADMET_PATH, DEFAULT_MODELS_DIR
from chemprop.models.utils import load_output_columns


HERE = Path(__file__).resolve().parent
REPO = "https://github.com/swansonk14/admet_ai/blob/c65bf0418e19c65d7228f9e40da5d0152aade756"
MEANINGS = {
    "HIA_Hou": "Higher model score for the absorbed intestinal class.",
    "Bioavailability_Ma": "Higher model score for the positive oral bioavailability class.",
    "Solubility_AqSolDB": "Higher aqueous solubility on a log10 molarity scale.",
    "Lipophilicity_AstraZeneca": "Higher predicted octanol/water distribution (logD).",
    "HydrationFreeEnergy_FreeSolv": "More positive free energy of hydration.",
    "Caco2_Wang": "Higher effective Caco-2 cell permeability on the model's original log scale.",
    "PAMPA_NCATS": "Higher model score for high passive permeability in a parallel artificial membrane assay.",
    "Pgp_Broccatelli": "Higher model score for P-glycoprotein inhibition.",
    "BBB_Martins": "Higher model score for blood-brain barrier penetration.",
    "PPBR_AZ": "Higher predicted percentage bound to plasma protein.",
    "VDss_Lombardo": "Larger predicted apparent volume of distribution at steady state per unit body weight.",
    "Half_Life_Obach": "Longer predicted elimination half-life.",
    "Clearance_Hepatocyte_AZ": "Higher predicted intrinsic clearance per million hepatocytes.",
    "Clearance_Microsome_AZ": "Higher predicted intrinsic clearance per milligram of microsomal protein.",
    "hERG": "Higher model score for hERG channel blockade.",
    "ClinTox": "Higher model score for the clinical-toxicity class, defined from drug trial outcomes.",
    "AMES": "Higher model score for Ames-test mutagenicity.",
    "DILI": "Higher model score for the drug-induced liver injury class.",
    "Carcinogens_Lagunin": "Higher model score for the rodent carcinogenicity class.",
    "LD50_Zhu": "Larger log reciprocal of the molar lethal dose; a smaller molar LD50.",
    "Skin_Reaction": "Higher model score for skin sensitization.",
}


def meaning(row):
    if row.id in MEANINGS:
        return MEANINGS[row.id]
    if row.id.startswith("CYP"):
        enzyme = row.id.split("_")[0]
        if row.id.endswith("_Veith"):
            return f"Higher model score for inhibition of {enzyme}."
        if row.id.endswith("_Substrate_CarbonMangels"):
            return f"Higher model score for being a substrate of {enzyme}."
    if row.id.startswith(("NR-", "SR-")):
        return f"Higher model score for an active response in the {row['name']} Tox21 assay."
    raise ValueError(f"Unmapped output {row.id}")


def main():
    source = Path(DEFAULT_ADMET_PATH)
    catalog = pd.read_csv(source, keep_default_na=False).set_index("id", drop=False)
    if not catalog.index.is_unique:
        raise ValueError("Nonunique endpoint IDs in package metadata")
    root = Path(DEFAULT_MODELS_DIR)
    records = []
    checksums = {}
    for family in ("classification", "regression"):
        directory = root / f"admet_{family}"
        checkpoints = sorted(directory.glob("*.pt"))
        if len(checkpoints) != 5:
            raise ValueError(f"Expected five {family} ensemble members")
        tasks = None
        for file in checkpoints:
            labels = load_output_columns(file)
            if not isinstance(labels, list) or not all(isinstance(x, str) for x in labels):
                raise ValueError(f"Missing output labels in {file.name}")
            if tasks is not None and tasks != labels:
                raise ValueError(f"Inconsistent {family} ensemble outputs")
            tasks = labels
            checksums[file.relative_to(root).as_posix()] = hashlib.sha256(file.read_bytes()).hexdigest()
        for head_index, endpoint in enumerate(tasks):
            metadata = catalog.loc[endpoint]
            if metadata.task_type != family or not metadata.url.startswith("https://tdcommons.ai/"):
                raise ValueError(f"Unexpected metadata for {endpoint}")
            records.append({
                "endpoint": endpoint, "category": metadata.category,
                "task_type": family, "name": metadata["name"],
                "unit": "positive-class score (0–1)" if family == "classification" else metadata.units,
                "positive_class_or_higher_value": meaning(metadata),
                "species_or_system": metadata.species, "package_unit_verbatim": metadata.units,
                "target_minimum": metadata.minimum, "target_maximum": metadata.maximum,
                "model_head_index": head_index, "source_url": metadata.url,
            })
    endpoints = pd.DataFrame(records)
    descriptor_ids = catalog.query("category == 'Physicochemical'").id.tolist()
    if (not endpoints.endpoint.is_unique or len(endpoints) != 41 or
            set(catalog.index) != set(descriptor_ids) | set(endpoints.endpoint) or
            set(descriptor_ids) & set(endpoints.endpoint)):
        raise ValueError("Incomplete reconciliation of catalog metadata with model heads")
    endpoints.to_csv(HERE / "endpoints.csv", index=False)
    audit = {
        "package": "admet-ai", "version": version("admet-ai"),
        "model": "Chemprop v2 graph models. Each of two multitask ensembles averages five members.",
        "model_version_source": REPO + "/README.md#versions",
        "ensemble_implementation": REPO + "/admet_ai/admet_model.py",
        "package_catalog": REPO + "/admet_ai/resources/data/admet.csv",
        "catalog_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "weight_sha256": checksums,
        "endpoint_counts": endpoints.task_type.value_counts().to_dict(),
        "category_counts": endpoints.category.value_counts().to_dict(),
        "separate_physchem_fields": descriptor_ids,
        "reference": "Bitopertin is profiled with the same trained ensembles. Candidate percentiles use the 24,962 qualified structures. The package's optional DrugBank percentiles use a different reference population.",
        "interpretation": "Classification predictions are continuous model scores for the positive assay label. Raw regression predictions use the units in the installed model catalog. Target ranges in the table describe the endpoint and are independent of the model's numerical output.",
        "Caco2_Wang": "The package prints log(10^-6 cm/s). Preserve the native values and compare permeability on that scale.",
        "Solubility_AqSolDB": "Higher log10(mol/L) means greater predicted aqueous solubility.",
        "solubility_unit_source": "https://doi.org/10.1038/s41597-019-0151-1",
    }
    (HERE / "endpoints_audit.json").write_text(json.dumps(audit, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(endpoints.groupby(["category", "task_type"]).size().to_string())


if __name__ == "__main__":
    main()
