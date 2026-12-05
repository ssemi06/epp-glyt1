"""Compare four Mol2Mol starting structures at the same draw budget under the frozen RF screen."""
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, rdBase

import generate
import score
from chemistry import scaffold_smiles, standardize_smiles
from novelty import release_lookup
from retrospective_enrichment.replay import first_failure
from screen import connectivity, descriptors
from select_features import chemical_scope, make_reference_data, similarity_features
import model

HERE = Path(__file__).resolve().parent
OUT = HERE / "seed_sensitivity"
DRAWS_PER_SEED = 256


def sample(seeds):
    import torch
    generate.prepare_sources()
    from reinvent.models import Mol2MolModel
    from reinvent.models.transformer.core.dataset.dataset import Dataset
    from reinvent.models.transformer.core.network.module.multi_headed_attention import attention

    torch.set_num_threads(generate.THREADS)
    torch.use_deterministic_algorithms(True)
    checkpoint = torch.load(generate.CACHE / generate.PRIOR, map_location="cpu", weights_only=True)
    prior = Mol2MolModel.create_from_dict(checkpoint, "inference", torch.device("cpu"))
    prior.network.decode = generate.CachedDecoder(prior.network, attention)
    rows = []
    with torch.inference_mode():
        for seed_id, structure in seeds.items():
            dataset = Dataset([structure], prior.vocabulary, prior.tokenizer)
            if len(dataset) != 1:
                raise ValueError(f"Unrecognized input for {seed_id}")
            for start in range(0, DRAWS_PER_SEED, generate.BATCH):
                size = min(generate.BATCH, DRAWS_PER_SEED - start)
                torch.manual_seed(generate.SEED + start // generate.BATCH)
                inputs, outputs, likelihoods = prior.sample(*Dataset.collate_fn([dataset[0]] * size), "multinomial")
                if len(outputs) != size or set(inputs) != {structure}:
                    raise ValueError(f"Sampler output count or seed mismatch: {seed_id}")
                for draw, (output, nll) in enumerate(zip(outputs, likelihoods, strict=True), start + 1):
                    rows.append((seed_id, draw, output, float(nll)))
            print(f"Sampled {DRAWS_PER_SEED} draws for {seed_id}", flush=True)
    result = pd.DataFrame(rows, columns=["seed_id", "draw_id", "raw_smiles", "nll"])
    archive = pd.read_csv(HERE / "draws.csv", keep_default_na=False).head(DRAWS_PER_SEED)
    control = result.loc[result.seed_id == next(iter(seeds))]
    if control.raw_smiles.tolist() != archive.smiles.tolist() or not np.isfinite(result.nll).all():
        raise ValueError("Original seed did not reproduce the archived draw prefix")
    np.testing.assert_allclose(control.nll, archive.nll, atol=1e-3, rtol=0)
    return result


def evaluate(draws):
    with rdBase.BlockLogs():
        draws["smiles"] = draws.raw_smiles.map(standardize_smiles).fillna("")
    forms = draws.loc[draws.smiles.ne(""), ["smiles"]].drop_duplicates().reset_index(drop=True)
    forms["connectivity"] = forms.smiles.map(lambda s: connectivity(Chem.MolFromSmiles(s)))
    forms["scaffold"] = forms.smiles.map(scaffold_smiles)
    weights = model.RESULTS / "random_forest.joblib"
    manifest = json.loads((model.RESULTS / "selection.json").read_text())
    if generate.digest(weights) != manifest["artifact_sha256"][weights.name]:
        raise ValueError("RF checkpoint checksum mismatch")
    forest = joblib.load(weights)
    forest.n_jobs = 1
    forms["rf_pic50"] = forest.predict(model.fingerprint_matrix(forms.smiles))
    known, reference, reference_key = score.exclusion_keys()
    ref_data = make_reference_data()
    verdicts = []
    for row in forms.to_dict("records"):
        mol = Chem.MolFromSmiles(row["smiles"])
        bit, near, _ = similarity_features(mol, ref_data)
        record = dict(row, **descriptors(mol), bitopertin_similarity=bit, nearest_train_similarity=near,
                      chemical_scope=chemical_scope(mol), is_reference=row["connectivity"] == reference_key)
        verdicts.append("known_human_GlyT1_record" if row["connectivity"] in known and not record["is_reference"]
                        else first_failure(record, reference["scaffold"]))
    forms["first_failure"] = verdicts
    lookup = release_lookup(forms)
    evaluated = draws.merge(forms, on="smiles", how="left", validate="many_to_one")
    original = pd.read_csv(HERE / "scores.csv", usecols=["scaffold"], keep_default_na=False)
    original_scaffolds = set(original.scaffold)

    def counts(group):
        parents = group.dropna(subset=["connectivity"]).drop_duplicates("connectivity")
        passed = parents.loc[parents.first_failure.eq("passed")]
        novel = set(passed.loc[passed.release_scaffold_id_count.eq(0), "scaffold"])
        return {"draws": len(group), "standardized_draws": int(group.smiles.ne("").sum()),
                "unique_parents": len(parents), "qualified_parents": len(passed),
                "qualified_scaffolds": passed.scaffold.nunique(), "absent_from_chembl37": len(novel),
                "absent_from_chembl37_and_original_all_generated": len(novel - original_scaffolds)}

    rows = [dict(seed_id=name, **counts(group)) for name, group in evaluated.groupby("seed_id", sort=False)]
    rows.append(dict(seed_id="deduplicated_union", **counts(evaluated)))
    return evaluated, pd.DataFrame(rows), lookup


def main():
    OUT.mkdir(exist_ok=True)
    metadata = json.loads((HERE / "generation.json").read_text())
    fixed = pd.read_csv(HERE.parent / "selection_audit/admet_finalists.csv").query("scenario == 'fixed'").sort_values("panel_rank")
    seeds = {metadata["seed_id"]: metadata["seed_smiles"], **dict(zip(fixed.molecule_id, fixed.smiles, strict=True))}
    if len(seeds) != 4 or generate.digest(HERE / "draws.csv") != metadata["draws_sha256"]:
        raise ValueError("Expected the archived activity leader and three distinct fixed ADMET candidates")
    evaluated, summary, lookup = evaluate(sample(seeds))
    audit = {"seeds": seeds, "draws_per_seed": DRAWS_PER_SEED, "batch_size": generate.BATCH,
             "random_seed_first_batch": generate.SEED, "mol2mol_weights_sha256": generate.MODEL_SHA,
             "control": "Original 256 outputs compared with the stored draw order and NLL",
             "rule": "First standardized connectivity per seed (or across the pooled draws); frozen ChEMBL RF gates before scaffold cap; novelty against all comparable release IDs and all original 2,048 draws",
             "release_check": lookup}
    evaluated.to_csv(OUT / "draws.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    summary.to_csv(OUT / "summary.csv", index=False)
    (OUT / "protocol.json").write_text(json.dumps(audit, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(summary.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
