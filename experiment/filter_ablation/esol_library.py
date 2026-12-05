"""Post-hoc test of the ESOL cutoff on the full frozen screen, retaining the other property rules."""

import hashlib
import json
from pathlib import Path
import sys

import pandas as pd
from rdkit import Chem

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
FULL = EXP / "full_library"
SEL = FULL / "selection"
sys.path.insert(0, str(EXP))
from screen import RULE, descriptors

FINAL = {"selected", "lower_ranked_same_scaffold", "below_representative_cap"}


def main():
    allowed = set()
    for groups in pd.read_csv(SEL / "id_decisions.csv.gz", keep_default_na=False, chunksize=200000):
        pick = groups.decision.isin(FINAL) | (groups.decision.eq("failed_physicochemical")
                                             & groups.failed_property_rules.eq("esol_logS"))
        allowed.update(groups.loc[pick, "molecule_id"])
    cols = ["molecule_id", "smiles", "scaffold", "predicted_pIC50", "nearest_train_similarity"]
    manifest = json.loads((FULL / "results/score_manifest.json").read_text())
    pieces = []
    for shard in manifest["shards"]:
        path = FULL / "results" / shard["file"]
        with path.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != shard["sha256"]:
                raise ValueError(f"Changed input {path.name}")
        frame = pd.read_csv(path, usecols=cols)
        pieces.append(frame[frame.molecule_id.isin(allowed)])
    frame = pd.concat(pieces, ignore_index=True)
    if len(frame) != len(allowed) or set(frame.molecule_id) != allowed:
        raise ValueError("Could not reconcile the decision ledger and archived scores")
    frame["id_number"] = frame.molecule_id.str.removeprefix("CHEMBL").astype(int)
    ranked = frame.sort_values(["predicted_pIC50", "nearest_train_similarity", "id_number"], ascending=[False, False, True])
    leaders = ranked.drop_duplicates("scaffold")
    top = leaders.head(RULE["max_representatives"]).drop(columns="id_number").copy()
    top.insert(0, "rank", range(1, len(top)+1))
    values = pd.DataFrame([descriptors(Chem.MolFromSmiles(s)) for s in top.smiles], index=top.index)
    assert (values.mw_da.le(RULE["max_mw_da"]) & values.logP.between(RULE["min_logP"], RULE["max_logP"])
            & values.tpsa_A2.le(RULE["max_tpsa_A2"])).all()
    top["esol_logS"] = values.esol_logS
    top["passes_original_esol"] = top.esol_logS.ge(RULE["min_esol_logS_mol_L"])
    prior = json.loads((SEL / "selection_audit.json").read_text())
    top["in_frozen_top3"] = top.molecule_id.isin(prior["selected_ids"])
    top.to_csv(OUT / "esol_top_three.csv", index=False)
    summary = {"analysis": "Exploratory omission of ESOL after inspection of excluded known actives",
               "before": prior["passed_all_filters"], "after": len(frame),
               "additional_parents": len(frame) - prior["passed_all_filters"],
               "scaffolds": len(leaders), "original_top3_retained": int(top.in_frozen_top3.sum()),
               "top_three": top.molecule_id.tolist()}
    props = pd.read_csv(OUT / "properties_by_source.csv")
    count = props.loc[(props.cohort == "library") & (props.property == "esol_logS"), "fail_this_property_only"].item()
    if count != summary["additional_parents"]:
        raise ValueError("ESOL-only gain disagrees with conditional property failure counts")
    (OUT / "esol_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
