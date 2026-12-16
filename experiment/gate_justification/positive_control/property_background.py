"""물성 관문이 실제로 본 모집단 51,247개를 복원하고, 네 조건을 하나씩 따로 적용한다.

물성 관문은 분자량·logP·TPSA·ESOL 네 조건을 한 번에 적용한다. 양성 대조군이 어느 조건에서
떨어지는지 보려면 배경에서도 조건별 단독 탈락률이 있어야 한다. 동결된 점수 꾸러미
`full_library/results/`에서 외부 모분자 중 앞 세 관문(활성·비토퍼틴·학습 유사도)을 통과한
51,247개를 다시 모으고, 그 위에서 조건마다 단독 탈락 수를 센다.

두 가지로 복원을 검증한다. 생존 수가 51,247개여야 하고, 네 조건을 모두 적용한 탈락 수가
동결된 26,285개와 같아야 한다.

    python -X utf8 experiment/gate_justification/positive_control/property_background.py
"""
import csv
import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
sys.path.insert(0, str(EXP))
RDLogger.DisableLog("rdApp.*")

from screen import RULE, descriptors  # noqa: E402

RESULTS = EXP / "full_library/results"
SELECTION = EXP / "full_library/selection"
OUTPUT = HERE / "property_gate_input.csv.gz"
EXTERNAL = {"failed_predicted_activity", "failed_bitopertin_dissimilarity",
            "failed_nearest_train_support", "failed_physicochemical",
            "lower_ranked_same_scaffold", "below_representative_cap", "selected"}
EXPECTED_SURVIVORS = 51247
EXPECTED_PROPERTY_FAILURES = 26285


def external_ids():
    """동결된 판정표에서 외부 모분자 2,595,427개의 ID를 읽는다."""
    keep = set()
    path = SELECTION / "id_decisions.csv.gz"
    with gzip.open(path, "rt", newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        if header[:2] != ["molecule_id", "decision"]:
            raise ValueError("판정표 열 이름이 바뀌었다")
        for name, decision, *_ in reader:
            if decision in EXTERNAL:
                keep.add(name)
    if len(keep) != 2595427:
        raise ValueError(f"외부 모분자가 2,595,427개가 아니다: {len(keep)}")
    return keep


def reference_scaffold():
    return pd.read_csv(SELECTION / "reference.csv").iloc[0].scaffold


def survivors():
    """활성·비토퍼틴·학습 유사도 세 관문을 통과한 외부 모분자를 모은다."""
    members = external_ids()
    skeleton = reference_scaffold()
    activity = RULE["min_predicted_pIC50"]
    reference = RULE["max_bitopertin_similarity"]
    support = RULE["min_nearest_train_similarity"]
    rows, started = [], time.perf_counter()
    shards = sorted(RESULTS.glob("score_*.csv.gz"))
    for index, shard in enumerate(shards, start=1):
        manifest = json.loads(shard.with_suffix("").with_suffix(".json").read_text(encoding="utf-8"))
        seen = 0
        with gzip.open(shard, "rt", newline="", encoding="utf-8") as handle:
            reader = csv.reader(handle)
            columns = {name: i for i, name in enumerate(next(reader))}
            for row in reader:
                seen += 1
                if row[columns["molecule_id"]] not in members:
                    continue
                if (float(row[columns["predicted_pIC50"]]) >= activity
                        and float(row[columns["bitopertin_similarity"]]) <= reference
                        and row[columns["scaffold"]] != skeleton
                        and float(row[columns["nearest_train_similarity"]]) >= support):
                    rows.append((row[columns["molecule_id"]], row[columns["smiles"]]))
        if seen != manifest["rows"]:
            raise ValueError(f"{shard.name} 행 수가 기록과 다르다")
        if index % 50 == 0 or index == len(shards):
            print(f"  꾸러미 {index:3d}/{len(shards)} · 생존 {len(rows):,d} "
                  f"· {time.perf_counter() - started:.0f}초", flush=True)
    if len(rows) != EXPECTED_SURVIVORS:
        raise ValueError(f"물성 관문 입력이 {EXPECTED_SURVIVORS:,d}개가 아니다: {len(rows):,d}")
    return pd.DataFrame(rows, columns=["molecule_id", "smiles"])


def main():
    print("동결된 점수 꾸러미에서 물성 관문 입력을 복원한다")
    pool = survivors()
    print(f"물성 관문 입력 {len(pool):,d}개의 물성을 계산한다")
    values = pd.DataFrame([descriptors(Chem.MolFromSmiles(s)) for s in pool.smiles])
    pool = pd.concat([pool, values[["mw_da", "logP", "tpsa_A2", "esol_logS"]]], axis=1)

    fails = {
        "mw_da": pool.mw_da > RULE["max_mw_da"],
        "logP_low": pool.logP < RULE["min_logP"],
        "logP_high": pool.logP > RULE["max_logP"],
        "tpsa_A2": pool.tpsa_A2 > RULE["max_tpsa_A2"],
        "esol_logS": pool.esol_logS < RULE["min_esol_logS_mol_L"],
    }
    combined = np.logical_or.reduce([f.to_numpy() for f in fails.values()])
    if int(combined.sum()) != EXPECTED_PROPERTY_FAILURES:
        raise ValueError(f"물성 탈락이 {EXPECTED_PROPERTY_FAILURES:,d}개가 아니다: {int(combined.sum()):,d}")
    print(f"동결된 물성 탈락 {EXPECTED_PROPERTY_FAILURES:,d}개 재현 확인")

    pool.to_csv(OUTPUT, index=False, lineterminator="\n",
                compression={"method": "gzip", "mtime": 0})
    print(f"저장: {OUTPUT}")
    for name, mask in fails.items():
        print(f"  {name:10s} 단독 탈락 {int(mask.sum()):7,d}개 ({100 * mask.mean():5.2f}%)")


if __name__ == "__main__":
    main()
