"""동결된 기준에 적힌 헴 합성 경로 효소의 ChEMBL 기록을 받아 원본 그대로 보관한다."""
import hashlib
import json
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "source"
BASE = "https://www.ebi.ac.uk/chembl/api/data"
AGENT = "research-script/1.0"
PAGE = 1000


def fetch(url):
    request = urllib.request.Request(url, headers={"User-Agent": AGENT,
                                                   "Accept": "application/json"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                return response.read()
        except (urllib.error.URLError, TimeoutError) as exc:
            if attempt == 3:
                raise
            print(f"    재시도 {attempt + 1}/3 ({exc})")
            time.sleep(3 * (attempt + 1))


def store(name, url, manifest):
    data = fetch(url)
    path = SOURCE / name
    path.write_bytes(data)
    manifest.append({"file": name, "url": url, "bytes": len(data),
                     "sha256": hashlib.sha256(data).hexdigest(),
                     "retrieved_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")})
    return json.loads(data)


def main():
    protocol = json.loads((HERE / "decision_protocol.json").read_text(encoding="utf-8"))
    recorded = hashlib.sha256((HERE / "decision_protocol.json").read_bytes()).hexdigest()
    expected = (HERE / "decision_protocol.sha256").read_text(encoding="utf-8").split()[0]
    if recorded != expected:
        raise ValueError("동결 이후 판정 기준이 바뀌었다.")
    SOURCE.mkdir(exist_ok=True)

    manifest, counts = [], {}
    for enzyme in protocol["pathway"]:
        tid, symbol = enzyme["target_chembl_id"], enzyme["symbol"]
        print(f"{symbol} ({tid})")
        target = store(f"target_{tid}.json", f"{BASE}/target/{tid}.json", manifest)
        organism = target.get("organism")
        if organism != "Homo sapiens":
            raise ValueError(f"{symbol}: 사람 표적이 아니다 ({organism})")
        print(f"    {target.get('pref_name')} · {organism}")

        activities, offset, total = [], 0, None
        while True:
            page = store(f"activity_{tid}_{offset:05d}.json",
                         f"{BASE}/activity.json?target_chembl_id={tid}"
                         f"&limit={PAGE}&offset={offset}", manifest)
            activities.extend(page["activities"])
            total = page["page_meta"]["total_count"]
            offset += PAGE
            if offset >= total:
                break
        counts[symbol] = {"target_chembl_id": tid, "pref_name": target.get("pref_name"),
                          "activities": len(activities),
                          "molecules": len({a.get("molecule_chembl_id") for a in activities
                                            if a.get("molecule_chembl_id")}),
                          "reported_total": total}
        print(f"    활성 기록 {len(activities):,}건 · 분자 "
              f"{counts[symbol]['molecules']:,}개")

    (SOURCE / "manifest.json").write_text(
        json.dumps({"api": BASE, "user_agent": AGENT, "page_size": PAGE,
                    "protocol_sha256": recorded, "counts": counts, "files": manifest},
                   indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    lines = "".join(f"{entry['sha256']}  {entry['file']}\n" for entry in manifest)
    (SOURCE / "SHA256SUMS").write_text(lines, encoding="utf-8")
    print(f"\n받은 파일 {len(manifest)}개 · 활성 기록 합계 "
          f"{sum(c['activities'] for c in counts.values()):,}건")


if __name__ == "__main__":
    main()
