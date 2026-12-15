"""Apply the three Solar pinpoint passes to report/manuscript.json."""
import json
from pathlib import Path

ROOT = Path(r"C:\Users\DS\deep-learning\기말과제\EPP_GlyT1")
OUT = Path(r"C:\Users\DS\AppData\Local\Temp\claude\s\352559434037\scratchpad")


def content(name):
    return json.loads(json.load(open(OUT / name, encoding="utf-8"))["content"])


fixes = content("solar-response.json")
for name in ("solar-response-2.json", "solar-response-3.json"):
    for key, value in content(name).items():
        fixes[key] = value["고칠_문장"] if isinstance(value, dict) else value

# Mechanical de-duplication of a repeated gloss and a nested parenthesis.
fixes["1:p0"] = fixes["1:p0"].replace(
    "사람 글리신 수송체 1(GlyT1, SLC6A9)은 그 글리신을", "GlyT1은 그 글리신을")
fixes["10:p1"] = fixes["10:p1"].replace(
    "시드와의 Tanimoto 유사도(Tc(시드)) 조건만", "시드와의 Tanimoto 유사도 Tc(시드) 조건만")

path = ROOT / "report/manuscript.json"
man = json.loads(path.read_text(encoding="utf-8-sig"))
sec = man["sections"]

sec[0]["paragraphs"] = [fixes["1:p0"], fixes["1:p1"], fixes["1:p2"]]
sec[1]["paragraphs"][0] = fixes["2:p0"]
sec[1]["paragraphs"][3] = fixes["2:p3"]
sec[1]["exhibits"][1]["figure"]["caption"] = fixes["2:fig2"]
sec[2]["paragraphs"][1] = fixes["3:p1"]
sec[3]["paragraphs"][0] = fixes["4:p0"]
sec[3]["paragraphs"][1] = fixes["4:p1"]
sec[4]["exhibits"][0]["figure"]["caption"] = fixes["5:fig6"]
sec[5]["paragraphs"][1] = fixes["6:p1"]
sec[6]["heading"] = "7. 도킹으로 무엇을 말할 수 있는가?"
for exhibit in sec[6]["exhibits"]:
    table = exhibit.get("table")
    if table:
        table["rows"] = [[cell.replace("IC50", "IC₅₀") for cell in row] for row in table["rows"]]
nine = sec[8]["paragraphs"]
sec[8]["paragraphs"] = ([fixes["9:p1"], fixes["9:p2"], nine[3], fixes["9:p4a"], fixes["9:p4b"]]
                        + nine[5:])
sec[9]["paragraphs"] = [fixes["10:p0"], fixes["10:p1"], fixes["10:p2"]]

path.write_text(json.dumps(man, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
print("9절 문단", len(sec[8]["paragraphs"]), "· 10절 문단", len(sec[9]["paragraphs"]))
print("제목", sec[6]["heading"])
