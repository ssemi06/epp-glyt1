"""skill/의 원본 스킬을 에이전트가 읽는 등록 위치로 복사하고 일치 여부를 검사한다.

OpenCode는 opencode.json의 skills.paths(./skill)로 원본을 직접 읽는다. 다른 에이전트를
쓰거나 /skills 목록에 뜨지 않을 때를 대비해 같은 내용을 .opencode/skills/와 .agents/skills/
에도 둔다. 원본을 고친 뒤 이 스크립트를 실행해 사본을 갱신한다.

    python skill/sync_registered.py           사본 갱신
    python skill/sync_registered.py --check   원본과 사본이 같은지만 확인
"""
import argparse
import filecmp
import hashlib
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOURCE = ROOT / "skill"
TARGETS = [ROOT / ".opencode" / "skills", ROOT / ".agents" / "skills"]
SKIP = {"__pycache__", ".ipynb_checkpoints"}


def skill_dirs():
    return sorted(p for p in SOURCE.iterdir() if p.is_dir() and (p / "SKILL.md").is_file())


def files(folder):
    return sorted(
        p.relative_to(folder)
        for p in folder.rglob("*")
        if p.is_file() and not SKIP & set(p.parts)
    )


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true",
                        help="복사하지 않고 원본과 사본이 같은지만 확인한다")
    args = parser.parse_args()

    skills = skill_dirs()
    if not skills:
        print("skill/ 아래에 SKILL.md를 가진 폴더가 없다", file=sys.stderr)
        return 1

    problems, copied = [], 0
    for skill in skills:
        wanted = files(skill)
        for base in TARGETS:
            mirror = base / skill.name
            if args.check:
                if not mirror.is_dir():
                    problems.append(f"없음: {mirror.relative_to(ROOT)}")
                    continue
                have = files(mirror)
                for rel in sorted(set(wanted) - set(have)):
                    problems.append(f"사본에 없음: {(mirror / rel).relative_to(ROOT)}")
                for rel in sorted(set(have) - set(wanted)):
                    problems.append(f"원본에 없음: {(mirror / rel).relative_to(ROOT)}")
                for rel in sorted(set(wanted) & set(have)):
                    if digest(skill / rel) != digest(mirror / rel):
                        problems.append(f"내용 다름: {(mirror / rel).relative_to(ROOT)}")
            else:
                if mirror.exists():
                    shutil.rmtree(mirror)
                mirror.parent.mkdir(parents=True, exist_ok=True)
                shutil.copytree(skill, mirror,
                                ignore=shutil.ignore_patterns(*SKIP))
                copied += len(files(mirror))

    total = sum(len(files(s)) for s in skills)
    if args.check:
        if problems:
            print(f"원본 {total}개 파일 · 불일치 {len(problems)}건", file=sys.stderr)
            for line in problems:
                print("  " + line, file=sys.stderr)
            return 1
        print(f"원본 {total}개 파일이 등록본 {len(TARGETS)}곳과 모두 일치")
        return 0
    print(f"등록본 {len(TARGETS)}곳에 파일 {copied}개 복사 (원본 {total}개)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
