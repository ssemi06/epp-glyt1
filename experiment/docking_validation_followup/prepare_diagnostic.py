"""Assemble experimental and previously docked iclepertin without changing coordinates."""

from pathlib import Path

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "week3_docking"


def records(path):
    for block in path.read_bytes().replace(b"\r\n", b"\n").split(b"$$$$"):
        block = block.strip(b"\n")
        if not block:
            continue
        lines = block.splitlines()
        end = lines.index(b"M  END")
        # Preserve the atom and bond block verbatim; discard prior score properties.
        yield lines[1:end + 1]


def main():
    native, = records(PREVIOUS / "structure/iclepertin_native.sdf")
    previous = list(records(PREVIOUS / "poses/iclepertin.sdf"))
    if len(previous) != 5:
        raise ValueError("Expected the five original docked poses")
    entries = [("native_9J8D", native)] + [(f"archived_mode_{i}", data) for i, data in enumerate(previous, 1)]
    out = HERE / "diagnostics/native_plus_archived.sdf"
    out.parent.mkdir(exist_ok=True)
    out.write_bytes(b"".join(b"\n".join([name.encode("ascii"), *data, b"$$$$", b""]) for name, data in entries))


if __name__ == "__main__":
    main()
