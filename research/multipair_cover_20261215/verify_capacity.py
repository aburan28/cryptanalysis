"""Build only the two pinned Init-based modules, in an empty directory."""
import hashlib
import os
from pathlib import Path
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
SOURCES = {
    "MultiPair": "d9c78f8a4c19a2db3fdb0629a2c2db49de067805740870fc179cc93454815713",
    "Capacity": "f6766d0cd63897d00999c822e1b5702f1ac7265cdd0718c6af4b720b68638501",
}
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def replay():
    version = subprocess.check_output(["lean", "--version"], cwd=ROOT, text=True)
    if "version 4.34.1," not in version:
        raise RuntimeError(version)
    print(version.strip(), flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        env = {**os.environ, "LEAN_PATH": tmp}
        for name, expected in SOURCES.items():
            src = ROOT / (name + ".lean")
            data = src.read_bytes()
            if src.is_symlink() or hashlib.sha256(data).hexdigest() != expected:
                raise ValueError(f"unexpected source for {name}")
            (out / src.name).write_bytes(data)
            result = subprocess.run(
                ["lean", "-DwarningAsError=true", "-o", name + ".olean", src.name],
                cwd=out, env=env, check=True, stdout=subprocess.PIPE, text=True,
            )
            declarations = re.findall(r"^theorem (\w+)", data.decode(), re.M)
            lines = result.stdout.splitlines()
            if len(lines) != len(declarations) or not lines:
                raise ValueError(f"incomplete audit for {name}")
            remaining = {f"{name}.{theorem}" for theorem in declarations}
            for line in lines:
                match = re.fullmatch(r"'([^']+)' depends on axioms: \[([^]]*)\]", line)
                if (not match or match[1] not in remaining
                        or not set(match[2].split(", ")) <= ALLOWED):
                    raise ValueError(line)
                remaining.remove(match[1])
                # The corpus gate expects only the current module's declarations.
                if name == "Capacity":
                    print(line, flush=True)
            subprocess.run(["leanchecker", "--fresh", "--verbose", name],
                           cwd=out, env=env, check=True)
    print("Capacity and its MultiPair dependency verified")


if __name__ == "__main__":
    replay()
