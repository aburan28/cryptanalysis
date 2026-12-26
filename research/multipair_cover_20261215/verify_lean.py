"""Replay the exact standalone module using the repository's pinned Lean."""
import os
from pathlib import Path
import subprocess
import tempfile


def main():
    here = Path(__file__).resolve().parent
    version = subprocess.check_output(["lean", "--version"], cwd=here, text=True)
    if "version 4.34.1," not in version:
        raise RuntimeError(version)
    print(version.strip(), flush=True)
    with tempfile.TemporaryDirectory() as out:
        subprocess.run(
            ["lean", "-DwarningAsError=true", "-o", str(Path(out) / "MultiPair.olean"),
             "MultiPair.lean"], cwd=here, check=True,
        )
        subprocess.run(
            ["leanchecker", "--fresh", "--verbose", "MultiPair"], cwd=here,
            env={**os.environ, "LEAN_PATH": out}, check=True,
        )
    print("Multi-pair cover bounds verified")


if __name__ == "__main__":
    main()
