#!/usr/bin/env python3
"""Replay the pre-outcome interpolation failure from the frozen source commit."""
import subprocess
import sys
import tempfile
from pathlib import Path

HERE=Path(__file__).parent
REL='research/prime_m6_bivar_resultant_20261222/harness.py'
SOURCE='43c53c89aa'
script=subprocess.check_output(['git','show',f'{SOURCE}:{REL}'])
with tempfile.TemporaryDirectory(prefix='m6-bivar-invalid-') as tmp:
    path=Path(tmp)/'harness.py'
    path.write_bytes(script)
    output=Path(tmp)/'candidate.json'
    result=subprocess.run([sys.executable,str(path),'--output',str(output)],
                          capture_output=True,text=True)
    assert result.returncode != 0 and not output.exists()
    assert 'AssertionError' in result.stderr
    (HERE/'invalid-stderr.txt').write_text(result.stderr)
    print(f'Original source {SOURCE}: interpolation assertion failed before output')
    sys.exit(result.returncode)
