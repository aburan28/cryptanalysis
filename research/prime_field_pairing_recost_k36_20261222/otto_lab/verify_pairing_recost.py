#!/usr/bin/env python3
import pathlib, subprocess, sys
exp_dir = pathlib.Path(__file__).resolve().parent.parent
r = subprocess.run([sys.executable, str(exp_dir / "verify_results.py")], cwd=exp_dir)
sys.exit(r.returncode)
