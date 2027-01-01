"""Run from any working directory with Python 3.10+ and PARI/GP available."""
import os
from pathlib import Path
import shutil
import subprocess
import sys

here = Path(__file__).resolve().parent
gp = shutil.which("gp.exe" if os.name == "nt" else "gp")
if not gp:
    raise SystemExit("Install PARI/GP and put gp on PATH.")
blocks = []
for script, flag in [("halves.gp", "x_c and y_c"),
                     ("eight.gp", "a=16 combination"),
                     ("dyadic.py", "PASS dyadic"),
                     ("local.py", "PASS. Arithmetic")]:
    exe = [gp, "-q", "-f"] if script.endswith(".gp") else [sys.executable, "-B"]
    result = subprocess.run(exe + [script], cwd=here, capture_output=True)
    out = result.stdout.decode("utf-8", "replace").strip().replace("\r\n", "\n")
    if result.returncode or result.stderr.strip() or flag not in out:
        print(out)
        raise SystemExit(result.stderr.decode("utf-8", "replace") or "Incomplete " + script)
    print("PASS", script)
    blocks.append(script + "\n" + out + "\n")
summary = "\n".join(blocks)
if sys.argv[1:] == ["--show"]:
    print(summary, end="")
elif summary != (here/"results.txt").read_text(encoding="utf-8"):
    raise SystemExit("Unexpected output. Run with --show to inspect.")
else:
    print("All recorded results match.")
