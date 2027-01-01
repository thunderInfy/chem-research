"""Rerun the blind programs, one thread, outside the clean room: the steps of reproduce.sh in its order, each in its own
process, with the time of each. The programs are not changed; only the interpreter and its numpy and scipy are ours.

    uv run python experiments/argon_blind/rerun/rerun.py FOLDER [FIRST LAST]

FOLDER is a scratch folder outside the repo holding a copy of programs/. The programs write their arrays there, 130 MB
after step 14. FIRST and LAST are step numbers; a later step needs the arrays of the earlier ones. A step of
reproduce.sh is `python3 -u file.py` or `python3 -u -c "code"`; each runs here with -I and the folder put on the path
by hand.
"""
import os
import platform
import re
import subprocess
import sys
import time
from pathlib import Path

THREADS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS")
FILE = "import sys,runpy; sys.path.insert(0, sys.argv[1]); runpy.run_path(sys.argv[2], run_name='__main__')"
CODE = "import sys; sys.path.insert(0, sys.argv[1]); exec(sys.argv[2])"


def steps(text):
    """The commands of reproduce.sh, as (kind, argument)."""
    out = []
    for line in text.splitlines():
        if not line.startswith("python3"):
            continue
        code = re.fullmatch(r'python3 -u -c "(.*)"', line)
        file = re.fullmatch(r"python3 -u (\w+\.py)", line)
        if not (code or file):
            raise ValueError(f"cannot read the step {line!r}")
        out.append(("code", code[1]) if code else ("file", file[1]))
    return out


def main():
    folder = Path(sys.argv[1]).resolve()
    first, last = map(int, sys.argv[2:4]) if len(sys.argv) > 2 else (1, None)
    env = dict(os.environ, **{name: "1" for name in THREADS})
    import numpy
    import scipy

    print(f"python {platform.python_version()}, numpy {numpy.__version__}, scipy {scipy.__version__}, one thread, "
          f"{os.cpu_count()} CPUs, load {os.getloadavg()[0]:.1f}", flush=True)
    for number, (kind, what) in enumerate(steps((folder / "reproduce.sh").read_text())[first - 1:last], first):
        print(f"\n== {number}. {what}", flush=True)
        begin = time.time()
        command = [sys.executable, "-I", "-u", "-c", FILE if kind == "file" else CODE, str(folder), what]
        code = subprocess.run(command, cwd=folder, env=env, stderr=subprocess.STDOUT).returncode
        print(f"== {number}. exit {code}, {time.time() - begin:.0f} s, load {os.getloadavg()[0]:.1f}", flush=True)
        if code:
            return code
    return 0


if __name__ == "__main__":
    sys.exit(main())
