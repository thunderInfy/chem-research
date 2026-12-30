"""python experiments/count_all/run.py

Run the searches of README.md one after the other. Each writes OUT/NAME.json (certificates), NAME.txt (report) and NAME.log (progress),
and one entry of runs.json with its times. A search that has an entry there is not run again."""
import json
import os
import signal
import subprocess
import sys
import threading
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "survey1"))
from mechanisms import options, paths  # noqa: E402

OUT = ROOT / "out" / "count_all"
LIMIT = 2 * 3600  # seconds of wall time per mechanism
FACTORS = 2, 10, 1000
KEYS = "dlr", "creck", "isooctane"
SWITCHED_OFF = (1151, 1163, 1229, 1339, 1693, 1695, 1697, 2867, 3550, 3552, 3554, 3556, 3558, 4413, 4415, 4417, 4419, 4421, 4423)
PLACEHOLDERS = 1229, 1303, 1325, 1329, 1339, 1363, 4192, 4198
SUSPECT = sorted({*SWITCHED_OFF, *PLACEHOLDERS})
WITHOUT = "heptane-without-1000"
# name: (key of mechanisms.py, temperatures, lines left out)
RUNS = {f"{key}-1000-1500": (key, (1000, 1500), []) for key in KEYS}
RUNS[WITHOUT] = "heptane", (1000,), SUSPECT
RUNS |= {f"{key}-500-2000": (key, (500, 2000), []) for key in KEYS}


def command(name):
    key, temperatures, left_out = RUNS[name]
    reading = options(key)
    flags = ["--duplicates", reading["duplicates"]] if "duplicates" in reading else []
    flags += ["--repair-columns"] if reading.get("repair_columns") else []
    flags += ["--leave-out", *left_out] if left_out else []
    return list(map(str, [sys.executable, "-m", "chemcert.balance_count", *paths(key)[:2], "--temperatures", *temperatures,
                          "--factors", *FACTORS, *flags, "--out", OUT / f"{name}.json"]))


def run(name, seconds):
    """Its times, and how it ended: "ended", "time limit" or "exit code N"."""
    start = time.monotonic()
    with open(OUT / f"{name}.txt", "w", encoding="utf-8") as report, open(OUT / f"{name}.log", "w", encoding="utf-8") as log:
        process = subprocess.Popen(command(name), stdout=report, stderr=log, start_new_session=True)
        stopped = threading.Event()

        def stop():
            stopped.set()
            os.killpg(process.pid, signal.SIGKILL)

        timer = threading.Timer(seconds, stop)
        timer.start()
        _, status, usage = os.wait4(process.pid, 0)
        timer.cancel()
    code = os.waitstatus_to_exitcode(status)
    end = "time limit" if stopped.is_set() else "ended" if code == 0 else f"exit code {code}"
    return {"end": end, "wall_s": round(time.monotonic() - start), "cpu_s": round(usage.ru_utime + usage.ru_stime),
            "memory_MB": round(usage.ru_maxrss / 1024)}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    record = OUT / "runs.json"
    done = json.loads(record.read_text(encoding="utf-8")) if record.exists() else {}
    for name, (key, *_) in RUNS.items():
        if name in done:
            continue
        left = LIMIT - sum(times.get("wall_s", 0) for other, times in done.items() if RUNS[other][0] == key)
        print(f"{name}: starts, {left} s left", flush=True)
        done[name] = run(name, left) if left > 0 else {"end": "not started: time limit"}
        record.write_text(json.dumps(done, indent=1) + "\n", encoding="utf-8")
        print(f"{name}: {done[name]}", flush=True)


if __name__ == "__main__":
    main()
