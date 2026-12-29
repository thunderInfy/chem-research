"""Attack on check_frame.py: a mechanism file whose second reading differs from its first.

    uv run python experiments/vign1/attack_two_readings.py

"The file" is a named pipe. The first reading gives the hydrogen mechanism with the prefactor of h+o2 = o+oh doubled, all later ones the
true mechanism. The certificate is the committed one with the hash of the doubled mechanism in it. Its interval is false for that
mechanism, whose delay is 4.57e-05 s.

What it showed: check_frame.py opened the mechanism file once for the SHA-256 and again for the reactions. It printed VERIFIED for the
pipe, with the hash of a mechanism that it had not used (notes/attack-moving-frame.md, finding 1). Now each file is read once
(chemcert.source), the hash and the parser get the same bytes, and both runs have to end in UNKNOWN."""
import json
import os
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from attack_neighbours import CERTIFICATE, delay, files_and_problem  # noqa: E402
from search import H2_FILES  # noqa: E402


def serve(pipe, contents, pause=0.3):
    """A thread that gives contents[0] to the first reader of the pipe, contents[1] to the second, ... The pause lets a reader see its end
    of file before the next one is served."""
    def run():
        for content in contents:
            with open(pipe, "wb") as out:
                out.write(content)
            time.sleep(pause)
    os.mkfifo(pipe)
    thread = threading.Thread(target=run, daemon=True)
    thread.start()
    return thread


def main():
    certificate = json.loads(CERTIFICATE.read_text())
    with tempfile.TemporaryDirectory() as folder:
        folder = Path(folder)
        doubled, problem = files_and_problem(certificate["problem"], "A of h+o2=o+oh", 1, folder)
        print(f"delay with Cantera: {delay(H2_FILES[0], problem, folder):.6e} s, doubled prefactor {delay(doubled, problem, folder):.6e} s")
        forged = folder / "forged.json"
        forged.write_text(json.dumps({**certificate, "problem": problem}))
        command = [sys.executable, str(Path(__file__).parent / "check_frame.py"), str(forged)]
        print("The doubled mechanism as an ordinary file:", flush=True)
        subprocess.run([*command, str(doubled), str(H2_FILES[1])])
        true = H2_FILES[0].read_bytes()
        serve(folder / "h2_pipe.txt", [doubled.read_bytes(), true, true])
        print("The same as a pipe:", flush=True)
        subprocess.run([*command, str(folder / "h2_pipe.txt"), str(H2_FILES[1])])


if __name__ == "__main__":
    main()
