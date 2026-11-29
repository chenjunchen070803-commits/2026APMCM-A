"""Replay unchanged Q2 inference into the new Q3 model-study directory."""
from pathlib import Path
import hashlib
import json
import subprocess
from datetime import datetime

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parent
OUT = ROOT / "model_study/inference_replay"
Q2 = PROJECT / "APMCM_Q2_Official"
Q3 = PROJECT / "APMCM_Q3_Official/results/q2_transfer"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    OUT.mkdir(exist_ok=True)
    records = []
    for variant in ["pre_cdf_hh", "pre_linear_hh", "pre_cdf_hv"]:
        target = OUT / f"{variant}_predictions.npz"
        assert not target.exists(), "Replay outputs protected"
        command = [str(Q2 / ".venv/Scripts/python.exe"), str(Q2 / "python/predict_q2_npz.py"),
                   "--input", str(Q3 / f"{variant}_patches.npz"), "--output", str(target),
                   "--encoding-json", str(Q3 / f"{variant}_encoding.json")]
        start = datetime.now().astimezone().isoformat()
        run = subprocess.run(command, capture_output=True, text=True, encoding="utf-8", errors="replace")
        (OUT / f"{variant}_run.log").write_text(run.stdout+"\nSTDERR:\n"+run.stderr, encoding="utf-8")
        record = dict(variant=variant, started_at=start, command=command, returncode=run.returncode,
                      input_sha256=sha(Q3/f"{variant}_patches.npz"), encoding_sha256=sha(Q3/f"{variant}_encoding.json"),
                      source_script_sha256=sha(Q2/"python/predict_q2_npz.py"))
        records.append(record)
        assert run.returncode == 0, run.stderr
        print(variant, "replayed", target, flush=True)
    (OUT / "RUNS.json").write_text(json.dumps(records, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
