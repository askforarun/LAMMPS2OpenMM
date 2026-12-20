"""Collect a successful network refresh without replacing failed results by claims.

Usage: collect_network.py CONVERSION_RUN VALIDATION_RUN
Conversion and validation can be separate Slurm stages using the same bundle.
"""
from pathlib import Path
from datetime import datetime, timezone
from hashlib import sha256
import json
import shutil
import sys

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "paper/data"


def timing(path):
    result = {}
    for line in path.read_text().splitlines():
        if "Elapsed (wall clock)" in line:
            fields = list(map(float, line.rsplit(": ", 1)[1].split(":")))
            result["wall_seconds"] = sum(value * 60**i for i, value in enumerate(reversed(fields)))
        elif "Maximum resident set size" in line:
            result["max_rss_kib"] = int(line.rsplit(":", 1)[1])
        elif "Exit status" in line:
            result["exit_status"] = int(line.rsplit(":", 1)[1])
    if result.get("exit_status") != 0:
        raise ValueError(f"Stage failed or incomplete: {path}")
    return result


def main():
    converted, checked = map(Path, sys.argv[1:])
    manifest = json.loads((converted / "amber/conversion.json").read_text())
    report = json.loads((checked / "energy/energy_report.json").read_text())
    geometry = json.loads((checked / "network_checks.json").read_text())
    if not report["comparison_passed"]:
        raise ValueError(report["failures"])
    if manifest["files_sha256"]["epoxy.prmtop"] != geometry["prmtop_sha256"]:
        raise ValueError("Geometry experiment and converted bundle differ")
    if report["files_sha256"] != manifest["files_sha256"]:
        raise ValueError("Validated output does not match conversion")
    measures = {"convert": timing(converted / "convert.time"),
                "validate": timing(checked / "validate.time"),
                "network_checks": timing(checked / "network_checks.time"),
                "allocation": {"memory_requested_gib": 16, "cpus_requested": 4,
                               "openmm_threads": 1, "lammps_threads": 1}}
    DATA.mkdir(exist_ok=True)
    (DATA / "network_energy.json").write_text(json.dumps(report, indent=2) + "\n")
    (DATA / "network_checks.json").write_text(json.dumps(geometry, indent=2) + "\n")
    (DATA / "network_timing.json").write_text(json.dumps(measures, indent=2) + "\n")
    logs = DATA / "run_logs"
    logs.mkdir(exist_ok=True)
    for folder, names in [(converted, ["convert.time", "convert.log"]),
                          (checked, ["validate.time", "validate.log", "network_checks.time", "network_checks.log"])]:
        for name in names:
            shutil.copyfile(folder / name, logs / name)
    software = [*sorted((ROOT / "lammps2openmm").glob("*.py")), ROOT / "pyproject.toml"]
    record = {"collected_at_utc": datetime.now(timezone.utc).isoformat(),
              "code_files_sha256": {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in software},
              "data_files_sha256": {p.name: sha256(p.read_bytes()).hexdigest() for p in DATA.glob("*.json")},
              "conversion_stage_directory": str(converted), "validation_stage_directory": str(checked),
              "note": "Source-file hashes identify the collected benchmark implementation and metadata."}
    (DATA / "software_provenance.json").write_text(json.dumps(record, indent=2) + "\n")
    print("Successful, hash-matched network reports and separate-stage timings collected.")


if __name__ == "__main__":
    main()
