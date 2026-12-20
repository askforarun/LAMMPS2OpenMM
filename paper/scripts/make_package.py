"""Build the exact source snapshot and the accompanying preprint package.

Run after successful benchmarks, table generation, and PDF compilation.
Excludes local credentials, Git metadata, caches, and large simulation outputs.
"""
from pathlib import Path
from hashlib import sha256
import gzip
import io
import json
import tarfile
import zipfile

ROOT = Path(__file__).resolve().parents[2]
PAPER = ROOT / "paper"


def main():
    provenance_path = PAPER / "data/software_provenance.json"
    provenance = json.loads(provenance_path.read_text())
    for name, expected in provenance["code_files_sha256"].items():
        if sha256((ROOT / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Code changed after collection: {name}")
    selected = {ROOT / name for name in ["LICENSE", "README.md", "pyproject.toml", "MANIFEST.in"]}
    for folder, suffixes in [("lammps2openmm", {".py"}), ("tests", {".py"}),
                             ("examples", {".data", ".pdb", ".png", ".svg", ".json", ".md", ".py", ".prmtop", ".inpcrd", ".lammps"}),
                             ("docs", {".json", ".png", ".svg"})]:
        selected.update(p for p in (ROOT / folder).rglob("*") if p.is_file() and p.suffix in suffixes)
    records = {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in sorted(selected)}
    source_archive = PAPER / "data/lammps2openmm-source.tar.gz"
    with source_archive.open("wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as compressed:
        with tarfile.open(fileobj=compressed, mode="w|") as archive:
            items = [(name, (ROOT / name).read_bytes()) for name in records]
            items.append(("SOURCE_MANIFEST.json", (json.dumps(records, indent=2) + "\n").encode()))
            for name, data in items:
                info = tarfile.TarInfo("lammps2openmm-source/" + name)
                info.size = len(data)
                info.mode = 0o644
                info.mtime = 0
                archive.addfile(info, io.BytesIO(data))
    provenance["source_archive"] = source_archive.name
    provenance["source_archive_sha256"] = sha256(source_archive.read_bytes()).hexdigest()
    provenance["manuscript_author_statements"] = {"funding": "This work received no funding.",
                                                  "competing_interests": "The author declares no competing financial interests.",
                                                  "confirmed_by_author_on": "2026-12-15"}
    provenance_path.write_text(json.dumps(provenance, indent=2) + "\n")
    dependencies = [*PAPER.glob("*.tex"), *PAPER.glob("*.bib"), *(PAPER / "data").glob("*.tex")]
    pdf = PAPER / "lammps2openmm.pdf"
    if pdf.exists() and pdf.stat().st_mtime < max(p.stat().st_mtime for p in dependencies):
        raise ValueError("PDF predates manuscript sources; recompile before packaging")
    if not pdf.exists():
        raise ValueError("Compile the current manuscript before making the preprint package")
    bundle = PAPER / "lammps2openmm-preprint.zip"
    included = [p for p in PAPER.rglob("*") if p.is_file() and
                p.suffix in {".tex", ".bib", ".pdf", ".json", ".md", ".py", ".sh", ".time", ".log", ".out", ".in", ".gz"}]
    with zipfile.ZipFile(bundle, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(included):
            archive.write(path, arcname="lammps2openmm-preprint/" + str(path.relative_to(PAPER)))
    print("Source snapshot:", source_archive)
    print("Preprint package:", bundle)


if __name__ == "__main__":
    main()
