# LAMMPS2OpenMM preprint submission files

**LAMMPS2OpenMM: Converting LAMMPS Data Files for OpenMM Simulations**

The draft covers a molecular mixture, a finite-chain cellulose Iβ crystalline
slab, and a periodically percolating poly(vinyl alcohol)–glutaraldehyde network.
The earlier periodic-boundary schematic (Figure 1) has been removed at the
author's request. No replacement figure is inserted.

## Contents

- `lammps2openmm.tex`, `lammps2openmm.bib`: manuscript and bibliography.
- `lammps2openmm.pdf`: compiled manuscript.
- `data/*.json`: measured energy, parameter, geometry and provenance reports.
- `data/*_table.tex`, `data/results_macros.tex`: generated numerical content.
- `data/run_logs/`: separate-stage wall-time and maximum-resident-memory logs.
- `data/lammps2openmm-source.tar.gz`: exact code/test/small-fixture source snapshot,
  with its own file manifest; source hash recorded in `software_provenance.json`.
- `scripts/`: benchmark, collection, table-generation and packaging scripts.
- `lammps2openmm-preprint.zip`: manuscript and accompanying reproducibility package.

The 112 MB network input and large converted files are not included in this
package. Their hashes and the benchmark workflow are recorded, but the
manuscript does not claim public availability of those large files.

## Numerical provenance and scope

The network was freshly converted using the current conversion code in a
16 GiB Slurm allocation. Its initial refresh exposed a validator-only issue:
AMBER cannot encode a meaningful sigma when LJ epsilon is zero. The comparison
was corrected to ignore sigma only when both source and readback epsilon are
zero, and a real-engine regression test was added. The corrected validator and
periodic-settings experiment were rerun in a new 16 GiB allocation using the
same converted bundle. Conversion and validation timing logs therefore come
from separate successful processes. The converter implementation is unchanged by the cellulose fixture regeneration;
the expanded fixture and native-sander checks bring the suite to 49 tests.

`software_provenance.json` records exact implementation-file hashes. The source
snapshot identifies the exact code, test and fixture combination; the package
version alone does not identify the regenerated example files. The regenerated reports and tables must remain hash-matched.

The cellulose reference comparisons are separate within-engine comparisons:
OpenMM uses the specified no-tail model, while the native `sander` executable
check uses its PME defaults including its dispersion correction. Native
components are printed to four decimals, giving a 0.0007 kcal/mol bound for
the difference between summed totals. The Python API crashed on the regenerated
reference; no result from those failed runs is used. They do not
establish equality of absolute totals across those different settings.

The paper reports single-point validation and numerical sensitivity. It does
not claim validation of production dynamics, equilibration, NPT virials, mixed
GLYCAM–GAFF2 scaling, arbitrary cross-pair overrides, or primitive percolating
crystals with ambiguous image-labelled edges.

## Reproduce the network benchmark

From the repository root, activate an environment containing this checkout,
ParmEd, OpenMM and LAMMPS. On this cluster the supplied environment is:

```bash
W=$PWD/scratchpad/pva_glu_check
export PATH=$W/venv/bin:$PATH LD_LIBRARY_PATH=$W/venv/lib
export UCX_TLS=self PYTHONDONTWRITEBYTECODE=1
```

Run the large case only in a Slurm job with 16 GiB requested and new output
paths, for example:

```bash
mkdir -p scratchpad/preprint_new
sbatch --output=scratchpad/preprint_new/job.log paper/scripts/run_network.sh \
  /path/to/data.anisocompression_lammps \
  "$PWD/scratchpad/preprint_new/results"
```

After successful completion:

```bash
python paper/scripts/collect_network.py \
  scratchpad/preprint_new/results scratchpad/preprint_new/results
python paper/scripts/make_tables.py
```

For the refresh performed for this draft, conversion output is in
`scratchpad/preprint_refresh_20261215/results` and the successful corrected
validation and periodic experiment are in
`scratchpad/preprint_refresh_20261215/checked`. These two directories were passed
to the collector. The earlier failed validation is retained in scratch for
traceability and is not used as a successful result.

The small mixture uses the repository's README commands with new output paths;
copy its `energy_report.json` to `data/mixture_energy.json`. The cellulose record
is copied from `docs/validation/cellulose_ibeta.json` to
`data/cellulose_validation.json`. The two mutation records were rerun against the regenerated Forge input using
checksum-updated prmtop probes; raw logs accompany the reports. Their scope and the
below-tolerance acceptance are stated explicitly in the text.

## Build and inspect the manuscript

After table generation, compile from `paper/` with a LaTeX distribution that
includes `achemso` and BibTeX, for example:

```bash
latexmk -pdf lammps2openmm.tex
```

A Tectonic installation with the required bundle cached also works:

```bash
tectonic --only-cached --keep-logs lammps2openmm.tex
```

The build used here places intermediates in `scratchpad/preprint_build/`.
The PDF is visually inspected after compilation. Rebuild the accompanying
source snapshot and ZIP from the repository root with:

```bash
python paper/scripts/make_package.py
```

## Author confirmations and remaining deposit tasks

Confirmed by the author on 15 December 2026:

- This work received no funding.
- The author declares no competing financial interests.

The acknowledgements disclose AI assistance. No computing acknowledgement has
been added without author confirmation. Editorial reminders have been removed
from the manuscript; the author should review and approve the submission files.

The public software repository is https://github.com/askforarun/LAMMPS2OpenMM.
The numerical converter routines are unchanged from the recorded benchmark
implementation; the current cellulose fixture
was regenerated directly with CelluloseForge 1.2.0, commit
`652ff761f08a0f8a715d0ae360f65eaad3c964df`. Raw Forge exports, the explicit
CHARMM-to-Fourier preparation and its zero-difference LAMMPS check are included.

Upload `lammps2openmm-preprint.zip` as the accompanying reproducibility material
where the submission service supports it. It contains the software snapshot;
the manuscript does not claim that this package already has a public DOI.
The first `lammps2openmm` release, version 0.1.0, is published at
https://pypi.org/project/lammps2openmm/0.1.0/ Both uploaded file hashes match the checked local artifacts. The numerical modules were moved without
changing their contents; package metadata, entry points and compatibility aliases
are recorded separately from the original benchmark source hashes.

The related AMBER2LAMMPS DOI metadata was verified through Crossref. The
GLYCAM06 citation metadata was checked against the publisher/Crossref record.
The cellulose model uses the CelluloseForge crystallographic builder; exact
input provenance is recorded with the fixture. The repository and manuscript have been pushed to the public GitHub repository.

## Current namespace

The source uses only the `lammps2openmm` Python package and command. Version
0.1.1 is prepared for the next release; PyPI currently hosts the first release,
0.1.0. The namespace cleanup removes compatibility aliases and updates temporary
file prefixes. It does not change numerical operations or the input/output formats.
Original benchmark hashes and historical logs remain intact in the provenance
record. The current implementation supports only the stated AMBER-family forms.
Native AMBER checks concern finite systems; covalently percolating networks
require the tested OpenMM periodic geometry.
