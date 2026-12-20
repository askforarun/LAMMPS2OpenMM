# LAMMPS2OpenMM: Convert LAMMPS data files for OpenMM

**LAMMPS data → AMBER topology and coordinates → OpenMM**

LAMMPS2OpenMM converts supported LAMMPS data files for simulations in OpenMM.
**The current implementation is limited to AMBER-family force-field models,
including the supported GAFF-style and native GLYCAM06 conventions**, and writes
AMBER `.prmtop` and `.inpcrd` files. Support for other force-field families is
future work. Existing parameters are translated without assigning a new force
field; the detailed [input limits](#input-requirements) still apply.

It supports molecules, mixtures and periodically percolating covalent networks.
Suitable finite systems can also be run in native AMBER after boundary-crossing
molecules are made whole and an appropriate simulation setup is supplied.
The native AMBER checks reported here are single-point evaluations. **Covalently percolating networks
cannot be simulated correctly through the native AMBER workflow used here:**
they cannot be fully unwrapped, and require the periodic bonded and 1–4 geometry
provided by the tested OpenMM workflow. Use OpenMM for those networks.

Atom IDs determine output order. The converter retains the box, charges,
and connectivity, including bonds across residue and periodic boundaries.
The Python API and command line share the same conversion and energy checks.

| Convert | Check | Inspect |
| --- | --- | --- |
| Export `.prmtop` and `.inpcrd` files. | Compare bonded terms and single-point LAMMPS and OpenMM energies and forces. | View a small example and understand a percolating polymer network. |

**Validated examples:**

- **16-atom mixture:** passes the LAMMPS–OpenMM energy comparison and a native
  AMBER `sander` single-point check after unwrapping its boundary-crossing
  molecule. See the [AMBER engine check](#amber-engine-check).
- **347,550-atom poly(vinyl alcohol)–glutaraldehyde network:** percolates in all
  three box directions and passes the LAMMPS–OpenMM bonded-term, energy and
  force checks. See the [reference results](#reference-results).
- **3,078-atom finite-chain cellulose Iβ slab:** passes the LAMMPS–OpenMM checks
  and comparisons with an independent GLYCAM AMBER reference. See the
  [cellulose tutorial](examples/cellulose_ibeta_finite/README.md).

**Percolating crystals:** the OpenMM workflow supports their periodic bonded
and 1–4 interactions when the force field and bond representation meet the
[input requirements](#input-requirements). The supplied cellulose fixture has
finite chains; validate the energies and forces of each new periodic crystal
with the same checks before simulation.

- [First conversion: a 16-atom mixture](#first-conversion-a-16-atom-mixture)
- [Input requirements](#input-requirements)
- [Python API](#python-api-usage)
- [Examples and molecular pictures](#case-studies)
- [Energy validation](#energy-validation)
- [Troubleshooting](#troubleshooting)
- [Citation](#citation)

## First conversion: a 16-atom mixture

### 1. Install

Use Python 3.11 or newer. [LAMMPS2OpenMM 0.1.0 is available on PyPI](https://pypi.org/project/lammps2openmm/0.1.0/):

```bash
python -m pip install lammps2openmm
lammps2openmm --version
```

Include the `validation` extra to install OpenMM for the energy checks:

```bash
python -m pip install 'lammps2openmm[validation]'
```

To install from source and obtain the tutorial input files:

```bash
git clone https://github.com/askforarun/LAMMPS2OpenMM.git
cd LAMMPS2OpenMM
python -m pip install '.[validation]'
```

For conversion only, omit the extra: `python -m pip install .`.
The tutorial commands below use files from the repository root, including
when the converter itself was installed from PyPI.

The GitHub source prepares version 0.1.1 using only the `lammps2openmm`
package and command. PyPI currently hosts version 0.1.0; the namespace cleanup
will be included in the next upload.

Validation additionally requires a LAMMPS executable with the `fourier`
dihedral style and long-range electrostatics available. Select its name or
path with `--lmp`. Conversion alone does not require a LAMMPS executable.

### 2. Inspect the example

![XY projection of the synthetic mixture, showing four chains and a bond crossing the periodic X boundary.](docs/images/binary_mixture.svg)

The [LAMMPS data file](examples/binary_mixture.data) contains 16 atoms in
four separate four-atom chains. ALK and ETH are illustrative residue labels,
not chemical identifications. The first ALK chain crosses the X boundary of
a 40 Å cubic box. This is a finite molecule crossing a boundary, rather than
a periodically percolating network.

Open the [PDB structure](examples/binary_mixture.pdb) in a molecular viewer
for a 3D view. It includes 16 atoms, 12 bonds, and the box; the crossing chain
is unwrapped to appear intact. Use the original `.data` file for conversion.

### 3. Describe residues and convert

A residue block is `ATOMS:NAME:COUNT`. It describes consecutive atoms in
**ascending atom-ID order**:

| Argument | Meaning | Source atom IDs |
| --- | --- | --- |
| `--residue-block 4:ALK:3` | Three residues named ALK, each with four atoms | 1–4, 5–8, 9–12 |
| `--residue-block 4:ETH:1` | One residue named ETH, with four atoms | 13–16 |

```bash
lammps2openmm convert examples/binary_mixture.data \
  --residue-block 4:ALK:3 --residue-block 4:ETH:1 \
  --out scratchpad/binary_amber
```

The output directory must be new. The command prints a JSON manifest and
writes:

| File | Contents |
| --- | --- |
| `scratchpad/binary_amber/epoxy.prmtop` | AMBER topology, charges, and force-field parameters |
| `scratchpad/binary_amber/epoxy.inpcrd` | Coordinates and periodic box |
| `scratchpad/binary_amber/conversion.json` | Input/output checksums, residue blocks, atom count, and source net charge |

The `epoxy` filenames are fixed output names for all systems, including
this mixture and the polymer example.

### 4. Compare energies

```bash
lammps2openmm validate examples/binary_mixture.data \
  --amber scratchpad/binary_amber \
  --out scratchpad/binary_energy --lmp lmp --kspace ewald
```

Look for `"comparison_passed": true` in the printed report or in
`scratchpad/binary_energy/energy_report.json`. A failed comparison gives a
nonzero CLI exit status, and `failures` lists the reasons. The report includes
energies by component and the OpenMM-minus-LAMMPS differences in kcal/mol.

The data file does not record the mixing rule or 1–4 scaling, so by default
the validator assumes arithmetic mixing and AMBER scaling. **Pass the settings
from your own LAMMPS input to check them**, for example
`--mix arithmetic --special-bonds amber`. LAMMPS pair styles used here default
to geometric mixing when the input has no `pair_modify mix` command.

Use `--kspace ewald` for this small fixture: default PPPM produced a larger
energy difference on the 16-atom system. The default OpenMM platform is CPU;
select another installed platform with `--platform`.

### 5. Read the converted files in OpenMM

This creates an unconstrained periodic system and evaluates its energy.
The explicit periodic settings on bonded forces and 1–4 exceptions are
needed for percolating systems and match the validator's treatment.

```python
import openmm as mm
from openmm import app, unit

coordinates = app.AmberInpcrdFile("scratchpad/binary_amber/epoxy.inpcrd")
topology = app.AmberPrmtopFile(
    "scratchpad/binary_amber/epoxy.prmtop",
    periodicBoxVectors=coordinates.boxVectors,
)
system = topology.createSystem(
    nonbondedMethod=app.PME,
    nonbondedCutoff=1.0 * unit.nanometer,
    ewaldErrorTolerance=1e-6,
    constraints=None,
    rigidWater=False,
    removeCMMotion=False,
)
for force in system.getForces():
    if isinstance(force, mm.NonbondedForce):
        force.setExceptionsUsePeriodicBoundaryConditions(True)
        force.setUseDispersionCorrection(True)
    elif isinstance(force, (
        mm.HarmonicBondForce, mm.HarmonicAngleForce, mm.PeriodicTorsionForce
    )):
        force.setUsesPeriodicBoundaryConditions(True)

integrator = mm.VerletIntegrator(1.0 * unit.femtosecond)
simulation = app.Simulation(topology.topology, system, integrator)
simulation.context.setPositions(coordinates.positions)
print(simulation.context.getState(getEnergy=True).getPotentialEnergy())
```

This is a single-point setup. Choose equilibration, temperature control,
time step, and pressure coupling for your physical model before production
dynamics; NPT pressure-coupling validation is not included here.

## Input requirements

A periodically percolating system contains a bonded cycle that returns to a
periodic image of its starting atom. No choice of a single image for
each atom can make all its bonded edges short at once. That is why the
OpenMM validator enables periodic geometry for bonds, angles, torsions,
and 1–4 exceptions. The portable mixture fixture exercises an ordinary
boundary-crossing molecule. The PVA–glutaraldehyde
case exercises genuine network winding: glutaraldehyde
crosslinks join the polymer strands into a connected covalent network.

| Input | How the tool uses it |
| --- | --- |
| LAMMPS `write_data` snapshot | Reads atom IDs, types, charges, coordinates, box bounds, bonded connectivity, and embedded coefficients. |
| Residue blocks | Assigns residue names and boundaries in source atom-ID order. A block gives the atoms per residue, its name, and its copy count. |
| AMBER output | Writes `epoxy.prmtop`, `epoxy.inpcrd`, and `conversion.json` with checksums, residue blocks, and source net charge. The coordinate file carries positions and box vectors. |

The input uses LAMMPS `real` units, `atom_style full`, an orthorhombic
periodic box, harmonic bonds and angles, Fourier proper torsions,
arithmetic Lennard-Jones mixing, and uniform AMBER or native GLYCAM 1–4 scaling.
Select the existing convention with `--one-four-scaling amber` (default) or
`--one-four-scaling glycam`; this does not assign a new force field. The tool reuses the
bundled LAMMPS parameter translator and ParmEd's AMBER writer. The topology
comes from the full snapshot's bond graph, including bonds between residue
blocks. Supported files contain embedded coefficients. A complete `PairIJ Coeffs`
table is accepted only when every cross pair agrees with arithmetic sigma and
geometric epsilon mixing. Pair overrides, per-type cutoffs, impropers, nonzero
tilt factors and charged systems are rejected. Redundant zero tilt factors and
comments on orthogonal box bounds are accepted. Mixed GLYCAM–GAFF2 1–4 scaling
and hybrid pair styles are outside this route's scope.

Bonded sections are optional: a snapshot without dihedrals, for example,
converts normally. Elements are inferred from atomic masses. If a mass does
not identify the element, as with repartitioned hydrogens or united atoms,
name it with `--element TYPE:SYMBOL` (repeatable), or
`convert(..., elements={TYPE: "SYMBOL"})`.

### Required LAMMPS data-file format

Supply a LAMMPS **data file**, such as one produced by `write_data`, rather
than a trajectory dump or an input script. Use `units real` (Å for lengths,
kcal/mol for energies) and `atom_style full`. The file must contain atom
and interaction counts, orthorhombic box bounds, `Masses`, `Atoms`, and
the bonded connectivity and embedded coefficient sections needed by the
model: `Pair Coeffs` (or a supported complete `PairIJ Coeffs` table),
`Bond Coeffs`, `Angle Coeffs`, `Dihedral Coeffs`,
`Bonds`, `Angles`, and `Dihedrals` where applicable. The force-field
restrictions above still apply; units are a convention supplied by the
LAMMPS setup, not inferred from the data file.

Each `Atoms # full` record has this layout:

```text
atom-ID molecule-ID atom-type charge x y z [nx ny nz]
```

The optional `nx ny nz` values are integer periodic image flags. Bond
records use `bond-ID bond-type atom-ID-1 atom-ID-2`; angles and dihedrals
similarly reference three and four atom IDs. See the complete
[16-atom example](examples/binary_mixture.data) for the section layout.

**Shuffled atom lines are supported.** The converter sorts atoms by numeric
atom ID, and connectivity uses atom IDs rather than line positions. AMBER
atom order therefore follows ascending source atom IDs. IDs must be unique
and consecutive from `1` to `N`; gaps, duplicates, or a different starting
ID cause conversion to fail.

Residue blocks also follow ascending atom-ID order, not the order of lines
in the file or the LAMMPS molecule IDs. If atoms from different intended
residues are interleaved in ID order, the converter does not automatically
regroup them. Supply blocks that describe that order, or renumber the
source atoms and update all connectivity references consistently before
conversion. A block specification with the correct total atom count alone
does not guarantee correct residue labels.

### Repeated molecules and mixtures

Use one block per contiguous run of identical residue size and name. For
example, `4:ALK:3` makes three distinct four-atom residues from atom IDs
1–12. The next block `4:ETH:1` assigns IDs 13–16 to a fourth residue.
Split blocks if a species appears in separate runs in the atom-ID order.
The residue labels do not define molecular connectivity. In a cured
network, hundreds of residues can belong to one covalent component.

The converter reads and translates the existing topology once. You give
each repeated run once, and AMBER parameter tables reuse matching types
while the topology retains atom and interaction records for every copy.
Conversion time and file size still grow with the number of atoms and
interactions.

### Charge guards

The converter requires finite charges and an absolute source net charge of
at most `1e-5 e`. This tolerance allows the small cumulative residuals in
the cured LAMMPS snapshots. It does not redistribute charge or round the
source charges to the precision of the intermediate topology. It copies
the original charges back into the AMBER structure before writing.
Residues can have nonzero net charges, especially across a crosslink.
Validation checks each charge after OpenMM reads the `.prmtop` and
reports the largest absolute error and the net-charge change. The allowed
net-charge change includes the rounding of the `.prmtop` format, which adds
up over many atoms with equal charges.

## Python API usage

The Python API accepts path strings or `Path` objects. Each block is a
tuple of `(atoms_per_residue, name, count)`. Both functions return
dictionaries. Input or engine errors raise exceptions, and an energy
comparison outside tolerance returns `comparison_passed=False`.

```python
from pathlib import Path
from lammps2openmm import convert, validate

snapshot = Path("examples/binary_mixture.data")
bundle = Path("scratchpad/binary_api_amber")
blocks = [(4, "ALK", 3), (4, "ETH", 1)]

manifest = convert(snapshot, bundle, blocks)
print(manifest["atoms"], manifest["source_net_charge_e"])

report = validate(
    snapshot, bundle, "scratchpad/binary_api_energy",
    lmp="lmp", kspace="ewald",
)
print(report["openmm_minus_lammps_kcal_per_mol"])
assert report["comparison_passed"]
```

Use the same calls for a Signac job with its LAMMPS data file and residue
blocks. The converted `.prmtop` and `.inpcrd` files can also be read
independently by OpenMM. When building a periodic network directly from
these files, enable periodic bonded forces and periodic 1–4 exceptions
before evaluating it.

## Case studies

| Case | Atoms | Residue blocks in atom-ID order | What it exercises |
| --- | ---: | --- | --- |
| **Poly(vinyl alcohol) crosslinked with glutaraldehyde** | 347,550 | `150:PVA:2100`, `31:GLU:1050` | Polymer strands joined by covalent crosslinks into a single network containing every atom, with independent periodic winding along X, Y, and Z. |
| Synthetic binary mixture | 16 | `4:ALK:3`, `4:ETH:1` | Three copies of one species, a second species, mixed nonbonded interactions, and one molecule crossing the box boundary. This is a portable fixture with illustrative parameters. |
| **Finite-chain cellulose Iβ crystal slab** | 3,078 | `171:CEL:18` | Eighteen capped chains built directly with CelluloseForge, native GLYCAM 1–4 scaling, and an independent AMBER reference. |

### Finite-chain cellulose Iβ crystal slab

![Actual finite-chain cellulose Iβ fixture, with carbon in slate and oxygen in red; hydrogens omitted.](examples/cellulose_ibeta_finite/structure.png)

This unmodified (110) slab has three layers, six chains per layer and eight
glucose units per chain. Its 18 finite chains have winding rank zero. Run the
[cellulose tutorial](examples/cellulose_ibeta_finite/README.md) to convert the
supplied cellulose LAMMPS data file (prepared from CelluloseForge 1.2.0
commit `652ff761` with equivalent Fourier torsions), preserve
native GLYCAM scaling with `--one-four-scaling glycam`, and validate with
`--special-bonds 'lj/coul 0 0 1' --no-lj-tail`.

The total OpenMM-minus-LAMMPS energy difference is **−0.05561861 kcal/mol**,
and the maximum force-component difference is **0.00134575 kcal/mol/Å**.
Within OpenMM, the converted topology differs from the independent Forge
GLYCAM AMBER reference by **+0.00010516 kcal/mol**. Native AMBER `sander` gives
**+0.0001 kcal/mol** from its printed components (rounding bound **0.0007 kcal/mol**).
The raw Forge and prepared Fourier inputs give identical LAMMPS energies and forces.
The [recorded results](docs/validation/cellulose_ibeta.json) distinguish these
comparisons and their settings. These measurements describe the supplied
finite-chain crystal slab.

### Poly(vinyl alcohol)–glutaraldehyde percolating network

<img src="docs/images/pva_glutaraldehyde_junction.png" alt="Atom-labelled idealized glutaraldehyde-based junction connecting poly(vinyl alcohol) strand segments; oxygen atoms are pink." width="720">

*Chemical illustration from the companion [Macromolecules manuscript](#citation)
(`manuscript/crosslinked_struct_with_names.png`). It shows an idealized
junction motif, not the full simulation snapshot. Oxygen atoms are pink;
carbon and hydrogen atoms are labelled.*

Poly(vinyl alcohol) (PVA) forms the polymer strands, and glutaraldehyde
supplies the junctions that join them (residue name `GLU` in the files). The manuscript uses an
idealized tetrafunctional glutaraldehyde-based junction connecting four PVA strands;
it is a topological surrogate, rather than an atom-for-atom representation
of the full PVA–glutaraldehyde acetalization chemistry. In this model, the
crosslinked strands form one covalent network that connects to its own
periodic images in all three box directions. The selected simulation
is replica 1 of the model with 21 repeat units per PVA strand.

Use the existing `data.anisocompression_lammps` snapshot from
`hydrogel_simulation/workspace/90a60f1bf1d090ebe85d2fc4030c00c7/`.
Analysis of the exact compressed snapshot found 350,700 bonds and one
connected component containing all 347,550 atoms, with winding rank
three in XYZ. The 2,100 PVA strands each have 150 atoms and the 1,050
glutaraldehyde junctions each have 31 atoms.

The converted network passed validation; see the
[reference results](#reference-results). **Request 16 GB of memory.**
Conversion peaked at about 7.0 GB and took 4.4 minutes; validation peaked at
about 7.3 GB and took 2 minutes. The commands below reproduce both steps.

Run from the LAMMPS2OpenMM repository root and set `HYDROGEL_REPO` to the
hydrogel checkout. Use a new output directory for each run.

```bash
export HYDROGEL_REPO=/path/to/hydrogel_simulation
snapshot="$HYDROGEL_REPO/workspace/90a60f1bf1d090ebe85d2fc4030c00c7/data.anisocompression_lammps"
python -m lammps2openmm.percolation "$snapshot"
lammps2openmm convert "$snapshot" \
  --residue-block 150:PVA:2100 --residue-block 31:GLU:1050 \
  --out scratchpad/pva_glutaraldehyde_cli_amber
lammps2openmm validate "$snapshot" --amber scratchpad/pva_glutaraldehyde_cli_amber \
  --out scratchpad/pva_glutaraldehyde_cli_energy --lmp lmp \
  --mix arithmetic --special-bonds amber
```

The equivalent Python API uses the same snapshot and residue blocks.

```python
import os
from pathlib import Path
from lammps2openmm import convert, validate

snapshot = (
    Path(os.environ["HYDROGEL_REPO"])
    / "workspace/90a60f1bf1d090ebe85d2fc4030c00c7/data.anisocompression_lammps"
)
bundle = Path("scratchpad/pva_glutaraldehyde_api_amber")
convert(snapshot, bundle, [(150, "PVA", 2100), (31, "GLU", 1050)])
report = validate(
    snapshot, bundle, "scratchpad/pva_glutaraldehyde_api_energy", lmp="lmp",
    mix="arithmetic", special_bonds="amber",
)
print(report["openmm_minus_lammps_kcal_per_mol"])
assert report["comparison_passed"]
```

## Energy validation

Validation checks the snapshot and bundle hashes before comparing LAMMPS
`run 0` (PPPM) with OpenMM's native AMBER reader (PME). Both use a 10 Å
cutoff, matching LJ tail settings, and the unconstrained potential. LJ tail
corrections are enabled by default; use `--no-lj-tail` (Python `lj_tail=False`)
when the source model has none, as in the cellulose example. OpenMM
explicitly applies periodic boundaries to the bonded and 1–4 terms.
The LAMMPS check uses analytic real-space Coulomb evaluation (`table 0`).
The small fixture uses direct Ewald in LAMMPS at a requested tolerance
of `1e-8`. The default PPPM settings produced a larger energy difference
on this 16-atom system.

It also checks, independently of system size:

- **Terms.** Every bond, angle, and torsion read by OpenMM must match the
  snapshot's atoms and parameters, so one missing torsion fails.
- **Forces.** No force component may differ by more than 0.05 kcal/mol/Å.
- **Nonbonded parameters.** Per-atom LJ parameters and masses, and active 1–4
  parameters, are compared to the source and selected uniform scaling convention.
- **Settings.** `--mix` and `--special-bonds` are applied in LAMMPS. A mixing
  rule that gives different parameters from arithmetic mixing fails.
  `lammps_settings_source` is `assumed` when you supply neither.

The report records bond, angle, torsion, nonbonded, and total energies in
kcal/mol, the OpenMM-minus-LAMMPS differences, per-atom acceptance limits,
charge errors, term counts, force errors, and engine versions. The command
exits nonzero if any check fails. These checks cover a single snapshot; NPT
pressure-coupling validation is separate work.

### AMBER engine check

On 15 December 2026, the 16-atom mixture was evaluated using the
AmberTools 25 `sander` Python API (`pme_input()` defaults with a 10 Å
cutoff, unconstrained). The original converted topology was used, with
40 Å added to the X coordinates of atoms 2–4 using the source image flags
to make the first molecule whole. Atom order and connectivity were unchanged.

| Energy (kcal/mol) | AMBER `sander` | OpenMM |
| --- | ---: | ---: |
| Bond | 7.92526086 | 7.92526086 |
| Angle | 10.02218262 | 10.02218262 |
| Torsion | 2.49419175 | 2.49419175 |
| Total potential | 31.50884602 | 31.50966706 |

The total difference, AMBER minus OpenMM, was **−0.00082104 kcal/mol**,
within the existing pilot energy limits for 16 atoms. The LAMMPS–OpenMM
comparison also passed. Sander defaults were retained apart from the
cutoff; this is a tolerance-based check, without claiming identical
reciprocal-space or dispersion settings. The
[machine-readable results](docs/validation/amber_mixture.json) record
component differences, settings, and limits.

**AMBER coordinate limitation:** a control using the original wrapped
coordinates gave a bond energy of 412,288 kcal/mol and a nonfinite total
energy in `sander`. Ordinary boundary-crossing molecules must be made
whole for this AMBER setup. A genuinely percolating network cannot be
made whole by selecting one periodic image per atom. This check therefore
does not establish AMBER engine support for percolating networks or bonded
crystals. Use the explicit periodic bonded-force settings in the OpenMM
tutorial for those systems. AMBER forces and dynamics were not validated.

### Reference results

The synthetic binary mixture passed using LAMMPS 2 Aug 2023 (Update 3),
ParmEd 4.3.1, and OpenMM 8.6.1.dev-b399af4 on CPU. Its
OpenMM-minus-LAMMPS total potential energy was **+0.00009465 kcal/mol**,
and the maximum per-atom charge error was **2.78 × 10⁻¹⁷ e**.

The PVA–glutaraldehyde network passed with arithmetic mixing and AMBER 1–4
scaling, using LAMMPS 22 Jul 2025 (Update 4) with PPPM, ParmEd 4.3.1, and
OpenMM 8.6.1.dev-b399af4 on CPU. All 350,700 bonds, 659,400 angles, and
1,320,900 torsion terms matched the snapshot.

| Energy (kcal/mol) | LAMMPS | OpenMM | OpenMM − LAMMPS | Allowed difference |
| --- | ---: | ---: | ---: | ---: |
| Bond | 229,928.237 | 229,928.236 | −0.0006 | 3.5 |
| Angle | 336,332.369 | 336,332.369 | −0.0008 | 3.5 |
| Torsion | 182,786.892 | 182,786.878 | −0.0145 | 3.5 |
| Nonbonded | −860,287.937 | −860,287.408 | +0.5295 | 34.8 |
| **Total potential** | **−111,240.439** | **−111,239.925** | **+0.5135** | 34.8 |

The largest difference in any force component was 0.0039 kcal/mol/Å (limit
0.05), and the RMS difference was 0.0002 kcal/mol/Å. The largest per-atom
charge error was 2.2 × 10⁻⁹ e, and the net charge changed by 1.0 × 10⁻⁴ e
through `.prmtop` rounding. These results cover one snapshot in OpenMM, not
dynamics or the AMBER engine.

## Troubleshooting

- **Residue count mismatch.** Check that the sum of `ATOMS × COUNT` over
  the supplied blocks equals the number of atoms. Check the atom-ID order
  independently, since a block layout with the right total can still label
  residues incorrectly.
- **Snapshot or bundle checksum mismatch.** Validate with the original
  snapshot used for conversion. Convert into a new output directory if
  any inputs changed.
- **Element error.** Name the atom type with `--element TYPE:SYMBOL`.
- **Validation failure.** Read `failures` in `energy_report.json`, and check
  that `--mix` and `--special-bonds` match your LAMMPS input.
- **Charge error.** Check the charges in the source snapshot and verify
  that the file includes all components. Use a neutral reference model
  within the supported tolerance.
- **LAMMPS executable error.** Use `--lmp` to select the executable.
  The validation directory contains `lammps.stdout` for engine failures.

## Citation

The PVA–glutaraldehyde network used here comes from the following work. Please
cite it if you use that system or its simulation protocol:

> Sridhar, A. S. Crosslink-Density Effects in Hydroxyl-Rich Networks: A
> Controlled-Topology Study of Dry Poly(vinyl alcohol)–Glutaraldehyde.
> *Macromolecules*, 2026. Published online 9 December 2026.
> DOI: [10.1021/acs.macromol.6c02082](https://doi.org/10.1021/acs.macromol.6c02082).

```bibtex
@article{Sridhar2026PVAGlutaraldehyde,
  author = {Sridhar, Arun Srikanth},
  title  = {Crosslink-Density Effects in Hydroxyl-Rich Networks: A
            Controlled-Topology Study of Dry Poly(vinyl alcohol)--Glutaraldehyde},
  journal = {Macromolecules},
  doi     = {10.1021/acs.macromol.6c02082},
  note    = {Published online 9 December 2026},
  year   = {2026}
}
```

## Author

Arun Srikanth Sridhar, Postdoctoral Research Associate, Institute for Sustainable
Building Design, School of Energy, Geoscience, Infrastructure and Society,
Heriot-Watt University. [Research profile](https://researchportal.hw.ac.uk/en/persons/arun-sridhar/).
