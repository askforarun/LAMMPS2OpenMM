"""Write the AMBER topology, coordinates, and conversion manifest."""

from hashlib import sha256
import json
from math import fsum
from pathlib import Path
import re
import shutil
from tempfile import TemporaryDirectory

import numpy as np
import parmed
from ._input import ONE_FOUR_SCALING, normalized_snapshot, pair_coefficients
from ._lammps_to_gro import (
    ATOMIC_NUMBERS,
    build_gromacs_itps_and_gro_from_lammps,
    iter_data_lines,
    parse_box_from_header,
    read_section,
    section_name,
)

AMBER_FILES = ("epoxy.prmtop", "epoxy.inpcrd")
NET_CHARGE_TOLERANCE = 1e-5  # elementary charges
# The data file does not record these settings, so the converter has to assume them.
ASSUMED_LAMMPS_SETTINGS = {"mix": "arithmetic", "special_bonds": "amber"}


def restore_nonbonded_parameters(structure, lines, lj14, coulomb14):
    """Avoid LJ/mass rounding in the intermediate GROMACS text, including 1-4s."""
    pairs = pair_coefficients(lines)
    masses = {int(row[0]): float(row[1]) for row in
              (line.split() for line in iter_data_lines(read_section(lines, "Masses")))}
    rows = sorted((line.split() for line in iter_data_lines(read_section(lines, "Atoms"))),
                  key=lambda row: int(row[0]))
    for atom, row in zip(structure.atoms, rows):
        atom_type = int(row[2])
        epsilon, sigma = pairs[atom_type]
        atom.atom_type.set_lj_params(epsilon, sigma * 2**(1 / 6) / 2)
        atom.mass = masses[atom_type]
    structure.adjust_types.clear()
    types = {}
    for adjustment in structure.adjusts:
        i, j = adjustment.atom1.idx, adjustment.atom2.idx
        ei, si = pairs[int(rows[i][2])]
        ej, sj = pairs[int(rows[j][2])]
        parameters = ((si + sj) / 2 * 2**(1 / 6), np.sqrt(ei * ej) * lj14, coulomb14)
        if parameters not in types:
            types[parameters] = parmed.topologyobjects.NonbondedExceptionType(
                *parameters, list=structure.adjust_types)
            structure.adjust_types.append(types[parameters])
        adjustment.type = types[parameters]
    structure.adjust_types.claim()


def read_snapshot(data):
    lines = data.decode().splitlines()
    if not lines:
        raise ValueError("The LAMMPS snapshot is empty")
    units = re.search(r"\bunits\s*=\s*(\w+)", lines[0])
    if units and units[1] != "real":
        raise ValueError("The converter requires LAMMPS real units")
    lines = normalized_snapshot(lines)

    allowed_styles = {
        "Atoms": {"full"},
        "Pair Coeffs": {"lj/cut", "lj/cut/coul/cut", "lj/cut/coul/long"},
        "Bond Coeffs": {"harmonic"},
        "Angle Coeffs": {"harmonic"},
        "Dihedral Coeffs": {"fourier"},
    }
    for line in lines[1:]:
        annotation = line.partition("#")[2]
        styles = allowed_styles.get(section_name(line))
        if styles and annotation.strip() and annotation.split()[0] not in styles:
            raise ValueError(f"Unsupported style in {line.strip()}")
    for section in ("Impropers",):
        if any(iter_data_lines(read_section(lines, section))):
            raise ValueError(f"{section} are outside the supported force-field scope")

    for line in iter_data_lines(read_section(lines, "Pair Coeffs")):
        if len(line.partition("#")[0].split()) > 3:
            raise ValueError(
                f"Per-type cutoffs are not supported in Pair Coeffs: {line!r}. "
                "Expected only: type epsilon sigma"
            )

    box = np.array([10 * length for length in parse_box_from_header(lines)] + [90] * 3)
    rows = sorted(
        (line.split() for line in iter_data_lines(read_section(lines, "Atoms"))),
        key=lambda row: int(row[0]),
    )
    positions = np.array([row[4:7] for row in rows], dtype=float)
    charges = np.array([row[3] for row in rows], dtype=float)
    if not len(rows) or not np.isfinite(positions).all() or not np.isfinite(charges).all():
        raise ValueError("Expected atoms with finite coordinates and charges")
    return positions, charges, box


def convert(data_file, output, residue_blocks, *, elements=None, one_four_scaling="amber"):
    """Write an AMBER bundle and return its manifest as a dictionary.

    Pass residue blocks as (atoms per residue, residue name, number of
    residues) in source atom-ID order. The output directory must be new.
    elements maps atom type IDs to element symbols, for types whose mass does
    not identify the element (repartitioned hydrogens or united atoms).
    one_four_scaling selects existing uniform 'amber' or native 'glycam' scaling;
    it does not assign force-field parameters.
    """
    data_file, output = Path(data_file), Path(output)
    if one_four_scaling not in ONE_FOUR_SCALING:
        raise ValueError("one_four_scaling must be 'amber' or 'glycam'")
    lj14, coulomb14 = ONE_FOUR_SCALING[one_four_scaling]
    residue_blocks = tuple(residue_blocks)
    if not residue_blocks:
        raise ValueError("Supply at least one residue block")
    for size, name, count in residue_blocks:
        if (not isinstance(size, int) or size <= 0 or not isinstance(count, int)
                or count <= 0 or not isinstance(name, str) or not name.isascii()
                or not name.isalnum() or len(name) > 4):
            raise ValueError("Residue blocks need positive integers and a 1–4 character ASCII name")
    elements = dict(elements or {})
    for atom_type, symbol in elements.items():
        if not isinstance(symbol, str) or symbol.upper() not in ATOMIC_NUMBERS:
            raise ValueError(f"Unknown element symbol for atom type {atom_type}: {symbol!r}")
    if output.exists():
        raise FileExistsError(f"Output directory already exists: {output}")
    data = data_file.read_bytes()
    positions, charges, box = read_snapshot(data)
    net_charge = fsum(charges)
    if abs(net_charge) > NET_CHARGE_TOLERANCE:
        raise ValueError(
            f"Snapshot net charge is {net_charge:.9g} e; "
            f"expected |q| <= {NET_CHARGE_TOLERANCE:g} e"
        )
    sizes, names, counts = zip(*residue_blocks)

    with TemporaryDirectory(prefix="lammps2openmm-") as temporary:
        work = Path(temporary)
        snapshot = work / "snapshot.lammps"
        snapshot.write_text("\n".join(normalized_snapshot(data.decode().splitlines())) + "\n")
        build_gromacs_itps_and_gro_from_lammps(
            str(snapshot),
            forcefield_outfile=str(work / "forcefield.itp"),
            itp_outfile=str(work / "network.itp"),
            topol_outfile=str(work / "topol.top"),
            gro_outfile=str(work / "system.gro"),
            residue_block_sizes=sizes,
            residue_block_names=names,
            residue_block_counts=counts,
            elements=elements,
            defaults=(1, 2, "yes", lj14, coulomb14),
            total_charge_tolerance=NET_CHARGE_TOLERANCE,
            write_sorted_infile_copy=False,
        )
        structure = parmed.load_file(str(work / "topol.top"))
        if len(structure.atoms) != len(positions):
            raise ValueError("The intermediate topology has a different atom count")
        if not np.allclose([atom.charge for atom in structure.atoms], charges, atol=5.1e-7, rtol=0):
            raise ValueError("Charges or atom order changed during topology export")
        for atom, charge in zip(structure.atoms, charges):
            atom.charge = charge
        restore_nonbonded_parameters(structure, data.decode().splitlines(), lj14, coulomb14)
        structure.box = box
        prmtop, inpcrd = (work / name for name in AMBER_FILES)
        parmed.amber.AmberParm.from_structure(structure).save(str(prmtop))
        restart = parmed.amber.Rst7(natom=len(positions), title="LAMMPS coordinates")
        restart.coordinates = positions
        restart.box = box
        restart.write(str(inpcrd))

        manifest = {
            "format_version": 1,
            "snapshot": data_file.name,
            "snapshot_sha256": sha256(data).hexdigest(),
            "atoms": len(positions),
            "box_angstrom": box[:3].tolist(),
            "source_net_charge_e": net_charge,
            "net_charge_tolerance_e": NET_CHARGE_TOLERANCE,
            "residue_blocks": residue_blocks,
            "elements": {str(key): symbol for key, symbol in elements.items()},
            "one_four_scaling": one_four_scaling,
            "assumed_lammps_settings": {
                "mix": "arithmetic",
                "special_bonds": "amber" if one_four_scaling == "amber" else "lj/coul 0 0 1",
            },
            "parmed_version": parmed.__version__,
            "files_sha256": {name: sha256((work / name).read_bytes()).hexdigest()
                             for name in AMBER_FILES},
        }
        output.mkdir(parents=True, exist_ok=False)
        for name in AMBER_FILES:
            shutil.copyfile(work / name, output / name)
        (output / "conversion.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest
