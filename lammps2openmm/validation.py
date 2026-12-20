"""Compare the AMBER readback with a LAMMPS single-point evaluation."""

from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ._lammps_to_gro import iter_data_lines, read_section
from ._input import ONE_FOUR_SCALING, normalized_snapshot, pair_coefficients
from .conversion import (
    AMBER_FILES,
    ASSUMED_LAMMPS_SETTINGS,
    NET_CHARGE_TOLERANCE,
    read_snapshot,
)

CUTOFF_ANGSTROM = 10.0
AMBER_CHARGE_SCALE = 18.2223
EWALD_TOLERANCE = 1e-6
LAMMPS_KSPACE_TOLERANCES = {"pppm": 1e-6, "ewald": 1e-8}
COMPONENTS = ("bond", "angle", "torsion", "nonbonded", "potential")
# Pilot acceptance limits, in kcal/mol per atom.
TOLERANCES = dict.fromkeys(COMPONENTS, 1e-5)
TOLERANCES.update(nonbonded=1e-4, potential=1e-4)
# Largest allowed difference in any force component, in kcal/mol/angstrom. Unlike
# the energy limits it does not loosen with system size. PPPM and PME differ by
# about 0.003 on the 16-atom example.
FORCE_TOLERANCE = 0.05
# Parameter columns following the atom IDs, and their absolute tolerances. The
# intermediate topology rounds parameters to six decimals in nm and kJ/mol.
TERM_TOLERANCES = {
    "bond": (1e-5, 1e-5),  # length (angstrom), k (kcal/mol/angstrom^2)
    "angle": (1e-4, 1e-5),  # angle (degrees), k (kcal/mol/rad^2)
    "torsion": (0, 1e-4, 1e-5),  # multiplicity, phase (degrees), k (kcal/mol)
}


def net_charge_limit(charges):
    """Return the net-charge change allowed after a prmtop round trip.

    A prmtop stores 18.2223 * q with eight decimals in scientific notation.
    Atoms with equal charges round the same way, so the errors add up with
    system size. Allow the largest sum that this rounding can produce.
    """
    scaled = np.abs(charges[charges != 0]) * AMBER_CHARGE_SCALE
    rounding = 0.5 * 10.0 ** (np.floor(np.log10(scaled)) - 8)
    return NET_CHARGE_TOLERANCE + math.fsum(rounding) / AMBER_CHARGE_SCALE


def _rows(section_lines):
    return [line.partition("#")[0].split() for line in iter_data_lines(section_lines)]


def source_terms(lines):
    """Read bonded terms as (atom IDs, parameters) in the LAMMPS k convention."""
    terms = {}
    for name, section, coefficients in (
        ("bond", "Bonds", "Bond Coeffs"),
        ("angle", "Angles", "Angle Coeffs"),
        ("torsion", "Dihedrals", "Dihedral Coeffs"),
    ):
        parameters = {}
        for row in _rows(read_section(lines, coefficients)):
            values = [float(value) for value in row[1:]]
            if name == "torsion":
                parameters[row[0]] = [
                    (values[i + 1], values[i + 2], values[i])
                    for i in range(1, 1 + 3 * int(values[0]), 3)
                ]
            else:
                parameters[row[0]] = [(values[1], values[0])]
        terms[name] = [
            (tuple(map(int, row[2:])), values)
            for row in _rows(read_section(lines, section))
            for values in parameters[row[1]]
        ]
    return terms


def openmm_terms(system):
    """Read the same terms back from an OpenMM system."""
    import openmm as mm
    from openmm import unit

    energy, length = unit.kilocalories_per_mole, unit.angstrom
    terms = {"bond": [], "angle": [], "torsion": []}
    # OpenMM uses k/2 for harmonic terms; LAMMPS uses k.
    for force in system.getForces():
        if isinstance(force, mm.HarmonicBondForce):
            for index in range(force.getNumBonds()):
                i, j, r0, k = force.getBondParameters(index)
                terms["bond"].append(((i + 1, j + 1), (
                    r0.value_in_unit(length), k.value_in_unit(energy / length**2) / 2)))
        elif isinstance(force, mm.HarmonicAngleForce):
            for index in range(force.getNumAngles()):
                i, j, k, theta, strength = force.getAngleParameters(index)
                terms["angle"].append(((i + 1, j + 1, k + 1), (
                    theta.value_in_unit(unit.degree),
                    strength.value_in_unit(energy / unit.radian**2) / 2)))
        elif isinstance(force, mm.PeriodicTorsionForce):
            for index in range(force.getNumTorsions()):
                i, j, k, l, multiplicity, phase, strength = force.getTorsionParameters(index)
                terms["torsion"].append(((i + 1, j + 1, k + 1, l + 1), (
                    multiplicity, phase.value_in_unit(unit.degree),
                    strength.value_in_unit(energy))))
    return terms


def compare_terms(source, converted):
    """Return term counts and a description of every kind of mismatch."""
    counts, failures = {}, []
    for name, tolerances in TERM_TOLERANCES.items():
        tables = []
        for terms in (source[name], converted[name]):
            # A term and its reverse are equivalent; terms with k = 0 have no effect.
            rows = [min(atoms, atoms[::-1]) + tuple(values)
                    for atoms, values in terms if values[-1] != 0]
            tables.append(np.array(sorted(rows), dtype=float))
        expected, found = tables
        counts[name] = {"lammps": len(expected), "openmm": len(found)}
        if expected.shape != found.shape:
            failures.append(f"{name} term count: LAMMPS {len(expected)}, OpenMM {len(found)}")
        elif len(expected):
            split = expected.shape[1] - len(tolerances)
            same = (expected[:, :split] == found[:, :split]).all(axis=1)
            same &= np.isclose(found[:, split:], expected[:, split:],
                               rtol=1e-6, atol=np.array(tolerances)).all(axis=1)
            if not same.all():
                failures.append(f"{name} atoms or parameters differ in {np.count_nonzero(~same)} terms")
    return counts, failures


def mixing_is_equivalent(lines, mix):
    """Return whether mix gives the same LJ parameters as arithmetic mixing."""
    if _rows(read_section(lines, "PairIJ Coeffs")):
        pair_coefficients(lines)
        return True  # Every cross pair is explicit; pair_modify mix is unused.
    used = {row[2] for row in _rows(read_section(lines, "Atoms"))}
    active = {(float(row[1]), float(row[2])) for row in _rows(read_section(lines, "Pair Coeffs"))
              if row[0] in used and float(row[1]) != 0}
    # All supported rules agree when the sigma values are equal.
    return mix == "arithmetic" or len({sigma for _, sigma in active}) <= 1


def compare_nonbonded(system, force, lines, charges, one_four_scaling):
    """Check LJ parameters, masses and active 1-4 parameters independently of geometry."""
    from openmm import unit

    atoms = sorted(_rows(read_section(lines, "Atoms")), key=lambda row: int(row[0]))
    lj = pair_coefficients(lines)
    masses = {int(row[0]): float(row[1]) for row in _rows(read_section(lines, "Masses"))}
    expected = np.array([lj[int(row[2])] for row in atoms])  # epsilon, sigma
    parameters = [force.getParticleParameters(i) for i in range(len(atoms))]
    epsilons = np.array([p[2].value_in_unit(unit.kilocalories_per_mole) for p in parameters])
    sigmas = np.array([p[1].value_in_unit(unit.angstrom) for p in parameters])
    # Intermediate GROMACS text has six decimals in nm and kJ/mol.
    failures = []
    if not np.allclose(epsilons, expected[:, 0], atol=2e-7, rtol=1e-6):
        failures.append("LJ epsilon parameters differ from the snapshot")
    # A=B=0 in prmtop cannot encode sigma for a zero-epsilon type. Readers may
    # return an arbitrary placeholder; sigma has no physical effect in that case.
    active_lj = (epsilons != 0) | (expected[:, 0] != 0)
    if not np.allclose(sigmas[active_lj], expected[active_lj, 1], atol=6e-6, rtol=1e-6):
        failures.append("LJ sigma parameters differ from the snapshot")
    found_mass = [system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(len(atoms))]
    if not np.allclose(found_mass, [masses[int(row[2])] for row in atoms], atol=5.1e-6, rtol=0):
        failures.append("Particle masses differ from the snapshot")
    lj14, coulomb14 = ONE_FOUR_SCALING[one_four_scaling]
    mismatches = 0
    for index in range(force.getNumExceptions()):
        i, j, q, sigma, epsilon = force.getExceptionParameters(index)
        q = q.value_in_unit(unit.elementary_charge**2)
        epsilon = epsilon.value_in_unit(unit.kilocalories_per_mole)
        if q == 0 and epsilon == 0:
            continue  # Exclusions have no active LJ or Coulomb parameter.
        expected_epsilon = np.sqrt(expected[i, 0] * expected[j, 0]) * lj14
        expected_sigma = (expected[i, 1] + expected[j, 1]) / 2
        same = np.isclose(q, charges[i] * charges[j] * coulomb14, atol=5e-8, rtol=1e-6)
        same &= np.isclose(epsilon, expected_epsilon, atol=3e-7, rtol=1e-6)
        if epsilon != 0 or expected_epsilon != 0:
            same &= np.isclose(sigma.value_in_unit(unit.angstrom), expected_sigma, atol=6e-6, rtol=1e-6)
        mismatches += not same
    if mismatches:
        failures.append(f"1-4 parameters differ in {mismatches} active exceptions")
    return failures


def openmm_energies(bundle, positions, charges, box, platform_name, *, lj_tail=True,
                    source_lines=None, one_four_scaling="amber"):
    if platform_name == "CPU":
        os.environ.setdefault("OPENMM_CPU_THREADS", "1")
    import openmm as mm
    from openmm import app, unit

    restart = app.AmberInpcrdFile(str(bundle / AMBER_FILES[1]))
    topology = app.AmberPrmtopFile(str(bundle / AMBER_FILES[0]), periodicBoxVectors=restart.boxVectors)
    xyz = restart.positions.value_in_unit(unit.angstrom)
    if not np.allclose(xyz, positions, atol=5.1e-8, rtol=0):
        raise ValueError("AMBER restart coordinates differ from the LAMMPS snapshot")
    vectors = restart.boxVectors.value_in_unit(unit.angstrom)
    if not np.allclose(vectors, np.diag(box[:3]), atol=5.1e-8, rtol=0):
        raise ValueError("AMBER restart box differs from the LAMMPS snapshot")

    system = topology.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=CUTOFF_ANGSTROM * unit.angstrom,
        ewaldErrorTolerance=EWALD_TOLERANCE,
        constraints=None,
        rigidWater=False,
        removeCMMotion=False,
    )
    if system.getNumParticles() != len(positions):
        raise ValueError("OpenMM read a different particle count")
    groups = {
        mm.HarmonicBondForce: "bond",
        mm.HarmonicAngleForce: "angle",
        mm.PeriodicTorsionForce: "torsion",
        mm.NonbondedForce: "nonbonded",
    }
    nonbonded_failures = []
    for force in system.getForces():
        name = groups.get(type(force))
        if name is None:
            raise ValueError(f"Unexpected OpenMM force {type(force).__name__}")
        force.setForceGroup(COMPONENTS.index(name))
        if name == "nonbonded":
            readback_charges = [
                force.getParticleParameters(index)[0].value_in_unit(unit.elementary_charge)
                for index in range(len(charges))
            ]
            force.setExceptionsUsePeriodicBoundaryConditions(True)
            force.setUseDispersionCorrection(lj_tail)
            if source_lines is not None:
                nonbonded_failures = compare_nonbonded(system, force, source_lines, charges,
                                                       one_four_scaling)
        else:
            # The covalent network spans the box and cannot be made whole.
            force.setUsesPeriodicBoundaryConditions(True)

    max_charge_error = float(np.max(np.abs(readback_charges - charges)))
    net_charge_error = math.fsum(readback_charges) - math.fsum(charges)
    if max_charge_error > 5e-8 or abs(net_charge_error) > net_charge_limit(charges):
        raise ValueError(
            "OpenMM charges differ from the LAMMPS snapshot: largest atom error "
            f"{max_charge_error:.3g} e, net charge error {net_charge_error:.3g} e"
        )

    integrator = mm.VerletIntegrator(0.001)
    platform = mm.Platform.getPlatformByName(platform_name)
    properties = {"Threads": "1"} if platform_name == "CPU" else {}
    context = mm.Context(system, integrator, platform, properties)
    context.setPositions(restart.positions)
    energies = {}
    for index, name in enumerate(COMPONENTS):
        mask = -1 if name == "potential" else 1 << index
        state = context.getState(getEnergy=True, groups=mask)
        energies[name] = state.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    forces = context.getState(getForces=True).getForces(asNumpy=True).value_in_unit(
        unit.kilocalories_per_mole / unit.angstrom
    )
    return (energies, forces, openmm_terms(system), mm.version.version,
            max_charge_error, net_charge_error, nonbonded_failures)


def lammps_energies(executable, output, kspace, mix, special_bonds, *, lj_tail=True):
    # The write_data snapshot has all active coefficients. Set pair_style before
    # read_data so LAMMPS reads those coefficients directly from the snapshot.
    (output / "in.energy").write_text(f"""units real
atom_style full
boundary p p p
bond_style harmonic
angle_style harmonic
dihedral_style fourier
special_bonds {special_bonds}
pair_style lj/cut/coul/long {CUTOFF_ANGSTROM}
pair_modify mix {mix} tail {'yes' if lj_tail else 'no'} table 0
read_data snapshot.lammps
kspace_style {kspace} {LAMMPS_KSPACE_TOLERANCES[kspace]}
thermo_style custom step ebond eangle edihed evdwl ecoul elong pe
thermo_modify norm no format float %.15g
run 0
print "$(ebond:%.15g) $(eangle:%.15g) $(edihed:%.15g) $(evdwl:%.15g) $(ecoul:%.15g) $(elong:%.15g) $(pe:%.15g)" file lammps_energy.txt screen no
write_dump all custom lammps_forces.txt id fx fy fz modify sort id format float %.15g
""")
    env = dict(os.environ, OMP_NUM_THREADS="1")
    with (output / "lammps.stdout").open("w") as log:
        run = subprocess.run([executable, "-in", "in.energy"], stdout=log,
                             stderr=subprocess.STDOUT, env=env, cwd=output)
    if run.returncode:
        raise RuntimeError(f"LAMMPS exited {run.returncode}. See {(output / 'lammps.stdout').resolve()}")
    bond, angle, torsion, lj, coulomb, reciprocal, potential = map(
        float, (output / "lammps_energy.txt").read_text().split()
    )
    energies = dict(zip(COMPONENTS, (bond, angle, torsion, lj + coulomb + reciprocal, potential)))
    version = re.search(r"^LAMMPS \((.+)\)", (output / "lammps.stdout").read_text(), flags=re.M)
    forces = np.loadtxt(output / "lammps_forces.txt", skiprows=9, ndmin=2)[:, 1:]
    return energies, forces, version[1] if version else None


def validate(data_file, bundle, output, *, lmp="lmp", platform="CPU", kspace="pppm",
             mix=None, special_bonds=None, lj_tail=True):
    """Compare LAMMPS and OpenMM terms, energies, and forces; return the report.

    Pass a bundle from convert() and a new output directory. Inspect
    comparison_passed and failures in the returned dictionary.

    The data file does not record the mixing rule or 1-4 scaling. Pass the
    pair_modify mix value and special_bonds arguments of your simulation to
    check them; otherwise arithmetic mixing and the conversion's 1-4 preset
    are assumed. lj_tail enables or disables dispersion corrections in both
    engines (default True).
    Input or engine errors raise exceptions.
    """
    data_file, bundle, output = Path(data_file), Path(bundle), Path(output)
    if not isinstance(lj_tail, bool):
        raise ValueError("lj_tail must be True or False")
    if kspace not in LAMMPS_KSPACE_TOLERANCES:
        raise ValueError("LAMMPS kspace must be 'pppm' or 'ewald'")
    settings = {"mix": mix, "special_bonds": special_bonds}
    given = [name for name, value in settings.items() if value is not None]
    settings = {name: ASSUMED_LAMMPS_SETTINGS[name] if value is None else value
                for name, value in settings.items()}
    if settings["mix"] not in ("arithmetic", "geometric", "sixthpower"):
        raise ValueError("mix must be 'arithmetic', 'geometric', or 'sixthpower'")
    if not re.fullmatch(r"[\w.+/-]+( +[\w.+/-]+)*", settings["special_bonds"]):
        raise ValueError("special_bonds must be plain arguments, for example 'lj/coul 0 0 0.5'")
    if output.exists():
        raise FileExistsError(f"Output directory already exists: {output}")
    executable = shutil.which(lmp)
    if executable is None:
        raise FileNotFoundError(f"LAMMPS executable not found: {lmp}")
    executable = str(Path(executable).resolve())
    manifest = json.loads((bundle / "conversion.json").read_text())
    if manifest.get("format_version") != 1:
        raise ValueError("Unsupported conversion manifest version")
    one_four_scaling = manifest.get("one_four_scaling", "amber")
    if one_four_scaling not in ONE_FOUR_SCALING:
        raise ValueError("Unknown one_four_scaling in conversion manifest")
    if special_bonds is None and one_four_scaling == "glycam":
        settings["special_bonds"] = "lj/coul 0 0 1"
    data = data_file.read_bytes()
    if sha256(data).hexdigest() != manifest["snapshot_sha256"]:
        raise ValueError("The supplied snapshot differs from the converted snapshot")
    positions, charges, box = read_snapshot(data)
    lines = normalized_snapshot(data.decode().splitlines())
    if min(box[:3]) <= 2 * CUTOFF_ANGSTROM:
        raise ValueError("Each box length must exceed twice the validation cutoff")

    # Validate copies of the exact bytes checked against the manifest.
    with TemporaryDirectory(prefix="lammps2openmm-check-") as temporary:
        work = Path(temporary)
        for name in AMBER_FILES:
            content = (bundle / name).read_bytes()
            if sha256(content).hexdigest() != manifest["files_sha256"][name]:
                raise ValueError(f"{name} differs from the converted file")
            (work / name).write_bytes(content)
        openmm, openmm_forces, terms, version, max_charge_error, net_charge_error, nonbonded_failures = (
            openmm_energies(work, positions, charges, box, platform, lj_tail=lj_tail,
                            source_lines=lines, one_four_scaling=one_four_scaling)
        )
    term_counts, failures = compare_terms(source_terms(lines), terms)
    failures.extend(nonbonded_failures)
    if not mixing_is_equivalent(data.decode().splitlines(), settings["mix"]):
        failures.append(f"the conversion assumes arithmetic mixing, not {settings['mix']}")

    output.mkdir(parents=True, exist_ok=False)
    (output / "snapshot.lammps").write_bytes(data)
    lammps, lammps_forces, lammps_version = lammps_energies(
        executable, output, kspace, settings["mix"], settings["special_bonds"], lj_tail=lj_tail
    )
    if lammps_forces.shape != openmm_forces.shape:
        raise ValueError("LAMMPS and OpenMM returned different numbers of forces")
    force_error = np.abs(openmm_forces - lammps_forces)
    if not np.isfinite(force_error).all() or not all(math.isfinite(value) for values in (lammps, openmm) for value in values.values()):
        raise ValueError("Energy or force evaluation returned nonfinite values")
    delta = {name: openmm[name] - lammps[name] for name in COMPONENTS}
    failures += [f"{name} energy differs by {delta[name]:.6g} kcal/mol" for name in COMPONENTS
                 if abs(delta[name]) / len(positions) > TOLERANCES[name]]
    max_force_error = float(force_error.max())
    if max_force_error > FORCE_TOLERANCE:
        failures.append(f"a force component differs by {max_force_error:.6g} kcal/mol/angstrom")
    report = {
        **manifest,
        "cutoff_angstrom": CUTOFF_ANGSTROM,
        "requested_ewald_tolerance": EWALD_TOLERANCE,
        "lammps_kspace": kspace,
        "lammps_kspace_tolerance": LAMMPS_KSPACE_TOLERANCES[kspace],
        "lammps_settings": settings,
        "lj_tail_correction": lj_tail,
        "lammps_coulomb_table": False,
        "lammps_settings_source": ("user" if len(given) == len(settings)
                                   else "partly assumed" if given else "assumed"),
        "openmm_version": version,
        "openmm_platform": platform,
        "max_abs_charge_error_e": max_charge_error,
        "openmm_minus_source_net_charge_e": net_charge_error,
        "lammps_version": lammps_version,
        "openmm_kcal_per_mol": openmm,
        "lammps_kcal_per_mol": lammps,
        "openmm_minus_lammps_kcal_per_mol": delta,
        "tolerance_kcal_per_mol_per_atom": TOLERANCES,
        "term_counts": term_counts,
        "max_abs_force_error_kcal_per_mol_angstrom": max_force_error,
        "rms_force_error_kcal_per_mol_angstrom": float(np.sqrt(np.mean(force_error**2))),
        "force_tolerance_kcal_per_mol_angstrom": FORCE_TOLERANCE,
        "failures": failures,
        "comparison_passed": not failures,
    }
    (output / "energy_report.json").write_text(json.dumps(report, indent=2) + "\n")
    return report
