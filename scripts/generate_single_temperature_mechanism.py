#!/usr/bin/env python3
"""Export a small Cantera gas mechanism for the fixed-mechanism ASTR build."""

from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import json
from math import log, pi, sqrt
from pathlib import Path
import tempfile

import cantera as ct
from cantera import ctml2yaml


def load_phase(source: Path, phase: str) -> ct.Solution:
    if source.suffix.lower() == ".xml":
        with tempfile.TemporaryDirectory() as directory:
            yaml_file = Path(directory) / "mechanism.yaml"
            ctml2yaml.convert(inpfile=source, outfile=yaml_file)
            return ct.Solution(str(yaml_file), phase)
    return ct.Solution(str(source), phase)


def integer_stoichiometry(coefficients: dict[str, float], species: list[str]) -> list[int]:
    values = [coefficients.get(name, 0.0) for name in species]
    integers = [int(value) for value in values]
    if values != integers or min(integers) < 0:
        raise ValueError("only nonnegative integer stoichiometry is implemented")
    return integers


def independent_elements(atoms, active):
    basis = {}
    indices = []
    for e in range(len(atoms[0])):
        row = [Fraction(atoms[s][e]) for s in active]
        for pivot, previous in basis.items():
            row = [a - row[pivot] * b for a, b in zip(row, previous)]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is not None:
            basis[pivot] = [value / row[pivot] for value in row]
            indices.append(e)
    return indices


def soret_pairs(gas):
    """C-star fits with the log(T*) shift for the pair's polar-corrected well depth."""
    transport = [species.transport for species in gas.species()]
    pairs = []
    for i, a in enumerate(transport):
        for j, b in enumerate(transport[i+1:], i+1):
            depth = sqrt(a.well_depth * b.well_depth)
            if bool(a.dipole) != bool(b.dipole):
                polar, other = (a, b) if a.dipole else (b, a)
                alpha = other.polarizability / other.diameter**3
                dipole_sq = polar.dipole**2 / (4*pi*ct.epsilon_0*polar.diameter**3*polar.well_depth)
                depth *= (1. + .25*alpha*dipole_sq*sqrt(polar.well_depth/other.well_depth))**2
            _, _, cstar = gas.get_collision_integral_polynomials(i, j)
            pairs.append([log(ct.boltzmann/depth), *cstar])
    return pairs


def extract(gas: ct.Solution) -> dict:
    if gas.thermo_model != "ideal-gas" or gas.kinetics_model != "bulk":
        raise ValueError("expected an ideal-gas bulk phase")
    if gas.transport_model != "mixture-averaged" or gas.CK_mode:
        raise ValueError("expected non-Chemkin-mode mixture-averaged transport")
    species = gas.species_names
    species_data = gas.species()
    if all(isinstance(item.thermo, ct.NasaPoly2) for item in species_data):
        thermo = dict(nasa7=[
            dict(bounds=[item.thermo.min_temp, item.thermo.max_temp],
                 coefficients=item.thermo.coeffs.tolist())
            for item in species_data
        ])
    elif all(isinstance(item.thermo, ct.Nasa9PolyMultiTempRegion) for item in species_data):
        nasa9 = []
        for item in species_data:
            fit = item.thermo.input_data
            nasa9.append(dict(bounds=list(fit["temperature-ranges"]),
                              coefficients=[list(row) for row in fit["data"]]))
        thermo = dict(nasa9=nasa9)
    else:
        raise ValueError("the fixed mechanism must use NASA7 for all species or NASA9 for all species")

    active = set()
    reactions = []
    for reaction in gas.reactions():
        third_body = reaction.third_body
        rate = reaction.rate
        troe = isinstance(rate, ct.TroeRate) and not rate.chemically_activated
        if reaction.orders or not (troe or (rate.type == "Arrhenius" and (
            third_body is None or third_body.mass_action
        ))):
            raise ValueError(f"{reaction.equation}: unsupported rate or reaction order")
        lhs = integer_stoichiometry(reaction.reactants, species)
        rhs = integer_stoichiometry(reaction.products, species)
        active.update(i for i, (left, right) in enumerate(zip(lhs, rhs)) if left != right)
        efficiencies = [] if third_body is None else [
            third_body.efficiencies.get(name, third_body.default_efficiency) for name in species
        ]
        def arrhenius(values):
            return [values.pre_exponential_factor, values.temperature_exponent, values.activation_energy]

        item = dict(equation=reaction.equation, reactants=lhs, products=rhs,
                    reversible=reaction.reversible, efficiencies=efficiencies,
                    arrhenius=arrhenius(rate.high_rate if troe else rate))
        if troe:
            low = arrhenius(rate.low_rate)
            if not efficiencies or min(efficiencies) < 0. or min(low[0], item["arrhenius"][0]) <= 0.:
                raise ValueError(f"{reaction.equation}: Troe requires positive Arrhenius factors and nonnegative efficiencies")
            coefficients = rate.falloff_coeffs.tolist()
            if len(coefficients) == 3:
                coefficients.append(0.)
            item["troe"] = dict(low=low, coefficients=coefficients)
        reactions.append(item)
    if not active:
        raise ValueError("expected a nonempty set of chemically active species")
    active = sorted(active)
    atoms = [[gas.n_atoms(i, j) for j in range(gas.n_elements)] for i in range(gas.n_species)]
    invariant_elements = independent_elements(atoms, active)
    weights = gas.molecular_weights.tolist()
    element_constraints = [[atoms[s][e] / weights[s] for s in active] for e in invariant_elements]

    return dict(
        phase=gas.name, species=species, elements=gas.element_names,
        species_atoms=atoms, molecular_weights=weights, gas_constant=ct.gas_constant,
        reference_pressure=gas.reference_pressure, temperature_bounds=[gas.min_temp, gas.max_temp],
        reactions=reactions, active_species=active,
        invariant_elements=invariant_elements, element_constraints=element_constraints,
        viscosity=[gas.get_viscosity_polynomial(i).tolist() for i in range(gas.n_species)],
        conductivity=[gas.get_thermal_conductivity_polynomial(i).tolist() for i in range(gas.n_species)],
        binary_diffusion=[gas.get_binary_diff_coeffs_polynomial(i, j).tolist()
                          for i in range(gas.n_species) for j in range(i, gas.n_species)],
        **thermo,
    )


def render_cpp(data: dict, digest: str) -> str:
    ns, nr = len(data["species"]), len(data["reactions"])
    reactions = data["reactions"]
    lines = [
        "// Generated by scripts/generate_single_temperature_mechanism.py.",
        "#pragma once", "",
        "#if defined(__CUDACC__) && defined(ASTR_SINGLE_TEMPERATURE_LOCAL_TABLES)",
        "#define ASTR_SINGLE_TEMPERATURE_TABLE static __device__ __constant__",
        "#elif defined(__CUDACC__) && !defined(ASTR_SINGLE_TEMPERATURE_DEFINE_TABLES)",
        "#define ASTR_SINGLE_TEMPERATURE_TABLE extern __device__ __constant__",
        "#elif defined(__CUDACC__)",
        "#define ASTR_SINGLE_TEMPERATURE_TABLE __device__ __constant__",
        "#else",
        "#define ASTR_SINGLE_TEMPERATURE_TABLE static constexpr",
        "#endif", "",
        "namespace astr { namespace single_temperature { namespace data {",
        f"constexpr int num_species = {ns}, num_reactions = {nr}, num_conserved = {ns + 5};",
        f'constexpr int num_active = {len(data["active_species"])};',
        f'constexpr int num_elements = {len(data["elements"])};',
        f'constexpr int num_invariants = {len(data["invariant_elements"])};',
        f'constexpr double gas_constant = {data["gas_constant"]:.17e};',
        f'constexpr double reference_pressure = {data["reference_pressure"]:.17e};',
        f'constexpr char mechanism_digest[] = "{digest}";', "",
        "// SI with kmol as the amount unit. Species indices are zero-based.",
        "// NASA9 rows: interval lower bound followed by nine coefficients." if "nasa9" in data else
        "// NASA7 row: switch temperature, seven hot and seven cold coefficients.",
        "// Binary fits: pairs i <= j, in ascending i then ascending j.",
    ]

    def array(name, values, kind="double"):
        values = list(values)
        literals = [f"{value:.17e}" if kind == "double" else str(int(value)) for value in values]
        lines.append(f"ASTR_SINGLE_TEMPERATURE_TABLE {kind} {name}[{len(values)}]")
        lines.append("#if !defined(__CUDACC__) || defined(ASTR_SINGLE_TEMPERATURE_DEFINE_TABLES) || defined(ASTR_SINGLE_TEMPERATURE_LOCAL_TABLES)")
        lines.append("= {")
        for start in range(0, len(literals), 5):
            lines.append("    " + ", ".join(literals[start:start + 5]) + ",")
        lines.extend(("}", "#endif", ";"))

    array("active_species", data["active_species"], "int")
    array("element_constraints", (v for row in data["element_constraints"] for v in row))
    array("molecular_weights", data["molecular_weights"])
    array("species_atoms", (v for row in data["species_atoms"] for v in row), "int")
    array("temperature_bounds", data["temperature_bounds"])
    if "nasa9" in data:
        lines.append("#define ASTR_SINGLE_TEMPERATURE_NASA9")
        offsets = [0]
        rows = []
        for item in data["nasa9"]:
            rows.extend([low, *coeff] for low, coeff in zip(item["bounds"], item["coefficients"]))
            offsets.append(len(rows))
        array("nasa9_offsets", offsets, "int")
        array("nasa9", (v for row in rows for v in row))
    else:
        array("nasa7", (v for item in data["nasa7"] for v in item["coefficients"]))
    for name in ("reactants", "products"):
        array(name, (v for reaction in reactions for v in reaction[name]), "int")
    array("reversible", (r["reversible"] for r in reactions), "int")
    array("has_third_body", (bool(r["efficiencies"]) for r in reactions), "int")
    array("third_body_efficiencies", (v for r in reactions for v in (r["efficiencies"] or [0.] * ns)))
    array("arrhenius", (v for reaction in reactions for v in reaction["arrhenius"]))
    troe = [reaction["troe"] for reaction in reactions if "troe" in reaction]
    if troe:
        lines.append("#define ASTR_SINGLE_TEMPERATURE_TROE")
        indices = iter(range(len(troe)))
        array("troe_index", (next(indices) if "troe" in reaction else -1 for reaction in reactions), "int")
        array("troe_low_arrhenius", (v for rate in troe for v in rate["low"]))
        array("troe_coefficients", (v for rate in troe for v in rate["coefficients"]))
    for name in ("viscosity", "conductivity", "binary_diffusion"):
        array(name, (v for row in data[name] for v in row))
    if "soret_pairs" in data:
        lines.append("#define ASTR_SINGLE_TEMPERATURE_SORET")
        lines.append(f'constexpr int soret_pair_width = {len(data["soret_pairs"][0])};')
        array("soret_pairs", (v for row in data["soret_pairs"] for v in row))
    return "\n".join(lines + ["}}}", "#undef ASTR_SINGLE_TEMPERATURE_TABLE", ""])


def render_fortran(data: dict, digest: str) -> str:
    species = data["species"]
    names = [name.replace("'", "''") for name in species]
    return "\n".join([
        "! Generated by scripts/generate_single_temperature_mechanism.py.",
        "module single_temperature_mechanism_data",
        "  implicit none",
        f"  integer, parameter :: num_species = {len(names)}, num_conserved = {len(names) + 5}",
        f'  integer, parameter :: num_reactions = {len(data["reactions"])}, num_active = {len(data["active_species"])}',
        f"  character(len=64), parameter :: mechanism_digest = &",
        f"    '{digest}'",
        f"  character(len={max(map(len, species))}), parameter :: species_names(num_species) = &",
        f"    [character(len={max(map(len, species))}) :: &",
        ", &\n".join(f"      '{name}'" for name in names) + "]",
        "end module single_temperature_mechanism_data",
        "",
    ])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mechanism", type=Path)
    parser.add_argument("--phase", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--soret", action="store_true", help="export mixture-averaged thermal diffusion data")
    args = parser.parse_args()
    gas = load_phase(args.mechanism, args.phase)
    data = extract(gas)
    if args.soret:
        data["soret_pairs"] = soret_pairs(gas)
    canonical = json.dumps(data, ensure_ascii=True, sort_keys=True, allow_nan=False, separators=(",", ":"))
    digest = hashlib.sha256(canonical.encode("ascii")).hexdigest()
    manifest = dict(mechanism_digest=digest, source_file=args.mechanism.name,
                    source_digest=hashlib.sha256(args.mechanism.read_bytes()).hexdigest(),
                    cantera_version=ct.__version__, data=data,
                    units=dict(amount="kmol", mass="kg", length="m", time="s", temperature="K", energy="J"))
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "mechanism.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="ascii")
    (args.output / "single_temperature_mechanism_data.h").write_text(render_cpp(data, digest), encoding="ascii")
    (args.output / "single_temperature_mechanism_data.F90").write_text(render_fortran(data, digest), encoding="ascii")


if __name__ == "__main__":
    main()
