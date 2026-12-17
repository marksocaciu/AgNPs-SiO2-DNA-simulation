#!/usr/bin/env python3
"""Generate a conforming Ag/(SiO2)/dielectric/PML mesh with Gmsh.

Geometry coordinates are expressed in nanometres.  When solving Maxwell's
equations, use L_ref = 1e-9 m and the dimensionless vacuum wavenumber

    k0_hat = 2*pi*L_ref / wavelength_m = 2*pi / wavelength_nm.

The generated physical volume names are ``ag_core``, ``silica_shell`` (when
enabled), ``medium`` and ``pml``.  Interface and outer-boundary surfaces are
also tagged with descriptive physical names.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from math import pi
from pathlib import Path

import gmsh


@dataclass(frozen=True)
class MeshConfig:
    """Dimensions and mesh controls, all lengths in nanometres."""

    core_diameter: float = 30.0
    shell_thickness: float = 10.0
    wavelength: float = 500.0
    medium_index: float = 1.333
    domain_clearance: float | None = None
    pml_thickness: float | None = None
    interface_size: float = 1.25
    core_size: float = 2.0
    shell_size: float | None = None
    far_size: float | None = None
    pml_size: float | None = None
    grading_distance: float | None = None
    geometry_order: int = 2

    def resolved(self) -> "ResolvedConfig":
        if self.core_diameter <= 0.0:
            raise ValueError("core_diameter must be positive")
        if self.shell_thickness < 0.0:
            raise ValueError("shell_thickness cannot be negative")
        if self.wavelength <= 0.0 or self.medium_index <= 0.0:
            raise ValueError("wavelength and medium_index must be positive")
        if self.geometry_order not in (1, 2):
            raise ValueError("geometry_order must be 1 or 2")

        core_radius = 0.5 * self.core_diameter
        particle_radius = core_radius + self.shell_thickness
        wavelength_medium = self.wavelength / self.medium_index
        domain_clearance = self.domain_clearance or 0.5 * wavelength_medium
        pml_thickness = self.pml_thickness or 0.3 * wavelength_medium
        shell_size = self.shell_size or (
            min(self.interface_size, self.shell_thickness / 4.0)
            if self.shell_thickness > 0.0
            else self.interface_size
        )
        far_size = self.far_size or wavelength_medium / 8.0
        pml_size = self.pml_size or wavelength_medium / 10.0
        grading_distance = self.grading_distance or min(
            domain_clearance, 0.25 * wavelength_medium
        )

        sizes = (self.interface_size, self.core_size, shell_size, far_size, pml_size)
        if any(value <= 0.0 for value in sizes):
            raise ValueError("all mesh sizes must be positive")
        if domain_clearance <= 0.0 or pml_thickness <= 0.0:
            raise ValueError("domain_clearance and pml_thickness must be positive")

        return ResolvedConfig(
            core_radius=core_radius,
            particle_radius=particle_radius,
            medium_radius=particle_radius + domain_clearance,
            outer_radius=particle_radius + domain_clearance + pml_thickness,
            shell_thickness=self.shell_thickness,
            wavelength_medium=wavelength_medium,
            interface_size=self.interface_size,
            core_size=self.core_size,
            shell_size=shell_size,
            far_size=far_size,
            pml_size=pml_size,
            grading_distance=grading_distance,
            geometry_order=self.geometry_order,
        )


@dataclass(frozen=True)
class ResolvedConfig:
    core_radius: float
    particle_radius: float
    medium_radius: float
    outer_radius: float
    shell_thickness: float
    wavelength_medium: float
    interface_size: float
    core_size: float
    shell_size: float
    far_size: float
    pml_size: float
    grading_distance: float
    geometry_order: int


# Stable integer tags for downstream FEniCSx code.
VOLUME_TAGS = {"ag_core": 1, "silica_shell": 2, "medium": 3, "pml": 4}
SURFACE_TAGS = {
    "ag_silica_interface": 11,
    "ag_medium_interface": 12,
    "silica_medium_interface": 13,
    "medium_pml_interface": 14,
    "outer_boundary": 15,
}


def _sphere_volume(radius: float) -> float:
    return 4.0 * pi * radius**3 / 3.0


def _classify_fragmented_volumes(cfg: ResolvedConfig) -> dict[str, int]:
    """Identify concentric Boolean fragments using their unique volumes."""

    expected = {
        "ag_core": _sphere_volume(cfg.core_radius),
        "medium": _sphere_volume(cfg.medium_radius)
        - _sphere_volume(cfg.particle_radius),
        "pml": _sphere_volume(cfg.outer_radius) - _sphere_volume(cfg.medium_radius),
    }
    if cfg.shell_thickness > 0.0:
        expected["silica_shell"] = _sphere_volume(cfg.particle_radius) - _sphere_volume(
            cfg.core_radius
        )

    available = {tag: gmsh.model.occ.getMass(3, tag) for _, tag in gmsh.model.getEntities(3)}
    result: dict[str, int] = {}
    for name, target in expected.items():
        tag = min(available, key=lambda candidate: abs(available[candidate] - target))
        relative_error = abs(available[tag] - target) / target
        if relative_error > 1.0e-7:
            raise RuntimeError(
                f"Could not identify {name}: relative volume mismatch {relative_error:.3e}"
            )
        result[name] = tag
        del available[tag]

    if available:
        raise RuntimeError(f"Unexpected fragmented volumes remain: {available}")
    return result


def _boundary_surfaces(volume_tag: int) -> set[int]:
    boundary = gmsh.model.getBoundary([(3, volume_tag)], oriented=False, recursive=False)
    return {tag for dim, tag in boundary if dim == 2}


def _add_physical_groups(volumes: dict[str, int]) -> dict[str, list[int]]:
    boundaries = {name: _boundary_surfaces(tag) for name, tag in volumes.items()}

    for name, tag in volumes.items():
        physical_tag = VOLUME_TAGS[name]
        gmsh.model.addPhysicalGroup(3, [tag], physical_tag)
        gmsh.model.setPhysicalName(3, physical_tag, name)

    interfaces: dict[str, list[int]] = {}
    if "silica_shell" in volumes:
        interfaces["ag_silica_interface"] = sorted(
            boundaries["ag_core"] & boundaries["silica_shell"]
        )
        interfaces["silica_medium_interface"] = sorted(
            boundaries["silica_shell"] & boundaries["medium"]
        )
    else:
        interfaces["ag_medium_interface"] = sorted(
            boundaries["ag_core"] & boundaries["medium"]
        )
    interfaces["medium_pml_interface"] = sorted(
        boundaries["medium"] & boundaries["pml"]
    )
    interfaces["outer_boundary"] = sorted(
        boundaries["pml"] - boundaries["medium"]
    )

    for name, surfaces in interfaces.items():
        if not surfaces:
            raise RuntimeError(f"No surfaces found for physical group {name}")
        physical_tag = SURFACE_TAGS[name]
        gmsh.model.addPhysicalGroup(2, surfaces, physical_tag)
        gmsh.model.setPhysicalName(2, physical_tag, name)
    return interfaces


def _constant_on_volumes(value: float, volume_tags: list[int], next_id: int) -> tuple[int, int]:
    constant_id = next_id
    gmsh.model.mesh.field.add("MathEval", constant_id)
    gmsh.model.mesh.field.setString(constant_id, "F", f"{value:.17g}")

    restrict_id = next_id + 1
    gmsh.model.mesh.field.add("Restrict", restrict_id)
    gmsh.model.mesh.field.setNumber(restrict_id, "InField", constant_id)
    gmsh.model.mesh.field.setNumbers(restrict_id, "VolumesList", volume_tags)
    return restrict_id, next_id + 2


def _set_mesh_fields(
    cfg: ResolvedConfig,
    volumes: dict[str, int],
    interfaces: dict[str, list[int]],
) -> None:
    field_ids: list[int] = []
    next_id = 1

    particle_interfaces = interfaces.get("ag_silica_interface", []) + interfaces.get(
        "ag_medium_interface", []
    ) + interfaces.get("silica_medium_interface", [])
    distance_id = next_id
    gmsh.model.mesh.field.add("Distance", distance_id)
    gmsh.model.mesh.field.setNumbers(distance_id, "FacesList", particle_interfaces)
    gmsh.model.mesh.field.setNumber(distance_id, "Sampling", 100)
    next_id += 1

    threshold_id = next_id
    gmsh.model.mesh.field.add("Threshold", threshold_id)
    gmsh.model.mesh.field.setNumber(threshold_id, "InField", distance_id)
    gmsh.model.mesh.field.setNumber(threshold_id, "SizeMin", cfg.interface_size)
    gmsh.model.mesh.field.setNumber(threshold_id, "SizeMax", cfg.far_size)
    gmsh.model.mesh.field.setNumber(threshold_id, "DistMin", 0.0)
    gmsh.model.mesh.field.setNumber(threshold_id, "DistMax", cfg.grading_distance)
    field_ids.append(threshold_id)
    next_id += 1

    restricted, next_id = _constant_on_volumes(
        cfg.core_size, [volumes["ag_core"]], next_id
    )
    field_ids.append(restricted)
    if "silica_shell" in volumes:
        restricted, next_id = _constant_on_volumes(
            cfg.shell_size, [volumes["silica_shell"]], next_id
        )
        field_ids.append(restricted)
    restricted, next_id = _constant_on_volumes(
        cfg.pml_size, [volumes["pml"]], next_id
    )
    field_ids.append(restricted)

    minimum_id = next_id
    gmsh.model.mesh.field.add("Min", minimum_id)
    gmsh.model.mesh.field.setNumbers(minimum_id, "FieldsList", field_ids)
    gmsh.model.mesh.field.setAsBackgroundMesh(minimum_id)

    # Make the explicit fields authoritative and prevent hidden CAD-derived sizes.
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.MeshSizeMin", min(cfg.interface_size, cfg.shell_size))
    gmsh.option.setNumber("Mesh.MeshSizeMax", max(cfg.far_size, cfg.pml_size))
    gmsh.option.setNumber("Mesh.MeshSizeFactor", 1.0)


def generate_mesh(
    output: str | Path,
    config: MeshConfig = MeshConfig(),
    *,
    model_name: str = "coated_ag_nanoparticle",
    verbose: bool = False,
) -> dict[str, dict[str, int]]:
    """Generate the mesh and return the stable physical-tag dictionaries."""

    cfg = config.resolved()
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 1 if verbose else 0)
        gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
        gmsh.model.add(model_name)

        radii = [cfg.core_radius]
        if cfg.shell_thickness > 0.0:
            radii.append(cfg.particle_radius)
        radii.extend([cfg.medium_radius, cfg.outer_radius])
        sphere_tags = [gmsh.model.occ.addSphere(0.0, 0.0, 0.0, r) for r in radii]

        gmsh.model.occ.fragment(
            [(3, sphere_tags[0])], [(3, tag) for tag in sphere_tags[1:]]
        )
        gmsh.model.occ.synchronize()

        volumes = _classify_fragmented_volumes(cfg)
        interfaces = _add_physical_groups(volumes)
        _set_mesh_fields(cfg, volumes, interfaces)

        gmsh.model.mesh.generate(3)
        if cfg.geometry_order == 2:
            gmsh.model.mesh.setOrder(2)
            gmsh.option.setNumber("Mesh.HighOrderOptimize", 1)
            gmsh.model.mesh.optimize("HighOrder")
        gmsh.write(str(output))
    finally:
        gmsh.finalize()

    return {
        "volumes": {name: VOLUME_TAGS[name] for name in volumes},
        "surfaces": {name: SURFACE_TAGS[name] for name in interfaces},
    }


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("mesh/nanoparticle.msh"))
    parser.add_argument("--core-diameter", type=float, default=30.0, metavar="NM")
    parser.add_argument("--shell-thickness", type=float, default=10.0, metavar="NM")
    parser.add_argument("--wavelength", type=float, default=500.0, metavar="NM")
    parser.add_argument("--medium", choices=("water", "ethanol"), default="water")
    parser.add_argument("--medium-index", type=float, default=None)
    parser.add_argument("--domain-clearance", type=float, default=None, metavar="NM")
    parser.add_argument("--pml-thickness", type=float, default=None, metavar="NM")
    parser.add_argument("--interface-size", type=float, default=1.25, metavar="NM")
    parser.add_argument("--core-size", type=float, default=2.0, metavar="NM")
    parser.add_argument("--shell-size", type=float, default=None, metavar="NM")
    parser.add_argument("--far-size", type=float, default=None, metavar="NM")
    parser.add_argument("--pml-size", type=float, default=None, metavar="NM")
    parser.add_argument("--grading-distance", type=float, default=None, metavar="NM")
    parser.add_argument("--geometry-order", type=int, choices=(1, 2), default=2)
    parser.add_argument("--verbose", action="store_true")
    return parser


def main() -> None:
    args = _parser().parse_args()
    default_indices = {"water": 1.333, "ethanol": 1.361}
    config = MeshConfig(
        core_diameter=args.core_diameter,
        shell_thickness=args.shell_thickness,
        wavelength=args.wavelength,
        medium_index=args.medium_index or default_indices[args.medium],
        domain_clearance=args.domain_clearance,
        pml_thickness=args.pml_thickness,
        interface_size=args.interface_size,
        core_size=args.core_size,
        shell_size=args.shell_size,
        far_size=args.far_size,
        pml_size=args.pml_size,
        grading_distance=args.grading_distance,
        geometry_order=args.geometry_order,
    )
    tags = generate_mesh(args.output, config, verbose=args.verbose)
    resolved = config.resolved()
    print(f"Wrote {args.output}")
    print(f"Particle radius: {resolved.particle_radius:g} nm")
    print(f"Medium/PML radii: {resolved.medium_radius:g}/{resolved.outer_radius:g} nm")
    print(f"Physical tags: {tags}")


if __name__ == "__main__":
    main()
