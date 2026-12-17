# Ag/SiO2 nanoparticle FEM mesh

`mesh_nanoparticle.py` creates a conforming tetrahedral Gmsh mesh containing an
Ag core, an optional silica shell, a dielectric background, and a spherical PML.
All geometric dimensions in the mesh are in **nanometres**.

Install the Gmsh Python package in the environment used to generate meshes:

```bash
python -m pip install gmsh
```

Generate a 30 nm Ag core with a 10 nm silica shell in water at a 500 nm vacuum
wavelength:

```bash
python mesh_nanoparticle.py \
  --core-diameter 30 \
  --shell-thickness 10 \
  --medium water \
  --wavelength 500 \
  --output mesh/ag30_sio2_10_water.msh
```

For an uncoated Ag particle, set `--shell-thickness 0`. Use `--help` to see the
mesh-size and domain-size controls.

The generator can also be called directly from project code:

```python
from mesh_nanoparticle import MeshConfig, generate_mesh

tags = generate_mesh(
    "mesh/ag30_sio2_10_water.msh",
    MeshConfig(
        core_diameter=30.0,
        shell_thickness=10.0,
        wavelength=500.0,
        medium_index=1.333,
        interface_size=1.25,
        geometry_order=2,
    ),
)
```

The stable volume tags are:

| Tag | Physical name |
|---:|---|
| 1 | `ag_core` |
| 2 | `silica_shell` (when present) |
| 3 | `medium` |
| 4 | `pml` |

The surface tags are 11–15 and are named in the `.msh` file. Import with the
current DOLFINx API using `dolfinx.io.gmsh.read_from_msh` or
`dolfinx.io.gmsh.model_to_mesh`.

Because one coordinate unit is 1 nm, use the dimensionless vacuum wavenumber

```python
k0 = 2 * numpy.pi / wavelength_nm
```

in the scaled Maxwell curl-curl equation. The Nedelec field order is chosen in
FEniCSx; `--geometry-order` controls only the curved mesh geometry order.
