# Wythoff Polyhedra — {5,3} Flag Construction

A Mathematica notebook that constructs and visualizes all Wythoff-derived polyhedra from the icosahedral symmetry group **{5,3}** using **flag-based BFS traversal**. By choosing a single seed point on the Schwarz triangle, you can generate seven distinct uniform polyhedra — all from the same reflection group.

---

## How It Works

The construction follows three stages:

1. **Mirror setup** — Computes the three Coxeter reflection normals for the {5,3} group and builds the corresponding 3×3 reflection matrices `r0`, `r1`, `r2`.
2. **Group generation** — Enumerates all 120 group elements via BFS over products of the generators, forming the full icosahedral symmetry group.
3. **Polyhedron construction** — Applies each group element to a chosen seed point to produce vertices, then extracts edges (by nearest-neighbor distance) and faces (via parabolic subgroups ⟨r0,r1⟩, ⟨r1,r2⟩, ⟨r0,r2⟩).
4. **Flag enumeration** — Builds all (vertex, edge, face) incidence triples (flags) and traverses them via BFS, one reflection at a time.
5. **3D rendering** — Renders each BFS step as a `Graphics3D` frame, coloring flag triangles by face type and highlighting the current and parent flags.

---

## Seed Choices

Set `$seedChoice` at the top of the file to select which polyhedron to generate:

| Seed | Polyhedron | V | E | F |
|---|---|---|---|---|
| `"V12"` | Dodecahedron | 20 | 30 | 12 pentagons |
| `"V01"` | Icosahedron | 12 | 30 | 20 triangles |
| `"V02"` | Icosidodecahedron | 30 | 60 | 20△ + 12⬠ |
| `"V12-V01"` | Truncated Dodecahedron | 60 | 90 | 20△ + 12 decagons |
| `"V12-V02"` | Truncated Icosahedron | 60 | 90 | 12⬠ + 20 hexagons |
| `"V01-V02"` | Rhombicosidodecahedron | 60 | 120 | 20△ + 30□ + 12⬠ |
| `"interior"` | Truncated Icosidodecahedron | 120 | 180 | 30□ + 20 hex + 12 dec |

---

## Key Components

- **`coxeterNormals[p, q]`** — Computes the three mirror normals for a Coxeter group {p,q}
- **`reflectionMatrix[normal]`** — Builds a 3×3 Householder reflection matrix from a normal vector
- **`generateGroup[generators]`** — BFS-enumerates the full symmetry group from a list of generators
- **`findFacesFromSubgroup[subGenerators]`** — Extracts faces using cosets of a parabolic subgroup
- **`orderPolygon[indices]`** — Sorts face vertex indices by angular order around the face center
- **`renderStep[k]`** — Renders the k-th BFS step as a 3D `Graphics3D` scene

---

## Output

Running the notebook prints per-step stats (group order, vertex/edge/face count, Euler characteristic check, adjacency errors) and renders an animated walkthrough of the full flag complex — one frame per flag — showing how reflections `r0`, `r1`, `r2` propagate across the polyhedron.

---

## Requirements

- **Mathematica** (Wolfram Language), version 12+
- No external packages required
