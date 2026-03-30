# Wythoff Cuboctahedron Flag Construction

This project contains a Wolfram Language program that constructs and visualizes a **cuboctahedron** using a Wythoff/Coxeter approach for the symmetry group `{4,3}`.

The script in [WythoffPolyhedra_9.wl](WythoffPolyhedra_9.wl) does three main things:

1. Generates the reflection group from three mirror generators (`r0`, `r1`, `r2`).
2. Builds the cuboctahedron geometry from a seed point orbit.
3. Splits each Coxeter chamber into **two flag triangles** (square-face flag and triangle-face flag), producing:
   - 48 chambers
   - 96 total flags (`48 x 2`)

## What The Program Computes

For each group element (chamber), the code computes:

- A chamber vertex (`g . seed`)
- The neighboring vertex across the `r1` action
- The midpoint of that polyhedron edge
- Adjacent square and triangle face centers
- Two flag triangles:
  - Square flag: `(vertex, edgeMid, squareCenter)`
  - Triangle flag: `(vertex, edgeMid, triCenter)`

It also derives the global combinatorics of the cuboctahedron:

- 12 vertices
- 24 edges
- 8 triangular faces
- 6 square faces

## Visual Output

When run, the script renders and exports:

- `cuboctahedron_96flags.png`: full 3D view of all 96 flags
- A set of chamber progression frames in:
  - `~/Desktop/cuboctahedron_chambers/`
- `cuboctahedron_chambers_summary.png`: legend + sampled step-by-step grid

All outputs are written to the desktop directory (`$HomeDirectory/Desktop`) by default.

## How To Run

### Option 1: Mathematica / Wolfram Notebook

Open [WythoffPolyhedra_9.wl](WythoffPolyhedra_9.wl) in Mathematica and evaluate the script.

### Option 2: Command Line (`wolframscript`)

```bash
wolframscript -file WythoffPolyhedra_9.wl
```

## Notes

- The script prints construction diagnostics (group generation, counts, Euler check).
- Rendering uses `Graphics3D` with dark background and color-coded reflection sides (`r0`, `r1`, `r2`).
- The file currently includes a large embedded output block at the end from prior evaluation; this is not required for core computation.