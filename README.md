# stl-vermesser

Measure an existing STL completely, so you can rebuild it exactly in CAD — then verify that your
rebuild actually matches.

Most STL tools show you a bounding box. This one hands you the numbers you need to model the part
again: plane outlines split into straight edges and arcs, hole diameters and axes, wall
thicknesses, Z-steps, symmetry — and then diffs your rebuild against the original in millimetres.

*(Deutsche Fassung: [README.de.md](README.de.md))*

## Install

```
pip install -r requirements.txt
```

Needs Python 3.9+, `trimesh` and `numpy`. OpenSCAD on PATH is optional and only used to render the
generated scaffold back to STL.

## Use

```
python vermesser.py mess part.stl
python vermesser.py diff original.stl rebuild.stl
```

On Windows you can drag an STL onto `vermessen.bat`. That measures the part, renders the scaffold
back to STL and immediately diffs it against the original.

## Output

| File | Contents |
|---|---|
| `<name>_MESSBERICHT.md` | readable report: dimensions, thicknesses, holes, edges, radii, symmetry |
| `<name>_MASSE.json` | the same numbers, machine readable |
| `<name>_GERUEST.scad` | OpenSCAD starting point: real cross sections stacked along the best axis |
| `<name>_SKIZZE.png` | dimensioned top and side view with Z levels |
| `<name>_NACHBAU.stl` | the rendered scaffold, checked against the original |

## What it detects

- Outer dimensions, volume, surface area, centre of mass, watertightness
- Planes with exact outlines, decomposed into straight segments and circular arcs (radius + angle)
- Thicknesses from parallel face pairs, and Z-steps
- Holes, bosses and radii: diameter, axis, centre, depth, inside/outside, arc coverage, roundness
- Wall thickness by ray casting: most common value, median, thinnest spot
- Symmetry against the three principal planes
- An honest percentage of surface area that is *not* explainable as plane or cylinder — that part
  is freeform and has to be rebuilt by hand

## The point: `diff`

```
python vermesser.py diff original.stl rebuild.stl
```

Samples 2 x 40,000 points in both directions and reports how far the parts drift apart, including
coordinates of the worst spots. Below 0.02 mm counts as identical. Keep refining until the verdict
reads PERFEKT.

## Limits

- Spheres, cones and freeform surfaces are not recognised as features, only reported as remainder
- The SCAD scaffold builds the part from stacked cross sections. Anything prismatic along the build
  axis lands exactly; transverse rounds come out as a staircase and are provided as a commented-out
  `cylinder()` line at the bottom
- Threads are counted as remaining surface, not measured

Verified 2026-08-30 against a reference part with known dimensions (60 x 34 x 7.5 mm, R6 corners,
2x Ø5.2, Ø3 through hole, Ø8 boss): every value hit to 0.00 mm, scaffold rebuild within 0.005 mm.

## Licence

MIT
