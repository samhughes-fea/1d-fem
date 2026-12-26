# Shared example code

Modules more than one example uses. Nothing here runs on its own.

- `thin_walled_jobs.py` writes the 1d-fem job files of a cantilever (`grid.txt`,
  `element.txt`, `laminate.txt`, `section_geometry.txt`, `element_section.txt`, loads and
  supports), runs it with `process_job`, and reads back `U_global.csv` and
  `wall_stresses.csv`. It also has `bredt_multicell`, the classical multi-cell Bredt-Batho
  torsion solution used as an independent check. Examples 01 to 07 and several tests use
  it; it is the quickest way to see each job file's format. Method:
  [R17](../../docs/r/R17_thin_walled_stress_recovery.md).
- `private_data.py` finds a reference design in the blade database by
  its catalogue key: `catalogue_input("iea15", "precomp_sections")` reads the database's
  `catalogue.yaml` and returns the file it lists for that blade. The database is not in
  this public repository: clone it to `private_data/` at the repository root (git-ignored)
  or set `PRIVATE_DATA_DIR`. Without it the blade example, the section validation and their
  tests are skipped. What they compute from the database is git-ignored, never committed
  (guidelines decision G-0026).
- `iea15mw_stations.py`: stations of the IEA Wind 15 MW blade (catalogue key `iea15`) as
  implicit-geometry-kernel sections (`geometry`), with their wall laminates (`laminates`)
  and ply materials (`ply_materials`), read from the database's PreComp sections file. The
  examples use the root (r = 4.0 m, chord 5.20 m), maximum chord (r = 28.2 m, 5.77 m) and
  70 % span (r = 84.7 m, 3.27 m) stations. The module docstring states the idealisation
  every model shares: one skin layup all round, carbon caps between the webs, sandwich
  webs, no trailing-edge reinforcement. Used by
  [example 11](../blade/11_blade_section_2d/README.md) and `validation/iea15mw_sections`.

The geometry functions need implicit-geometry-kernel and pyyaml
(`pip install -r requirements/geometry.txt`, Python 3.11 or later).

The stations still come from the database's derived PreComp file, with the layups bound to
walls in `iea15mw_stations.py`. The suite's rule is that a reference design is built from
the database's windIO file through the geometry kernel and plybook; that step waits for
plybook's windIO ply book ([#169](https://github.com/samhughes-fea/1d-fem/issues/169)).
- `strip_cantilever.py`: the slender aluminium cantilever of the linear dynamics examples
  ([24](../dynamics/24_harmonic_response/README.md), [25](../dynamics/25_linear_transient/README.md)):
  the job writer (lag plane held at every node, unit tip force; the caller gives
  `simulation_settings.txt`), `run_job`, and the exact flap frequencies, tip participation
  `4/(ρAL)` and Rayleigh damping ratios used by their exact references.
- `windio_blade.py`: a blade from its windIO file through the suite's chain. `blade(windio)`
  lofts it with implicit-geometry-kernel and returns the document, the geometry, the windIO layers as
  layer extents and plybook's ply book; `binder(book)` gives `blade_beam_job` its
  `laminate_for` and `layers_for(geo, extents)` its `layers_for` (each cut's layers from the
  kernel's section jet), which together stack each wall segment's layers into its laminate.
  Used by [example 29](../blade/29_iea15_blade_beam/README.md) and
  [example 30](../blade/30_iea15_blade_ply_failure/README.md); it needs
  `requirements/geometry.txt` (the kernel and plybook).
