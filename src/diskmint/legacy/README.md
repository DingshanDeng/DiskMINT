# `diskmint/legacy/` — v1.7 module names

This folder keeps old scripts working. Each file here is a short list of re-exports with a v1.7 module name
(`disk_density.py`, `execute.py`, `modelgrid.py`, `dustopac.py`). `diskmint/__init__.py` adds this folder to
the package search path, so `import diskmint.disk_density as dd` loads `legacy/disk_density.py` under its old
name, and `dd.get_new_dust_density` is the same function as its new home
(`diskmint.density.vertical_structure.solve_vhse`).

- There is no `__init__.py` on purpose: `diskmint.legacy.*` is not an import path, and no file is loaded twice.
- Assigning to an old name (`dd.get_new_dust_density = my_version`) also replaces the function in its new home
  (`diskmint._legacy.forward_assignments`), so scripts that swap functions keep working.
- New code should import from the new modules. This folder is removed in v2.0; `pip install "diskmint<2"`
  keeps the old names, and `pip install diskmint==1.7.0` gives the exact v1.7 code.

Since v1.8 the four old modules exist only here:

| old name | now |
|---|---|
| `diskmint.disk_density` | split by topic: `grid`, `density`, `thermal`, `radmc3d_wrapper`, `chemistry`, `io`, `experimental` (old name -> new home: top of `disk_density.py`) |
| `diskmint.execute` | `diskmint.pipeline` (`runmodel` = `run_model`) |
| `diskmint.modelgrid` | `diskmint.radmc3d_wrapper._radmc3dpy` (the same module object) |
| `diskmint.dustopac` | `diskmint.dust_properties.opacity` (the same module object) |

`diskmint.model` (`Mint`, and `Parameters` re-exported from `diskmint.parameters`) and `diskmint.constants`
keep their real files.
