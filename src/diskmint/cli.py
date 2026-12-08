"""Command line interface: ``diskmint run | grid-gen | rerun-chem | sed | cont | line``.

``diskmint run model.csv``
    Run one model from one CSV. The CSV holds the DiskMINT parameters and ``run_*`` rows that say what to
    run (VHSE, settling, chemistry, ...) and where (input / scratch / output folders, relative to the CSV).
    The run: copy the inputs (stellar spectrum, and opacities unless optool makes them) into the scratch
    folder, build the opacities with optool (``run_make_dustkappa``), run the model
    (:func:`diskmint.pipeline.run_model`), then in ``<run_output_dir>/<chemical_save_name>/``: the size
    distribution files, VHSE snapshots in ``vhse/``, optionally the chemistry inputs
    (``run_chemistry_input_only``), and ``<name>_setup.csv``, a copy of the CSV with the values the run
    used (it can be run again). Finally the scratch folder is cleaned (``run_cleanup_mode``).
    ``--validate-only`` checks the CSV, the inputs and the external programs without running.

``diskmint grid-gen --template model.csv --mstar 0.5 --gtd 10,100 ...``
    Write one CSV per grid point (``models/model_<id>_<name>/model_parameters.csv``) and a manifest.

``diskmint rerun-chem output/<name>``
    Run the chemical network again on a finished model (:func:`diskmint.chemistry.rerun_chemistry`).

``diskmint sed | cont | line [MODEL_DIR ...] [--listfile models.txt --task-id N] --outdir DIR ...``
    Post-process finished models: SED (:func:`diskmint.radmc3d_wrapper.sed.run_sed`), continuum images
    (:func:`~diskmint.radmc3d_wrapper.image.continuum_image`) or LTE line cubes from the chemistry result
    (:func:`~diskmint.radmc3d_wrapper.line.line_image`). The models are the folders given, the lines of
    ``--listfile``, or the folders found under ``--base``; ``--task-id`` (e.g. ``$SLURM_ARRAY_TASK_ID``) picks one.

Ported in v1.8 from the stable runner (``run_model_stable.py``) and ``generate_model_grid_csvs.py`` of the
DiskMINT research scripts; CSVs written for those run unchanged.
"""

import argparse
import csv
import glob
import os
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

import diskmint
from .parameters import Parameters, read_parameter_rows, stand_alone_file_name, STAND_ALONE_PARAMETERS

#: ``run_*`` settings and their defaults (a CSV row overrides one).
RUN_DEFAULTS = {
    "run_input_dir": "input",
    "run_data_dir": "data",
    "run_output_dir": "output",
    "run_make_dustkappa": True,
    "run_sed": False,
    "run_vhse": True,
    "run_n_vhse_loop": 20,
    "run_dust_settling": True,
    "run_clean_dusttemp_midplane": True,
    "run_chemistry": True,
    "run_chemistry_input_only": False,
    "run_chem_code_dir": "",
    "run_savemodel": True,
    "run_temp_decouple": False,
    "run_dust_fragmentation": False,
    "run_dust_radial_drifting": False,
    "run_dust_inner_rim": False,
    "run_same_rc_as_radmc3d": False,
    "run_cleanup_data_dir": True,
    "run_cleanup_mode": "delete",
    "run_validate_only": False,
    "run_single_dust_population": True,
    "run_opacity_lmin": 1e-6,
    "run_opacity_lmax": 10.0,
    "run_opacity_nlambda": 500,
    "run_opacity_species_1": "pyr-mg70",
    "run_opacity_mass_frac_1": 0.87,
    "run_opacity_species_2": "c",
    "run_opacity_mass_frac_2": 0.13,
    "run_opacity_porosity": 0.25,
    "run_opacity_legacy_rounding": False,
}

VHSE_PATTERNS = (
    "dust_density_mdust_VHSE_*",
    "dust_temperature_mdust_VHSE_*",
    "gas_temperature_mdust_VHSE_*",
    "ratio_g2d_grid_VHSE_*",
    "dust_temperature_originalmidplane_mdust_VHSE_*",
)

_SETUP_COL_CAPS = (28, 22, 10, 8)  # column widths (name / value / units / valuetype) of the setup record


# ---------------------------------------------------------------------------------------------------------
# diskmint run
# ---------------------------------------------------------------------------------------------------------

def read_model_csv(csv_path):
    """Read a model CSV: the ``run_*`` settings (with :data:`RUN_DEFAULTS`) and the DiskMINT parameters.

    Returns:
        (settings dict, Parameters)
    """
    csv_path = Path(csv_path)
    settings = dict(RUN_DEFAULTS)
    para = Parameters()
    for name, value, units, valuetype, description in read_parameter_rows(csv_path.stem, str(csv_path.parent),
                                                                          csv_path.suffix):
        if name.startswith("run_"):
            settings[name] = "" if value is None else value
        else:
            para.set_parameter(name, value, units, description, valuetype=valuetype)
    return settings, para


def _resolve(csv_dir, path_value):
    path = Path(str(path_value)).expanduser()
    return path if path.is_absolute() else (Path(csv_dir) / path).resolve()


def apply_single_dust_population(para):
    """Switch the second dust population off and set the derived parameters from population 1.

    A ``run_single_dust_population = True`` CSV (the default, as in the stable runner) describes one
    population only (``dustopacname_1``, ``nr_dust_1``, ``amin_1``, ``amax_1``).
    """
    para.set_parameter("dustopacname_2", str(para.dustopacname_1), "None",
                       "Opacity file name for the dust opacity 2 (mirrors dustopacname_1; single-population wrapper)",
                       valuetype="str")
    para.set_parameter("nr_dust_2", 0, "None",
                       "Number of the dust species with the dust opacity 2 (disabled; single-population wrapper)",
                       valuetype="float64")
    para.set_parameter("dust_spec_nr", float(para.nr_dust_1), "None",
                       "Total number of dust species (== nr_dust_1; single-population wrapper)", valuetype="float64")
    para.set_parameter("amin_2", float(para.amin_1), "cm",
                       "Minimum grain size for dust with opacity 2 (mirrors amin_1)", valuetype="float64")
    para.set_parameter("amax_2", float(para.amax_1), "cm",
                       "Maximum grain size for dust with opacity 2 (mirrors amax_1)", valuetype="float64")
    para.set_parameter("amin_all", float(para.amin_1), "cm",
                       "Overall minimum grain size for dust (== amin_1; single-population wrapper)", valuetype="float64")
    para.set_parameter("amax_all", float(para.amax_1), "cm",
                       "Overall maximum grain size for dust (== amax_1; single-population wrapper)", valuetype="float64")


def set_output_dir_parameter(para, output_root):
    para.set_parameter("chemical_save_dir", str(output_root), "None",
                       "Directory to save the chemical model; set by run_output_dir", valuetype="str")


def _required_input_patterns(para, make_opacity):
    patterns = [para.fmodel_filename]
    if not make_opacity:
        patterns += [f"dustkappa_{para.dustopacname_1}_*", "aave.inp", "fracs.inp", "fracs_numb.inp", "ndsd.inp"]
        if float(para.nr_dust_2) > 0:       # the second population's opacities only if it is used
            patterns.append(f"dustkappa_{para.dustopacname_2}_*")
    return patterns


def copy_required_inputs(para, input_dir, data_dir, make_opacity):
    """Copy the stellar spectrum (and, without optool, the opacities and size distribution) to ``data_dir``."""
    data_dir.mkdir(parents=True, exist_ok=True)
    copied, missing = 0, []
    for pattern in _required_input_patterns(para, make_opacity):
        matches = sorted(glob.glob(str(input_dir / pattern)))
        if not matches:
            missing.append(pattern)
            continue
        for source in matches:
            if Path(source).is_file():
                shutil.copy2(source, data_dir / Path(source).name)
                copied += 1
    if missing:
        raise FileNotFoundError("Missing required input pattern(s) in %s: %s" % (input_dir, ", ".join(missing)))
    print("Copied %d input file(s) from %s to %s." % (copied, input_dir, data_dir))


def make_dust_opacity_files(para, settings, data_dir):
    """Build ``dustkappa_<name>_<i>.inp`` in ``data_dir`` with optool (:mod:`diskmint.dust_properties.optool`)."""
    from .dust_properties import optool
    for old_file in data_dir.glob("dustkappa_*.inp"):
        old_file.unlink()
    print("Generating dust opacity files with optool.")
    materials = ((settings["run_opacity_species_1"], float(settings["run_opacity_mass_frac_1"])),
                 (settings["run_opacity_species_2"], float(settings["run_opacity_mass_frac_2"])))
    written = optool.make_opacities_for_parameters(
        para, str(data_dir), lmin=float(settings["run_opacity_lmin"]), lmax=float(settings["run_opacity_lmax"]),
        nlam=int(settings["run_opacity_nlambda"]), materials=materials,
        porosity=float(settings["run_opacity_porosity"]),
        legacy_rounding=bool(settings["run_opacity_legacy_rounding"]))
    print("Wrote %d opacity file(s)." % len(written))


def apply_mint_settings(mint, settings):
    """Set the ``Mint`` run flags from the ``run_*`` settings."""
    mint.bool_MakeDustKappa = bool(settings["run_make_dustkappa"])
    mint.bool_SED = bool(settings["run_sed"])
    mint.bool_VHSE = bool(settings["run_vhse"])
    mint.n_vhse_loop = int(settings["run_n_vhse_loop"])
    mint.bool_dust_settling = bool(settings["run_dust_settling"])
    mint.bool_clean_dusttemp_midplane = bool(settings["run_clean_dusttemp_midplane"])
    mint.bool_chemistry = bool(settings["run_chemistry"])
    if bool(settings["run_chemistry_input_only"]):
        # inputs-only: the network does not run; the inputs are written after the run
        mint.bool_chemistry = False
    mint.bool_savemodel = bool(settings["run_savemodel"])
    mint.bool_temp_decouple = bool(settings["run_temp_decouple"])
    mint.bool_dust_fragmentation = bool(settings["run_dust_fragmentation"])
    mint.bool_dust_radial_drifting = bool(settings["run_dust_radial_drifting"])
    mint.bool_dust_inner_rim = bool(settings["run_dust_inner_rim"])
    mint.bool_same_rc_as_radmc3d = bool(settings["run_same_rc_as_radmc3d"])


def write_dust_info_files(mint, output_dir):
    if not hasattr(mint, "a_ave"):
        return
    np.savetxt(output_dir / "aave.inp", np.asarray(mint.a_ave))
    np.savetxt(output_dir / "fracs.inp", np.asarray(mint.fracs))
    np.savetxt(output_dir / "fracs_numb.inp", np.asarray(mint.fracs_nb))
    np.savetxt(output_dir / "ndsd.inp", np.asarray(mint.ndsd))


def organize_output(output_dir):
    """Move the VHSE iteration snapshots of a saved model into ``vhse/``."""
    output_dir.mkdir(parents=True, exist_ok=True)
    vhse_dir = output_dir / "vhse"
    moved = 0
    for pattern in VHSE_PATTERNS:
        for path in output_dir.glob(pattern):
            if path.is_file():
                vhse_dir.mkdir(exist_ok=True)
                destination = vhse_dir / path.name
                if destination.exists():
                    destination.unlink()
                shutil.move(str(path), destination)
                moved += 1
    print("Moved %d VHSE iteration file(s) into %s." % (moved, vhse_dir))


def save_chemistry_inputs(mint, data_dir, output_dir):
    """Write the chemistry inputs (network not run) and copy ``chemistry/`` to the saved model."""
    from .chemistry import write_chemistry_inputs
    print("Chemistry inputs-only mode: writing inputs, skipping the reduced network.")
    produced = Path(write_chemistry_inputs(mint))
    if not produced.is_dir():
        raise FileNotFoundError("Chemistry inputs were not produced at %s" % produced)
    destination = output_dir / "chemistry"
    if destination.exists():
        shutil.rmtree(destination)
    shutil.copytree(produced, destination)
    print("Saved chemistry input files to %s" % destination)
    # the chemistry grid itself, so that `diskmint rerun-chem` / io.read_chemistry work on the saved model
    # (the RnD runner left it in the scratch folder, which the cleanup deletes)
    init_grid = Path(data_dir) / ("COinitgrid-%s-cyl.dat" % mint.parameters.chemical_save_name)
    if not init_grid.is_file():
        raise FileNotFoundError("Chemistry grid was not produced at %s" % init_grid)
    shutil.copy2(init_grid, output_dir / init_grid.name)
    print("Saved %s to %s" % (init_grid.name, output_dir))


def cleanup_data_dir(data_dir, mode):
    if not data_dir.exists():
        return
    mode = str(mode).strip().lower()
    if mode == "preserve":
        print("Preserving scratch data directory: %s" % data_dir)
    elif mode == "empty":
        for item in data_dir.iterdir():
            if item.is_dir() and not item.is_symlink():
                shutil.rmtree(item)
            else:
                item.unlink()
        print("Emptied scratch data directory: %s" % data_dir)
    elif mode == "delete":
        shutil.rmtree(data_dir)
        print("Deleted scratch data directory: %s" % data_dir)
    else:
        raise ValueError("Unsupported run_cleanup_mode: %s (use delete, empty or preserve)" % mode)


def _run_value_text(value):
    if isinstance(value, (bool, np.bool_)):
        return "True" if value else "False"
    return str(value)


def _run_valuetype(name):
    value = RUN_DEFAULTS.get(name)
    if isinstance(value, bool):
        return "bool"
    if isinstance(value, int):
        return "int"
    if isinstance(value, float):
        return "float64"
    return "str"


def _rows_of_saved_parameters(path):
    """``name -> (value, units, valuetype, description)`` as the text saved in ``<name>_parameters.csv``."""
    rows = {}
    with Path(path).open(newline="") as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            row = next(csv.reader([raw]))
            if len(row) >= 5:
                rows[row[0].strip()] = (row[1].strip(), row[2].strip(), row[3].strip(), ",".join(row[4:]).strip())
    return rows


def _text(value):
    return "None" if value is None else str(value)


def _rows_of_parameters(para):
    return {name: (_text(info.get("value")), _text(info.get("units")), _text(info.get("valuetype")),
                   "" if info.get("description") is None else str(info["description"]))
            for name, info in para.parameters.items()}


def write_setup_record(source_csv, settings, para, output_dir):
    """Write ``<output_dir>/<name>_setup.csv``: the source CSV with the values the run used.

    The source CSV gives the layout (sections and comments are kept); ``run_*`` rows get the values used,
    DiskMINT rows the saved post-run values (``<name>_parameters.csv``), and parameters not in the source
    are appended at the end. The file can be passed to ``diskmint run`` again.

    Returns:
        Path or None (if ``output_dir`` does not exist).
    """
    output_dir = Path(output_dir)
    if not output_dir.is_dir():
        return None
    model_name = str(para.chemical_save_name)
    saved = output_dir / f"{model_name}_parameters.csv"
    if saved.is_file():
        param_rows, param_source = _rows_of_saved_parameters(saved), saved.name
    else:
        param_rows, param_source = _rows_of_parameters(para), "in-memory parameters (run_savemodel was False)"

    body, emitted_runs, emitted_params = [], set(), set()
    with Path(source_csv).open(newline="") as handle:
        for raw in handle:
            stripped = raw.strip()
            row = next(csv.reader([raw])) if stripped and not stripped.startswith("#") else []
            if len(row) < 5:
                body.append(("comment", raw.rstrip("\n")))
                continue
            name, units, valuetype = row[0].strip(), row[2].strip(), row[3].strip()
            description = ",".join(row[4:]).strip()
            if name.startswith("run_"):
                body.append(("row", (name, _run_value_text(settings.get(name, row[1].strip())), units, valuetype,
                                     description)))
                emitted_runs.add(name)
            elif name in param_rows:
                pval, punits, ptype, pdesc = param_rows[name]
                body.append(("row", (name, pval, punits or units, ptype or valuetype, pdesc or description)))
                emitted_params.add(name)
            else:
                body.append(("row", (name, row[1].strip(), units, valuetype, description)))
                emitted_params.add(name)

    missing_runs = [k for k in RUN_DEFAULTS if k not in emitted_runs]
    if missing_runs:
        body += [("comment", ""), ("comment", "#"),
                 ("comment", "# run_* settings absent from the source CSV (defaults used)"), ("comment", "#")]
        body += [("row", (k, _run_value_text(settings.get(k, RUN_DEFAULTS[k])), "None", _run_valuetype(k),
                          "default; absent from source CSV")) for k in missing_runs]
    extra = [n for n in param_rows if n not in emitted_params]
    if extra:
        body += [("comment", ""), ("comment", "#"),
                 ("comment", "# Additional DiskMINT parameters (derived / not in the source CSV)"), ("comment", "#")]
        body += [("row", (n,) + param_rows[n]) for n in extra]

    setup_stem = f"{model_name}_setup"
    final = []
    for kind, payload in body:
        if kind == "row":
            name, value, units, valuetype, description = payload
            if name in STAND_ALONE_PARAMETERS:
                src_dat = output_dir / f"{model_name}_parameters_{name}.dat"
                if src_dat.is_file():
                    value = f"{setup_stem}_{name}.dat"
                    shutil.copy2(src_dat, output_dir / value)
            payload = (name, value, units, valuetype, description.replace(",", ";"))
        final.append((kind, payload))

    widths = [0, 0, 0, 0]
    for kind, payload in final:
        if kind == "row":
            for i in range(4):
                widths[i] = min(max(widths[i], len(payload[i])), _SETUP_COL_CAPS[i])
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")
    lines = [
        "# ============================================================",
        f"# Combined setup record for {model_name}",
        f"# generated by diskmint run on {now}",
        f"# source setup CSV : {source_csv}",
        f"# DiskMINT         : {diskmint.__version__}  ({Path(diskmint.__file__).resolve().parent})",
        f"# DiskMINT params  : from {param_source} (kept unmodified in this dir)",
        "#",
        "# run_* rows are the run settings; the rest are DiskMINT parameters with their post-run values.",
        "# This file can be run again with `diskmint run`.",
        "# NOTE: relative run_*_dir paths resolve against THIS file's location.",
        "# ============================================================",
        "",
    ]
    for kind, payload in final:
        if kind == "comment":
            lines.append(payload)
        else:
            name, value, units, valuetype, description = payload
            lines.append("%s , %s , %s , %s , %s" % (name.ljust(widths[0]), value.ljust(widths[1]),
                                                     units.ljust(widths[2]), valuetype.ljust(widths[3]), description))
    out_path = output_dir / f"{setup_stem}.csv"
    out_path.write_text("\n".join(lines) + "\n")
    return out_path


def _check_radmc3d(timeout=20):
    """radmc3d with no options prints its banner (with ``VERSION``) and exits; run it in a temporary folder."""
    import tempfile
    if shutil.which("radmc3d") is None:
        raise RuntimeError("Validation failed. radmc3d is not on PATH.")
    with tempfile.TemporaryDirectory() as tmp:
        result = subprocess.run(["radmc3d"], cwd=tmp, capture_output=True, text=True, timeout=timeout, check=False)
    output = result.stdout + "\n" + result.stderr
    version = next((line.strip() for line in output.splitlines() if "VERSION" in line.upper()), None)
    if result.returncode != 0 or version is None:
        raise RuntimeError("Validation failed. radmc3d did not start (exit code %i)." % result.returncode)
    print("radmc3d check: OK (%s, %s)" % (version, shutil.which("radmc3d")))


def validate_setup(csv_path, para, settings, input_dir, data_dir, output_root):
    """Print the resolved setup and check inputs and external programs; raise on a problem."""
    print("Validation only; the model is not run.")
    for label, value in (("Parameter CSV", csv_path), ("Input dir", input_dir), ("Data dir", data_dir),
                         ("Output dir", output_root), ("Model output dir", output_root / para.chemical_save_name),
                         ("Model name", para.chemical_save_name),
                         ("run_make_dustkappa", settings["run_make_dustkappa"]),
                         ("run_cleanup_mode", settings["run_cleanup_mode"])):
        print("%s: %s" % (label, value))
    missing = [p for p in _required_input_patterns(para, settings["run_make_dustkappa"])
               if not glob.glob(str(input_dir / p))]
    if missing:
        raise FileNotFoundError("Validation failed. Missing input pattern(s) in %s: %s" % (input_dir, ", ".join(missing)))
    print("diskmint check: OK (%s, %s)" % (diskmint.__version__, Path(diskmint.__file__).resolve().parent))
    _check_radmc3d()
    if settings["run_make_dustkappa"]:
        from .dust_properties import optool
        print("optool check: OK (%s)" % optool.optool_version())
    if settings["run_chemistry"] or settings["run_chemistry_input_only"]:
        from .chemistry import network
        chem_dir, bin_main, _ = network.get_chemistry_paths(
            settings["run_chem_code_dir"] or "reducedRGH22",
            require_binaries=not settings["run_chemistry_input_only"])
        print("chemistry check: OK (network %s; binaries %s)" % (chem_dir, os.path.dirname(bin_main or "") or "-"))
    print("validation passed")


def run_from_csv(csv_path, validate_only=False, output_dir=None):
    """``diskmint run``: run (or validate) the model described by one CSV. Returns the exit code."""
    from .model import Mint
    from .pipeline import run_model

    time0 = time.time()
    csv_path = Path(csv_path).expanduser().resolve()
    csv_dir = csv_path.parent
    settings, para = read_model_csv(csv_path)
    input_dir = _resolve(csv_dir, settings["run_input_dir"])
    data_dir = _resolve(csv_dir, settings["run_data_dir"])
    output_root = Path(output_dir).expanduser().resolve() if output_dir else _resolve(csv_dir, settings["run_output_dir"])
    if output_dir:
        settings["run_output_dir"] = str(output_root)

    if settings["run_single_dust_population"]:
        apply_single_dust_population(para)
    set_output_dir_parameter(para, output_root)

    if validate_only or settings["run_validate_only"]:
        validate_setup(csv_path, para, settings, input_dir, data_dir, output_root)
        return 0

    copy_required_inputs(para, input_dir, data_dir, bool(settings["run_make_dustkappa"]))
    if settings["run_make_dustkappa"]:
        make_dust_opacity_files(para, settings, data_dir)

    mint = Mint(para, file_dir=str(data_dir))
    apply_mint_settings(mint, settings)
    chem_input_only = bool(settings["run_chemistry_input_only"])
    if settings["run_chemistry"] and chem_input_only:
        print("Note: run_chemistry and run_chemistry_input_only are both True; using inputs-only mode "
              "(the network is not run).")
    if settings["run_chemistry"] or chem_input_only:
        chem = str(settings["run_chem_code_dir"]).strip()
        mint.chem_code_dir = str(_resolve(csv_dir, chem)) if chem and os.sep in chem else (chem or "reducedRGH22")
        print("Chemistry network: %s" % mint.chem_code_dir)

    print("=" * 60)
    print("Running DiskMINT model: %s" % para.chemical_save_name)
    print("Parameter CSV: %s" % csv_path)
    print("=" * 60)
    proceed = run_model(mint, test_alliteration=False)

    model_out = (output_root / str(para.chemical_save_name)).resolve()
    if proceed and model_out.exists():
        write_dust_info_files(mint, model_out)
        organize_output(model_out)
        if chem_input_only:
            save_chemistry_inputs(mint, data_dir, model_out)
        try:
            setup_path = write_setup_record(csv_path, settings, para, model_out)
            if setup_path:
                print("Wrote combined setup record to %s" % setup_path)
        except Exception as exc:  # a finished run never fails over the record file
            print("Warning: could not write the setup record: %s" % exc)
    else:
        print("Output organization skipped because the model did not complete cleanly.")

    if proceed and settings["run_cleanup_data_dir"]:
        os.chdir(csv_dir)
        cleanup_data_dir(data_dir, settings["run_cleanup_mode"])

    print("=" * 60)
    print("Finished %s in %.2f hr." % (para.chemical_save_name, (time.time() - time0) / 3600.0))
    print("=" * 60)
    return 0 if proceed else 1


# ---------------------------------------------------------------------------------------------------------
# diskmint grid-gen
# ---------------------------------------------------------------------------------------------------------

#: G0 at the stellar surface (Habing) per stellar mass (Msun), used by grid-gen.
G0HAB_BY_MSTAR = {0.1: 2.136e9, 0.3: 7.395e9, 0.5: 1.822e10, 0.7: 3.480e10, 1.0: 6.343e10, 2.0: 2.081e11}


def _float_list(text):
    return [float(item.strip()) for item in str(text).split(",") if item.strip()]


def _read_entries(path):
    entries = []
    with Path(path).open(newline="") as handle:
        for raw in handle:
            stripped = raw.strip()
            if not stripped:
                entries.append("")
            elif stripped.startswith("#"):
                entries.append(raw.rstrip("\n"))
            else:
                row = next(csv.reader([raw]))
                if len(row) >= 5:
                    entries.append([row[0].strip(), row[1].strip(), row[2].strip(), row[3].strip(),
                                    ",".join(row[4:]).strip()])
    return entries


def _upsert(entries, name, value, units, valuetype, description):
    for entry in entries:
        if isinstance(entry, list) and entry[0] == name:
            entry[1:] = [str(value), units, valuetype, description]
            return
    entries.append([name, str(value), units, valuetype, description])


def _entry_value(entries, name, default):
    for entry in entries:
        if isinstance(entry, list) and entry[0] == name:
            return entry[1]
    return default


def grid_model_name(model_date, model_id, model_mark, mstar, mdiskd, gtd, rtap, alphav):
    """``diskmintmodel<date>_t<id>_<mark>_mstar.._mgas.._mdust.._gtd.._rc.._alphav..`` (dots -> p)."""
    name = (f"diskmintmodel{model_date}_t{model_id}_{model_mark}_"
            f"mstar{mstar:.1f}ms_mgas{mdiskd * gtd:.2e}ms_mdust{mdiskd:.2e}ms_"
            f"gtd{gtd:.0f}_rc{rtap:.1f}_alphav{alphav:.1e}")
    return name.replace(".", "p")


def _write_entries(path, entries):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        for entry in entries:
            if isinstance(entry, str):
                handle.write(entry + "\n")
            else:
                writer.writerow(entry)


def _copy_stand_alone_files(template_path, entries, csv_path):
    """Copy the template's stand-alone array files (e.g. ``sigmad_ref``) next to a generated CSV, named after
    it, and point the rows at them (the CSV reader looks for ``<csv stem>_<name>.dat``)."""
    for entry in entries:
        if not (isinstance(entry, list) and entry[0] in STAND_ALONE_PARAMETERS):
            continue
        source = template_path.parent / stand_alone_file_name(template_path.stem, entry[0])
        if not source.is_file() and entry[1].endswith('.dat'):
            source = template_path.parent / entry[1]
        if not source.is_file():
            raise FileNotFoundError('stand-alone file for %r of the template not found: %s' % (entry[0], source))
        target = stand_alone_file_name(csv_path.stem, entry[0])
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, csv_path.parent / target)
        entry[1] = target


def generate_grid(args):
    """``diskmint grid-gen``: one CSV per (Mdisk/M*, gas-to-dust, R_tap) point, plus ``model_manifest.csv``.

    Returns:
        list of dict: the manifest rows.
    """
    template_path = Path(args.template).expanduser().resolve()
    template = _read_entries(template_path)
    output_dir = Path(args.output_dir).expanduser().resolve()
    manifest_rows, model_id = [], 0
    for ratio_mdisk in _float_list(args.ratio_mdisk):
        for gtd in _float_list(args.gtd):
            for rtap in _float_list(args.rtap):
                entries = [e.copy() if isinstance(e, list) else e for e in template]
                mdiskd = args.mstar * ratio_mdisk / gtd
                alphav = float(_entry_value(entries, "visc_alpha", 0.005))
                name = grid_model_name(args.model_date, model_id, args.model_mark, args.mstar, mdiskd, gtd, rtap, alphav)
                csv_path = output_dir / "models" / f"model_{model_id:04d}_{name}" / "model_parameters.csv"
                for row in (
                        ("mstar", args.mstar, "solar masses", "float64", "Stellar mass"),
                        ("mdiskd", mdiskd, "solar masses", "float64", "Disk dust mass"),
                        ("ratio_g2d_global", gtd, "None", "float64", "Global gas-to-dust mass ratio"),
                        ("Rtap", rtap, "au", "float64", "Disk tapering radius"),
                        ("G0Hab_set", G0HAB_BY_MSTAR.get(args.mstar, 1.0e10), "Hab", "float64", "FUV field at stellar surface"),
                        ("chemical_save_dir", "../../output", "None", "str", "Directory to save the model; the runner sets this from run_output_dir"),
                        ("chemical_save_name", name, "None", "str", "Model output name"),
                        ("run_input_dir", "../../input", "None", "str", "Input directory relative to this CSV"),
                        ("run_data_dir", "data", "None", "str", "Scratch RADMC-3D execution directory"),
                        ("run_output_dir", "../../output", "None", "str", "Final model output directory relative to this CSV"),
                        ("run_validate_only", args.validate_only, "None", "bool", "Validate setup without running DiskMINT"),
                        ("run_make_dustkappa", args.make_dustkappa, "None", "bool", "Generate opacity files with optool"),
                        ("run_sed", args.run_sed, "None", "bool", "Run RADMC-3D SED"),
                        ("run_vhse", args.run_vhse, "None", "bool", "Run VHSE iteration"),
                        ("run_n_vhse_loop", args.n_vhse_loop, "None", "int", "Maximum VHSE iterations"),
                        ("run_dust_settling", args.run_dust_settling, "None", "bool", "Apply dust settling"),
                        ("run_clean_dusttemp_midplane", True, "None", "bool", "Clean noisy midplane dust temperatures"),
                        ("run_chemistry", args.run_chemistry, "None", "bool", "Run reduced chemistry network"),
                        ("run_savemodel", True, "None", "bool", "Save model outputs"),
                        ("run_temp_decouple", args.run_temp_decouple, "None", "bool", "Decouple inner-disk gas temperature from dust temperature"),
                        ("run_dust_fragmentation", args.run_dust_fragmentation, "None", "bool", "Apply dust fragmentation"),
                        ("run_dust_radial_drifting", args.run_dust_radial_drifting, "None", "bool", "Apply radial drifting for large grains"),
                        ("run_dust_inner_rim", args.run_dust_inner_rim, "None", "bool", "Add an elevated inner dust rim"),
                        ("run_same_rc_as_radmc3d", args.same_rc_as_radmc3d, "None", "bool", "Use RADMC-3D radial grid for chemistry"),
                        ("run_cleanup_data_dir", True, "None", "bool", "Clean scratch data directory after success"),
                        ("run_cleanup_mode", args.cleanup_mode, "None", "str", "delete, empty, or preserve"),
                        ("run_opacity_porosity", args.opacity_porosity, "None", "float64", "optool porosity"),
                        ("run_opacity_mass_frac_1", args.opacity_mass_frac_1, "None", "float64", "optool species 1 mass fraction"),
                        ("run_opacity_mass_frac_2", args.opacity_mass_frac_2, "None", "float64", "optool species 2 mass fraction")):
                    _upsert(entries, *row)
                _copy_stand_alone_files(template_path, entries, csv_path)
                _write_entries(csv_path, entries)
                manifest_rows.append({"model_id": model_id, "parameter_csv": csv_path.relative_to(output_dir),
                                      "chemical_save_name": name, "mstar": args.mstar, "ratio_mdisk": ratio_mdisk,
                                      "mdiskd": mdiskd, "ratio_g2d": gtd, "Rtap": rtap})
                model_id += 1

    output_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = output_dir / "model_manifest.csv"
    with manifest_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(manifest_rows[0]) if manifest_rows else [])
        writer.writeheader()
        writer.writerows(manifest_rows)
    (output_dir / "input").mkdir(exist_ok=True)
    print("Generated %d model CSV file(s)." % len(manifest_rows))
    print("Manifest: %s" % manifest_path)
    print("Shared input directory (put the stellar spectrum and opacities here): %s" % (output_dir / "input"))
    return manifest_rows


# ---------------------------------------------------------------------------------------------------------
# entry point
# ---------------------------------------------------------------------------------------------------------

def _float_pair(text):
    vals = [float(v) for v in str(text).split(',') if v.strip()]
    if len(vals) not in (1, 2):
        raise argparse.ArgumentTypeError("give 'a' or 'a,b'")
    return (vals[0], vals[-1])


def _int_e(text):
    return int(float(text))          # accepts 1e7


def _or0(value):
    return 0.0 if value is None else value


def select_models(args, kind):
    """The model folders of a ``sed`` / ``cont`` / ``line`` command (see the module docstring)."""
    from .radmc3d_wrapper import batch
    if args.model_dirs:
        paths = list(args.model_dirs)
    elif args.listfile:
        paths = batch.read_listfile(args.listfile)
    elif args.base:
        paths = batch.find_model_dirs(args.base, args.pattern, kind=kind)
    else:
        raise SystemExit("give model folders, --listfile or --base")
    if not paths:
        raise SystemExit("no model folders found")
    return batch.select_task(paths, args.task_id)


def _postprocess(args):
    """Run the ``sed`` / ``cont`` / ``line`` command on each selected model; return the number that failed."""
    import contextlib
    import traceback
    from .radmc3d_wrapper import batch
    kind = {"sed": "sed", "cont": "image", "line": "line"}[args.command]
    os.makedirs(args.outdir, exist_ok=True)
    failed = 0
    for model_dir in select_models(args, kind):
        model_dir = os.path.abspath(model_dir)
        name = os.path.basename(os.path.normpath(model_dir))
        print("[diskmint %s] %s" % (args.command, model_dir), flush=True)
        try:
            if args.command == "sed":
                from .radmc3d_wrapper.sed import run_sed
                dest = os.path.join(args.outdir, "spectrum_%s.out" % name)
                if args.skip_existing and os.path.isfile(dest):
                    print("  exists, skipped: %s" % dest)
                    continue
                stage = batch.staged_copy(model_dir, args.scratch_root, tag="diskmint_sed") \
                    if args.use_scratch else contextlib.nullcontext(model_dir)
                with stage as work:
                    run_sed(work, incl=args.incl, phi=args.phi, lambda_file=args.lambda_file,
                            nphot_spec=args.nphot_spec, setthreads=args.setthreads,
                            scattering_mode_max=args.scattering_mode_max, extra_args=args.radmc_args,
                            radmc3d_bin=args.radmc3d_bin, outfile=dest)
                print("  wrote %s" % dest)
            elif args.command == "cont":
                from .radmc3d_wrapper.image import continuum_image
                stage = batch.staged_copy(model_dir, args.scratch_root, tag="diskmint_cont") \
                    if args.use_scratch else contextlib.nullcontext(model_dir)
                with stage as work:
                    files = continuum_image(work, args.wavelengths, outdir=args.outdir, model_name=name,
                                            incl=_or0(args.incl), phi=_or0(args.phi), posang=args.posang,
                                            npix=args.npix,
                                            sizeau=args.sizeau, dpc=args.dpc, fwhm_arcsec=args.fwhm,
                                            coord=args.coord, prefix=args.prefix, nphot_scat=args.nphot_scat,
                                            setthreads=args.setthreads,
                                            scattering_mode_max=args.scattering_mode_max,
                                            extra_args=args.radmc_args, radmc3d_bin=args.radmc3d_bin,
                                            keep_imageout=args.keep_imageout, skip_existing=args.skip_existing)
                print("  wrote " + ", ".join(files))
            else:
                from .radmc3d_wrapper.line import line_image
                for iline in args.iline:
                    f = line_image(model_dir, args.molecule, molecule_dir=args.molecule_dir, outdir=args.outdir,
                                   iline=iline, network=args.network, mstar_msun=args.mstar,
                                   dust_opacity=args.dust_opacity, alpha=args.alpha,
                                   abundance_from=args.abundance_from, abundance_factor=args.abundance_factor,
                                   widthkms=args.widthkms, linenlam=args.linenlam, incl=_or0(args.incl),
                                   posang=args.posang, sizeau=args.sizeau, npix=args.npix, nphot=args.nphot,
                                   nthreads=args.setthreads or 1, dpc=args.dpc, fwhm_arcsec=args.fwhm,
                                   keep_unconvolved=args.keep_unconvolved, keep_workdir=not args.remove_workdir,
                                   extra_args=args.radmc_args, radmc3d_bin=args.radmc3d_bin,
                                   skip_existing=args.skip_existing)
                    print("  wrote %s" % f)
        except Exception:
            failed += 1
            traceback.print_exc()
            print("  FAILED: %s" % model_dir, flush=True)
    return failed


def _add_postprocess_parsers(sub):
    sel = argparse.ArgumentParser(add_help=False)
    sel.add_argument("model_dirs", nargs="*", help="model folders (or use --listfile / --base)")
    sel.add_argument("--listfile", default=None, help="file with one model folder per line")
    sel.add_argument("--base", default=None, help="find model folders under this folder")
    sel.add_argument("--pattern", default=None,
                     help="glob under --base (default: diskmintmodel* and **/output/diskmintmodel*)")
    sel.add_argument("--task-id", type=int, default=None, help="run only this model (0-based), e.g. $SLURM_ARRAY_TASK_ID")
    sel.add_argument("--outdir", required=True, help="folder for the results")
    sel.add_argument("--skip-existing", action="store_true", help="skip models whose result exists")
    sel.add_argument("--radmc3d-bin", default="radmc3d", help="RADMC-3D executable")
    sel.add_argument("--radmc-args", default="", help="extra arguments appended to the radmc3d command")
    sel.add_argument("--setthreads", type=_int_e, default=None, help="RADMC-3D threads")
    sel.add_argument("--incl", type=float, default=None, help="inclination in degrees")
    sel.add_argument("--posang", type=float, default=0.0, help="position angle in degrees (images)")
    stage = argparse.ArgumentParser(add_help=False)
    stage.add_argument("--use-scratch", action="store_true",
                       help="copy the RADMC-3D inputs to node-local scratch and run there")
    stage.add_argument("--scratch-root", default=None, help="scratch folder (default $SLURM_TMPDIR, $TMPDIR, /tmp)")
    stage.add_argument("--scattering-mode-max", type=int, default=None,
                       help="scattering_mode_max (default: keep the model's, 0 for DiskMINT models)")
    stage.add_argument("--phi", type=float, default=None, help="azimuth angle in degrees")

    s = sub.add_parser("sed", parents=[sel, stage], help="SED of finished models (radmc3d sed)")
    s.add_argument("--lambda-file", default=None,
                   help="wavelength list (camera_wavelength_micron.inp format) for radmc3d spectrum loadlambda")
    s.add_argument("--nphot-spec", type=_int_e, default=None, help="nphot_spec (scattering photons per wavelength)")

    c = sub.add_parser("cont", parents=[sel, stage], help="continuum images of finished models, as FITS")
    c.add_argument("--wavelengths", type=_float_list, required=True, help="comma-separated wavelengths in micron")
    c.add_argument("--npix", type=int, default=900)
    c.add_argument("--sizeau", type=float, default=1900.0, help="image width in au")
    c.add_argument("--dpc", type=float, default=150.0, help="distance in pc")
    c.add_argument("--fwhm", type=_float_pair, default=None, help="beam FWHM in arcsec, 'a' or 'a,b' (default: no beam)")
    c.add_argument("--coord", default="", help="stored in the FITS COORD keyword")
    c.add_argument("--prefix", default="cont", help="file name prefix")
    c.add_argument("--nphot-scat", type=_int_e, default=None, help="nphot_scat (scattering photons of the image)")
    c.add_argument("--keep-imageout", action="store_true", help="also copy image.out to --outdir")

    ln = sub.add_parser("line", parents=[sel], help="LTE line cubes from the chemistry result, as FITS")
    ln.add_argument("--molecule", required=True, help="co, 13co, c18o or c17o")
    ln.add_argument("--molecule-dir", required=True, help="folder with the LAMDA files molecule_<name>.inp")
    ln.add_argument("--iline", type=int, nargs="+", default=[2], help="upper J of J -> J-1 (several allowed)")
    ln.add_argument("--network", default=None, help="network name in the COendgrid file (if more than one)")
    ln.add_argument("--mstar", type=float, default=None, help="stellar mass in Msun (default: from *_parameters.csv)")
    ln.add_argument("--dust-opacity", default=None, help="dustkappa_<name>.inp to use (default: *_combined)")
    ln.add_argument("--alpha", type=float, default=0.0, help="microturbulence sqrt(alpha)*c_s (default 0, as the grid)")
    ln.add_argument("--abundance-from", default=None, help="scale this species' abundance (e.g. C18O)")
    ln.add_argument("--abundance-factor", type=float, default=None, help="factor for --abundance-from")
    ln.add_argument("--widthkms", type=float, default=5.0)
    ln.add_argument("--linenlam", type=int, default=121)
    ln.add_argument("--sizeau", type=float, default=1000.0)
    ln.add_argument("--npix", type=int, default=166)
    ln.add_argument("--nphot", type=_int_e, default=10000000)
    ln.add_argument("--dpc", type=float, default=150.0, help="distance in pc")
    ln.add_argument("--fwhm", type=_float_pair, default=(0.15, 0.15), help="beam FWHM in arcsec, 'a' or 'a,b'")
    ln.add_argument("--no-convolve", dest="fwhm", action="store_const", const=None, help="no beam convolution")
    ln.add_argument("--keep-unconvolved", action="store_true", help="also keep the Jy/pixel cube")
    ln.add_argument("--remove-workdir", action="store_true", help="remove the RADMC-3D work folder afterwards")


def build_parser():
    parser = argparse.ArgumentParser(prog="diskmint", description="DiskMINT thermochemical disk models.")
    parser.add_argument("--version", action="version", version="%(prog)s " + str(diskmint.__version__))
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("run", help="run one model from a CSV (parameters + run_* settings)")
    p.add_argument("csv", help="model CSV")
    p.add_argument("--validate-only", action="store_true", help="check the setup without running")
    p.add_argument("--out", default=None, help="output folder (overrides run_output_dir)")

    g = sub.add_parser("grid-gen", help="write one model CSV per grid point and a manifest")
    g.add_argument("--template", required=True, help="base model CSV")
    g.add_argument("--output-dir", default="generated_grid", help="folder for the generated CSVs")
    g.add_argument("--mstar", type=float, default=0.5, help="stellar mass in solar masses")
    g.add_argument("--ratio-mdisk", default="1e-4,1e-3", help="comma-separated Mdisk_gas/Mstar values")
    g.add_argument("--gtd", default="10,30,100,300", help="comma-separated gas-to-dust ratios")
    g.add_argument("--rtap", default="100", help="comma-separated tapering radii in au")
    g.add_argument("--model-date", default=datetime.now().strftime("%Y%m%d"), help="date tag in the model names")
    g.add_argument("--model-mark", default="grid", help="marker in the model names")
    g.add_argument("--validate-only", default=False, action="store_true", help="generated CSVs only validate")
    for flag, default in (("make-dustkappa", True), ("run-sed", False), ("run-vhse", True),
                          ("run-dust-settling", True), ("run-chemistry", True), ("run-temp-decouple", False),
                          ("run-dust-fragmentation", False), ("run-dust-radial-drifting", False),
                          ("run-dust-inner-rim", False), ("same-rc-as-radmc3d", False)):
        g.add_argument("--" + flag, default=default, action=argparse.BooleanOptionalAction)
    g.add_argument("--n-vhse-loop", type=int, default=20)
    g.add_argument("--cleanup-mode", default="delete", choices=["delete", "empty", "preserve"])
    g.add_argument("--opacity-porosity", type=float, default=0.25)
    g.add_argument("--opacity-mass-frac-1", type=float, default=0.87)
    g.add_argument("--opacity-mass-frac-2", type=float, default=0.13)

    c = sub.add_parser("rerun-chem", help="run the chemical network again on a finished model")
    c.add_argument("model_dir", help="model folder with COinitgrid-<name>-cyl.dat and <name>_parameters.csv")
    c.add_argument("--network", default="reducedRGH22", help="network name or folder")
    c.add_argument("--g0", type=float, default=None, help="G0 at the stellar surface (Habing); default: from the parameters")
    c.add_argument("--save-name", default=None, help="model name (e.g. GSinit_<name>); default: from the parameters")
    c.add_argument("--inputs-only", action="store_true", help="only write the network inputs")
    c.add_argument("--work-dir", default=None, help="run in this folder instead of model_dir")
    c.add_argument("--overwrite", action="store_true", help="replace an existing chemistry result")
    c.add_argument("--bin-dir", default=None, help="folder with disk_main / disk_extract")

    _add_postprocess_parsers(sub)
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.command == "run":
        return run_from_csv(args.csv, validate_only=args.validate_only, output_dir=args.out)
    if args.command == "grid-gen":
        generate_grid(args)
        return 0
    if args.command == "rerun-chem":
        from .chemistry import rerun_chemistry
        run_dir = rerun_chemistry(args.model_dir, chem_code_dir=args.network, G0Hab_set=args.g0,
                                  inputs_only=args.inputs_only, save_name=args.save_name,
                                  chem_bin_dir=args.bin_dir, work_dir=args.work_dir, overwrite=args.overwrite)
        print("chemistry %s in %s" % ("inputs written" if args.inputs_only else "done", run_dir))
        return 0
    if args.command in ("sed", "cont", "line"):
        return 1 if _postprocess(args) else 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
