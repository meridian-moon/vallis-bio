# Backlog

- Linux: the `libvallis_bio` build-tree RPATH lacks the absolute vallis-chem and OpenEye directories, so with `--as-needed` the test binary may not resolve them; re-check in the CI round
- `buried_unsatisfied_hbonds`: `all_roles` recomputes the assessed atom's role dependencies that the partner loop already computed into `atom_dependencies` (once more per buried atom, results unchanged); pass the vector into `all_roles`
- `scripts/check_wheel.py manifest` still raises a traceback for an unreadable file (`PermissionError`) or a non-UTF-8 `entry_points.txt` (`UnicodeDecodeError`). Missing files, directories and non-zip wheels are reported cleanly. Coordinate with vallis-chem, which shares the script.
- `scripts/build_python.py` (shared verbatim with vallis-chem): `get_openeye_root_from_cmake_presets` builds `project_dir / filename` without wrapping `Path(project_dir)`, so a `str` argument raises `TypeError`. `main()` passes a `Path`, and the sibling functions already wrap theirs. Fix it in vallis-chem first, then copy it here again.
