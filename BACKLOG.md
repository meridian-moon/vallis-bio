# Backlog

- Linux: the `libvallis_bio` build-tree RPATH lacks the absolute vallis-chem and OpenEye directories, so with `--as-needed` the test binary may not resolve them; re-check in the CI round
- `scripts/check_wheel.py`: make `linking` assert a bare `$ORIGIN` / `@loader_path` entry (same in vallis-chem)
- `scripts/check_wheel.py`: the editable-install exemption in `linking` is silent and the non-editable linking path has no mocked-tool tests (same in vallis-chem)
- `scripts/build_python.py` (shared with vallis-chem, keep byte-identical) checks only that each build requirement imports, and the wheel build runs with `--no-build-isolation`, so a local build against an installed vallis-chem other than the pinned `vallis-chem==0.1.0` produces a wheel linked against one ABI that declares another; CI installs the pinned version explicitly. Check installed distribution versions against the build requirements before invoking pip, with a negative test
