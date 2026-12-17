# Backlog

- Linux: the `libvallis_bio` build-tree RPATH lacks the absolute vallis-chem and OpenEye directories, so with `--as-needed` the test binary may not resolve them; re-check in the CI round
- The `dev` extra pins `cnotebook>=4.0` on its own instead of depending on `vallis-chem[view]`
- `tests/python/StructureHealth/test_cli_golden.py`: the root `description` substitution branch never runs (no golden root has one); keep it in step with vallis-chem's golden test or drop both
- `.github/workflows/build-wheels.yml` installs openeye-toolkits with `--extra-index-url`, so a file uploaded under the empty `openeye-toolkits` project on PyPI would compete with OpenEye's even under the exact pin; switch to `--index-url https://pypi.anaconda.org/openeye/simple` for that install (same in vallis-chem)
- `scripts/check_wheel.py`: require `StructureHealth/cli/__main__.py` in the manifest, and make `linking` assert a bare `$ORIGIN` / `@loader_path` entry (same in vallis-chem)
- The golden test's float comparison is relative-ULP only, so near-zero values (cis-proline omega torsions drift 136 ulps) can fail on harmless absolute drift; add an absolute floor such as `max(MAX_ULPS * math.ulp(e), 1e-12)`, in both repositories together
- README "Install from PyPI": a venv that already holds an older openeye-toolkits makes the first command a no-op; use `pip install --upgrade "openeye-toolkits>=2026.1" --index-url ...` (same in vallis-chem)
- `scripts/check_wheel.py`: the editable-install exemption in `linking` is silent, a missing or corrupt wheel ends in a traceback, the non-editable linking path has no mocked-tool tests, and the `openeye` directory match is case-sensitive (same in vallis-chem)
- `scripts/build_python.py` (shared with vallis-chem, keep byte-identical) checks only that each build requirement imports, and the wheel build runs with `--no-build-isolation`, so a local build against an installed vallis-chem other than the pinned `vallis-chem==0.1.0` produces a wheel linked against one ABI that declares another; CI installs the pinned version explicitly. Check installed distribution versions against the build requirements before invoking pip, with a negative test
