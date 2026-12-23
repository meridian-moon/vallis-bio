"""vallis.bio.density - model electron density and density-fit scores.

Computes model electron density by Fourier synthesis (:func:`fc_density`) and
scores how well a model fits an experimental map: RSCC, RSR, Q-score, EDIAm and
coverage. Molecules are OpenEye molecules and maps are
``openeye.oegrid.OESkewGrid`` objects. The code, ported from maptitude 0.6.5,
is compiled into ``libvallis_bio``.

Unit cells, symmetry operators, map I/O and grid sampling come from
:mod:`vallis.chem.grid`; a :class:`vallis.chem.grid.UnitCell` passes to
:func:`fc_density` as it is.

Errors raised by density code are :class:`Error` subclasses
(:class:`StructureError`) or :class:`vallis.chem.grid.Error` subclasses
(:class:`~vallis.chem.grid.GridError`, :class:`~vallis.chem.grid.CellError`,
:class:`~vallis.chem.grid.SymOpError`), the exact classes
:mod:`vallis.chem.grid` exports. The two families share no base: catch both
``vallis.bio.density.Error`` and ``vallis.chem.grid.Error`` to handle every
typed failure.

Example::

    from openeye import oechem
    from vallis.bio import density
    from vallis.chem import grid

    mol = oechem.OEGraphMol()
    oechem.OEReadMolecule(oechem.oemolistream("model.cif"), mol)
    obs_grid, symops = grid.read_map("2fofc.ccp4")

    cell = grid.UnitCell(50.0, 60.0, 70.0, 90.0, 90.0, 90.0)
    calc_grid = density.fc_density(mol, obs_grid, 2.0, cell, symops=symops)

    result = density.rscc(mol, obs_grid, 2.0, calc_grid=calc_grid)
    print(f"Overall RSCC: {result.overall}")
"""

# The namespace test requires every public attribute to come from this package
# or its extension, so the imports used only by the helpers are bound
# privately.
from typing import Any as _Any

from vallis.bio import __version__, __version_info__, _density
from vallis.bio._density import (
    CoverageOptions,
    CromerMannCoeffs,
    DensityCalculator,
    DensityScoreResult,
    Error,
    QScoreOptions,
    Residue,
    ResidueDoubleMap,
    RsccOptions,
    RsrOptions,
    ScatteringFactorEntry,
    ScatteringFactorEntryVector,
    StructureError,
    UIntDoubleMap,
    get_scattering_factors,
)
from vallis.chem.grid import SymOp as _SymOp
from vallis.chem.grid import SymOpVector as _SymOpVector

# The order groups the names by role.
__all__ = [  # noqa: RUF022
    "__version__",
    "__version_info__",
    # Core types
    "Residue",
    "QScoreOptions",
    "RsccOptions",
    "RsrOptions",
    "CoverageOptions",
    "AtomRadius",
    "RadialSampling",
    "DensityScoreResult",
    # Classes
    "DensityCalculator",
    # Density scoring functions
    "rscc",
    "rsr",
    "qscore",
    "ediam",
    "coverage",
    # Map preparation
    "diff_to_calc",
    "wrap_and_pad_grid",
    # Scattering factors
    "CromerMannCoeffs",
    "ScatteringFactorEntry",
    "get_scattering_factors",
    "get_scattering_factor_table",
    # Convenience functions
    "fc_density",
    # Container types
    "ResidueDoubleMap",
    "UIntDoubleMap",
    "ScatteringFactorEntryVector",
    # Exceptions
    "Error",
    "StructureError",
]


class AtomRadius:
    """Atom radius methods for density scoring."""

    FIXED = _density.AtomRadius_FIXED
    SCALED = _density.AtomRadius_SCALED
    BINNED = _density.AtomRadius_BINNED
    ADAPTIVE = _density.AtomRadius_ADAPTIVE


class RadialSampling:
    """Radial sampling strategies for Q-score computation."""

    FIXED = _density.RadialSampling_FIXED
    ADAPTIVE = _density.RadialSampling_ADAPTIVE


def _lookup_atom_radius(metric: str, radius_map: dict[str, int], name: str) -> int:
    """Resolve an atom-radius method name to its AtomRadius value.

    A bare ``radius_map[name.lower()]`` raised ``KeyError('vdw')`` on a
    misspelling: outside the typed exception hierarchy the README presents as the
    complete set to handle, and carrying no list of what would have worked.

    :param metric: Name of the calling metric, for the message.
    :param radius_map: Lower-case method name to AtomRadius value.
    :param name: The string the caller supplied.
    :returns: The AtomRadius value.
    :raises ValueError: If ``name`` matches no entry in ``radius_map``.
    """
    try:
        return radius_map[name.lower()]
    except KeyError:
        accepted = ", ".join(repr(k) for k in sorted(radius_map))
        raise ValueError(
            f"{metric} does not support atom_radius={name!r}; accepted values are {accepted}"
        ) from None


def _copy_rscc_options(options: _Any) -> _Any:
    """Return a copy of an RsccOptions so callers' objects are never mutated.

    :param options: Source options.
    :returns: An independent copy carrying the same settings.
    :raises TypeError: If ``options`` is not an RsccOptions.
    """
    if not isinstance(options, RsccOptions):
        raise TypeError(f"options must be an RsccOptions, not {type(options).__name__}")
    copied = RsccOptions()
    copied.set_atom_radius_method(options.get_atom_radius_method())
    copied.set_fixed_atom_radius(options.get_fixed_atom_radius())
    copied.set_atom_radius_scaling(options.get_atom_radius_scaling())
    return copied


def _copy_rsr_options(options: _Any) -> _Any:
    """Return a copy of an RsrOptions so callers' objects are never mutated.

    :param options: Source options.
    :returns: An independent copy carrying the same settings.
    :raises TypeError: If ``options`` is not an RsrOptions.
    """
    if not isinstance(options, RsrOptions):
        raise TypeError(f"options must be an RsrOptions, not {type(options).__name__}")
    copied = RsrOptions()
    copied.set_atom_radius_method(options.get_atom_radius_method())
    copied.set_fixed_atom_radius(options.get_fixed_atom_radius())
    copied.set_atom_radius_scaling(options.get_atom_radius_scaling())
    return copied


def _copy_coverage_options(options: _Any) -> _Any:
    """Return a copy of a CoverageOptions so callers' objects are never mutated.

    :param options: Source options.
    :returns: An independent copy carrying the same settings.
    :raises TypeError: If ``options`` is not a CoverageOptions.
    """
    if not isinstance(options, CoverageOptions):
        raise TypeError(f"options must be a CoverageOptions, not {type(options).__name__}")
    copied = CoverageOptions()
    copied.set_sigma(options.get_sigma())
    return copied


def fc_density(
    obj: _Any,
    obs_grid: _Any,
    resolution: float,
    cell: _Any,
    mask: _Any = None,
    k_sol: float = 0.35,
    b_sol: float = 46.0,
    symops: _Any = None,
    include_h: bool = False,
    n_scale_shells: int = 1,
) -> _Any:
    """Compute model electron density via Fourier synthesis.

    :param obj: Input molecule (OEMolBase or OEDesignUnit).
        Atoms without a radius are assigned Bondi radii in place, as the
        scoring functions do.
    :param obs_grid: Observed electron density grid (OESkewGrid).
    :param resolution: Resolution limit in Angstroms.
    :param cell: :class:`vallis.chem.grid.UnitCell` parameters.
    :param mask: Optional atom predicate to restrict contributing atoms.
    :param k_sol: Bulk solvent scale factor (default: 0.35 e/A^3).
    :param b_sol: Bulk solvent B-factor (default: 46.0 A^2).
    :param symops: Symmetry operators, as a semicolon-separated string, an
        iterable of SymOp, an iterable of operator strings, or None for the
        identity alone.
    :param include_h: Include hydrogen atoms (default: False).
    :param n_scale_shells: Number of per-shell scaling bins, in ``[1, 1000]``
        (default: 1). The upper bound is ``MAX_SCALE_SHELLS``: the bins partition
        the resolution range and even a 0.5 A dataset has far fewer independent
        shells, while a value near ``UINT_MAX`` sizes the shell-edge table into
        tens of gigabytes and at ``UINT_MAX`` itself wraps it to zero.
    :returns: OESkewGrid with computed model density.
    :raises TypeError: If ``symops`` is neither a string nor an iterable of
        SymOp or operator strings.
    :raises vallis.chem.grid.SymOpError: If an operator string cannot be parsed.
    :raises vallis.chem.grid.GridError: If ``resolution`` is not finite and
        positive, if ``n_scale_shells`` is outside ``[1, 1000]``, if
        ``obs_grid``'s spacing is at or above twice a cell edge, or if the
        resolution and the cell together need a Miller-index box of more than
        2e8 points.
    :raises vallis.chem.grid.CellError: If ``cell`` is invalid or is not
        orthorhombic.
    """
    if symops is None:
        symops = [_SymOp()]  # Identity only
    elif isinstance(symops, str):
        symops = list(_SymOp.parse_all(symops))
    elif isinstance(symops, _SymOp):
        # A lone SymOp is not iterable, so it would reach the generic message below
        # and be reported as "not SymOp" -- a type this function does accept, inside
        # a sequence. Name the wrapping the caller has to do instead.
        raise TypeError("symops must be a sequence of SymOp, not a single SymOp; pass [symops]")
    elif isinstance(symops, (bytes, bytearray)):
        # bytes and bytearray iterate as ints, so the per-element check below would
        # report "not int" for input the caller never wrote as integers.
        raise TypeError(f"symops must be a str, not {type(symops).__name__}; decode it first")
    else:
        try:
            elements = list(symops)
        except TypeError:
            raise TypeError(
                "symops must be a string, an iterable of SymOp, or an iterable of "
                f"operator strings, not {type(symops).__name__}"
            ) from None
        # A list of operator strings is the shape this docstring describes, so
        # accept it here rather than letting SymOpVector reject it with a raw SWIG
        # overload dump. parse_all is the same path the bare-string branch takes.
        normalized = []
        for element in elements:
            if isinstance(element, _SymOp):
                normalized.append(element)
            elif isinstance(element, str):
                normalized.extend(_SymOp.parse_all(element))
            else:
                raise TypeError(
                    f"symops entries must be SymOp or str, not {type(element).__name__}"
                )
        symops = normalized

    calc = DensityCalculator(cell, _SymOpVector(symops))
    return calc.calculate(obj, obs_grid, resolution, mask, k_sol, b_sol, include_h, n_scale_shells)


def rscc(
    obj: _Any,
    grid: _Any,
    resolution: float,
    mask: _Any = None,
    calc_grid: _Any = None,
    atom_radius: _Any = None,
    options: _Any = None,
) -> _Any:
    """Real-Space Correlation Coefficient.

    :param obj: Input molecule.
    :param grid: Observed electron density map.
    :param resolution: Resolution in Angstroms.
    :param mask: Optional atom predicate.
    :param calc_grid: Optional pre-computed calculated density.
    :param atom_radius: Atom radius method, as an AtomRadius enum value or one of
        the strings ``"fixed"``, ``"scaled"``, ``"binned"`` (case-insensitive).
        ``"adaptive"`` is not accepted: rscc has no adaptive radius model.
    :param options: RsccOptions configuration object. Never mutated.
    :returns: DensityScoreResult with RSCC values.
    :raises ValueError: If ``atom_radius`` is a string naming no supported method,
        including ``"adaptive"``.
    :raises RuntimeError: If ``atom_radius`` is ``AtomRadius.ADAPTIVE``, or if
        ``options`` carries it. The two spellings of the same rejection raise
        different types because they are found in different places: the string is
        resolved against a table here, where "no such method" is a ValueError,
        while the enum value is a real method that this metric does not implement
        and is refused by the C++ layer, whose ``std::invalid_argument`` surfaces
        as RuntimeError like every other option-value rejection.
    """
    if options is None:
        options = RsccOptions()
    if atom_radius is not None:
        if isinstance(atom_radius, str):
            # Three entries, not four: rscc has no adaptive radius model and the
            # enum path rejects AtomRadius.ADAPTIVE, so omitting it here is the
            # agreeing behavior rather than an oversight.
            radius_map = {
                "fixed": AtomRadius.FIXED,
                "scaled": AtomRadius.SCALED,
                "binned": AtomRadius.BINNED,
            }
            atom_radius = _lookup_atom_radius("rscc", radius_map, atom_radius)
        # Copy: mutating the caller's options object would leak this call's
        # settings into their next call.
        options = _copy_rscc_options(options)
        options.set_atom_radius_method(atom_radius)
    return _density.rscc(obj, grid, resolution, mask, calc_grid, options)


def rsr(
    obj: _Any,
    grid: _Any,
    resolution: float,
    mask: _Any = None,
    calc_grid: _Any = None,
    atom_radius: _Any = None,
    options: _Any = None,
) -> _Any:
    """Real-Space R-Factor.

    :param obj: Input molecule.
    :param grid: Observed electron density map.
    :param resolution: Resolution in Angstroms.
    :param mask: Optional atom predicate.
    :param calc_grid: Optional pre-computed calculated density.
    :param atom_radius: Atom radius method, as an AtomRadius enum value or one of
        the strings ``"fixed"``, ``"scaled"``, ``"binned"``, ``"adaptive"``
        (case-insensitive).
    :param options: RsrOptions configuration object. Never mutated.
    :returns: DensityScoreResult with RSR values.
    :raises ValueError: If ``atom_radius`` is a string naming no supported method.
    """
    if options is None:
        options = RsrOptions()
    if atom_radius is not None:
        if isinstance(atom_radius, str):
            radius_map = {
                "fixed": AtomRadius.FIXED,
                "scaled": AtomRadius.SCALED,
                "binned": AtomRadius.BINNED,
                "adaptive": AtomRadius.ADAPTIVE,
            }
            atom_radius = _lookup_atom_radius("rsr", radius_map, atom_radius)
        # Copy: mutating the caller's options object would leak this call's
        # settings into their next call.
        options = _copy_rsr_options(options)
        options.set_atom_radius_method(atom_radius)
    return _density.rsr(obj, grid, resolution, mask, calc_grid, options)


def qscore(
    obj: _Any, grid: _Any, resolution: float, mask: _Any = None, options: _Any = None
) -> _Any:
    """Q-Score (Pintilie et al., 2020).

    :param obj: Input molecule.
    :param grid: Observed electron density map.
    :param resolution: Resolution in Angstroms.
    :param mask: Optional atom predicate.
    :param options: QScoreOptions configuration.
    :returns: DensityScoreResult with Q-score values.
    """
    if options is None:
        options = QScoreOptions()
    return _density.qscore(obj, grid, resolution, mask, options)


def ediam(obj: _Any, grid: _Any, resolution: float, mask: _Any = None) -> _Any:
    """Electron Density Index Averaged, Modified (EDIAm).

    :param obj: Input molecule.
    :param grid: Observed electron density map.
    :param resolution: Resolution in Angstroms.
    :param mask: Optional atom predicate.
    :returns: DensityScoreResult with EDIAm values in [0, 1].
    """
    return _density.ediam(obj, grid, resolution, mask)


def coverage(
    obj: _Any,
    grid: _Any,
    sigma: float | None = None,
    mask: _Any = None,
    options: _Any = None,
) -> _Any:
    """Coverage: fraction of atoms observed in density.

    :param obj: Input molecule.
    :param grid: Observed electron density map.
    :param sigma: Number of standard deviations above mean. When None, the
        value carried by ``options`` is used. An explicit value overrides it.
    :param mask: Optional atom predicate.
    :param options: CoverageOptions configuration object. Never mutated.
    :returns: DensityScoreResult with coverage fractions.
    """
    if options is None:
        options = CoverageOptions()
    if sigma is not None:
        options = _copy_coverage_options(options)
        options.set_sigma(sigma)
    return _density.coverage(obj, grid, mask, options)


def diff_to_calc(obs_grid: _Any, diff_grid: _Any) -> _Any:
    """Derive calculated density from observed and difference maps.

    :param obs_grid: Observed density map (2mFo-DFc).
    :param diff_grid: Difference density map (mFo-DFc).
    :returns: New OESkewGrid with calculated density.
    """
    return _density.diff_to_calc(obs_grid, diff_grid)


def wrap_and_pad_grid(
    grid: _Any,
    mol: _Any,
    cell_a: float,
    cell_b: float,
    cell_c: float,
    padding: float = 3.0,
) -> _Any:
    """Translate molecule into unit cell and pad grid if needed.

    :param grid: CCP4 unit-cell grid.
    :param mol: Molecule to wrap (modified in-place).
    :param cell_a: Unit cell dimension a (Angstroms). Must be finite and positive.
    :param cell_b: Unit cell dimension b (Angstroms). Must be finite and positive.
    :param cell_c: Unit cell dimension c (Angstroms). Must be finite and positive.
    :param padding: Extra margin around atoms (Angstroms).
    :returns: A padded grid, or the original grid when no padding is needed.
        Never ``None``: the C++ function returns a null grid to mean "no padding
        was needed", and this wrapper substitutes the original.
    :raises StructureError: If the molecule contains no heavy atoms.
    :raises vallis.chem.grid.CellError: If any cell edge is zero, negative, or
        non-finite. The wrap uses ``fmod`` against each edge, which is NaN for a
        zero divisor and previously filled the padded grid with NaN voxels. Also
        if an edge does not round to ``n_i`` or ``n_i - 1`` of that axis's node
        intervals, to within the allowance made for float node coordinates: the
        padded grid is filled by sampling this one periodically, which needs the
        grid to tile the cell it is given.
    """
    result = _density.wrap_and_pad_grid(grid, mol, cell_a, cell_b, cell_c, padding)
    return result if result is not None else grid


def get_scattering_factor_table() -> tuple[_Any, int]:
    """Get the full scattering factor table.

    :returns: Tuple of (table_entries, count).
    """
    entries = _density._get_scattering_factor_table_vec()
    return entries, len(entries)
