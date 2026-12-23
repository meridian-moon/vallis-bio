# vallis-bio

Protein structure health checks on the
[OpenEye Toolkits](https://www.eyesopen.com/), as one C++ library
(`libvallis_bio`) with Python bindings built with SWIG. Molecules created
with `openeye.oechem` in Python pass to C++ without serialization.

vallis-bio provides the **health** module, `vallis.bio.health` in Python and
`vallis::bio::health` in C++. Its checks compare bond lengths
and bond angles with Engh & Huber (2001) targets, classify Ramachandran and
peptide omega torsions, and report missing heavy atoms, chain breaks, CA atoms
modeled in the D form, C-beta deviation and buried polar atoms that make no
hydrogen bond. Two metal checks, `metal_coordination` and
`metal_ligand_residues`, compare metal sites with MetalCoord's statistics from
the Crystallography Open Database and check the residues that coordinate them.

The health module builds on vallis-chem's health framework
(`vallis.chem.health`, `vallis::chem::health`). vallis-bio links the one shared
`libvallis_chem` that vallis-chem ships and `%import`s its SWIG interfaces, so
every result is a `vallis.chem.health.Result`, and
protein checks and vallis-chem's checks mix freely in one suite. The
`structure_doctor` command runs the protein suites together with everything the
`mol_doctor` command offers.

The **annotation** module, `vallis.bio.annotation` in Python and
`vallis::bio::annotation` in C++, reads UniProtKB entries and annotates a
structure from them with vallis-chem's `annotation` types: active and binding
sites, domains, variants and the differences between the structure's chains and
the UniProtKB sequence.

The **density** module, `vallis.bio.density` in Python and
`vallis::bio::density` in C++, computes model electron density by Fourier
synthesis and scores a model against an experimental map: RSCC, RSR, Q-score,
EDIAm and coverage. It comes from maptitude 0.6.5 and builds on vallis-chem's
`grid` module (`vallis.chem.grid`, `vallis::chem::grid`) for unit cells,
symmetry operators, map I/O and grid sampling.

vallis-bio starts at version 0.1.0 and is built from the protein half of
oehealth 0.4.0. See [CHANGELOG.md](CHANGELOG.md).

## Install from PyPI

PyPI has wheels for Python 3.11 and newer on Linux (x86_64, aarch64), macOS
(arm64) and Windows (x86_64). OpenEye publishes their `openeye-toolkits`
dependency only on its own package index, so install it from that index alone
first, then install vallis-bio from PyPI (which brings vallis-chem with it).
`--upgrade` keeps an older openeye-toolkits already in the venv from making
the first command a no-op:

```bash
pip install --upgrade "openeye-toolkits>=2026.1" --index-url https://pypi.anaconda.org/openeye/simple
pip install vallis-bio
```

## Prerequisites

- A vallis-chem checkout, built, at `../vallis-chem` (see its README)
- OpenEye C++ SDK (headers; the libraries come from the Python wheel below)
- OpenEye Python Toolkits (`openeye-toolkits`), installed in the interpreter
  that builds and runs vallis-bio. vallis-bio links the shared libraries that
  wheel ships, and configuring fails when it is not found.
- CMake >= 3.26
- SWIG >= 4.4.1, the same SWIG vallis-chem was built with (4.5.1 here)
- Python >= 3.11

## Install and build

### 1. Build vallis-chem

Follow vallis-chem's README: create its `.venv`, configure through its
`CMakeUserPresets.json`, build, and install it with
`uv pip install --config-settings editable_mode=compat -e python/`. The build
stages the SDK (headers, `.i` files and a CMake package) that vallis-bio
compiles against.

### 2. Create vallis-bio's environment and build it

vallis-bio has its own virtual environment with the same packages, plus an
editable install of vallis-chem from the sibling checkout. Install
`openeye-toolkits` into it from OpenEye's package index alone, then pytest and
the command line dependencies (click, rich, rich-click) from PyPI:

```bash
uv venv --python 3.12
uv pip install openeye-toolkits --index-url https://pypi.anaconda.org/openeye/simple
uv pip install pytest click rich rich-click
uv pip install --config-settings editable_mode=compat -e ../vallis-chem/python
```

Configure through a `CMakeUserPresets.json` (gitignored) that inherits a
tracked preset and points `Python3_EXECUTABLE` at the virtual environment's
interpreter. The tracked presets carry no machine paths; they read
`OPENEYE_ROOT` and `Python3_EXECUTABLE` from the environment when the user
presets do not set them.

```json
{
    "version": 6,
    "configurePresets": [
        {
            "name": "local",
            "inherits": "debug",
            "cacheVariables": {
                "OPENEYE_ROOT": "/path/to/openeye/toolkits",
                "Python3_EXECUTABLE": "${sourceDir}/.venv/bin/python"
            }
        }
    ],
    "buildPresets": [
        { "name": "local", "configurePreset": "local" }
    ]
}
```

```bash
cmake --preset local
cmake --build --preset local
uv pip install --config-settings editable_mode=compat -e python/
```

Configuring runs `Python3_EXECUTABLE` to ask `vallis.chem.get_cmake_dir()`
where vallis-chem's CMake package is and which version `vallis.chem` reports,
and finds `VallisChem` there with an exact match to that version, so the SDK
must come from the same build as the package. It fails with a message when
`vallis.chem` cannot be imported from that interpreter or its SDK is stale.
The build writes the extensions (`_health_ext`, `_annotation_ext`,
`_density_ext`), their SWIG proxies and `libvallis_bio` into `python/vallis/bio/`. The editable install puts `python/`
on the path, so build first.

`editable_mode=compat` is required, for this package and for vallis-chem's,
because `python/pyproject.toml` builds with setuptools, whose default editable
mode installs an import-hook finder instead of a path entry. Python imports
through that finder, but mypy and other static tools cannot follow it and do
not find the PEP 420 `vallis` namespace package at all, so vallis-bio's type
checking cannot see vallis-chem's types. Compat mode writes a plain `.pth`
entry for each checkout's `python/`, which every tool reads, and the two
directories then form the one `vallis` namespace.

### 3. Rebuild

Rebuilding vallis-chem refreshes `libvallis_chem` and `_sdk/` in place, and
vallis-bio picks up the new library at its next import. vallis-bio needs a
rebuild only when vallis-chem's headers or `.i` files change.

### Run the tests

```bash
ctest --test-dir build/debug --output-on-failure
.venv/bin/python -m pytest tests/python -q
```

The golden command line tests (`tests/python/health/test_cli_golden.py`)
compare `structure_doctor check` with reports oehealth 0.4.0 recorded. The
reports live in vallis-chem's `docs/migration/golden`, so these tests need the
vallis-chem checkout at `../vallis-chem`. The `metal_coordination` and
`metal_ligand_residues` nodes are removed before the comparison, since oehealth
had neither check.

`tests/python/health/test_generate_engh_huber.py` regenerates the
Engh & Huber table from the full `standard_geometry.cif` when it can find it
(see [Reference data](#reference-data)), and is skipped otherwise.

Lint and type checks (clang-tidy reads the build's `compile_commands.json`):

```bash
bash scripts/lint_cpp.sh build/debug
ruff check .
mypy --python-executable .venv/bin/python
```

### CMake options

| Option | Default | Description |
|--------|---------|-------------|
| `VALLIS_BIO_BUILD_TESTS` | ON | Build the C++ tests |
| `VALLIS_BIO_BUILD_PYTHON` | ON | Build the Python SWIG bindings |
| `VALLIS_BIO_UNIVERSAL2` | OFF | Build a macOS universal2 binary |
| `VALLIS_BIO_USE_STABLE_ABI` | ON | Use the Python stable ABI (abi3) |

## health

Every check takes a molecule as given: nothing is added or changed. The valence
check nested in the protein suites needs implicit hydrogen counts, which
OpenEye's readers assign by default.

```python
from openeye import oechem
from vallis.bio import health
from vallis.chem import health as chem_health

mol = oechem.OEGraphMol()
oechem.OEReadMolecule(oechem.oemolistream("tests/data/1crn.pdb"), mol)

result = health.protein_health_suite().run(mol)
for child in result.children:
    print(child.assessment, child.status, [(m.name, m.value) for m in child.metrics])

report = result.to_dict()  # the same content as chem_health.to_json(result)
```

The same in C++:

```cpp
#include "vallis/bio/health.h"
#include "vallis/chem/health.h"

OEChem::OEGraphMol mol;
OEChem::oemolistream stream("tests/data/1crn.pdb");
OEChem::OEReadMolecule(stream, mol);
const vallis::chem::health::Result result =
    vallis::bio::health::protein_health_suite()->Run(mol);
std::cout << vallis::chem::health::to_json(result) << std::endl;
```

Each check also runs on its own, for example
`health.RamachandranAssessment().run(mol)`, and takes an options
struct where it has settings (`BondLengthOptions`, `BondAngleOptions`,
`MissingAtomOptions`, `ChainBreakOptions`, `CbetaDeviationOptions`,
`BuriedUnsatisfiedHBondOptions`, `MetalCoordinationOptions`,
`MetalLigandResidueOptions`). Python methods are snake_case (`run`,
`get_name`, `get_options`); the C++ methods keep their PascalCase names. A
`chem_health.Suite` built in Python can hold vallis-bio's checks next to
vallis-chem's:

```python
suite = chem_health.Suite(
    "my_checks", "Ramachandran and clashes",
    [health.RamachandranAssessment(), chem_health.ClashAssessment()],
)
```

`protein_geometry_suite()` runs `bond_lengths`, `bond_angles`, `clashes`,
`valence` and `ramachandran`. `protein_health_suite()` runs that suite and then
nine checks:

- `missing_atoms`: heavy atoms missing from standard amino-acid residues, from
  the atom names of the generated Engh & Huber tables.
- `atom_integrity` (vallis-chem's): atoms closer than 0.5 angstroms, atom names
  repeated within a residue, and non-finite coordinates, all errors.
- `chain_breaks`: consecutive standard residues of a chain whose C and N are
  2.5 angstroms or more apart.
- `peptide_omega`: cis and twisted peptides, classified as MolProbity's
  omegalyze does; a cis peptide before a proline is information.
- `ca_chirality`: CA atoms with a negative signed chiral volume (D form), an
  error.
- `cbeta_deviation`: CB atoms 0.25 angstroms or more from the ideal position of
  MolProbity's cbetadev construction.
- `buried_unsatisfied_hbonds`: buried polar atoms of standard residues
  (solvent-accessible area of 1.0 square angstrom or less, by the
  Shrake-Rupley method with ProtOr radii and waters left out of the burial
  calculation) that make no hydrogen bond under the HBPLUS criteria
  (McDonald, I. K. & Thornton, J. M. (1994). Satisfying hydrogen bonding
  potential in proteins. J. Mol. Biol. 238, 777-793). An atom with no bond
  even under their relaxed criteria is a warning; one with only a relaxed bond
  is listed as information. Waters in the file count as partners, so a
  structure deposited without waters reports more atoms.
- `metal_coordination`: names each metal site's motif and reports a
  coordination number outside the motif's range or the metal's usual range, an
  irregular or unexpected polyhedron, and metal-ligand distances far from
  MetalCoord's (see [Metal sites](#metal-sites)).
- `metal_ligand_residues`: amino-acid donors of a metal site that cannot
  coordinate as modeled (disulfide-bonded, covalently modified, protonated, or
  an implausible donor atom), plus donor-side geometry listed as information.

Missing atoms and chain breaks are warnings by default, for screening a
structure before docking or simulation.
`protein_health_suite(chem_health.Severity_INFO)` lists them without
changing the status, for validating a model. A structure read from a file can
be passed as is; after deleting atoms in memory, call
`oechem.OEAssignMDLHydrogens` first, or the valence check reports the atom
where a truncated side chain now ends. A measurement that cannot be computed,
such as an angle at two coincident atoms or any value from a non-finite
coordinate, is skipped and not counted; `atom_integrity` reports its cause.

Findings, `FindingIndex`, `annotate_molecule` and the optional
`vallis.chem.health.view` drawing module are vallis-chem's and work the same
on protein results; vallis-chem's README describes them. Protein findings add
`missing_atom_names` on `missing_atoms` findings, the ideal CB position as the
point `ideal_cb` on `cbeta_deviation` findings, and the nearest candidate
partner (role `AtomRole_PARTNER`) on `buried_unsatisfied_hbonds` findings.

### Metal sites

Sites are single-atom Na, K, Mg, Ca, Mn, Fe, Co, Ni, Cu and Zn residues and the
iron of heme (HEM, HEC, HEA, HEB) and iron-sulfur (SF4, FES, F3S) groups, one
per conformer view. Ligands come from MetalCoord 0.2.7's ligand finder.
A scoped metal in any other multi-atom group, such as a small-molecule complex
read from an SDF file, is counted in `n_skipped_cofactor` and not assessed, so
such a complex on its own is NOT_APPLICABLE.

`metal_coordination` gives each site an information finding naming its motif
(for example `Zn structural Cys4`, `EF-hand Ca` or `type 1 (blue) Cu`), its
coordination number and its best-fitting ideal polyhedron. A coordination
number outside the motif's range, or outside the range of the metal's COD
sites when no motif matches, is a warning. So is a best Procrustes distance
above 0.3 (an irregular polyhedron), and so is a metal-ligand distance more than
4 standard deviations from the nearest MetalCoord distance mode. Standard
deviations below 0.05 angstroms are raised to 0.05, since some modes are
narrower than 0.01. A well-fitting polyhedron that neither the motif nor, when
no motif matches, the metal's usual polyhedra include is information. Carbon
ligands, which MetalCoord's finder keeps beside a bidentate carboxylate, are
not counted; neither is the far second oxygen of a carboxylate that binds
through one oxygen. The axial Met of a type 1 Cu site is not
distance-checked, since its long bond is real. Heme and iron-sulfur sites get
no coordination-number or polyhedron findings, and their porphyrin-N and
cluster-S distances are not checked, since that geometry is the cofactor's.

`metal_ligand_residues` reports a Cys SG that is also in a disulfide and a
donor with a bond its residue's topology does not explain as errors, and a
hydrogen on a His ring N, Cys SG or carboxylate O, or an implausible donor such
as a Lys NZ, as warnings. It also measures the His ring plane and axis, the Cys
CB-SG-metal angle, the carboxylate plane and the Met CG-SD-metal and
CE-SD-metal angles; these findings are information by default.

## annotation

`annotation` turns a UniProtKB entry into a vallis-chem `AnnotationSet` for a
structure. `UniProtEntry` parses the JSON that the UniProt REST API returns
(`FromJson` for text, `FromFile` for a plain or gzip-compressed file).
`UniProtAnnotator` adds the entry's sequence as the reference
`UniProtKB:<accession>`, aligns each chain of the structure to it with
vallis-chem's `align_to_reference`, converts the entry's features to
annotations on reference-sequence ranges (so a feature keeps its full extent
whatever part of it the structure holds) and, with `annotate_differences`,
annotates each chain's differences from the reference. Each annotation carries
provenance (source `UniProtKB`, the entry version, ECO evidence codes and
PubMed references). A `UniProtAnnotationReport` says which chains were aligned
and with what identity and coverage, which chains were skipped and why, and
which features were not converted.

The fetch helper is Python only. `fetch_uniprot_entry` downloads one entry's JSON
from `https://rest.uniprot.org/uniprotkb/<accession>.json`, optionally caching
it under `cache_dir`; `load_uniprot_entry` fetches and parses it. A failed
download raises `UniProtFetchError`, as does a response that is not a UniProtKB
entry (such as a proxy's error page), which is never cached.

```python
from vallis.bio.annotation import load_uniprot_entry

# Needs network access; cache_dir keeps the JSON for the next run
entry = load_uniprot_entry("P0DTD1", cache_dir="uniprot-cache")
isoform = load_uniprot_entry("P00533-2", cache_dir="uniprot-cache")
```

The rest runs offline on the committed fixtures, from the repository root:

```python
from openeye import oechem

from vallis.bio.annotation import UniProtAnnotator, UniProtAnnotatorOptions, UniProtEntry
from vallis.chem.annotation import AnnotationSet, StringVector

entry = UniProtEntry.FromFile("tests/data/uniprot/P0DTD1.json.gz")

mol = oechem.OEGraphMol()
oechem.OEReadMolecule(oechem.oemolistream("tests/data/6LU7.pdb"), mol)

options = UniProtAnnotatorOptions()
options.feature_types = StringVector(["Active site", "Binding site"])
result = UniProtAnnotator(options).Annotate(mol, entry)

# AnnotateInto(mol, entry, isoform_or_None, annotation_set) adds to a set you already hold.

for chain in result.report.aligned:
    print("aligned", chain.chain, chain.reference_id, chain.identity, chain.coverage)
for chain in result.report.skipped_chains:
    print("skipped chain", chain.chain, chain.reason)
for feature in result.report.skipped_features:
    print("skipped feature", feature.feature, feature.reason)

# The entry covers the whole polyprotein, so the set holds every site of all its proteins
sites = result.set.find(kind="site", type="catalytic")
print(len(result.set), "annotations,", len(sites), "catalytic sites")
for site in sites[5:7]:  # the 3CL-PRO (nsp5) sites, which 6LU7 chain A holds
    print(site.GetId(), site.GetLabel())

text = result.set.to_json()  # vallis-chem's JSON writer; JsonWriteOptions filters it
assert len(AnnotationSet.from_json(text)) == len(result.set)
```

In Python, each access to `result.set` or `result.report` returns a copy, so
bind `s = result.set` once and change `s`; `result.set.Add(...)` changes a copy
that is then thrown away.

With an isoform selected, features are carried from the canonical sequence to
the isoform. A feature that crosses where the isoform ends or differs keeps its
mapped part and is marked `partial`; one wholly outside the isoform is skipped
(`not present in isoform`). Variant features state the canonical's residues, so
an `Alternative sequence` is skipped (`describes an isoform of the canonical
sequence`), as is a natural variant, mutagenesis or conflict that is partial or
whose residues the isoform does not have (`reference residues differ in
isoform`). Offline, from the repository root, EGFR isoform 2 (405 residues)
against the 1IVO extracellular-domain structure:

```python
from collections import Counter

from openeye import oechem

from vallis.bio.annotation import UniProtAnnotator, UniProtEntry

egfr = UniProtEntry.FromFile("tests/data/uniprot/P00533.json.gz")
isoform = UniProtEntry.FromFile("tests/data/uniprot/P00533-2.json.gz")
mol = oechem.OEGraphMol()
oechem.OEReadMolecule(oechem.oemolistream("tests/data/mmcif/1ivo.cif.gz"), mol)

result = UniProtAnnotator().Annotate(mol, egfr, isoform)
report, s = result.report, result.set  # bind once: each access copies
for chain in report.aligned:
    print("aligned", chain.chain, chain.reference_id, f"{chain.identity:.3f}")

# The mature chain, 25..1210 of the canonical, keeps 25..405 on the isoform
for region in s.find(kind="region"):
    if region.HasProperty("partial"):
        target = region.GetTargets()[0]
        print(f"partial {region.GetType()} {target.begin}..{target.end} {region.GetLabel()}")

for reason, count in sorted(Counter(f.reason for f in report.skipped_features).items()):
    print(count, "skipped:", reason)
```

It prints:

```text
aligned A UniProtKB:P00533-2 0.997
aligned B UniProtKB:P00533-2 0.997
partial chain 25..405 Epidermal growth factor receptor
partial topological_domain 25..405 Extracellular
partial repeat 390..405 Approximate
partial strand 405..405
6 skipped: describes an isoform of the canonical sequence
220 skipped: not present in isoform
```

The same in C++:

```cpp
#include "vallis/bio/annotation.h"

using namespace vallis::bio::annotation;

const UniProtEntry entry = UniProtEntry::FromFile("tests/data/uniprot/P0DTD1.json.gz");

OEChem::OEGraphMol mol;
// ... read 6LU7.pdb into mol

UniProtAnnotatorOptions options;
options.feature_types = {"Active site", "Binding site"};
const AnnotationResult result = UniProtAnnotator(options).Annotate(mol, entry);
// result.set is a vallis::chem::annotation::AnnotationSet; result.report lists
// the aligned and skipped chains and the skipped features.

const std::string text = vallis::chem::annotation::to_json(result.set);

// With an isoform entry, or into a set you already hold:
//   Annotate(mol, entry, isoform_entry)
//   AnnotateInto(mol, entry, &isoform_entry, set)   // pass nullptr for no isoform
```

Limits: `FromFile` reads at most `UNIPROT_MAX_ENTRY_BYTES` (64 MiB) of text, after
decompression, and throws `std::runtime_error` (`RuntimeError` in Python) beyond
that. Annotating from an isoform aligns only the part where it differs from
the canonical sequence and refuses one whose alignment would need more than
`ISOFORM_ALIGNMENT_MAX_CELLS` (25 million) cells; that and an isoform the
canonical entry does not list throw `std::invalid_argument` (`ValueError` in
Python), as does text that is not a UniProtKB entry.

## density

`density` computes the electron density a model implies and scores how well it
fits an experimental map. `fc_density` runs a Fourier synthesis with
Cromer-Mann scattering factors, symmetry expansion, a bulk solvent correction
and optional per-shell amplitude scaling. `rscc`, `rsr`, `qscore`, `ediam` and
`coverage` each return a `DensityScoreResult` with an overall score and
per-residue and per-atom scores. Molecules are OpenEye molecules and maps are
`openeye.oegrid.OESkewGrid` objects. The module is maptitude 0.6.5 folded into
vallis-bio; its numerical behavior is unchanged.

```python
from openeye import oechem
from vallis.bio import density
from vallis.chem import grid

mol = oechem.OEGraphMol()
oechem.OEReadMolecule(oechem.oemolistream("tests/data/density/340d.cif"), mol)

# read_map places the grid on the origin the file declares; oegrid.OEReadGrid
# ignores that record.
obs_grid, symops = grid.read_map("tests/data/density/340d_2fofc.ccp4")

# get_unit_cell reports the grid's edges and angles. The cell here is built with
# 90 degree angles because only orthorhombic cells are supported.
edges = grid.get_unit_cell(obs_grid)
cell = grid.UnitCell(edges.a, edges.b, edges.c, 90.0, 90.0, 90.0)

# Pad the map so it covers the model, then calculate the density to score against.
padded = density.wrap_and_pad_grid(obs_grid, mol, edges.a, edges.b, edges.c)
calc_grid = density.fc_density(mol, padded, 1.60, cell, symops=symops)

result = density.rscc(mol, padded, 1.60, calc_grid=calc_grid)
print(f"Overall RSCC: {result.overall:.3f}")  # 0.969
```

The same in C++:

```cpp
#include <iostream>
#include <memory>

#include <oechem.h>
#include <oegrid.h>

#include "vallis/bio/density.h"
#include "vallis/chem/grid.h"

namespace density = vallis::bio::density;
namespace grid = vallis::chem::grid;

OEChem::OEGraphMol mol;
// ... read 340d.cif into mol

const grid::MapFile map = grid::read_map("tests/data/density/340d_2fofc.ccp4");
const grid::UnitCellParams edges = grid::get_unit_cell(*map.grid);
const grid::UnitCell cell(edges.a, edges.b, edges.c, 90.0, 90.0, 90.0);

std::unique_ptr<OESystem::OESkewGrid> padded(
    density::wrap_and_pad_grid(*map.grid, mol, edges.a, edges.b, edges.c));
// wrap_and_pad_grid returns nullptr when the map already covers the model.
const OESystem::OESkewGrid& obs = padded ? *padded : *map.grid;
density::DensityCalculator calc(cell, grid::SymOp::ParseAll(map.symops));
std::unique_ptr<OESystem::OESkewGrid> calc_grid(calc.Calculate(mol, obs, 1.60));

const density::DensityScoreResult result =
    density::rscc(mol, obs, 1.60, nullptr, calc_grid.get());
std::cout << "Overall RSCC: " << result.overall << std::endl;
```

> **Orthorhombic cells only.** `DensityCalculator` and `fc_density` support
> orthorhombic unit cells (all angles 90 degrees). Monoclinic and triclinic
> cells raise `CellError`. General lattice support is planned.

The scoring functions take `mask=`, an OpenEye atom predicate that restricts
the atoms scored. `rscc`, `rsr`, `qscore` and `coverage` take `options=`
(`RsccOptions`, `RsrOptions`, `QScoreOptions`, `CoverageOptions`; `AtomRadius`
and `RadialSampling` pick the radius model and the Q-score sampling). `rscc`
and `rsr` also take `calc_grid=` and `atom_radius=` (an `AtomRadius` value or
`"fixed"`, `"scaled"` or `"binned"`). `AtomRadius.ADAPTIVE` is for `rsr` only.
`coverage` takes no resolution.

Errors are typed. `vallis.bio.density.StructureError` derives from
`vallis.bio.density.Error`. Grid, cell and symmetry failures raise
`vallis.chem.grid.GridError`, `CellError` and `SymOpError`, which derive from
`vallis.chem.grid.Error`. The two bases share no parent, so catch both to
handle every typed failure.

### From maptitude

`vallis.bio.density` and `vallis.chem.grid` replace the `maptitude` package.
Classes, free functions and constants keep maptitude's names. Python methods
become snake_case, so `UnitCell.Volume()` is `UnitCell.volume()`,
`SymOp.ParseAll` is `SymOp.parse_all` and `DensityCalculator.Calculate` is
`DensityCalculator.calculate`. In C++ the methods keep their PascalCase names.
Modules move as follows.

| maptitude | vallis |
|---|---|
| `Grid.h` | `vallis/chem/grid/grid.h` (`vallis::chem::grid`, `vallis.chem.grid`) |
| `GridOps.h`, except `diff_to_calc`, `wrap_and_pad_grid` and `PAD_INTERVAL_COUNT_TOL` | `vallis/chem/grid/grid_ops.h` |
| `MapIO.h` (`read_map`, `write_map`) | `vallis/chem/grid/map_io.h` |
| `detail/MapIOHelpers.h` | `vallis/chem/grid/detail/map_io_helpers.h` (internal) |
| `UnitCell.h` | `vallis/chem/grid/unit_cell.h` |
| `SymOp.h` | `vallis/chem/grid/symop.h` |
| `Error.h`: `GridError`, `CellError`, `SymOpError` | `vallis/chem/grid/error.h` |
| `ScatteringFactors.h` | `vallis/bio/density/scattering_factors.h` (`vallis::bio::density`, `vallis.bio.density`) |
| `DensityCalculator.h`: `DensityCalculator` (Python's `fc_density` wraps it) | `vallis/bio/density/density_calculator.h` |
| `DensityCalculator.h`: `detail::MillerIndex`, `detail::GenerateMillerIndices` | `src/density/detail/miller.h` (internal; the function becomes `detail::generate_miller_indices`) |
| `diff_to_calc`, `wrap_and_pad_grid`; `PAD_INTERVAL_COUNT_TOL` (C++ only) | `vallis/bio/density/map_ops.h` |
| `Metric.h`: `rscc`, `rsr`, `qscore`, `ediam`, `coverage` | `vallis/bio/density/metric.h` |
| `RsccOptions.h`, `RsrOptions.h`, `QScoreOptions.h`, `CoverageOptions.h` | `vallis/bio/density/options.h` |
| `DensityScoreResult.h` | `vallis/bio/density/result.h` |
| `Residue.h` | `vallis/bio/density/residue.h` |
| `Error.h`: `StructureError`; `require_usable_resolution` (C++ only) | `vallis/bio/density/error.h` |
| `SpatialIndex.h` | `src/density/detail/spatial_index.h` (internal) |
| `detail/ScoringHelpers.h` | `src/density/detail/scoring_helpers.h` (internal) |
| `maptitude.h` umbrella and version macros | dropped; `vallis/chem/grid.h` and `vallis/bio/density.h` are the umbrellas |

The maptitude base exception `MaptitudeError` becomes `vallis.bio.density.Error`
for density failures and `vallis.chem.grid.Error` for grid failures. C++ code
that used `Maptitude::` now uses `vallis::chem::grid::` or
`vallis::bio::density::`.

Results match maptitude 0.6.5 except in these cases:

- When only some of a molecule's non-hydrogen atoms have a radius, vallis-bio
  keeps those radii and gives the other atoms their element's Bondi radius;
  maptitude left the others unset. For those atoms maptitude used a generic
  radius in scaled `rscc` and `rsr` and in the solvent mask of `fc_density`, and
  returned no score from adaptive `qscore`.
- `rscc` and `rsr` raise `GridError` when `calc_grid` does not have the same
  geometry as the observed grid. maptitude compared unrelated voxels, or read
  past the end of a smaller grid.
- `interpolate_density_batch` and `interpolate_density_periodic_batch` raise
  `GridError` when the length of `points` is not three times `num_points`.
  maptitude did not check, and could crash.

### Build dependencies

PocketFFT (BSD-3-Clause), vendored in `third_party/pocketfft` without
multithreading, does the FFT, and nanoflann v1.5.5 (BSD-2-Clause), fetched at
configure time, backs the kd-tree behind the atom neighbor search. Both are
compiled into `libvallis_bio`. OpenMP is optional: when CMake finds it, the
structure-factor accumulation runs in parallel (`VALLIS_BIO_USE_OPENMP`);
otherwise the same loops run serially.

## Command line

Installing the package installs the `structure_doctor` command. `python -m
vallis.bio.health.cli` runs the same command. It is vallis-chem's
`mol_doctor` command with larger tables: `structure_doctor list` names the
protein suites and checks as well as every suite and assessment `mol_doctor`
offers, and `structure_doctor check` assesses every molecule of every file it is
given, in any format OEChem reads.

```bash
structure_doctor list
structure_doctor check tests/data/1crn.pdb                       # summary table
structure_doctor check tests/data/1crn.pdb --findings            # and a table of findings
structure_doctor check tests/data/1IEP.pdb --format json -o report.json
structure_doctor check tests/data/1crn.pdb --suite protein_geometry
structure_doctor check tests/data/1crn.pdb --completeness-severity info
structure_doctor check tests/data/1crn.pdb --annotate annotated.pdb
```

By default each molecule runs `protein_health` and then `ligand_geometry` under
one root suite named `structure_doctor`, as `oehealth check` did. A suite with
nothing to check reports NOT_APPLICABLE, so a protein, a ligand and a complex
all work without flags. `--completeness-severity info`, which `mol_doctor` does
not offer, lists missing atoms and chain breaks without changing the status.
The report formats, the other
options and the exit status are those of `mol_doctor`, described in
vallis-chem's README.

## Reference data

`src/health/data/engh_huber_2001.cpp` is generated from
`standard_geometry.cif` (NDB/wwPDB, distributed with CCP4 as
`lib/data/standard_geometry.cif`), whose amino-acid values come from Engh, R.A.
& Huber, R. (2001), International Tables for Crystallography, Vol. F. To
regenerate it:

```bash
python3 scripts/generate_engh_huber.py /path/to/standard_geometry.cif src/health/data/engh_huber_2001.cpp
```

The generated file records the SHA-256 of its source. The regeneration test in
`tests/python/health/test_generate_engh_huber.py` rebuilds the table
and requires a byte-for-byte match. It reads the source from the file named by
the `VALLIS_BIO_HEALTH_STANDARD_GEOMETRY_CIF` environment variable, or,
when that is unset, from `$CCP4/lib/data/standard_geometry.cif`. It is skipped
when neither gives a file or when the file's checksum differs from the recorded
one, and it fails when `VALLIS_BIO_HEALTH_STANDARD_GEOMETRY_CIF` names a
file that does not exist.

`src/health/data/protor_radii.cpp` holds the ProtOr radii (Tsai, J.,
Taylor, R., Chothia, C. & Gerstein, M. (1999). The packing density in proteins:
standard radii and volumes. J. Mol. Biol. 290, 253-266) of the 20 standard
residues, copied from `lib/src/classifier_protor.c` of FreeSASA 2.2.1
(Mitternacht, S. (2016). FreeSASA: An open source C library for solvent
accessible surface area calculations. F1000Research 5, 189).
`tests/data/freesasa_protor_radii.csv` and
`tests/data/freesasa_protor_reference.csv` (per-atom areas of 1crn and 1A6M)
come from FreeSASA itself; the C++ tests compare the table and the computed
areas with them. To regenerate both files, in a throwaway virtual environment
with `freesasa==2.2.1` and the FreeSASA 2.2.1 source unpacked:

```bash
python scripts/generate_freesasa_reference.py --protor-source freesasa-2.2.1/lib/src/classifier_protor.c
```

`src/health/data/metalcoord_reference.cpp` (ideal polyhedra,
metal-ligand distance modes, each metal's usual polyhedra and coordination
numbers, and covalent radii) is generated from the data of MetalCoord 0.2.7,
distributed with CCP4 9, and gemmi's covalent radii; it is MPL-2.0 (see
[License](#license)). `tests/data/metalcoord_reference.tsv` holds
MetalCoord's own ligands, coordination numbers and best polyhedra for the
metal sites of the test structures, which the C++ tests compare with. Both are
regenerated with CCP4 9's `ccp4-python` (in the `bin` directory of the CCP4
installation, for example `~/Applications/ccp4-9/bin/ccp4-python`), which
provides MetalCoord and gemmi:

```bash
ccp4-python -I scripts/generate_metal_coordination.py \
    <metalCoord data dir> src/health/data/metalcoord_reference.cpp
ccp4-python -I scripts/generate_metalcoord_fixtures.py \
    tests/data tests/data/metalcoord_reference.tsv
```

The data directory is the `data` directory of the installed `metalCoord`
package. `tests/python/health/test_generate_metal_coordination.py` and
`test_generate_metalcoord_fixtures.py` regenerate both and require a
byte-for-byte match; they find CCP4's Python at
`~/Applications/ccp4-9/bin/ccp4-python` or at the path in
`VALLIS_BIO_HEALTH_CCP4_PYTHON`, and are skipped when neither exists.

## Demo

`examples/health_demo.py` is a [marimo](https://marimo.io/) notebook
that walks through the checks, suites, findings and drawing on the structures
in `tests/data`. It needs marimo and cnotebook in the environment:

```bash
uv pip install marimo cnotebook
.venv/bin/marimo edit examples/health_demo.py
```

`.venv/bin/python examples/health_demo.py` runs every cell without
opening the editor.

## Design

The layout of vallis-chem and vallis-bio, the shared-library link between them
and the rename from oehealth are described in vallis-chem's
`docs/hyperpowers/specs/2026-12-15-vallis-repository-layout-design.md`, which
is not copied here. Decision records for the link, the module names and the
protein checks are in `docs/hyperpowers/decisions/`. The density module and
vallis-chem's `grid` module are described in
`docs/hyperpowers/specs/2026-12-18-maptitude-integration-design.md`.

## Project layout

```
include/vallis/bio/health/           Public headers (health.h includes them all and holds the version macros)
include/vallis/bio/annotation/       UniProtKB entry and annotator headers (annotation.h includes them all)
include/vallis/bio/density/          Density calculator, scoring metrics, options and results (density.h includes them all)
src/health/                          Checks, reference tables, geometry and hydrogen-bond helpers
src/annotation/                      UniProtKB parsing, feature mapping and the annotator
src/density/                         Fourier synthesis, scoring metrics, map preparation and the spatial index
swig/health.i                        SWIG interface; %imports vallis-chem's health.i
swig/annotation.i                    SWIG interface; %imports vallis-chem's annotation.i
swig/density.i                       SWIG interface; %imports vallis-chem's grid.i
third_party/pocketfft/               Vendored PocketFFT (BSD-3-Clause)
python/vallis/bio/                   The Python package and its build outputs
tests/cpp/, tests/python/            GoogleTest and pytest suites
scripts/                             Reference-data generators, C++ lint script
examples/                            The marimo demo
```

## License

MIT, except for three pieces of third-party code:

- `src/health/data/metalcoord_reference.cpp` is generated from MetalCoord's data
  and gemmi's covalent radii and is licensed under MPL-2.0, as they are.
- `third_party/pocketfft` is PocketFFT, licensed under BSD-3-Clause.
- nanoflann v1.5.5, fetched at configure time and compiled into the density module,
  is licensed under BSD-2-Clause.

Everything else in vallis-bio, including the code ported from maptitude 0.6.5
(MIT), is MIT. `THIRD_PARTY_NOTICES.txt` and `LICENSES/` carry the notices.
