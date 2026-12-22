"""Tests for the structure_doctor command line (vallis.bio.health.cli).

These are the protein cases of oehealth's CLI tests; the options and outputs
the two command lines share are tested against ``mol_doctor`` in vallis-chem.
"""

import csv
import io
import json
import subprocess
import sys
from pathlib import Path

import pytest
from click.testing import CliRunner
from openeye import oechem

from vallis.bio.health.cli import ASSESSMENTS, DEFAULT_SUITES, SUITES, main
from vallis.chem import health as chem_health
from vallis.chem.health.cli.running import build_root

DATA_DIR = Path(__file__).resolve().parents[2] / "data"
CRAMBIN = str(DATA_DIR / "1crn.pdb")
MYOGLOBIN = str(DATA_DIR / "1A6M.pdb")

# Leaf assessments of the default root, depth first.
DEFAULT_LEAVES = [
    "bond_lengths",
    "bond_angles",
    "clashes",
    "valence",
    "ramachandran",
    "missing_atoms",
    "atom_integrity",
    "chain_breaks",
    "peptide_omega",
    "ca_chirality",
    "cbeta_deviation",
    "buried_unsatisfied_hbonds",
    "metal_coordination",
    "metal_ligand_residues",
    "ligand_bond_lengths",
    "ligand_planarity",
]


@pytest.fixture(autouse=True)
def _no_forced_terminal(monkeypatch):
    """Keep rich from treating captured output as a colour terminal.

    rich reads these when each console is made, so a developer's exported
    FORCE_COLOR would otherwise colour and narrow every table under test.
    """
    monkeypatch.delenv("FORCE_COLOR", raising=False)
    monkeypatch.delenv("TTY_COMPATIBLE", raising=False)


def run(*args):
    """Invoke ``structure_doctor`` in-process; stdout and stderr stay separate."""
    return CliRunner().invoke(main, [str(arg) for arg in args])


def read_first(path):
    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(oechem.oemolistream(str(path)), mol)
    return mol


def write_molecules(path, molecules):
    stream = oechem.oemolostream(str(path))
    for mol in molecules:
        assert oechem.OEWriteMolecule(stream, mol) == oechem.OEWriteMolReturnCode_Success
    stream.close()
    return str(path)


def build(suites, assessments):
    """Return the root suite ``check`` builds for these names."""
    return build_root(
        SUITES,
        ASSESSMENTS,
        DEFAULT_SUITES,
        suites,
        assessments,
        chem_health.Severity_WARNING,
        "structure_doctor",
    )


def all_findings(node):
    yield from node["findings"]
    for child in node["children"]:
        yield from all_findings(child)


def trimmed_crambin(tmp_path):
    """Crambin without THR OG1, so missing_atoms has an INFO finding at completeness info."""
    mol = read_first(CRAMBIN)
    for atom in mol.GetAtoms(oechem.OEHasAtomName(" OG1")):
        mol.DeleteAtom(atom)
        break
    return write_molecules(tmp_path / "trimmed.pdb", [mol])


def gapped_crambin(tmp_path):
    """Crambin without residue 20, so chain_breaks sees one gap in the chain."""
    mol = read_first(CRAMBIN)
    for atom in list(mol.GetAtoms()):
        if oechem.OEAtomGetResidue(atom).GetResidueNumber() == 20:
            mol.DeleteAtom(atom)
    return write_molecules(tmp_path / "gapped.pdb", [mol])


def bfactors(path):
    return [oechem.OEAtomGetResidue(atom).GetBFactor() for atom in read_first(path).GetAtoms()]


class TestList:
    def test_names_every_suite_and_assessment(self):
        result = run("list")
        assert result.exit_code == 0, result.output
        for name in [*SUITES, *ASSESSMENTS]:
            assert name in result.stdout
        assert set(SUITES) == {"protein_health", "protein_geometry", "ligand_geometry"}
        assert len(ASSESSMENTS) == 16


class TestEntryPoints:
    def test_module_runs_list(self):
        result = subprocess.run(
            [sys.executable, "-m", "vallis.bio.health.cli", "list"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert result.returncode == 0, result.stderr
        assert "protein_health" in result.stdout
        assert "buried_unsatisfied_hbonds" in result.stdout

    @pytest.mark.parametrize(
        ("key", "factory"),
        [*SUITES.items(), *ASSESSMENTS.items()],
        ids=[*SUITES, *ASSESSMENTS],
    )
    def test_table_keys_are_the_built_names(self, key, factory):
        assert factory(chem_health.Severity_WARNING).get_name() == key


class TestRoot:
    def test_default_root_holds_protein_health_then_ligand_geometry(self):
        root = build([], [])
        assert root.get_name() == "structure_doctor"
        assert [child.get_name() for child in root.get_children()] == [
            "protein_health",
            "ligand_geometry",
        ]

    def test_named_suites_then_assessments_each_once(self):
        root = build(["protein_geometry"], ["clashes", "clashes"])
        assert [child.get_name() for child in root.get_children()] == [
            "protein_geometry",
            "clashes",
        ]

    def test_suite_and_assessment_flags_shape_the_root(self):
        result = run(
            "check",
            CRAMBIN,
            "--format",
            "json",
            "--suite",
            "protein_geometry",
            "--assessment",
            "clashes",
        )
        assert result.exit_code == 0, result.output
        root = json.loads(result.stdout)["molecules"][0]["result"]
        assert [child["assessment"] for child in root["children"]] == [
            "protein_geometry",
            "clashes",
        ]

    def test_completeness_severity_reaches_missing_atoms(self, tmp_path):
        path = trimmed_crambin(tmp_path)
        for flag, severity in [("warning", "WARNING"), ("info", "INFO")]:
            result = run(
                "check",
                path,
                "--format",
                "json",
                "--assessment",
                "missing_atoms",
                "--completeness-severity",
                flag,
            )
            root = json.loads(result.stdout)["molecules"][0]["result"]
            assert [f["severity"] for f in all_findings(root)] == [severity]

    def test_completeness_severity_reaches_chain_breaks(self, tmp_path):
        path = gapped_crambin(tmp_path)
        for flag, severity in [("warning", "WARNING"), ("info", "INFO")]:
            result = run(
                "check",
                path,
                "--format",
                "json",
                "--assessment",
                "chain_breaks",
                "--completeness-severity",
                flag,
            )
            assert result.exit_code == 0, result.output
            root = json.loads(result.stdout)["molecules"][0]["result"]
            findings = list(all_findings(root))
            assert [f["severity"] for f in findings] == [severity]
            assert findings[0]["code"] == "chain_break"


class TestCsv:
    def rows(self, *args):
        result = run("check", CRAMBIN, "--format", "csv", *args)
        assert result.exit_code == 0, result.output
        return list(csv.reader(io.StringIO(result.stdout)))

    def test_one_row_per_finding(self):
        header, *rows = self.rows()
        root = build([], [])
        expected = list(
            all_findings(json.loads(chem_health.to_json(root.run(read_first(CRAMBIN)))))
        )
        assert len(rows) == len(expected) == 10
        first = dict(zip(header, rows[0], strict=True))
        assert first["assessment"] == "bond_lengths"
        assert (first["chain"], first["residue_name"], first["residue_number"]) == (
            "A",
            "GLU",
            "23",
        )
        assert first["subject_atoms"] == "A GLU 23 CD; A GLU 23 OE1"
        assert first["partner_atoms"] == ""

    def test_formula_prefixes_are_neutralized(self, tmp_path):
        mol = read_first(CRAMBIN)
        mol.SetTitle("=1+1")
        path = write_molecules(tmp_path / "formula.oeb", [mol])
        result = run("check", path, "--format", "csv")
        assert result.exit_code == 0, result.output
        header, *rows = csv.reader(io.StringIO(result.stdout))
        assert rows
        titles = {dict(zip(header, row, strict=True))["title"] for row in rows}
        assert titles == {"'=1+1"}
        # Numeric columns stay numeric even when negative.
        deviations = [dict(zip(header, row, strict=True))["deviation"] for row in rows]
        negatives = [cell for cell in deviations if cell.startswith("-")]
        assert negatives
        assert all(float(cell) < 0 for cell in negatives)

    def test_null_values_are_empty_cells(self):
        header, *rows = self.rows()
        buried = [
            dict(zip(header, row, strict=True))
            for row in rows
            if row[3] == "buried_unsatisfied_hbonds"
        ]
        assert buried and all(row["deviation"] == "" for row in buried)

    def test_min_severity_warning_drops_info_rows(self, tmp_path):
        path = trimmed_crambin(tmp_path)
        args = ["check", path, "--format", "csv", "--completeness-severity", "info"]
        everything = run(*args)
        kept = run(*args, "--min-severity", "warning")
        assert everything.exit_code == kept.exit_code == 0
        severities = [row[5] for row in list(csv.reader(io.StringIO(everything.stdout)))[1:]]
        kept_severities = [row[5] for row in list(csv.reader(io.StringIO(kept.stdout)))[1:]]
        assert {"INFO", "WARNING"} <= set(severities)
        assert set(kept_severities) == {"WARNING"}
        assert len(kept_severities) == severities.count("WARNING")


class TestTable:
    def test_summary_has_a_row_per_leaf(self):
        result = run("check", CRAMBIN)
        assert result.exit_code == 0, result.output
        lines = result.stdout.splitlines()
        for name in DEFAULT_LEAVES:
            assert sum(1 for line in lines if f" {name} " in line) == 1, name
        assert "Findings" not in result.stdout

    def test_findings_table_respects_min_severity(self):
        result = run("check", CRAMBIN, "--findings")
        assert "A GLU 23 CD-OE1" in result.stdout
        result = run("check", CRAMBIN, "--findings", "--min-severity", "error")
        assert result.exit_code == 0, result.output
        assert "A GLU 23 CD-OE1" not in result.stdout

    def test_findings_table_min_severity_warning_drops_info(self, tmp_path):
        path = trimmed_crambin(tmp_path)
        args = ["check", path, "--findings", "--completeness-severity", "info"]
        everything = run(*args)
        kept = run(*args, "--min-severity", "warning")
        assert "INFO" in everything.stdout
        assert "WARNING" in kept.stdout
        assert "INFO" not in kept.stdout


class TestAnnotate:
    @pytest.mark.parametrize("suffix", ["pdb", "oeb"])
    def test_bfactors_match_annotate_molecule(self, tmp_path, suffix):
        out = tmp_path / f"annotated.{suffix}"
        result = run("check", CRAMBIN, "--format", "json", "--annotate", out)
        assert result.exit_code == 0, result.output
        mol = read_first(CRAMBIN)
        chem_health.annotate_molecule(mol, build([], []).run(mol))
        expected = [oechem.OEAtomGetResidue(atom).GetBFactor() for atom in mol.GetAtoms()]
        assert bfactors(out) == expected
        assert max(expected) == 2.0

    def test_by_residue_gives_every_atom_its_residues_worst_code(self, tmp_path):
        plain, grouped = tmp_path / "plain.pdb", tmp_path / "grouped.pdb"
        assert run("check", CRAMBIN, "--annotate", plain).exit_code == 0
        assert run("check", CRAMBIN, "--annotate", grouped, "--by-residue").exit_code == 0

        def by_residue(path):
            groups = {}
            for atom in read_first(path).GetAtoms():
                residue = oechem.OEAtomGetResidue(atom)
                key = (
                    residue.GetChainID(),
                    residue.GetResidueNumber(),
                    residue.GetInsertCode(),
                )
                groups.setdefault(key, []).append(residue.GetBFactor())
            return groups

        before, after = by_residue(plain), by_residue(grouped)
        assert before.keys() == after.keys()
        assert before != after
        for key, codes in before.items():
            assert set(after[key]) == {max(codes)}


class TestExitStatus:
    def test_warnings_pass_by_default(self):
        assert run("check", CRAMBIN, "--format", "json").exit_code == 0

    def test_fail_on_warn(self):
        assert run("check", CRAMBIN, "--format", "json", "--fail-on", "warn").exit_code == 1


class TestEncoding:
    @staticmethod
    def bad_chain_pdb(tmp_path):
        """Backbone atoms of a few crambin residues, with the Latin-1 byte 0xE9 as chain id.

        The missing side chains give findings that name the atoms, so the chain id
        reaches ``to_json``.
        """
        lines = [
            line
            for line in Path(CRAMBIN).read_bytes().splitlines(keepends=True)
            if line.startswith(b"ATOM")
            and int(line[22:26]) <= 5
            and line[12:16] in (b" N  ", b" CA ", b" C  ")
        ]
        path = tmp_path / "badchain.pdb"
        path.write_bytes(b"".join(line[:21] + b"\xe9" + line[22:] for line in lines) + b"END\n")
        return path

    def test_undecodable_result_field_is_an_input_problem(self, tmp_path):
        bad = self.bad_chain_pdb(tmp_path)
        report = tmp_path / "report.jsonl"
        annotated = tmp_path / "out.pdb"
        result = run(
            "check", bad, CRAMBIN, "--format", "jsonl", "-o", report, "--annotate", annotated
        )
        assert result.exit_code == 2, result.output
        assert f"structure_doctor: {bad}: molecule 0: " in result.stderr
        assert "Traceback" not in result.stderr
        # The molecule that could not be recorded is not written; the next one is.
        sources = [
            json.loads(line)["source"] for line in report.read_text(encoding="utf-8").splitlines()
        ]
        assert sources == [CRAMBIN]
        assert bfactors(annotated)


class TestAltloc:
    def test_altloc_changes_the_findings(self):
        def count(*flags):
            result = run("check", MYOGLOBIN, "--format", "json", *flags)
            return len(list(all_findings(json.loads(result.stdout)["molecules"][0]["result"])))

        assert count("--altloc") != count()
