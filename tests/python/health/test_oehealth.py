"""Tests for the vallis.bio.health Python bindings.

The framework and the clash and valence checks are vallis-chem's, and their
own cases live in vallis-chem's tests/python/health/test_oehealth.py. The
cases here run the protein checks and the protein geometry suite.
"""

import gc

import pytest

from vallis.bio import health
from vallis.chem import health as chem_health

PROTEIN_ASSESSMENTS = [
    (health.BondLengthAssessment, "bond_lengths"),
    (health.BondAngleAssessment, "bond_angles"),
    (health.RamachandranAssessment, "ramachandran"),
]

GEOMETRY_SUITE_CHILDREN = ["bond_lengths", "bond_angles", "clashes", "valence", "ramachandran"]


class TestAssessments:
    """Each assessment runs on a native openeye.oechem molecule."""

    @pytest.mark.parametrize(("factory", "name"), PROTEIN_ASSESSMENTS)
    def test_run_on_crambin(self, crambin, factory, name):
        result = factory().run(crambin)
        assert result.assessment == name
        assert result.status in (chem_health.Status_PASS, chem_health.Status_WARN)
        assert len(result.metrics) > 0
        for finding in result.findings:
            assert finding.severity != chem_health.Severity_ERROR

    def test_ramachandran_metrics(self, crambin):
        result = health.RamachandranAssessment().run(crambin)
        metrics = {metric.name: metric.value for metric in result.metrics}
        assert metrics["n_assessed"] == 44
        assert metrics["n_outliers"] == 0

    def test_finding_fields_survive_collection(self, crambin):
        findings = health.BondLengthAssessment().run(crambin).findings
        gc.collect()
        assert len(findings) > 0
        atom = findings[0].atoms[0]
        assert atom.chain_id == "A"
        assert atom.residue_number > 0
        assert atom.atom_name != ""

    def test_vector_fields_are_owning_copies(self, crambin):
        # SWIG converts std::vector members to tuples of owning element proxies
        # (naturalvar). A regression to references would make these proxies
        # non-owning views into the result, which they would outlive.
        result = health.BondLengthAssessment().run(crambin)
        assert isinstance(result.findings, tuple)
        assert isinstance(result.metrics, tuple)
        assert len(result.findings) > 0
        assert result.findings[0].this.own()
        assert isinstance(result.findings[0].atoms, tuple)
        assert result.findings[0].atoms[0].this.own()
        assert result.metrics[0].this.own()

    def test_rejects_2d_molecule(self, ethanol_2d):
        with pytest.raises(ValueError, match="3D"):
            health.BondLengthAssessment().run(ethanol_2d)

    def test_rejects_non_molecule(self):
        with pytest.raises(TypeError):
            health.BondLengthAssessment().run("not a molecule")


class TestOptions:
    """Options structs are editable from Python and validated in C++."""

    def test_set_fields(self):
        options = health.BondLengthOptions()
        options.warning_z = 3.0
        options.error_z = 6.0
        returned = health.BondLengthAssessment(options).get_options()
        gc.collect()
        assert returned.warning_z == pytest.approx(3.0)
        assert returned.error_z == pytest.approx(6.0)

    def test_invalid_options_raise_value_error(self):
        reversed_thresholds = health.BondAngleOptions()
        reversed_thresholds.warning_z = 5.0
        reversed_thresholds.error_z = 4.0
        with pytest.raises(ValueError):
            health.BondAngleAssessment(reversed_thresholds)


class TestSuites:
    """The protein geometry suite composes protein and vallis-chem checks in C++."""

    def test_get_children_returns_a_tuple_of_owning_proxies(self):
        children = health.protein_geometry_suite().get_children()
        gc.collect()
        assert isinstance(children, tuple)
        assert len(children) == len(GEOMETRY_SUITE_CHILDREN)
        assert all(child.this.own() for child in children)
        assert children[0].get_name() == GEOMETRY_SUITE_CHILDREN[0]

    def test_protein_geometry_suite(self, crambin):
        suite = health.protein_geometry_suite()
        assert suite.get_name() == "protein_geometry"
        assert [child.get_name() for child in suite.get_children()] == GEOMETRY_SUITE_CHILDREN
        result = suite.run(crambin)
        assert [child.assessment for child in result.children] == GEOMETRY_SUITE_CHILDREN
        assert result.status != chem_health.Status_ERROR


class TestJson:
    """Results serialize to dictionaries."""

    def test_to_dict(self, crambin):
        data = health.BondLengthAssessment().run(crambin).to_dict()
        assert data["assessment"] == "bond_lengths"
        assert list(data["metrics"]) == ["n_assessed", "n_outliers", "rmsz", "max_abs_z"]

    def test_suite_children_omit_version_keys(self, crambin):
        data = health.protein_geometry_suite().run(crambin).to_dict()
        assert len(data["children"]) == 5
        assert "schema_version" not in data["children"][0]
